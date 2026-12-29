"""Optional native compiled backend for streaming barcode extraction."""

from __future__ import annotations

import json
import logging
import os
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from carmack.barcode.extraction_dataclasses import MatchMethod
from carmack.barcode.extraction_reporting import ExtractionStats, OverallStats, PerBarcodeStats
from carmack.chemistry.chemistry_base import ChemistryBase
from carmack.chemistry.read_component import ReadComponentType
from carmack.io.gzip_file import resolve_gzip_write_command
from carmack.native_runtime import (
    DEFAULT_PACKAGED_BIN,
    NATIVE_BIN_ENV,
)
from carmack.native_runtime import cleanup_children as _cleanup_children
from carmack.native_runtime import resolve_native_binary
from carmack.native_runtime import spawn_fifo_compressor as _spawn_fifo_compressor

log = logging.getLogger(__name__)

__all__ = [
    "DEFAULT_PACKAGED_BIN",
    "NATIVE_BIN_ENV",
    "export_chemistry_spec",
    "resolve_native_binary",
    "run_native_extract_barcodes",
]


def export_chemistry_spec(chemistry: ChemistryBase, kmer_size: int) -> dict[str, object]:
    """Serialise a chemistry definition into the JSON schema expected by the native extractor.

    Args:
        chemistry: Resolved chemistry definition.
        kmer_size: Seed length for the k-mer matcher tier.

    Returns:
        JSON-serialisable dictionary describing components, barcodes, spacers,
        whitelists, drift tolerances, and optional target index metadata.
    """
    read_structure = chemistry.read_structure
    components: list[dict[str, object]] = []
    for comp in read_structure.components:
        prev_c = read_structure.get_previous(comp)
        next_c = read_structure.get_next(comp)
        components.append(
            {
                "name": comp.name,
                "type": comp.type.name,
                "sequence": comp.sequence or "",
                "verify": bool(comp.verify),
                "prev_name": prev_c.name if prev_c is not None else "",
                "next_name": next_c.name if next_c is not None else "",
            }
        )

    barcodes: list[dict[str, object]] = []
    for comp in read_structure.get_components_by_type(ReadComponentType.BARCODE):
        prev_bc = read_structure.get_previous(comp, bc_only=True)
        barcodes.append(
            {
                "name": comp.name,
                "start": comp.start,
                "length": comp.length,
                "drift_tolerance": chemistry.drift_tolerance(comp),
                "prev_bc_name": prev_bc.name if prev_bc is not None else "",
                "whitelist": list(chemistry.barcode_whitelists[comp.name]),
            }
        )

    tgidx_spec: dict[str, object] = {"enabled": False}
    tg_comp = chemistry.tgidx_component()
    if tg_comp is not None and chemistry.supports_target_assignment():
        anchor = chemistry.tgidx_anchor()
        assert anchor is not None
        located = chemistry.resolve_anchor_offset(anchor)
        tgidx_spec = {
            "enabled": True,
            "name": tg_comp.name,
            "length": tg_comp.length,
            "max_errors": chemistry.max_errors.tgidx,
            "anchor_base": anchor.homopolymer_base,
            "anchor_min_run": anchor.min_run,
            "anchor_bc_name": located.anchor.name,
            "run_offset": located.offset,
            "max_leading_anchor": 2,
            "k": kmer_size,
            "whitelist": list(chemistry.tgidx_whitelist()),
        }

    return {
        "name": chemistry.name,
        "max_errors_barcode": chemistry.max_errors.barcode,
        "max_errors_spacer": chemistry.max_errors.spacer,
        "max_errors_tgidx": chemistry.max_errors.tgidx,
        "kmer_size": kmer_size,
        "components": components,
        "barcodes": barcodes,
        "tgidx": tgidx_spec,
    }


def _parse_summary_payload(
    summary: dict[str, object], chemistry: ChemistryBase
) -> tuple[ExtractionStats, Counter[str]]:
    """Build ``ExtractionStats`` and ordered full-barcode counts from the native summary JSON."""
    total_reads = int(summary["total_reads"])
    if total_reads == 0:
        raise ValueError("No results were accumulated")

    full_barcode_counts: Counter[str] = Counter()
    for barcode, count in summary["full_barcode_counts"]:
        full_barcode_counts[str(barcode)] = int(count)

    overall = OverallStats(
        total_reads=total_reads,
        perfect=int(summary["perfect"]),
        corrok=int(summary["corrok"]),
        fail=int(summary["fail"]),
        top_10_barcodes=full_barcode_counts.most_common(10),
    )

    per_barcode: list[PerBarcodeStats] = []
    for entry in summary["per_barcode"]:
        ed_raw = entry["edit_distance_dist"]
        ed_counter = Counter({int(k): int(v) for k, v in ed_raw.items()}) if ed_raw else None
        per_barcode.append(
            PerBarcodeStats(
                bc_name=str(entry["bc_name"]),
                method=MatchMethod(str(entry["method"])),
                attempts=int(entry["attempts"]),
                success=int(entry["success"]),
                fail=int(entry["fail"]),
                edit_distance_dist=ed_counter,
                reads_w_ambiguous_match=int(entry["reads_w_ambiguous_match"]),
                spacer_present=int(entry["spacer_present"]),
            )
        )

    bc_names = [
        bc.name
        for bc in chemistry.read_structure.get_components_by_type(ReadComponentType.BARCODE)
    ]
    return (
        ExtractionStats(overall=overall, per_barcode=per_barcode, bc_names=bc_names),
        full_barcode_counts,
    )


def run_native_extract_barcodes(
    binary_path: Path,
    input_fastq: str,
    compressor: str | None,
    chemistry: ChemistryBase,
    kmer_size: int,
    fast: bool,
    n_workers: int,
    bc_all_path: Path,
    bc_valid_path: Path,
    bc_annotated_path: Path,
) -> tuple[ExtractionStats, Counter[str]]:
    """Run streaming native barcode extraction, piping outputs directly through gzip/pigz.

    Args:
        binary_path: Path to the executable native binary.
        input_fastq: Input FASTQ path (plain or compressed).
        compressor: Input decompressor command name (e.g. ``"gzip"``), or ``None`` for plain text.
        chemistry: Resolved chemistry definition.
        kmer_size: Seed length for the k-mer matcher tier.
        fast: Skip the alignment matcher tier when ``True``.
        n_workers: Maximum worker threads for chunk processing.
        bc_all_path: Destination ``.bc_all.txt.gz`` path.
        bc_valid_path: Destination ``.bc_valid.txt.gz`` path.
        bc_annotated_path: Destination ``.r1_annotated.fastq.gz`` path.

    Returns:
        Tuple of ``(ExtractionStats, full_barcode_counts)`` matching Python's accumulator.
    """
    write_cmd = resolve_gzip_write_command()
    spec = export_chemistry_spec(chemistry, kmer_size=kmer_size)

    with tempfile.TemporaryDirectory(prefix="carmack_native_") as tmp:
        tmp_dir = Path(tmp)
        spec_path = tmp_dir / "spec.json"
        summary_path = tmp_dir / "summary.json"
        fifo_all = tmp_dir / "bc_all.fifo"
        fifo_valid = tmp_dir / "bc_valid.fifo"
        fifo_ann = tmp_dir / "r1_annotated.fifo"

        spec_path.write_text(json.dumps(spec), encoding="utf-8")
        for fifo in (fifo_all, fifo_valid, fifo_ann):
            os.mkfifo(fifo, 0o600)

        compressors: list[tuple[subprocess.Popen[bytes], object]] = []
        decomp_proc: subprocess.Popen[bytes] | None = None
        native_proc: subprocess.Popen[bytes] | None = None
        failed = True
        try:
            compressors.append(_spawn_fifo_compressor(fifo_all, bc_all_path, write_cmd))
            compressors.append(_spawn_fifo_compressor(fifo_valid, bc_valid_path, write_cmd))
            compressors.append(_spawn_fifo_compressor(fifo_ann, bc_annotated_path, write_cmd))

            cmd = [
                str(binary_path),
                "extract-barcodes",
                "--spec",
                str(spec_path),
                "--input",
                "-" if compressor is not None else input_fastq,
                "--out-all",
                str(fifo_all),
                "--out-valid",
                str(fifo_valid),
                "--out-annotated",
                str(fifo_ann),
                "--summary",
                str(summary_path),
                "--fifo",
                "--threads",
                str(max(1, n_workers)),
            ]
            if fast:
                cmd.append("--fast")

            env = os.environ.copy()
            env["BLOOD_THREADS"] = str(max(1, n_workers))

            if compressor is not None:
                decomp_proc = subprocess.Popen(
                    [compressor, "-c", "-d", input_fastq],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                )
                assert decomp_proc.stdout is not None
                native_proc = subprocess.Popen(
                    cmd,
                    stdin=decomp_proc.stdout,
                    stderr=subprocess.PIPE,
                    env=env,
                )
                decomp_proc.stdout.close()
            else:
                native_proc = subprocess.Popen(cmd, stderr=subprocess.PIPE, env=env)

            _, native_err = native_proc.communicate()
            decomp_err = b""
            if decomp_proc is not None:
                _, decomp_err = decomp_proc.communicate()
                if decomp_proc.returncode != 0:
                    raise RuntimeError(
                        f"Decompressor failed with exit code {decomp_proc.returncode}: "
                        f"{decomp_err.decode('utf-8', errors='replace').strip()}"
                    )
            if native_proc.returncode != 0:
                raise RuntimeError(
                    f"Native barcode extractor failed with exit code {native_proc.returncode}: "
                    f"{native_err.decode('utf-8', errors='replace').strip()}"
                )
            failed = False
        finally:
            if native_proc is not None and native_proc.poll() is None:
                native_proc.kill()
                native_proc.wait()
            if decomp_proc is not None and decomp_proc.poll() is None:
                decomp_proc.kill()
                decomp_proc.wait()
            _cleanup_children(compressors, force_kill=failed)

        for proc, _ in compressors:
            if proc.returncode != 0:
                raise RuntimeError(f"Output compressor failed with exit code {proc.returncode}.")

        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        return _parse_summary_payload(summary, chemistry)
