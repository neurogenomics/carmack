"""Optional native compiled backend for streaming paired read preparation."""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from carmack.chemistry.annotation import position_key
from carmack.chemistry.chemistry_base import ChemistryBase
from carmack.chemistry.read_component import ReadComponent, ReadComponentType
from carmack.io.gzip_file import resolve_gzip_write_command
from carmack.native_runtime import (
    cleanup_children,
    cleanup_decomp_procs,
    resolve_native_binary,
    spawn_fifo_compressor,
    spawn_input_decompressor,
)
from carmack.prepare_reads.prepare_reporting import PrepareCounts

__all__ = ["resolve_native_binary", "run_native_prepare_reads"]


def _right_anchor_payload(anchor: ReadComponent | None) -> dict[str, object]:
    if anchor is None:
        return {"kind": "NONE", "base": "", "min_run": 0, "length": 0}
    if anchor.type is ReadComponentType.HOMOPOLYMER:
        return {
            "kind": "HOMOPOLYMER",
            "base": anchor.homopolymer_base or "",
            "min_run": anchor.min_run,
            "length": 0,
        }
    return {"kind": "FIXED", "base": "", "min_run": 0, "length": anchor.length}


def run_native_prepare_reads(
    binary_path: Path,
    r1_fastq: str,
    r1_compressor: str | None,
    r2_fastq: str,
    r2_compressor: str | None,
    *,
    chemistry: ChemistryBase,
    tgidx_key: str | None,
    tgidx_right_anchor: ReadComponent | None,
    umi_right_anchor: ReadComponent | None,
    no_target: str,
    output_dir: Path,
    prefix: str,
    n_workers: int,
) -> PrepareCounts:
    """Run streaming native paired read preparation, piping all outputs through gzip/pigz."""
    write_cmd = resolve_gzip_write_command()
    umi = chemistry.umi_component()
    assert umi is not None
    barcodes = chemistry.read_structure.get_components_by_type(ReadComponentType.BARCODE)
    whitelist = list(chemistry.tgidx_whitelist())
    threads = max(1, n_workers)

    with tempfile.TemporaryDirectory(prefix="carmack_native_prep_") as tmp:
        tmp_dir = Path(tmp)
        spec_path = tmp_dir / "spec.json"
        summary_path = tmp_dir / "summary.json"
        r1_fifo = tmp_dir / "in_r1.fifo"
        r2_fifo = tmp_dir / "in_r2.fifo"

        out_specs: list[tuple[Path, Path]] = []
        fifo_none_r1 = tmp_dir / "none_r1.fifo"
        fifo_none_r2 = tmp_dir / "none_r2.fifo"
        fifo_none_bc = tmp_dir / "none_bc.fifo"
        out_specs.append((fifo_none_r1, output_dir / f"{prefix}.none.r1.fastq.gz"))
        out_specs.append((fifo_none_r2, output_dir / f"{prefix}.none.r2.fastq.gz"))
        out_specs.append((fifo_none_bc, output_dir / f"{prefix}.none.barcodes.fastq.gz"))

        targets_payload: list[dict[str, str]] = []
        for idx, tg_val in enumerate(whitelist):
            fr1 = tmp_dir / f"t_{idx}_r1.fifo"
            fr2 = tmp_dir / f"t_{idx}_r2.fifo"
            out_specs.append((fr1, output_dir / f"{prefix}.{tg_val}.r1.fastq.gz"))
            out_specs.append((fr2, output_dir / f"{prefix}.{tg_val}.r2.fastq.gz"))
            targets_payload.append({"name": tg_val, "out_r1": str(fr1), "out_r2": str(fr2)})

        for fifo_path, _ in out_specs:
            os.mkfifo(fifo_path, 0o600)

        spec = {
            "has_tgidx": tgidx_key is not None,
            "tgidx_key": tgidx_key or "",
            "tgidx_pos_key": position_key(tgidx_key) if tgidx_key is not None else "",
            "no_target": no_target,
            "umi_name": umi.name,
            "umi_pos_key": position_key(umi.name),
            "umi_length": umi.length,
            "umi_right_anchor": _right_anchor_payload(umi_right_anchor),
            "tgidx_right_anchor": _right_anchor_payload(tgidx_right_anchor),
            "barcodes": [
                {"name": comp.name, "pos_key": comp.position_key, "length": comp.length}
                for comp in barcodes
            ],
            "out_none_r1": str(fifo_none_r1),
            "out_none_r2": str(fifo_none_r2),
            "out_none_barcodes": str(fifo_none_bc),
            "targets": targets_payload,
        }
        spec_path.write_text(json.dumps(spec), encoding="utf-8")

        compressors: list[tuple[subprocess.Popen[bytes], object]] = []
        decomp_procs: list[subprocess.Popen[bytes]] = []
        native_proc: subprocess.Popen[bytes] | None = None
        failed = True
        try:
            # Spawn output compressors BEFORE launching the native binary, in the exact
            # same FIFO order the binary opens them for write, preventing any open deadlock.
            for fifo_path, dest_path in out_specs:
                compressors.append(spawn_fifo_compressor(fifo_path, dest_path, write_cmd))

            r1_in, r1_proc = spawn_input_decompressor(r1_fastq, r1_fifo, r1_compressor)
            if r1_proc is not None:
                decomp_procs.append(r1_proc)
            r2_in, r2_proc = spawn_input_decompressor(r2_fastq, r2_fifo, r2_compressor)
            if r2_proc is not None:
                decomp_procs.append(r2_proc)

            cmd = [
                str(binary_path),
                "prepare-reads",
                "--spec",
                str(spec_path),
                "--r1",
                r1_in,
                "--r2",
                r2_in,
                "--summary",
                str(summary_path),
                "--fifo",
                "--threads",
                str(threads),
            ]
            env = os.environ.copy()
            env["BLOOD_THREADS"] = str(threads)
            native_proc = subprocess.Popen(cmd, stderr=subprocess.PIPE, env=env)

            _, native_err = native_proc.communicate()
            if native_proc.returncode != 0:
                msg = native_err.decode("utf-8", errors="replace").strip()
                raise ValueError(f"Native read preparer failed ({native_proc.returncode}): {msg}")
            failed = False
        finally:
            if native_proc is not None and native_proc.poll() is None:
                native_proc.kill()
                native_proc.wait()
            cleanup_decomp_procs(decomp_procs, force_kill=failed)
            cleanup_children(compressors, force_kill=failed)

        for dp in decomp_procs:
            if dp.returncode != 0:
                raise RuntimeError(f"Input decompressor failed with exit code {dp.returncode}.")
        for proc, _ in compressors:
            if proc.returncode != 0:
                raise RuntimeError(f"Output compressor failed with exit code {proc.returncode}.")

        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        return PrepareCounts(
            total=int(summary["total"]),
            unmatched=int(summary["unmatched"]),
            insert_not_sequenced=int(summary["insert_not_sequenced"]),
            target_counts=Counter({str(k): int(v) for k, v in summary["target_counts"].items()}),
        )
