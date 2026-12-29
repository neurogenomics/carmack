"""Optional native compiled backend for streaming target index assignment."""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from carmack.assign_targets.assign_reporting import AssignCounts
from carmack.chemistry.annotation import position_key
from carmack.chemistry.chemistry_base import TGIDX_MAX_LEADING_ANCHOR, ChemistryBase
from carmack.chemistry.read_component import ReadComponent, ReadComponentType
from carmack.io.gzip_file import resolve_gzip_write_command
from carmack.native_runtime import (
    cleanup_children,
    resolve_native_binary,
    spawn_fifo_compressor,
)

__all__ = ["resolve_native_binary", "run_native_assign_targets"]


def _spacer_payload(comp: ReadComponent | None) -> dict[str, object]:
    if (
        comp is not None
        and comp.type in (ReadComponentType.PRIMER, ReadComponentType.OTHER)
        and comp.verify
        and comp.sequence
    ):
        return {"active": True, "name": comp.name, "sequence": comp.sequence}
    return {"active": False, "name": "", "sequence": ""}


def run_native_assign_targets(
    binary_path: Path,
    input_fastq: str,
    compressor: str | None,
    *,
    chemistry: ChemistryBase,
    tgidx_name: str,
    tgidx_length: int,
    max_errors: int,
    anchor_base: str,
    anchor_min_run: int,
    anchor_pos_key: str,
    run_offset: int,
    kmer_size: int,
    no_target: str,
    out_tgidx_path: Path,
    n_workers: int,
) -> AssignCounts:
    """Run streaming native target index assignment, piping output through gzip/pigz."""
    write_cmd = resolve_gzip_write_command()
    tg_comp = chemistry.tgidx_component()
    up_comp = chemistry.read_structure.get_previous(tg_comp) if tg_comp is not None else None
    dn_comp = chemistry.read_structure.get_next(tg_comp) if tg_comp is not None else None

    spec = {
        "tgidx_name": tgidx_name,
        "tgidx_pos_key": position_key(tgidx_name),
        "no_target": no_target,
        "tgidx_length": tgidx_length,
        "max_errors": max_errors,
        "anchor_base": anchor_base,
        "anchor_min_run": anchor_min_run,
        "anchor_pos_key": anchor_pos_key,
        "run_offset": run_offset,
        "max_leading_anchor": TGIDX_MAX_LEADING_ANCHOR,
        "k": kmer_size,
        "whitelist": list(chemistry.tgidx_whitelist()),
        "up_spacer": _spacer_payload(up_comp),
        "dn_spacer": _spacer_payload(dn_comp),
    }
    threads = max(1, n_workers)

    with tempfile.TemporaryDirectory(prefix="carmack_native_tgidx_") as tmp:
        tmp_dir = Path(tmp)
        spec_path = tmp_dir / "spec.json"
        summary_path = tmp_dir / "summary.json"
        fifo_out = tmp_dir / "r1_tgidx.fifo"

        spec_path.write_text(json.dumps(spec), encoding="utf-8")
        os.mkfifo(fifo_out, 0o600)

        compressors: list[tuple[subprocess.Popen[bytes], object]] = []
        decomp_proc: subprocess.Popen[bytes] | None = None
        native_proc: subprocess.Popen[bytes] | None = None
        failed = True
        try:
            compressors.append(spawn_fifo_compressor(fifo_out, out_tgidx_path, write_cmd))
            cmd = [
                str(binary_path),
                "assign-targets",
                "--spec",
                str(spec_path),
                "--input",
                "-" if compressor is not None else input_fastq,
                "--out-tgidx",
                str(fifo_out),
                "--summary",
                str(summary_path),
                "--fifo",
                "--threads",
                str(threads),
            ]
            env = os.environ.copy()
            env["BLOOD_THREADS"] = str(threads)

            if compressor is not None:
                decomp_proc = subprocess.Popen(
                    [compressor, "-c", "-d", input_fastq],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                )
                assert decomp_proc.stdout is not None
                native_proc = subprocess.Popen(
                    cmd, stdin=decomp_proc.stdout, stderr=subprocess.PIPE, env=env
                )
                decomp_proc.stdout.close()
            else:
                native_proc = subprocess.Popen(cmd, stderr=subprocess.PIPE, env=env)

            _, native_err = native_proc.communicate()
            if decomp_proc is not None:
                _, decomp_err = decomp_proc.communicate()
                if decomp_proc.returncode != 0:
                    raise RuntimeError(
                        f"Decompressor failed with exit code {decomp_proc.returncode}: "
                        f"{decomp_err.decode('utf-8', errors='replace').strip()}"
                    )
            if native_proc.returncode != 0:
                msg = native_err.decode("utf-8", errors="replace").strip()
                raise ValueError(
                    f"Native target assigner failed ({native_proc.returncode}): {msg}"
                )
            failed = False
        finally:
            if native_proc is not None and native_proc.poll() is None:
                native_proc.kill()
                native_proc.wait()
            if decomp_proc is not None and decomp_proc.poll() is None:
                decomp_proc.kill()
                decomp_proc.wait()
            cleanup_children(compressors, force_kill=failed)

        for proc, _ in compressors:
            if proc.returncode != 0:
                raise RuntimeError(f"Output compressor failed with exit code {proc.returncode}.")

        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        return AssignCounts(
            total=int(summary["total"]),
            matched=int(summary["matched"]),
            no_left_anchor_pos=int(summary["no_left_anchor_pos"]),
            short_window=int(summary["short_window"]),
            no_match=int(summary["no_match"]),
            target_counts=Counter({str(k): int(v) for k, v in summary["target_counts"].items()}),
            edit_distance_counts=Counter(
                {int(k): int(v) for k, v in summary["edit_distance_counts"].items()}
            ),
            run_counts=Counter({int(k): int(v) for k, v in summary["run_counts"].items()}),
        )
