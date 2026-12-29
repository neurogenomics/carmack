"""Optional native compiled backend for streaming UMI extraction."""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
from pathlib import Path

from carmack.io.gzip_file import resolve_gzip_write_command
from carmack.native_runtime import (
    cleanup_children,
    resolve_native_binary,
    spawn_fifo_compressor,
)
from carmack.umi.umi_reporting import UmiExtractionStats

__all__ = ["resolve_native_binary", "run_native_extract_umis"]


def run_native_extract_umis(
    binary_path: Path,
    input_fastq: str,
    compressor: str | None,
    *,
    umi_name: str,
    umi_pos_key: str,
    umi_length: int,
    anchor_pos_key: str,
    umi_offset: int,
    anchor_base: str | None,
    out_umi_path: Path,
    n_workers: int,
) -> UmiExtractionStats:
    """Run streaming native UMI extraction, piping output directly through gzip/pigz."""
    write_cmd = resolve_gzip_write_command()
    spec = {
        "umi_name": umi_name,
        "umi_pos_key": umi_pos_key,
        "umi_length": umi_length,
        "anchor_pos_key": anchor_pos_key,
        "umi_offset": umi_offset,
        "has_anchor_base": anchor_base is not None,
        "anchor_base": anchor_base or "",
    }
    threads = max(1, n_workers)

    with tempfile.TemporaryDirectory(prefix="carmack_native_umi_") as tmp:
        tmp_dir = Path(tmp)
        spec_path = tmp_dir / "spec.json"
        summary_path = tmp_dir / "summary.json"
        fifo_out = tmp_dir / "r1_umi.fifo"

        spec_path.write_text(json.dumps(spec), encoding="utf-8")
        os.mkfifo(fifo_out, 0o600)

        compressors: list[tuple[subprocess.Popen[bytes], object]] = []
        decomp_proc: subprocess.Popen[bytes] | None = None
        native_proc: subprocess.Popen[bytes] | None = None
        failed = True
        try:
            compressors.append(spawn_fifo_compressor(fifo_out, out_umi_path, write_cmd))
            cmd = [
                str(binary_path),
                "extract-umis",
                "--spec",
                str(spec_path),
                "--input",
                "-" if compressor is not None else input_fastq,
                "--out-umi",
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
                raise ValueError(f"Native UMI extractor failed ({native_proc.returncode}): {msg}")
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
        run_counts = {int(k): int(v) for k, v in summary["homopolymer_run_counts"].items()}
        return UmiExtractionStats(
            total_reads=int(summary["total_reads"]),
            accepted=int(summary["accepted"]),
            missing_left_anchor=int(summary["missing_left_anchor"]),
            truncated=int(summary["truncated"]),
            umi_length=umi_length,
            homopolymer_base=anchor_base,
            homopolymer_run_counts=run_counts,
        )
