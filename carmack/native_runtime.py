"""Shared runtime helpers for optional compiled native FASTQ backends."""

from __future__ import annotations

import logging
import os
import subprocess
from pathlib import Path

log = logging.getLogger(__name__)

NATIVE_BIN_ENV = "CARMACK_NATIVE_BIN"
DEFAULT_PACKAGED_BIN = Path(__file__).resolve().parent / "native" / "carmack-blood"


def resolve_native_binary() -> Path | None:
    """Return the executable path for the optional native backend, or None if unavailable.

    Checks ``CARMACK_NATIVE_BIN`` first, then a packaged binary placed alongside
    ``carmack/native/``. Returns ``None`` when neither exists or is executable so
    callers fall back transparently to pure Python.
    """
    env_value = os.environ.get(NATIVE_BIN_ENV)
    if env_value is not None:
        if env_value == "" or env_value == "0":
            return None
        candidate = Path(env_value)
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate
        log.warning("Ignoring %s=%s (not an executable file).", NATIVE_BIN_ENV, env_value)
        return None

    if DEFAULT_PACKAGED_BIN.is_file() and os.access(DEFAULT_PACKAGED_BIN, os.X_OK):
        return DEFAULT_PACKAGED_BIN
    return None


def spawn_fifo_compressor(
    fifo_path: Path, output_path: Path, write_cmd: tuple[str, ...]
) -> tuple[subprocess.Popen[bytes], object]:
    """Start a compressor child reading from ``fifo_path`` and writing to ``output_path``."""
    out_file = open(output_path, "wb")
    try:
        proc = subprocess.Popen(
            ["/bin/sh", "-c", 'exec "$@" < "$0"', str(fifo_path), *write_cmd],
            stdout=out_file,
            stderr=subprocess.PIPE,
        )
    except Exception:
        out_file.close()
        raise
    return proc, out_file


def spawn_input_decompressor(
    input_path: str, fifo_path: Path, compressor: str | None
) -> tuple[str, subprocess.Popen[bytes] | None]:
    """Prepare a FASTQ input path for a native binary, decompressing via FIFO if needed.

    Args:
        input_path: Source FASTQ path (plain text or compressed).
        fifo_path: Destination FIFO path created only when ``compressor`` is set.
        compressor: Decompressor command name (e.g. ``"pigz"`` or ``"gzip"``), or ``None``
            for uncompressed input.

    Returns:
        Tuple ``(path_for_native, decompressor_proc_or_none)``.
    """
    if compressor is None:
        return input_path, None

    os.mkfifo(fifo_path, 0o600)
    # Open the FIFO write end inside the shell redirection so the parent never blocks.
    proc = subprocess.Popen(
        ["/bin/sh", "-c", 'exec "$1" -c -d "$2" > "$0"', str(fifo_path), compressor, input_path],
        stderr=subprocess.PIPE,
    )
    return str(fifo_path), proc


def cleanup_children(
    children: list[tuple[subprocess.Popen[bytes], object]], force_kill: bool
) -> None:
    """Stop compressor children and close their output file handles."""
    for proc, _handle in children:
        if force_kill and proc.poll() is None:
            proc.terminate()
    for proc, handle in children:
        try:
            proc.communicate(timeout=10)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.communicate()
        finally:
            handle.close()


def cleanup_decomp_procs(procs: list[subprocess.Popen[bytes]], force_kill: bool) -> None:
    """Stop decompressor children and reap their exit states."""
    for proc in procs:
        if force_kill and proc.poll() is None:
            proc.terminate()
    for proc in procs:
        try:
            proc.communicate(timeout=10)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.communicate()
