"""Stage a native annotation stream and publish it only after checking the totals."""

import gzip
import json
import logging
import subprocess
import tempfile
import zlib
from collections.abc import Callable
from pathlib import Path
from typing import TypeVar

from carmack.io.gzip_file import resolve_gzip_write_command
from carmack.io.read_annotation import ReadAnnotation

log = logging.getLogger(__name__)
T = TypeVar("T")


def check_gzip_records(filename: str, *, first_only: bool = False) -> bytes | None:
    """Check the first record or validate an entire input before accepting a Python replay."""
    try:
        with gzip.open(filename, "rb") as source:
            for line in source:
                header = line.rstrip()
                if not header:
                    continue
                seq, plus, quality = source.readline(), source.readline(), source.readline()
                if (
                    not header.startswith(b"@")
                    or len(header) == 1
                    or not plus.startswith(b"+")
                    or not quality
                    or len(seq.rstrip()) != len(quality.rstrip())
                ):
                    raise ValueError(f"Invalid FASTQ record in {filename!r}")
                if first_only:
                    return header
    except (gzip.BadGzipFile, EOFError, zlib.error) as exc:
        raise RuntimeError(f"Decompression failed for {filename!r}") from exc
    return None


def stream_annotations(
    filename: str,
    destination: Path,
    binary: str,
    command: str,
    layout: dict[str, object],
    validate_header: Callable[[ReadAnnotation], None],
    parse_counts: Callable[[list], T],
) -> T | None:
    """Return validated counts, or None if this stream needs the general parser."""
    header = check_gzip_records(filename, first_only=True)
    if header is None:
        return None
    validate_header(ReadAnnotation.parse(header.strip()[1:].decode()))
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        spec = Path(tmp) / "layout.json"
        summary = Path(tmp) / "summary.json"
        staged = Path(tmp) / "reads.gz"
        spec.write_text(json.dumps(layout))
        with (
            open(filename, "rb") as source,
            staged.open("wb") as output,
            subprocess.Popen(["gzip", "-dc"], stdin=source, stdout=subprocess.PIPE) as reader,
            subprocess.Popen(
                resolve_gzip_write_command(), stdin=subprocess.PIPE, stdout=output
            ) as writer,
        ):
            result = subprocess.run(
                [str(Path(binary).resolve()), command, str(spec), str(summary)],
                stdin=reader.stdout,
                stdout=writer.stdin,
                check=False,
            )
        # Status 4 is reserved for inputs requiring Python's general parser.
        # The reader may see a broken pipe when the fast path stops early.
        if result.returncode == 5:
            raise ValueError("Invalid FASTQ record")
        if result.returncode == 4 and not writer.returncode:
            check_gzip_records(filename)
            log.info("Reprocessing noncanonical FASTQ with Python annotation parser")
            return None
        result.check_returncode()
        if reader.returncode or writer.returncode:
            raise RuntimeError("Compression or decompression failed during annotation")
        counts = parse_counts(json.loads(summary.read_text()))
        staged.replace(destination)
        return counts
