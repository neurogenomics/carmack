"""Stage a native annotation stream and publish it only after checking the totals."""

import gzip
import json
import logging
import subprocess
import tempfile
from collections.abc import Callable
from pathlib import Path
from typing import TypeVar

from carmack.io.gzip_file import resolve_gzip_write_command
from carmack.io.read_annotation import ReadAnnotation

log = logging.getLogger(__name__)
T = TypeVar("T")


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
    with gzip.open(filename, "rb") as source:
        header = source.readline()
        if not header or not all(source.readline() for _ in range(3)):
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
            log.info("Reprocessing noncanonical FASTQ with Python annotation parser")
            return None
        result.check_returncode()
        if reader.returncode or writer.returncode:
            raise RuntimeError("Compression or decompression failed during annotation")
        counts = parse_counts(json.loads(summary.read_text()))
        staged.replace(destination)
        return counts
