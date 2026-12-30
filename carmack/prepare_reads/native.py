"""Streaming paired FASTQ for layouts with one target and a fixed right flank."""

from __future__ import annotations

import json
import logging
import os
import subprocess
import tempfile
from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from typing import TYPE_CHECKING

from carmack.assign_targets.target_assigner import NO_TARGET
from carmack.chemistry.annotation import position_key
from carmack.chemistry.read_component import ReadComponentType
from carmack.io.gzip_file import resolve_gzip_write_command
from carmack.prepare_reads.prepare_reporting import PrepareCounts

if TYPE_CHECKING:
    from carmack.prepare_reads.read_preparer import ReadPreparer

log = logging.getLogger(__name__)


def prepare_native(preparer: ReadPreparer, output: Path, prefix: str) -> PrepareCounts | None:
    """Return counts for supported paired gzip streams, leaving other layouts to Python."""
    binary = os.environ.get("CARMACK_NATIVE_PREPARE_BIN")
    if not binary or binary == "0" or Path(prefix).name != prefix:
        return None
    inputs = {"r1": preparer.r1_fastq, "r2": preparer.r2_fastq}
    if any(f.compressor != "gzip" for f in inputs.values()):
        return None
    rna = preparer.scrna_writer
    anchor = rna.umi_right_anchor
    tail = preparer.tgidx_right_anchor
    targets = preparer.chemistry.tgidx_whitelist()
    if (
        len(targets) != 1
        or not preparer.tgidx_key
        or anchor is None
        or anchor.type is not ReadComponentType.HOMOPOLYMER
        or tail is None
        or tail.type is ReadComponentType.HOMOPOLYMER
        or tail.length is None
    ):
        return None
    target = targets[0]
    parts = [*rna.barcode_components, rna.umi]
    layout = {
        "parts": [
            {"name": p.name, "pos": position_key(p.name), "length": p.length} for p in parts
        ],
        "target": preparer.tgidx_key,
        "target_pos": position_key(preparer.tgidx_key),
        "assigned": target,
        "none": NO_TARGET,
        "base": ord(anchor.homopolymer_base),
        "minimum": anchor.min_run,
        "tail": tail.length,
    }
    names = {
        "rna1": "none.r1",
        "rna2": "none.r2",
        "barcodes": "none.barcodes",
        "target1": f"{target}.r1",
        "target2": f"{target}.r2",
    }
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        spec = stage / "layout.json"
        summary = stage / "summary.json"
        files = {key: stage / f"{prefix}.{name}.fastq.gz" for key, name in names.items()}
        with ExitStack() as stack:
            readers = {
                key: stack.enter_context(
                    subprocess.Popen(
                        ["gzip", "-dc"],
                        stdin=stack.enter_context(open(f.filename, "rb")),
                        stdout=subprocess.PIPE,
                    )
                )
                for key, f in inputs.items()
            }
            writers = {
                key: stack.enter_context(
                    subprocess.Popen(
                        resolve_gzip_write_command(),
                        stdin=subprocess.PIPE,
                        stdout=stack.enter_context(f.open("wb")),
                    )
                )
                for key, f in files.items()
            }
            pipes = {key: p.stdout.fileno() for key, p in readers.items()}
            pipes.update({key: p.stdin.fileno() for key, p in writers.items()})
            layout.update(pipes)
            spec.write_text(json.dumps(layout))
            result = subprocess.run(
                [str(Path(binary).resolve()), "prepare-reads", str(spec), str(summary)],
                pass_fds=tuple(pipes.values()),
                check=False,
            )
        if any(p.returncode for p in writers.values()):
            raise RuntimeError("Compression failed during read preparation")
        if result.returncode == 5:
            raise ValueError("Invalid FASTQ record")
        if result.returncode == 4:
            # The native reader can stop early on a missing mate or unusual annotation.
            # Re-read both streams with the general parser for its full validation errors.
            log.info("Reprocessing paired FASTQ with the Python annotation parser")
            counts = preparer._prepare_python(stage, prefix)
            # Early replay can break a healthy input pipe. Pairing may also stop
            # before the R2 trailer, so independently verify any unfinished reader.
            for key, reader in readers.items():
                if reader.returncode:
                    with open(inputs[key].filename, "rb") as source:
                        if subprocess.run(["gzip", "-t"], stdin=source, check=False).returncode:
                            raise RuntimeError("Decompression failed during read preparation")
        else:
            result.check_returncode()
            if any(p.returncode for p in readers.values()):
                raise RuntimeError("Decompression failed during read preparation")
            total, unmatched, matched = json.loads(summary.read_text())
            dropped = total - unmatched - matched
            if min(unmatched, matched, dropped) < 0:
                raise ValueError("Inconsistent paired read counts")
            counts = PrepareCounts(
                total=total,
                unmatched=unmatched,
                insert_not_sequenced=dropped,
                target_counts=Counter({target: matched} if matched else {}),
            )
        for f in files.values():
            f.replace(output / f.name)
        return counts
