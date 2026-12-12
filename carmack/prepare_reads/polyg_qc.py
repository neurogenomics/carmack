"""Phred-independent NovaSeq 2-channel SBS poly-G dark-cycle detection for R2 reads.

On 2-colour / 2-channel Illumina chemistries (NovaSeq 6000, NovaSeq X, NextSeq),
absence of fluorescence in both imaging channels is base-called as ``G`` and can
still receive high binned Phred quality scores (Q30+), allowing dead clusters or
over-sequenced short fragments (as observed in ``SK462``) to evade standard
Phred-based quality trimmers. This module detects poly-G dark-cycle reads purely
from nucleotide composition, independent of Phred scores.
"""

from collections.abc import Iterable
from dataclasses import dataclass

DEFAULT_MIN_G_FRACTION = 0.80
DEFAULT_WARN_FRACTION = 0.05


@dataclass(frozen=True)
class PolyGDarkCycleResult:
    """Summary of Phred-independent poly-G dark-cycle inspection over a read stream.

    Attributes:
        total_reads: Total reads inspected.
        polyg_reads: Reads meeting or exceeding ``min_g_fraction`` (or ``min_terminal_run``).
        min_g_fraction: Per-read G-base fraction threshold used for classification.
        warn_fraction: Dataset-level fraction threshold above which the run is flagged.
    """

    total_reads: int
    polyg_reads: int
    min_g_fraction: float = DEFAULT_MIN_G_FRACTION
    warn_fraction: float = DEFAULT_WARN_FRACTION

    @property
    def polyg_fraction(self) -> float:
        """Return ``polyg_reads / total_reads``, or ``0.0`` when ``total_reads == 0``."""
        return self.polyg_reads / self.total_reads if self.total_reads else 0.0

    @property
    def flagged(self) -> bool:
        """Return whether the dark-cycle read rate reaches ``warn_fraction``."""
        return self.polyg_reads > 0 and self.polyg_fraction >= self.warn_fraction


def is_polyg_dark_cycle_read(
    seq: str,
    min_g_fraction: float = DEFAULT_MIN_G_FRACTION,
    min_terminal_run: int | None = None,
) -> bool:
    """Return whether ``seq`` exhibits a NovaSeq poly-G dark-cycle signature.

    Classification is strictly Phred-independent so high-Q (Q30+) 2-channel
    dark-cycle ``G`` calls are caught reliably.

    Args:
        seq: Nucleotide sequence string (e.g. R2 sequence).
        min_g_fraction: Minimum fraction of ``G``/``g`` bases across ``seq``
            required to classify the read as dark-cycle poly-G (default ``0.80``).
        min_terminal_run: Optional 3' contiguous ``G`` run length that also
            classifies the read as dark-cycle poly-G when met.

    Returns:
        True when ``seq`` is non-empty and meets the dark-cycle poly-G threshold.
    """
    seq_len = len(seq)
    if seq_len == 0:
        return False

    # Fast exact integer path for the default 80% threshold (g_count * 5 >= seq_len * 4)
    # avoiding IEEE-754 boundary rounding on multiples of 5.
    g_count = seq.count("G") + seq.count("g")
    if min_g_fraction == 0.80:
        if g_count * 5 >= seq_len * 4:
            return True
    elif (g_count / seq_len) >= min_g_fraction:
        return True

    if min_terminal_run is not None and min_terminal_run > 0 and seq_len >= min_terminal_run:
        tail = seq[-min_terminal_run:]
        if len(tail) == tail.count("G") + tail.count("g"):
            return True

    return False


def detect_polyg_dark_cycles(
    reads: Iterable[str | tuple[str, ...]],
    min_g_fraction: float = DEFAULT_MIN_G_FRACTION,
    min_terminal_run: int | None = None,
    warn_fraction: float = DEFAULT_WARN_FRACTION,
) -> PolyGDarkCycleResult:
    """Detect Phred-independent poly-G dark-cycle reads across a sequence or FASTQ stream.

    Accepts either raw sequence strings or FASTQ ``(name, seq, qual, ...)`` tuples;
    quality strings are deliberately ignored.

    Args:
        reads: Iterable of sequence strings or FASTQ record tuples.
        min_g_fraction: Minimum G-content fraction per read (default ``0.80``).
        min_terminal_run: Optional 3' terminal contiguous G-run threshold.
        warn_fraction: Dataset-level fraction threshold for ``result.flagged``.

    Returns:
        Frozen :class:`PolyGDarkCycleResult` tallying inspected and dark-cycle reads.
    """
    if not (0.0 < min_g_fraction <= 1.0):
        raise ValueError(f"min_g_fraction must be in (0, 1], got {min_g_fraction}")

    total = 0
    polyg = 0
    for record in reads:
        seq = record if isinstance(record, str) else record[1]
        total += 1
        if is_polyg_dark_cycle_read(
            seq, min_g_fraction=min_g_fraction, min_terminal_run=min_terminal_run
        ):
            polyg += 1

    return PolyGDarkCycleResult(
        total_reads=total,
        polyg_reads=polyg,
        min_g_fraction=min_g_fraction,
        warn_fraction=warn_fraction,
    )
