"""UMI extraction from annotated R1 FASTQ reads.

The UMI is defined positionally: the fixed number of bases the chemistry
declares, taken immediately after the component the UMI hangs off. That
component's span is read from the annotated header written by barcode
extraction, so the slice absorbs any upstream indel that moved it. Each read is
annotated with a ``UMI`` tag and a ``UMI_POS`` span, then re-emitted.

The span is written because a tag naming a sequence says nothing about where in
the read that sequence came from, and every other extracted component records
its own coordinates. It is not read back by any later stage: target assignment
derives the same coordinate from the chemistry, so the two stay independent and
this span is a record of what was cut, for a consumer that wants to trim or
re-inspect the read, not a channel between stages.

There is nothing to search for and nothing to correct. The boundary is not
inferred from the read, so no read is rejected for failing to present one, and
the extracted UMI is the sequence that occupies those positions whatever it
happens to be. A read is skipped only when its anchor was never recorded, or
when it ends before the UMI does.

Because the boundary is asserted rather than found, the report carries the
anchor homopolymer run length observed at the first base after the UMI. Nothing
gates on it, but it is the one place a wrong offset -- or a library that is not
this chemistry -- shows up, as mass in the zero bin.
"""

import logging
from collections import Counter
from itertools import chain
from pathlib import Path

from carmack.chemistry.annotation import format_span, parse_span
from carmack.chemistry.chemistry_factory import ChemistryFactory
from carmack.chemistry.read_component import ReadComponentType
from carmack.io.fastq_file import FastqFile
from carmack.io.gzip_file import GzipFile
from carmack.io.read_annotation import ReadAnnotation
from carmack.mqc_report import write_mqc_payloads
from carmack.umi.umi_reporting import UmiExtractionStats
from carmack.utils import get_prefix, homopolymer_run_length

log = logging.getLogger(__name__)


def normalize_umi_sequence(raw_umi: str, canonical_length: int) -> str:
    """Normalize a variable-length UMI to fixed ``canonical_length`` using pure ACGT bases.

    Canonical-length UMIs (``len(raw_umi) == canonical_length``) are returned
    unchanged, guaranteeing zero loss or collision of canonical molecules.
    Shorter deletion-indel UMIs receive a deterministic, suffix-disjoint ACGT
    padding code so distinct deletion lengths (e.g. 10 nt vs 11 nt) land in
    disjoint subspaces and remain injective within each length class while
    avoiding non-ACGT symbols rejected by STARsolo/UMI-tools/BAM consumers.
    Longer insertion-indel UMIs are deterministically truncated to their 5'
    ``canonical_length`` prefix.

    Args:
        raw_umi: Observed UMI substring extracted ahead of the downstream anchor.
        canonical_length: Fixed output width expected by downstream consumers.

    Returns:
        Normalized pure-ACGT UMI string of length ``canonical_length``.
    """
    obs_len = len(raw_umi)
    if obs_len == canonical_length:
        return raw_umi
    if obs_len > canonical_length:
        return raw_umi[:canonical_length]

    pad_len = canonical_length - obs_len
    if pad_len == 1:
        return raw_umi + "C"
    if pad_len == 2:
        return raw_umi + "GT"
    if pad_len == 3:
        return raw_umi + "AGA"
    prefix = ("TC" * ((pad_len + 1) // 2))[: pad_len - 1]
    return raw_umi + prefix + "G"


def _anchor_substitution_distance(
    seq: str,
    start: int,
    motif: str,
    max_errors: int,
) -> int | None:
    """Return ungapped substitution distance to ``motif`` at ``seq[start:]``, or None.

    Treats ``N`` in the read as a zero-cost wildcard and requires at least
    ``min(len(motif), max(4, len(motif) - max_errors))`` bases of motif overlap
    before the end of the read. Ungapped matching ensures an indel inside the
    upstream UMI shifts ``start`` cleanly rather than being absorbed as a leading
    gap inside the downstream anchor motif.
    """
    avail = len(seq) - start
    motif_len = len(motif)
    min_overlap = min(motif_len, max(4, motif_len - max_errors))
    if avail < min_overlap:
        return None

    cmp_len = min(motif_len, avail)
    errors = 0
    for idx in range(cmp_len):
        ch = seq[start + idx]
        if ch != motif[idx] and ch != "N":
            errors += 1
            if errors > max_errors:
                return None
    return errors


def locate_variable_umi_end(
    seq: str,
    umi_start: int,
    min_umi_length: int,
    max_umi_length: int,
    canonical_length: int,
    *,
    right_anchor_motif: str | None = None,
    max_anchor_errors: int = 2,
    anchor_base: str | None = None,
    anchor_min_run: int = 3,
) -> int | None:
    """Locate the 3' end coordinate of a variable-length UMI in ``seq``.

    Evaluates candidate UMI lengths ``L`` in ``[min_umi_length, max_umi_length]``
    against the downstream anchor (either an explicit adapter/Tn5 ME motif or a
    homopolymer tract). Ties in anchor match quality break toward
    ``canonical_length`` first so canonical molecules suffer zero displacement.

    Args:
        seq: Full R1 sequence.
        umi_start: 0-based start coordinate of the UMI.
        min_umi_length: Minimum allowed UMI length.
        max_umi_length: Maximum allowed UMI length.
        canonical_length: Nominal UMI width preferred on tie-break.
        right_anchor_motif: Downstream primer/adapter sequence (e.g. Tn5 ME).
        max_anchor_errors: Maximum substitutions tolerated in ``right_anchor_motif``.
        anchor_base: Downstream homopolymer base when anchoring on a homopolymer.
        anchor_min_run: Minimum homopolymer run required when anchoring on ``anchor_base``.

    Returns:
        Exclusive 0-based ``umi_end`` coordinate in ``seq``, or ``None`` when no
        candidate length presents a valid downstream anchor.
    """
    max_feasible_len = min(max_umi_length, len(seq) - umi_start)
    if max_feasible_len < min_umi_length:
        return None

    if right_anchor_motif is not None:
        best_rank: tuple[int, int, int] | None = None
        best_end: int | None = None
        for cand_len in range(min_umi_length, max_feasible_len + 1):
            cand_end = umi_start + cand_len
            dist = _anchor_substitution_distance(
                seq, cand_end, right_anchor_motif, max_anchor_errors
            )
            if dist is None:
                continue
            rank = (dist, abs(cand_len - canonical_length), cand_len)
            if best_rank is None or rank < best_rank:
                best_rank = rank
                best_end = cand_end
        return best_end

    if anchor_base is not None:
        # Prefer canonical length when a valid homopolymer tract begins cleanly there,
        # otherwise take the closest boundary presenting >= anchor_min_run anchor bases.
        best_rank_hp: tuple[int, int] | None = None
        best_end_hp: int | None = None
        for cand_len in range(min_umi_length, max_feasible_len + 1):
            cand_end = umi_start + cand_len
            run_len = homopolymer_run_length(seq, cand_end, anchor_base)
            if run_len < anchor_min_run:
                continue
            # Prefer boundaries where the preceding UMI base is not already inside the run.
            inside_run_penalty = 1 if (cand_end > umi_start and seq[cand_end - 1] == anchor_base) else 0
            rank_hp = (inside_run_penalty, abs(cand_len - canonical_length))
            if best_rank_hp is None or rank_hp < best_rank_hp:
                best_rank_hp = rank_hp
                best_end_hp = cand_end
        return best_end_hp

    return None


class UmiExtractor:
    """Extracts fixed-length UMIs from an annotated R1 FASTQ using its chemistry.

    The extractor is a thin wrapper mirroring the barcode extractor pattern: it
    resolves the chemistry, works out which recorded anchor the UMI is measured
    from, and streams the reads once to write the annotated UMI FASTQ and the
    stats report.
    """

    def __init__(
        self,
        fastq_file: str,
        chemistry_name: str,
        *,
        min_umi_length: int | None = None,
        max_umi_length: int | None = None,
        canonical_umi_length: int | None = None,
        right_anchor_motif: str | None = None,
        max_anchor_errors: int = 2,
    ) -> None:
        """Resolve the chemistry and derive the UMI extraction parameters.

        Args:
            fastq_file: Path to the annotated R1 FASTQ (produced by barcode
                extraction, carrying the anchor's position tag).
            chemistry_name: Name of the chemistry describing the read layout.
            min_umi_length: Optional minimum observed UMI length for anchor-aware
                pre-IVT oligo indel rescue (e.g. ``10``). Defaults to fixed width.
            max_umi_length: Optional maximum observed UMI length for anchor-aware
                pre-IVT oligo indel rescue (e.g. ``13``). Defaults to fixed width.
            canonical_umi_length: Target fixed UMI tag width after deterministic
                normalization (defaults to ``umi.length``, e.g. ``12``).
            right_anchor_motif: Optional downstream adapter/Tn5 ME sequence motif
                used to locate variable-length UMI boundaries.
            max_anchor_errors: Maximum substitutions tolerated when matching
                ``right_anchor_motif``.

        Raises:
            ValueError: If the chemistry is unknown, declares no UMI component,
                places no recorded anchor 5' of that UMI at a fixed distance, or
                if variable-length bounds are invalid.
        """
        self.fastq = FastqFile(fastq_file)
        self.chemistry_name = chemistry_name
        self.chemistry = ChemistryFactory.get_chemistry(chemistry_name)

        if not self.chemistry.supports_umi_extraction():
            raise ValueError(f"chemistry '{chemistry_name}' declares no UMI component")

        umi = self.chemistry.umi_component()
        located = self.chemistry.resolve_anchor_offset(umi)

        canonical_len = canonical_umi_length if canonical_umi_length is not None else umi.length
        min_len = min_umi_length if min_umi_length is not None else canonical_len
        max_len = max_umi_length if max_umi_length is not None else canonical_len

        if canonical_len < 1 or min_len < 1 or max_len < min_len:
            raise ValueError(
                f"Invalid UMI length bounds: min={min_len}, max={max_len}, "
                f"canonical={canonical_len}"
            )
        if max_anchor_errors < 0:
            raise ValueError(f"max_anchor_errors must be non-negative, got {max_anchor_errors}")

        self.umi_name = umi.name
        self.umi_pos_key = umi.position_key
        self.umi_length = canonical_len
        self.min_umi_length = min_len
        self.max_umi_length = max_len
        self.is_variable_length = min_len != max_len
        self.max_anchor_errors = max_anchor_errors
        self.anchor_pos_key = located.position_key
        self.umi_offset = located.offset

        # Diagnostic in fixed-width mode; also used as fallback anchor in variable-length
        # mode when no explicit sequence motif is supplied or declared on the neighbour.
        right = self.chemistry.umi_right_anchor()
        self.anchor_base = right.homopolymer_base if right is not None else None
        self.anchor_min_run = right.min_run if (right is not None and right.min_run) else 3

        resolved_motif = (
            right_anchor_motif.upper()
            if right_anchor_motif is not None
            else (right.sequence.upper() if (right is not None and right.sequence) else None)
        )
        self.right_anchor_motif = resolved_motif

        if self.is_variable_length and self.right_anchor_motif is None and self.anchor_base is None:
            raise ValueError(
                f"Variable-length UMI extraction ({min_len}..{max_len}) requires either "
                "right_anchor_motif or a chemistry right anchor."
            )

        self.barcode_names = [
            component.name
            for component in self.chemistry.read_structure.get_components_by_type(
                ReadComponentType.BARCODE
            )
        ]

    def validate_header(self, ann: ReadAnnotation) -> None:
        """Validate that an annotated read carries the tags this chemistry needs.

        Checks the first annotated read against the supplied chemistry: it must
        carry the anchor position tag the UMI is measured from, and a value tag
        for every barcode component. This is the stage's only agreement check
        between the chemistry it was given and the FASTQ it was pointed at.
        Everything after it succeeds unconditionally, so without this a
        three-barcode chemistry run against reads annotated with two would
        complete normally and emit UMIs cut from the wrong coordinate.

        Args:
            ann: The parsed header of the first annotated read.

        Raises:
            ValueError: When an expected tag is absent from the header.
        """
        required = [self.anchor_pos_key, *self.barcode_names]
        missing = [key for key in required if ann.get(key) is None]
        if missing:
            raise ValueError(
                f"Annotated read '{ann.read_id}' is missing expected tag(s) {missing} "
                f"for chemistry '{self.chemistry_name}'. The annotated FASTQ may have "
                "been produced with a different chemistry."
            )

    def extract_umis(self, output_dir: str = ".", prefix: str | None = None) -> UmiExtractionStats:
        """Stream the reads, annotate the extracted UMI and write the output files.

        Args:
            output_dir: Directory for the generated files.
            prefix: Prefix for the generated files (default: derived from the
                input filename).

        Returns:
            The reconciling :class:`UmiExtractionStats` for the run.

        Raises:
            ValueError: If the first read's header does not match the supplied
                chemistry.
        """
        log.info(f"Extracting UMIs from {self.fastq.filename}...")

        prefix = prefix or get_prefix(self.fastq.filename)
        output_path = Path(output_dir)
        umi_fastq_path = output_path / f"{prefix}.r1_umi.fastq.gz"
        umi_stats_path = output_path / f"{prefix}.umi_stats.txt"

        total = 0
        accepted = 0
        missing_left_anchor = 0
        truncated = 0
        unmatched_right_anchor = 0
        run_counts: Counter[int] = Counter()
        observed_length_counts: Counter[int] = Counter()

        # Validate the first read's header against the chemistry before writing
        # anything, so a chemistry / FASTQ mismatch fails fast with a clear error
        # rather than producing a full output file cut from a wrong coordinate.
        reads = self.fastq.open_read_iterator(as_string=True)
        first_read = next(reads, None)
        if first_read is not None:
            self.validate_header(ReadAnnotation.parse(first_read[0]))
            reads = chain([first_read], reads)

        with GzipFile(str(umi_fastq_path)).open_write_stream() as umi_stream:
            for name, seq, qual, *_ in reads:
                total += 1
                ann = ReadAnnotation.parse(name)

                pos = ann.get(self.anchor_pos_key)
                if pos is None:
                    missing_left_anchor += 1
                    continue

                umi_start = parse_span(pos)[1] + self.umi_offset
                if not self.is_variable_length:
                    umi_end = umi_start + self.umi_length
                    if umi_end > len(seq):
                        # The read ends inside the UMI, so the fixed-length slice
                        # does not exist. Taking a short one would emit a UMI whose
                        # length silently disagrees with every other read's.
                        truncated += 1
                        continue
                    umi_tag = seq[umi_start:umi_end]
                else:
                    if umi_start + self.min_umi_length > len(seq):
                        truncated += 1
                        continue
                    var_end = locate_variable_umi_end(
                        seq,
                        umi_start,
                        self.min_umi_length,
                        self.max_umi_length,
                        self.umi_length,
                        right_anchor_motif=self.right_anchor_motif,
                        max_anchor_errors=self.max_anchor_errors,
                        anchor_base=self.anchor_base,
                        anchor_min_run=self.anchor_min_run,
                    )
                    if var_end is None:
                        unmatched_right_anchor += 1
                        continue
                    umi_end = var_end
                    raw_umi = seq[umi_start:umi_end]
                    observed_length_counts[len(raw_umi)] += 1
                    umi_tag = normalize_umi_sequence(raw_umi, self.umi_length)

                ann.set(self.umi_name, umi_tag)
                ann.set(self.umi_pos_key, format_span(umi_start, umi_end))
                FastqFile.write_read(umi_stream, ann.render(), seq, qual)

                accepted += 1
                if self.anchor_base is not None:
                    # umi_end is also where the chemistry says the anchor run
                    # begins, and it is the same coordinate target assignment
                    # recomputes from the chemistry rather than reading back.
                    run_counts[homopolymer_run_length(seq, umi_end, self.anchor_base)] += 1

        stats = UmiExtractionStats(
            total_reads=total,
            accepted=accepted,
            missing_left_anchor=missing_left_anchor,
            truncated=truncated,
            umi_length=self.umi_length,
            homopolymer_base=self.anchor_base,
            homopolymer_run_counts=dict(run_counts),
            min_umi_length=self.min_umi_length if self.is_variable_length else None,
            max_umi_length=self.max_umi_length if self.is_variable_length else None,
            unmatched_right_anchor=unmatched_right_anchor,
            observed_length_counts=dict(observed_length_counts),
        )

        with umi_stats_path.open("w") as report_file:
            report_file.write(stats.get_report())

        # The anchor-run payload is None for a chemistry with no homopolymer neighbour
        # to measure, and the writer skips it rather than emitting an empty chart.
        write_mqc_payloads(
            output_path,
            prefix,
            [
                stats.to_mqc_general_stats(prefix),
                stats.to_mqc_breakdown(prefix),
                stats.to_mqc_anchor_run(prefix),
            ],
        )

        log.info(f"Extracted UMIs for {accepted}/{total} reads")
        return stats
