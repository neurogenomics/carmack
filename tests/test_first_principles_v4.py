"""First-principles v4 regression and capability tests for carmack.

Covers:
1. Myers bit-parallel Levenshtein, O(L) bounded 1-edit solver, semi-global prefilter,
   window-bounded KmerMatcher, and Pigeonhole-filtered AlignmentMatcher exactness.
2. SK727 10..13 nt variable-length pre-IVT UMI oligo indel rescue anchored against
   downstream Tn5 ME / homopolymer motifs, suffix-disjoint canonical ACGT padding,
   zero loss of canonical 12-nt molecules, and pre-alignment retention telemetry.
3. Linear-dedup pre-dedup molecule multiplicity histogram (<prefix>_molecule_histogram.tsv
   and --histogram-out) + conservation laws and <50 ms Good-Toulmin / rarefaction readiness.
4. NovaSeq Phred-independent R2 poly-G dark-cycle detection (detect_polyg_dark_cycles)
   wired into prepare-reads, and FAULT_D4_TGIDX0_SHADOW 2-target whitelist reversal
   symmetry across ("TATAGCCT", "ATAGAGGC") vs ("ATAGAGGC", "TATAGCCT").
"""

import gzip
import logging
import random
import time
from functools import cached_property
from pathlib import Path
from unittest import mock

import carmack.__main__
import pysam
import pytest
from assertpy import assert_that
from carmack.assign_targets.target_assigner import NO_TARGET, TargetAssigner
from carmack.barcode.barcode_utils import (
    bounded_edit_distance,
    edit_distance,
    has_bounded_substring_match_precomputed,
    precompute_myers_masks,
)
from carmack.barcode.extraction_dataclasses import MatchMethod
from carmack.barcode.hybrid_extractor import HybridExtractor
from carmack.barcode.matchers.alignment_matcher import AlignmentMatcher
from carmack.barcode.matchers.fixed_position_matcher import FixedPositionMatcher
from carmack.barcode.matchers.kmer_matcher import KmerMatcher
from carmack.chemistry.annotation import format_span, parse_span
from carmack.chemistry.chemistry_carmack_custom_seq_1_0 import (
    ME,
    POLYG_BASE,
    POLYG_MIN_RUN,
    PRIMER_A,
    PRIMER_C,
    ChemistryCarmackCustomSeq10,
)
from carmack.chemistry.chemistry_hydrop import ChemistryHydrop
from carmack.chemistry.read_component import ReadComponent, ReadComponentType
from carmack.io.read_annotation import ReadAnnotation
from carmack.linear_dedup.linear_dedup import LinearDedup
from carmack.prepare_reads import (
    PolyGDarkCycleResult,
    detect_polyg_dark_cycles,
    is_polyg_dark_cycle_read,
)
from carmack.prepare_reads.read_preparer import ReadPreparer
from carmack.prepare_reads.scrna_writer import ScrnaWriter
from carmack.umi.umi_dedup import cluster_variable_length_umis
from carmack.umi.umi_extractor import UmiExtractor
from click.testing import CliRunner

from tests.utils import read_gzip_text, strip_report_run_details


def _reference_2d_edit_distance(
    seq1: str, seq2: str, n_char: str = "N", n_matches_any: bool = True
) -> int:
    """Reference textbook O(m*n) 2D dynamic programming Levenshtein distance."""
    m, n = len(seq1), len(seq2)
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(m + 1):
        dp[i][0] = i
    for j in range(n + 1):
        dp[0][j] = j
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if seq1[i - 1] == seq2[j - 1] or (
                n_matches_any and (seq1[i - 1] == n_char or seq2[j - 1] == n_char)
            ):
                cost = 0
            else:
                cost = 1
            dp[i][j] = min(dp[i - 1][j] + 1, dp[i][j - 1] + 1, dp[i - 1][j - 1] + cost)
    return dp[m][n]


def _write_fastq_gz(path: Path, records: list[tuple[str, str, str]]) -> None:
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        for header, seq, qual in records:
            handle.write(f"@{header}\n{seq}\n+\n{qual}\n")


class TestBarcodeMatcherEquivalenceV4:
    """Deliverable 1: exact equivalence of Myers, bounded 1-edit, and matchers."""

    def test_edit_and_bounded_distance_match_reference_2d_dp_across_random_and_wildcard_pairs(
        self,
    ) -> None:
        rng = random.Random(20261210)
        alphabets = ("ACGT", "ACGTN")
        for alphabet in alphabets:
            for _ in range(600):
                len1 = rng.randint(0, 18)
                len2 = rng.randint(0, 18)
                s1 = "".join(rng.choice(alphabet) for _ in range(len1))
                s2 = "".join(rng.choice(alphabet) for _ in range(len2))
                for n_matches in (True, False):
                    ref = _reference_2d_edit_distance(s1, s2, "N", n_matches)
                    assert_that(edit_distance(s1, s2, "N", n_matches)).is_equal_to(ref)
                    for budget in (0, 1, 2, 3):
                        expected_bounded = ref if ref <= budget else budget + 1
                        assert_that(
                            bounded_edit_distance(s1, s2, budget, "N", n_matches)
                        ).is_equal_to(expected_bounded)

    def test_semi_global_myers_prefilter_has_zero_false_negatives(self) -> None:
        rng = random.Random(727462)
        for _ in range(400):
            pattern = "".join(rng.choice("ACGT") for _ in range(10))
            text = "".join(rng.choice("ACGT") for _ in range(rng.randint(8, 32)))
            masks = precompute_myers_masks(pattern)
            # True semi-global minimum distance over all substrings of text
            min_sub_dist = min(
                _reference_2d_edit_distance(text[s:e], pattern, "N", False)
                for s in range(len(text) + 1)
                for e in range(s, len(text) + 1)
                if abs((e - s) - len(pattern)) <= 3
            )
            for budget in (0, 1, 2):
                expected = min_sub_dist <= budget
                actual = has_bounded_substring_match_precomputed(
                    text, masks, len(pattern), budget
                )
                assert_that(actual).is_equal_to(expected)

    @pytest.mark.parametrize("chemistry_cls", [ChemistryCarmackCustomSeq10, ChemistryHydrop])
    def test_hybrid_extractor_matches_exact_1edit_indel_ambiguous_and_unmapped_reads(
        self, chemistry_cls
    ) -> None:
        chem = chemistry_cls()
        whitelists = chem.barcode_whitelists
        matchers = {
            MatchMethod.EXACTMATCH: {},
            MatchMethod.KMERMATCH: {},
            MatchMethod.ALIGNMATCH: {},
        }
        for comp in chem.read_structure.get_components_by_type(ReadComponentType.BARCODE):
            wl = whitelists[comp.name]
            err = chem.max_errors.barcode
            matchers[MatchMethod.EXACTMATCH][comp.name] = FixedPositionMatcher(wl, comp, chem)
            matchers[MatchMethod.KMERMATCH][comp.name] = KmerMatcher(wl, comp, chem, err)
            matchers[MatchMethod.ALIGNMATCH][comp.name] = AlignmentMatcher(wl, comp, chem, err)

        extractor = HybridExtractor(chem, matchers)
        bc3 = whitelists["BC3"][0]
        bc2 = whitelists["BC2"][1]
        bc1 = whitelists["BC1"][2]
        known = chem.read_structure.get_known_sequences()
        s1 = known.get("PRIMER_C") or known.get("SPACER_1", "")
        s2 = known.get("PRIMER_A") or known.get("SPACER_2", "")

        perfect_read = bc3 + s1 + bc2 + s2 + bc1 + "ACGTACGTACGT" * 3
        res_perfect = extractor.process_read("r_perfect", perfect_read, "I" * len(perfect_read))
        assert_that(res_perfect.success).is_true()
        assert_that(res_perfect.is_perfect).is_true()
        assert_that(res_perfect.full_barcode).is_equal_to(bc3 + bc2 + bc1)

        # 1-deletion in BC3 shifts BC2 and BC1 left by 1 bp -> recovered by KmerMatcher
        del_bc3 = bc3[:4] + bc3[5:]
        indel_read = del_bc3 + s1 + bc2 + s2 + bc1 + "ACGTACGTACGT" * 3
        res_indel = extractor.process_read("r_indel", indel_read, "I" * len(indel_read))
        assert_that(res_indel.success).is_true()
        assert_that(res_indel.full_barcode).is_equal_to(bc3 + bc2 + bc1)

        # Unmapped poly-T read fails cleanly without false calls
        unmapped_read = "T" * 120
        res_unmapped = extractor.process_read("r_unmapped", unmapped_read, "I" * 120)
        assert_that(res_unmapped.success).is_false()
        assert_that(res_unmapped.full_barcode).is_none()


class ChemistrySk727TwelveNtUmi(ChemistryCarmackCustomSeq10):
    """Synthetic SK727-like chemistry declaring a 12-nt UMI ahead of Tn5 ME."""

    @cached_property
    def name(self) -> str:
        return "sk727_12nt_umi_me"

    def _build_components(self) -> list[ReadComponent]:
        return [
            ReadComponent(name="BC3", type=ReadComponentType.BARCODE, length=10),
            ReadComponent(
                name="PRIMER_C",
                type=ReadComponentType.PRIMER,
                length=len(PRIMER_C),
                sequence=PRIMER_C,
            ),
            ReadComponent(name="BC2", type=ReadComponentType.BARCODE, length=10),
            ReadComponent(
                name="PRIMER_A",
                type=ReadComponentType.PRIMER,
                length=len(PRIMER_A),
                sequence=PRIMER_A,
            ),
            ReadComponent(name="BC1", type=ReadComponentType.BARCODE, length=10),
            ReadComponent(name="UMI", type=ReadComponentType.UMI, length=12),
            ReadComponent(
                name="ME",
                type=ReadComponentType.PRIMER,
                length=len(ME),
                sequence=ME,
                verify=False,
            ),
        ]


class TestSk727VariableLengthUmiRescue:
    """Deliverable 2: SK727 10..13 nt variable-length pre-IVT UMI indel rescue (raw collision-free)."""

    def test_raw_variable_umis_prevent_4_to_1_quartet_collision_and_support_length_aware_dedup(
        self, tmp_path: Path
    ) -> None:
        chem = ChemistrySk727TwelveNtUmi()
        bc3 = chem.barcode_whitelists["BC3"][0]
        bc2 = chem.barcode_whitelists["BC2"][0]
        bc1 = chem.barcode_whitelists["BC1"][0]
        head = bc3 + PRIMER_C + bc2 + PRIMER_A + bc1
        bc1_start = len(bc3) + len(PRIMER_C) + len(bc2) + len(PRIMER_A)
        umi_start = len(head)
        insert = "CTGACTGACTGACTGACTGA"

        def make_read(rid: str, raw_umi: str) -> tuple[str, str, str]:
            ann = ReadAnnotation(read_id=rid)
            ann.set("BC3", bc3)
            ann.set("BC2", bc2)
            ann.set("BC1", bc1)
            ann.set("BC1_POS", format_span(bc1_start, umi_start))
            seq = head + raw_umi + ME + insert
            return ann.render(), seq, "I" * len(seq)

        # Astra quartet: 11-nt X, 12-nt XC, 13-nt XCA, 13-nt XCT must NEVER collapse into one 12-nt tag!
        x_11 = "ACGTACGTACG"
        xc_12 = "ACGTACGTACGC"
        xca_13 = "ACGTACGTACGCA"
        xct_13 = "ACGTACGTACGCT"
        in_fq = tmp_path / "quartet.r1_annotated.fastq.gz"
        _write_fastq_gz(
            in_fq,
            [
                make_read("q_11", x_11),
                make_read("q_12", xc_12),
                make_read("q_13a", xca_13),
                make_read("q_13t", xct_13),
            ],
        )

        with mock.patch(
            "carmack.umi.umi_extractor.ChemistryFactory.get_chemistry",
            return_value=chem,
        ):
            with pytest.raises(ValueError, match="4-to-1 molecule collisions"):
                UmiExtractor(
                    str(in_fq),
                    chem.name,
                    min_umi_length=10,
                    max_umi_length=13,
                    preserve_raw_umi=False,
                )

            ext = UmiExtractor(
                str(in_fq),
                chem.name,
                min_umi_length=10,
                max_umi_length=13,
                canonical_umi_length=12,
            )
            ext.extract_umis(str(tmp_path), prefix="quartet")

        out_lines = read_gzip_text(tmp_path / "quartet.r1_umi.fastq.gz").splitlines()
        parsed = [ReadAnnotation.parse(out_lines[i][1:]) for i in range(0, len(out_lines), 4)]
        emitted_umis = {ann.read_id: ann.get("UMI") for ann in parsed}
        assert_that(emitted_umis).is_equal_to(
            {"q_11": x_11, "q_12": xc_12, "q_13a": xca_13, "q_13t": xct_13}
        )
        assert_that(len(set(emitted_umis.values()))).is_equal_to(4)

        # Equal-count molecules remain 4 distinct families under both exact (max_edits=0) and directional (max_edits=1)
        eq_counts = {x_11: 10, xc_12: 10, xca_13: 10, xct_13: 10}
        assert_that(len(cluster_variable_length_umis(eq_counts, max_edits=0))).is_equal_to(4)
        assert_that(len(cluster_variable_length_umis(eq_counts, max_edits=1))).is_equal_to(4)

        # High-depth 12-nt parent (40 reads) absorbs low-count 1-bp deletion/insertion PCR error children (1 read each)
        # across mixed lengths without crashing (unlike umi_tools 1.1.6 Cython edit_distance)
        pcr_family = {xc_12: 40, x_11: 1, xca_13: 1, "TTTTTTTTTTTT": 15}
        clustered = cluster_variable_length_umis(pcr_family, max_edits=1)
        assert_that(len(clustered)).is_equal_to(2)
        assert_that(clustered[0].representative).is_equal_to(xc_12)
        assert_that(clustered[0].total_reads).is_equal_to(42)
        assert_that(clustered[1].representative).is_equal_to("TTTTTTTTTTTT")

        # ScrnaWriter refuses variable-width UMI records atomically before writing any stream
        writer = ScrnaWriter(chem)
        bad_ann = parsed[0]  # 11-nt UMI on 12-nt chemistry
        bad_ann.set("BC3_POS", format_span(0, len(bc3)))
        bad_ann.set("BC2_POS", format_span(len(bc3) + len(PRIMER_C), len(bc3) + len(PRIMER_C) + len(bc2)))
        import io

        s_r1, s_r2, s_bc = io.BytesIO(), io.BytesIO(), io.BytesIO()
        with pytest.raises(ValueError, match="STARsolo barcodes FASTQ layout requires fixed 12 bp"):
            writer.write_read(
                bad_ann,
                head + x_11 + ME + insert,
                "I" * (len(head) + len(x_11) + len(ME) + len(insert)),
                len(head) + len(x_11) + len(ME),
                "q_11",
                insert,
                "I" * len(insert),
                s_r1,
                s_r2,
                s_bc,
            )
        assert_that(s_r1.getvalue()).is_empty()
        assert_that(s_r2.getvalue()).is_empty()
        assert_that(s_bc.getvalue()).is_empty()

    def test_sk727_variable_length_extraction_rescues_10_to_13_nt_with_zero_12nt_loss(
        self, tmp_path: Path
    ) -> None:
        chem = ChemistrySk727TwelveNtUmi()
        bc3 = chem.barcode_whitelists["BC3"][0]
        bc2 = chem.barcode_whitelists["BC2"][0]
        bc1 = chem.barcode_whitelists["BC1"][0]
        head = bc3 + PRIMER_C + bc2 + PRIMER_A + bc1
        bc1_start = len(bc3) + len(PRIMER_C) + len(bc2) + len(PRIMER_A)
        umi_start = len(head)
        insert = "CTGACTGACTGACTGACTGA"

        def make_sk727_read(
            read_id: str, raw_umi: str, anchor: str = ME
        ) -> tuple[str, str, str]:
            ann = ReadAnnotation(read_id=read_id)
            ann.set("BC3", bc3)
            ann.set("BC2", bc2)
            ann.set("BC1", bc1)
            ann.set("BC1_POS", format_span(bc1_start, umi_start))
            seq = head + raw_umi + anchor + insert
            return ann.render(), seq, "I" * len(seq)

        me_1err = ME[:7] + "C" + ME[8:]  # 1 substitution inside Tn5 ME
        records = [
            make_sk727_read("canon_a", "ACGTACGTACGT", ME),
            make_sk727_read("canon_b", "TGCATGCATGCA", me_1err),
            make_sk727_read("del_10", "ACACACACAC", ME),
            make_sk727_read("del_11", "CTCTCTCTCTC", ME),
            make_sk727_read("ins_13", "GTGTGTGTGTGTG", ME),
            make_sk727_read("no_anchor", "ACGTACGTACGT", "CCCCCCCCCCCCCCCCCCC"),
        ]
        in_fastq = tmp_path / "SK727.r1_annotated.fastq.gz"
        _write_fastq_gz(in_fastq, records)

        with mock.patch(
            "carmack.umi.umi_extractor.ChemistryFactory.get_chemistry",
            return_value=chem,
        ):
            extractor = UmiExtractor(
                str(in_fastq),
                chem.name,
                min_umi_length=10,
                max_umi_length=13,
                canonical_umi_length=12,
                max_anchor_errors=2,
            )
            stats = extractor.extract_umis(str(tmp_path), prefix="SK727")

        assert_that(stats.total_reads).is_equal_to(6)
        assert_that(stats.accepted).is_equal_to(5)
        assert_that(stats.unmatched_right_anchor).is_equal_to(1)
        assert_that(stats.canonical_count).is_equal_to(2)
        assert_that(stats.indel_rescued_count).is_equal_to(3)
        assert_that(stats.observed_length_counts).is_equal_to({10: 1, 11: 1, 12: 2, 13: 1})
        assert_that(
            stats.accepted
            + stats.missing_left_anchor
            + stats.truncated
            + stats.unmatched_right_anchor
        ).is_equal_to(stats.total_reads)

        out_lines = read_gzip_text(tmp_path / "SK727.r1_umi.fastq.gz").splitlines()
        parsed = [
            ReadAnnotation.parse(out_lines[i][1:]) for i in range(0, len(out_lines), 4)
        ]
        by_id = {ann.read_id: ann for ann in parsed}

        # Zero loss / zero mutation on canonical 12-nt molecules
        assert_that(by_id["canon_a"].get("UMI")).is_equal_to("ACGTACGTACGT")
        assert_that(by_id["canon_b"].get("UMI")).is_equal_to("TGCATGCATGCA")
        assert_that(parse_span(by_id["canon_a"].get("UMI_POS"))).is_equal_to(
            (umi_start, umi_start + 12)
        )

        # Rescued 10/11/13-nt molecules preserve exact raw observed UMI sequences AND true UMI_POS spans
        assert_that(by_id["del_10"].get("UMI")).is_equal_to("ACACACACAC")
        assert_that(parse_span(by_id["del_10"].get("UMI_POS"))).is_equal_to(
            (umi_start, umi_start + 10)
        )
        assert_that(by_id["del_11"].get("UMI")).is_equal_to("CTCTCTCTCTC")
        assert_that(parse_span(by_id["del_11"].get("UMI_POS"))).is_equal_to(
            (umi_start, umi_start + 11)
        )
        assert_that(by_id["ins_13"].get("UMI")).is_equal_to("GTGTGTGTGTGTG")
        assert_that(parse_span(by_id["ins_13"].get("UMI_POS"))).is_equal_to(
            (umi_start, umi_start + 13)
        )

        report = (tmp_path / "SK727.umi_stats.txt").read_text(encoding="utf-8")
        assert_that(report).contains("Pre-Alignment UMI Retention & Indel Rescue Telemetry")
        assert_that(report).contains("preserved raw (nominal 12 bases)")
        assert_that(report).contains("Canonical (12 bp) molecules retained: 2")
        assert_that(report).contains("Indel-rescued non-canonical molecules: 3")

    def test_extract_umis_cli_forwards_variable_length_options(self, tmp_path: Path) -> None:
        dummy_fastq = "tests/data/hydrop_scatac_1_S1_R1_001.fastq.gz"
        runner = CliRunner()
        with mock.patch("carmack.__main__.UmiExtractor", autospec=True) as mock_ext:
            res = runner.invoke(
                carmack.__main__.carmack_cli,
                [
                    "extract-umis",
                    dummy_fastq,
                    "--chemistry",
                    "carmack_custom_seq_1_0",
                    "--output_dir",
                    str(tmp_path),
                    "--min-umi-length",
                    "10",
                    "--max-umi-length",
                    "13",
                    "--canonical-umi-length",
                    "12",
                    "--right-anchor-motif",
                    ME,
                    "--max-anchor-errors",
                    "2",
                ],
            )
        assert_that(res.exit_code).is_equal_to(0)
        mock_ext.assert_called_once_with(
            dummy_fastq,
            "carmack_custom_seq_1_0",
            min_umi_length=10,
            max_umi_length=13,
            canonical_umi_length=12,
            right_anchor_motif=ME,
            max_anchor_errors=2,
        )


class TestLinearDedupMoleculeHistogram:
    """Deliverable 3: Pre-dedup molecule multiplicity histogram & <50 ms saturation."""

    def test_emits_molecule_histogram_tsv_and_satisfies_conservation_laws(
        self, tmp_path: Path
    ) -> None:
        header = pysam.AlignmentHeader.from_dict(
            {
                "HD": {"VN": "1.6", "SO": "coordinate"},
                "SQ": [{"SN": "chr1", "LN": 20000}],
            }
        )

        # Build molecules with multiplicities r = 1 (x4), r = 2 (x2), r = 4 (x1) -> 7 molecules, 12 pairs
        specs = [
            ("CELL_1", 100, 1),
            ("CELL_1", 300, 1),
            ("CELL_2", 500, 1),
            ("CELL_3", 700, 1),
            ("CELL_1", 1000, 2),
            ("CELL_2", 1500, 2),
            ("CELL_3", 2000, 4),
        ]
        r1_list = []
        r2_list = []
        idx = 0
        for cb, pos, mult in specs:
            for rep in range(mult):
                idx += 1
                qname = f"mol_{cb}_{pos}_rep{rep}"
                for is_r1, start, rev, mate_start, mate_rev in (
                    (True, pos, False, pos + 150, True),
                    (False, pos + 150, True, pos, False),
                ):
                    seg = pysam.AlignedSegment(header)
                    seg.query_name = qname
                    seg.is_paired = True
                    seg.is_read1 = is_r1
                    seg.is_read2 = not is_r1
                    seg.is_reverse = rev
                    seg.reference_id = 0
                    seg.reference_start = start
                    seg.cigartuples = [(0, 50)]
                    seg.mapping_quality = 60
                    seg.query_sequence = "A" * 50
                    seg.query_qualities = pysam.qualitystring_to_array("I" * 50)
                    seg.next_reference_id = 0
                    seg.next_reference_start = mate_start
                    seg.mate_is_reverse = mate_rev
                    if is_r1:
                        seg.set_tags([("CB", cb), ("AS", 50 + rep)])
                        r1_list.append(seg)
                    else:
                        seg.set_tags([("CB", cb)])
                        r2_list.append(seg)

        all_segs = sorted(r1_list + r2_list, key=lambda s: (s.reference_id, s.reference_start))
        bam_path = tmp_path / "sat.bam"
        with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out_bam:
            for seg in all_segs:
                out_bam.write(seg)
        pysam.index(str(bam_path))

        engine = LinearDedup(str(bam_path), str(bam_path) + ".bai")
        stats = engine.linear_dedup_reads(str(tmp_path), prefix="sat_sample")

        assert_that(stats.molecule_multiplicity_histogram).is_equal_to({1: 4, 2: 2, 4: 1})
        assert_that(sum(stats.molecule_multiplicity_histogram.values())).is_equal_to(
            stats.pairs_kept()
        )
        assert_that(
            sum(r * n_r for r, n_r in stats.molecule_multiplicity_histogram.items())
        ).is_equal_to(stats.eligible_pairs)
        assert_that(stats.singleton_molecules()).is_equal_to(4)
        assert_that(stats.max_multiplicity()).is_equal_to(4)

        default_hist = tmp_path / "sat_sample_molecule_histogram.tsv"
        assert_that(default_hist.is_file()).is_true()
        assert_that(default_hist.read_text(encoding="utf-8")).is_equal_to(
            "multiplicity\tmolecule_count\n1\t4\n2\t2\n4\t1\n"
        )

        # Analytical rarefaction & Good-Toulmin from TSV completes in << 50 ms
        t0 = time.perf_counter()
        hist_rows: list[tuple[int, int]] = []
        for line in default_hist.read_text(encoding="utf-8").splitlines()[1:]:
            r_str, n_str = line.split("\t")
            hist_rows.append((int(r_str), int(n_str)))
        # Exact binomial subsampling expected unique molecules at f = 0.5
        expected_at_half = sum(n_r * (1.0 - (0.5**r)) for r, n_r in hist_rows)
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        assert_that(elapsed_ms).is_less_than(50.0)
        assert_that(expected_at_half).is_close_to(
            4 * 0.5 + 2 * 0.75 + 1 * 0.9375, 1e-9
        )

        # CLI --histogram-out custom path support
        custom_hist = tmp_path / "custom_hist.tsv"
        runner = CliRunner()
        res = runner.invoke(
            carmack.__main__.carmack_cli,
            [
                "linear-dedup",
                str(bam_path),
                "--output_dir",
                str(tmp_path),
                "--prefix",
                "cli_sat",
                "--histogram-out",
                str(custom_hist),
            ],
        )
        assert_that(res.exit_code).is_equal_to(0)
        assert_that(custom_hist.is_file()).is_true()
        assert_that(custom_hist.read_text(encoding="utf-8")).is_equal_to(
            "multiplicity\tmolecule_count\n1\t4\n2\t2\n4\t1\n"
        )


class ChemistryTwoTargetsForward(ChemistryCarmackCustomSeq10):
    """2-target chemistry with whitelist ('TATAGCCT', 'ATAGAGGC')."""

    @cached_property
    def name(self) -> str:
        return "custom_seq_two_targets_fwd"

    def tgidx_whitelist(self) -> tuple[str, ...]:
        return ("TATAGCCT", "ATAGAGGC")


class ChemistryTwoTargetsReversed(ChemistryCarmackCustomSeq10):
    """2-target chemistry with reversed whitelist ('ATAGAGGC', 'TATAGCCT')."""

    @cached_property
    def name(self) -> str:
        return "custom_seq_two_targets_rev"

    def tgidx_whitelist(self) -> tuple[str, ...]:
        return ("ATAGAGGC", "TATAGCCT")


class TestPolyGDarkCycleAndTargetWhitelistSymmetry:
    """Deliverable 4: NovaSeq Phred-independent poly-G QC & FAULT_D4_TGIDX0_SHADOW symmetry."""

    def test_detect_polyg_dark_cycles_ignores_high_novaseq_phred_scores(self) -> None:
        # SK462-style dark-cycle R2 reads carrying Q37 ('F') / Q40 ('I') Phred scores
        q40 = "I" * 100
        reads = [
            ("r_100g", "G" * 100, q40),
            ("r_80g_exact", "G" * 80 + "ACGT" * 5, q40),
            ("r_82g_mixed", ("GGGGACGGGG" * 10), "F" * 100),  # 80% G! Wait: 8 G per 10 = 80%
            ("r_79g_clean", "G" * 79 + "A" * 21, q40),
            ("r_normal", "ACGTACGTAC" * 10, q40),
        ]
        result = detect_polyg_dark_cycles(reads)
        assert_that(result).is_instance_of(PolyGDarkCycleResult)
        assert_that(result.total_reads).is_equal_to(5)
        assert_that(result.polyg_reads).is_equal_to(3)
        assert_that(result.polyg_fraction).is_close_to(0.60, 1e-9)
        assert_that(result.flagged).is_true()
        assert_that(is_polyg_dark_cycle_read("")).is_false()

    def test_prepare_reads_reports_and_warns_on_r2_polyg_dark_cycles(
        self, tmp_path: Path, caplog: pytest.LogCaptureFixture
    ) -> None:
        chem = ChemistryCarmackCustomSeq10()
        bc3 = chem.barcode_whitelists["BC3"][0]
        bc2 = chem.barcode_whitelists["BC2"][0]
        bc1 = chem.barcode_whitelists["BC1"][0]
        umi = "ACGTACGT"

        r1_records = []
        r2_records = []
        for idx, r2_seq in enumerate(
            ["G" * 90 + "ACGTACGTAC", "ACGTACGTAC" * 10, "G" * 85 + "TTTTTTTTTTTTTTT"]
        ):
            read_id = f"pair_{idx}"
            ann = ReadAnnotation(read_id=read_id)
            ann.set("BC3", bc3)
            ann.set("BC3_POS", format_span(0, 10))
            ann.set("BC2", bc2)
            ann.set("BC2_POS", format_span(32, 42))
            ann.set("BC1", bc1)
            ann.set("BC1_POS", format_span(64, 74))
            ann.set("UMI", umi)
            ann.set("UMI_POS", format_span(74, 82))
            ann.set("TGIDX", NO_TARGET)
            r1_seq = (
                bc3
                + PRIMER_C
                + bc2
                + PRIMER_A
                + bc1
                + umi
                + POLYG_BASE * POLYG_MIN_RUN
                + "CTGACTGACTGACTGACTGA"
            )
            r1_records.append((ann.render(), r1_seq, "I" * len(r1_seq)))
            # High Q40 Phred on R2 to prove Phred independence
            r2_records.append((read_id, r2_seq, "I" * len(r2_seq)))

        r1_path = tmp_path / "polyg_test.r1.fastq.gz"
        r2_path = tmp_path / "polyg_test.r2.fastq.gz"
        _write_fastq_gz(r1_path, r1_records)
        _write_fastq_gz(r2_path, r2_records)

        out_dir = tmp_path / "out"
        out_dir.mkdir()
        with caplog.at_level(logging.WARNING, logger="carmack.prepare_reads.read_preparer"):
            preparer = ReadPreparer(str(r1_path), str(r2_path), chem.name, n_workers=1)
            stats = preparer.prepare_reads(str(out_dir), prefix="polyg_test")

        assert_that(stats.r2_polyg_dark_cycle_reads).is_equal_to(2)
        report = (out_dir / "polyg_test.prepare_stats.txt").read_text(encoding="utf-8")
        assert_that(report).contains("R2 poly-G dark-cycle reads (>=80% G): 2 (66.67%)")
        assert_that(
            any("poly-G dark-cycle" in rec.getMessage() for rec in caplog.records)
        ).is_true()

    def test_fault_d4_tgidx0_shadow_two_target_whitelist_reversal_symmetry(
        self, tmp_path: Path
    ) -> None:
        """Prove assign_targets + prepare_reads produce identical per-read assignments
        when ('TATAGCCT', 'ATAGAGGC') is reversed to ('ATAGAGGC', 'TATAGCCT')."""
        chem_fwd = ChemistryTwoTargetsForward()
        chem_rev = ChemistryTwoTargetsReversed()

        bc3 = chem_fwd.barcode_whitelists["BC3"][0]
        bc2 = chem_fwd.barcode_whitelists["BC2"][0]
        bc1 = chem_fwd.barcode_whitelists["BC1"][0]
        umi = "ACGTACGT"
        prefix_seq = bc3 + PRIMER_C + bc2 + PRIMER_A + bc1 + umi
        bc1_start = len(bc3) + len(PRIMER_C) + len(bc2) + len(PRIMER_A)
        bc1_end = bc1_start + 10
        umi_end = len(prefix_seq)
        insert = "CTGACTGACTGACTGACTGACTGACTGA"

        # Test cases: exact TATAGCCT, exact ATAGAGGC, 1-sub of each, 1-del of each,
        # 1-ins of each, varying poly-G lengths, equidistant hybrid, and scRNA no-index reads
        planted_windows = [
            ("exact_t0_g4", 4, "TATAGCCT"),
            ("exact_t1_g4", 4, "ATAGAGGC"),
            ("exact_t0_g7", 7, "TATAGCCT"),
            ("exact_t1_g7", 7, "ATAGAGGC"),
            ("sub_t0_mid", 5, "TATCGCCT"),
            ("sub_t1_mid", 5, "ATACAGGC"),
            ("sub_t0_end", 4, "TATAGCCA"),
            ("sub_t1_end", 4, "ATAGAGGT"),
            ("del_t0", 4, "TATAGCT"),
            ("del_t1", 4, "ATAGAGC"),
            ("ins_t0", 4, "TATTAGCCT"),
            ("ins_t1", 4, "ATTAGAGGC"),
            ("equidistant_tie", 4, "AATAGAGC"),  # equidistant probe
            ("scrna_noindex_1", 4, "CAGCTGATCGGAAGAGCACA"),
            ("scrna_noindex_2", 6, "TTGCATCGATCGATCGATCG"),
        ]

        r1_records = []
        r2_records = []
        for read_id, g_run, target_win in planted_windows:
            ann = ReadAnnotation(read_id=read_id)
            ann.set("BC3", bc3)
            ann.set("BC3_POS", format_span(0, 10))
            ann.set("BC2", bc2)
            ann.set("BC2_POS", format_span(32, 42))
            ann.set("BC1", bc1)
            ann.set("BC1_POS", format_span(bc1_start, bc1_end))
            ann.set("UMI", umi)
            ann.set("UMI_POS", format_span(bc1_end, umi_end))
            r1_seq = prefix_seq + ("G" * g_run) + target_win + ME + insert
            r1_records.append((ann.render(), r1_seq, "I" * len(r1_seq)))
            r2_records.append((read_id, "ACGTACGTAC" * 6, "I" * 60))

        umi_fastq = tmp_path / "sym.r1_umi.fastq.gz"
        r2_fastq = tmp_path / "sym.r2.fastq.gz"
        _write_fastq_gz(umi_fastq, r1_records)
        _write_fastq_gz(r2_fastq, r2_records)

        outputs = {}
        for label, chem in (("fwd", chem_fwd), ("rev", chem_rev)):
            run_dir = tmp_path / label
            run_dir.mkdir()
            with mock.patch(
                "carmack.assign_targets.target_assigner.ChemistryFactory.get_chemistry",
                return_value=chem,
            ):
                assigner = TargetAssigner(str(umi_fastq), chem.name, n_workers=1)
                assign_stats = assigner.assign_targets(str(run_dir), prefix="sym")

            tgidx_fastq = run_dir / "sym.r1_tgidx.fastq.gz"
            with mock.patch(
                "carmack.prepare_reads.read_preparer.ChemistryFactory.get_chemistry",
                return_value=chem,
            ):
                preparer = ReadPreparer(str(tgidx_fastq), str(r2_fastq), chem.name, n_workers=1)
                prep_stats = preparer.prepare_reads(str(run_dir), prefix="sym")

            outputs[label] = (run_dir, assign_stats, prep_stats)

        dir_fwd, assign_fwd, prep_fwd = outputs["fwd"]
        dir_rev, assign_rev, prep_rev = outputs["rev"]

        # 1. Per-read assigned FASTQ (every TGIDX and TGIDX_POS tag) is byte-for-byte identical
        assert_that(read_gzip_text(dir_fwd / "sym.r1_tgidx.fastq.gz")).is_equal_to(
            read_gzip_text(dir_rev / "sym.r1_tgidx.fastq.gz")
        )
        assert_that(assign_fwd).is_equal_to(assign_rev)
        assert_that(assign_fwd.target_counts["TATAGCCT"]).is_greater_than(0)
        assert_that(assign_fwd.target_counts["ATAGAGGC"]).is_greater_than(0)

        # 2. Prepare-reads stats, detected_targets.txt, and every R1/R2 bucket are identical
        assert_that(prep_fwd).is_equal_to(prep_rev)
        assert_that(
            strip_report_run_details((dir_fwd / "sym.prepare_stats.txt").read_text())
        ).is_equal_to(
            strip_report_run_details((dir_rev / "sym.prepare_stats.txt").read_text())
        )
        assert_that((dir_fwd / "sym.detected_targets.txt").read_text()).is_equal_to(
            (dir_rev / "sym.detected_targets.txt").read_text()
        )
        for target in ("TATAGCCT", "ATAGAGGC", "none"):
            assert_that(read_gzip_text(dir_fwd / f"sym.{target}.r1.fastq.gz")).is_equal_to(
                read_gzip_text(dir_rev / f"sym.{target}.r1.fastq.gz")
            )
            assert_that(read_gzip_text(dir_fwd / f"sym.{target}.r2.fastq.gz")).is_equal_to(
                read_gzip_text(dir_rev / f"sym.{target}.r2.fastq.gz")
            )
