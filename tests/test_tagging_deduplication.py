import csv
import os
from pathlib import Path

import pysam
import pytest
from assertpy import assert_that

from carmack.tag_dedup.tag_dedup import TagDedup
from carmack.utils import get_prefix

BAM_PATHS = [
    "tests/data/hydrop_scatac_1_S1_R1.sorted.bam",
    "tests/data/hydrop_scatac_1_S1_R1_dup.sorted.bam",
]
BAI_PATHS = [
    "tests/data/hydrop_scatac_1_S1_R1.sorted.bam.bai",
    "tests/data/hydrop_scatac_1_S1_R1_dup.sorted.bam.bai",
]
CSV_PATHS = ["tests/data/bc_valid.csv", "tests/data/bc_valid_dup.csv"]
CUSTOM_INDEX = 1  # Easier to run tests on the custom files (much smaller)

# Hand-crafted "dup" fixture used for the UMI-aware tag/dedup tests.
DUP_BAM = "tests/data/hydrop_scatac_1_S1_R1_dup.sorted.bam"
DUP_BAI = "tests/data/hydrop_scatac_1_S1_R1_dup.sorted.bam.bai"
DUP_CSV = "tests/data/bc_valid_dup.csv"
DUP_GOLDEN_DEDUP = "tests/data/hydrop_scatac_1_S1_R1_dup.dedup.tagged.bam"

# Read names (BAM query names) present in the dup fixture.
READ01 = "READ01:NONDUP:GRP1:SAMEBARCODE"
READ02 = "READ02:XXXDUP:GRP1:SAMEBARCODE"
READ05 = "READ05:NONDUP:GRP2:FULLYUNIQUE"
READ06 = "READ06:NONDUP:GRP2:FULLYUNIQUE"
READ07 = "READ07:NONDUP:GRP3:DIFFBARCODE"
READ08 = "READ08:XXXDUP:GRP3:DIFFBARCODE"

# Barcodes (as loaded from bc_valid_dup.csv) keyed by read name.
BC_SHARED = "AAGTGTAGAATGAACCTTACCACTGGTGGT"  # READ01, READ02 and READ08
BC_READ05 = "CGTTATACGTTTGCGAATATCTATTAGGCT"
BC_READ06 = "TTCATGTCCTAGCTTGAGAGAGGTTAGAGC"
BC_READ07 = "TCTACAGTGCGACAAGTGGATAGTTCTTGA"


class TestTagDedup:
    def _get_files(self, out_dir, bam_path):
        """
        Get paths to output files.
        """
        prefix = get_prefix(bam_path)
        file_paths = {
            "bam_tagged_file": os.path.join(out_dir, prefix + ".tagged.bam"),
            "bai_tagged_file": os.path.join(out_dir, prefix + ".tagged.bam.bai"),
            "bam_dedup_file": os.path.join(out_dir, prefix + ".dedup.tagged.bam"),
            "bai_dedup_file": os.path.join(out_dir, prefix + ".dedup.tagged.bam.bai"),
            "multiqc_log": os.path.join(out_dir, prefix + ".dedup.stats_mqc.log"),
        }
        return file_paths

    def _check_output(self, file_dict, dedup=True):
        """
        Assert statements to check for the presence of output files.
        """
        assert os.path.exists(file_dict["bam_tagged_file"])
        assert os.path.exists(file_dict["bai_tagged_file"])
        if dedup:
            assert os.path.exists(file_dict["bam_dedup_file"])
            assert os.path.exists(file_dict["bai_dedup_file"])
            assert os.path.exists(file_dict["multiqc_log"])

    def test_tag_only(self, tmpdir):
        """
        Test if barcode and tags are added to the reads in the BAM file.
        """
        # Init
        bam_path = BAM_PATHS[CUSTOM_INDEX]
        bai_path = BAI_PATHS[CUSTOM_INDEX]
        csv_path = CSV_PATHS[CUSTOM_INDEX]
        files = self._get_files(tmpdir, bam_path)

        # Work
        tag_dedup = TagDedup(bam_path, bai_path, csv_path)
        tag_dedup.tag_dedup_reads(dedup=False, output_dir=tmpdir)

        # Tests
        ## Presence of output files
        self._check_output(files, dedup=False)

        ## Check the BAM file
        with pysam.AlignmentFile(files["bam_tagged_file"], "rb") as bam:
            for read in bam:
                assert read.has_tag("CB")
                assert read.has_tag("DU")

                # CR mirrors CB until a distinct raw cell barcode is plumbed through.
                assert read.has_tag("CR")
                assert read.get_tag("CR") == read.get_tag("CB")

                # The legacy BC SAM tag must no longer be written.
                assert not read.has_tag("BC")

    @pytest.mark.parametrize("bam_path, bai_path, csv_path", zip(BAM_PATHS, BAI_PATHS, CSV_PATHS))
    def test_tag_dedup(self, tmpdir, bam_path, bai_path, csv_path):
        """
        Tests for the tagging and deduplication.
        """
        # Init
        files = self._get_files(tmpdir, bam_path)
        unique_counter = {"bam_tagged": 0, "bam_dedup": 0, "mqc_log": 0}

        ## Load barcodes
        with open(csv_path, "r") as valid_barcodes:
            csv_reader = csv.reader(valid_barcodes)
            bc_dict = {line[0].split(" ", 1)[0]: line[1] for line in csv_reader}

        # Work
        tag_dedup = TagDedup(bam_path, bai_path, csv_path)
        tag_dedup.tag_dedup_reads(dedup=True, output_dir=tmpdir)

        # Tests
        ## Presence of output files
        self._check_output(files)

        ## Check reads in tagged BAM
        with pysam.AlignmentFile(files["bam_tagged_file"], "rb") as bam_tagged:
            for read in bam_tagged:
                ### Check for presence of tags
                assert read.has_tag("CB")
                assert read.has_tag("DU")

                ### Check if the barcodes are correctly assigned
                read_name = read.query_name
                barcode = read.get_tag("CB")
                assert bc_dict[read_name] == barcode

                if read.get_tag("DU") == 0:
                    unique_counter["bam_tagged"] += 1

        ## Check reads in deduplicated BAM
        with pysam.AlignmentFile(files["bam_dedup_file"], "rb") as bam_dedup:
            for read in bam_dedup:
                ### Check for presence of tags
                assert read.has_tag("CB")
                assert read.has_tag("DU")

                ### Check if all DU==0
                assert read.get_tag("DU") == 0

                ### Get duplicate count
                unique_counter["bam_dedup"] += 1

        ## Check if unique read counts are same across files
        ### Read unique count from multiqc log
        with open(files["multiqc_log"], "r") as multiqc_log:
            csv_reader = csv.reader(multiqc_log)
            unique_counter["mqc_log"] = int(list(csv_reader)[1][0])

        ### Check
        assert len(set(unique_counter.values())) == 1

        ## Custom-file specific tests
        if bam_path == BAM_PATHS[CUSTOM_INDEX]:
            ### Check if all unique read counts are the same and equal to 10
            assert all([count == 10 for count in unique_counter.values()])

    # ------------------------------------------------------------------ #
    # UMI-aware tag/dedup
    # ------------------------------------------------------------------ #
    def _write_umi_map(self, path, rows):
        """
        Write a TAB-separated UMI map (read_id, barcode, UR, UB) with no header.
        """
        with open(path, "w", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t")
            for read_id, barcode, ur, ub in rows:
                writer.writerow([read_id, barcode, ur, ub])

    def _dedup_summary(self, bam_path):
        """
        Summarise a dedup BAM into comparable (name, start, tlen, CB, DU) tuples.
        """
        summary = []
        with pysam.AlignmentFile(bam_path, "rb") as bam:
            for read in bam:
                summary.append(
                    (
                        read.query_name,
                        read.reference_start,
                        read.template_length,
                        read.get_tag("CB"),
                        int(read.get_tag("DU")),
                    )
                )
        return summary

    def test_tag_dedup_no_umi_map_matches_golden(self, tmpdir):
        """
        Without a UMI map the tag/dedup output must match today's golden behaviour.
        """
        files = self._get_files(tmpdir, DUP_BAM)

        TagDedup(DUP_BAM, DUP_BAI, DUP_CSV).tag_dedup_reads(dedup=True, output_dir=tmpdir)

        # Deduplicated reads (and their BC/DU tags) match the committed golden.
        produced = self._dedup_summary(files["bam_dedup_file"])
        golden = self._dedup_summary(DUP_GOLDEN_DEDUP)
        assert_that(produced).is_equal_to(golden)

        # No UMI tags are set when no UMI map is present.
        with pysam.AlignmentFile(files["bam_tagged_file"], "rb") as bam:
            for read in bam:
                assert_that(read.has_tag("UR")).is_false()
                assert_that(read.has_tag("UB")).is_false()

        # MultiQC log is unchanged: 10 unique, 2 duplicate reads.
        with open(files["multiqc_log"], "r") as multiqc_log:
            rows = list(csv.reader(multiqc_log))
        assert_that(rows).is_equal_to([["unique_reads", "duplicate_reads"], ["10", "2"]])

    def test_tag_dedup_different_corrected_umi_keeps_reads(self, tmpdir):
        """
        Reads sharing (pos, barcode) but with different corrected UMIs stay distinct.
        """
        umi_map = os.path.join(tmpdir, "umi_map.tsv")
        self._write_umi_map(
            umi_map,
            [
                (READ01, BC_SHARED, "AAAAAAAAAA", "AAAAAAAAAA"),
                (READ02, BC_SHARED, "CCCCCCCCCC", "CCCCCCCCCC"),
                (READ05, BC_READ05, "GGGGGGGGGG", "GGGGGGGGGG"),
                (READ06, BC_READ06, "TTTTTTTTTT", "TTTTTTTTTT"),
                (READ07, BC_READ07, "ACACACACAC", "ACACACACAC"),
                (READ08, BC_SHARED, "GTGTGTGTGT", "GTGTGTGTGT"),
            ],
        )
        files = self._get_files(tmpdir, DUP_BAM)

        TagDedup(DUP_BAM, DUP_BAI, DUP_CSV, umi_map=umi_map).tag_dedup_reads(
            dedup=True, output_dir=tmpdir
        )

        names = [row[0] for row in self._dedup_summary(files["bam_dedup_file"])]
        # READ02 differs from READ01 only by corrected UMI, so it now survives at
        # both of its mate positions and nothing collapses.
        assert_that(names.count(READ02)).is_equal_to(2)
        assert_that(names).is_length(12)

    def test_tag_dedup_same_corrected_umi_collapses_reads(self, tmpdir):
        """
        Reads with the same corrected UMI (UB) collapse even if the raw UMI (UR) differs.
        """
        umi_map = os.path.join(tmpdir, "umi_map.tsv")
        self._write_umi_map(
            umi_map,
            [
                # READ01 / READ02 share a corrected UMI (UB) but differ in raw UMI (UR).
                (READ01, BC_SHARED, "AAAAAAAAAA", "AAAAAAAAAA"),
                (READ02, BC_SHARED, "AAAAAAAATA", "AAAAAAAAAA"),
                (READ05, BC_READ05, "GGGGGGGGGG", "GGGGGGGGGG"),
                (READ06, BC_READ06, "TTTTTTTTTT", "TTTTTTTTTT"),
                (READ07, BC_READ07, "ACACACACAC", "ACACACACAC"),
                (READ08, BC_SHARED, "GTGTGTGTGT", "GTGTGTGTGT"),
            ],
        )
        files = self._get_files(tmpdir, DUP_BAM)

        TagDedup(DUP_BAM, DUP_BAI, DUP_CSV, umi_map=umi_map).tag_dedup_reads(
            dedup=True, output_dir=tmpdir
        )

        names = [row[0] for row in self._dedup_summary(files["bam_dedup_file"])]
        # Deduplication keys on the corrected UMI (UB), not the raw UMI (UR).
        assert_that(names).does_not_contain(READ02)
        assert_that(names).is_length(10)

    def test_umi_tags_set_from_map(self, tmpdir):
        """
        UR/UB tags are written onto tagged reads from the UMI map.
        """
        umi_map = os.path.join(tmpdir, "umi_map.tsv")
        self._write_umi_map(
            umi_map,
            [
                (READ01, BC_SHARED, "AAAAAAAAAA", "AAAAAAAAAG"),
                (READ02, BC_SHARED, "CCCCCCCCCC", "CCCCCCCCCT"),
                (READ05, BC_READ05, "GGGGGGGGGG", "GGGGGGGGGA"),
                (READ06, BC_READ06, "TTTTTTTTTT", "TTTTTTTTTA"),
                (READ07, BC_READ07, "ACACACACAC", "ACACACACAG"),
                (READ08, BC_SHARED, "GTGTGTGTGT", "GTGTGTGTGA"),
            ],
        )
        files = self._get_files(tmpdir, DUP_BAM)

        TagDedup(DUP_BAM, DUP_BAI, DUP_CSV, umi_map=umi_map).tag_dedup_reads(
            dedup=False, output_dir=tmpdir
        )

        expected = {
            READ01: ("AAAAAAAAAA", "AAAAAAAAAG"),
            READ05: ("GGGGGGGGGG", "GGGGGGGGGA"),
        }
        with pysam.AlignmentFile(files["bam_tagged_file"], "rb") as bam:
            for read in bam:
                assert_that(read.has_tag("UR")).is_true()
                assert_that(read.has_tag("UB")).is_true()
                if read.query_name in expected:
                    ur, ub = expected[read.query_name]
                    assert_that(read.get_tag("UR")).is_equal_to(ur)
                    assert_that(read.get_tag("UB")).is_equal_to(ub)

    def test_umi_map_missing_read_tagged_without_umi_tags(self, tmpdir):
        """
        Reads absent from the UMI map are still tagged and deduped, but without UR/UB.
        """
        umi_map = os.path.join(tmpdir, "umi_map.tsv")
        # READ05 is deliberately omitted from the map.
        self._write_umi_map(
            umi_map,
            [
                (READ01, BC_SHARED, "AAAAAAAAAA", "AAAAAAAAAA"),
                (READ02, BC_SHARED, "CCCCCCCCCC", "CCCCCCCCCC"),
                (READ06, BC_READ06, "TTTTTTTTTT", "TTTTTTTTTT"),
                (READ07, BC_READ07, "ACACACACAC", "ACACACACAC"),
                (READ08, BC_SHARED, "GTGTGTGTGT", "GTGTGTGTGT"),
            ],
        )
        files = self._get_files(tmpdir, DUP_BAM)

        TagDedup(DUP_BAM, DUP_BAI, DUP_CSV, umi_map=umi_map).tag_dedup_reads(
            dedup=True, output_dir=tmpdir
        )

        seen_read05 = False
        with pysam.AlignmentFile(files["bam_tagged_file"], "rb") as bam:
            for read in bam:
                if read.query_name == READ05:
                    seen_read05 = True
                    assert_that(read.has_tag("CB")).is_true()
                    assert_that(read.has_tag("DU")).is_true()
                    assert_that(read.has_tag("UR")).is_false()
                    assert_that(read.has_tag("UB")).is_false()
        assert_that(seen_read05).is_true()

        # READ05 (missing from the map) still survives dedup.
        names = [row[0] for row in self._dedup_summary(files["bam_dedup_file"])]
        assert_that(names).contains(READ05)


class TestPositionGroups:
    """Compare interleaved keys at the same coordinate and across contigs."""

    @pytest.mark.parametrize("use_map", [False, True])
    def test_first_seen_per_key(self, tmp_path: Path, use_map: bool) -> None:
        path = str(tmp_path / "input.bam")
        header = pysam.AlignmentHeader.from_references(["a", "empty", "b"], [1000] * 3)
        # Name, reference, start, signed template length, barcode and corrected UMI.
        records = [
            ("first", 0, 0, 40, "ACN", "AG"),
            ("cell", 0, 0, 40, "GTT", "AG"),
            ("sign", 0, 0, -40, "ACN", "AG"),
            ("same", 0, 0, 40, "ACN", "AG"),
            ("other", 0, 0, 40, "ACN", "TG"),
            ("absent", 0, 0, 40, "ACN", None),
            ("again", 0, 0, 40, "ACN", None),
            ("position", 0, 2, 40, "ACN", "AG"),
            ("contig", 2, 2, 40, "ACN", "AG"),
            ("repeat", 2, 2, 40, "ACN", "AG"),
        ]
        barcodes = tmp_path / "barcodes.csv"
        mapping = tmp_path / "map.tsv"
        with (
            pysam.AlignmentFile(path, "wb", header=header) as output,
            barcodes.open("w") as cells,
            mapping.open("w") as umis,
        ):
            for name, ref, start, size, cell, umi in records:
                read = pysam.AlignedSegment(header)
                read.query_name = name
                read.reference_id = ref
                read.reference_start = start
                read.template_length = size
                read.flag = 65
                read.query_sequence = "ACTG"
                read.cigarstring = f"{len(read.query_sequence)}M"
                output.write(read)
                cells.write(f"{name},{cell}\n")
                if umi is not None:
                    raw = "AT" if name == "same" else umi
                    umis.write(f"{name}\t{cell}\t{raw}\t{umi}\n")
        pysam.index(path)
        engine = TagDedup(path, path + ".bai", str(barcodes), str(mapping) if use_map else None)
        engine.tag_dedup_reads(True, str(tmp_path), "out")
        duplicates = {"same", "again", "repeat"}
        if not use_map:
            duplicates.update(["other", "absent"])
        expected = [(row[0], int(row[0] in duplicates)) for row in records]
        with pysam.AlignmentFile(str(tmp_path / "out.tagged.bam")) as tagged:
            observed = [(r.query_name, r.get_tag("DU")) for r in tagged.fetch()]
        assert_that(observed).is_equal_to(expected)
        with pysam.AlignmentFile(str(tmp_path / "out.dedup.tagged.bam")) as filtered:
            kept = [r.query_name for r in filtered.fetch()]
        assert_that(kept).is_equal_to([name for name, duplicate in expected if not duplicate])
        with (tmp_path / "out.dedup.stats_mqc.log").open() as log:
            assert_that(list(csv.reader(log))[-1]).is_equal_to(
                [str(len(kept)), str(len(duplicates))]
            )

    def test_single_pass_matches_two_pass_dedup_including_skipped_barcodes(
        self, tmp_path: Path
    ) -> None:
        """Single-pass tag+dedup must match two-pass _tag/_dedup byte-for-byte."""
        bam_path = str(tmp_path / "input.bam")
        header = pysam.AlignmentHeader.from_references(["chr1"], [10000])
        records = [
            ("r1", 100, 50, "BC1", "UMI1"),
            ("r2", 100, 50, "BC1", "UMI1"),  # duplicate
            ("r3_missing_bc", 100, 50, None, None),  # skipped from CSV
            ("r4", 100, -50, "BC1", "UMI1"),  # reverse tlen -> distinct
            ("r5", 200, 50, "BC2", None),  # missing UMI
            ("r6", 200, 50, "BC2", None),  # duplicate missing UMI
        ]
        barcodes = tmp_path / "barcodes.csv"
        mapping = tmp_path / "umi_map.tsv"
        with (
            pysam.AlignmentFile(bam_path, "wb", header=header) as out,
            barcodes.open("w") as bc_f,
            mapping.open("w") as umi_f,
        ):
            for name, start, tlen, bc, umi in records:
                read = pysam.AlignedSegment(header)
                read.query_name = name
                read.reference_id = 0
                read.reference_start = start
                read.template_length = tlen
                read.flag = 65
                read.query_sequence = "ACGT"
                read.cigarstring = "4M"
                out.write(read)
                if bc is not None:
                    bc_f.write(f"{name},{bc}\n")
                if umi is not None:
                    umi_f.write(f"{name}\t{bc}\t{umi}\t{umi}\n")
        pysam.index(bam_path)

        one_pass_dir = tmp_path / "one_pass"
        one_pass_dir.mkdir()
        engine = TagDedup(bam_path, bam_path + ".bai", str(barcodes), str(mapping))
        engine.tag_dedup_reads(True, str(one_pass_dir), "sample")

        # Compare against running tag-only followed by standalone _dedup()
        two_pass_dir = tmp_path / "two_pass"
        two_pass_dir.mkdir()
        engine.tag_dedup_reads(False, str(two_pass_dir), "sample")
        two_pass_dedup = str(two_pass_dir / "sample.dedup.tagged.bam")
        two_pass_mqc = two_pass_dir / "sample.dedup.stats_mqc.log"
        with (
            pysam.AlignmentFile(str(two_pass_dir / "sample.tagged.bam"), "rb") as tagged_in,
            pysam.AlignmentFile(two_pass_dedup, "wb", header=tagged_in.header) as dedup_out,
            two_pass_mqc.open("w", newline="") as mqc_out,
        ):
            engine._dedup(tagged_in, dedup_out, csv.writer(mqc_out))

        assert_that((one_pass_dir / "sample.tagged.bam").read_bytes()).is_equal_to(
            (two_pass_dir / "sample.tagged.bam").read_bytes()
        )
        assert_that((one_pass_dir / "sample.dedup.tagged.bam").read_bytes()).is_equal_to(
            (two_pass_dir / "sample.dedup.tagged.bam").read_bytes()
        )
        assert_that((one_pass_dir / "sample.dedup.stats_mqc.log").read_text()).is_equal_to(
            two_pass_mqc.read_text()
        )
