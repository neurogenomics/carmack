from pathlib import Path

import matplotlib.pyplot as plt
import pysam
import pytest
from assertpy import assert_that
from scipy.io import mmread
from scipy.sparse import isspmatrix_csr, isspmatrix_lil

from carmack.cell_caller.cell_caller import CellCaller
from carmack.cell_caller.peak_barcode_matrix import PeakBarcodeMatrix

BED_PATH = "tests/data/atac_k562_peaks.sorted.bed"
BAM_PATH = "tests/data/hydrop_scatac_1_S1_R1.dedup.tagged.bam"


class TestPeakBarcodeMatrix:
    @pytest.fixture(scope="class")
    def peak_barcode_matrix(self):
        peak_names = ("peak1", "peak2", "peak3")
        barcodes = {"barcode1", "barcode2"}

        obj = PeakBarcodeMatrix(peak_names, barcodes)
        return obj

    def test_initialisation(self, peak_barcode_matrix):
        assert peak_barcode_matrix.peaks == ("peak1", "peak2", "peak3")
        assert peak_barcode_matrix.barcodes == ("barcode1", "barcode2")
        assert isspmatrix_lil(peak_barcode_matrix.matrix)

    def test_invalid_operations(self, peak_barcode_matrix):
        # Initialisation with invalid elements
        peak_names = ("peak1", "peak2", "peak3", 1)
        barcodes = 1
        with pytest.raises(TypeError):
            # Invalid peak names
            PeakBarcodeMatrix(peak_names, {"barcode1", "barcode2"})
        with pytest.raises(TypeError):
            # Invalid barcodes
            PeakBarcodeMatrix(("peak1", "peak2", "peak3"), barcodes)

        # Incremenet value at invalid peak and barcode
        with pytest.raises(ValueError):
            # Invalid peak name
            peak_barcode_matrix.increment_index("peak4", "barcode1")
        with pytest.raises(ValueError):
            # Invalid barcode
            peak_barcode_matrix.increment_index("peak1", "barcode3")

        # Get value of non-existent peak and barcode
        with pytest.raises(ValueError):
            # Invalid peak name
            peak_barcode_matrix.get_value("peak4", "barcode1")
        with pytest.raises(ValueError):
            # Invalid barcode
            peak_barcode_matrix.get_value("peak1", "barcode3")

    def test_index_operations(self, peak_barcode_matrix):
        assert peak_barcode_matrix.get_value("peak1", "barcode1") == 0
        for _ in range(2):  # Increment same index value twice
            peak_barcode_matrix.increment_index("peak1", "barcode1")
        assert peak_barcode_matrix.get_value("peak1", "barcode1") == 2

    def test_filter(self, peak_barcode_matrix):
        filtered_matrix = peak_barcode_matrix.filter_matrix([0, 2], [0])
        assert isspmatrix_csr(filtered_matrix)
        assert filtered_matrix.shape == (2, 1)

        # Check invalid indices
        with pytest.raises(ValueError):
            peak_barcode_matrix.filter_matrix([0, 3], [0, 2])


class TestCellCaller:
    @pytest.fixture(scope="class")
    def cell_caller(self):
        # Compute matrix only once and reuse it for tests
        obj = CellCaller(bam=BAM_PATH, bed=BED_PATH)
        obj.compute_matrix()
        return obj

    def test_compute_matrix(self, cell_caller):
        # print(cell_caller.matrix.sum_barcodes())
        assert sum(cell_caller.matrix.sum_barcodes()) > 0  # Total overlaps > 0

    def test_plot(self, cell_caller):
        # Test different values of force_n (knee point, 200 cells and all cells)
        for n in (None, 200, 0):
            plot = cell_caller.make_plot(force_n=n)
            # plot.savefig(f"barcode_matrix_{str(n)}.png")
            assert isinstance(plot, plt.Figure)

    def test_export(self, cell_caller, tmp_path):
        cell_caller.export(output_dir=tmp_path, prefix="test")

        # Barcode file
        barcode_file = tmp_path / "test_barcodes.tsv"
        assert barcode_file.exists()

        with open(barcode_file, "r") as f:
            barcode_count = 0
            for line in f:
                if len(line.strip()) > 0:
                    barcode_count += 1

        # Peak file
        peak_file = tmp_path / "test_peaks.bed"
        assert peak_file.exists()

        with open(peak_file, "r") as f:
            peak_count = 0
            for line in f:
                if len(line.strip()) > 0:
                    peak_count += 1

        # Matrix file
        matrix_file = tmp_path / "test_matrix.mtx"
        assert matrix_file.exists()

        with open(matrix_file, "r") as f:
            matrix = mmread(f)
            assert matrix.shape == (peak_count, barcode_count)


class TestCellCallerIntegrity:
    """Checks for exported matrix identity, CIGAR overlap counting, and absent knees."""

    @staticmethod
    def make_caller(
        tmp_path: Path, bed_text: str, reads: list[tuple[int, str, int]]
    ) -> CellCaller:
        """Write sorted alignments; each tuple is (start, CIGAR, query length)."""
        bed = tmp_path / "peaks.bed"
        bed.write_text(bed_text)
        bam = tmp_path / "reads.bam"
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
        with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
            for i, (start, cigar, length) in enumerate(reads):
                read = pysam.AlignedSegment(out.header)
                read.query_name = f"read{i}"
                read.query_sequence = "A" * length
                read.flag = 0
                read.reference_id = 0
                read.reference_start = start
                read.mapping_quality = 60
                read.cigarstring = cigar
                read.set_tag("CB", "cell")
                out.write(read)
        pysam.index(str(bam))
        return CellCaller(str(bed), str(bam))

    def test_export_peak_coordinates_follow_matrix_row_order(self, tmp_path: Path) -> None:
        caller = self.make_caller(
            tmp_path,
            "chr1\t100\t120\tz_peak\t0\t.\nchr1\t300\t320\ta_peak\t0\t.\n",
            [(100, "20M", 20), (300, "20M", 20), (300, "20M", 20)],
        )
        caller.compute_matrix()
        caller.export(str(tmp_path), "out", force_n=0)
        counts = mmread(str(tmp_path / "out_matrix.mtx")).toarray()[:, 0]
        coordinates = [
            tuple(line.split("\t"))
            for line in (tmp_path / "out_peaks.bed").read_text().splitlines()
        ]
        assert_that(dict(zip(coordinates, counts, strict=True))).is_equal_to(
            {("chr1", "100", "120"): 1, ("chr1", "300", "320"): 2}
        )

    def test_repeated_interval_is_exported_once(self, tmp_path: Path) -> None:
        caller = self.make_caller(
            tmp_path,
            "chr1\t100\t120\tpeak\t0\t.\nchr1\t100\t120\tpeak\t0\t.\n",
            [(100, "20M", 20)],
        )
        caller.compute_matrix()
        caller.export(str(tmp_path), "out", force_n=0)
        coordinates = (tmp_path / "out_peaks.bed").read_text().splitlines()
        matrix = mmread(str(tmp_path / "out_matrix.mtx"))
        assert_that(len(coordinates)).is_equal_to(1)
        assert_that(matrix.shape[0]).is_equal_to(1)
        assert_that(matrix.toarray().tolist()).is_equal_to([[1]])

    def test_distinct_intervals_cannot_share_peak_name(self, tmp_path: Path) -> None:
        caller = self.make_caller(
            tmp_path,
            "chr1\t100\t120\tpeak\t0\t.\nchr1\t300\t320\tpeak\t0\t.\n",
            [(100, "20M", 20), (300, "20M", 20)],
        )
        with pytest.raises(ValueError, match="[Dd]uplicate peak"):
            caller.compute_matrix()

    @pytest.mark.parametrize("cigar", ["10M100N10M", "10M100D10M"])
    def test_unaligned_reference_gap_does_not_overlap_peak(
        self, tmp_path: Path, cigar: str
    ) -> None:
        caller = self.make_caller(tmp_path, "chr1\t130\t140\tgap\t0\t.\n", [(100, cigar, 20)])
        caller.compute_matrix()
        assert_that(caller.matrix.sum_barcodes()).is_equal_to([0])

    def test_peak_matrix_accepts_one_shot_iterables(self) -> None:
        matrix = PeakBarcodeMatrix((x for x in ["b", "a"]), (x for x in ["cell"]))
        matrix.increment_index("b", "cell")
        assert_that(matrix.get_value("b", "cell")).is_equal_to(1)
        assert_that(matrix.matrix.shape).is_equal_to((2, 1))

    def test_flat_rank_curve_requires_explicit_cell_count(self, tmp_path: Path) -> None:
        caller = self.make_caller(tmp_path, "chr1\t100\t120\tpeak\t0\t.\n", [(100, "20M", 20)])
        caller.compute_matrix()
        with pytest.raises(ValueError, match="force_n"):
            caller.export(str(tmp_path), "out")
        assert_that((tmp_path / "out_matrix.mtx").exists()).is_false()

    def test_empty_matrix_can_be_exported_with_force_all(self, tmp_path: Path) -> None:
        caller = self.make_caller(tmp_path, "chr1\t100\t120\tpeak\t0\t.\n", [])
        caller.compute_matrix()
        caller.export(str(tmp_path), "out", force_n=0)
        assert_that(mmread(str(tmp_path / "out_matrix.mtx")).shape).is_equal_to((0, 0))
        assert_that((tmp_path / "out_peaks.bed").read_text()).is_equal_to("")
        assert_that((tmp_path / "out_barcodes.tsv").read_text()).is_equal_to("")
