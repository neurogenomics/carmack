"""Parity tests for the optional native barcode extraction backend."""

from __future__ import annotations

import gzip
import json
import os
from pathlib import Path

import pytest
from assertpy import assert_that

from carmack.assign_targets.target_assigner import TargetAssigner
from carmack.barcode.barcode_extractor import BarcodeExtractor
from carmack.barcode.native_backend import NATIVE_BIN_ENV, resolve_native_binary
from carmack.chemistry.chemistry_factory import ChemistryFactory
from carmack.chemistry.read_component import ReadComponentType
from carmack.prepare_reads.read_preparer import ReadPreparer
from carmack.umi.umi_extractor import UmiExtractor
from tests.utils import strip_report_run_details

CUSTOM_SMALL_R1 = Path("tests/data/golden/custom_seq_1_0_small_R1.fastq.gz")
CUSTOM_SMALL_R2 = Path("tests/data/golden/custom_seq_1_0_small_R2.fastq.gz")
HYDROP_SMALL_R1 = Path("tests/data/golden/hydrop_small_R1.fastq.gz")


def _read_maybe_gz(path: Path) -> bytes:
    if path.suffix == ".gz":
        return gzip.decompress(path.read_bytes())
    return path.read_bytes()


def _build_primd_input(source_gz: Path, dest_gz: Path) -> None:
    base = ChemistryFactory.get_chemistry("carmack_custom_seq_1_0")
    primd = ChemistryFactory.get_chemistry("carmack_custom_seq_1_0_primd")
    base_bc3 = next(c for c in base.read_structure if c.type is ReadComponentType.BARCODE)
    primd_bc3 = next(c for c in primd.read_structure if c.type is ReadComponentType.BARCODE)
    pad_len = (primd_bc3.start or 0) - (base_bc3.start or 0)
    pad_seq = "A" * pad_len
    pad_qual = "I" * pad_len

    lines = gzip.decompress(source_gz.read_bytes()).decode("utf-8").splitlines(keepends=True)
    out: list[str] = []
    for idx in range(0, len(lines), 4):
        out.append(lines[idx])
        out.append(pad_seq + lines[idx + 1])
        out.append(lines[idx + 2])
        out.append(pad_qual + lines[idx + 3])
    dest_gz.write_bytes(gzip.compress("".join(out).encode("utf-8")))


class TestNativeBackendResolution:
    def test_explicit_empty_env_disables_native_backend(self, monkeypatch) -> None:
        monkeypatch.setenv(NATIVE_BIN_ENV, "")
        assert_that(resolve_native_binary()).is_none()

    def test_missing_env_binary_falls_back_to_none(self, monkeypatch, tmp_path: Path) -> None:
        monkeypatch.setenv(NATIVE_BIN_ENV, str(tmp_path / "does-not-exist"))
        assert_that(resolve_native_binary()).is_none()


class TestNativeBackendParity:
    @pytest.fixture(autouse=True)
    def require_native_binary(self) -> None:
        if resolve_native_binary() is None:
            pytest.skip(f"Set {NATIVE_BIN_ENV} to an executable native binary to run parity tests")

    @staticmethod
    def _run_pair(
        tmp_path: Path,
        fastq_path: Path,
        chemistry: str,
        *,
        fast: bool,
        workers_py: int,
        workers_native: int,
        monkeypatch,
    ) -> tuple[Path, Path]:
        native_bin = resolve_native_binary()
        assert native_bin is not None

        py_dir = tmp_path / "py"
        native_dir = tmp_path / "native"
        py_dir.mkdir()
        native_dir.mkdir()

        monkeypatch.setenv(NATIVE_BIN_ENV, "")
        BarcodeExtractor(
            str(fastq_path), chemistry_name=chemistry, n_workers=workers_py, fast=fast
        ).extract_barcodes(output_dir=str(py_dir), prefix="sample")

        monkeypatch.setenv(NATIVE_BIN_ENV, str(native_bin))
        BarcodeExtractor(
            str(fastq_path), chemistry_name=chemistry, n_workers=workers_native, fast=fast
        ).extract_barcodes(output_dir=str(native_dir), prefix="sample")

        return py_dir, native_dir

    @staticmethod
    def _assert_outputs_identical(py_dir: Path, native_dir: Path) -> None:
        py_files = sorted(p.name for p in py_dir.iterdir() if not p.name.endswith(".png"))
        native_files = sorted(p.name for p in native_dir.iterdir() if not p.name.endswith(".png"))
        assert_that(native_files).is_equal_to(py_files)

        for name in py_files:
            if name.endswith("_stats.txt"):
                py_text = strip_report_run_details((py_dir / name).read_text())
                native_text = strip_report_run_details((native_dir / name).read_text())
                assert_that(native_text).described_as(name).is_equal_to(py_text)
            elif name.endswith(".json"):
                assert_that(json.loads((native_dir / name).read_text())).described_as(
                    name
                ).is_equal_to(json.loads((py_dir / name).read_text()))
            else:
                assert_that(_read_maybe_gz(native_dir / name)).described_as(name).is_equal_to(
                    _read_maybe_gz(py_dir / name)
                )

    @pytest.mark.parametrize(
        ("fastq", "chemistry", "fast", "workers"),
        [
            (CUSTOM_SMALL_R1, "carmack_custom_seq_1_0", False, 1),
            (CUSTOM_SMALL_R1, "carmack_custom_seq_1_0", False, 4),
            (CUSTOM_SMALL_R1, "carmack_custom_seq_1_0", True, 4),
            (HYDROP_SMALL_R1, "hydrop", False, 4),
        ],
    )
    def test_native_matches_python_byte_for_byte(
        self,
        tmp_path: Path,
        fastq: Path,
        chemistry: str,
        fast: bool,
        workers: int,
        monkeypatch,
    ) -> None:
        py_dir, native_dir = self._run_pair(
            tmp_path,
            fastq,
            chemistry,
            fast=fast,
            workers_py=2,
            workers_native=workers,
            monkeypatch=monkeypatch,
        )
        self._assert_outputs_identical(py_dir, native_dir)

    def test_native_matches_python_on_primd(self, tmp_path: Path, monkeypatch) -> None:
        primd_fq = tmp_path / "primd.fastq.gz"
        _build_primd_input(CUSTOM_SMALL_R1, primd_fq)
        py_dir, native_dir = self._run_pair(
            tmp_path,
            primd_fq,
            "carmack_custom_seq_1_0_primd",
            fast=False,
            workers_py=2,
            workers_native=4,
            monkeypatch=monkeypatch,
        )
        self._assert_outputs_identical(py_dir, native_dir)

    def test_native_preserves_header_passthrough_and_tags(
        self, tmp_path: Path, monkeypatch
    ) -> None:
        raw_lines = (
            gzip.decompress(CUSTOM_SMALL_R1.read_bytes()).decode("utf-8").splitlines(keepends=True)
        )
        raw_lines[0] = raw_lines[0].rstrip("\n") + " RG:Z:lane1 CUSTOM=abc=1 BC1=OLD\n"
        tagged = tmp_path / "tagged.fastq.gz"
        tagged.write_bytes(gzip.compress("".join(raw_lines).encode("utf-8")))
        py_dir, native_dir = self._run_pair(
            tmp_path,
            tagged,
            "carmack_custom_seq_1_0",
            fast=False,
            workers_py=1,
            workers_native=2,
            monkeypatch=monkeypatch,
        )
        self._assert_outputs_identical(py_dir, native_dir)

    def test_native_is_deterministic_across_thread_counts(
        self, tmp_path: Path, monkeypatch
    ) -> None:
        assert os.environ.get(NATIVE_BIN_ENV)
        out1 = tmp_path / "t1"
        out4 = tmp_path / "t4"
        out1.mkdir()
        out4.mkdir()
        BarcodeExtractor(
            str(CUSTOM_SMALL_R1), chemistry_name="carmack_custom_seq_1_0", n_workers=1
        ).extract_barcodes(output_dir=str(out1), prefix="sample")
        BarcodeExtractor(
            str(CUSTOM_SMALL_R1), chemistry_name="carmack_custom_seq_1_0", n_workers=4
        ).extract_barcodes(output_dir=str(out4), prefix="sample")
        self._assert_outputs_identical(out1, out4)

    def test_four_stage_pipeline_matches_python_byte_for_byte(
        self, tmp_path: Path, monkeypatch
    ) -> None:
        native_bin = resolve_native_binary()
        assert native_bin is not None

        def run_chain(out_dir: Path, bin_value: str, workers: int) -> None:
            out_dir.mkdir()
            monkeypatch.setenv(NATIVE_BIN_ENV, bin_value)
            BarcodeExtractor(
                str(CUSTOM_SMALL_R1),
                chemistry_name="carmack_custom_seq_1_0",
                n_workers=workers,
            ).extract_barcodes(output_dir=str(out_dir), prefix="sample")
            UmiExtractor(
                str(out_dir / "sample.r1_annotated.fastq.gz"),
                chemistry_name="carmack_custom_seq_1_0",
            ).extract_umis(output_dir=str(out_dir), prefix="sample")
            TargetAssigner(
                str(out_dir / "sample.r1_umi.fastq.gz"),
                chemistry_name="carmack_custom_seq_1_0",
                n_workers=workers,
            ).assign_targets(output_dir=str(out_dir), prefix="sample")
            ReadPreparer(
                str(out_dir / "sample.r1_tgidx.fastq.gz"),
                str(CUSTOM_SMALL_R2),
                chemistry_name="carmack_custom_seq_1_0",
                n_workers=workers,
            ).prepare_reads(output_dir=str(out_dir), prefix="sample")

        py_dir = tmp_path / "py_chain"
        nat1_dir = tmp_path / "nat1_chain"
        nat4_dir = tmp_path / "nat4_chain"
        run_chain(py_dir, "", 2)
        run_chain(nat1_dir, str(native_bin), 1)
        run_chain(nat4_dir, str(native_bin), 4)
        self._assert_outputs_identical(py_dir, nat1_dir)
        self._assert_outputs_identical(py_dir, nat4_dir)

    def test_four_stage_primd_matches_python_byte_for_byte(
        self, tmp_path: Path, monkeypatch
    ) -> None:
        native_bin = resolve_native_binary()
        assert native_bin is not None
        primd_fq = tmp_path / "primd_R1.fastq.gz"
        _build_primd_input(CUSTOM_SMALL_R1, primd_fq)

        def run_chain(out_dir: Path, bin_value: str) -> None:
            out_dir.mkdir()
            monkeypatch.setenv(NATIVE_BIN_ENV, bin_value)
            BarcodeExtractor(
                str(primd_fq), chemistry_name="carmack_custom_seq_1_0_primd", n_workers=2
            ).extract_barcodes(output_dir=str(out_dir), prefix="sample")
            UmiExtractor(
                str(out_dir / "sample.r1_annotated.fastq.gz"),
                chemistry_name="carmack_custom_seq_1_0_primd",
            ).extract_umis(output_dir=str(out_dir), prefix="sample")
            TargetAssigner(
                str(out_dir / "sample.r1_umi.fastq.gz"),
                chemistry_name="carmack_custom_seq_1_0_primd",
                n_workers=2,
            ).assign_targets(output_dir=str(out_dir), prefix="sample")
            ReadPreparer(
                str(out_dir / "sample.r1_tgidx.fastq.gz"),
                str(CUSTOM_SMALL_R2),
                chemistry_name="carmack_custom_seq_1_0_primd",
                n_workers=2,
            ).prepare_reads(output_dir=str(out_dir), prefix="sample")

        py_dir = tmp_path / "py_primd"
        nat_dir = tmp_path / "nat_primd"
        run_chain(py_dir, "")
        run_chain(nat_dir, str(native_bin))
        self._assert_outputs_identical(py_dir, nat_dir)
