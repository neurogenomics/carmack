"""Parity tests for the optional native barcode extraction backend."""

from __future__ import annotations

import gzip
import json
import os
from pathlib import Path

import pytest
from assertpy import assert_that

from carmack.barcode.barcode_extractor import BarcodeExtractor
from carmack.barcode.native_backend import NATIVE_BIN_ENV, resolve_native_binary
from carmack.chemistry.chemistry_factory import ChemistryFactory
from carmack.chemistry.read_component import ReadComponentType
from tests.utils import strip_report_run_details

CUSTOM_SMALL_R1 = Path("tests/data/golden/custom_seq_1_0_small_R1.fastq.gz")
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
            if name.endswith(".bc_stats.txt"):
                py_text = strip_report_run_details((py_dir / name).read_text())
                native_text = strip_report_run_details((native_dir / name).read_text())
                assert_that(native_text).described_as(name).is_equal_to(py_text)
            elif name.endswith("_mqc.json"):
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


class TestNativeInput:
    @pytest.mark.parametrize("compressed", [True, False])
    def test_native_counts_during_extraction(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, compressed: bool
    ) -> None:
        if resolve_native_binary() is None:
            pytest.skip("requires the native binary")
        from carmack.io.fastq_file import FastqFile

        def no_scan(self: FastqFile) -> int:
            raise AssertionError("unexpected extra pass over the FASTQ")

        monkeypatch.setattr(FastqFile, "reads_count", property(no_scan))
        data = gzip.decompress(CUSTOM_SMALL_R1.read_bytes())
        path = tmp_path / ("reads.fastq.gz" if compressed else "reads.fastq")
        path.write_bytes(gzip.compress(data) if compressed else data)
        extractor = BarcodeExtractor(str(path), "carmack_custom_seq_1_0", n_workers=2)
        extractor.extract_barcodes(str(tmp_path), "sample")
        assert_that(extractor.total_reads).is_equal_to(len(data.splitlines()) // 4)
        assert_that(extractor.batch_size).is_equal_to(extractor.calc_batch_size())

    @pytest.mark.parametrize(("sequence", "seed"), [("", 4), ("NNN", 4), ("ACGT", 5)])
    def test_short_reads_fail_in_both_backends(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, sequence: str, seed: int
    ) -> None:
        binary = resolve_native_binary()
        if binary is None:
            pytest.skip("requires the native binary")
        path = tmp_path / "short.fastq.gz"
        data = f"@short\n{sequence}\n+\n{'I' * len(sequence)}\n"
        path.write_bytes(gzip.compress(data.encode()))
        for name, value in (("reference", "0"), ("native", str(binary))):
            monkeypatch.setenv(NATIVE_BIN_ENV, value)
            extractor = BarcodeExtractor(str(path), "carmack_custom_seq_1_0", kmer_size=seed)
            with pytest.raises(ValueError, match="too short for k-mer matching"):
                extractor.extract_barcodes(str(tmp_path), name)
            assert_that((tmp_path / f"{name}.bc_stats.txt").exists()).is_false()


class TestNativeFraming:
    @pytest.mark.parametrize("compressed", [True, False])
    @pytest.mark.parametrize("defect", ["empty-name", "short", "long", "missing", "after-batch"])
    def test_bad_final_record_cannot_publish_a_summary(
        self, tmp_path: Path, compressed: bool, defect: str
    ) -> None:
        if resolve_native_binary() is None:
            pytest.skip("requires the native binary")
        fields = gzip.decompress(CUSTOM_SMALL_R1.read_bytes()).splitlines()[:4]
        good = b"\n".join(fields) + b"\n"
        if defect == "empty-name":
            fields[0] = b"@"
        elif defect == "short":
            fields[3] = fields[3][:-1]
        elif defect == "long":
            fields[3] += b"I"
        else:
            fields.pop()
        prefix = good * (8192 if defect == "after-batch" else 1)
        payload = prefix + b"\n".join(fields) + b"\n"
        path = tmp_path / ("reads.fastq.gz" if compressed else "reads.fastq")
        path.write_bytes(gzip.compress(payload) if compressed else payload)
        extractor = BarcodeExtractor(str(path), "carmack_custom_seq_1_0", n_workers=2)
        with pytest.raises(ValueError, match="FASTQ"):
            extractor.extract_barcodes(str(tmp_path), "sample")
        assert_that((tmp_path / "sample.bc_stats.txt").exists()).is_false()

    @pytest.mark.parametrize("compressed", [True, False])
    def test_text_framing_preserves_complete_reads(self, tmp_path: Path, compressed: bool) -> None:
        if resolve_native_binary() is None:
            pytest.skip("requires the native binary")
        fields = gzip.decompress(CUSTOM_SMALL_R1.read_bytes()).splitlines()[:4]
        first = b"\r\n".join(fields) + b"\r\n"
        second = b"\n".join(fields)
        spaced = b" \t\n".join(fields) + b"  \n\n"
        for name, data in (("plain", first + second), ("padded", spaced + second + b"\n\n \t")):
            folder = tmp_path / name
            folder.mkdir()
            path = tmp_path / (name + (".fastq.gz" if compressed else ".fastq"))
            path.write_bytes(gzip.compress(data) if compressed else data)
            extractor = BarcodeExtractor(str(path), "carmack_custom_seq_1_0", n_workers=2)
            extractor.extract_barcodes(str(folder), "sample")
            assert_that(extractor.total_reads).is_equal_to(2)
        TestNativeBackendParity._assert_outputs_identical(tmp_path / "plain", tmp_path / "padded")

    @pytest.mark.parametrize("stage", ["umi", "target", "left", "right"])
    def test_bad_quality_is_not_replayed_as_a_noncanonical_annotation(
        self, tmp_path: Path, stage: str
    ) -> None:
        from carmack.assign_targets.target_assigner import TargetAssigner
        from carmack.prepare_reads.read_preparer import ReadPreparer
        from carmack.umi.umi_extractor import UmiExtractor

        route = {"umi": "UMI", "target": "TARGET"}.get(stage, "PREPARE")
        if os.environ.get(f"CARMACK_NATIVE_{route}_BIN", "") in ("", "0"):
            pytest.skip("requires native FASTQ streaming")
        chemistry = "carmack_custom_seq_1_0"
        data = CUSTOM_SMALL_R1.parent
        annotated = {"umi": "r1_annotated", "target": "r1_umi"}.get(stage, "r1_tgidx")
        left = data / "expected" / f"custom_seq_1_0_small_R1.{annotated}.fastq"
        right = data / "custom_seq_1_0_small_R2.fastq.gz"
        first = tmp_path / "left.fastq.gz"
        second = tmp_path / "right.fastq.gz"
        for path, raw in (
            (first, left.read_bytes()),
            (second, gzip.decompress(right.read_bytes())),
        ):
            lines = raw.splitlines()
            if (path == second) == (stage == "right"):
                lines[7] = lines[7][:-1]
            path.write_bytes(gzip.compress(b"\n".join(lines) + b"\n"))

        out = tmp_path / "out"
        out.mkdir()
        with pytest.raises(ValueError, match="FASTQ"):
            if stage == "umi":
                UmiExtractor(str(first), chemistry).extract_umis(str(out), "sample")
            elif stage == "target":
                TargetAssigner(str(first), chemistry).assign_targets(str(out), "sample")
            else:
                ReadPreparer(str(first), str(second), chemistry).prepare_reads(str(out), "sample")
        assert_that(list(out.iterdir())).is_empty()

    @pytest.mark.parametrize("defect", ["incomplete-first", "malformed-after-tab"])
    def test_bad_umi_input_cannot_publish_an_empty_or_truncated_stream(
        self, tmp_path: Path, defect: str
    ) -> None:
        from carmack.umi.umi_extractor import UmiExtractor

        if os.environ.get("CARMACK_NATIVE_UMI_BIN", "") in ("", "0"):
            pytest.skip("requires native UMI streaming")
        source = CUSTOM_SMALL_R1.parent / "expected" / "custom_seq_1_0_small_R1.r1_annotated.fastq"
        lines = source.read_bytes().splitlines()[:4]
        payload = b"\n".join(lines[:3]) + b"\n"
        if defect == "malformed-after-tab":
            lines[0] = lines[0].replace(b" ", b"\t", 1)
            payload = (b"\n".join(lines) + b"\n") * 4096 + payload
        path = tmp_path / "reads.fastq.gz"
        path.write_bytes(gzip.compress(payload))
        previous = tmp_path / "out.r1_umi.fastq.gz"
        previous.write_bytes(b"previous")
        extractor = UmiExtractor(str(path), "carmack_custom_seq_1_0")
        with pytest.raises(ValueError, match="FASTQ"):
            extractor.extract_umis(str(tmp_path), "out")
        assert_that(previous.read_bytes()).is_equal_to(b"previous")
