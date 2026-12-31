import csv
import logging
import os
from contextlib import ExitStack
from typing import Optional

import pysam

from carmack.utils import get_prefix, progress_bar

log = logging.getLogger(__name__)

# Batch Rich progress updates so per-read BAM streaming does not contend on
# Rich's lock and timing deque on every alignment record.
_PROGRESS_BATCH_SIZE = 4096


def _debug_handler_active(logger: logging.Logger) -> bool:
    """Return True only if ``logger`` (or an ancestor) has a handler accepting DEBUG."""
    if not logger.isEnabledFor(logging.DEBUG):
        return False
    current: logging.Logger | None = logger
    while current is not None:
        for handler in current.handlers:
            if handler.level <= logging.DEBUG:
                return True
        if not current.propagate:
            break
        current = current.parent
    return False


def _index_total_reads(bam: pysam.AlignmentFile) -> int | None:
    """Read total record count from the BAM index without a full linear scan."""
    try:
        return bam.mapped + bam.unmapped
    except ValueError:
        return None


class TagDedup:
    """
    Class that tags reads in BAM file with barcode and optionally removes
    duplicates.
    """

    def __init__(self, bam: str, bai: str, bc_valid_csv: str, umi_map: str | None = None) -> None:
        self.bam = bam
        self.bai = bai
        self.bc_valid_csv = bc_valid_csv
        self.umi_map = umi_map

        log.debug(
            f"TagDedup object created with BAM: {bam}, BAI: {bai},"
            f" valid barcodes CSV: {bc_valid_csv}, and UMI map: {umi_map}"
        )

    def _tag(
        self,
        untagged_bam: pysam.AlignmentFile,
        tagged_bam: pysam.AlignmentFile,
        bc_dict: dict,
        umi_dict: dict[str, tuple[str, str]] | None = None,
        dedup_bam: pysam.AlignmentFile | None = None,
        multiqc_log: Optional[csv.writer] = None,
    ) -> None:
        """
        Tag reads in untagged BAM file with barcode, duplicates and write to
        tagged BAM file.

        When ``umi_dict`` is provided, reads present in the map are additionally
        tagged with their raw (``UR``) and corrected (``UB``) UMI and the
        corrected UMI is used as an extra deduplication dimension. When
        ``umi_dict`` is ``None`` the behaviour is unchanged.

        When ``dedup_bam`` is also provided, non-duplicate reads are streamed
        directly into ``dedup_bam`` in the same pass, avoiding a full second
        read and decompression of the tagged BAM.
        """
        total_reads = _index_total_reads(untagged_bam)
        log.info(f"Starting to tag reads in BAM file. Total reads to process: {total_reads}")
        tag_count: int = 0
        unique_count: int = 0
        debug_active = _debug_handler_active(log)

        # The indexed BAM is coordinate sorted. Once we leave a start position
        # no later read can share its duplicate key, even on the reverse strand.
        pos_ref: int = -2
        pos_start: int = -2
        seen: set[tuple[int, str, str | None]] = set()
        bc_get = bc_dict.get
        umi_get = umi_dict.get if umi_dict is not None else None
        write_tagged = tagged_bam.write
        write_dedup = dedup_bam.write if dedup_bam is not None else None

        with progress_bar(unit="reads") as pbar:
            task = pbar.add_task("Tagging reads", total=total_reads)
            pending = 0
            for read in untagged_bam.fetch():
                read_name = read.query_name

                # Check if CB tag already exists
                if read.has_tag("CB"):
                    log.error(
                        f"Input BAM file read with CB tag detected (read name: {read_name}). Exiting."
                    )
                    raise ValueError("Input BAM file reads already has 'CB' tags.")

                # Log unpaired reads
                if not read.is_paired:
                    log.warning(f"Read {read_name} is not paired.")

                # Check if read has a barcode
                barcode = bc_get(read_name)
                if barcode is None:
                    log.warning(
                        f"Read {read_name} does not have a barcode in barcodes CSV"
                        " and will be skipped."
                    )
                    continue

                # Get barcode and tag read
                read.set_tag("CB", barcode)
                # CR (raw cell barcode) currently mirrors CB: tag_dedup only
                # receives the corrected/matched barcode from bc_dict, so no
                # distinct raw cell barcode is available yet. Set CR to the same
                # value until a raw barcode is carried through the read->barcode
                # map (a future enhancement).
                read.set_tag("CR", barcode)
                if debug_active:
                    log.debug(
                        f"Tagged read {read_name} (paired: {read.is_paired})"
                        f" with barcode {barcode}"
                    )

                # Tag corrected UMI (UR/UB) when a UMI map is provided. Reads
                # absent from the map fall back to a None corrected UMI, so they
                # deduplicate exactly as in non-UMI mode.
                ub: str | None = None
                if umi_get is not None:
                    umi_pair = umi_get(read_name)
                    if umi_pair is not None:
                        ur, ub = umi_pair
                        read.set_tag("UR", ur)
                        read.set_tag("UB", ub)

                ref_id = read.reference_id
                ref_start = read.reference_start
                if ref_id != pos_ref or ref_start != pos_start:
                    seen.clear()
                    pos_ref = ref_id
                    pos_start = ref_start

                # Template length is signed. Missing corrected UMIs share the
                # same key as each other, separate from any observed UMI.
                key = (read.template_length, barcode, ub)
                duplicate = key in seen
                if duplicate:
                    if debug_active:
                        log.debug(f"Duplicate read detected: {read_name}")
                else:
                    seen.add(key)
                read.set_tag("DU", duplicate)

                # Write tagged read to tagged BAM file
                write_tagged(read)
                tag_count += 1
                if write_dedup is not None and not duplicate:
                    write_dedup(read)
                    unique_count += 1

                pending += 1
                if pending >= _PROGRESS_BATCH_SIZE:
                    pbar.update(task, advance=pending)
                    pending = 0

            if pending:
                pbar.update(task, advance=pending)

            log.info(f"Finished tagging reads. Total reads tagged:{tag_count}")

        if multiqc_log is not None:
            multiqc_log.writerow(["unique_reads", "duplicate_reads"])
            multiqc_log.writerow([unique_count, tag_count - unique_count])

    def _dedup(
        self,
        tagged_bam: pysam.AlignmentFile,
        dedup_bam: pysam.AlignmentFile,
        multiqc_log: Optional[csv.writer] = None,
    ):
        """
        Filter reads in tagged BAM file to remove duplicates.
        """
        total_reads = _index_total_reads(tagged_bam)
        log.info(
            f"Starting to deduplicate reads in tagged BAM file. Total "
            f"reads to process: {total_reads}"
        )

        processed_count: int = 0
        unique_count: int = 0
        write_dedup = dedup_bam.write

        with progress_bar(unit="reads") as pbar:
            task = pbar.add_task("Deduplicating reads", total=total_reads)
            pending = 0
            for read in tagged_bam.fetch():
                try:
                    dup_tag = read.get_tag("DU")
                except KeyError:
                    log.error("Read does not have a DU tag. Exiting.")
                    raise ValueError("Read does not have a DU tag.") from None

                if not isinstance(dup_tag, int):
                    log.error("Read has an invalid DU tag (non-int). Exiting.")
                    raise ValueError("Read has an invalid DU tag (non-int).")

                if dup_tag not in (0, 1):
                    log.error("Read has an invalid DU tag (not 0 or 1). Exiting.")
                    raise ValueError("Read has an invalid DU tag (not 0 or 1).")

                processed_count += 1
                if dup_tag == 0:
                    write_dedup(read)
                    unique_count += 1

                pending += 1
                if pending >= _PROGRESS_BATCH_SIZE:
                    pbar.update(task, advance=pending)
                    pending = 0

            if pending:
                pbar.update(task, advance=pending)

        # MultiQC log
        # Two reads for one read-pair
        if multiqc_log is not None:
            multiqc_log.writerow(["unique_reads", "duplicate_reads"])
            multiqc_log.writerow([unique_count, processed_count - unique_count])

    def tag_dedup_reads(self, dedup: bool, output_dir: str, prefix: Optional[str] = None) -> None:
        """
        Generate a tagged BAM file and TSV file with filtered reads coordinates
        with associated barcodes. If `dedup = TRUE`, also generate a
        deduplicated BAM file from the tagged BAM file and log duplicate counts.
        """
        # Set prefix, if non specified
        if prefix is None:
            prefix = get_prefix(self.bam)

        # Init
        BAM_TAGGED_PATH = os.path.join(output_dir, prefix + ".tagged.bam")
        BAM_DEDUP_PATH = os.path.join(output_dir, prefix + ".dedup.tagged.bam")
        MULTIQC_CSV_PATH = os.path.join(output_dir, prefix + ".dedup.stats_mqc.log")

        # Read barcodes from CSV
        with open(self.bc_valid_csv, "r") as valid_barcodes:
            csv_reader = csv.reader(valid_barcodes)
            bc_dict = {line[0].split(" ", 1)[0]: line[1] for line in csv_reader}
        log.debug(f"Loaded {len(bc_dict)} valid barcodes.")

        # Read the corrected UMI map, if provided. Fixed upstream contract:
        # TAB-separated, no header, columns read_id, barcode, UR, UB.
        umi_dict: dict[str, tuple[str, str]] | None = None
        if self.umi_map is not None:
            with open(self.umi_map, "r") as umi_map_file:
                umi_reader = csv.reader(umi_map_file, delimiter="\t")
                umi_dict = {row[0]: (row[2], row[3]) for row in umi_reader}
            log.debug(f"Loaded {len(umi_dict)} UMI map entries.")

        # Tag (and optionally deduplicate in the same pass) to avoid a second full BAM scan
        with ExitStack() as stack:
            input_bam = stack.enter_context(
                pysam.AlignmentFile(self.bam, "rb", index_filename=self.bai)
            )
            bam_tagged = stack.enter_context(
                pysam.AlignmentFile(BAM_TAGGED_PATH, "wb", header=input_bam.header)
            )
            bam_dedup: pysam.AlignmentFile | None = None
            multiqc_csv_writer: Optional[csv.writer] = None
            if dedup:
                bam_dedup = stack.enter_context(
                    pysam.AlignmentFile(BAM_DEDUP_PATH, "wb", header=input_bam.header)
                )
                multiqc_csv = stack.enter_context(open(MULTIQC_CSV_PATH, mode="w", newline=""))
                multiqc_csv_writer = csv.writer(multiqc_csv)

            self._tag(
                input_bam,
                bam_tagged,
                bc_dict,
                umi_dict,
                dedup_bam=bam_dedup,
                multiqc_log=multiqc_csv_writer,
            )

        pysam.index(BAM_TAGGED_PATH)
        log.info(
            f"Tagged BAM file written to {BAM_TAGGED_PATH} with a corresponding BAI index file."
        )

        if not dedup:
            return

        pysam.index(BAM_DEDUP_PATH)
        log.info(
            f"Deduplicated BAM file written to {BAM_DEDUP_PATH} with "
            "a corresponding BAI index file."
        )
        log.info(f"MultiQC log written to {MULTIQC_CSV_PATH}.")
