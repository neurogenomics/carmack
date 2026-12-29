from functools import cached_property

from .gzip_file import GzipFile
from .subprocess_stream import SubprocessStream

GZIP_SUFFIX = ".gz"
LZ4_SUFFIX = ".lz4"
LINES_PER_READ = 4
LINES_PER_PAIRED_READ = 8


class FastqFile(GzipFile):
    """
    Class that can read/write fastq files in raw or gz format
    """

    def __init__(self, filename: str, paired_end: bool = False):
        """
        Initialise the FastqFile object
        """
        self.filename = filename
        self.paired_end = paired_end
        super().__init__(filename)

    @cached_property
    def reads_count(self) -> int:
        """
        Count the total number of reads in the FASTQ file.

        Returns:
            int: Total number of reads in the file.
        """
        line_count = 0

        if self.compressor is not None:
            stream = SubprocessStream([self.compressor, "-c", "-d", self.filename], mode="r")
        else:
            stream = open(self.filename, "r")

        with stream as fastq_file:
            for line in fastq_file:
                if not line.strip():
                    continue
                line_count += 1

        lines_per_record = LINES_PER_PAIRED_READ if self.paired_end else LINES_PER_READ
        if line_count % lines_per_record:
            raise ValueError(
                f"Invalid FASTQ {self.filename!r}: incomplete record or interleaved pair "
                f"({line_count} lines; expected a multiple of {lines_per_record})."
            )
        return line_count // lines_per_record

    def open_read_iterator(self, as_string: bool = False):
        """Yield complete four-line FASTQ records, rejecting malformed or truncated input.

        ``paired_end`` means interleaved records in one file. With ``as_string=True``
        every field is text for both plain and compressed inputs. The legacy default
        retains the underlying stream's type (text for plain, bytes for compressed).
        """
        is_bytes = self.compressor is not None
        at = b"@" if is_bytes else "@"
        plus = b"+" if is_bytes else "+"
        decode_fields = as_string and is_bytes
        paired_end = self.paired_end

        if is_bytes:
            stream = SubprocessStream([self.compressor, "-c", "-d", self.filename], mode="r")
        else:
            stream = open(self.filename, "r")

        pending_mate = None
        partial_error = None
        record_number = 0
        with stream as fastq_file:
            it = iter(fastq_file)
            for header in it:
                header = header.rstrip()
                if not header:
                    continue
                record_number += 1
                seq = next(it, None)
                separator = next(it, None)
                qual = next(it, None)
                if seq is None or separator is None or qual is None:
                    partial_error = ValueError(
                        f"Invalid FASTQ {self.filename!r} at record {record_number}: "
                        "incomplete four-line record."
                    )
                    break

                seq = seq.rstrip()
                separator = separator.rstrip()
                qual = qual.rstrip()

                if not header.startswith(at) or len(header) == 1:
                    raise ValueError(
                        f"Invalid FASTQ {self.filename!r} at record {record_number}: "
                        "expected a non-empty @ read header."
                    )
                if not separator.startswith(plus):
                    raise ValueError(
                        f"Invalid FASTQ {self.filename!r} at record {record_number}: "
                        "expected a + separator."
                    )
                if len(seq) != len(qual):
                    raise ValueError(
                        f"Invalid FASTQ {self.filename!r} at record {record_number}: "
                        f"sequence and quality lengths differ ({len(seq)} != {len(qual)})."
                    )

                if decode_fields:
                    fields = (
                        header[1:].decode("UTF-8"),
                        seq.decode("UTF-8"),
                        qual.decode("UTF-8"),
                    )
                else:
                    fields = (header[1:], seq, qual)

                if not paired_end:
                    yield fields
                elif pending_mate is None:
                    pending_mate = fields
                else:
                    yield (*pending_mate, *fields)
                    pending_mate = None

        # Check the decompressor's exit status first: a broken gzip stream should retain
        # its more informative compressor failure, including when it cut a record short.
        if partial_error is not None:
            raise partial_error
        if pending_mate is not None:
            raise ValueError(
                f"Invalid FASTQ {self.filename!r} at record {record_number}: "
                "interleaved input ends without the second mate."
            )

    @staticmethod
    def write_read(file_stream, name: str, seq: str, qual: str) -> None:
        """Writes a single read to a fastq file"""
        file_stream.write(("@" + name + "\n").encode("UTF-8"))
        file_stream.write((seq + "\n").encode("UTF-8"))
        file_stream.write(("+\n").encode("UTF-8"))
        file_stream.write((qual + "\n").encode("UTF-8"))
