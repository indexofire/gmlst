"""FASTQ reader utilities."""

from __future__ import annotations

from collections.abc import Generator
from dataclasses import dataclass
from pathlib import Path

from gmlst.utils import open_text


@dataclass
class FastqRecord:
    """One FASTQ read."""

    header: str
    sequence: str
    quality: str

    @property
    def read_id(self) -> str:
        """Read identifier without the leading ``@``."""
        parts = self.header.split()
        if not parts:
            raise ValueError("FASTQ record has an empty header")
        identifier = parts[0].removeprefix("@")
        if not identifier:
            raise ValueError("FASTQ record has an empty read identifier")
        return identifier

    @property
    def length(self) -> int:
        """Number of bases in the read."""
        return len(self.sequence)


class FastqReader:
    """Streaming FASTQ parser (supports plain and gzip-compressed files).

    Reads standard 4-line FASTQ format only (no multi-line sequences).
    """

    def __init__(self, path: Path) -> None:
        self.path = path

    def records(self) -> Generator[FastqRecord, None, None]:
        """Yield :class:`FastqRecord` objects one at a time.

        Skips blank lines between records and raises ``ValueError`` if any
        record is truncated or malformed.
        """
        with open_text(self.path) as fh:
            record_num = 0
            while True:
                raw_header = fh.readline()
                if raw_header == "":
                    break
                header = raw_header.rstrip("\r\n")
                if not header.strip():
                    continue

                record_num += 1
                if not header.startswith("@"):
                    raise ValueError(
                        f"Malformed FASTQ record #{record_num} in '{self.path}': "
                        f"expected header starting with '@', got {header!r}"
                    )
                if not header[1:].strip():
                    raise ValueError(
                        f"Malformed FASTQ record #{record_num} in '{self.path}': "
                        "empty read header after '@'"
                    )

                raw_seq = fh.readline()
                raw_sep = fh.readline()
                raw_qual = fh.readline()
                if raw_seq == "" or raw_sep == "" or raw_qual == "":
                    raise ValueError(
                        f"Truncated FASTQ record #{record_num} ({header!r}) "
                        f"in '{self.path}'"
                    )

                sequence = raw_seq.rstrip("\r\n").upper()
                separator = raw_sep.rstrip("\r\n")
                quality = raw_qual.rstrip("\r\n")

                if not separator.startswith("+"):
                    raise ValueError(
                        f"Malformed FASTQ record #{record_num} ({header!r}) "
                        f"in '{self.path}': expected '+' separator, got {separator!r}"
                    )
                if not sequence:
                    raise ValueError(
                        f"Malformed FASTQ record #{record_num} ({header!r}) "
                        f"in '{self.path}': empty sequence"
                    )
                if len(quality) != len(sequence):
                    raise ValueError(
                        f"Malformed FASTQ record #{record_num} ({header!r}) "
                        f"in '{self.path}': sequence length ({len(sequence)}) "
                        f"does not match quality length ({len(quality)})"
                    )
                yield FastqRecord(header, sequence, quality)

    def estimate_coverage(self, genome_size: int) -> float:
        """Estimate sequencing depth as total_bases / genome_size.

        Parameters
        ----------
        genome_size:
            Expected genome size in base pairs.
        """
        if genome_size <= 0:
            return 0.0
        total_bases = sum(r.length for r in self.records())
        return total_bases / genome_size

    def read_count(self) -> int:
        """Count total reads (requires full file scan)."""
        return sum(1 for _ in self.records())
