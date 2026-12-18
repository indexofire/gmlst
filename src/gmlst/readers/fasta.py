"""FASTA reader utilities."""

from __future__ import annotations

from collections.abc import Generator
from dataclasses import dataclass
from pathlib import Path

from gmlst.utils import open_text


@dataclass
class FastaRecord:
    """One FASTA sequence record."""

    header: str
    sequence: str

    @property
    def seq_id(self) -> str:
        """First whitespace-delimited token of the header."""
        parts = self.header.split()
        if not parts:
            raise ValueError("FASTA record has an empty header")
        return parts[0]

    @property
    def length(self) -> int:
        """Number of bases in this record."""
        return len(self.sequence)


class FastaReader:
    """Streaming FASTA parser (supports plain and gzip-compressed files)."""

    def __init__(self, path: Path) -> None:
        self.path = path

    def records(self) -> Generator[FastaRecord, None, None]:
        """Yield :class:`FastaRecord` objects one at a time."""
        current_header: str | None = None
        seq_parts: list[str] = []

        def _emit() -> FastaRecord | None:
            if current_header is not None:
                return FastaRecord(current_header, "".join(seq_parts))
            return None

        with open_text(self.path) as fh:
            for line_no, raw_line in enumerate(fh, start=1):
                line = raw_line.rstrip()
                if not line:
                    continue
                if line.startswith(">"):
                    header_text = line[1:].strip()
                    if not header_text:
                        raise ValueError(
                            f"Malformed FASTA file '{self.path}' (line {line_no}): "
                            "empty record header"
                        )
                    record = _emit()
                    if record is not None:
                        yield record
                    current_header = header_text
                    seq_parts = []
                else:
                    seq_parts.append(line.upper())

        record = _emit()
        if record is not None:
            yield record

    def to_dict(self) -> dict[str, str]:
        """Return all sequences as ``{seq_id: sequence}``."""
        return {r.seq_id: r.sequence for r in self.records()}

    def total_length(self) -> int:
        """Sum of all sequence lengths (useful for genome size estimate)."""
        return sum(r.length for r in self.records())
