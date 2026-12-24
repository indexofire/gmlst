"""FASTA file helpers: counting, validation, merging, and wrapped output.

Sequences are uppercased on read and gzip-compressed input is handled
transparently via :func:`gmlst.utils.open_text`.
"""

from __future__ import annotations

import os
import tempfile
import time
from collections.abc import Iterator
from contextlib import suppress
from pathlib import Path
from typing import TextIO

from gmlst.utils import open_text

_MERGE_CHUNK_SIZE = 1 << 20


def count_fasta_records(path: Path) -> int:
    """Count the number of FASTA records (> headers) in *path*."""
    if not path.exists():
        return 0
    try:
        with open_text(path) as handle:
            return sum(1 for line in handle if line.startswith(">"))
    except OSError:
        return 0


def count_profile_rows(path: Path) -> int:
    """Count non-empty data rows in a profile TSV (excludes header)."""
    if not path.exists():
        return 0
    count = 0
    with path.open() as handle:
        for line in handle:
            if line.strip():
                count += 1
    return max(count - 1, 0)


def utc_now_iso() -> str:
    """Return current UTC time as ISO 8601 string."""
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def iter_fasta_records(path: Path) -> Iterator[tuple[str, str]]:
    """Yield ``(header, sequence)`` pairs from a FASTA file.

    The header is the first whitespace-delimited token after ``>`` and
    the sequence is uppercased.
    """
    header: str | None = None
    chunks: list[str] = []
    with open_text(path) as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks).upper()
                tokens = line[1:].split()
                if not tokens:
                    raise ValueError(
                        f"Malformed FASTA file '{path}' (line {line_no}): "
                        "empty record header"
                    )
                header = tokens[0]
                chunks = []
                continue
            chunks.append(line)
    if header is not None:
        yield header, "".join(chunks).upper()


def iter_fasta_sequences(path: Path) -> Iterator[str]:
    """Yield only the (uppercased) sequences of a FASTA file."""
    for _header, sequence in iter_fasta_records(path):
        yield sequence


def write_wrapped_fasta(
    handle: TextIO,
    header: str,
    sequence: str,
    *,
    width: int = 60,
) -> None:
    """Write one FASTA record: ``>`` header line plus wrapped sequence."""
    handle.write(f">{header}\n")
    write_wrapped_sequence(handle, sequence, width=width)


def is_valid_fasta(path: Path) -> bool:
    """Check that *path* is a non-empty file containing at least one FASTA record."""
    try:
        if path.stat().st_size == 0:
            return False
        has_header = False
        has_sequence = False
        with open_text(path) as handle:
            for raw in handle:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    has_header = True
                else:
                    has_sequence = True
                if has_header and has_sequence:
                    return True
    except OSError:
        return False
    return False


def write_wrapped_sequence(
    handle: TextIO,
    sequence: str,
    *,
    width: int = 60,
) -> None:
    """Write *sequence* in fixed-width lines of *width* bases each."""
    for index in range(0, len(sequence), width):
        handle.write(sequence[index : index + width] + "\n")


def merge_fasta_files(allele_fastas: list[Path], dest: Path) -> Path:
    """Concatenate sorted allele FASTAs atomically into a single output file.

    Handles plain and ``.gz`` inputs via :func:`gmlst.utils.open_text`,
    inserts a newline before the next non-empty file when the preceding
    non-empty file does not end with ``\\n``, and streams through a temp file
    in ``dest.parent`` replaced via :func:`os.replace`.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=dest.parent, prefix=f"{dest.name}.", suffix=".tmp"
    )
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as out:
            needs_newline = False
            for fasta in sorted(allele_fastas):
                saw_data = False
                last_char = ""
                with open_text(fasta) as fh:
                    while chunk := fh.read(_MERGE_CHUNK_SIZE):
                        if not saw_data and needs_newline:
                            out.write("\n")
                        out.write(chunk)
                        saw_data = True
                        last_char = chunk[-1]
                if saw_data:
                    needs_newline = last_char != "\n"
        os.replace(tmp_path, dest)
    except BaseException:
        with suppress(OSError):
            # Temp file may already have been replaced or removed; keep original error.
            tmp_path.unlink()
        raise
    return dest
