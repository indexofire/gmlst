from __future__ import annotations

import gzip
from collections.abc import Iterator
from contextlib import contextmanager
from io import StringIO
from pathlib import Path

import pytest

import gmlst.fasta_io as fasta_io
from gmlst.core.refinement_helpers import _write_merged_fasta_impl
from gmlst.fasta_io import (
    is_valid_fasta,
    iter_fasta_records,
    iter_fasta_sequences,
    merge_fasta_files,
    write_wrapped_fasta,
)


def test_iter_fasta_sequences_reads_plain_and_uppercases(tmp_path: Path) -> None:
    fasta = tmp_path / "alleles.fasta"
    fasta.write_text(">abc_1\natgc\n>abc_2\nTTaa\n")

    assert list(iter_fasta_sequences(fasta)) == ["ATGC", "TTAA"]


def test_iter_fasta_records_reads_gzip_and_preserves_headers(tmp_path: Path) -> None:
    fasta = tmp_path / "alleles.fasta.gz"
    with gzip.open(fasta, "wt") as handle:
        handle.write(">abc_1 description\natgc\n>abc-2 other\nTTaa\n")

    assert list(iter_fasta_records(fasta)) == [
        ("abc_1", "ATGC"),
        ("abc-2", "TTAA"),
    ]


def test_write_wrapped_fasta_wraps_to_width() -> None:
    handle = StringIO()

    write_wrapped_fasta(handle, "abc_1", "A" * 65, width=60)

    assert handle.getvalue() == f">abc_1\n{'A' * 60}\n{'A' * 5}\n"


def test_iter_fasta_records_rejects_empty_header(tmp_path: Path) -> None:
    fasta = tmp_path / "empty_header.fasta"
    fasta.write_text(">   \nACGT\n", encoding="utf-8")

    with pytest.raises(ValueError, match="empty record header"):
        list(iter_fasta_records(fasta))


def test_merge_fasta_files_inserts_newline_handles_gz_empty_and_crlf(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Exercise multi-chunk streaming without inserting newlines inside a single file.
    monkeypatch.setattr(fasta_io, "_MERGE_CHUNK_SIZE", 5)

    f1 = tmp_path / "01_a.fasta.gz"
    with gzip.open(f1, "wt", encoding="utf-8") as handle:
        handle.write(">a_1\nACGTACGT")  # no trailing newline

    f2 = tmp_path / "02_empty.fasta"
    f2.write_text("", encoding="utf-8")

    f3 = tmp_path / "03_crlf.fasta"
    f3.write_bytes(b">b_1\r\nTTTTGGGG\r\n")

    f4 = tmp_path / "04_c.fasta"
    f4.write_text(">c_1\nCCCC", encoding="utf-8")

    dest = tmp_path / "nested" / "alleles.fasta"
    returned = merge_fasta_files([f4, f2, f3, f1], dest)

    assert returned == dest
    assert dest.read_bytes() == b">a_1\nACGTACGT\n>b_1\nTTTTGGGG\n>c_1\nCCCC"
    assert list(iter_fasta_records(dest)) == [
        ("a_1", "ACGTACGT"),
        ("b_1", "TTTTGGGG"),
        ("c_1", "CCCC"),
    ]


def test_merge_fasta_files_empty_input_list(tmp_path: Path) -> None:
    dest = tmp_path / "out" / "empty.fasta"
    assert merge_fasta_files([], dest) == dest
    assert dest.read_text(encoding="utf-8") == ""


def test_merge_fasta_files_atomic_replace_and_cleanup_on_error(
    tmp_path: Path,
) -> None:
    dest = tmp_path / "alleles.fasta"
    dest.write_text(">existing\nAAAA\n", encoding="utf-8")
    good = tmp_path / "01_good.fasta"
    good.write_text(">new\nCCCC\n", encoding="utf-8")
    missing = tmp_path / "02_missing.fasta"

    with pytest.raises(FileNotFoundError):
        merge_fasta_files([good, missing], dest)

    assert dest.read_text(encoding="utf-8") == ">existing\nAAAA\n"
    assert list(tmp_path.glob("*.tmp")) == []


def test_merge_fasta_files_cleans_temp_file_when_replace_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    dest = tmp_path / "alleles.fasta"
    dest.write_text(">existing\nAAAA\n", encoding="utf-8")
    good = tmp_path / "good.fasta"
    good.write_text(">new\nCCCC\n", encoding="utf-8")

    seen_parents: list[Path] = []

    def _boom(src: Path, dst: Path) -> None:
        seen_parents.append(Path(src).parent)
        raise OSError("simulated replace failure")

    monkeypatch.setattr(fasta_io.os, "replace", _boom)

    with pytest.raises(OSError, match="simulated replace failure"):
        merge_fasta_files([good], dest)

    assert seen_parents == [dest.parent]
    assert dest.read_text(encoding="utf-8") == ">existing\nAAAA\n"
    assert list(tmp_path.glob("*.tmp")) == []


def test_write_merged_fasta_impl_handles_missing_newline_gz_and_atomicity(
    tmp_path: Path,
) -> None:
    f1 = tmp_path / "01.tfa.gz"
    with gzip.open(f1, "wt", encoding="utf-8") as handle:
        handle.write(">loc1_1\nATGC")  # no trailing newline
    f2 = tmp_path / "02.tfa"
    f2.write_text(">loc2_1\nGGCC\n", encoding="utf-8")

    out = tmp_path / "sub" / "merged.fasta"
    _write_merged_fasta_impl([f2, f1], out)

    assert out.read_text(encoding="utf-8") == ">loc1_1\nATGC\n>loc2_1\nGGCC\n"

    with pytest.raises(FileNotFoundError):
        _write_merged_fasta_impl([f1, tmp_path / "03_missing.tfa"], out)

    assert out.read_text(encoding="utf-8") == ">loc1_1\nATGC\n>loc2_1\nGGCC\n"
    assert list(out.parent.glob("*.tmp")) == []


def test_is_valid_fasta_early_exits_and_handles_edge_cases(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Large multi-record file: must return True immediately after first valid record.
    large = tmp_path / "large.fasta"
    large.write_text(
        "".join(f">rec_{i}\nACGTACGT\n" for i in range(500)),
        encoding="utf-8",
    )

    real_open_text = fasta_io.open_text
    lines_read = 0

    @contextmanager
    def _counting_open_text(path: Path) -> Iterator[Iterator[str]]:
        def _iter_lines(handle: Iterator[str]) -> Iterator[str]:
            nonlocal lines_read
            for line in handle:
                lines_read += 1
                yield line

        with real_open_text(path) as handle:
            yield _iter_lines(handle)

    monkeypatch.setattr(fasta_io, "open_text", _counting_open_text)
    assert is_valid_fasta(large) is True
    assert lines_read == 2

    # Restore real open_text for edge-case checks.
    monkeypatch.setattr(fasta_io, "open_text", real_open_text)

    assert is_valid_fasta(tmp_path / "missing.fasta") is False
    assert is_valid_fasta(tmp_path) is False

    empty = tmp_path / "empty.fasta"
    empty.write_text("", encoding="utf-8")
    assert is_valid_fasta(empty) is False

    blank = tmp_path / "blank.fasta"
    blank.write_text("\n   \n\t\n", encoding="utf-8")
    assert is_valid_fasta(blank) is False

    header_only = tmp_path / "header_only.fasta"
    header_only.write_text(">h1\n>h2\n", encoding="utf-8")
    assert is_valid_fasta(header_only) is False

    seq_only = tmp_path / "seq_only.fasta"
    seq_only.write_text("ACGT\nTGCA\n", encoding="utf-8")
    assert is_valid_fasta(seq_only) is False

    seq_before_header = tmp_path / "seq_before_header.fasta"
    seq_before_header.write_text("ACGT\n>h1\n", encoding="utf-8")
    assert is_valid_fasta(seq_before_header) is True

    gz = tmp_path / "valid.fasta.gz"
    with gzip.open(gz, "wt", encoding="utf-8") as fh:
        fh.write(">g1\nACGT\n>g2\nTTTT\n")
    assert is_valid_fasta(gz) is True
