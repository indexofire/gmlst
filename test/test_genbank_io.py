"""Tests for GenBank/EMBL flat-file input support (gmlst.genbank_io)."""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest
from click.testing import CliRunner

from gmlst.fasta_io import iter_fasta_records
from gmlst.genbank_io import (
    ensure_fasta_samples,
    is_genbank_path,
    iter_records,
)
from gmlst.readers.sample import SampleInput

_GBK_TWO_CONTIGS = """\
LOCUS       contig0001       60 bp    DNA     linear   BCT
DEFINITION  Test sequence one.
FEATURES             Location/Qualifiers
ORIGIN
        1 acgtacgtac gtacgtacgt gtacgtacgt gtacgtacgt gtacgtacgt
       61 gtacgtacgt
//
LOCUS       contig0002       24 bp    DNA     linear   BCT
ORIGIN
        1 tttaggccta ggccaattga gc
//
"""

_EML_ONE = """\
ID   X12345; SV 1; linear; DNA; STD; 60 BP.
XX
AC   X12345;
XX
SQ   Sequence 60 BP; 15 A; 15 C; 15 G; 15 T;
     acgtacgtac gtacgtacgt gtacgtacgt gtacgtacgt gtacgtacgt
     gtacgtacgt
//
"""


_GBK_SEQ1 = ("acgtacgtac" + "gtacgtacgt" * 5).upper()
_GBK_SEQ2 = "TTTAGGCCTAGGCCAATTGAGC"


def _write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def _write_gzip(path: Path, text: str) -> Path:
    with gzip.open(path, "wt") as handle:
        handle.write(text)
    return path


# ---------------------------------------------------------------------------
# is_genbank_path
# ---------------------------------------------------------------------------


def test_is_genbank_path_recognizes_supported_extensions(tmp_path: Path) -> None:
    for name in ("a.gbk", "b.gb", "c.gbff", "d.embl", "e.gbk.gz", "f.embl.gz"):
        assert is_genbank_path(tmp_path / name), name
    for name in ("g.fna", "h.fasta", "i.fastq", "j.fq.gz", "k.txt"):
        assert not is_genbank_path(tmp_path / name), name


# ---------------------------------------------------------------------------
# GenBank parsing
# ---------------------------------------------------------------------------


def test_iter_records_genbank_multi_contig(tmp_path: Path) -> None:
    gbk = _write(tmp_path / "genome.gbff", _GBK_TWO_CONTIGS)

    records = list(iter_records(gbk))

    assert records == [
        ("contig0001", _GBK_SEQ1),
        ("contig0002", _GBK_SEQ2),
    ]


def test_iter_records_genbank_gzipped(tmp_path: Path) -> None:
    gbk = _write_gzip(tmp_path / "genome.gbk.gz", _GBK_TWO_CONTIGS)

    records = list(iter_records(gbk))

    assert [locus for locus, _ in records] == ["contig0001", "contig0002"]


def test_iter_records_genbank_missing_origin_raises(tmp_path: Path) -> None:
    gbk = _write(tmp_path / "bad.gbk", "LOCUS       x1       10 bp    DNA\n//\n")

    import pytest

    with pytest.raises(ValueError, match="bad.gbk"):
        list(iter_records(gbk))


def test_iter_records_genbank_unterminated_record_raises(tmp_path: Path) -> None:
    gbk = _write(tmp_path / "trunc.gbk", "LOCUS       x1\nORIGIN\nacgt\n")

    import pytest

    with pytest.raises(ValueError, match="trunc.gbk"):
        list(iter_records(gbk))


# ---------------------------------------------------------------------------
# EMBL parsing
# ---------------------------------------------------------------------------


def test_iter_records_embl(tmp_path: Path) -> None:
    embl = _write(tmp_path / "genome.embl", _EML_ONE)

    records = list(iter_records(embl))

    assert records == [("X12345", _GBK_SEQ1)]


def test_iter_records_embl_strips_base_count_digits_and_anchors_keywords(
    tmp_path: Path,
) -> None:
    text = (
        "ID   ENA123; SV 1; linear; DNA; STD; 70 BP.\n"
        "XX\n"
        "FT   CDS             1..70\n"
        "                     ID fake_indented_id;\n"
        "                     SQ fake_indented_sq\n"
        "                     //\n"
        "SQ   Sequence 70 BP; 15 A; 15 C; 15 G; 25 T;\n"
        "     acgtacgtac gtacgtacgt gtacgtacgt "
        "gtacgtacgt gtacgtacgt gtacgtacgt        60\n"
        "     //\n"
        f"     tttttttttt{' ' * 63}70\n"
        "//\n"
    )
    embl = _write(tmp_path / "coords.embl", text)

    assert list(iter_records(embl)) == [("ENA123", _GBK_SEQ1 + "T" * 10)]

    nested = _write(
        tmp_path / "nested.embl", "ID   e1;\nSQ\n     acgt 4\nID   e2;\n//\n"
    )
    with pytest.raises(ValueError, match="nested ID"):
        list(iter_records(nested))


@pytest.mark.parametrize("bad_id", ["ID\nSQ\n     acgt 4\n//\n", "ID   ;\n//\n"])
def test_iter_records_embl_missing_id_raises_value_error(
    tmp_path: Path, bad_id: str
) -> None:
    embl = _write(tmp_path / "bad_id.embl", bad_id)

    with pytest.raises(ValueError, match="missing identifier"):
        list(iter_records(embl))


def test_iter_records_genbank_ignores_indented_keywords_and_validates_locus(
    tmp_path: Path,
) -> None:
    text = (
        "LOCUS       contig_a         12 bp    DNA     linear   BCT\n"
        "DEFINITION  Mentions keywords when wrapped.\n"
        "            LOCUS not_a_nested_record\n"
        "            ORIGIN not_sequence_yet\n"
        "            //\n"
        "FEATURES             Location/Qualifiers\n"
        "LOCUS_TAG   ignored_non_keyword\n"
        "ORIGIN      168 bp upstream annotation.\n"
        "        1 acgtacgtac gt\n"
        "//\n"
    )
    gbk = _write(tmp_path / "indented.gbk", text)

    assert list(iter_records(gbk)) == [("contig_a", "ACGTACGTACGT")]

    bare_locus = _write(tmp_path / "bare.gbk", "LOCUS   \nORIGIN\n        1 acgt\n//\n")
    with pytest.raises(ValueError, match="missing identifier"):
        list(iter_records(bare_locus))


# ---------------------------------------------------------------------------
# ensure_fasta_samples
# ---------------------------------------------------------------------------


def test_ensure_fasta_samples_passthrough(tmp_path: Path) -> None:
    fasta = _write(tmp_path / "sample.fna", ">c1\nacgt\n")

    with ensure_fasta_samples((fasta,)) as out:
        assert list(out) == [fasta]


def test_ensure_fasta_samples_converts_genbank(tmp_path: Path) -> None:
    fasta = _write(tmp_path / "keep.fna", ">c1\nacgt\n")
    gbk = _write(tmp_path / "sample.gbk", _GBK_TWO_CONTIGS)

    with ensure_fasta_samples((fasta, gbk)) as out:
        out_list = list(out)
        assert out_list[0] == fasta  # FASTA passes through untouched
        converted = out_list[1]
        assert converted != gbk
        assert converted.suffix == ".fna"
        assert converted.name == "sample.fna"
        assert SampleInput.from_path(converted).sample_id == "sample"
        assert list(iter_fasta_records(converted)) == [
            ("contig0001", _GBK_SEQ1),
            ("contig0002", _GBK_SEQ2),
        ]

    assert not converted.exists()  # temp FASTA cleaned up on context exit


def test_ensure_fasta_samples_preserves_sample_id_without_overwriting_same_names(
    tmp_path: Path,
) -> None:
    dir_a = tmp_path / "a"
    dir_b = tmp_path / "b"
    dir_a.mkdir()
    dir_b.mkdir()
    gbk_a = _write(
        dir_a / "isolate.v1.gbk",
        "LOCUS       cA 4 bp DNA\nORIGIN\n        1 aaaa\n//\n",
    )
    gbk_b = _write_gzip(
        dir_b / "isolate.v1.embl.gz",
        "ID   cB; SV 1;\nSQ   Sequence 4 BP;\n     tttt 4\n//\n",
    )

    with ensure_fasta_samples((gbk_a, gbk_b)) as (out_a, out_b):
        assert out_a != out_b
        assert out_a.parent != out_b.parent
        assert out_a.name == "isolate.v1.fna"
        assert out_b.name == "isolate.v1.fna"
        assert SampleInput.from_path(out_a).sample_id == "isolate.v1"
        assert SampleInput.from_path(out_b).sample_id == "isolate.v1"
        assert list(iter_fasta_records(out_a)) == [("cA", "AAAA")]
        assert list(iter_fasta_records(out_b)) == [("cB", "TTTT")]

    assert not out_a.exists()
    assert not out_b.exists()


# ---------------------------------------------------------------------------
# CLI integration: typing command converts GenBank before running
# ---------------------------------------------------------------------------


def test_typing_mlst_converts_genbank_before_typing(
    tmp_path: Path, monkeypatch
) -> None:
    captured: dict[str, object] = {}

    def fake_run_mlst_like_typing(**kwargs):
        captured.update(kwargs)
        # Read inside the context: the converted temp FASTA only exists
        # for the duration of the typing command.
        captured["records"] = list(iter_fasta_records(list(kwargs["samples"])[0]))

    monkeypatch.setattr(
        "gmlst.commands.typing._run_mlst_like_typing", fake_run_mlst_like_typing
    )

    gbk = _write(tmp_path / "sample.gbk", _GBK_TWO_CONTIGS)

    from gmlst.cli import main

    result = CliRunner().invoke(main, ["typing", "mlst", "-s", "x_1", str(gbk)])

    assert result.exit_code == 0, result.output
    samples = captured.get("samples")
    assert samples is not None
    assert list(samples)[0].suffix == ".fna"
    assert captured["records"] == [
        ("contig0001", _GBK_SEQ1),
        ("contig0002", _GBK_SEQ2),
    ]
