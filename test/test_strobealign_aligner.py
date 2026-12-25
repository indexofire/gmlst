"""Tests for the strobealign alignment backend (FASTA and FASTQ paths)."""

from __future__ import annotations

import io
from pathlib import Path
from typing import Any

import pytest

from gmlst.aligners import get_aligner
from gmlst.aligners import strobealign as st_mod
from gmlst.aligners.strobealign import StrobealignAligner


class _FakeProc:
    def __init__(self, payload: str) -> None:
        self.stdout = io.BytesIO(payload.encode("utf-8"))
        self.stderr = None
        self.rc = 0

    def wait(self, timeout: float | None = None) -> int:
        del timeout
        return self.rc


def _sam_fastq_rows(seq: str, n: int = 15) -> str:
    return "".join(
        f"r{i}\t0\tabc\t1\t60\t{len(seq)}M\t*\t0\t0\t{seq}\t"
        f"{'I' * len(seq)}\tNM:i:0\tAS:i:200\n"
        for i in range(n)
    )


def _write_alleles(index_dir: Path, seq: str = "ACGT" * 10) -> None:
    index_dir.mkdir(parents=True, exist_ok=True)
    (index_dir / "alleles.fasta").write_text(
        f">abc_1\n{seq}\n>abc_2\n{'TGCA' * 10}\n",
        encoding="utf-8",
    )


def test_registry_resolves_strobealign() -> None:
    assert isinstance(get_aligner("strobealign"), StrobealignAligner)
    assert get_aligner("strobealign").name == "strobealign"
    assert get_aligner("strobealign").supports_fastq is True
    with pytest.raises(ValueError, match="Unknown backend"):
        get_aligner("bstrobealign")


def test_fast_adapters_expose_strobealign_spec() -> None:
    from gmlst._gseek_adapters import fast_strobealign_adapter

    adapter = fast_strobealign_adapter()
    assert adapter.spec.name == "strobealign"
    assert adapter.spec.tools[0].binary == "strobealign"


def test_align_fasta_parses_streaming_sam_and_extracts_sequence(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample_seq = "A" * 20 + "ACGT" * 15 + "T" * 20
    allele_seq = "ACGT" * 15
    genome = tmp_path / "sample.fna"
    genome.write_text(f">ctg1\n{sample_seq}\n", encoding="utf-8")
    index_dir = tmp_path / "idx"
    _write_alleles(index_dir, allele_seq)

    sam = (
        "@HD\tVN:1.6\tSO:unsorted\n"
        "@SQ\tSN:ctg1\tLN:100\n"
        "abc_1\t0\tctg1\t21\t60\t60M\t*\t0\t0\t"
        f"{allele_seq}\t{'I' * len(allele_seq)}\tNM:i:0\tAS:i:120\n"
    )
    captured: dict[str, list[str]] = {}

    def _fake_popen(cmd: list[str], **kwargs: Any) -> _FakeProc:
        del kwargs
        captured["cmd"] = cmd
        return _FakeProc(sam)

    monkeypatch.setattr(st_mod.subprocess, "Popen", _fake_popen)
    result = StrobealignAligner(threads=2).align(genome, index_dir, ["abc"], "fasta")

    argv = captured["cmd"]
    assert argv[0] == "strobealign"
    assert argv[-2:] == [
        str(genome.resolve()),
        str((index_dir / "alleles.fasta").resolve()),
    ]
    assert "-t" in argv and argv[argv.index("-t") + 1] == "2"
    assert len(result.matches) == 1
    hit = result.matches[0]
    assert (hit.locus, hit.allele_id) == ("abc", "1")
    assert hit.identity == 100.0
    assert hit.coverage == 1.0
    assert hit.query_contig == "ctg1"
    assert hit.query_contig_length == 100
    assert hit.query_start == 20 and hit.query_end == 80
    assert hit.allele_start == 0 and hit.allele_end == 60
    assert hit.sequence == allele_seq
    assert hit.strand == "+"


def test_align_fastq_calls_exact_allele_with_streaming_pileup(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    index_dir = tmp_path / "idx"
    seq = "ACGT" * 10
    _write_alleles(index_dir, seq)
    reads = tmp_path / "sample_R1.fastq"
    reads.write_text(f"@r1\n{seq}\n+\n{'I' * len(seq)}\n", encoding="utf-8")

    captured: list[list[str]] = []

    def _fake_popen(cmd: list[str], **kwargs: Any) -> _FakeProc:
        del kwargs
        captured.append(cmd)
        return _FakeProc(_sam_fastq_rows(seq))

    monkeypatch.setattr(st_mod.shutil, "which", lambda _name: None)
    monkeypatch.setattr(st_mod.subprocess, "Popen", _fake_popen)
    result = StrobealignAligner(threads=2).align(reads, index_dir, ["abc"], "fastq")

    argv = captured[0]
    assert argv[0] == "strobealign"
    assert argv[argv.index("-t") + 1] == "2"
    assert "-U" in argv
    assert argv[argv.index("-r") + 1] == str(len(seq))
    assert "--use-index" not in argv
    assert argv[-2:] == [str(index_dir / "fastq_reps.fasta"), str(reads)]
    assert len(result.matches) == 1
    hit = result.matches[0]
    assert (hit.locus, hit.allele_id) == ("abc", "1")
    assert hit.identity == 100.0
    assert hit.coverage == 1.0
    assert hit.depth == 15.0


def test_align_fastq_uses_cached_sti_index_and_paired_mates(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    index_dir = tmp_path / "idx"
    seq = "ACGT" * 10
    _write_alleles(index_dir, seq)
    # Prebuilt cached .sti target index for modal read length 40.
    (index_dir / "fastq_reps.fasta.r40.sti").write_bytes(b"index")
    r1 = tmp_path / "sample_R1.fastq"
    r2 = tmp_path / "sample_R2.fastq"
    r1.write_text(f"@r1\n{seq}\n+\n{'I' * len(seq)}\n", encoding="utf-8")
    r2.write_text(f"@r2\n{seq}\n+\n{'I' * len(seq)}\n", encoding="utf-8")

    captured: list[list[str]] = []

    def _fake_popen(cmd: list[str], **kwargs: Any) -> _FakeProc:
        del kwargs
        captured.append(cmd)
        return _FakeProc(_sam_fastq_rows(seq))

    monkeypatch.setattr(st_mod.subprocess, "Popen", _fake_popen)
    result = StrobealignAligner(threads=3).align((r1, r2), index_dir, ["abc"], "fastq")

    argv = captured[0]
    assert "--use-index" in argv
    assert argv[argv.index("-r") + 1] == "40"
    assert argv[-3:] == [
        str(index_dir / "fastq_reps.fasta"),
        str(r1),
        str(r2),
    ]
    assert len(result.matches) == 1


def test_parse_sam_ignores_unmapped_secondary_and_soft_clip_coords(
    tmp_path: Path,
) -> None:
    from gmlst.aligners._strobealign_sam import parse_strobealign_sam

    sam = [
        "r_unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n",
        "r_sec\t256\tctg1\t1\t0\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n",
        "abc_1\t0\tctg1\t11\t60\t4S6M\t*\t0\t0\tTTTTACGTAC\tIIIIIIIIII\tNM:i:0\n",
    ]
    rows = parse_strobealign_sam(sam, ["abc"], target_lengths={}, secondary_mode="no")
    assert len(rows) == 1
    row = rows[0]
    assert row.identity == 100.0
    assert row.coverage == pytest.approx(0.6)
    assert row.query_start == 10 and row.query_end == 16
    assert row.allele_start == 4 and row.allele_end == 10
    assert row.allele_length == 10


def test_index_merges_alleles_and_purge_removes_strobealign_artifacts(
    tmp_path: Path,
) -> None:
    from gmlst.core import indexing

    allele_a = tmp_path / "a.tfa"
    allele_a.write_text(">abc_1\nACGT\n", encoding="utf-8")
    allele_b = tmp_path / "b.tfa"
    allele_b.write_text(">def_1\nTGCA\n", encoding="utf-8")
    index_dir = tmp_path / "idx"

    aligner = StrobealignAligner(threads=1)
    out = aligner.index([allele_a, allele_b], index_dir)
    assert out == index_dir
    assert (index_dir / "alleles.fasta").is_file()
    assert indexing.find_index_impl(index_dir, "strobealign") == (
        index_dir / "alleles.fasta"
    )

    (index_dir / "fastq_reps.fasta").write_text(">abc\nACGT\n", encoding="utf-8")
    (index_dir / "fastq_exact_hashes.sqlite").write_bytes(b"db")
    (index_dir / "fastq_reps.fasta.r40.sti").write_bytes(b"sti")
    (index_dir / "index_meta.json").write_text("{}", encoding="utf-8")
    indexing.purge_backend_index_impl(index_dir=index_dir, backend="strobealign")
    assert not (index_dir / "alleles.fasta").exists()
    assert not (index_dir / "fastq_reps.fasta").exists()
    assert not (index_dir / "fastq_exact_hashes.sqlite").exists()
    assert not (index_dir / "fastq_reps.fasta.r40.sti").exists()
    assert not (index_dir / "index_meta.json").exists()


def test_sti_canonical_read_length_mapping_is_cached_and_rebuilt_when_stale(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import os

    from gmlst.aligners.strobealign import _ensure_strobealign_sti

    index_dir = tmp_path / "idx"
    _write_alleles(index_dir, "ACGT" * 10)
    rep_fasta = index_dir / "fastq_reps.fasta"
    rep_fasta.write_text(">abc 1\n" + "ACGT" * 10 + "\n", encoding="utf-8")
    calls: list[list[str]] = []

    class _Result:
        returncode = 0
        stderr = ""

    def _fake_run(cmd: list[str], **kwargs: Any) -> _Result:
        del kwargs
        calls.append(cmd)
        read_len = cmd[cmd.index("-r") + 1]
        # strobealign canonicalizes near-100/125 read lengths into .r125.sti.
        out = rep_fasta.parent / (
            f"{rep_fasta.name}.r125.sti"
            if int(read_len) == 120
            else f"{rep_fasta.name}.r{read_len}.sti"
        )
        out.write_bytes(b"sti")
        return _Result()

    monkeypatch.setattr(st_mod.shutil, "which", lambda _name: "strobealign")
    monkeypatch.setattr(st_mod.subprocess, "run", _fake_run)

    assert _ensure_strobealign_sti(rep_fasta, 120, 2) is True
    assert len(calls) == 1
    assert (index_dir / "fastq_reps.fasta.r125.sti").is_file()
    assert _ensure_strobealign_sti(rep_fasta, 120, 2) is True
    assert len(calls) == 1

    # Updating the allele source invalidates the cached index and rebuilds it.
    alleles = index_dir / "alleles.fasta"
    alleles.write_text(">abc_1\n" + "TGCA" * 10 + "\n", encoding="utf-8")
    future_ns = alleles.stat().st_mtime_ns + 2_000_000_000
    os.utime(alleles, ns=(future_ns, future_ns))
    assert _ensure_strobealign_sti(rep_fasta, 120, 2) is True
    assert len(calls) == 2
