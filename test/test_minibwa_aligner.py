"""Tests for the minibwa alignment backend (FASTA and FASTQ paths)."""

from __future__ import annotations

import io
import os
from pathlib import Path
from typing import Any

import pytest

from gmlst.aligners import get_aligner
from gmlst.aligners import minibwa as mb_mod
from gmlst.aligners.minibwa import MinibwaAligner


class _FakeProc:
    def __init__(self, payload: str) -> None:
        self.stdout = io.BytesIO(payload.encode("utf-8"))
        self.stderr = None

    def wait(self, timeout: float | None = None) -> int:
        del timeout
        return 0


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


def _touch_minibwa_index(index_dir: Path) -> None:
    (index_dir / "fastq_reps.mbw").write_bytes(b"mbw")
    (index_dir / "fastq_reps.l2b").write_bytes(b"l2b")


def test_registry_resolves_minibwa() -> None:
    aligner = get_aligner("minibwa")
    assert isinstance(aligner, MinibwaAligner)
    assert aligner.name == "minibwa"
    assert aligner.supports_fastq is True


def test_gseek_minibwa_adapter_spec() -> None:
    from gmlst._gseek_adapters import fast_minibwa_adapter

    adapter = fast_minibwa_adapter()
    assert adapter.spec.name == "minibwa"
    assert adapter.spec.tools[0].binary == "minibwa"
    assert adapter.spec.capabilities.presets == ("adap", "sr", "lr")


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

    monkeypatch.setattr(mb_mod.shutil, "which", lambda _name: None)
    monkeypatch.setattr(mb_mod.subprocess, "Popen", _fake_popen)
    result = MinibwaAligner(threads=2, preset="sr").align(
        genome, index_dir, ["abc"], "fasta"
    )

    argv = captured["cmd"]
    assert argv[:2] == ["minibwa", "map"]
    assert argv[argv.index("-t") + 1] == "2"
    assert argv[argv.index("-x") + 1] == "sr"
    assert argv[-1] == str((index_dir / "alleles.fasta").resolve())
    assert len(result.matches) == 1
    hit = result.matches[0]
    assert (hit.locus, hit.allele_id) == ("abc", "1")
    assert hit.identity == 100.0
    assert hit.coverage == 1.0
    assert hit.query_contig == "ctg1"
    assert hit.query_start == 20 and hit.query_end == 80
    assert hit.sequence == allele_seq


def test_align_fastq_uses_prebuilt_index_and_paired_options(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    index_dir = tmp_path / "idx"
    seq = "ACGT" * 10
    _write_alleles(index_dir, seq)
    _touch_minibwa_index(index_dir)
    r1 = tmp_path / "sample_R1.fastq"
    r2 = tmp_path / "sample_R2.fastq"
    r1.write_text(f"@r1\n{seq}\n+\n{'I' * len(seq)}\n", encoding="utf-8")
    r2.write_text(f"@r2\n{seq}\n+\n{'I' * len(seq)}\n", encoding="utf-8")

    captured: list[list[str]] = []

    def _fake_popen(cmd: list[str], **kwargs: Any) -> _FakeProc:
        del kwargs
        captured.append(cmd)
        return _FakeProc(_sam_fastq_rows(seq))

    monkeypatch.setattr(mb_mod.subprocess, "Popen", _fake_popen)
    result = MinibwaAligner(
        threads=3, preset="adap", secondary=True, max_secondary=2, eqx=True
    ).align((r1, r2), index_dir, ["abc"], "fastq")

    argv = captured[0]
    assert argv[:2] == ["minibwa", "map"]
    assert argv[argv.index("-t") + 1] == "3"
    assert argv[argv.index("-x") + 1] == "adap"
    assert "--outn=2" in argv
    assert "--eqx" in argv
    assert argv[-3:] == [
        str(index_dir / "fastq_reps"),
        str(r1),
        str(r2),
    ]
    assert len(result.matches) == 1
    hit = result.matches[0]
    assert (hit.locus, hit.allele_id) == ("abc", "1")
    assert hit.depth == 15.0


def test_fastq_index_builds_cached_fm_index_and_rebuilds_when_stale(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from gmlst.aligners.minibwa import _ensure_minibwa_index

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
        prefix = Path(cmd[-1])
        Path(f"{prefix}.mbw").write_bytes(b"index")
        Path(f"{prefix}.l2b").write_bytes(b"index")
        return _Result()

    monkeypatch.setattr(mb_mod.shutil, "which", lambda _name: "minibwa")
    monkeypatch.setattr(mb_mod.subprocess, "run", _fake_run)

    prefix = _ensure_minibwa_index(rep_fasta, threads=2, seed=9, sample_rate=5)
    assert prefix == index_dir / "fastq_reps"
    assert len(calls) == 1
    assert calls[0][:7] == [
        "minibwa",
        "index",
        "-t",
        "2",
        "-s",
        "9",
        "-u",
    ]
    assert calls[0][7] == "5"
    assert _ensure_minibwa_index(rep_fasta, threads=2, seed=9, sample_rate=5) == prefix
    assert len(calls) == 1

    alleles = index_dir / "alleles.fasta"
    alleles.write_text(">abc_1\n" + "TGCA" * 10 + "\n", encoding="utf-8")
    future_ns = alleles.stat().st_mtime_ns + 2_000_000_000
    os.utime(alleles, ns=(future_ns, future_ns))
    assert _ensure_minibwa_index(rep_fasta, threads=2, seed=9, sample_rate=5) == prefix
    assert len(calls) == 2


def test_index_merges_alleles_and_purge_removes_minibwa_artifacts(
    tmp_path: Path,
) -> None:
    from gmlst.core import indexing

    allele_a = tmp_path / "a.tfa"
    allele_a.write_text(">abc_1\nACGT\n", encoding="utf-8")
    allele_b = tmp_path / "b.tfa"
    allele_b.write_text(">def_1\nTGCA\n", encoding="utf-8")
    index_dir = tmp_path / "idx"

    aligner = MinibwaAligner(threads=1)
    out = aligner.index([allele_a, allele_b], index_dir)
    assert out == index_dir
    assert (index_dir / "alleles.fasta").is_file()
    assert indexing.find_index_impl(index_dir, "minibwa") == (
        index_dir / "alleles.fasta"
    )

    for name, content in (
        ("fastq_reps.fasta", ">abc\nACGT\n"),
        ("fastq_exact_hashes.sqlite", "db"),
    ):
        (index_dir / name).write_text(content, encoding="utf-8")
    (index_dir / "fastq_reps.mbw").write_bytes(b"mbw")
    (index_dir / "fastq_reps.l2b").write_bytes(b"l2b")
    (index_dir / "index_meta.json").write_text("{}", encoding="utf-8")
    indexing.purge_backend_index_impl(index_dir=index_dir, backend="minibwa")
    for name in (
        "alleles.fasta",
        "fastq_reps.fasta",
        "fastq_exact_hashes.sqlite",
        "fastq_reps.mbw",
        "fastq_reps.l2b",
        "index_meta.json",
    ):
        assert not (index_dir / name).exists()


def test_minibwa_rejects_bad_constructor_params() -> None:
    with pytest.raises(ValueError, match="preset"):
        MinibwaAligner(preset="turbo")
    with pytest.raises(ValueError, match="seed"):
        MinibwaAligner(seed=-1)
    with pytest.raises(ValueError, match="sample_rate"):
        MinibwaAligner(sample_rate=31)
