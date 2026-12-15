"""Tests for the unified gseek-backed aligner registry and fast adapters."""

from __future__ import annotations

import contextlib
from pathlib import Path

import pytest

from gmlst.aligners import get_aligner
from gmlst.aligners.blastn import BlastnAligner
from gmlst.aligners.kma import KmaAligner
from gmlst.aligners.minimap2 import Minimap2Aligner
from gmlst.aligners.nucmer import NucmerAligner


def test_get_aligner_returns_unified_backends() -> None:
    assert isinstance(get_aligner("blastn"), BlastnAligner)
    assert isinstance(get_aligner("minimap2"), Minimap2Aligner)
    assert isinstance(get_aligner("kma"), KmaAligner)
    assert isinstance(get_aligner("nucmer"), NucmerAligner)


def test_minimap2_align_passes_threads_to_gseek_request(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """-t/--threads must reach gseek AlignRequest (regression guard)."""
    from gmlst.aligners import minimap2 as mm2_mod

    captured: dict[str, object] = {}
    empty_paf = tmp_path / "empty.paf"
    empty_paf.write_text("", encoding="utf-8")

    @contextlib.contextmanager
    def _fake_run_plan(_adapter, request, _resolver):
        captured["threads"] = request.threads
        captured["params"] = dict(request.params)
        yield empty_paf

    monkeypatch.setattr(mm2_mod, "run_adapter_plan", _fake_run_plan)

    sample_fna = tmp_path / "s1.fna"
    sample_fna.write_text(">contig1\nATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    (index_dir / "alleles.fasta").write_text(">abc_1\nATGC\n")

    aligner = Minimap2Aligner(threads=16, fasta_emit_cigar=False)
    aligner.align(sample_fna, index_dir, ["abc"], "fasta")

    assert captured["threads"] == 16
    assert captured["params"]["cigar"] is False


def test_fast_adapters_skip_target_copy_and_stream_pipe(tmp_path: Path) -> None:
    """Fast gseek adapters pass uncompressed targets directly and write output files."""
    from gseek.adapter import AlignRequest, PlanContext
    from gseek.index import IndexPolicy
    from gseek.types import InputKind

    from gmlst._gseek_adapters import (
        fast_blast_adapter,
        fast_kma_adapter,
        fast_minimap2_adapter,
    )

    query_fa = tmp_path / "alleles.fasta"
    query_fa.write_text(">abc_1\nATGCGTACGT\n")
    target_fa = tmp_path / "sample.fna"
    target_fa.write_text(">contig1\nATGCGTACGT\n")
    reads_fq = tmp_path / "reads.fq"
    reads_fq.write_text("@r1\nATGCGTACGT\n+\nIIIIIIIIII\n")
    work_dir = tmp_path / "work"
    work_dir.mkdir()
    ctx = PlanContext(workspace=work_dir, threads=4)

    blast_req = AlignRequest(
        query=(query_fa,),
        target=(target_fa,),
        params={
            "task": "megablast",
            "evalue": 10.0,
            "dust": False,
            "min_identity": 80.0,
            "sseq": True,
        },
        threads=4,
        index_policy=IndexPolicy.NONE,
    )
    blast_plan = fast_blast_adapter().plan_align(blast_req, None, ctx)
    blast_argv = blast_plan.commands[0].argv
    assert blast_plan.stream is False
    assert blast_argv[blast_argv.index("-subject") + 1] == str(target_fa.resolve())
    assert "-out" in blast_argv
    assert not (work_dir / "targets.fasta").exists()

    mm2_req = AlignRequest(
        query=(query_fa,),
        target=(target_fa,),
        params={"preset": "asm5", "secondary": "no", "cigar": True},
        threads=4,
        index_policy=IndexPolicy.NONE,
    )
    mm2_plan = fast_minimap2_adapter().plan_align(mm2_req, None, ctx)
    mm2_argv = mm2_plan.commands[0].argv
    assert mm2_plan.stream is False
    assert str(target_fa.resolve()) in mm2_argv
    assert "-o" in mm2_argv
    assert not (work_dir / "targets.fasta").exists()

    kma_db = tmp_path / "kma_db"
    kma_req = AlignRequest(
        query=(reads_fq,),
        target=(query_fa,),
        query_kind=InputKind.FASTQ,
        params={"external_db": str(kma_db), "mem_mode": True},
        threads=4,
        index_policy=IndexPolicy.NONE,
    )
    kma_plan = fast_kma_adapter().plan_align(kma_req, None, ctx)
    kma_argv = kma_plan.commands[0].argv
    assert kma_plan.stream is False
    assert kma_argv[kma_argv.index("-t_db") + 1] == str(kma_db.resolve())
    assert "-mem_mode" in kma_argv
