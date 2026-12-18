"""Unit tests covering clustered FASTA typing orchestration and helpers."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

import gmlst.core.cluster_typing as ct
from gmlst.aligners.base import AlignmentResult, AlleleMatch
from gmlst.core.cluster_index import ClusteredSchemeIndex
from gmlst.core.cluster_stage0 import _CDS_PREFILTER_MIN_LOCI
from gmlst.core.cluster_stage1 import load_or_build_rep_offsets


def _match(
    locus: str,
    allele_id: str = "1",
    *,
    identity: float = 100.0,
    coverage: float = 1.0,
    allele_length: int = 300,
) -> AlleleMatch:
    return AlleleMatch(
        locus=locus,
        allele_id=allele_id,
        identity=identity,
        coverage=coverage,
        allele_length=allele_length,
        allele_start=0,
        allele_end=int(allele_length * coverage),
        query_contig="contig1",
        query_start=0,
        query_end=int(allele_length * coverage),
        strand="+",
        score=identity * coverage,
    )


def _make_cluster_index(
    tmp_path: Path,
    loci: list[str],
    *,
    write_reps: bool = True,
) -> ClusteredSchemeIndex:
    index_dir = tmp_path / "cluster_idx"
    index_dir.mkdir(parents=True, exist_ok=True)
    if write_reps:
        reps_lines = [f">{loc}_1\n{'ATGCGTACGT' * 10}\n" for loc in loci]
        (index_dir / "alleles.fasta").write_text("".join(reps_lines), encoding="utf-8")
    return ClusteredSchemeIndex(
        index_dir=index_dir,
        locus_hashes={loc: {} for loc in loci},
        locus_lengths={loc: (100,) for loc in loci},
        total_alleles=len(loci),
        representative_alleles=len(loci),
    )


def test_should_run_stage0_cds_boundaries(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    reps = tmp_path / "alleles.fasta"
    reps.write_text(">L1_1\nATGC\n", encoding="utf-8")

    # Non-cgmlst or too few loci -> False
    assert not ct._should_run_stage0_cds(
        scheme_type="mlst",
        n_loci=_CDS_PREFILTER_MIN_LOCI,
        cgmlst_mode="fast",
        reps_fasta=reps,
    )
    assert not ct._should_run_stage0_cds(
        scheme_type="cgmlst",
        n_loci=_CDS_PREFILTER_MIN_LOCI - 1,
        cgmlst_mode="fast",
        reps_fasta=reps,
    )

    # Small reps in ultrafast mode -> False
    assert not ct._should_run_stage0_cds(
        scheme_type="cgmlst",
        n_loci=_CDS_PREFILTER_MIN_LOCI,
        cgmlst_mode="ultrafast",
        reps_fasta=reps,
    )

    # OSError from stat() after is_file() (TOCTOU) in ultrafast mode falls through
    orig_stat = Path.stat
    reps_stat_calls = 0

    def _failing_stat(self: Path, *args: Any, **kwargs: Any) -> Any:
        nonlocal reps_stat_calls
        if self == reps:
            reps_stat_calls += 1
            if reps_stat_calls >= 2:
                raise OSError("stat denied after is_file")
        return orig_stat(self, *args, **kwargs)

    monkeypatch.setattr(Path, "stat", _failing_stat)
    assert ct._should_run_stage0_cds(
        scheme_type="cgmlst",
        n_loci=_CDS_PREFILTER_MIN_LOCI,
        cgmlst_mode="ultrafast",
        reps_fasta=reps,
    )
    monkeypatch.setattr(Path, "stat", orig_stat)

    # Fast mode or missing reps file in ultrafast mode -> True
    assert ct._should_run_stage0_cds(
        scheme_type="cgmlst",
        n_loci=_CDS_PREFILTER_MIN_LOCI,
        cgmlst_mode="fast",
        reps_fasta=reps,
    )
    assert ct._should_run_stage0_cds(
        scheme_type="cgmlst",
        n_loci=_CDS_PREFILTER_MIN_LOCI,
        cgmlst_mode="ultrafast",
        reps_fasta=tmp_path / "missing.fasta",
    )


def test_reuse_stage1_for_ultrafast_caps_non_cigar_exact_and_filters_loci() -> None:
    stage1_aln = AlignmentResult(
        sample_id="s1",
        matches=[
            _match("L1", "1", identity=100.0, coverage=1.0),
            _match("L2", "2", identity=98.0, coverage=0.95),
            _match("IGNORED", "1", identity=100.0, coverage=1.0),
        ],
        failed_loci=[],
        backend="minimap2",
        runtime_seconds=1.5,
        fragments=[
            _match("L1", "1", identity=100.0, coverage=0.5),
            _match("IGNORED", "1", identity=100.0, coverage=0.5),
        ],
    )

    # Without CIGAR: 100.0% identity is capped to 99.9% and score updated.
    reused = ct._reuse_stage1_for_ultrafast(
        stage1_aln=stage1_aln,
        stage2_loci=["L1", "L2", "L3"],
        stage1_emitted_cigar=False,
    )
    assert [m.locus for m in reused.matches] == ["L1", "L2"]
    assert reused.matches[0].identity == pytest.approx(99.9)
    assert reused.matches[0].score == pytest.approx(99.9)
    assert reused.matches[1].identity == pytest.approx(98.0)
    assert len(reused.fragments) == 1
    assert reused.fragments[0].identity == pytest.approx(99.9)
    assert reused.fragments[0].score == pytest.approx(99.9 * 0.5)
    assert reused.failed_loci == ["L3"]

    # With CIGAR: 100.0% identity is kept intact.
    reused_cigar = ct._reuse_stage1_for_ultrafast(
        stage1_aln=stage1_aln,
        stage2_loci=["L1"],
        stage1_emitted_cigar=True,
    )
    assert reused_cigar.matches[0].identity == pytest.approx(100.0)


def test_align_stage2_reps_handles_empty_offsets_and_zero_written(
    tmp_path: Path,
) -> None:
    sample = tmp_path / "sample.fna"
    sample.write_text(">c1\nATGC\n", encoding="utf-8")
    reps = tmp_path / "alleles.fasta"
    reps.write_text(">L1_1\nATGCGTACGT\n", encoding="utf-8")

    class _RecordingAligner:
        def __init__(self) -> None:
            self.calls = 0

        def align(
            self,
            _sample_path: Path,
            _index_path: Path,
            loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            self.calls += 1
            return AlignmentResult(
                sample_id="s1",
                matches=[_match(loci[0], "1", identity=99.0)],
                failed_loci=[],
                backend="minimap2",
                runtime_seconds=0.2,
            )

    aligner = _RecordingAligner()
    # Empty offsets -> None
    assert (
        ct._align_stage2_reps(
            aligner=aligner,
            sample_path=sample,
            sample_id="s1",
            backend="minimap2",
            reps_fasta=reps,
            offsets={},
            stage2_loci=["L1"],
        )
        is None
    )

    # Non-empty offsets without any requested locus -> n_written == 0 early return
    offsets = load_or_build_rep_offsets(reps, known_loci={"L1": {10}})
    res_empty = ct._align_stage2_reps(
        aligner=aligner,
        sample_path=sample,
        sample_id="s1",
        backend="minimap2",
        reps_fasta=reps,
        offsets=offsets,
        stage2_loci=["MISSING_LOCUS"],
    )
    assert res_empty is not None
    assert res_empty.matches == []
    assert res_empty.failed_loci == ["MISSING_LOCUS"]
    assert aligner.calls == 0

    # Matching locus invokes aligner
    res_hit = ct._align_stage2_reps(
        aligner=aligner,
        sample_path=sample,
        sample_id="s1",
        backend="minimap2",
        reps_fasta=reps,
        offsets=offsets,
        stage2_loci=["L1"],
    )
    assert res_hit is not None
    assert len(res_hit.matches) == 1
    assert aligner.calls == 1


def test_select_balanced_rescue_loci_prioritizes_missing_partial_low_quality() -> None:
    rep_aln = AlignmentResult(
        sample_id="s1",
        matches=[
            # Clean exact/high-quality: should NOT be selected
            _match("CLEAN", "1", identity=99.5, coverage=1.0),
            # Closest with low identity (<98.5): priority 2
            _match("LOW_ID", "1", identity=97.0, coverage=1.0),
            # Closest with coverage <1.0: priority 2 (sorted before LOW_ID by cov)
            _match("LOW_COV", "1", identity=99.5, coverage=0.96),
            # Partial (<min_coverage 0.95): priority 1
            _match("PARTIAL", "1", identity=99.0, coverage=0.80),
        ],
        failed_loci=["MISSING"],
        backend="minimap2",
        runtime_seconds=0.1,
    )

    selected = ct._select_balanced_rescue_loci(
        rep_aln=rep_aln,
        stage2_loci=["CLEAN", "LOW_ID", "LOW_COV", "PARTIAL", "MISSING"],
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
        min_join_overlap=10,
    )
    assert selected == ["MISSING", "PARTIAL", "LOW_COV", "LOW_ID"]


def test_run_clustered_stage0_resolves_all_loci_short_circuits(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    loci = ["L1", "L2"]
    cluster_idx = _make_cluster_index(tmp_path, loci)
    sample_path = tmp_path / "sample.fna"
    sample_path.write_text(">c1\nATGC\n", encoding="utf-8")

    monkeypatch.setattr(ct, "_should_run_stage0_cds", lambda **_kw: True)

    def _fake_cds(**kwargs: Any) -> dict[str, AlleleMatch]:
        extra = kwargs["extra_matches_out"]
        extra.append(_match("L1", "2"))
        return {"L1": _match("L1", "1"), "L2": _match("L2", "1")}

    monkeypatch.setattr(ct, "_resolve_cds_exact_matches", _fake_cds)

    class _ForbidAligner:
        def align(self, *_args: Any, **_kwargs: Any) -> AlignmentResult:
            raise AssertionError("Stage 1 aligner must not run after Stage 0")

    ctx = SimpleNamespace(
        cluster_index=cluster_idx,
        cluster_stage1_aligner=None,
        cgmlst_mode="fast",
        count_same_copy=False,
        scheme_type="cgmlst",
        threads=1,
    )
    sample = SimpleNamespace(sample_id="s1", path=sample_path)
    scheme = SimpleNamespace(loci=loci, allele_files={})

    exact, aln = ct.run_clustered_alignment_phase_impl(
        ctx=ctx,
        sample=sample,
        scheme=scheme,
        aligner=_ForbidAligner(),
        backend="minimap2",
        sample_source=sample_path,
        write_merged_fasta_fn=lambda _p, _d: None,
    )
    assert set(exact) == {"L1", "L2"}
    assert len(aln.matches) == 1
    assert aln.failed_loci == []
    assert aln.runtime_seconds == 0.0


def test_run_clustered_stage1_subset_reps_and_skip_stage2(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    loci = ["L1", "L2", "L3", "L4"]
    cluster_idx = _make_cluster_index(tmp_path, loci)
    sample_path = tmp_path / "sample.fna"
    sample_path.write_text(">c1\nATGC\n", encoding="utf-8")

    monkeypatch.setattr(ct, "_should_run_stage0_cds", lambda **_kw: True)
    # Stage 0 resolves 2/4 loci (>= 50%), triggering subset reps for Stage 1.
    monkeypatch.setattr(
        ct,
        "_resolve_cds_exact_matches",
        lambda **_kw: {"L1": _match("L1", "1"), "L2": _match("L2", "1")},
    )
    monkeypatch.setattr(
        ct,
        "resolve_stage1_exact_matches",
        lambda **_kw: ({"L3": _match("L3", "3"), "L4": _match("L4", "4")}, []),
    )

    seen_index_paths: list[Path] = []
    seen_loci: list[list[str]] = []

    class _Stage1Aligner:
        def align(
            self,
            _sample_path: Path,
            index_path: Path,
            req_loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            seen_index_paths.append(index_path)
            seen_loci.append(list(req_loci))
            return AlignmentResult(
                sample_id="s1",
                matches=[],
                failed_loci=[],
                backend="minimap2",
                runtime_seconds=0.4,
            )

    ctx = SimpleNamespace(
        cluster_index=cluster_idx,
        cluster_stage1_aligner=_Stage1Aligner(),
        cgmlst_mode="fast",
        count_same_copy=False,
        scheme_type="cgmlst",
        threads=1,
    )
    sample = SimpleNamespace(sample_id="s1", path=sample_path)
    scheme = SimpleNamespace(loci=loci, allele_files={})

    exact, aln = ct.run_clustered_alignment_phase_impl(
        ctx=ctx,
        sample=sample,
        scheme=scheme,
        aligner=_Stage1Aligner(),
        backend="minimap2",
        sample_source=sample_path,
        write_merged_fasta_fn=lambda _p, _d: None,
    )

    assert len(seen_index_paths) == 1
    # Used temporary subset index dir rather than full cluster_idx.index_dir.
    assert seen_index_paths[0] != cluster_idx.index_dir
    assert seen_loci == [["L3", "L4"]]
    assert set(exact) == {"L1", "L2", "L3", "L4"}
    assert aln.runtime_seconds == pytest.approx(0.4)


def test_run_clustered_ultrafast_reuses_stage1_without_stage2(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    loci = ["L1", "L2"]
    cluster_idx = _make_cluster_index(tmp_path, loci)
    sample_path = tmp_path / "sample.fna"
    sample_path.write_text(">c1\nATGC\n", encoding="utf-8")

    monkeypatch.setattr(ct, "_should_run_stage0_cds", lambda **_kw: False)
    monkeypatch.setattr(
        ct,
        "resolve_stage1_exact_matches",
        lambda **_kw: ({"L1": _match("L1", "1")}, ["L2"]),
    )

    class _Stage1Aligner:
        fasta_emit_cigar = False

        def align(
            self,
            _sample_path: Path,
            _index_path: Path,
            _req_loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            return AlignmentResult(
                sample_id="s1",
                matches=[_match("L2", "2", identity=100.0, coverage=1.0)],
                failed_loci=[],
                backend="minimap2",
                runtime_seconds=0.3,
            )

    class _ForbidStage2Aligner:
        def align(self, *_args: Any, **_kwargs: Any) -> AlignmentResult:
            raise AssertionError("Stage 2 aligner must not run in ultrafast mode")

    ctx = SimpleNamespace(
        cluster_index=cluster_idx,
        cluster_stage1_aligner=_Stage1Aligner(),
        cgmlst_mode="ultrafast",
        count_same_copy=False,
        scheme_type="cgmlst",
        threads=1,
    )
    sample = SimpleNamespace(sample_id="s1", path=sample_path)
    scheme = SimpleNamespace(loci=loci, allele_files={})

    exact, aln = ct.run_clustered_alignment_phase_impl(
        ctx=ctx,
        sample=sample,
        scheme=scheme,
        aligner=_ForbidStage2Aligner(),
        backend="minimap2",
        sample_source=sample_path,
        write_merged_fasta_fn=lambda _p, _d: None,
    )
    assert set(exact) == {"L1"}
    assert len(aln.matches) == 1
    assert aln.matches[0].locus == "L2"
    assert aln.matches[0].identity == pytest.approx(99.9)
    assert aln.runtime_seconds == pytest.approx(0.3)


def test_run_clustered_stage2_forwards_min_dp_score_and_balanced_rescue(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    loci = ["L1", "L2"]
    cluster_idx = _make_cluster_index(tmp_path, loci)
    sample_path = tmp_path / "sample.fna"
    sample_path.write_text(">c1\nATGC\n", encoding="utf-8")
    l2_tfa = tmp_path / "L2.tfa"
    l2_tfa.write_text(">L2_1\nATGCGTACGT\n", encoding="utf-8")

    monkeypatch.setattr(ct, "_should_run_stage0_cds", lambda **_kw: False)

    resolve_calls = 0

    def _fake_resolve(**_kw: Any) -> tuple[dict[str, AlleleMatch], list[str]]:
        nonlocal resolve_calls
        resolve_calls += 1
        if resolve_calls == 1:
            return ({}, ["L1", "L2"])
        # Stage 2 promotes L1 as exact; L2 stays for balanced rescue.
        return ({"L1": _match("L1", "1")}, ["L2"])

    monkeypatch.setattr(ct, "resolve_stage1_exact_matches", _fake_resolve)

    get_aligner_calls: list[dict[str, Any]] = []

    class _CigarStage2Aligner:
        fasta_emit_cigar = True

        def align(
            self,
            _sample_path: Path,
            _index_path: Path,
            _req_loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            return AlignmentResult(
                sample_id="s1",
                matches=[
                    _match("L1", "1", identity=100.0, coverage=1.0),
                    _match("L2", "2", identity=96.0, coverage=0.96),
                ],
                failed_loci=[],
                backend="minimap2",
                runtime_seconds=0.2,
            )

    def _get_aligner(name: str, **kwargs: Any) -> _CigarStage2Aligner:
        get_aligner_calls.append({"name": name, **kwargs})
        return _CigarStage2Aligner()

    def _fake_chunked(**kwargs: Any) -> tuple[AlignmentResult, list[str]]:
        assert kwargs["loci"] == ["L2"]
        return (
            AlignmentResult(
                sample_id="s1",
                matches=[_match("L2", "9", identity=99.8, coverage=1.0)],
                failed_loci=[],
                backend="minimap2",
                runtime_seconds=0.5,
            ),
            [],
        )

    monkeypatch.setattr(ct, "align_targeted_fastas_chunked", _fake_chunked)

    class _BaseAligner:
        fasta_emit_cigar = False
        min_dp_score = 120

        def align(
            self,
            _sample_path: Path,
            _index_path: Path,
            _req_loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            return AlignmentResult(
                sample_id="s1",
                matches=[],
                failed_loci=["L1", "L2"],
                backend="minimap2",
                runtime_seconds=0.1,
            )

    ctx = SimpleNamespace(
        cluster_index=cluster_idx,
        cluster_stage1_aligner=None,
        cgmlst_mode="balanced",
        count_same_copy=False,
        scheme_type="cgmlst",
        threads=2,
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
        min_join_overlap=10,
        core=SimpleNamespace(get_aligner=_get_aligner),
    )
    sample = SimpleNamespace(sample_id="s1", path=sample_path)
    scheme = SimpleNamespace(loci=loci, allele_files={"L2": l2_tfa})

    exact, aln = ct.run_clustered_alignment_phase_impl(
        ctx=ctx,
        sample=sample,
        scheme=scheme,
        aligner=_BaseAligner(),
        backend="minimap2",
        sample_source=sample_path,
        write_merged_fasta_fn=lambda _p, _d: None,
    )

    assert len(get_aligner_calls) == 1
    assert get_aligner_calls[0]["min_dp_score"] == 120
    assert get_aligner_calls[0]["fasta_emit_cigar"] is True
    assert set(exact) == {"L1"}
    assert [m.allele_id for m in aln.matches] == ["9"]
    assert aln.runtime_seconds == pytest.approx(0.8)


def test_run_clustered_full_tfa_fallback_empty_and_populated_pairs(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    loci = ["L1"]
    cluster_idx = _make_cluster_index(tmp_path, loci, write_reps=False)
    sample_path = tmp_path / "sample.fna"
    sample_path.write_text(">c1\nATGC\n", encoding="utf-8")

    monkeypatch.setattr(ct, "_should_run_stage0_cds", lambda **_kw: False)
    monkeypatch.setattr(
        ct,
        "resolve_stage1_exact_matches",
        lambda **_kw: ({}, ["L1"]),
    )

    class _BlastAligner:
        def align(
            self,
            _sample_path: Path,
            _index_path: Path,
            _req_loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            return AlignmentResult(
                sample_id="s1",
                matches=[],
                failed_loci=["L1"],
                backend="blastn",
                runtime_seconds=0.25,
            )

    ctx = SimpleNamespace(
        cluster_index=cluster_idx,
        cluster_stage1_aligner=None,
        cgmlst_mode="fast",
        count_same_copy=False,
        scheme_type="mlst",
        threads=1,
    )
    sample = SimpleNamespace(sample_id="s1", path=sample_path)

    # Empty stage2_pairs -> returns failed_loci without calling chunked aligner.
    exact_empty, aln_empty = ct.run_clustered_alignment_phase_impl(
        ctx=ctx,
        sample=sample,
        scheme=SimpleNamespace(loci=loci, allele_files={}),
        aligner=_BlastAligner(),
        backend="blastn",
        sample_source=sample_path,
        write_merged_fasta_fn=lambda _p, _d: None,
    )
    assert exact_empty == {}
    assert aln_empty.failed_loci == ["L1"]
    assert aln_empty.runtime_seconds == pytest.approx(0.25)

    # Populated stage2_pairs -> runs align_targeted_fastas_chunked.
    l1_tfa = tmp_path / "L1.tfa"
    l1_tfa.write_text(">L1_1\nATGC\n", encoding="utf-8")

    def _fake_chunked(**kwargs: Any) -> tuple[AlignmentResult, list[str]]:
        assert kwargs["loci"] == ["L1"]
        return (
            AlignmentResult(
                sample_id="s1",
                matches=[_match("L1", "7", identity=99.0)],
                failed_loci=[],
                backend="blastn",
                runtime_seconds=0.75,
            ),
            [],
        )

    monkeypatch.setattr(ct, "align_targeted_fastas_chunked", _fake_chunked)
    _, aln_full = ct.run_clustered_alignment_phase_impl(
        ctx=ctx,
        sample=sample,
        scheme=SimpleNamespace(loci=loci, allele_files={"L1": l1_tfa}),
        aligner=_BlastAligner(),
        backend="blastn",
        sample_source=sample_path,
        write_merged_fasta_fn=lambda _p, _d: None,
    )
    assert len(aln_full.matches) == 1
    assert aln_full.matches[0].allele_id == "7"
    assert aln_full.runtime_seconds == pytest.approx(1.0)
