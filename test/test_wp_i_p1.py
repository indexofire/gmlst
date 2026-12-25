"""Regression tests for WP-I (P1.1 Refinement, Indexing, Ranking, Species ID & CDS)."""

from __future__ import annotations

import gzip
import json
import logging
import os
import subprocess
import threading
import time
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

import gmlst.core as core
from gmlst.aligners.base import AlignmentResult, AlleleMatch
from gmlst.calling.allele import LocusCall
from gmlst.core import (
    adapters_refinement,
    cds,
    gene_predictor,
    indexing,
    prefilter,
    ranking,
    refinement,
    refinement_helpers,
    refinement_passes,
)
from gmlst.core.gene_predictor import (
    PredictedGene,
    ProdigalPredictor,
    create_pyrodigal_training_file,
)
from gmlst.core.species_id import FINGERPRINTS_VERSION, schemes_for_organism
from gmlst.core.types import CgmlstModeOverrides
from gmlst.fasta_io import merge_fasta_files
from gmlst.kmer_prefilter import prefilter_assembly_candidates
from gmlst.readers.sample import SampleInput
from gmlst.scheme_load_cache import _MEMO_LOCK, clear_scheme_load_memos

_TEST_LOGGER = logging.getLogger("test_wp_i_p1")


def _default_mode_overrides(**overrides: Any) -> CgmlstModeOverrides:
    defaults: dict[str, Any] = {
        "exact_hash_prefilter": False,
        "minimap2_hash_prefilter": False,
        "minimap2_hash_locus_top_n": None,
        "minimap2_hash_refine_max_loci": None,
        "minimap2_fasta_emit_cigar": None,
        "minimap2_fasta_speed_profile": None,
        "minimap2_representative_main_alignment": None,
        "minimap2_bsr_confirm_max_loci": None,
        "minimap2_ultrafast_second_pass_max_loci": None,
        "evidence_fallback_backend": None,
        "evidence_fallback_max_loci": None,
    }
    defaults.update(overrides)
    return CgmlstModeOverrides(**defaults)


def _touch_all(paths: list[Path], mtime: float) -> None:
    for path in paths:
        os.utime(path, (mtime, mtime))


# ---------------------------------------------------------------------------
# 1. indexing.py: staleness, partial builds, .gz, trailing newline, locking
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("backend", "extra_files"),
    [
        ("blastn", ["alleles.nhr"]),
        ("minimap2", ["alleles.asm5.mmi"]),
        (
            "kma",
            [
                "kma_db.name",
                "kma_db.length.b",
                "kma_db.seq.b",
                "kma_db.comp.b",
            ],
        ),
        ("nucmer", []),
    ],
)
def test_is_index_stale_true_when_alleles_fasta_missing(
    tmp_path: Path, backend: str, extra_files: list[str]
) -> None:
    allele = tmp_path / "a.tfa"
    allele.write_text(">a_1\nATGC\n")
    index_dir = tmp_path / f"idx_{backend}"
    index_dir.mkdir()
    for name in extra_files:
        (index_dir / name).write_text("artifact")

    assert indexing.is_index_stale_impl(
        backend=backend,
        index_dir=index_dir,
        allele_fastas=[allele],
    )


def test_is_index_stale_true_when_mmi_missing_despite_alleles_fasta(
    tmp_path: Path,
) -> None:
    allele = tmp_path / "a.tfa"
    allele.write_text(">a_1\nATGC\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    (index_dir / "alleles.fasta").write_text(">a_1\nATGC\n")

    assert indexing.is_index_stale_impl(
        backend="minimap2",
        index_dir=index_dir,
        allele_fastas=[allele],
    )


def test_is_index_stale_handles_gz_inputs_without_false_staleness(
    tmp_path: Path,
) -> None:
    allele_gz = tmp_path / "a.tfa.gz"
    raw = b">a_1\n" + (b"ATGC" * 100) + b"\n"
    with gzip.open(allele_gz, "wb") as fh:
        fh.write(raw)

    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    merge_fasta_files([allele_gz], index_dir / "alleles.fasta")
    (index_dir / "alleles.asm5.mmi").write_text("mmi")

    assert not indexing.is_index_stale_impl(
        backend="minimap2",
        index_dir=index_dir,
        allele_fastas=[allele_gz],
    )


def test_is_index_stale_handles_missing_trailing_newline_in_merged_fasta(
    tmp_path: Path,
) -> None:
    a = tmp_path / "a.tfa"
    b = tmp_path / "b.tfa"
    # a.tfa lacks trailing newline; merge_fasta_files inserts '\n' before b.tfa.
    a.write_text(">a_1\nATGC")
    b.write_text(">b_1\nCCCC\n")

    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    merged = merge_fasta_files([a, b], index_dir / "alleles.fasta")
    assert merged.stat().st_size == a.stat().st_size + b.stat().st_size + 1
    (index_dir / "alleles.asm5.mmi").write_text("mmi")

    assert not indexing.is_index_stale_impl(
        backend="minimap2",
        index_dir=index_dir,
        allele_fastas=[a, b],
    )

    # Extra spurious byte beyond the newline separator is still detected as stale.
    merged.write_bytes(merged.read_bytes() + b"X")
    assert indexing.is_index_stale_impl(
        backend="minimap2",
        index_dir=index_dir,
        allele_fastas=[a, b],
    )


def test_is_index_stale_uses_min_artifact_mtime_not_max(tmp_path: Path) -> None:
    allele = tmp_path / "a.tfa"
    allele.write_text(">a_1\nATGC\n")
    now = time.time()
    _touch_all([allele], now - 50)

    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    merged = index_dir / "alleles.fasta"
    merged.write_text(">a_1\nATGC\n")
    mmi = index_dir / "alleles.asm5.mmi"
    mmi.write_text("mmi")

    # Fresh alleles.fasta must NOT mask a stale .mmi older than allele input.
    _touch_all([merged], now)
    _touch_all([mmi], now - 100)

    assert indexing.is_index_stale_impl(
        backend="minimap2",
        index_dir=index_dir,
        allele_fastas=[allele],
    )


def test_ensure_full_index_purges_partial_build_when_find_index_returns_none(
    tmp_path: Path,
) -> None:
    allele = tmp_path / "a.tfa"
    allele.write_text(">a_1\nATGC\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    # Partial prior build left only alleles.fasta (no .mmi).
    partial_merged = index_dir / "alleles.fasta"
    partial_merged.write_text("PARTIAL_CORRUPT")

    saw_clean_dir = {"ok": False}

    class _Aligner:
        def index(self, allele_fastas: list[Path], out_dir: Path) -> Path:
            assert not (out_dir / "alleles.fasta").exists()
            saw_clean_dir["ok"] = True
            merge_fasta_files(allele_fastas, out_dir / "alleles.fasta")
            (out_dir / "alleles.asm5.mmi").write_text("mmi")
            return out_dir

    result = core._ensure_full_index(
        aligner=_Aligner(),
        backend="minimap2",
        scheme_name="test",
        allele_fastas=[allele],
        index_dir=index_dir,
        force_reindex=False,
    )
    assert result == index_dir
    assert saw_clean_dir["ok"] is True
    assert (index_dir / "alleles.fasta").read_text() == ">a_1\nATGC\n"


def test_ensure_full_index_serializes_concurrent_builds(tmp_path: Path) -> None:
    allele = tmp_path / "a.tfa"
    allele.write_text(">a_1\nATGC\n")
    index_dir = tmp_path / "shared_idx"

    build_calls = {"count": 0, "active": 0, "max_active": 0}
    counter_lock = threading.Lock()
    barrier = threading.Barrier(4)

    class _SlowAligner:
        def index(self, allele_fastas: list[Path], out_dir: Path) -> Path:
            with counter_lock:
                build_calls["count"] += 1
                build_calls["active"] += 1
                build_calls["max_active"] = max(
                    build_calls["max_active"], build_calls["active"]
                )
            try:
                time.sleep(0.05)
                merge_fasta_files(allele_fastas, out_dir / "alleles.fasta")
                (out_dir / "alleles.asm5.mmi").write_text("mmi")
                return out_dir
            finally:
                with counter_lock:
                    build_calls["active"] -= 1

    errors: list[BaseException] = []

    def _worker() -> None:
        try:
            barrier.wait()
            core._ensure_full_index(
                aligner=_SlowAligner(),
                backend="minimap2",
                scheme_name="shared",
                allele_fastas=[allele],
                index_dir=index_dir,
                force_reindex=False,
            )
        except BaseException as exc:
            errors.append(exc)

    threads = [threading.Thread(target=_worker) for _ in range(4)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert errors == []
    assert build_calls["max_active"] == 1
    assert build_calls["count"] == 1


def test_representative_index_handles_empty_reps_and_non_dict_meta_and_concurrency(
    tmp_path: Path,
) -> None:
    calls = {"count": 0}

    class _DummyAligner:
        def index(self, allele_fastas: list[Path], out_dir: Path) -> Path:
            calls["count"] += 1
            time.sleep(0.03)
            merge_fasta_files(allele_fastas, out_dir / "alleles.fasta")
            (out_dir / "alleles.asm5.mmi").write_text("mmi")
            return out_dir

    # Empty representatives does not write or index an empty FASTA.
    empty_dir = tmp_path / "empty_rep"
    ret = core._load_or_build_minimap2_representative_index(
        aligner=_DummyAligner(),
        index_dir=empty_dir,
        representatives={},
        force_reindex=False,
    )
    assert ret == empty_dir
    assert calls["count"] == 0
    assert not (empty_dir / "representatives.fasta").exists()

    # Non-dict JSON metadata triggers clean rebuild instead of AttributeError.
    rep_dir = tmp_path / "rep_idx"
    rep_dir.mkdir()
    (rep_dir / "representatives.fasta").write_text(">a_1\nATGC\n")
    (rep_dir / "representative_meta.json").write_text("[]")
    reps = {("a", "1"): "ATGC"}

    barrier = threading.Barrier(3)
    errors: list[BaseException] = []

    def _worker() -> None:
        try:
            barrier.wait()
            core._load_or_build_minimap2_representative_index(
                aligner=_DummyAligner(),
                index_dir=rep_dir,
                representatives=reps,
                force_reindex=False,
            )
        except BaseException as exc:
            errors.append(exc)

    threads = [threading.Thread(target=_worker) for _ in range(3)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert errors == []
    assert calls["count"] == 1
    meta = json.loads((rep_dir / "representative_meta.json").read_text())
    assert isinstance(meta, dict) and "fingerprint" in meta


# ---------------------------------------------------------------------------
# 2. wgmlst scope: ONLY KMA -mem_mode strict confirmation enabled
# ---------------------------------------------------------------------------


def test_wgmlst_shares_cgmlst_mode_overrides_and_refinements(
    tmp_path: Path,
) -> None:
    sample = SampleInput(sample_id="s1", path=tmp_path / "s1.fastq", input_type="fastq")
    fasta_sample = SampleInput(
        sample_id="s1", path=tmp_path / "s1.fna", input_type="fasta"
    )

    class _Scheme:
        loci = ["a"]
        allele_files = {"a": tmp_path / "a.tfa"}

    calls = {
        "a": LocusCall(
            locus="a",
            allele_id="1",
            call_type="closest",
            confidence=0.96,
            best_match=AlleleMatch(
                locus="a", allele_id="1", identity=97.0, coverage=0.97, score=94.0
            ),
        )
    }

    confirmed: list[list[str]] = []
    refinement_passes.refine_kma_fastq_mem_strict(
        locus_calls=calls,
        scheme_type="wgmlst",
        backend="kma",
        sample=sample,
        sample_source=sample.path,
        scheme=_Scheme(),
        kma_fastq_mem_mode=True,
        threads=1,
        count_same_copy=False,
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=10.0,
        kma_fastq_mem_confirm_max_loci_fn=lambda: 10,
        call_rank_fn=ranking._call_rank,
        confirm_loci_with_tuned_aligner_fn=lambda **kw: confirmed.append(
            list(kw["candidate_loci"])
        ),
        logger=_TEST_LOGGER,
    )
    assert confirmed == [["a"]]

    # wgMLST receives the same mode overrides as cgMLST for every mode.
    for mode in ("fast", "ultrafast", "balanced"):
        wg_ov = prefilter.cgmlst_mode_overrides_impl(
            cgmlst_mode=mode,
            scheme_type="wgmlst",
            backend="minimap2",
            logger=_TEST_LOGGER,
        )
        cg_ov = prefilter.cgmlst_mode_overrides_impl(
            cgmlst_mode=mode,
            scheme_type="cgmlst",
            backend="minimap2",
            logger=_TEST_LOGGER,
        )
        assert wg_ov == cg_ov

    # Classic MLST still receives no cgMLST mode overrides.
    mlst_ov = prefilter.cgmlst_mode_overrides_impl(
        cgmlst_mode="fast",
        scheme_type="mlst",
        backend="minimap2",
        logger=_TEST_LOGGER,
    )
    assert mlst_ov.exact_hash_prefilter is False
    assert mlst_ov.minimap2_hash_prefilter is False
    assert mlst_ov.evidence_fallback_backend is None

    bsr_calls: list[list[str]] = []
    bsr_confirmed = refinement_passes.refine_bsr_minimap2_confirmation(
        locus_calls=calls,
        scheme_type="wgmlst",
        backend="minimap2",
        sample=fasta_sample,
        sample_source=fasta_sample.path,
        scheme=_Scheme(),
        mode_overrides=_default_mode_overrides(minimap2_bsr_confirm_max_loci=120),
        minimap2_representative_main_alignment=True,
        threads=1,
        count_same_copy=False,
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=0.0,
        minimap2_bsr_confirm_max_loci_fn=lambda: 120,
        low_confidence_loci_fn=ranking._low_confidence_loci,
        ultrafast_confirmation_rank_fn=ranking._ultrafast_confirmation_rank,
        call_rank_fn=ranking._call_rank,
        confirm_loci_with_tuned_aligner_fn=lambda **kw: bsr_calls.append(
            list(kw["candidate_loci"])
        ),
        logger=_TEST_LOGGER,
    )
    assert bsr_confirmed == {"a"}
    assert bsr_calls == [["a"]]

    second_pass_calls: list[list[str]] = []
    refinement_passes.refine_ultrafast_second_pass(
        locus_calls=calls,
        scheme_type="wgmlst",
        backend="minimap2",
        sample=fasta_sample,
        sample_source=fasta_sample.path,
        scheme=_Scheme(),
        minimap2_representative_main_alignment=True,
        ultrafast_second_pass_max_loci=20,
        threads=1,
        count_same_copy=False,
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=0.0,
        adaptive_ultrafast_second_pass_budget_fn=(
            ranking._adaptive_ultrafast_second_pass_budget
        ),
        ultrafast_second_pass_rank_fn=ranking._ultrafast_second_pass_rank,
        confirm_loci_with_tuned_aligner_fn=lambda **kw: second_pass_calls.append(
            list(kw["candidate_loci"])
        ),
        logger=_TEST_LOGGER,
    )
    assert second_pass_calls == [["a"]]

    fallback_merged: list[list[str]] = []

    class _DummyBlastn:
        supports_fastq = False

        def check_dependencies(self) -> None:
            return None

    refinement_passes.refine_evidence_fallback(
        locus_calls=calls,
        scheme_type="wgmlst",
        backend="minimap2",
        sample=fasta_sample,
        sample_source=fasta_sample.path,
        scheme=_Scheme(),
        mode_overrides=_default_mode_overrides(evidence_fallback_backend="blastn"),
        threads=1,
        count_same_copy=False,
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=0.0,
        cache=object(),  # type: ignore[arg-type]  # dummy cache for mocked aligner
        scheme_name="w",
        provider="pubmlst",
        allele_fastas=[],
        force_reindex=False,
        cgmlst_evidence_fallback_backend_fn=lambda: "blastn",
        cgmlst_evidence_fallback_max_loci_fn=lambda: 100,
        low_confidence_loci_fn=ranking._low_confidence_loci,
        get_aligner_fn=lambda *_a, **_kw: _DummyBlastn(),
        align_evidence_fallback_loci_fn=lambda **kw: (
            AlignmentResult(sample_id="s1", matches=[], backend="blastn"),
            0.01,
        ),
        merge_calls_from_alignment_fn=lambda **kw: fallback_merged.append(
            list(kw["loci"])
        ),
        logger=_TEST_LOGGER,
    )
    assert fallback_merged == [["a"]]

    # Clustered Stage-0 CDS check also accepts wgmlst.
    from gmlst.core.cluster_typing import _should_run_stage0_cds

    assert _should_run_stage0_cds(
        scheme_type="wgmlst",
        n_loci=100,
        cgmlst_mode="fast",
        reps_fasta=tmp_path / "missing.fa",
    )
    assert not _should_run_stage0_cds(
        scheme_type="mlst",
        n_loci=100,
        cgmlst_mode="fast",
        reps_fasta=tmp_path / "missing.fa",
    )


# ---------------------------------------------------------------------------
# 3. ranking.py & adapters_refinement.py: exact paralogs & FASTQ depth ranking
# ---------------------------------------------------------------------------


def test_merge_fallback_calls_preserves_exact_paralogs() -> None:
    paralog_base = LocusCall(
        locus="a",
        allele_id="2",
        call_type="exact",
        confidence=0.6,
        best_match=AlleleMatch(
            locus="a", allele_id="2", identity=100.0, coverage=1.0, score=100.0
        ),
        multiple_hits=True,
        allele_ids=["2", "3"],
    )
    single_fallback = LocusCall(
        locus="a",
        allele_id="2",
        call_type="exact",
        confidence=1.0,
        best_match=AlleleMatch(
            locus="a", allele_id="2", identity=100.0, coverage=1.0, score=100.0
        ),
        multiple_hits=False,
        allele_ids=["2"],
    )

    base_calls = {"a": paralog_base}
    adapters_refinement.merge_fallback_calls_impl(base_calls, {"a": single_fallback})

    assert base_calls["a"] is paralog_base
    assert base_calls["a"].multiple_hits is True
    assert base_calls["a"].allele_ids == ["2", "3"]


def test_call_rank_prioritizes_id_cov_over_depth_confidence() -> None:
    lower_id_good_depth = LocusCall(
        locus="a",
        allele_id="1",
        call_type="closest",
        confidence=0.97,  # 97% * 1.0 * 1.0 (depth=40x)
        best_match=AlleleMatch(
            locus="a",
            allele_id="1",
            identity=97.0,
            coverage=1.0,
            score=97.0,
            depth=40.0,
        ),
    )
    higher_id_low_depth = LocusCall(
        locus="a",
        allele_id="2",
        call_type="closest",
        confidence=0.663,  # 99.5% * 1.0 * (20/30)
        best_match=AlleleMatch(
            locus="a",
            allele_id="2",
            identity=99.5,
            coverage=1.0,
            score=99.5,
            depth=20.0,
        ),
    )
    higher_id_high_depth_penalty = LocusCall(
        locus="a",
        allele_id="3",
        call_type="closest",
        confidence=0.8955,  # 99.5% * 1.0 * 0.9 (depth=350x)
        best_match=AlleleMatch(
            locus="a",
            allele_id="3",
            identity=99.5,
            coverage=1.0,
            score=99.5,
            depth=350.0,
        ),
    )

    assert ranking._call_rank(higher_id_low_depth) > ranking._call_rank(
        lower_id_good_depth
    )
    assert ranking._call_rank(higher_id_high_depth_penalty) > ranking._call_rank(
        lower_id_good_depth
    )
    # Confidence still breaks ties when identity and coverage are equal.
    assert ranking._call_rank(higher_id_high_depth_penalty) > ranking._call_rank(
        higher_id_low_depth
    )

    # Merging higher-identity strict call overrides lower-identity base call.
    base = {"a": lower_id_good_depth}
    adapters_refinement.merge_fallback_calls_impl(base, {"a": higher_id_low_depth})
    assert base["a"].allele_id == "2"

    # Merging lower-identity call with higher depth-confidence does NOT override.
    adapters_refinement.merge_fallback_calls_impl(base, {"a": lower_id_good_depth})
    assert base["a"].allele_id == "2"


def test_call_rank_partial_prefers_combined_confidence_over_tiny_100pct_fragment() -> (
    None
):
    short_high_id = LocusCall(
        locus="a",
        allele_id="1",
        call_type="partial",
        confidence=0.20,
        best_match=AlleleMatch(
            locus="a",
            allele_id="1",
            identity=100.0,
            coverage=0.20,
            score=20.0,
        ),
    )
    long_partial = LocusCall(
        locus="a",
        allele_id="2",
        call_type="partial",
        confidence=0.891,
        best_match=AlleleMatch(
            locus="a",
            allele_id="2",
            identity=99.0,
            coverage=0.90,
            score=89.1,
        ),
    )
    assert ranking._call_rank(long_partial) > ranking._call_rank(short_high_id)
    base = {"a": long_partial}
    adapters_refinement.merge_fallback_calls_impl(base, {"a": short_high_id})
    assert base["a"].allele_id == "2"


def test_kma_mem_strict_confirmation_prioritizes_low_confidence_over_low_identity(
    tmp_path: Path,
) -> None:
    sample = SampleInput(sample_id="s1", path=tmp_path / "s1.fastq", input_type="fastq")
    scheme = SimpleNamespace(
        loci=["divergent", "depth_penalized"],
        allele_files={
            "divergent": tmp_path / "divergent.tfa",
            "depth_penalized": tmp_path / "depth_penalized.tfa",
        },
    )
    calls = {
        "divergent": LocusCall(
            locus="divergent",
            allele_id="1",
            call_type="closest",
            confidence=0.95,
            best_match=AlleleMatch(
                locus="divergent",
                allele_id="1",
                identity=95.0,
                coverage=1.0,
                score=95.0,
                depth=50.0,
            ),
        ),
        "depth_penalized": LocusCall(
            locus="depth_penalized",
            allele_id="2",
            call_type="closest",
            confidence=0.66,
            best_match=AlleleMatch(
                locus="depth_penalized",
                allele_id="2",
                identity=99.8,
                coverage=1.0,
                score=99.8,
                depth=20.0,
            ),
        ),
    }
    captured: list[list[str]] = []

    def _capture_confirm(**kwargs: Any) -> None:
        captured.append(list(kwargs["candidate_loci"]))

    refinement_passes.refine_kma_fastq_mem_strict(
        locus_calls=calls,
        scheme_type="cgmlst",
        backend="kma",
        sample=sample,
        sample_source=sample.path,
        scheme=scheme,
        kma_fastq_mem_mode=True,
        threads=2,
        count_same_copy=False,
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=10.0,
        kma_fastq_mem_confirm_max_loci_fn=lambda: 1,
        call_rank_fn=ranking._call_rank,
        confirm_loci_with_tuned_aligner_fn=_capture_confirm,
        logger=_TEST_LOGGER,
    )
    assert captured == [["depth_penalized"]]


# ---------------------------------------------------------------------------
# 4. refinement_passes.py / refinement.py / refinement_helpers.py
# ---------------------------------------------------------------------------


def test_refine_capped_non_exact_loci_includes_novel_and_enables_cigar(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setenv("GMLST_CGMLST_CANDIDATE_MAX_ALLELES", "50")
    sample = SampleInput(sample_id="s1", path=tmp_path / "s1.fna", input_type="fasta")

    class _Scheme:
        loci = ["a", "b", "c"]
        allele_files = {
            "a": tmp_path / "a.tfa",
            "b": tmp_path / "b.tfa",
            "c": tmp_path / "c.tfa",
        }

    class _UltrafastAligner:
        name = "minimap2"
        fasta_emit_cigar = False
        threads = 4
        count_same_copy = True

    calls = {
        "a": LocusCall(locus="a", allele_id="1", call_type="exact", confidence=1.0),
        "b": LocusCall(locus="b", allele_id="2", call_type="novel", confidence=0.92),
        "c": LocusCall(locus="c", allele_id="3", call_type="partial", confidence=0.8),
    }

    captured: dict[str, Any] = {}

    def _confirm(**kwargs: Any) -> None:
        captured.update(kwargs)

    def _unexpected(**_kwargs: Any) -> Any:
        raise AssertionError("non-CIGAR aligner must not be used directly")

    refinement_passes.refine_capped_non_exact_loci(
        locus_calls=calls,
        aln=AlignmentResult(sample_id="s1", backend="minimap2"),
        aligner=_UltrafastAligner(),
        sample=sample,
        sample_source=sample.path,
        scheme=_Scheme(),
        backend="minimap2",
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=0.0,
        align_targeted_loci_fn=_unexpected,
        merge_calls_from_alignment_fn=_unexpected,
        select_candidate_locus_fastas_fn=lambda files, loci: [
            p for loc, p in files.items() if loc in loci
        ],
        logger=_TEST_LOGGER,
        confirm_loci_with_tuned_aligner_fn=_confirm,
        threads=4,
        count_same_copy=True,
    )

    assert captured["candidate_loci"] == ["b", "c"]
    assert captured["aligner_kwargs"]["fasta_emit_cigar"] is True
    assert captured["aligner_kwargs"]["fasta_speed_profile"] == "fast"
    assert captured["aligner_kwargs"]["threads"] == 4


def test_env_overrides_mode_presets_including_zero_and_none(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample = SampleInput(sample_id="s1", path=tmp_path / "s1.fna", input_type="fasta")

    class _Scheme:
        loci = ["a"]
        allele_files = {"a": tmp_path / "a.tfa"}

    # Explicit BSR=0 disables BSR confirmation even in ultrafast mode (preset=120).
    monkeypatch.setenv("GMLST_CGMLST_MINIMAP2_BSR_CONFIRM_MAX_LOCI", "0")
    calls_bsr = {
        "a": LocusCall(locus="a", allele_id="1", call_type="partial", confidence=0.7)
    }
    bsr_ran = {"called": False}
    confirmed = refinement_passes.refine_bsr_minimap2_confirmation(
        locus_calls=calls_bsr,
        scheme_type="cgmlst",
        backend="minimap2",
        sample=sample,
        sample_source=sample.path,
        scheme=_Scheme(),
        mode_overrides=_default_mode_overrides(minimap2_bsr_confirm_max_loci=120),
        minimap2_representative_main_alignment=True,
        threads=1,
        count_same_copy=False,
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=0.0,
        minimap2_bsr_confirm_max_loci_fn=core._minimap2_bsr_confirm_max_loci,
        low_confidence_loci_fn=ranking._low_confidence_loci,
        ultrafast_confirmation_rank_fn=ranking._ultrafast_confirmation_rank,
        call_rank_fn=ranking._call_rank,
        confirm_loci_with_tuned_aligner_fn=lambda **_kw: bsr_ran.__setitem__(
            "called", True
        ),
        logger=_TEST_LOGGER,
    )
    assert bsr_ran["called"] is False
    assert confirmed == set()

    # Explicit HASH_REFINE_MAX_LOCI=0 disables hash refinement in fast mode (500).
    monkeypatch.setenv("GMLST_CGMLST_MINIMAP2_HASH_REFINE_MAX_LOCI", "0")
    calls_miss = {
        "a": LocusCall(locus="a", allele_id=None, call_type="missing", confidence=0.0)
    }
    hash_ran = {"called": False}
    refinement_passes.refine_minimap2_hash_prefilter(
        locus_calls=calls_miss,
        aln=AlignmentResult(sample_id="s1", backend="minimap2"),
        aligner=object(),
        sample=sample,
        sample_source=sample.path,
        scheme=_Scheme(),
        mode_overrides=_default_mode_overrides(minimap2_hash_refine_max_loci=500),
        use_minimap2_hash_prefilter=True,
        backend="minimap2",
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=0.0,
        align_targeted_loci_fn=lambda **_kw: (
            hash_ran.__setitem__("called", True)
            or (AlignmentResult(sample_id="s1", backend="minimap2"), 0.0)
        ),
        recompute_all_loci_with_additional_alignment_fn=lambda **_kw: calls_miss,
        select_candidate_locus_fastas_fn=lambda files, loci: list(files.values()),
        minimap2_hash_refine_max_loci_fn=core._minimap2_hash_refine_max_loci,
        logger=_TEST_LOGGER,
    )
    assert hash_ran["called"] is False

    # Explicit EVIDENCE_FALLBACK_BACKEND=none disables fallback in fast mode (blastn).
    monkeypatch.setenv("GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND", "none")
    fallback_ran = {"called": False}
    refinement_passes.refine_evidence_fallback(
        locus_calls=calls_miss,
        scheme_type="cgmlst",
        backend="minimap2",
        sample=sample,
        sample_source=sample.path,
        scheme=_Scheme(),
        mode_overrides=_default_mode_overrides(
            evidence_fallback_backend="blastn",
            evidence_fallback_max_loci=500,
        ),
        threads=1,
        count_same_copy=False,
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=0.0,
        cache=object(),  # type: ignore[arg-type]  # skipped when backend=none
        scheme_name="s",
        provider="pubmlst",
        allele_fastas=[],
        force_reindex=False,
        cgmlst_evidence_fallback_backend_fn=core._cgmlst_evidence_fallback_backend,
        cgmlst_evidence_fallback_max_loci_fn=core._cgmlst_evidence_fallback_max_loci,
        low_confidence_loci_fn=ranking._low_confidence_loci,
        get_aligner_fn=lambda *_a, **_kw: fallback_ran.__setitem__("called", True),
        align_evidence_fallback_loci_fn=lambda **_kw: None,
        merge_calls_from_alignment_fn=lambda **_kw: None,
        logger=_TEST_LOGGER,
    )
    assert fallback_ran["called"] is False


def test_ultrafast_second_pass_skips_loci_already_confirmed_by_bsr(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.delenv("GMLST_CGMLST_MINIMAP2_BSR_CONFIRM_MAX_LOCI", raising=False)
    monkeypatch.delenv("GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND", raising=False)
    monkeypatch.delenv("GMLST_CGMLST_CANDIDATE_MAX_ALLELES", raising=False)

    sample = SampleInput(sample_id="s1", path=tmp_path / "s1.fna", input_type="fasta")

    class _Scheme:
        loci = ["a", "b", "c"]
        allele_files = {
            "a": tmp_path / "a.tfa",
            "b": tmp_path / "b.tfa",
            "c": tmp_path / "c.tfa",
        }

    calls = {
        "a": LocusCall(
            locus="a",
            allele_id="1",
            call_type="partial",
            confidence=0.9,
            best_match=AlleleMatch(
                locus="a", allele_id="1", identity=99.0, coverage=0.91, score=90.0
            ),
        ),
        "b": LocusCall(
            locus="b",
            allele_id="1",
            call_type="partial",
            confidence=0.85,
            best_match=AlleleMatch(
                locus="b", allele_id="1", identity=98.0, coverage=0.87, score=85.0
            ),
        ),
        "c": LocusCall(
            locus="c",
            allele_id="1",
            call_type="closest",
            confidence=0.96,
            best_match=AlleleMatch(
                locus="c", allele_id="1", identity=97.0, coverage=0.99, score=96.0
            ),
        ),
    }

    confirm_log: list[tuple[str, list[str]]] = []

    def _record_confirm(**kwargs: Any) -> None:
        confirm_log.append((kwargs["temp_prefix"], list(kwargs["candidate_loci"])))

    refinement._apply_post_alignment_refinements_impl(
        locus_calls=calls,
        aln=AlignmentResult(sample_id="s1", backend="minimap2"),
        aligner=object(),
        sample=sample,
        sample_source=sample.path,
        scheme=_Scheme(),
        mode_overrides=_default_mode_overrides(
            minimap2_bsr_confirm_max_loci=2,
            minimap2_representative_main_alignment=True,
            evidence_fallback_backend="none",
        ),
        use_minimap2_hash_prefilter=False,
        scheme_type="cgmlst",
        backend="minimap2",
        kma_fastq_mem_mode=False,
        threads=1,
        count_same_copy=False,
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=0.0,
        minimap2_representative_main_alignment=True,
        ultrafast_second_pass_max_loci=10,
        cache=object(),  # type: ignore[arg-type]  # unused with fallback=none
        scheme_name="s",
        provider="pubmlst",
        allele_fastas=[],
        force_reindex=False,
        align_targeted_loci_fn=lambda **_kw: (
            AlignmentResult(sample_id="s1", backend="minimap2"),
            0.0,
        ),
        recompute_all_loci_with_additional_alignment_fn=lambda **_kw: calls,
        confirm_loci_with_tuned_aligner_fn=_record_confirm,
        align_evidence_fallback_loci_fn=lambda **_kw: None,
        merge_calls_from_alignment_fn=lambda **_kw: None,
        select_candidate_locus_fastas_fn=lambda files, loci: list(files.values()),
        get_aligner_fn=lambda *_a, **_kw: object(),
        low_confidence_loci_fn=ranking._low_confidence_loci,
        call_rank_fn=ranking._call_rank,
        ultrafast_confirmation_rank_fn=ranking._ultrafast_confirmation_rank,
        ultrafast_second_pass_rank_fn=ranking._ultrafast_second_pass_rank,
        adaptive_ultrafast_second_pass_budget_fn=(
            ranking._adaptive_ultrafast_second_pass_budget
        ),
        minimap2_hash_refine_max_loci_fn=lambda: 0,
        kma_fastq_mem_confirm_max_loci_fn=lambda: 0,
        minimap2_bsr_confirm_max_loci_fn=lambda: 0,
        cgmlst_evidence_fallback_backend_fn=lambda: "none",
        cgmlst_evidence_fallback_max_loci_fn=lambda: 0,
        logger=_TEST_LOGGER,
        use_cluster_index=False,
    )

    assert confirm_log == [
        ("gmlst_bsr_confirm_", ["a", "b"]),
        ("gmlst_ultra_second_pass_", ["c"]),
    ]


def test_align_targeted_loci_handles_aligner_without_name_attribute_on_empty_input(
    tmp_path: Path,
) -> None:
    class _NamelessAligner:
        pass

    result, elapsed = refinement_helpers._align_targeted_loci_impl(
        aligner=_NamelessAligner(),
        sample_source=tmp_path / "s1.fna",
        sample_id="s1",
        sample_input_type="fasta",
        loci=[],
        targeted_fastas=[],
        temp_prefix="gmlst_test_",
        write_merged_fasta_fn=lambda _paths, _out: None,
    )
    assert result.backend == "minimap2"
    assert result.matches == []
    assert elapsed == 0.0


# ---------------------------------------------------------------------------
# 5. kmer_prefilter.py: stride > 1 on shifted offsets, revcomp, non-ASCII
# ---------------------------------------------------------------------------


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def test_kmer_prefilter_stride_handles_shifted_offsets_and_revcomp() -> None:
    exact_allele = "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA"
    allele_sequences = {
        ("locusA", "1"): exact_allele,
        ("locusB", "1"): "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC",
    }

    for shift in range(4):
        shifted_contig = ("G" * shift) + exact_allele + "AAAA"
        candidates = prefilter_assembly_candidates(
            allele_sequences=allele_sequences,
            assembly_sequences=[shifted_contig],
            k=21,
            top_n=2,
            stride=4,
        )
        assert "locusA" in candidates, f"missed exact allele at shift={shift}"
        assert candidates["locusA"][0][0] == "1"

        rc_contig = ("T" * shift) + _revcomp(exact_allele) + "GGGG"
        rc_candidates = prefilter_assembly_candidates(
            allele_sequences=allele_sequences,
            assembly_sequences=[rc_contig],
            k=21,
            top_n=2,
            stride=4,
        )
        assert "locusA" in rc_candidates, f"missed revcomp allele at shift={shift}"
        assert rc_candidates["locusA"][0][0] == "1"


def test_kmer_prefilter_stride_handles_min_length_allele_and_non_ascii() -> None:
    exact_len_k = "ATGCGTACGTTAGCTAGCTAA"  # length == 21 == k
    candidates = prefilter_assembly_candidates(
        allele_sequences={("locusA", "1"): exact_len_k},
        assembly_sequences=["G" + exact_len_k + "é" + "T"],
        k=21,
        top_n=1,
        stride=4,
    )
    assert candidates["locusA"][0][0] == "1"


# ---------------------------------------------------------------------------
# 6. species_id.py: organism alias expansion in schemes_for_organism
# ---------------------------------------------------------------------------


def test_schemes_for_organism_resolves_escherichia_aliases() -> None:
    class _FakeCache:
        def load_catalog(self, provider: str) -> list[dict[str, Any]]:
            if provider == "pubmlst":
                return [
                    {
                        "scheme_name": "escherichia_1",
                        "organism": "Escherichia spp.",
                        "scheme_type": "mlst",
                        "n_loci": 7,
                        "provider": "pubmlst",
                    },
                    {
                        "scheme_name": "escherichia_3",
                        "organism": "Escherichia spp.",
                        "scheme_type": "cgmlst",
                        "n_loci": 2513,
                        "provider": "pubmlst",
                    },
                ]
            if provider == "enterobase":
                return [
                    {
                        "scheme_name": "ecoli_1",
                        "organism": "Escherichia coli",
                        "scheme_type": "mlst",
                        "n_loci": 7,
                        "provider": "enterobase",
                    },
                    {
                        "scheme_name": "ecoli_2",
                        "organism": "Escherichia coli",
                        "scheme_type": "cgmlst",
                        "n_loci": 2513,
                        "provider": "enterobase",
                    },
                ]
            if provider == "cgmlst":
                return [
                    {
                        "scheme_name": "ecoli_4",
                        "organism": "Escherichia coli",
                        "scheme_type": "cgmlst",
                        "n_loci": 2513,
                        "provider": "cgmlst",
                    }
                ]
            return []

    cache = _FakeCache()
    cgmlst_rows = schemes_for_organism(
        cache,  # type: ignore[arg-type]  # duck-typed catalog cache stub
        "Escherichia spp.",
        {"cgmlst"},
    )
    assert {row["scheme_name"] for row in cgmlst_rows} == {
        "ecoli_2",
        "ecoli_4",
        "escherichia_3",
    }

    mlst_rows = schemes_for_organism(
        cache,  # type: ignore[arg-type]  # duck-typed catalog cache stub
        "Escherichia coli",
        {"mlst"},
    )
    assert {row["scheme_name"] for row in mlst_rows} == {
        "ecoli_1",
        "escherichia_1",
    }


# ---------------------------------------------------------------------------
# 7. gene_predictor.py & cds.py: atomic .trn, EOFError, CLI fixes, cache key
# ---------------------------------------------------------------------------


def _synthetic_bacterial_contig(n_genes: int = 30) -> str:
    import random

    rng = random.Random(42)
    codons = [
        a + b + c
        for a in "ACGT"
        for b in "ACGT"
        for c in "ACGT"
        if a + b + c not in {"TAA", "TAG", "TGA"}
    ]
    parts = [
        "AGGAGGTAAAAA"
        + "ATG"
        + "".join(rng.choices(codons, k=280))
        + "TAA"
        + "TTTTAAAACCCC"
        for _ in range(n_genes)
    ]
    return "".join(parts)


def test_create_pyrodigal_training_file_is_atomic_on_error(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample = tmp_path / "genome.fna"
    sample.write_text(f">c1\n{_synthetic_bacterial_contig()}\n")
    out_trn = tmp_path / "pre_computed" / "pyrodigal_training.trn"

    # Normal write produces a valid non-empty training file without leftover .tmp.
    written = create_pyrodigal_training_file(sample, out_trn)
    assert written == out_trn
    assert out_trn.is_file() and out_trn.stat().st_size > 0
    assert not list(out_trn.parent.glob("*.tmp"))

    # If dump fails mid-write, existing valid file is preserved and temp is cleaned up.
    original_bytes = out_trn.read_bytes()

    class _BoomTraining:
        def dump(self, handle: Any) -> None:
            handle.write(b"partial")
            raise OSError("disk full")

    class _FakeFinder:
        def __init__(self, **_kwargs: Any) -> None:
            pass

        def train(self, *_contigs: Any) -> _BoomTraining:
            return _BoomTraining()

    monkeypatch.setattr(gene_predictor.pyrodigal, "GeneFinder", _FakeFinder)
    with pytest.raises(OSError, match="disk full"):
        create_pyrodigal_training_file(sample, out_trn)

    assert out_trn.read_bytes() == original_bytes
    assert not list(out_trn.parent.glob("*.tmp"))


def test_prodigal_predictor_recovers_from_corrupt_trn_eof_and_propagates_missing_sample(
    tmp_path: Path,
) -> None:
    sample = tmp_path / "genome.fna"
    sample.write_text(f">c1\n{_synthetic_bacterial_contig()}\n")

    corrupt_trn = tmp_path / "corrupt.trn"
    corrupt_trn.write_bytes(b"")  # 0-byte file -> Pyrodigal raises EOFError

    predictor = ProdigalPredictor(
        tool="pyrodigal",
        mode="single",
        training_file=corrupt_trn,
        enable_fallback=True,
    )
    genes = predictor.predict(sample, "s1")
    assert genes
    assert all(gene.contig_id == "c1" for gene in genes)

    # With enable_fallback=False, corrupt training file propagates EOFError.
    strict_predictor = ProdigalPredictor(
        tool="pyrodigal",
        mode="single",
        training_file=corrupt_trn,
        enable_fallback=False,
    )
    with pytest.raises(EOFError):
        strict_predictor.predict(sample, "s1")

    # Missing input FASTA MUST raise FileNotFoundError even with enable_fallback=True.
    missing_sample = tmp_path / "does_not_exist.fna"
    with pytest.raises(FileNotFoundError):
        predictor.predict(missing_sample, "missing")


def test_prodigal_cli_handles_gz_flags_auto_meta_retry_and_contig_id(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    gz_sample = tmp_path / "small.fna.gz"
    with gzip.open(gz_sample, "wt", encoding="utf-8") as fh:
        fh.write(">contig_a_v1\n" + ("ATG" + "GCT" * 100 + "TAA") + "\n")

    trn_file = tmp_path / "train.trn"
    trn_file.write_bytes(b"trn")

    monkeypatch.setattr(
        gene_predictor.shutil, "which", lambda _bin: "/usr/bin/prodigal"
    )

    recorded_cmds: list[list[str]] = []

    def _fake_run(
        cmd: list[str],
        *,
        check: bool,
        capture_output: bool,
        text: bool,
        timeout: float,
    ) -> None:
        assert check is True and capture_output is True and text is True
        recorded_cmds.append(list(cmd))
        in_path = Path(cmd[cmd.index("-i") + 1])
        # Input must be decompressed plain FASTA (not .gz).
        assert in_path.read_text().startswith(">contig_a_v1\n")
        if cmd[cmd.index("-p") + 1] == "single":
            raise subprocess.CalledProcessError(
                1,
                cmd,
                stderr="Error: Sequence must be 20000 characters",
            )
        out_path = Path(cmd[cmd.index("-d") + 1])
        out_path.write_text(
            ">contig_a_v1_1 # 1 # 306 # 1 # ID=1_1;partial=00;start_type=ATG\n"
            + ("ATG" + "GCT" * 100 + "TAA")
            + "\n"
            ">contig_a_v1_2 # 310 # 615 # -1 # ID=1_2;partial=10;start_type=ATG\n"
            + ("ATG" + "GCT" * 100 + "TAA")
            + "\n"
        )

    monkeypatch.setattr(gene_predictor.subprocess, "run", _fake_run)

    predictor = ProdigalPredictor(
        tool="prodigal",
        mode="auto",
        training_file=trn_file,
        closed_ends=True,
        min_gene_len=100,
        max_gene_len=5000,
    )
    genes = predictor.predict(gz_sample, "s1")

    assert len(recorded_cmds) == 2
    assert "-c" in recorded_cmds[0]
    assert "-t" in recorded_cmds[0]
    assert str(trn_file) in recorded_cmds[0]
    assert recorded_cmds[1][recorded_cmds[1].index("-p") + 1] == "meta"
    assert "-c" in recorded_cmds[1]
    assert "-t" not in recorded_cmds[1]

    assert len(genes) == 2
    assert genes[0].contig_id == "contig_a_v1"
    assert genes[0].start == 1
    assert genes[0].end == 306
    assert genes[0].strand == "+"
    assert genes[0].partial_begin is False
    assert genes[0].partial_end is False
    assert genes[1].contig_id == "contig_a_v1"
    assert genes[1].strand == "-"
    assert genes[1].partial_begin is True
    assert genes[1].partial_end is False


def test_resolve_training_file_handles_empty_scheme_readonly_dir_and_zero_byte_trn(
    tmp_path: Path,
) -> None:
    # Empty allele_files returns None instead of StopIteration/ValueError.
    assert (
        cds.resolve_cgmlst_cds_training_file_impl(
            allele_files={},
            sample_paths=[],
            mode="meta",
            configured_training_file_fn=lambda: None,
            scheme_precomputed_dir_fn=lambda _files: (_ for _ in ()).throw(
                AssertionError("must not call precomputed dir on empty allele_files")
            ),
            logger=_TEST_LOGGER,
        )
        is None
    )

    # Read-only scheme directory (PermissionError) returns None cleanly.
    allele = tmp_path / "a.tfa"
    allele.write_text(">a_1\nATGC\n")

    def _deny(_files: dict[str, Path]) -> Path:
        raise PermissionError("read-only scheme dir")

    assert (
        cds.resolve_cgmlst_cds_training_file_impl(
            allele_files={"a": allele},
            sample_paths=[],
            mode="single",
            configured_training_file_fn=lambda: None,
            scheme_precomputed_dir_fn=_deny,
            logger=_TEST_LOGGER,
        )
        is None
    )

    # 0-byte corrupt training file is NOT accepted as valid in meta mode.
    pre_dir = tmp_path / "pre_computed"
    pre_dir.mkdir()
    (pre_dir / "pyrodigal_training.trn").write_bytes(b"")
    assert (
        cds.resolve_cgmlst_cds_training_file_impl(
            allele_files={"a": allele},
            sample_paths=[],
            mode="meta",
            configured_training_file_fn=lambda: None,
            scheme_precomputed_dir_fn=lambda _files: pre_dir,
            logger=_TEST_LOGGER,
        )
        is None
    )


def test_predict_cds_genes_cache_invalidates_on_training_file_change_and_shares_lock(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    clear_scheme_load_memos()
    sample = tmp_path / "s.fna"
    sample.write_text(">c1\nATGAAATTT\n")
    trn = tmp_path / "model.trn"
    trn.write_bytes(b"v1")

    call_count = {"n": 0}

    def _fake_predict(self: Any, _path: Path, sample_id: str) -> list[PredictedGene]:
        call_count["n"] += 1
        return [
            PredictedGene(
                sample_id=sample_id,
                gene_id=f"gene_{call_count['n']}",
                sequence="ATGAAATTT",
            )
        ]

    monkeypatch.setattr(ProdigalPredictor, "predict", _fake_predict)

    first = cds.predict_cds_genes_impl(
        sample,
        cds_prediction_mode="single",
        cds_training_file=trn,
        cds_closed_ends=False,
    )
    second = cds.predict_cds_genes_impl(
        sample,
        cds_prediction_mode="single",
        cds_training_file=trn,
        cds_closed_ends=False,
    )
    assert call_count["n"] == 1
    assert first == second

    # Mutate training file in place (size + mtime change) -> must invalidate cache!
    trn.write_bytes(b"v2_longer_model")
    st = trn.stat()
    os.utime(trn, ns=(st.st_atime_ns + 1_000, st.st_mtime_ns + 1_000))

    third = cds.predict_cds_genes_impl(
        sample,
        cds_prediction_mode="single",
        cds_training_file=trn,
        cds_closed_ends=False,
    )
    assert call_count["n"] == 2
    assert third[0].gene_id == "gene_2"

    # Verify _MEMO_LOCK synchronizes with clear_scheme_load_memos().
    assert hasattr(cds, "_MEMO_LOCK") and cds._MEMO_LOCK is _MEMO_LOCK
    clear_scheme_load_memos()
    assert len(cds._CDS_GENES_CACHE) == 0


# ---------------------------------------------------------------------------
# 8. adapters_exact_hash.py: core hooks are genuinely exercised
# ---------------------------------------------------------------------------


def test_adapters_exact_hash_routes_through_core_hooks(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    clear_scheme_load_memos()
    sample = tmp_path / "sample.fna"
    sample.write_text(">c1\nATGAAATTT\n")

    # Verify _predict_cds_sequences routes through core._predict_cds_genes.
    monkeypatch.setattr(
        core,
        "_predict_cds_genes",
        lambda *_a, **_kw: [
            PredictedGene(sample_id="s", gene_id="g1", sequence="atgaaattt")
        ],
    )
    seqs = core._predict_cds_sequences(
        sample,
        cds_prediction_mode="meta",
        cds_training_file=None,
        cds_closed_ends=False,
    )
    assert seqs == ["ATGAAATTT"]

    # Verify _load_or_build_exact_hash_indexes routes via core._build_allele_hash_index.
    allele = tmp_path / "a.tfa"
    allele.write_text(">a_1\nATGAAATTT\n")
    sentinel = {"custom_digest": [("a", "1")]}
    monkeypatch.setattr(core, "_build_allele_hash_index", lambda _seqs: sentinel)
    built = core._load_or_build_exact_hash_indexes(
        allele_files={"a": allele},
        allele_sequences={"a": {"1": "ATGAAATTT"}},
    )
    assert built == sentinel


def test_guess_plan_routes_escherichia_spp_fingerprint_to_ecoli_cgmlst(
    tmp_path: Path,
) -> None:
    from gmlst.commands.typing_guess import resolve_guess_routes
    from gmlst.core.species_id import (
        FINGERPRINT_K,
        FINGERPRINT_SAMPLE_RATE,
        sketch_sequence,
    )
    from gmlst.database.scheme_prefs import load_scheme_preferences

    seq = "ACCTGATCGGTACAGCTAAGGCTTGCAATCGGTACAGGCTTAACCGGATCCAATG" * 6
    sample = tmp_path / "ecoli.fna"
    sample.write_text(f">c1\n{seq}\n")
    payload = {
        "version": FINGERPRINTS_VERSION,
        "k": FINGERPRINT_K,
        "sample_rate": FINGERPRINT_SAMPLE_RATE,
        "fingerprints": [
            {
                "organism": "Escherichia spp.",
                "k": FINGERPRINT_K,
                "sample_rate": FINGERPRINT_SAMPLE_RATE,
                "hashes": sorted(sketch_sequence(seq)),
                "source_scheme": "escherichia_1",
            }
        ],
    }

    class _GuessCache:
        def load_catalog(self, provider: str) -> list[dict[str, Any]]:
            if provider == "enterobase":
                return [
                    {
                        "scheme_name": "ecoli_2",
                        "organism": "Escherichia coli",
                        "scheme_type": "cgmlst",
                        "n_loci": 2513,
                        "provider": "enterobase",
                    }
                ]
            if provider == "cgmlst":
                return [
                    {
                        "scheme_name": "ecoli_4",
                        "organism": "Escherichia coli",
                        "scheme_type": "cgmlst",
                        "n_loci": 2513,
                        "provider": "cgmlst",
                    }
                ]
            return []

        def is_downloaded(self, _name: str, _provider: str) -> bool:
            return True

    plan = resolve_guess_routes(
        [sample],
        type_set=frozenset({"cgmlst", "wgmlst"}),
        cache=_GuessCache(),
        fingerprints=payload,
        preferences=load_scheme_preferences(),
        ensure_downloads=False,
    )
    assert plan.skipped == []
    assert len(plan.routes) == 1
    assert plan.routes[0].scheme == "ecoli_2"
    assert plan.routes[0].provider == "enterobase"


def test_find_and_purge_index_across_all_four_backends(tmp_path: Path) -> None:
    for backend, files, expected_name in (
        ("blastn", ["alleles.fasta", "alleles.nhr", "alleles.nin"], "alleles"),
        ("minimap2", ["alleles.fasta", "alleles.asm5.mmi"], "idx_minimap2"),
        (
            "kma",
            [
                "alleles.fasta",
                "kma_db.name",
                "kma_db.length.b",
                "kma_db.seq.b",
                "kma_db.comp.b",
            ],
            "idx_kma",
        ),
        ("nucmer", ["alleles.fasta"], "alleles.fasta"),
    ):
        idx_dir = tmp_path / f"idx_{backend}"
        idx_dir.mkdir()
        for name in files:
            (idx_dir / name).write_text("data")
        (idx_dir / "index_meta.json").write_text('{"backend": "x"}')
        (idx_dir / ".index.lock").write_text("")

        found = indexing.find_index_impl(idx_dir, backend)
        assert found is not None
        assert found.name == expected_name

        indexing.purge_backend_index_impl(index_dir=idx_dir, backend=backend)
        assert indexing.find_index_impl(idx_dir, backend) is None
        assert not (idx_dir / "index_meta.json").exists()
        # Lock file is preserved and ignored by index_is_empty_impl.
        assert (idx_dir / ".index.lock").exists()
        assert indexing.index_is_empty_impl(idx_dir) is True


def test_minimap2_representative_prefilter_candidates_filters_and_ranks(
    tmp_path: Path,
) -> None:
    class _FakeAligner:
        def align(
            self,
            _sample: Path,
            _index: Path,
            _loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            return AlignmentResult(
                sample_id="s1",
                backend="minimap2",
                matches=[
                    AlleleMatch(
                        locus="a",
                        allele_id="1",
                        identity=96.0,
                        coverage=0.90,
                        score=86.4,
                    ),
                    AlleleMatch(
                        locus="a",
                        allele_id="2",
                        identity=99.0,
                        coverage=0.98,
                        score=97.0,
                    ),
                    AlleleMatch(
                        locus="b",
                        allele_id="1",
                        identity=90.0,  # below min_identity
                        coverage=1.0,
                        score=90.0,
                    ),
                ],
            )

    candidates, rep_aln = prefilter.minimap2_representative_prefilter_candidates_impl(
        aligner=_FakeAligner(),
        sample_path=tmp_path / "s1.fna",
        loci=["a", "b"],
        representatives={("a", "1"): "ATGC", ("b", "1"): "CCCC"},
        representative_index_path=tmp_path / "rep_idx",
        min_identity=95.0,
        min_coverage=0.8,
    )
    assert rep_aln is not None
    assert list(candidates.keys()) == ["a"]
    assert candidates["a"][0][0] == "2"

    # Empty representatives short-circuits without requiring index path.
    empty_cands, empty_aln = (
        prefilter.minimap2_representative_prefilter_candidates_impl(
            aligner=_FakeAligner(),
            sample_path=tmp_path / "s1.fna",
            loci=["a"],
            representatives={},
            representative_index_path=None,
            min_identity=95.0,
            min_coverage=0.8,
        )
    )
    assert empty_cands == {}
    assert empty_aln is None


def test_align_blastn_clustered_reps_passes_known_loci_to_rep_offsets(
    tmp_path: Path,
) -> None:
    from types import SimpleNamespace

    from gmlst.core.refinement_passes import _align_blastn_clustered_reps

    idx_dir = tmp_path / "idx"
    idx_dir.mkdir()
    # Legacy unescaped underscore rep_id header requires known_loci to resolve LOC_A.
    (idx_dir / "alleles.fasta").write_text(">LOC_A_1_v2\nATGAAATTT\n")
    sample = tmp_path / "s1.fna"
    sample.write_text(">c1\nATGAAATTT\n")

    seen_fastas: list[str] = []

    class _FakeBlastn:
        def index(self, fastas: list[Path], out_dir: Path) -> Path:
            seen_fastas.append(fastas[0].read_text())
            return out_dir / "db"

        def align(
            self,
            _sample: Path,
            _index: Path,
            loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            return AlignmentResult(sample_id="s1", backend="blastn", matches=[])

    cluster_index = SimpleNamespace(
        index_dir=idx_dir,
        locus_lengths={"LOC_A": frozenset({9})},
        locus_hashes={},
    )
    res = _align_blastn_clustered_reps(
        fallback_aligner=_FakeBlastn(),
        sample=SimpleNamespace(path=sample, input_type="fasta", sample_id="s1"),  # type: ignore[arg-type]  # duck-typed SampleInput stub
        sample_source=sample,
        loci=["LOC_A"],
        cluster_index=cluster_index,
        count_same_copy=False,
    )
    assert res is not None
    assert seen_fastas == [">LOC_A_1_v2\nATGAAATTT\n"]
