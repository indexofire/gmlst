"""Regression tests for WP-H P1.1 core pipeline & clustered cgMLST fixes."""

from __future__ import annotations

import gc
import json
import logging
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace
from typing import Any
from unittest.mock import MagicMock

import pytest
import xxhash

from gmlst.aligners.base import AlignmentResult, AlleleMatch, split_allele_id
from gmlst.core import cluster_stage1
from gmlst.core.chunked_align import align_targeted_fastas_chunked
from gmlst.core.cluster_hash_store import (
    _BINARY_MAGIC_V2,
    _HEADER_V2_STRUCT,
    _LOCUS_META_STRUCT,
    _POOL_BIT,
    _U16_STRUCT,
    _U32_STRUCT,
    open_exact_hashes_v2,
    write_exact_hashes_v2,
)
from gmlst.core.cluster_index import (
    ClusteredSchemeIndex,
    load_or_build_cluster_index_impl,
)
from gmlst.core.cluster_stage1 import (
    load_or_build_rep_offsets,
    resolve_stage1_exact_matches,
    write_subset_representatives,
)
from gmlst.core.cluster_typing import run_clustered_alignment_phase_impl
from gmlst.core.exact_hash import allele_files_fingerprint_impl
from gmlst.core.indexing import (
    ensure_full_index_impl,
    find_index_impl,
    index_is_empty_impl,
    is_index_stale_impl,
    purge_backend_index_impl,
)
from gmlst.core.pipeline import _type_single_sample
from gmlst.core.pipeline_prefilter import (
    _ensure_full_index_locked,
    _resolve_exact_matches,
    _run_prefilter_phase,
)
from gmlst.core.types import TypingContext
from gmlst.readers.sample import SampleInput
from gmlst.scheme_load_cache import clear_scheme_load_memos


def _make_core_mock() -> MagicMock:
    mod = MagicMock()
    mod.AlignmentResult = AlignmentResult
    mod.time = time
    mod.logger = logging.getLogger("test_wp_h_p1")
    return mod


# ---------------------------------------------------------------------------
# Task 1: Parallel prefilter fallback lock & per-sample FASTA guards
# ---------------------------------------------------------------------------


def test_ensure_full_index_locked_serializes_concurrent_builds(
    tmp_path: Path,
) -> None:
    index_dir = tmp_path / "idx"
    allele = tmp_path / "a.tfa"
    allele.write_text(">a_1\nATGCGTACGTTAGCTAGCTA\n", encoding="utf-8")

    active = 0
    max_active = 0
    index_builds = 0
    state_lock = threading.Lock()
    barrier = threading.Barrier(4)

    class _SlowAligner:
        def index(self, allele_fastas: list[Path], out_dir: Path) -> Path:
            nonlocal active, max_active, index_builds
            with state_lock:
                active += 1
                max_active = max(max_active, active)
                index_builds += 1
            try:
                time.sleep(0.05)
                out_dir.mkdir(parents=True, exist_ok=True)
                merged = out_dir / "alleles.fasta"
                merged.write_text(
                    "".join(p.read_text(encoding="utf-8") for p in allele_fastas),
                    encoding="utf-8",
                )
                (out_dir / "alleles.asm5.mmi").write_text("mmi", encoding="utf-8")
                return out_dir
            finally:
                with state_lock:
                    active -= 1

    aligner = _SlowAligner()
    core_mod = SimpleNamespace(
        _ensure_full_index=lambda **kw: ensure_full_index_impl(
            **kw,
            logger=logging.getLogger("test_wp_h_p1"),
            index_is_empty_fn=index_is_empty_impl,
            purge_backend_index_fn=purge_backend_index_impl,
            find_index_fn=find_index_impl,
            is_index_stale_fn=is_index_stale_impl,
        )
    )

    def _worker() -> Path:
        barrier.wait()
        return _ensure_full_index_locked(
            core_mod=core_mod,
            aligner=aligner,
            backend="minimap2",
            scheme_name="dummy",
            allele_fastas=[allele],
            index_dir=index_dir,
            force_reindex=False,
        )

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = [fut.result() for fut in [pool.submit(_worker) for _ in range(4)]]

    assert all(res == index_dir for res in results)
    assert max_active == 1
    assert index_builds == 1
    assert (tmp_path / ".idx.index.lock").is_file()
    assert not (index_dir / ".idx.index.lock").exists()


def test_ensure_full_index_locked_degrades_when_lock_parent_unwritable(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    index_dir = tmp_path / "ro_idx"
    index_dir.mkdir()
    real_open = Path.open

    def _deny_lock(self: Path, *args: Any, **kwargs: Any) -> Any:
        if self.name.endswith(".index.lock"):
            raise PermissionError("read-only cache")
        return real_open(self, *args, **kwargs)

    monkeypatch.setattr(Path, "open", _deny_lock)
    core_mod = SimpleNamespace(_ensure_full_index=lambda **kw: kw["index_dir"])
    res = _ensure_full_index_locked(
        core_mod=core_mod,
        aligner=object(),
        backend="minimap2",
        scheme_name="dummy",
        allele_fastas=[],
        index_dir=index_dir,
        force_reindex=False,
    )
    assert res == index_dir


@pytest.mark.parametrize("paired", [False, True])
def test_type_single_sample_guards_fastq_from_fasta_only_paths(
    tmp_path: Path,
    paired: bool,
) -> None:
    r1 = tmp_path / "reads_R1.fastq"
    r1.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
    r2 = tmp_path / "reads_R2.fastq"
    if paired:
        r2.write_text("@r2\nTGCA\n+\nIIII\n", encoding="utf-8")
    sample = SampleInput(
        sample_id="reads",
        path=r1,
        input_type="fastq",
        mate_path=r2 if paired else None,
    )
    allele = tmp_path / "a.tfa"
    allele.write_text(">a_1\nATGCGT\n", encoding="utf-8")
    index_dir = tmp_path / "idx"

    align_calls: list[tuple[Any, Path, list[str], str]] = []
    refinement_flags: dict[str, bool] = {}

    class _FakeAligner:
        supports_fastq = True

        def align(
            self,
            source: Path | tuple[Path, Path],
            idx_path: Path,
            loci: list[str],
            input_type: str,
        ) -> AlignmentResult:
            align_calls.append((source, idx_path, list(loci), input_type))
            return AlignmentResult(
                sample_id="reads",
                matches=[],
                failed_loci=[],
                backend="minimap2",
                runtime_seconds=0.1,
            )

    core_mod = _make_core_mock()
    core_mod._run_clustered_alignment_phase.side_effect = AssertionError(
        "FASTQ sample must not enter clustered alignment"
    )
    core_mod._resolve_exact_cds_matches.side_effect = AssertionError(
        "FASTQ sample must not enter exact CDS hashing"
    )
    core_mod._ensure_full_index.return_value = index_dir
    core_mod.call_all_loci.return_value = {}

    def _capture_refine(**kwargs: Any) -> dict[str, Any]:
        refinement_flags["use_cluster_index"] = kwargs["use_cluster_index"]
        refinement_flags["use_minimap2_hash_prefilter"] = kwargs[
            "use_minimap2_hash_prefilter"
        ]
        refinement_flags["minimap2_representative_main_alignment"] = kwargs[
            "minimap2_representative_main_alignment"
        ]
        return {}

    core_mod._apply_post_alignment_refinements.side_effect = _capture_refine
    core_mod.lookup_st.return_value = SimpleNamespace(sample_id="reads", st="-")

    scheme = SimpleNamespace(name="cg", loci=["a"], allele_files={"a": allele})
    ctx = TypingContext(
        core=core_mod,
        sample=sample,
        scheme=scheme,
        backend="minimap2",
        aligner=_FakeAligner(),
        scheme_name="cg",
        provider="pubmlst",
        scheme_type="cgmlst",
        use_cluster_index=True,
        cluster_index=object(),
        use_prefilter=True,
        use_minimap2_hash_prefilter=True,
        use_exact_hash_prefilter=True,
        exact_hash_index={"hash": [("a", "1")]},
        minimap2_representative_main_alignment=True,
        index_dir=index_dir,
        index_path=None,
        allele_fastas=[allele],
        normalized_policy="default",
        chew_cds_gate=False,
    )

    st_result, returned_index = _type_single_sample(ctx)
    assert st_result.sample_id == "reads"
    assert returned_index == index_dir
    core_mod._ensure_full_index.assert_called_once()
    assert align_calls == [((r1, r2) if paired else r1, index_dir, ["a"], "fastq")]
    assert refinement_flags == {
        "use_cluster_index": False,
        "use_minimap2_hash_prefilter": False,
        "minimap2_representative_main_alignment": False,
    }


def test_resolve_exact_matches_skips_non_single_fasta(tmp_path: Path) -> None:
    core_mod = _make_core_mock()
    core_mod._resolve_exact_cds_matches.side_effect = AssertionError("must not run")
    ctx = TypingContext(
        core=core_mod,
        use_exact_hash_prefilter=True,
        exact_hash_index={"h": [("a", "1")]},
    )
    fq = SampleInput(sample_id="fq", path=tmp_path / "s.fastq", input_type="fastq")
    paired_fa = SampleInput(
        sample_id="pfa",
        path=tmp_path / "a.fna",
        input_type="fasta",
        mate_path=tmp_path / "b.fna",
    )
    assert _resolve_exact_matches(ctx, core_mod, fq) == {}
    assert _resolve_exact_matches(ctx, core_mod, paired_fa) == {}


# ---------------------------------------------------------------------------
# Task 2: Representative-only minimap2 prefilter
# ---------------------------------------------------------------------------


def test_representative_only_unconfident_falls_back_to_full_index(
    tmp_path: Path,
) -> None:
    sample_path = tmp_path / "s1.fna"
    sample_path.write_text(">c1\nATGC\n", encoding="utf-8")
    sample = SampleInput(sample_id="s1", path=sample_path, input_type="fasta")
    scheme = SimpleNamespace(name="cg", loci=["a", "b", "c", "d"], allele_files={})
    index_dir = tmp_path / "full_idx"
    index_dir.mkdir()

    rep_aln = AlignmentResult(
        sample_id="s1",
        matches=[AlleleMatch(locus="a", allele_id="1", identity=100.0, coverage=1.0)],
        failed_loci=["b", "c", "d"],
        backend="minimap2",
        runtime_seconds=0.2,
    )
    full_aln = AlignmentResult(
        sample_id="s1",
        matches=[
            AlleleMatch(locus=loc, allele_id="2", identity=99.0, coverage=1.0)
            for loc in ("a", "b", "c", "d")
        ],
        failed_loci=[],
        backend="minimap2",
        runtime_seconds=0.5,
    )

    align_calls: list[tuple[Path, list[str]]] = []

    class _Aligner:
        fasta_emit_cigar = False

        def align(
            self,
            _source: Path | tuple[Path, Path],
            idx_path: Path,
            loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            align_calls.append((idx_path, list(loci)))
            return full_aln

    core_mod = _make_core_mock()
    tmp_sub = tmp_path / "tmp_pf"
    tmp_sub.mkdir()
    core_mod.temp_dir.return_value.__enter__ = lambda _s: tmp_sub
    core_mod.temp_dir.return_value.__exit__ = lambda *_a: None
    core_mod._minimap2_representative_prefilter_candidates.return_value = (
        {"a": [("1", 100.0)]},
        rep_aln,
    )
    core_mod._prefilter_is_confident.return_value = False
    core_mod._select_candidate_locus_fastas.return_value = []
    core_mod._candidate_max_alleles_per_locus.return_value = 0
    core_mod._minimap2_hash_locus_top_n.return_value = 0
    core_mod._ensure_full_index.return_value = index_dir

    ctx = TypingContext(
        core=core_mod,
        scheme=scheme,
        backend="minimap2",
        scheme_name="cg",
        use_prefilter=True,
        use_minimap2_hash_prefilter=True,
        minimap2_representative_main_alignment=True,
        minimap2_prefilter_index_path=tmp_path / "rep_idx",
        prefilter_min_loci_fraction=0.75,
        index_dir=index_dir,
        allele_fastas=[],
    )

    aln, out_index = _run_prefilter_phase(
        ctx,
        core_mod,
        sample,
        scheme,
        _Aligner(),
        "minimap2",
        sample_path,
        exact_matches={},
        index_path=None,
    )
    assert out_index == index_dir
    core_mod._ensure_full_index.assert_called_once()
    assert align_calls == [(index_dir, ["a", "b", "c", "d"])]
    assert aln is full_aln


@pytest.mark.parametrize("emit_cigar", [False, True])
def test_representative_only_preserves_fragments_and_caps_non_cigar_identity(
    tmp_path: Path,
    emit_cigar: bool,
) -> None:
    sample_path = tmp_path / "s1.fna"
    sample_path.write_text(">c1\nATGC\n", encoding="utf-8")
    sample = SampleInput(sample_id="s1", path=sample_path, input_type="fasta")
    scheme = SimpleNamespace(name="cg", loci=["a", "b", "c", "d"], allele_files={})

    m_a = AlleleMatch(locus="a", allele_id="1", identity=100.0, coverage=1.0, score=100)
    m_b = AlleleMatch(locus="b", allele_id="1", identity=100.0, coverage=1.0, score=100)
    m_c = AlleleMatch(locus="c", allele_id="1", identity=98.0, coverage=1.0, score=98.0)
    f_a = AlleleMatch(locus="a", allele_id="1", identity=100.0, coverage=0.5, score=50)
    f_b = AlleleMatch(locus="b", allele_id="1", identity=100.0, coverage=0.6, score=60)
    f_c = AlleleMatch(locus="c", allele_id="1", identity=98.0, coverage=0.5, score=49)

    rep_aln = AlignmentResult(
        sample_id="s1",
        matches=[m_a, m_b, m_c],
        failed_loci=["d"],
        backend="minimap2",
        runtime_seconds=0.3,
        fragments=[f_a, f_b, f_c],
    )

    class _Aligner:
        fasta_emit_cigar = emit_cigar

        def align(self, *_a: Any, **_k: Any) -> AlignmentResult:
            raise AssertionError("representative-only mode must not re-align")

    core_mod = _make_core_mock()
    tmp_sub = tmp_path / "tmp_pf"
    tmp_sub.mkdir()
    core_mod.temp_dir.return_value.__enter__ = lambda _s: tmp_sub
    core_mod.temp_dir.return_value.__exit__ = lambda *_a: None
    core_mod._minimap2_representative_prefilter_candidates.return_value = (
        {"a": [("1", 100.0)], "b": [("1", 100.0)], "c": [("1", 98.0)]},
        rep_aln,
    )
    core_mod._prefilter_is_confident.return_value = True
    core_mod._ensure_full_index.side_effect = AssertionError("must not build full")

    ctx = TypingContext(
        core=core_mod,
        scheme=scheme,
        backend="minimap2",
        scheme_name="cg",
        use_prefilter=True,
        use_minimap2_hash_prefilter=True,
        minimap2_representative_main_alignment=True,
        minimap2_prefilter_index_path=tmp_path / "rep_idx",
        index_dir=tmp_path / "idx",
    )

    aln, _ = _run_prefilter_phase(
        ctx,
        core_mod,
        sample,
        scheme,
        _Aligner(),
        "minimap2",
        sample_path,
        exact_matches={"a": m_a},
        index_path=None,
    )
    expected_b_id = 100.0 if emit_cigar else 99.9
    by_match = {m.locus: m for m in aln.matches}
    by_frag = {f.locus: f for f in aln.fragments}

    assert set(by_match) == {"b", "c"}
    assert set(by_frag) == {"b", "c"}
    assert aln.failed_loci == ["d"]
    assert by_match["b"].identity == pytest.approx(expected_b_id)
    assert by_match["b"].score == pytest.approx(expected_b_id * 1.0)
    assert by_frag["b"].identity == pytest.approx(expected_b_id)
    assert by_frag["b"].score == pytest.approx(expected_b_id * 0.6)
    assert by_match["c"].identity == pytest.approx(98.0)
    assert by_frag["c"].identity == pytest.approx(98.0)


# ---------------------------------------------------------------------------
# Task 3 & 4: Underscore rep_id, atomic writes, memo lock/key, non-dict JSON
# ---------------------------------------------------------------------------


def test_cluster_index_underscore_rep_id_offsets_and_headers(tmp_path: Path) -> None:
    clear_scheme_load_memos()
    s1 = "A" * 100
    s2 = "C" * 100
    s3 = "G" * 100
    tfa_a = tmp_path / "locA.tfa"
    tfa_a.write_text(f">locA_new_1\n{s1}\n>locA_2\n{s2}\n", encoding="utf-8")
    tfa_b = tmp_path / "loc_B_v2.tfa"
    tfa_b.write_text(f">loc_B_v2_alt_7\n{s3}\n", encoding="utf-8")

    idx_dir = tmp_path / "clustered"
    built = load_or_build_cluster_index_impl(
        allele_files={"locA": tfa_a, "loc_B_v2": tfa_b},
        index_dir=idx_dir,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=logging.getLogger("test_wp_h_p1"),
    )

    # Exact hashes preserve original verbatim allele IDs with underscores
    assert built.locus_hashes["locA"].get(xxhash.xxh3_128_digest(s1.encode())) == (
        "new_1",
    )
    assert built.locus_hashes["loc_B_v2"].get(xxhash.xxh3_128_digest(s3.encode())) == (
        "alt_7",
    )

    # reps_offsets.json is written directly by build with exact spans
    offsets_json = idx_dir / "reps_offsets.json"
    assert offsets_json.is_file()
    reps_fa = idx_dir / "alleles.fasta"
    headers = [
        line[1:].strip()
        for line in reps_fa.read_text(encoding="utf-8").splitlines()
        if line.startswith(">")
    ]
    assert [split_allele_id(h)[0] for h in headers] == ["locA", "locA", "loc_B_v2"]

    offsets = load_or_build_rep_offsets(reps_fa)
    assert set(offsets) == {"locA", "loc_B_v2"}

    # Even if reps_offsets.json is deleted, re-scanning recovers both loci
    offsets_json.unlink()
    cluster_stage1._REP_OFFSETS_CACHE.clear()
    rebuilt_offsets = load_or_build_rep_offsets(reps_fa)
    assert rebuilt_offsets == offsets

    sub = tmp_path / "sub.fasta"
    assert write_subset_representatives(reps_fa, rebuilt_offsets, ["locA"], sub) == 1
    sub_text = sub.read_text(encoding="utf-8")
    assert s1 in sub_text and s2 in sub_text and s3 not in sub_text


def test_load_or_build_rep_offsets_legacy_unescaped_with_known_loci(
    tmp_path: Path,
) -> None:
    cluster_stage1._REP_OFFSETS_CACHE.clear()
    reps_fa = tmp_path / "alleles.fasta"
    reps_fa.write_text(
        ">locA_1\nAAAA\n>locA_new_1\nAAAT\n>locA_2\nAAAG\n"
        ">locA_v2_new_1\nCCCC\n>locB_1\nGGGG\n",
        encoding="utf-8",
    )
    # Non-dict corrupt reps_offsets.json is ignored without AttributeError
    (tmp_path / "reps_offsets.json").write_text("[]", encoding="utf-8")

    # Without known_loci, interleaved legacy underscore rep_id hits non-contiguous guard
    assert load_or_build_rep_offsets(reps_fa) == {}
    # Passing known_loci resolves longest matching locus prefix cleanly
    offsets = load_or_build_rep_offsets(
        reps_fa,
        known_loci=["locA", "locA_v2", "locB"],
    )
    assert set(offsets) == {"locA", "locA_v2", "locB"}
    out = tmp_path / "sub.fasta"
    assert write_subset_representatives(reps_fa, offsets, ["locA", "locA_v2"], out) == 2
    assert out.read_text(encoding="utf-8") == (
        ">locA_1\nAAAA\n>locA_new_1\nAAAT\n>locA_2\nAAAG\n>locA_v2_new_1\nCCCC\n"
    )

    # Corrupt pre-fix reps_offsets.json with mis-split locus keys is also repaired
    reps_fa2 = tmp_path / "legacy_split" / "alleles.fasta"
    reps_fa2.parent.mkdir()
    reps_fa2.write_text(">locA_new_1\nAAAA\n>locA_2\nAAAT\n", encoding="utf-8")
    bad = load_or_build_rep_offsets(reps_fa2)
    assert "locA_new" in bad  # mis-split without known_loci
    repaired = load_or_build_rep_offsets(reps_fa2, known_loci=["locA"])
    assert repaired == {"locA": (0, len(">locA_new_1\nAAAA\n>locA_2\nAAAT\n"))}


def test_cluster_index_memo_key_non_dict_meta_and_atomic_rebuild(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    clear_scheme_load_memos()
    base = "A" * 100
    diff4 = "T" * 4 + "A" * 96  # 96% identical -> merges at 95%, splits at 99%
    tfa = tmp_path / "loc.tfa"
    tfa.write_text(f">loc_1\n{base}\n>loc_2\n{diff4}\n", encoding="utf-8")
    idx_dir = tmp_path / "clustered"
    log = logging.getLogger("test_wp_h_p1")

    idx95 = load_or_build_cluster_index_impl(
        allele_files={"loc": tfa},
        index_dir=idx_dir,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=log,
        identity_threshold=95.0,
    )
    assert idx95.representative_alleles == 1

    # Different identity_threshold must NOT hit memo for 95.0
    idx99 = load_or_build_cluster_index_impl(
        allele_files={"loc": tfa},
        index_dir=idx_dir,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=log,
        identity_threshold=99.0,
    )
    assert idx99.representative_alleles == 2

    # Missing alleles.fasta invalidates memo and triggers rebuild
    (idx_dir / "alleles.fasta").unlink()
    rebuilt_reps = load_or_build_cluster_index_impl(
        allele_files={"loc": tfa},
        index_dir=idx_dir,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=log,
        identity_threshold=99.0,
    )
    assert (idx_dir / "alleles.fasta").is_file()
    assert rebuilt_reps.representative_alleles == 2

    # Non-dict JSON in cluster_meta.json rebuilds cleanly without AttributeError
    for bad_json in ("[]", "123", '"oops"', "null"):
        clear_scheme_load_memos()
        (idx_dir / "cluster_meta.json").write_text(bad_json, encoding="utf-8")
        recovered = load_or_build_cluster_index_impl(
            allele_files={"loc": tfa},
            index_dir=idx_dir,
            force_reindex=False,
            allele_files_fingerprint_fn=allele_files_fingerprint_impl,
            logger=log,
            identity_threshold=95.0,
        )
        assert recovered.representative_alleles == 1
        assert isinstance(json.loads((idx_dir / "cluster_meta.json").read_text()), dict)

    # Failed force_reindex invalidates stale meta and cleans up temp file
    from gmlst.core import cluster_index as ci_mod

    def _boom(_path: Path) -> Any:
        raise OSError("simulated mid-build failure")

    monkeypatch.setattr(ci_mod, "iter_fasta_records", _boom)
    with pytest.raises(OSError, match="simulated mid-build failure"):
        load_or_build_cluster_index_impl(
            allele_files={"loc": tfa},
            index_dir=idx_dir,
            force_reindex=True,
            allele_files_fingerprint_fn=allele_files_fingerprint_impl,
            logger=log,
        )
    assert not (idx_dir / "cluster_meta.json").exists()
    assert list(idx_dir.glob(".alleles.fasta.*.tmp")) == []


def test_cluster_index_memo_thread_safe_under_concurrent_clears(tmp_path: Path) -> None:
    clear_scheme_load_memos()
    tfa = tmp_path / "loc.tfa"
    tfa.write_text(">loc_1\n" + "ACGT" * 25 + "\n", encoding="utf-8")
    idx_dir = tmp_path / "clustered"
    log = logging.getLogger("test_wp_h_p1")
    load_or_build_cluster_index_impl(
        allele_files={"loc": tfa},
        index_dir=idx_dir,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=log,
    )

    errors: list[BaseException] = []
    stop = threading.Event()

    def _clearer() -> None:
        while not stop.is_set():
            clear_scheme_load_memos()

    def _reader() -> None:
        try:
            for _ in range(40):
                res = load_or_build_cluster_index_impl(
                    allele_files={"loc": tfa},
                    index_dir=idx_dir,
                    force_reindex=False,
                    allele_files_fingerprint_fn=allele_files_fingerprint_impl,
                    logger=log,
                )
                assert res.total_alleles == 1
        except BaseException as exc:  # noqa: BLE001  # capture any thread failure
            errors.append(exc)

    clear_thread = threading.Thread(target=_clearer)
    readers = [threading.Thread(target=_reader) for _ in range(4)]
    clear_thread.start()
    for t in readers:
        t.start()
    for t in readers:
        t.join()
    stop.set()
    clear_thread.join()
    assert errors == []


# ---------------------------------------------------------------------------
# Task 5: Duplicate Stage-1 hits short-circuit without FASTA load / indels
# ---------------------------------------------------------------------------


def test_stage1_duplicate_full_hit_skips_fasta_load_and_indel_probes(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    allele = "ACGT" * 25  # 100 bp
    idx = ClusteredSchemeIndex(
        index_dir=tmp_path,
        locus_hashes={"loc": {xxhash.xxh3_128_digest(allele.encode()): ("1",)}},
        locus_lengths={"loc": (100, 96)},
        total_alleles=2,
        representative_alleles=2,
    )
    frag1 = AlleleMatch(
        locus="loc",
        allele_id="rep1",
        identity=100.0,
        coverage=1.0,
        strand="+",
        alignment_length=100,
        sequence=allele,
        query_contig="c1",
        query_contig_length=500,
        query_start=50,
        query_end=150,
        allele_length=100,
        allele_start=0,
        allele_end=100,
    )
    frag2 = AlleleMatch(
        locus="loc",
        allele_id="rep2",
        identity=98.0,
        coverage=1.0,
        strand="+",
        alignment_length=100,
        sequence=allele,
        query_contig="c1",
        query_contig_length=500,
        query_start=50,
        query_end=150,
        allele_length=100,
        allele_start=0,
        allele_end=100,
    )

    def _forbid_fasta_read(_path: Path) -> Any:
        raise AssertionError("duplicate exact Stage-1 hit must not load sample FASTA")

    monkeypatch.setattr(cluster_stage1, "iter_fasta_records", _forbid_fasta_read)
    aln = AlignmentResult(
        sample_id="s1",
        matches=[frag1, frag2],
        fragments=[frag1, frag2],
        failed_loci=[],
        backend="minimap2",
    )
    exact, stage2 = resolve_stage1_exact_matches(
        stage1_aln=aln,
        cluster_index=idx,
        sample_path=tmp_path / "missing.fna",
        loci=["loc"],
        backend="minimap2",
        scheme_type="cgmlst",
        count_same_copy=True,
    )
    assert stage2 == []
    assert list(exact) == ["loc"]
    assert exact["loc"].allele_id == "1"


def test_stage1_duplicate_projected_hit_skips_spurious_indel_probe(
    tmp_path: Path,
) -> None:
    flank = "G" * 50
    allele_100 = "A" * 50 + "C" * 50
    # Adjacent 96-bp prefix also registered in hash table as a separate allele
    allele_96 = allele_100[:96]
    genome = tmp_path / "g.fna"
    genome.write_text(f">c1\n{flank}{allele_100}{flank}\n", encoding="utf-8")

    idx = ClusteredSchemeIndex(
        index_dir=tmp_path,
        locus_hashes={
            "loc": {
                xxhash.xxh3_128_digest(allele_100.encode()): ("1",),
                xxhash.xxh3_128_digest(allele_96.encode()): ("2",),
            }
        },
        locus_lengths={"loc": (100, 96)},
        total_alleles=2,
        representative_alleles=2,
    )
    # Two clipped fragments from different reps projecting to the SAME [50, 150)
    frag1 = AlleleMatch(
        locus="loc",
        allele_id="rep1",
        identity=98.0,
        coverage=0.96,
        strand="+",
        alignment_length=96,
        query_contig="c1",
        query_contig_length=200,
        query_start=52,
        query_end=148,
        allele_length=100,
        allele_start=2,
        allele_end=98,
    )
    frag2 = AlleleMatch(
        locus="loc",
        allele_id="rep2",
        identity=97.0,
        coverage=0.96,
        strand="+",
        alignment_length=96,
        query_contig="c1",
        query_contig_length=200,
        query_start=52,
        query_end=148,
        allele_length=100,
        allele_start=2,
        allele_end=98,
    )
    aln = AlignmentResult(
        sample_id="g",
        matches=[frag1, frag2],
        fragments=[frag1, frag2],
        failed_loci=[],
        backend="minimap2",
    )
    extra: list[AlleleMatch] = []
    exact, stage2 = resolve_stage1_exact_matches(
        stage1_aln=aln,
        cluster_index=idx,
        sample_path=genome,
        loci=["loc"],
        backend="minimap2",
        scheme_type="cgmlst",
        extra_matches_out=extra,
        count_same_copy=True,
    )
    assert stage2 == []
    assert list(exact) == ["loc"]
    assert exact["loc"].allele_id == "1"
    assert extra == []


# ---------------------------------------------------------------------------
# Task 6: Stage-2a preserves min_dp_score=40 and promotes exact matches
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("cgmlst_mode", ["fast", "balanced"])
def test_stage2a_preserves_min_dp_score_and_promotes_exact_matches(
    tmp_path: Path,
    cgmlst_mode: str,
) -> None:
    clear_scheme_load_memos()
    flank = "G" * 100
    seq_exact = ("ACGT" * 50) + "A"  # 201 bp non-rep exact allele "42"
    seq_rep = "T" + seq_exact[1:]  # rep "1" differs by 1 SNP
    seq_novel = "C" * 201

    genome = tmp_path / "sample.fna"
    genome.write_text(f">c1\n{flank}{seq_exact}{flank}{seq_novel}{flank}\n")

    tfa_p = tmp_path / "locPromoted.tfa"
    tfa_p.write_text(f">locPromoted_1\n{seq_rep}\n>locPromoted_42\n{seq_exact}\n")
    tfa_n = tmp_path / "locNovel.tfa"
    tfa_n.write_text(f">locNovel_1\n{'A' * 201}\n")

    idx_dir = tmp_path / "clustered"
    cluster_index = load_or_build_cluster_index_impl(
        allele_files={"locPromoted": tfa_p, "locNovel": tfa_n},
        index_dir=idx_dir,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=logging.getLogger("test_wp_h_p1"),
    )

    stage2_get_aligner_kwargs: list[dict[str, Any]] = []
    stage2_calls: list[tuple[Path, list[str]]] = []

    class _Stage1Aligner:
        min_dp_score = 40
        fasta_emit_cigar = False
        fasta_speed_profile = "fast"

        def align(
            self,
            _sample: Path,
            _index: Path,
            _loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            # Stage 1 misses the exact coordinates on locPromoted (shifted hit)
            # and finds locNovel as a hit -> both go to Stage 2.
            h_p = AlleleMatch(
                locus="locPromoted",
                allele_id="1",
                identity=96.0,
                coverage=0.80,
                strand="+",
                alignment_length=160,
                query_contig="c1",
                query_contig_length=702,
                query_start=120,
                query_end=280,
                allele_length=201,
                allele_start=0,
                allele_end=160,
            )
            h_n = AlleleMatch(
                locus="locNovel",
                allele_id="1",
                identity=96.0,
                coverage=0.90,
                strand="+",
                alignment_length=180,
                query_contig="c1",
                query_contig_length=702,
                query_start=401,
                query_end=581,
                allele_length=201,
                allele_start=0,
                allele_end=180,
            )
            return AlignmentResult(
                sample_id="sample",
                matches=[h_p, h_n],
                fragments=[h_p, h_n],
                failed_loci=[],
                backend="minimap2",
                runtime_seconds=0.1,
            )

    class _Stage2Aligner:
        def __init__(self, **kwargs: Any) -> None:
            self.kwargs = kwargs

        def align(
            self,
            _sample: Path | tuple[Path, Path],
            index_path: Path,
            loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            stage2_calls.append((index_path, list(loci)))
            matches: list[AlleleMatch] = []
            fragments: list[AlleleMatch] = []
            if "locPromoted" in loci:
                # Stage-2a CIGAR/default profile lands accurately on seq_exact
                promoted_hit = AlleleMatch(
                    locus="locPromoted",
                    allele_id="1",
                    identity=99.5,
                    coverage=1.0,
                    strand="+",
                    alignment_length=201,
                    sequence=seq_exact,
                    query_contig="c1",
                    query_contig_length=702,
                    query_start=100,
                    query_end=301,
                    allele_length=201,
                    allele_start=0,
                    allele_end=201,
                )
                matches.append(promoted_hit)
                fragments.append(promoted_hit)
            if "locNovel" in loci:
                novel_hit = AlleleMatch(
                    locus="locNovel",
                    allele_id="1",
                    identity=96.0,
                    coverage=0.90,
                    strand="+",
                    alignment_length=180,
                    query_contig="c1",
                    query_contig_length=702,
                    query_start=401,
                    query_end=581,
                    allele_length=201,
                    allele_start=0,
                    allele_end=180,
                )
                matches.append(novel_hit)
                fragments.append(novel_hit)
            return AlignmentResult(
                sample_id="sample",
                matches=matches,
                fragments=fragments,
                failed_loci=[],
                backend="minimap2",
                runtime_seconds=0.1,
            )

    class _MainAligner:
        fasta_emit_cigar = True
        fasta_speed_profile = "default"
        min_dp_score = None

    def _fake_get_aligner(backend: str, **kwargs: Any) -> _Stage2Aligner:
        assert backend == "minimap2"
        stage2_get_aligner_kwargs.append(kwargs)
        return _Stage2Aligner(**kwargs)

    ctx = SimpleNamespace(
        core=SimpleNamespace(get_aligner=_fake_get_aligner),
        cluster_index=cluster_index,
        cluster_stage1_aligner=_Stage1Aligner(),
        scheme_type="cgmlst",
        cgmlst_mode=cgmlst_mode,
        count_same_copy=False,
        threads=2,
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
        min_join_overlap=10,
    )
    sample = SampleInput(sample_id="sample", path=genome, input_type="fasta")
    scheme = SimpleNamespace(
        loci=["locPromoted", "locNovel"],
        allele_files={"locPromoted": tfa_p, "locNovel": tfa_n},
    )

    exact, aln = run_clustered_alignment_phase_impl(
        ctx=ctx,
        sample=sample,
        scheme=scheme,
        aligner=_MainAligner(),
        backend="minimap2",
        sample_source=genome,
        write_merged_fasta_fn=lambda fastas, out: out.write_text(
            "".join(p.read_text() for p in fastas)
        ),
    )

    assert len(stage2_get_aligner_kwargs) == 1
    assert stage2_get_aligner_kwargs[0]["min_dp_score"] == 40
    assert stage2_get_aligner_kwargs[0]["fasta_emit_cigar"] is True
    assert stage2_get_aligner_kwargs[0]["fasta_speed_profile"] == "default"

    # locPromoted was promoted to exact allele "42" and stripped from Stage-2 aln
    assert list(exact) == ["locPromoted"]
    assert exact["locPromoted"].allele_id == "42"
    assert exact["locPromoted"].identity == 100.0
    assert [m.locus for m in aln.matches] == ["locNovel"]

    if cgmlst_mode == "balanced":
        # Stage-2b selective rescue must only run for locNovel, NOT locPromoted
        assert len(stage2_calls) == 2
        assert stage2_calls[1][1] == ["locNovel"]
    else:
        assert len(stage2_calls) == 1


# ---------------------------------------------------------------------------
# Task 7: chunked_align calls aligner.index for nucmer / kma FASTA backends
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("backend", "expect_index_called"),
    [
        ("minimap2", False),
        ("blastn", False),
        ("nucmer", True),
        ("kma", True),
        ("custom_backend", True),
    ],
)
def test_chunked_align_calls_index_for_non_minimap2_blastn_fasta(
    tmp_path: Path,
    backend: str,
    expect_index_called: bool,
) -> None:
    tfa = tmp_path / "loc1.tfa"
    tfa.write_text(">loc1_1\n" + "ACGT" * 20 + "\n", encoding="utf-8")
    sample = tmp_path / "sample.fna"
    sample.write_text(">c1\n" + "ACGT" * 20 + "\n", encoding="utf-8")

    events: dict[str, Any] = {
        "index_called": False,
        "merge_called": False,
        "align_index_path": None,
    }

    class _Aligner:
        def index(self, _fastas: list[Path], idx_dir: Path) -> Path:
            events["index_called"] = True
            return idx_dir / ("alleles.fasta" if backend == "nucmer" else "kma_db")

        def align(
            self,
            _src: Path | tuple[Path, Path],
            idx_path: Path,
            _loci: list[str],
            _input_type: str,
        ) -> AlignmentResult:
            events["align_index_path"] = idx_path
            return AlignmentResult(
                sample_id="sample",
                matches=[],
                failed_loci=[],
                backend=backend,
                runtime_seconds=0.05,
            )

    def _merge(fastas: list[Path], out: Path) -> None:
        events["merge_called"] = True
        out.write_text("".join(p.read_text() for p in fastas), encoding="utf-8")

    align_targeted_fastas_chunked(
        aligner=_Aligner(),
        backend=backend,
        sample_source=sample,
        sample_id="sample",
        sample_input_type="fasta",
        loci=["loc1"],
        targeted_fastas=[tfa],
        locus_fastas=[("loc1", tfa)],
        temp_prefix="wp_h_chunk_",
        write_merged_fasta_fn=_merge,
        merge_fasta_for_fasta=True,
        force_build_index=False,
    )

    assert events["index_called"] is expect_index_called
    assert events["merge_called"] is (not expect_index_called)
    if backend == "nucmer":
        assert events["align_index_path"].name == "alleles.fasta"
    elif backend == "kma":
        assert events["align_index_path"].name == "kma_db"


# ---------------------------------------------------------------------------
# Task 8: MmapLocusHashTable lifetime & V2 header/bounds validation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("threshold", [0, 10**9])
def test_mmap_locus_table_survives_store_gc_and_errors_after_close(
    tmp_path: Path,
    threshold: int,
) -> None:
    d1 = xxhash.xxh3_128_digest(b"AAAA")
    d2 = xxhash.xxh3_128_digest(b"CCCC")
    v2_path = tmp_path / "exact_hashes.bin"
    write_exact_hashes_v2(
        v2_path,
        {"locA": {d1: ("7",), d2: ("new_1", "new_2")}},
        {"locA": (4,)},
        3,
        1,
    )

    # Retaining table after parent store is GC'd keeps mmap alive
    store, _, _, _ = open_exact_hashes_v2(v2_path, mmap_threshold_bytes=threshold)
    table = store["locA"]
    del store
    gc.collect()
    assert table.get(d1) == ("7",)
    assert table[d2] == ("new_1", "new_2")
    assert d1 in table
    assert set(table) == {d1, d2}

    # Explicit store.close() closes deterministically and surfaces clear ValueError
    store2, _, _, _ = open_exact_hashes_v2(v2_path, mmap_threshold_bytes=threshold)
    table2 = store2["locA"]
    store2.close()
    assert store2.closed is True
    store2.close()  # idempotent

    with pytest.raises(ValueError, match="closed"):
        table2.get(d1)
    with pytest.raises(ValueError, match="closed"):
        _ = table2[d1]
    with pytest.raises(ValueError, match="closed"):
        _ = d1 in table2
    with pytest.raises(ValueError, match="closed"):
        _ = list(table2)
    with pytest.raises(ValueError, match="closed"):
        store2.get("locA")
    with pytest.raises(ValueError, match="closed"):
        _ = store2["locA"]


@pytest.mark.parametrize("threshold", [0, 10**9])
def test_open_exact_hashes_v2_rejects_corrupt_header_and_bounds(
    tmp_path: Path,
    threshold: int,
) -> None:
    header_size = len(_BINARY_MAGIC_V2) + _HEADER_V2_STRUCT.size

    def _check_reject(name: str, payload: bytes) -> None:
        p = tmp_path / f"{name}_{threshold}.bin"
        p.write_bytes(payload)
        with pytest.raises(ValueError):
            open_exact_hashes_v2(p, mmap_threshold_bytes=threshold)

    # 1. Truncated header
    _check_reject("short", _BINARY_MAGIC_V2 + b"\x00" * 4)

    # 2. pool_offset < header_size (points into header)
    _check_reject(
        "pool_in_header",
        _BINARY_MAGIC_V2 + _HEADER_V2_STRUCT.pack(0, 0, 0, header_size, 0),
    )

    # 3. toc_offset < pool_offset
    _check_reject(
        "toc_before_pool",
        _BINARY_MAGIC_V2
        + _HEADER_V2_STRUCT.pack(0, 0, 0, header_size, header_size + 4)
        + b"\x00" * 8,
    )

    # 4. toc_offset > len(buf)
    _check_reject(
        "toc_past_eof",
        _BINARY_MAGIC_V2
        + _HEADER_V2_STRUCT.pack(0, 0, 0, header_size + 99, header_size),
    )

    # 5. entries_offset < header_size when num_digests > 0
    toc_overlap_header = (
        _U16_STRUCT.pack(4)
        + b"locA"
        + _U16_STRUCT.pack(0)
        + _LOCUS_META_STRUCT.pack(0, 1)
    )
    _check_reject(
        "entries_in_header",
        _BINARY_MAGIC_V2
        + _HEADER_V2_STRUCT.pack(1, 1, 1, header_size, header_size)
        + toc_overlap_header,
    )

    # 6. Truncated TOC locus name exceeding buf length
    toc_truncated = _U16_STRUCT.pack(50) + b"short"
    _check_reject(
        "toc_truncated_name",
        _BINARY_MAGIC_V2
        + _HEADER_V2_STRUCT.pack(0, 0, 1, header_size, header_size)
        + toc_truncated,
    )

    # 7. Truncated TOC lengths array
    toc_truncated_lens = _U16_STRUCT.pack(4) + b"locA" + _U16_STRUCT.pack(10)
    _check_reject(
        "toc_truncated_lens",
        _BINARY_MAGIC_V2
        + _HEADER_V2_STRUCT.pack(0, 0, 1, header_size, header_size)
        + toc_truncated_lens,
    )

    # 8. Locus entry span exceeding pool_offset
    toc_past_pool = (
        _U16_STRUCT.pack(4)
        + b"locA"
        + _U16_STRUCT.pack(0)
        + _LOCUS_META_STRUCT.pack(header_size, 1)
    )
    _check_reject(
        "entries_past_pool",
        _BINARY_MAGIC_V2
        + _HEADER_V2_STRUCT.pack(1, 1, 1, header_size, header_size)
        + toc_past_pool,
    )

    # 9. String pool pointer into TOC raises ValueError on decode
    digest = xxhash.xxh3_128_digest(b"TEST")
    rec = digest + _U32_STRUCT.pack(_POOL_BIT | 0)
    pool_off = header_size + len(rec)
    toc_off = pool_off  # empty pool; pool_pos points at TOC
    toc = (
        _U16_STRUCT.pack(4)
        + b"locA"
        + _U16_STRUCT.pack(0)
        + _LOCUS_META_STRUCT.pack(header_size, 1)
    )
    bad_pool_path = tmp_path / f"bad_pool_{threshold}.bin"
    bad_pool_path.write_bytes(
        _BINARY_MAGIC_V2
        + _HEADER_V2_STRUCT.pack(1, 1, 1, toc_off, pool_off)
        + rec
        + toc
    )
    store, _, _, _ = open_exact_hashes_v2(bad_pool_path, mmap_threshold_bytes=threshold)
    try:
        with pytest.raises(ValueError, match="pool"):
            store["locA"].get(digest)
    finally:
        store.close()
