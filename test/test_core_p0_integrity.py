"""Regression tests for WP-D P0 core pipeline data-integrity fixes."""

from __future__ import annotations

import gc
import json
import logging
import threading
import weakref
from pathlib import Path
from typing import Any

import pytest

import gmlst.core as core
from conftest import DummyAligner, DummyCache, DummyScheme
from gmlst.core import cluster_stage0, exact_hash
from gmlst.core.cluster_index import ClusteredSchemeIndex
from gmlst.core.pipeline_setup import _resolve_cds_setup, _setup_typing_config
from gmlst.core.types import TypingContext
from gmlst.readers.sample import SampleInput
from gmlst.scheme_load_cache import clear_scheme_load_memos


def _call_setup(
    tmp_path: Path,
    sample_paths: list[Path | SampleInput],
    *,
    backend: str = "minimap2",
    scheme_type: str = "cgmlst",
    cgmlst_mode: str = "ultrafast",
    force_reindex: bool = False,
    prefilter_enabled: bool = True,
    cds_coordinates_out: Path | None = None,
    write_cds_coordinates: bool = True,
) -> tuple[TypingContext, list[SampleInput]]:
    return _setup_typing_config(
        core,
        sample_paths=sample_paths,
        scheme_name="dummy",
        backend=backend,
        provider="pubmlst",
        scheme_type=scheme_type,
        cgmlst_mode=cgmlst_mode,
        cache_root=tmp_path,
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
        force_reindex=force_reindex,
        threads=1,
        count_same_copy=False,
        prefilter_enabled=prefilter_enabled,
        prefilter_k=31,
        prefilter_top_n=20,
        prefilter_min_loci_fraction=0.3,
        cds_coordinates_out=cds_coordinates_out,
        call_policy="default",
        chew_cds_gate=False,
        write_cds_coordinates=write_cds_coordinates,
    )


def _patch_basic_core(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    allele_files: dict[str, Path],
) -> None:
    scheme = DummyScheme(
        name="dummy", loci=list(allele_files), allele_files=allele_files
    )
    index_dir = tmp_path / "idx"
    monkeypatch.setattr(
        core,
        "DatabaseCache",
        lambda _root: DummyCache(scheme=scheme, index_dir=index_dir),
    )
    monkeypatch.setattr(core, "get_aligner", lambda *_a, **_k: DummyAligner())
    monkeypatch.setattr(
        core, "_resolve_cgmlst_cds_training_file", lambda **_kwargs: None
    )


def test_empty_sample_list_warmup_builds_full_index_without_prefilter(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    locus_a = tmp_path / "a.tfa"
    locus_a.write_text(">a_1\nATGGCC\n")
    _patch_basic_core(monkeypatch, tmp_path, {"a": locus_a})
    monkeypatch.setenv("GMLST_CGMLST_CLUSTER_INDEX", "off")
    monkeypatch.setenv("GMLST_CGMLST_MINIMAP2_HASH_PREFILTER", "1")
    monkeypatch.setenv("GMLST_CGMLST_EXACT_HASH_PREFILTER", "1")

    full_index_calls: list[bool] = []
    monkeypatch.setattr(
        core,
        "_ensure_full_index",
        lambda **kwargs: (
            full_index_calls.append(bool(kwargs["force_reindex"]))
            or kwargs["index_dir"]
        ),
    )

    def _forbidden(*_args: Any, **_kwargs: Any) -> Any:
        raise AssertionError("empty warmup must not load prefilter/exact-hash state")

    monkeypatch.setattr(core, "_load_scheme_allele_sequences", _forbidden)
    monkeypatch.setattr(core, "_load_or_build_exact_hash_indexes", _forbidden)
    monkeypatch.setattr(
        core, "_load_or_build_minimap2_representative_index", _forbidden
    )

    ctx, samples = _call_setup(tmp_path, [], force_reindex=True)
    assert samples == []
    assert full_index_calls == [True]
    assert ctx.use_prefilter is False
    assert ctx.use_minimap2_hash_prefilter is False
    assert ctx.use_exact_hash_prefilter is False
    assert ctx.minimap2_representative_main_alignment is False


@pytest.mark.parametrize(
    ("mode", "prefilter_enabled", "expected"),
    [
        ("no_prefilter", False, False),
        ("mixed_batch", True, False),
        ("single_fasta", True, True),
    ],
)
def test_minimap2_hash_prefilter_and_rep_main_follow_use_prefilter(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    mode: str,
    prefilter_enabled: bool,
    expected: bool,
) -> None:
    locus_a = tmp_path / "a.tfa"
    locus_a.write_text(">a_1\nATGGCC\n")
    _patch_basic_core(monkeypatch, tmp_path, {"a": locus_a})
    monkeypatch.setenv("GMLST_CGMLST_CLUSTER_INDEX", "off")
    monkeypatch.setenv("GMLST_CGMLST_MINIMAP2_HASH_PREFILTER", "1")
    monkeypatch.setenv("GMLST_CGMLST_EXACT_HASH_PREFILTER", "0")
    monkeypatch.setattr(
        core, "_ensure_full_index", lambda **kwargs: kwargs["index_dir"]
    )
    monkeypatch.setattr(
        core,
        "_load_or_build_minimap2_representative_index",
        lambda **kwargs: kwargs["index_dir"],
    )

    fa = SampleInput(sample_id="s1", path=tmp_path / "s1.fna", input_type="fasta")
    fq = SampleInput(sample_id="s2", path=tmp_path / "s2.fastq", input_type="fastq")
    inputs: list[Path | SampleInput] = [fa, fq] if mode == "mixed_batch" else [fa]

    ctx, _ = _call_setup(
        tmp_path,
        inputs,
        cgmlst_mode="ultrafast",
        prefilter_enabled=prefilter_enabled,
    )
    assert ctx.use_prefilter is expected
    assert ctx.use_minimap2_hash_prefilter is expected
    assert ctx.minimap2_representative_main_alignment is expected


def test_capped_allele_cache_does_not_poison_exact_hash_disk_cache(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    clear_scheme_load_memos()
    locus_a = tmp_path / "a.tfa"
    # Reverse ID order verifies representatives are not taken from the capped slice.
    locus_a.write_text(">a_2\nATGAAA\n>a_1\nATGGCC\n")
    _patch_basic_core(monkeypatch, tmp_path, {"a": locus_a})
    monkeypatch.setenv("GMLST_CGMLST_CLUSTER_INDEX", "off")
    monkeypatch.setenv("GMLST_CGMLST_EXACT_HASH_PREFILTER", "1")
    monkeypatch.setenv("GMLST_CGMLST_MINIMAP2_HASH_PREFILTER", "0")
    monkeypatch.setattr(
        core, "_ensure_full_index", lambda **kwargs: kwargs["index_dir"]
    )
    fa = SampleInput(sample_id="s1", path=tmp_path / "s1.fna", input_type="fasta")

    monkeypatch.setenv("GMLST_CGMLST_CANDIDATE_MAX_ALLELES", "1")
    capped_ctx, _ = _call_setup(tmp_path, [fa], prefilter_enabled=False)

    precomputed = tmp_path / "pre_computed"
    assert not (precomputed / "dna_hash_index.json").exists()
    assert not (precomputed / "exact_hash_meta.json").exists()
    assert capped_ctx.exact_hash_index == {
        exact_hash.hash_cds_impl("ATGAAA"): [("a", "2")]
    }
    assert capped_ctx.minimap2_prefilter_representatives == {("a", "1"): "ATGGCC"}

    monkeypatch.setenv("GMLST_CGMLST_CANDIDATE_MAX_ALLELES", "0")
    full_ctx, _ = _call_setup(tmp_path, [fa], prefilter_enabled=False)
    assert full_ctx.exact_hash_index == {
        exact_hash.hash_cds_impl("ATGAAA"): [("a", "2")],
        exact_hash.hash_cds_impl("ATGGCC"): [("a", "1")],
    }
    persisted = json.loads((precomputed / "dna_hash_index.json").read_text())
    assert set(persisted) == {
        exact_hash.hash_cds_impl("ATGAAA"),
        exact_hash.hash_cds_impl("ATGGCC"),
    }


def test_exact_hash_impl_guards_persistence_and_degrades_on_oserror(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    clear_scheme_load_memos()
    test_logger = logging.getLogger("test_core_p0_integrity")
    locus_a = tmp_path / "a.tfa"
    locus_a.write_text(">a_1\nATGGCC\n>a_2\nATGAAA\n")
    allele_files = {"a": locus_a}
    full_seqs = {"a": {"1": "ATGGCC", "2": "ATGAAA"}}
    capped_seqs = {"a": {"1": "ATGGCC"}}

    def _run(
        seqs: dict[str, dict[str, str]],
        *,
        files: dict[str, Path] = allele_files,
        persist: bool = True,
        max_per_locus: int = 0,
        dir_fn: Any = exact_hash.scheme_precomputed_dir_impl,
    ) -> dict[str, list[tuple[str, str]]]:
        return exact_hash.load_or_build_exact_hash_indexes_impl(
            allele_files=files,
            allele_sequences=seqs,
            scheme_precomputed_dir_fn=dir_fn,
            allele_files_fingerprint_fn=exact_hash.allele_files_fingerprint_impl,
            build_allele_hash_index_fn=exact_hash.build_allele_hash_index_impl,
            logger=test_logger,
            persist=persist,
            max_per_locus=max_per_locus,
        )

    assert _run({}, files={}) == {}
    assert _run(capped_seqs, persist=False) == {
        exact_hash.hash_cds_impl("ATGGCC"): [("a", "1")]
    }
    assert _run(capped_seqs, max_per_locus=1) == {
        exact_hash.hash_cds_impl("ATGGCC"): [("a", "1")]
    }
    precomputed = tmp_path / "pre_computed"
    assert not precomputed.exists()

    # Read-only parent preventing pre_computed creation degrades to in-memory.
    def _deny_dir(_files: dict[str, Path]) -> Path:
        raise PermissionError("read-only scheme dir")

    assert _run(full_seqs, dir_fn=_deny_dir) == {
        exact_hash.hash_cds_impl("ATGGCC"): [("a", "1")],
        exact_hash.hash_cds_impl("ATGAAA"): [("a", "2")],
    }

    # Read-only write failure degrades to in-memory without memoizing partial disk.
    def _deny_write(_path: Path, _content: str) -> None:
        raise PermissionError("read-only cache file")

    monkeypatch.setattr(exact_hash, "atomic_write_text", _deny_write)
    assert _run(full_seqs) == {
        exact_hash.hash_cds_impl("ATGGCC"): [("a", "1")],
        exact_hash.hash_cds_impl("ATGAAA"): [("a", "2")],
    }
    assert not (precomputed / "dna_hash_index.json").exists()

    # Sample CDS cache also degrades cleanly on read-only write and non-dict JSON.
    sample = tmp_path / "sample.fna"
    sample.write_text(">c1\nATGGCC\n")
    records, seqs = exact_hash.load_or_build_sample_cds_data_impl(
        sample,
        cache_root=tmp_path / "ro_cache",
        cds_prediction_mode="single",
        cds_training_file=None,
        cds_closed_ends=False,
        predict_cds_sequences_fn=lambda *_a, **_k: ["ATGGCC"],
        hash_cds_fn=exact_hash.hash_cds_impl,
        sample_cds_cache_config_fn=exact_hash.sample_cds_cache_config_impl,
        logger=test_logger,
    )
    assert records == [exact_hash.hash_cds_impl("ATGGCC")]
    assert seqs == ["ATGGCC"]

    # Non-dict JSON in precomputed cache triggers atomic rebuild instead of crashing.
    from gmlst.database.atomic import atomic_write_text as real_atomic_write

    monkeypatch.setattr(exact_hash, "atomic_write_text", real_atomic_write)
    precomputed.mkdir(exist_ok=True)
    (precomputed / "exact_hash_meta.json").write_text("[]")
    (precomputed / "dna_hash_index.json").write_text("[]")
    rebuilt = _run(full_seqs)
    assert set(rebuilt) == {
        exact_hash.hash_cds_impl("ATGGCC"),
        exact_hash.hash_cds_impl("ATGAAA"),
    }


def test_exact_hash_index_memo_thread_safe_under_concurrent_clears(
    tmp_path: Path,
) -> None:
    clear_scheme_load_memos()
    test_logger = logging.getLogger("test_core_p0_integrity")
    locus_a = tmp_path / "a.tfa"
    locus_a.write_text(">a_1\nATGGCC\n")
    allele_files = {"a": locus_a}
    allele_seqs = {"a": {"1": "ATGGCC"}}
    expected = {exact_hash.hash_cds_impl("ATGGCC"): [("a", "1")]}

    # Warm disk files before exercising memo reads and clears concurrently.
    exact_hash.load_or_build_exact_hash_indexes_impl(
        allele_files=allele_files,
        allele_sequences=allele_seqs,
        scheme_precomputed_dir_fn=exact_hash.scheme_precomputed_dir_impl,
        allele_files_fingerprint_fn=exact_hash.allele_files_fingerprint_impl,
        build_allele_hash_index_fn=exact_hash.build_allele_hash_index_impl,
        logger=test_logger,
    )

    errors: list[BaseException] = []
    barrier = threading.Barrier(5)

    def _reader() -> None:
        try:
            barrier.wait()
            for _ in range(80):
                result = exact_hash.load_or_build_exact_hash_indexes_impl(
                    allele_files=allele_files,
                    allele_sequences=allele_seqs,
                    scheme_precomputed_dir_fn=exact_hash.scheme_precomputed_dir_impl,
                    allele_files_fingerprint_fn=exact_hash.allele_files_fingerprint_impl,
                    build_allele_hash_index_fn=exact_hash.build_allele_hash_index_impl,
                    logger=test_logger,
                )
                assert result == expected
        except BaseException as exc:  # pragma: no cover - captured for assertion
            errors.append(exc)

    def _clearer() -> None:
        try:
            barrier.wait()
            for _ in range(80):
                clear_scheme_load_memos()
        except BaseException as exc:  # pragma: no cover - captured for assertion
            errors.append(exc)

    threads = [threading.Thread(target=_reader) for _ in range(4)] + [
        threading.Thread(target=_clearer)
    ]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert errors == []


def test_resolve_cds_setup_excludes_fastq_and_respects_write_flag(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    locus_a = tmp_path / "a.tfa"
    locus_a.write_text(">a_1\nATGGCC\n")
    _patch_basic_core(monkeypatch, tmp_path, {"a": locus_a})
    scheme = DummyScheme(name="dummy", loci=["a"], allele_files={"a": locus_a})
    fq = SampleInput(sample_id="fq", path=tmp_path / "r1.fastq", input_type="fastq")
    fa = SampleInput(sample_id="fa", path=tmp_path / "s1.fna", input_type="fasta")
    out_tsv = tmp_path / "cds.tsv"

    train_calls: list[list[Path]] = []
    write_calls: list[tuple[list[SampleInput], Path]] = []
    monkeypatch.setattr(
        core,
        "_resolve_cgmlst_cds_training_file",
        lambda **kwargs: (
            train_calls.append(list(kwargs["sample_paths"])) or (tmp_path / "m.trn")
        ),
    )
    monkeypatch.setattr(
        core,
        "_write_cds_coordinates",
        lambda **kwargs: write_calls.append(
            (list(kwargs["samples"]), kwargs["output_path"])
        ),
    )

    _, trn, _, _ = _resolve_cds_setup(
        core,
        scheme=scheme,
        samples=[fq, fa],
        scheme_type="cgmlst",
        normalized_policy="default",
        chew_cds_gate=False,
        chew_exact_mode=False,
        all_single_fasta=False,
        use_exact_hash_prefilter=False,
        use_cluster_index=False,
        cluster_index=None,
        cgmlst_mode="fast",
        cds_coordinates_out=out_tsv,
    )
    assert trn == tmp_path / "m.trn"
    assert train_calls == [[fa.path]]
    assert write_calls == [([fa], out_tsv)]

    train_calls.clear()
    _, fq_trn, _, _ = _resolve_cds_setup(
        core,
        scheme=scheme,
        samples=[fq],
        scheme_type="cgmlst",
        normalized_policy="default",
        chew_cds_gate=False,
        chew_exact_mode=False,
        all_single_fasta=False,
        use_exact_hash_prefilter=False,
        use_cluster_index=False,
        cluster_index=None,
        cgmlst_mode="fast",
        cds_coordinates_out=out_tsv,
    )
    assert fq_trn is None
    assert train_calls == []

    # Worker setup with write_cds_coordinates=False ignores env var and explicit path.
    out_tsv.write_text("parent-sentinel\n")
    monkeypatch.setenv("GMLST_CGMLST_CDS_COORDINATES_OUT", str(out_tsv))
    monkeypatch.setenv("GMLST_CGMLST_CLUSTER_INDEX", "off")
    monkeypatch.setattr(
        core, "_ensure_full_index", lambda **kwargs: kwargs["index_dir"]
    )
    write_calls.clear()
    _call_setup(
        tmp_path,
        [fa],
        prefilter_enabled=False,
        cds_coordinates_out=out_tsv,
        write_cds_coordinates=False,
    )
    assert write_calls == []
    assert out_tsv.read_text() == "parent-sentinel\n"


def test_length_to_loci_cache_evicts_on_gc_and_rejects_stale_id(
    tmp_path: Path,
) -> None:
    clear_scheme_load_memos()
    idx1 = ClusteredSchemeIndex(
        index_dir=tmp_path,
        locus_hashes={},
        locus_lengths={"locOld": (100,)},
        total_alleles=1,
        representative_alleles=1,
    )
    first = cluster_stage0.length_to_loci(idx1)
    assert first == {100: ("locOld",)}
    assert cluster_stage0.length_to_loci(idx1) is first

    old_id = id(idx1)
    del idx1
    gc.collect()
    assert old_id not in cluster_stage0._LENGTH_TO_LOCI_CACHE

    # Deterministically simulate an address-reuse race where a dead weakref still
    # sits under id(idx2) before its eviction callback runs.
    victim = ClusteredSchemeIndex(tmp_path, {}, {"stale": (1,)}, 0, 0)
    dead_ref = weakref.ref(victim)
    del victim
    gc.collect()
    assert dead_ref() is None

    idx2 = ClusteredSchemeIndex(tmp_path, {}, {"locNew": (200,)}, 1, 1)
    cluster_stage0._LENGTH_TO_LOCI_CACHE[id(idx2)] = (dead_ref, {100: ("locOld",)})
    assert cluster_stage0.length_to_loci(idx2) == {200: ("locNew",)}

    clear_scheme_load_memos()
    assert id(idx2) not in cluster_stage0._LENGTH_TO_LOCI_CACHE


def test_gseek_bound_executor_evicts_on_gc_and_reads_live_env(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from gseek.execution import ToolProbe, ToolResolver

    from gmlst import _gseek_adapters as ga

    probe_paths = [Path("/opt/v1/minimap2"), Path("/opt/v2/minimap2")]
    probe_calls = 0

    class _Adapter:
        def probe(self, _resolver: ToolResolver, **_kwargs: Any) -> Any:
            nonlocal probe_calls
            chosen = probe_paths[probe_calls]
            probe_calls += 1

            class _Result:
                tools = (ToolProbe(name="minimap2", path=chosen, version="2.26"),)

            return _Result()

    adapter = _Adapter()
    resolver1 = ToolResolver()
    exec1 = ga.bound_executor(adapter, resolver1)  # type: ignore[arg-type]  # test stub
    assert exec1.tool_paths["minimap2"] == Path("/opt/v1/minimap2")
    assert resolver1 in ga._BOUND_EXECUTORS

    del resolver1
    gc.collect()
    resolver2 = ToolResolver()
    exec2 = ga.bound_executor(adapter, resolver2)  # type: ignore[arg-type]  # test stub
    assert probe_calls == 2
    assert exec2 is not exec1
    assert exec2.tool_paths["minimap2"] == Path("/opt/v2/minimap2")

    shared = ga.shared_executor()
    monkeypatch.setenv("GMLST_WP_D_ENV_TEST", "alpha")
    assert shared.base_env["GMLST_WP_D_ENV_TEST"] == "alpha"
    assert exec2.base_env["GMLST_WP_D_ENV_TEST"] == "alpha"
    monkeypatch.setenv("GMLST_WP_D_ENV_TEST", "beta")
    assert shared.base_env["GMLST_WP_D_ENV_TEST"] == "beta"
    assert exec2.base_env["GMLST_WP_D_ENV_TEST"] == "beta"

    tr1 = ga.tool_resolver()
    assert ga.tool_resolver() is tr1
    monkeypatch.setenv("GSEEK_MINIMAP2", "/opt/live/minimap2")
    tr2 = ga.tool_resolver()
    assert tr2 is not tr1
    assert tr2.env["GSEEK_MINIMAP2"] == "/opt/live/minimap2"
