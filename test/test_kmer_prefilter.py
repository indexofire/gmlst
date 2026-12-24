from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

import gmlst.core.pipeline_prefilter as pipeline_prefilter
from gmlst.core.types import CgmlstModeOverrides, TypingContext
from gmlst.kmer_prefilter import build_kmer_index, prefilter_assembly_candidates
from gmlst.readers.sample import SampleInput
from gmlst.scheme_load_cache import clear_scheme_load_memos


def test_prefilter_prioritizes_exact_allele() -> None:
    allele_sequences = {
        ("locusA", "1"): "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA",
        ("locusA", "2"): "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCAA",
        ("locusB", "1"): "CCCCGGGGAAAATTTTCCCCGGGGAAAATTTTCCCC",
    }
    assembly_sequences = [
        "TTTTATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTATTTT",
        "GGGGCCCCGGGGAAAATTTTCCCCGGGGAAAATTTTCCCCAAAA",
    ]

    candidates = prefilter_assembly_candidates(
        allele_sequences=allele_sequences,
        assembly_sequences=assembly_sequences,
        k=21,
        top_n=2,
    )

    assert candidates["locusA"][0][0] == "1"
    assert candidates["locusB"][0][0] == "1"


def test_prefilter_honors_top_n_limit() -> None:
    allele_sequences = {
        ("locusA", "1"): "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA",
        ("locusA", "2"): "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCAA",
        ("locusA", "3"): "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCCC",
    }
    assembly_sequences = ["ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA"]

    candidates = prefilter_assembly_candidates(
        allele_sequences=allele_sequences,
        assembly_sequences=assembly_sequences,
        k=21,
        top_n=1,
    )

    assert len(candidates["locusA"]) == 1


def test_prefilter_excludes_unmatched_zero_score_alleles() -> None:
    allele_sequences = {
        ("locusA", "1"): "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA",
        ("locusA", "2"): "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
    }
    assembly_sequences = ["ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA"]

    candidates = prefilter_assembly_candidates(
        allele_sequences=allele_sequences,
        assembly_sequences=assembly_sequences,
        k=21,
        top_n=2,
    )

    assert "locusA" in candidates
    ranked = candidates["locusA"]
    assert ranked
    assert all(score > 0.0 for _, score in ranked)
    assert [allele_id for allele_id, _ in ranked] == ["1"]


def test_prefilter_does_not_emit_candidates_without_matches() -> None:
    allele_sequences = {
        ("locusA", "1"): "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA",
        ("locusB", "1"): "CCCCGGGGAAAATTTTCCCCGGGGAAAATTTTCCCC",
    }
    assembly_sequences = ["ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA"]

    candidates = prefilter_assembly_candidates(
        allele_sequences=allele_sequences,
        assembly_sequences=assembly_sequences,
        k=21,
        top_n=2,
    )

    assert "locusA" in candidates
    assert "locusB" not in candidates


def test_prefilter_supports_stride_sampling() -> None:
    allele_sequences = {
        ("locusA", "1"): "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA",
        ("locusA", "2"): "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCAA",
    }
    assembly_sequences = ["ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA"]

    candidates = prefilter_assembly_candidates(
        allele_sequences=allele_sequences,
        assembly_sequences=assembly_sequences,
        k=21,
        top_n=2,
        stride=4,
    )

    assert "locusA" in candidates
    assert candidates["locusA"][0][0] == "1"


def test_prefilter_rejects_non_positive_stride() -> None:
    allele_sequences = {("locusA", "1"): "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA"}
    assembly_sequences = ["ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA"]

    try:
        prefilter_assembly_candidates(
            allele_sequences=allele_sequences,
            assembly_sequences=assembly_sequences,
            k=21,
            top_n=1,
            stride=0,
        )
    except ValueError as exc:
        assert "stride" in str(exc)
    else:
        raise AssertionError("expected ValueError for non-positive stride")


def test_prebuilt_kmer_index_parity_with_and_without_allowed_loci() -> None:
    shared_prefix = "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA"
    allele_sequences = {
        ("locusA", "1"): shared_prefix + "AAAAATTTTT",
        ("locusA", "2"): shared_prefix + "CCCCCGGGGG",
        ("locusB", "1"): shared_prefix + "TTTTTAAAAA",
        ("locusC", "1"): "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG",
    }
    assembly_sequences = [
        "TTT" + shared_prefix + "AAAAATTTTTCCC",
        "AAA" + shared_prefix + "TTTTTAAAAAGGG",
    ]

    for stride in (1, 3):
        expected_all = prefilter_assembly_candidates(
            allele_sequences=allele_sequences,
            assembly_sequences=assembly_sequences,
            k=21,
            top_n=2,
            stride=stride,
        )
        prebuilt = build_kmer_index(allele_sequences, k=21, stride=stride)
        actual_all = prefilter_assembly_candidates(
            assembly_sequences=assembly_sequences,
            k=21,
            top_n=2,
            stride=stride,
            prebuilt_index=prebuilt,
        )
        assert actual_all == expected_all

        allowed = {"locusA", "locusC"}
        subset_alleles = {
            key: seq for key, seq in allele_sequences.items() if key[0] in allowed
        }
        expected_subset = prefilter_assembly_candidates(
            allele_sequences=subset_alleles,
            assembly_sequences=assembly_sequences,
            k=21,
            top_n=2,
            stride=stride,
        )
        actual_subset = prefilter_assembly_candidates(
            assembly_sequences=assembly_sequences,
            k=21,
            top_n=2,
            stride=stride,
            prebuilt_index=prebuilt,
            allowed_loci=allowed,
        )
        assert actual_subset == expected_subset
        assert set(actual_subset) == {"locusA"}

    assert (
        prefilter_assembly_candidates(
            assembly_sequences=assembly_sequences,
            k=21,
            top_n=2,
            prebuilt_index=build_kmer_index(allele_sequences, k=21),
            allowed_loci=set(),
        )
        == {}
    )


def test_pipeline_prefilter_reuses_prebuilt_index_and_supports_legacy_mocks(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    clear_scheme_load_memos()
    sample1 = tmp_path / "s1.fna"
    sample2 = tmp_path / "s2.fna"
    seq_a = "ATGCGTACGTTAGCTAGCTAATGCGTACGTTAGCTA"
    seq_b = "CCCCGGGGAAAATTTTCCCCGGGGAAAATTTTCCCC"
    sample1.write_text(f">c1\n{seq_a}\n", encoding="utf-8")
    sample2.write_text(f">c1\n{seq_b}\n", encoding="utf-8")

    a_tfa = tmp_path / "a.tfa"
    b_tfa = tmp_path / "b.tfa"
    a_tfa.write_text(f">a_1\n{seq_a}\n>a_2\n{'T' * 36}\n", encoding="utf-8")
    b_tfa.write_text(f">b_1\n{seq_b}\n>b_2\n{'G' * 36}\n", encoding="utf-8")

    allele_cache = {
        "a": {"1": seq_a, "2": "T" * 36},
        "b": {"1": seq_b, "2": "G" * 36},
    }
    flat_alleles = {
        (locus, aid): seq
        for locus, alleles in allele_cache.items()
        for aid, seq in alleles.items()
    }
    scheme = SimpleNamespace(loci=["a", "b"], allele_files={"a": a_tfa, "b": b_tfa})

    build_calls = 0
    real_build = pipeline_prefilter.build_kmer_index

    def _counting_build(*args: object, **kwargs: object):
        nonlocal build_calls
        build_calls += 1
        return real_build(*args, **kwargs)  # type: ignore[arg-type]  # forwarding build_kmer_index signature

    monkeypatch.setattr(pipeline_prefilter, "build_kmer_index", _counting_build)

    import gmlst.core as core_mod

    overrides = CgmlstModeOverrides(
        exact_hash_prefilter=False,
        minimap2_hash_prefilter=True,
        minimap2_hash_locus_top_n=1,
        minimap2_hash_refine_max_loci=None,
        minimap2_fasta_emit_cigar=None,
        minimap2_fasta_speed_profile=None,
        minimap2_representative_main_alignment=False,
        minimap2_bsr_confirm_max_loci=None,
        minimap2_ultrafast_second_pass_max_loci=None,
        evidence_fallback_backend=None,
        evidence_fallback_max_loci=None,
    )
    base_ctx = TypingContext(
        allele_sequence_cache=allele_cache,
        prefilter_alleles=flat_alleles,
        mode_overrides=overrides,
        prefilter_k=21,
        effective_prefilter_top_n=1,
        effective_prefilter_stride=1,
    )

    # Call site 1: two evolved contexts reuse one prebuilt index across samples.
    ctx1 = base_ctx.evolve(sample=SampleInput("s1", sample1, "fasta"))
    ctx2 = base_ctx.evolve(sample=SampleInput("s2", sample2, "fasta"))
    tmp1 = tmp_path / "out1"
    tmp2 = tmp_path / "out2"
    tmp1.mkdir()
    tmp2.mkdir()
    fastas1 = pipeline_prefilter._select_minimap2_candidate_fastas(
        ctx1,
        core_mod,
        SampleInput("s1", sample1, "fasta"),
        scheme,
        {"a": [("1", 1.0)], "b": [("1", 1.0)]},
        {},
        tmp1,
    )
    fastas2 = pipeline_prefilter._select_minimap2_candidate_fastas(
        ctx2,
        core_mod,
        SampleInput("s2", sample2, "fasta"),
        scheme,
        {"a": [("1", 1.0)], "b": [("1", 1.0)]},
        {},
        tmp2,
    )
    assert build_calls == 1
    assert isinstance(getattr(ctx1, "_prebuilt_kmer_indexes", None), dict)
    assert isinstance(getattr(ctx2, "_prebuilt_kmer_indexes", None), dict)
    assert any(p.name == "a.tfa" for p in fastas1)
    assert any(p.name == "b.tfa" for p in fastas2)

    # Legacy-signature monkeypatch (no prebuilt_index / allowed_loci / **kwargs)
    # must continue working cleanly without TypeError.
    legacy_calls: list[set[str]] = []

    def _legacy_prefilter(
        *,
        allele_sequences: dict[tuple[str, str], str],
        assembly_sequences: object,
        k: int,
        top_n: int,
        stride: int = 1,
    ) -> dict[str, list[tuple[str, float]]]:
        legacy_calls.append({loc for loc, _ in allele_sequences})
        return {"a": [("1", 5.0)]}

    monkeypatch.setattr(core_mod, "prefilter_assembly_candidates", _legacy_prefilter)
    tmp3 = tmp_path / "out3"
    tmp3.mkdir()
    pipeline_prefilter._select_minimap2_candidate_fastas(
        ctx1,
        core_mod,
        SampleInput("s1", sample1, "fasta"),
        scheme,
        {"a": [("1", 1.0)]},
        {},
        tmp3,
    )
    assert legacy_calls == [{"a"}]

    # Call site 2 (_run_prefilter_phase, non-minimap2-hash path): reuses one
    # prebuilt index across evolved contexts and supports legacy mocks.
    monkeypatch.setattr(
        core_mod, "prefilter_assembly_candidates", prefilter_assembly_candidates
    )
    build_calls = 0

    class _DummyAligner:
        def index(self, _fastas: list[Path], out_dir: Path) -> Path:
            return out_dir

        def align(
            self,
            _src: object,
            _idx: object,
            _loci: list[str],
            _input_type: str,
        ) -> object:
            return core_mod.AlignmentResult(
                sample_id="s",
                matches=[],
                failed_loci=[],
                backend="blastn",
                runtime_seconds=0.0,
            )

    aligner = _DummyAligner()
    for sid, spath in (("s1", sample1), ("s2", sample2)):
        ctx = base_ctx.evolve(
            use_minimap2_hash_prefilter=False,
            sample=SampleInput(sid, spath, "fasta"),
            prefilter_min_loci_fraction=0.1,
        )
        pipeline_prefilter._run_prefilter_phase(
            ctx,
            core_mod,
            SampleInput(sid, spath, "fasta"),
            scheme,
            aligner,
            "blastn",
            spath,
            {},
            tmp_path / "full_idx",
        )
        assert isinstance(getattr(ctx, "_prebuilt_kmer_indexes", None), dict)
    assert build_calls == 1

    legacy_calls.clear()
    monkeypatch.setattr(core_mod, "prefilter_assembly_candidates", _legacy_prefilter)
    ctx_legacy = base_ctx.evolve(
        use_minimap2_hash_prefilter=False,
        sample=SampleInput("s1", sample1, "fasta"),
        prefilter_min_loci_fraction=0.1,
    )
    pipeline_prefilter._run_prefilter_phase(
        ctx_legacy,
        core_mod,
        SampleInput("s1", sample1, "fasta"),
        scheme,
        aligner,
        "blastn",
        sample1,
        {},
        tmp_path / "full_idx",
    )
    assert legacy_calls == [{"a", "b"}]
