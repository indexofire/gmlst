"""Unit tests for cgMLST/wgMLST clustered KMA paths (FASTA + FASTQ)."""

from __future__ import annotations

import gzip
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest
import xxhash

from gmlst.aligners import _kma_fastq_clustered as kfc
from gmlst.aligners.base import AlignmentResult, AlleleMatch
from gmlst.aligners.kma import _attach_fasta_fsa_sequences
from gmlst.core.chunked_align import DEFAULT_KMA_CHUNK_BYTES, chunk_budget_for_backend
from gmlst.core.cluster_index import ClusteredSchemeIndex
from gmlst.core.cluster_stage1 import resolve_stage1_exact_matches
from gmlst.core.pipeline_setup import _setup_typing_config
from gmlst.core.types import CgmlstModeOverrides
from gmlst.readers.sample import SampleInput


def _make_dummy_setup_core(
    tmp_path: Path,
    allele_files: dict[str, Path],
    loci: list[str],
    dummy_cluster_index: Any,
    calls_log: list[str],
) -> SimpleNamespace:
    class _DummyCache:
        def __init__(self, _root: Path | None = None) -> None:
            self.root = tmp_path

        def ensure_scheme(self, *_a: Any, **_kw: Any) -> Any:
            return SimpleNamespace(loci=loci, allele_files=allele_files)

        def index_dir(self, _name: str, backend: str, **_kw: Any) -> Path:
            return tmp_path / f"idx_{backend}"

    class _DummyAligner:
        supports_fastq = True

        def check_dependencies(self) -> None:
            return None

        def index(self, fastas: list[Path], index_dir: Path) -> Path:
            calls_log.append(f"aligner.index:{index_dir.name}:{len(fastas)}")
            index_dir.mkdir(parents=True, exist_ok=True)
            for name in kfc._KMA_DB_FILES:
                (index_dir / name).write_bytes(b"ok")
            return index_dir

    def _fake_ensure_full_index(**kw: Any) -> Path:
        calls_log.append(f"ensure_full_index:{kw['backend']}")
        return kw["index_dir"]

    def _fake_load_cluster(**kw: Any) -> Any:
        calls_log.append(f"load_cluster:{kw['index_dir'].name}")
        return dummy_cluster_index

    return SimpleNamespace(
        DatabaseCache=_DummyCache,
        logger=SimpleNamespace(info=lambda *_a, **_k: None),
        _cgmlst_mode_overrides=lambda **_kw: CgmlstModeOverrides(
            exact_hash_prefilter=False,
            minimap2_hash_prefilter=False,
            minimap2_hash_locus_top_n=None,
            minimap2_hash_refine_max_loci=None,
            minimap2_fasta_emit_cigar=None,
            minimap2_fasta_speed_profile=None,
            minimap2_representative_main_alignment=None,
            minimap2_bsr_confirm_max_loci=None,
            minimap2_ultrafast_second_pass_max_loci=None,
            evidence_fallback_backend=None,
            evidence_fallback_max_loci=None,
        ),
        _minimap2_fasta_emit_cigar_enabled=lambda: True,
        _minimap2_fasta_speed_profile=lambda: "default",
        _kma_fastq_mem_mode_enabled=lambda: True,
        _minimap2_representative_main_alignment=lambda: False,
        _minimap2_ultrafast_second_pass_max_loci=lambda: None,
        get_aligner=lambda *_a, **_kw: _DummyAligner(),
        detect_sample=lambda p: SampleInput.from_path(p),
        _minimap2_hash_prefilter_flag=lambda: None,
        _exact_hash_prefilter_flag=lambda: None,
        _cluster_index_mode=lambda: "on",
        _cluster_index_min_alleles=lambda: 5000,
        _scheme_exceeds_allele_threshold=lambda *_a, **_kw: True,
        _load_or_build_cluster_index=_fake_load_cluster,
        _ensure_full_index=_fake_ensure_full_index,
        _cgmlst_prefilter_max_loci=lambda: 0,
        _cgmlst_cds_prediction_mode=lambda: "meta",
        _cgmlst_cds_closed_ends=lambda: False,
        _cgmlst_cds_coordinates_out=lambda: None,
        _resolve_cgmlst_cds_training_file=lambda **_kw: None,
    )


@pytest.mark.parametrize("scheme_type", ["cgmlst", "wgmlst"])
def test_kma_fasta_uses_cluster_index_for_cgmlst_and_wgmlst(
    tmp_path: Path, scheme_type: str
) -> None:
    tfa = tmp_path / "loc1.tfa"
    tfa.write_text(">loc1_1\n" + "ACGT" * 20 + "\n", encoding="utf-8")
    sample_fa = tmp_path / "sample.fna"
    sample_fa.write_text(">c1\n" + "ACGT" * 20 + "\n", encoding="utf-8")
    dummy_cluster = SimpleNamespace(index_dir=tmp_path / "idx_clustered")
    calls: list[str] = []
    core = _make_dummy_setup_core(
        tmp_path, {"loc1": tfa}, ["loc1"], dummy_cluster, calls
    )

    ctx, _ = _setup_typing_config(
        core,
        [sample_fa],
        "senterica_2",
        "kma",
        provider="enterobase",
        scheme_type=scheme_type,
        cgmlst_mode="fast",
        cache_root=tmp_path,
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
        threads=4,
        count_same_copy=False,
        prefilter_enabled=True,
        prefilter_k=31,
        prefilter_top_n=20,
        prefilter_min_loci_fraction=0.3,
        cds_coordinates_out=None,
        call_policy="default",
        chew_cds_gate=False,
    )
    assert ctx.use_cluster_index is True
    assert ctx.cluster_index is dummy_cluster
    assert "ensure_full_index:kma" not in calls


def test_kma_mlst_preserves_native_full_index_for_fasta_and_fastq(
    tmp_path: Path,
) -> None:
    tfa = tmp_path / "abcZ.tfa"
    tfa.write_text(">abcZ_1\n" + "ACGT" * 20 + "\n", encoding="utf-8")
    sample_fa = tmp_path / "sample.fna"
    sample_fa.write_text(">c1\n" + "ACGT" * 20 + "\n", encoding="utf-8")
    sample_fq = tmp_path / "sample_1.fastq"
    sample_fq.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
    dummy_cluster = SimpleNamespace(index_dir=tmp_path / "idx_clustered")

    for sample_path in (sample_fa, sample_fq):
        calls: list[str] = []
        core = _make_dummy_setup_core(
            tmp_path, {"abcZ": tfa}, ["abcZ"], dummy_cluster, calls
        )
        ctx, _ = _setup_typing_config(
            core,
            [sample_path],
            "senterica_1",
            "kma",
            provider="enterobase",
            scheme_type="mlst",
            cgmlst_mode="fast",
            cache_root=tmp_path,
            min_identity=95.0,
            min_coverage=0.95,
            min_depth=10.0,
            threads=4,
            count_same_copy=False,
            prefilter_enabled=True,
            prefilter_k=31,
            prefilter_top_n=20,
            prefilter_min_loci_fraction=0.3,
            cds_coordinates_out=None,
            call_policy="default",
            chew_cds_gate=False,
        )
        assert ctx.use_cluster_index is False
        assert ctx.cluster_index is None
        assert "ensure_full_index:kma" in calls


@pytest.mark.parametrize("scheme_type", ["cgmlst", "wgmlst"])
def test_kma_fastq_sets_up_modal_and_clustered_indexes_for_cgmlst(
    tmp_path: Path, scheme_type: str
) -> None:
    tfa = tmp_path / "loc1.tfa"
    tfa.write_text(
        ">loc1_1\n" + "A" * 40 + "\n"
        ">loc1_2\n" + "C" * 100 + "\n"
        ">loc1_3\n" + "G" * 100 + "\n",
        encoding="utf-8",
    )
    sample_fq = tmp_path / "sample_1.fastq"
    sample_fq.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
    dummy_cluster = SimpleNamespace(index_dir=tmp_path / "idx_clustered")
    calls: list[str] = []
    core = _make_dummy_setup_core(
        tmp_path, {"loc1": tfa}, ["loc1"], dummy_cluster, calls
    )

    ctx, _ = _setup_typing_config(
        core,
        [sample_fq],
        "senterica_2",
        "kma",
        provider="enterobase",
        scheme_type=scheme_type,
        cgmlst_mode="fast",
        cache_root=tmp_path,
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
        threads=4,
        count_same_copy=False,
        prefilter_enabled=True,
        prefilter_k=31,
        prefilter_top_n=20,
        prefilter_min_loci_fraction=0.3,
        cds_coordinates_out=None,
        call_policy="default",
        chew_cds_gate=False,
    )
    assert ctx.cluster_index is dummy_cluster
    assert ctx.index_path == tmp_path / "idx_kma_cgmlst"
    assert "ensure_full_index:kma" not in calls
    modal_text = (tmp_path / "idx_kma_cgmlst" / "modal_reps.fasta").read_text(
        encoding="utf-8"
    )
    # Modal length is 100 (loc1_2), NOT the shorter 40 bp outlier (loc1_1).
    assert ">loc1_2\n" in modal_text
    assert "C" * 100 in modal_text


def test_ensure_kma_cgmlst_fastq_index_caches_and_rebuilds_on_force(
    tmp_path: Path,
) -> None:
    tfa = tmp_path / "locA.tfa"
    tfa.write_text(">locA_1\nACGTACGT\n", encoding="utf-8")
    idx_dir = tmp_path / "kma_cgmlst"
    build_count = 0

    class _Aligner:
        def index(self, _fastas: list[Path], out_dir: Path) -> Path:
            nonlocal build_count
            build_count += 1
            out_dir.mkdir(parents=True, exist_ok=True)
            for name in kfc._KMA_DB_FILES:
                (out_dir / name).write_bytes(b"db")
            return out_dir

    aligner = _Aligner()
    kfc.ensure_kma_cgmlst_fastq_index(
        allele_files={"locA": tfa}, index_dir=idx_dir, aligner=aligner
    )
    kfc.ensure_kma_cgmlst_fastq_index(
        allele_files={"locA": tfa}, index_dir=idx_dir, aligner=aligner
    )
    assert build_count == 1

    kfc.ensure_kma_cgmlst_fastq_index(
        allele_files={"locA": tfa},
        index_dir=idx_dir,
        aligner=aligner,
        force_reindex=True,
    )
    assert build_count == 2


def test_resolve_stage1_exact_matches_hashes_kma_consensus_without_coords(
    tmp_path: Path,
) -> None:
    seq_exact = "ACGT" * 15
    digest = xxhash.xxh3_128_digest(seq_exact.encode("ascii"))
    cluster_index = ClusteredSchemeIndex(
        index_dir=tmp_path,
        locus_hashes={"loc1": {digest: ("42",)}},
        locus_lengths={"loc1": (len(seq_exact),)},
        total_alleles=10,
        representative_alleles=2,
    )
    sample_fa = tmp_path / "genome.fna"
    sample_fa.write_text(f">c1\n{seq_exact}\n", encoding="utf-8")
    stage1_aln = AlignmentResult(
        sample_id="genome",
        matches=[
            AlleleMatch(
                locus="loc1",
                allele_id="1",
                identity=98.3,
                coverage=1.0,
                score=98.0,
                alignment_length=len(seq_exact),
                sequence=seq_exact,
            )
        ],
        failed_loci=[],
        backend="kma",
        runtime_seconds=0.1,
    )

    exact, stage2 = resolve_stage1_exact_matches(
        stage1_aln=stage1_aln,
        cluster_index=cluster_index,
        sample_path=sample_fa,
        loci=["loc1"],
        backend="kma",
        scheme_type="cgmlst",
    )
    assert stage2 == []
    assert exact["loc1"].allele_id == "42"
    assert exact["loc1"].identity == 100.0
    assert exact["loc1"].coverage == 1.0


def test_align_fastq_kma_clustered_pass1_frag_rescue_and_pass2(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    seq1 = "A" * 40
    seq2 = "C" * 35 + "G" * 5
    seq3 = "T" * 44  # length-variant allele resolved in Pass 2
    cluster_dir = tmp_path / "clustered"
    cluster_dir.mkdir()
    (cluster_dir / "alleles.fasta").write_text(
        f">loc1_1\n{seq1}\n>loc2_1\n{seq2}\n>loc3_9\n{seq3}\n",
        encoding="utf-8",
    )
    cluster_index = ClusteredSchemeIndex(
        index_dir=cluster_dir,
        locus_hashes={
            "loc1": {xxhash.xxh3_128_digest(seq1.encode("ascii")): ("11",)},
            "loc2": {xxhash.xxh3_128_digest(seq2.encode("ascii")): ("22",)},
            "loc3": {xxhash.xxh3_128_digest(seq3.encode("ascii")): ("33",)},
        },
        locus_lengths={
            "loc1": (len(seq1),),
            "loc2": (len(seq2),),
            "loc3": (len(seq3),),
        },
        total_alleles=3,
        representative_alleles=3,
    )
    idx_dir = tmp_path / "kma_cgmlst"
    idx_dir.mkdir()
    (idx_dir / "modal_reps.fasta").write_text(
        f">loc1_1\n{seq1}\n>loc2_1\n{seq2}\n>loc3_1\n{'T' * 40}\n",
        encoding="utf-8",
    )
    fq = tmp_path / "sample_1.fastq"
    fq.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")

    call_idx = 0

    @contextmanager
    def _fake_run_adapter_plan(_adapter: Any, _request: Any, _resolver: Any):
        nonlocal call_idx
        call_idx += 1
        out_dir = tmp_path / f"pass_{call_idx}"
        out_dir.mkdir(exist_ok=True)
        res_path = out_dir / "kma.res"
        fsa_path = out_dir / "kma.fsa"
        frag_path = out_dir / "kma.frag.gz"
        if call_idx == 1:
            res_path.write_text(
                "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
                "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\n"
                "loc1_1\t40\t1\t40\t100.0\t100.0\t100.0\t100.0\t30.0\n"
                "loc2_1\t40\t1\t40\t97.5\t100.0\t97.5\t100.0\t25.0\n",
                encoding="utf-8",
            )
            # loc1: uppercase exact; loc2: lowercase boundary base rescued by .frag.gz;
            # loc3: zero-hit in Pass 1 -> rescued in Pass 2.
            fsa_path.write_text(
                f">loc1_1\n{seq1}\n>loc2_1\n{seq2[:-2]}{seq2[-2:].lower()}\n",
                encoding="utf-8",
            )
            with gzip.open(frag_path, "wb") as gz:
                for _ in range(6):
                    gz.write(f"{seq2}\t1\t0\t0\t40\tloc2_1\n".encode("ascii"))
        else:
            res_path.write_text(
                "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
                "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\n"
                "loc3_9\t44\t1\t44\t100.0\t100.0\t100.0\t100.0\t22.0\n",
                encoding="utf-8",
            )
            fsa_path.write_text(f">loc3_9\n{seq3}\n", encoding="utf-8")
        yield res_path

    class _FakeAligner:
        def index(self, fastas: list[Path], out_dir: Path) -> Path:
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "alleles.fasta").write_bytes(fastas[0].read_bytes())
            return out_dir

    monkeypatch.setattr(kfc, "run_adapter_plan", _fake_run_adapter_plan)
    monkeypatch.setattr(kfc, "fast_kma_adapter", lambda: object())
    monkeypatch.setattr(kfc, "tool_resolver", lambda: object())

    aln = kfc.align_fastq_kma_clustered(
        sample=fq,
        index_dir=idx_dir,
        cluster_index=cluster_index,
        loci=["loc1", "loc2", "loc3"],
        aligner=_FakeAligner(),
        threads=2,
    )
    by_loc = {m.locus: m for m in aln.matches}
    assert call_idx == 2
    assert by_loc["loc1"].allele_id == "11"
    assert by_loc["loc2"].allele_id == "22"
    assert by_loc["loc3"].allele_id == "33"
    assert all(m.identity == 100.0 and m.coverage == 1.0 for m in by_loc.values())


def test_chunk_budget_for_kma_and_attach_fasta_fsa_sequences(tmp_path: Path) -> None:
    assert chunk_budget_for_backend("kma") == DEFAULT_KMA_CHUNK_BYTES

    res_path = tmp_path / "kma.res"
    res_path.write_text("", encoding="utf-8")
    (tmp_path / "kma.fsa").write_text(
        ">loc1_1\nAC-GT\n>loc2_1\nacgt\n", encoding="utf-8"
    )
    m1 = AlleleMatch(locus="loc1", allele_id="1", identity=99.0, coverage=1.0)
    m2 = AlleleMatch(locus="loc2", allele_id="1", identity=99.0, coverage=1.0)
    updated = _attach_fasta_fsa_sequences([m1, m2], res_path)
    assert updated[0].sequence == "ACGT"
    assert updated[1].sequence is None
