"""Unit and live-tool tests for KMA FASTA windowing and 2-stage MUMmer4/nucmer4."""

from __future__ import annotations

import gzip
import shutil
from pathlib import Path
from typing import Any

import pytest
import xxhash
from gseek.adapter import AlignRequest, PlanContext

from gmlst._gseek_adapters import fast_mummer_adapter
from gmlst._gseek_parsers import _revcomp
from gmlst.aligners import kma as kma_mod
from gmlst.aligners import nucmer as nucmer_mod
from gmlst.aligners._fasta_shred import max_allele_length_cached, shred_fasta_if_needed
from gmlst.aligners._nucmer_fast import (
    _build_kmer_window_locator,
    _cluster_hit_regions,
    _locate_candidate_windows,
    _NucmerSchemeIndex,
    _probe_exact_for_hit,
    _Stage1Hit,
    load_nucmer_scheme_index,
)
from gmlst.aligners.kma import KmaAligner
from gmlst.aligners.nucmer import NucmerAligner
from gmlst.fasta_io import iter_fasta_records


def test_shred_fasta_skips_short_uncompressed_contigs(tmp_path: Path) -> None:
    sample = tmp_path / "short.fna"
    sample.write_text(">c1\n" + "ACGT" * 200 + "\n", encoding="utf-8")
    dst = tmp_path / "out.fna"

    eff, cmap = shred_fasta_if_needed(
        sample, dst, max_contig_len=5_000, window_size=5_000, overlap=500
    )
    assert eff == sample
    assert cmap is None
    assert not dst.exists()


def test_shred_fasta_slices_long_contigs_with_exact_overlap_and_gz(
    tmp_path: Path,
) -> None:
    # Build a 12 kb contig with a deterministic motif crossing the first boundary.
    seq = ("ACGTTGCATCGA" * 1_000)[:12_000]
    sample = tmp_path / "long.fna.gz"
    with gzip.open(sample, "wt", encoding="utf-8") as fh:
        fh.write(f">chr1 desc\n{seq}\n>plasmid1\n{'ATGC' * 100}\n")

    dst = tmp_path / "shred.fna"
    eff, cmap = shred_fasta_if_needed(
        sample, dst, max_contig_len=5_000, window_size=5_000, overlap=1_000
    )
    assert eff == dst
    assert cmap is not None
    recs = dict(iter_fasta_records(dst))
    # 12_000 bp with window=5_000, step=4_000 -> starts at 0, 4_000, 8_000 -> 3 windows
    chr_chunks = [cid for cid, meta in cmap.items() if meta[0] == "chr1"]
    assert len(chr_chunks) == 3
    for cid in chr_chunks:
        orig_id, offset, orig_len = cmap[cid]
        assert orig_id == "chr1"
        assert orig_len == 12_000
        assert recs[cid] == seq[offset : offset + len(recs[cid])]
    # Any 900 bp motif around the 5_000 bp boundary appears intact in window 1.
    motif = seq[4_600:5_500]
    assert motif in recs[chr_chunks[1]]
    assert "plasmid1" in recs
    assert cmap["plasmid1"] == ("plasmid1", 0, 400)


def test_max_allele_length_cached_tracks_updates(tmp_path: Path) -> None:
    fa = tmp_path / "alleles.fasta"
    fa.write_text(
        ">a_1\n" + "A" * 400 + "\n>a_2\n" + "C" * 750 + "\n", encoding="utf-8"
    )
    assert max_allele_length_cached(fa) == 750
    fa.write_text(">a_1\n" + "G" * 1200 + "\n", encoding="utf-8")
    assert max_allele_length_cached(fa) == 1200


def test_kma_align_shreds_long_fasta_contig_before_calling_kma(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    idx_dir = tmp_path / "kma_idx"
    idx_dir.mkdir()
    for name in ("kma_db.name", "kma_db.length.b", "kma_db.seq.b", "kma_db.comp.b"):
        (idx_dir / name).write_bytes(b"x")
    (idx_dir / "alleles.fasta").write_text(">loc_1\n" + "ACGT" * 120 + "\n")

    long_sample = tmp_path / "GCF_999.1.fna"
    long_sample.write_text(">chr1\n" + ("ACGT" * 20_000) + "\n", encoding="utf-8")

    captured_queries: list[Path] = []
    captured_max_chunk: list[int] = []
    captured_threads: list[int] = []

    class _DummyCtx:
        def __init__(self, res_file: Path) -> None:
            self._res = res_file

        def __enter__(self) -> Path:
            return self._res

        def __exit__(self, *_a: object) -> None:
            return None

    res_file = tmp_path / "out.res"
    res_file.write_text(
        "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
        "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
        "loc_1\t480\t0\t480\t100.00\t100.00\t100.00\t100.00\t1.00\t480\t1e-26\n",
        encoding="utf-8",
    )

    def _fake_run_plan(_adapter: Any, request: AlignRequest, _resolver: Any) -> Any:
        q = request.query[0]
        captured_queries.append(q)
        captured_max_chunk.append(max(len(s) for _, s in iter_fasta_records(q)))
        captured_threads.append(request.threads)
        return _DummyCtx(res_file)

    monkeypatch.setattr(kma_mod, "run_adapter_plan", _fake_run_plan)

    result = KmaAligner(threads=16).align(long_sample, idx_dir, ["loc"], "fasta")
    assert result.sample_id == "GCF_999.1"
    assert len(captured_queries) == 1
    assert captured_queries[0] != long_sample
    assert captured_max_chunk[0] <= 50_000
    assert captured_threads == [1]
    assert len(result.matches) == 1
    assert result.matches[0].allele_id == "1"


def test_fast_mummer_adapter_direct_avoids_target_copy(tmp_path: Path) -> None:
    target = tmp_path / "genome.fna"
    query = tmp_path / "alleles.fasta"
    target.write_text(">c1\nACGTACGT\n", encoding="utf-8")
    query.write_text(">a_1\nACGTACGT\n", encoding="utf-8")

    ws = tmp_path / "ws"
    ws.mkdir()
    req = AlignRequest(
        query=(query,),
        target=(target,),
        params={"maxmatch": True, "min_cluster": 20, "min_match": 20},
        threads=4,
    )
    plan = fast_mummer_adapter().plan_align(
        req, None, PlanContext(workspace=ws, threads=4)
    )
    assert not (ws / "targets.fasta").exists()
    argv = plan.commands[0].argv
    assert "-t" in argv and "4" in argv
    assert str(target.resolve()) in argv
    assert str(query.resolve()) in argv


def test_nucmer_two_stage_index_and_exact_probe(tmp_path: Path) -> None:
    # Create 70 alleles across 2 loci so two-stage index activates (>=64 alleles).
    alleles_fa = tmp_path / "alleles.fasta"
    lines: list[str] = []
    base_a = "ATGCAAGTCCGGTTAACCGGTTAACCGGAATTCCGGAATTCCGGTTAACCGGAATT"
    base_b = "TTAACCGGAATTCCGGTTAACCGGTTAACCGGTTAACCGGAATTCCGGTTAACCGG"
    bases = "ACGT"
    for i in range(1, 36):
        mut_pos = i % len(base_a)
        alt = bases[(bases.index(base_a[mut_pos]) + (i % 3) + 1) % 4]
        seq_a = base_a[:mut_pos] + alt + base_a[mut_pos + 1 :]
        lines.append(f">locA_{i}\n{seq_a}\n")
        mut_b = i % len(base_b)
        alt_b = bases[(bases.index(base_b[mut_b]) + (i % 3) + 1) % 4]
        seq_b = base_b[:mut_b] + alt_b + base_b[mut_b + 1 :]
        lines.append(f">locB_{i}\n{seq_b}\n")
    alleles_fa.write_text("".join(lines), encoding="utf-8")

    idx = load_nucmer_scheme_index(alleles_fa)
    assert isinstance(idx, _NucmerSchemeIndex)
    assert idx.total_alleles == 70
    assert set(idx.reps) == {"locA", "locB"}

    # Exact probe on minus strand recovers locB_12 with exact coordinates.
    target_b12 = next(s for h, s in iter_fasta_records(alleles_fa) if h == "locB_12")
    contig = ("G" * 50) + _revcomp(target_b12) + ("T" * 50)
    hit = _Stage1Hit(
        locus="locB",
        contig="c1",
        contig_len=len(contig),
        c_start=50,
        c_end=50 + len(target_b12),
        strand="-",
        a_start=0,
        a_end=len(target_b12),
        a_len=len(target_b12),
    )
    found = _probe_exact_for_hit(
        hit, contig, idx.locus_hashes["locB"], idx.locus_lengths["locB"]
    )
    assert len(found) == 1
    exact = found[0]
    assert exact.allele_id == "12"
    assert exact.strand == "-"
    assert exact.identity == 100.0
    assert exact.coverage == 1.0
    assert exact.sequence == target_b12

    # a gene overlapping the hit in another frame, shifted 9 bases, is an
    # exact allele too and is reported with the hit's own allele
    def rc(text: str) -> str:
        return text.translate(str.maketrans("ACGT", "TGCA"))[::-1]

    other = rc("ACGTACGTA" + rc(target_b12)[: len(target_b12) - 9])
    contig2 = (
        ("G" * 41) + rc(other) + rc(target_b12)[len(target_b12) - 9 :] + ("T" * 50)
    )
    assert contig2[50 : 50 + len(target_b12)] == rc(target_b12)
    idx.locus_hashes["locB"][xxhash.xxh3_128_digest(other.encode("ascii"))] = (
        "40",
        len(other),
    )
    found = _probe_exact_for_hit(
        hit, contig2, idx.locus_hashes["locB"], idx.locus_lengths["locB"]
    )
    assert sorted(m.allele_id for m in found) == ["12", "40"]

    # Overlapping hits on same contig cluster into 1 region; separate contigs stay 2.
    h2 = _Stage1Hit("locB", "c1", 200, 60, 120, "-", 10, 56, 56)
    h3 = _Stage1Hit("locB", "c2", 200, 10, 66, "+", 0, 56, 56)
    regions = _cluster_hit_regions([hit, h2, h3])
    assert len(regions) == 2


@pytest.mark.parametrize("threads", [1, 2])
def test_nucmer_two_stage_live_exact_novel_and_minus_strand(
    tmp_path: Path, threads: int
) -> None:
    if shutil.which("nucmer") is None or shutil.which("show-coords") is None:
        pytest.skip("nucmer/show-coords not on PATH")

    import random

    from gmlst.calling.allele import call_all_loci

    rng = random.Random(20261218)
    bases = "ACGT"
    seed_a = "".join(rng.choice(bases) for _ in range(300))
    seed_b = "".join(rng.choice(bases) for _ in range(300))

    def _mutate(seq: str, pos: int, step: int = 1) -> str:
        alt = bases[(bases.index(seq[pos]) + step) % 4]
        return seq[:pos] + alt + seq[pos + 1 :]

    alleles_fa = tmp_path / "alleles.fasta"
    recs: list[str] = []
    a_seqs: dict[int, str] = {}
    b_seqs: dict[int, str] = {}
    for i in range(1, 36):
        sa = _mutate(seed_a, 10 + i * 7, (i % 3) + 1)
        sb = _mutate(seed_b, 10 + i * 7, (i % 3) + 1)
        a_seqs[i] = sa
        b_seqs[i] = sb
        recs.append(f">locA_{i}\n{sa}\n>locB_{i}\n{sb}\n")
    alleles_fa.write_text("".join(recs), encoding="utf-8")

    # Genome carries: exact locA_25 on '+', and 1-SNP novel near locB_18 on '-'.
    novel_b = _mutate(b_seqs[18], 5, 1)
    flank1 = "".join(rng.choice(bases) for _ in range(300))
    flank2 = "".join(rng.choice(bases) for _ in range(300))
    flank3 = "".join(rng.choice(bases) for _ in range(300))
    genome = tmp_path / "GCF_123.1.fna"
    genome.write_text(
        f">ctg1\n{flank1}{a_seqs[25]}{flank2}{_revcomp(novel_b)}{flank3}\n",
        encoding="utf-8",
    )

    res = NucmerAligner(threads=threads).align(
        genome, alleles_fa, ["locA", "locB"], "fasta"
    )
    calls = call_all_loci(res, ["locA", "locB"])
    assert calls["locA"].call_type == "exact"
    assert calls["locA"].allele_id == "25"
    assert calls["locA"].best_match is not None
    assert calls["locA"].best_match.strand == "+"

    assert calls["locB"].call_type == "closest"
    assert calls["locB"].allele_id == "18"
    assert calls["locB"].best_match is not None
    assert calls["locB"].best_match.strand == "-"
    assert 98.0 < calls["locB"].best_match.identity < 100.0
    assert calls["locB"].best_match.coverage == pytest.approx(1.0)
    assert nucmer_mod.NucmerAligner is NucmerAligner


def test_kmer_window_locator_finds_both_strands_and_filters_single_hit_noise() -> None:
    import random

    rng = random.Random(77)
    bases = "ACGT"
    allele_a = "".join(rng.choice(bases) for _ in range(300))
    allele_b = "".join(rng.choice(bases) for _ in range(300))
    locator = _build_kmer_window_locator({"locA": [allele_a], "locB": [allele_b]})
    assert locator is not None

    flank = "".join(rng.choice(bases) for _ in range(5_000))
    # Inject a 15-bp noise motif from allele_a far away from the real locus.
    noise_motif = allele_a[:15]
    contig = (
        flank[:1_000]
        + noise_motif
        + flank[1_015:]
        + allele_a
        + flank
        + _revcomp(allele_b)
        + flank
    )
    windows, found = _locate_candidate_windows(
        {"ctg1": contig}, locator, {"locA", "locB"}, pad=400
    )
    assert found == {"locA", "locB"}
    assert "ctg1" in windows
    # Real allele_a and allele_b are covered; isolated 15-bp noise window is dropped.
    a_pos = len(flank)
    b_pos = len(flank) + len(allele_a) + len(flank)
    assert any(s <= a_pos and e >= a_pos + len(allele_a) for s, e in windows["ctg1"])
    assert any(s <= b_pos and e >= b_pos + len(allele_b) for s, e in windows["ctg1"])
    assert not any(s <= 1_000 <= e for s, e in windows["ctg1"])


def test_nucmer_enables_clustered_cgmlst_index_in_pipeline_setup(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from types import SimpleNamespace

    from gmlst.core.pipeline_setup import _setup_typing_config
    from gmlst.core.types import CgmlstModeOverrides
    from gmlst.readers.sample import SampleInput

    sample_fa = tmp_path / "s1.fna"
    sample_fa.write_text(">c1\n" + "ACGT" * 200 + "\n", encoding="utf-8")
    tfa = tmp_path / "loc1.tfa"
    tfa.write_text(">loc1_1\n" + "ACGT" * 100 + "\n", encoding="utf-8")

    monkeypatch.setenv("GMLST_CLUSTER_INDEX", "on")

    dummy_cluster_index = SimpleNamespace(
        index_dir=tmp_path / "clustered_idx",
        locus_lengths={"loc1": (400,)},
    )

    class _DummyCache:
        def __init__(self, _root: Path | None = None) -> None:
            pass

        def ensure_scheme(self, *_a: Any, **_kw: Any) -> Any:
            return SimpleNamespace(loci=["loc1"], allele_files={"loc1": tfa})

        def index_dir(self, _name: str, backend: str, **_kw: Any) -> Path:
            return tmp_path / f"idx_{backend}"

    class _DummyAligner:
        def check_dependencies(self) -> None:
            return None

    dummy_core = SimpleNamespace(
        DatabaseCache=_DummyCache,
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
        _kma_fastq_mem_mode_enabled=lambda: False,
        _minimap2_representative_main_alignment=lambda: False,
        _minimap2_ultrafast_second_pass_max_loci=lambda: None,
        get_aligner=lambda *_a, **_kw: _DummyAligner(),
        detect_sample=lambda p: SampleInput.from_path(p),
        _minimap2_hash_prefilter_flag=lambda: None,
        _exact_hash_prefilter_flag=lambda: None,
        _cluster_index_mode=lambda: "on",
        _cluster_index_min_alleles=lambda: 5000,
        _scheme_exceeds_allele_threshold=lambda *_a, **_kw: True,
        _load_or_build_cluster_index=lambda **_kw: dummy_cluster_index,
        _cgmlst_cds_prediction_mode=lambda: "meta",
        _cgmlst_cds_closed_ends=lambda: False,
        _cgmlst_cds_coordinates_out=lambda: None,
        _resolve_cgmlst_cds_training_file=lambda **_kw: None,
    )

    ctx, samples = _setup_typing_config(
        dummy_core,
        [sample_fa],
        "saureus_2",
        "nucmer",
        provider="cgmlst",
        scheme_type="cgmlst",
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
    assert len(samples) == 1
    assert ctx.use_cluster_index is True
    assert ctx.cluster_index is dummy_cluster_index
