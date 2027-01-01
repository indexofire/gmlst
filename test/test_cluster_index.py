"""Tests for persistent NumPy clustered indexing and two-stage lossless typing."""

from __future__ import annotations

import gzip
import json
import logging
import random
import shutil
from pathlib import Path
from typing import Any

import pytest

import gmlst.core as core
from gmlst.core.cluster_index import (
    _CLUSTER_INDEX_MEMO,
    extract_allele_id,
    load_or_build_cluster_index_impl,
    scheme_exceeds_allele_threshold,
)
from gmlst.core.exact_hash import allele_files_fingerprint_impl
from gmlst.database.cache import DatabaseCache
from gmlst.scheme_load_cache import clear_scheme_load_memos

_COMP = str.maketrans("ACGT", "TGCA")
_SWAP = {"A": "C", "C": "G", "G": "T", "T": "A"}


def _seq(seed: int, length: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _mutate(sequence: str, positions: list[int]) -> str:
    bases = list(sequence)
    for pos in positions:
        bases[pos] = _SWAP[bases[pos]]
    return "".join(bases)


def _revcomp(sequence: str) -> str:
    return sequence.translate(_COMP)[::-1]


def _write_cached_scheme(
    cache_root: Path,
    scheme_name: str,
    loci_alleles: dict[str, list[tuple[str, str]]],
    profiles: list[tuple[str, dict[str, str]]],
    *,
    scheme_type: str = "mlst",
) -> Path:
    cache = DatabaseCache(cache_root)
    scheme_dir = cache.scheme_dir(scheme_name, provider="pubmlst")
    scheme_dir.mkdir(parents=True, exist_ok=True)
    loci = list(loci_alleles)

    for locus, records in loci_alleles.items():
        (scheme_dir / f"{locus}.tfa").write_text(
            "".join(f">{locus}_{aid}\n{seq}\n" for aid, seq in records),
            encoding="utf-8",
        )

    header = "\t".join(["ST", *loci])
    rows = [header]
    for st_id, alleles in profiles:
        rows.append("\t".join([st_id, *(alleles[loc] for loc in loci)]))
    (scheme_dir / f"{scheme_name}.txt").write_text(
        "\n".join(rows) + "\n",
        encoding="utf-8",
    )
    (scheme_dir / ".meta.json").write_text(
        json.dumps(
            {
                "name": scheme_name,
                "provider": "pubmlst",
                "scheme_type": scheme_type,
                "loci": loci,
            }
        ),
        encoding="utf-8",
    )
    return scheme_dir


# ---------------------------------------------------------------------------
# Unit tests: cluster_index.py
# ---------------------------------------------------------------------------


def test_extract_allele_id_variants() -> None:
    assert extract_allele_id("arcC_1", "arcC") == "1"
    assert extract_allele_id("arcC-42", "arcC") == "42"
    assert extract_allele_id("lmo0001_v2_99", "lmo0001_v2") == "99"
    assert extract_allele_id("lmo0001_v2-7 extra comment", "lmo0001_v2") == "7"
    assert extract_allele_id("42", "arcC") == "42"
    assert extract_allele_id("arcC", "arcC") == "1"


def test_scheme_exceeds_allele_threshold_short_circuits(tmp_path: Path) -> None:
    f1 = tmp_path / "a.tfa"
    f1.write_text(">a_1\nACGT\n>a_2\nTGCA\n", encoding="utf-8")
    f2 = tmp_path / "b.tfa.gz"
    with gzip.open(f2, "wt", encoding="utf-8") as fh:
        fh.write(">b_1\nAAAA\n>b_2\nCCCC\n>b_3\nGGGG\n")

    files = {"a": f1, "b": f2}
    assert scheme_exceeds_allele_threshold({}, 1) is False
    assert scheme_exceeds_allele_threshold(files, 0) is True
    assert scheme_exceeds_allele_threshold(files, 2) is True
    assert scheme_exceeds_allele_threshold(files, 5) is True
    assert scheme_exceeds_allele_threshold(files, 6) is False


def test_numpy_clustering_compresses_within_95_percent_and_preserves_lengths(
    tmp_path: Path,
) -> None:
    clear_scheme_load_memos()
    base_400 = _seq(10, 400)
    divergent_400 = _mutate(base_400, list(range(0, 400, 7)))  # ~14% diverged
    short_315 = _seq(11, 315)

    records: list[tuple[str, str]] = [("1", base_400)]
    for i in range(2, 21):
        # 4–12 SNPs (1%–3% divergence, well within 5% threshold -> cluster 1)
        records.append((str(i), _mutate(base_400, [i * 3, i * 7 % 400, i * 11 % 400])))
    for j in range(21, 26):
        records.append((str(j), _mutate(divergent_400, [(j - 20) * 5])))
    for k in range(26, 29):
        records.append((str(k), _mutate(short_315, [(k - 25) * 4])))
    # Exact duplicate sequence under two allele IDs
    dup_seq = _mutate(base_400, [5, 10])
    records.append(("99", dup_seq))
    records.append(("100", dup_seq))

    tfa = tmp_path / "arcC.tfa"
    tfa.write_text(
        "".join(f">arcC_{aid}\n{seq}\n" for aid, seq in records),
        encoding="utf-8",
    )
    idx_dir = tmp_path / "clustered"
    built = load_or_build_cluster_index_impl(
        allele_files={"arcC": tfa},
        index_dir=idx_dir,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=logging.getLogger(__name__),
    )

    assert built.total_alleles == 30
    assert built.representative_alleles == 3
    assert built.locus_lengths["arcC"] == (400, 315)
    dup_matches = [ids for ids in built.locus_hashes["arcC"].values() if len(ids) > 1]
    assert dup_matches == [("99", "100")]


def test_cluster_index_binary_roundtrip_staleness_corrupt_rebuild_and_memo(
    tmp_path: Path,
    caplog: pytest.LogCaptureFixture,
) -> None:
    clear_scheme_load_memos()
    tfa = tmp_path / "abc.tfa"
    s1 = _seq(21, 300)
    s2 = _mutate(s1, [10, 20, 30])
    tfa.write_text(f">abc_1\n{s1}\n>abc_2\n{s2}\n", encoding="utf-8")
    idx_dir = tmp_path / "clustered"
    log = logging.getLogger(__name__)

    built = load_or_build_cluster_index_impl(
        allele_files={"abc": tfa},
        index_dir=idx_dir,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=log,
    )
    assert (idx_dir / "alleles.fasta").is_file()
    assert (idx_dir / "exact_hashes.bin").is_file()
    assert (idx_dir / "cluster_meta.json").is_file()

    # Memo hit returns identical instance
    cached = load_or_build_cluster_index_impl(
        allele_files={"abc": tfa},
        index_dir=idx_dir,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=log,
    )
    assert cached is built

    # Clear memo -> loads cleanly from binary file on disk
    clear_scheme_load_memos()
    assert not _CLUSTER_INDEX_MEMO
    reloaded = load_or_build_cluster_index_impl(
        allele_files={"abc": tfa},
        index_dir=idx_dir,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=log,
    )
    assert reloaded == built

    # Corrupt binary triggers warning and rebuild
    clear_scheme_load_memos()
    (idx_dir / "exact_hashes.bin").write_bytes(b"CORRUPT")
    with caplog.at_level(logging.WARNING):
        rebuilt = load_or_build_cluster_index_impl(
            allele_files={"abc": tfa},
            index_dir=idx_dir,
            force_reindex=False,
            allele_files_fingerprint_fn=allele_files_fingerprint_impl,
            logger=log,
        )
    assert rebuilt == built
    assert "rebuilding" in caplog.text.lower()

    # Modifying source .tfa invalidates fingerprint and rebuilds
    s3 = _mutate(s1, [50, 100, 150, 200])
    tfa.write_text(f">abc_1\n{s1}\n>abc_2\n{s2}\n>abc_3\n{s3}\n", encoding="utf-8")
    updated = load_or_build_cluster_index_impl(
        allele_files={"abc": tfa},
        index_dir=idx_dir,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=log,
    )
    assert updated.total_alleles == 3


# ---------------------------------------------------------------------------
# End-to-end real-tool parity tests
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("backend", ["minimap2", "blastn"])
def test_clustered_typing_exact_parity_all_call_types(
    backend: str,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
) -> None:
    required = ("minimap2",) if backend == "minimap2" else ("blastn", "makeblastdb")
    if not all(shutil.which(tool) for tool in required):
        pytest.skip(f"{backend} tool chain not on PATH")

    clear_scheme_load_memos()
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek_cache"))

    # locA: + strand exact match to allele 2, which collapses under rep 1
    #       and has terminal SNPs at 0, 1, 398, 399 (forces clipping projection)
    loc_a_1 = _seq(101, 400)
    loc_a_2 = _mutate(loc_a_1, [0, 1, 50, 120, 240, 398, 399])  # 7/400 = 1.75% SNPs

    # locB: - strand exact match to allele 2, also with terminal SNPs
    loc_b_1 = _seq(102, 420)
    loc_b_2 = _mutate(loc_b_1, [0, 2, 80, 190, 310, 417, 419])

    # locC: non-modal shorter length variant (315 bp vs 400 bp modal alleles)
    loc_c_1 = _seq(103, 400)
    loc_c_2 = _mutate(loc_c_1, [40, 90])
    loc_c_3 = _seq(104, 315)
    loc_c_4 = _mutate(loc_c_3, [10, 150, 300])

    # locD: novel/closest allele (~1) — 4 SNPs from allele 1, absent from DB
    loc_d_1 = _seq(105, 400)
    loc_d_novel = _mutate(loc_d_1, [40, 120, 220, 340])

    # locE: truncated partial allele (1?) at contig end (280/400 bp = 70%)
    loc_e_1 = _seq(106, 400)

    # locF: missing locus (-)
    loc_f_1 = _seq(107, 400)

    loci_alleles = {
        "locA": [("1", loc_a_1), ("2", loc_a_2)],
        "locB": [("1", loc_b_1), ("2", loc_b_2)],
        "locC": [("1", loc_c_1), ("2", loc_c_2), ("3", loc_c_3), ("4", loc_c_4)],
        "locD": [("1", loc_d_1)],
        "locE": [("1", loc_e_1)],
        "locF": [("1", loc_f_1)],
    }
    loci = list(loci_alleles)
    flank = _seq(200, 1200)
    contig1 = (
        f"{flank}{loc_a_2}{flank}{_revcomp(loc_b_2)}{flank}"
        f"{loc_c_4}{flank}{loc_d_novel}{flank}"
    )
    contig2 = f"{flank}{loc_e_1[:280]}"
    genome = tmp_path / "sample.fna"
    genome.write_text(f">c1\n{contig1}\n>c2\n{contig2}\n", encoding="utf-8")

    cache_off = tmp_path / "cache_off"
    cache_on = tmp_path / "cache_on"
    _write_cached_scheme(cache_off, "parity_mlst", loci_alleles, [])
    _write_cached_scheme(cache_on, "parity_mlst", loci_alleles, [])

    monkeypatch.setenv("GMLST_CLUSTER_INDEX", "0")
    res_off = core.run_typing(
        [genome],
        "parity_mlst",
        backend,
        provider="pubmlst",
        scheme_type="mlst",
        cache_root=cache_off,
        threads=1,
    )[0]

    monkeypatch.setenv("GMLST_CLUSTER_INDEX", "1")
    with caplog.at_level(logging.WARNING):
        res_on = core.run_typing(
            [genome],
            "parity_mlst",
            backend,
            provider="pubmlst",
            scheme_type="mlst",
            cache_root=cache_on,
            threads=1,
        )[0]

    assert res_on.format_tsv_row(loci, detail=True) == res_off.format_tsv_row(
        loci, detail=True
    )
    assert res_on.locus_calls["locA"].allele_id == "2"
    assert res_on.locus_calls["locA"].call_type == "exact"
    assert res_on.locus_calls["locB"].allele_id == "2"
    assert res_on.locus_calls["locB"].call_type == "exact"
    assert res_on.locus_calls["locB"].best_match is not None
    assert res_on.locus_calls["locB"].best_match.strand == "-"
    assert res_on.locus_calls["locC"].allele_id == "4"
    assert res_on.locus_calls["locC"].call_type == "exact"
    assert res_on.locus_calls["locD"].call_type == "closest"
    assert res_on.locus_calls["locE"].call_type == "partial"
    assert res_on.locus_calls["locF"].call_type == "missing"


@pytest.mark.parametrize("backend", ("minimap2", "blastn"))
@pytest.mark.parametrize("count_same_copy", (False, True))
def test_clustered_parity_multicopy_and_paralogs(
    backend: str,
    count_same_copy: bool,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    required = ("minimap2",) if backend == "minimap2" else ("blastn", "makeblastdb")
    if not all(shutil.which(tool) for tool in required):
        pytest.skip(f"{backend} tool chain not on PATH")

    clear_scheme_load_memos()
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek_cache"))

    # All 3 alleles in locPara collapse into ONE cluster rep (locPara_1)
    p1 = _seq(301, 400)
    p2 = _mutate(p1, [25, 110, 260])
    p3 = _mutate(p1, [45, 180, 330])

    # Both alleles in locDup collapse into ONE cluster rep (locDup_1)
    d1 = _seq(302, 400)
    d2 = _mutate(d1, [30, 210])

    loci_alleles = {
        "locPara": [("1", p1), ("2", p2), ("3", p3)],
        "locDup": [("1", d1), ("2", d2)],
    }
    loci = list(loci_alleles)
    flank = _seq(303, 1500)
    # Two distinct paralogous alleles (p2 & p3) + two identical copies of d2
    contig = f"{flank}{p2}{flank}{p3}{flank}{d2}{flank}{d2}{flank}"
    genome = tmp_path / "multi.fna"
    genome.write_text(f">c1\n{contig}\n", encoding="utf-8")

    cache_off = tmp_path / "cache_off"
    cache_on = tmp_path / "cache_on"
    _write_cached_scheme(cache_off, "multi_mlst", loci_alleles, [])
    _write_cached_scheme(cache_on, "multi_mlst", loci_alleles, [])

    monkeypatch.setenv("GMLST_CLUSTER_INDEX", "0")
    res_off = core.run_typing(
        [genome],
        "multi_mlst",
        backend,
        provider="pubmlst",
        scheme_type="mlst",
        cache_root=cache_off,
        count_same_copy=count_same_copy,
    )[0]

    monkeypatch.setenv("GMLST_CLUSTER_INDEX", "1")
    res_on = core.run_typing(
        [genome],
        "multi_mlst",
        backend,
        provider="pubmlst",
        scheme_type="mlst",
        cache_root=cache_on,
        count_same_copy=count_same_copy,
    )[0]

    row_off = res_off.format_tsv_row(loci, count_same_copy=count_same_copy)
    row_on = res_on.format_tsv_row(loci, count_same_copy=count_same_copy)
    assert row_on == row_off
    assert res_on.locus_calls["locPara"].multiple_hits is True
    assert sorted(res_on.locus_calls["locPara"].allele_ids) == ["2", "3"]
    if backend == "blastn" and count_same_copy:
        assert res_on.locus_calls["locDup"].copy_count == 2


def test_clustered_parity_cgmlst_mode_skips_prodigal(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    if not shutil.which("minimap2"):
        pytest.skip("minimap2 not on PATH")

    clear_scheme_load_memos()
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek_cache"))

    loci_alleles: dict[str, list[tuple[str, str]]] = {}
    planted: list[str] = []
    flank = _seq(400, 1000)
    for idx in range(1, 5):
        locus = f"cg{idx:04d}"
        a1 = _seq(400 + idx, 450)
        a2 = _mutate(a1, [15, 180, 320])
        loci_alleles[locus] = [("1", a1), ("2", a2)]
        planted.append(a2 if idx % 2 == 0 else _revcomp(a2))

    # Add one missing locus cg0005
    loci_alleles["cg0005"] = [("1", _seq(499, 450))]

    contig = flank + flank.join(planted) + flank
    genome = tmp_path / "cg.fna"
    genome.write_text(f">c1\n{contig}\n", encoding="utf-8")

    cache_on = tmp_path / "cache_cg_on"
    _write_cached_scheme(cache_on, "mini_cg", loci_alleles, [], scheme_type="cgmlst")

    def _forbid_cds(*_args, **_kwargs):
        raise AssertionError("Prodigal CDS prediction should not run in default mode")

    monkeypatch.setattr(core, "_resolve_cgmlst_cds_training_file", _forbid_cds)
    monkeypatch.setattr(core, "_resolve_exact_cds_matches", _forbid_cds)
    monkeypatch.setenv("GMLST_CLUSTER_INDEX", "1")

    res = core.run_typing(
        [genome],
        "mini_cg",
        "minimap2",
        provider="pubmlst",
        scheme_type="cgmlst",
        cache_root=cache_on,
    )[0]

    for idx in range(1, 5):
        call = res.locus_calls[f"cg{idx:04d}"]
        assert call.call_type == "exact"
        assert call.allele_id == "2"
    assert res.locus_calls["cg0005"].call_type == "missing"


def test_clustered_short_201bp_paralog_rescued_by_min_dp_score(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
) -> None:
    """Short 201bp loci with 1 SNP from their rep score <200 in asm5 (-s 40 rescues)."""
    if not shutil.which("minimap2"):
        pytest.skip("minimap2 not on PATH")

    clear_scheme_load_memos()
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek_cache"))
    monkeypatch.setenv("GMLST_CLUSTER_INDEX", "1")

    # rep 1 and allele 2 (201 bp, 1 SNP at pos 193 -> DP score 193 < 200 in asm5)
    # plus divergent rep 3 (201 bp) + allele 4 (1 SNP at pos 193 from rep 3)
    a1 = _seq(501, 201)
    a2 = _mutate(a1, [193])
    a3 = _seq(502, 201)
    a4 = _mutate(a3, [193])

    flank = _seq(503, 1500)
    genome = tmp_path / "short201.fna"
    genome.write_text(
        f">c1\n{flank}{a1}{flank}\n>c2\n{flank}{_revcomp(a4)}{flank}\n",
        encoding="utf-8",
    )

    cache_root = tmp_path / "cache_short"
    _write_cached_scheme(
        cache_root,
        "short_cg",
        {"shortLoc": [("1", a1), ("2", a2), ("3", a3), ("4", a4)]},
        [],
        scheme_type="cgmlst",
    )

    with caplog.at_level(logging.WARNING):
        res = core.run_typing(
            [genome],
            "short_cg",
            "minimap2",
            provider="pubmlst",
            scheme_type="cgmlst",
            cache_root=cache_root,
        )[0]

    call = res.locus_calls["shortLoc"]
    assert call.multiple_hits is True
    assert sorted(call.allele_ids) == ["1", "4"]


def test_cluster_rep_offsets_and_subset_slicing(tmp_path: Path) -> None:
    from gmlst.core.cluster_typing import (
        _load_or_build_rep_offsets,
        _write_subset_representatives,
    )

    reps_fa = tmp_path / "alleles.fasta"
    reps_fa.write_text(
        ">locA_1\nAAAA\n>locA_2\nAAAT\n>locB_1\nCCCC\n>locC_1\nGGGG\n",
        encoding="utf-8",
    )
    offsets = _load_or_build_rep_offsets(reps_fa)
    assert set(offsets) == {"locA", "locB", "locC"}
    assert (tmp_path / "reps_offsets.json").is_file()

    sub_fa = tmp_path / "sub.fasta"
    n_written = _write_subset_representatives(
        reps_fa, offsets, ["locA", "locC"], sub_fa
    )
    assert n_written == 2
    assert sub_fa.read_text(encoding="utf-8") == (
        ">locA_1\nAAAA\n>locA_2\nAAAT\n>locC_1\nGGGG\n"
    )


def test_cluster_stage0_cds_exact_hash_skips_multicopy_loci(
    tmp_path: Path,
) -> None:
    from types import SimpleNamespace

    import xxhash

    from gmlst.core.cluster_index import ClusteredSchemeIndex
    from gmlst.core.cluster_typing import _resolve_cds_exact_matches
    from gmlst.core.gene_predictor import PredictedGene

    s1 = "ATG" + "GCT" * 30 + "TAA"
    s2 = "ATG" + "CGA" * 30 + "TAG"
    idx = ClusteredSchemeIndex(
        index_dir=tmp_path,
        locus_hashes={
            "loc1": {xxhash.xxh3_128_digest(s1.encode("ascii")): ("7",)},
            "locDup": {xxhash.xxh3_128_digest(s2.encode("ascii")): ("3",)},
        },
        locus_lengths={"loc1": (len(s1),), "locDup": (len(s2),)},
        total_alleles=2,
        representative_alleles=2,
    )

    fake_genes = [
        PredictedGene("s", "g1", s1, contig_id="c1", start=10, end=105, strand="+"),
        PredictedGene("s", "g2", s2, contig_id="c1", start=200, end=295, strand="+"),
        PredictedGene("s", "g3", s2, contig_id="c2", start=300, end=395, strand="-"),
    ]
    fake_core = SimpleNamespace(
        _exact_hash_prefilter_flag=lambda: None,
        _predict_cds_genes=lambda *_a, **_k: fake_genes,
    )
    ctx = SimpleNamespace(
        core=fake_core,
        count_same_copy=False,
        cds_prediction_mode="single",
        cds_training_file=None,
        cds_closed_ends=False,
    )

    exact = _resolve_cds_exact_matches(
        ctx=ctx,
        sample_path=tmp_path / "dummy.fna",
        cluster_index=idx,
        loci=["loc1", "locDup"],
        backend="minimap2",
    )
    # Single-copy loc1 resolves cleanly; multi-copy locDup falls back to Stage 1/2
    assert list(exact) == ["loc1"]
    assert exact["loc1"].allele_id == "7"
    assert exact["loc1"].query_contig == "c1"
    assert exact["loc1"].query_start == 9
    assert exact["loc1"].query_end == 105


def test_cluster_hash_store_v2_roundtrip_and_v1_sidecar_upgrade(
    tmp_path: Path,
) -> None:
    import xxhash

    from gmlst.core.cluster_hash_store import MmapClusterHashStore
    from gmlst.core.cluster_index import (
        _read_exact_hashes_bin,
        _write_exact_hashes_bin,
    )

    d_int = xxhash.xxh3_128_digest(b"AAAA")
    d_zero = xxhash.xxh3_128_digest(b"CCCC")
    d_alpha = xxhash.xxh3_128_digest(b"GGGG")
    d_multi = xxhash.xxh3_128_digest(b"TTTT")
    d_miss = xxhash.xxh3_128_digest(b"ACGT")

    hashes = {
        "locA": {
            d_int: ("42",),
            d_zero: ("007",),
            d_alpha: ("new_1",),
            d_multi: ("9", "10"),
        },
        "locEmpty": {},
    }
    lengths = {"locA": (4,), "locEmpty": ()}
    v1_path = tmp_path / "exact_hashes.bin"
    _write_exact_hashes_bin(v1_path, hashes, lengths, 5, 2)

    loaded = _read_exact_hashes_bin(v1_path, tmp_path)
    assert isinstance(loaded.locus_hashes, MmapClusterHashStore)
    assert (tmp_path / "exact_hashes.v2.bin").is_file()
    assert loaded.locus_hashes["locA"].get(d_int) == ("42",)
    assert loaded.locus_hashes["locA"].get(d_zero) == ("007",)
    assert loaded.locus_hashes["locA"].get(d_alpha) == ("new_1",)
    assert loaded.locus_hashes["locA"].get(d_multi) == ("9", "10")
    assert loaded.locus_hashes["locA"].get(d_miss) is None
    assert len(loaded.locus_hashes["locEmpty"]) == 0
    assert loaded.locus_hashes == hashes

    # Second load hits sidecar directly
    reloaded = _read_exact_hashes_bin(v1_path, tmp_path)
    assert reloaded == loaded

    # Exercise zero-copy mmap path explicitly
    from gmlst.core.cluster_hash_store import open_exact_hashes_v2

    mm_store, mm_lengths, mm_total, mm_reps = open_exact_hashes_v2(
        tmp_path / "exact_hashes.v2.bin",
        mmap_threshold_bytes=0,
    )
    try:
        assert mm_total == 5
        assert mm_reps == 2
        assert mm_lengths == lengths
        assert mm_store["locA"].get(d_int) == ("42",)
        assert mm_store["locA"].get(d_multi) == ("9", "10")
        assert mm_store == hashes
    finally:
        mm_store.close()


def test_chunked_align_partitions_by_byte_budget_and_merges_losslessly(
    tmp_path: Path,
) -> None:
    from gmlst.aligners.base import AlignmentResult, AlleleMatch
    from gmlst.core.chunked_align import (
        align_targeted_fastas_chunked,
        partition_locus_fastas,
    )

    f1 = tmp_path / "l1.tfa"
    f2 = tmp_path / "l2.tfa"
    f3 = tmp_path / "l3.tfa"
    f1.write_text(">l1_1\n" + "A" * 60 + "\n", encoding="utf-8")
    f2.write_text(">l2_1\n" + "C" * 60 + "\n", encoding="utf-8")
    f3.write_text(">l3_1\n" + "G" * 60 + "\n", encoding="utf-8")

    pairs = [("l1", f1), ("l2", f2), ("l3", f3)]
    chunks = partition_locus_fastas(pairs, max_chunk_bytes=100)
    assert len(chunks) == 3
    assert [locs for locs, _ in chunks] == [["l1"], ["l2"], ["l3"]]

    seen_calls: list[list[str]] = []

    class _FakeAligner:
        name = "minimap2"

        def align(self, sample_source, index_path, loci, input_type):
            seen_calls.append(list(loci))
            matches = [
                AlleleMatch(
                    locus=loc,
                    allele_id="1",
                    identity=100.0,
                    coverage=1.0,
                    alignment_length=60,
                    allele_length=60,
                    strand="+",
                )
                for loc in loci
                if loc != "l2"
            ]
            failed = [loc for loc in loci if loc == "l2"]
            return AlignmentResult(
                sample_id="s1",
                matches=matches,
                failed_loci=failed,
                backend="minimap2",
                runtime_seconds=0.5,
            )

    def _merge(fastas: list[Path], out: Path) -> None:
        out.write_text("".join(p.read_text(encoding="utf-8") for p in fastas))

    aln, _ = align_targeted_fastas_chunked(
        aligner=_FakeAligner(),
        backend="minimap2",
        sample_source=tmp_path / "sample.fna",
        sample_id="s1",
        sample_input_type="fasta",
        loci=["l1", "l2", "l3"],
        targeted_fastas=[f1, f2, f3],
        locus_fastas=pairs,
        temp_prefix="test_chunk_",
        write_merged_fasta_fn=_merge,
        max_chunk_bytes=100,
    )
    assert seen_calls == [["l1"], ["l2"], ["l3"]]
    assert [m.locus for m in aln.matches] == ["l1", "l3"]
    assert aln.failed_loci == ["l2"]
    assert aln.runtime_seconds == pytest.approx(1.5)


def test_cluster_stage0_retains_identical_sequence_multi_id_exact_hits(
    tmp_path: Path,
) -> None:
    from types import SimpleNamespace

    import xxhash

    from gmlst.aligners.base import AlleleMatch
    from gmlst.core.cluster_index import ClusteredSchemeIndex
    from gmlst.core.cluster_stage0 import resolve_cds_exact_matches
    from gmlst.core.gene_predictor import PredictedGene

    seq = "ATG" + "GCT" * 40 + "TAA"
    idx = ClusteredSchemeIndex(
        index_dir=tmp_path,
        locus_hashes={
            "locMulti": {
                xxhash.xxh3_128_digest(seq.encode("ascii")): ("1", "213", "441")
            }
        },
        locus_lengths={"locMulti": (len(seq),)},
        total_alleles=3,
        representative_alleles=1,
    )
    fake_genes = [
        PredictedGene(
            "s",
            "g1",
            seq,
            contig_id="c1",
            start=10,
            end=10 + len(seq) - 1,
            strand="+",
        )
    ]
    ctx = SimpleNamespace(
        core=SimpleNamespace(
            _exact_hash_prefilter_flag=lambda: None,
            _predict_cds_genes=lambda *_a, **_k: fake_genes,
        ),
        count_same_copy=False,
        cds_prediction_mode="single",
        cds_training_file=None,
        cds_closed_ends=False,
    )
    extra: list[AlleleMatch] = []
    exact = resolve_cds_exact_matches(
        ctx=ctx,
        sample_path=tmp_path / "dummy.fna",
        cluster_index=idx,
        loci=["locMulti"],
        backend="minimap2",
        extra_matches_out=extra,
    )
    assert list(exact) == ["locMulti"]
    assert exact["locMulti"].allele_id == "1"
    assert exact["locMulti"].query_start == 9
    assert exact["locMulti"].query_end == 10 + len(seq) - 1
    assert [m.allele_id for m in extra] == ["213", "441"]
    assert all(m.query_start == 9 for m in extra)


def test_cluster_stage0_one_based_coordinates_match_backends_and_cds_index(
    tmp_path: Path,
) -> None:
    from types import SimpleNamespace

    import xxhash

    from gmlst.calling.allele import LocusCall
    from gmlst.calling.chew_inferred import CdsIntervalIndex
    from gmlst.core.cluster_index import ClusteredSchemeIndex
    from gmlst.core.cluster_stage0 import resolve_cds_exact_matches
    from gmlst.core.gene_predictor import PredictedGene

    s1 = "ATG" + "GCT" * 30 + "TAA"
    s2 = "ATG" + "CGA" * 30 + "TAG"
    idx = ClusteredSchemeIndex(
        index_dir=tmp_path,
        locus_hashes={
            "loc1": {xxhash.xxh3_128_digest(s1.encode("ascii")): ("4",)},
            "loc2": {xxhash.xxh3_128_digest(s2.encode("ascii")): ("9",)},
        },
        locus_lengths={"loc1": (len(s1),), "loc2": (len(s2),)},
        total_alleles=2,
        representative_alleles=2,
    )
    genes = [
        PredictedGene(
            "s", "g1", s1, contig_id="c1", start=10, end=10 + len(s1) - 1, strand="+"
        ),
        PredictedGene("s", "g2", s2, contig_id="c2", start=1, end=len(s2), strand="-"),
    ]
    ctx = SimpleNamespace(
        core=SimpleNamespace(
            _exact_hash_prefilter_flag=lambda: None,
            _predict_cds_genes=lambda *_a, **_k: genes,
        ),
        count_same_copy=False,
        cds_prediction_mode="single",
        cds_training_file=None,
        cds_closed_ends=False,
    )

    mm2_exact = resolve_cds_exact_matches(
        ctx=ctx,
        sample_path=tmp_path / "dummy.fna",
        cluster_index=idx,
        loci=["loc1", "loc2"],
        backend="minimap2",
    )
    assert mm2_exact["loc1"].query_start == 9
    assert mm2_exact["loc1"].query_end == 10 + len(s1) - 1
    assert mm2_exact["loc2"].query_start == 0
    assert mm2_exact["loc2"].query_end == len(s2)

    cds_index = CdsIntervalIndex(genes)
    for locus, match in mm2_exact.items():
        call = LocusCall(
            locus=locus,
            allele_id=match.allele_id,
            call_type="exact",
            confidence=1.0,
            best_match=match,
        )
        assert cds_index.has_exact_span(call) is True

    blast_exact = resolve_cds_exact_matches(
        ctx=ctx,
        sample_path=tmp_path / "dummy.fna",
        cluster_index=idx,
        loci=["loc1", "loc2"],
        backend="blastn",
    )
    assert blast_exact["loc1"].query_start == 10
    assert blast_exact["loc1"].query_end == 10 + len(s1) - 1
    assert blast_exact["loc2"].query_start == 1
    assert blast_exact["loc2"].query_end == len(s2)


def test_cluster_stage1_indel_length_probe_rescues_shorter_exact_allele(
    tmp_path: Path,
) -> None:
    import xxhash

    from gmlst.aligners.base import AlignmentResult, AlleleMatch
    from gmlst.core.cluster_index import ClusteredSchemeIndex
    from gmlst.core.cluster_stage1 import resolve_stage1_exact_matches

    allele_short = _seq(701, 198)
    flank = _seq(702, 100)
    genome = tmp_path / "g.fna"
    genome.write_text(f">c1\n{flank}{allele_short}{flank}\n", encoding="utf-8")

    idx = ClusteredSchemeIndex(
        index_dir=tmp_path,
        locus_hashes={
            "locIndel": {
                xxhash.xxh3_128_digest(allele_short.encode("ascii")): ("1",),
            }
        },
        locus_lengths={"locIndel": (198, 207)},
        total_alleles=2,
        representative_alleles=1,
    )
    # Simulate a 207bp rep aligning across the 198bp allele with terminal clips
    frag = AlleleMatch(
        locus="locIndel",
        allele_id="229",
        identity=96.0,
        coverage=0.95,
        strand="+",
        alignment_length=198,
        query_contig="c1",
        query_contig_length=398,
        query_start=100,
        query_end=298,
        allele_length=207,
        allele_start=2,
        allele_end=203,
    )
    stage1_aln = AlignmentResult(
        sample_id="g",
        matches=[frag],
        fragments=[frag],
        failed_loci=[],
        backend="minimap2",
    )
    extra: list[AlleleMatch] = []
    exact, stage2 = resolve_stage1_exact_matches(
        stage1_aln=stage1_aln,
        cluster_index=idx,
        sample_path=genome,
        loci=["locIndel"],
        backend="minimap2",
        scheme_type="cgmlst",
        extra_matches_out=extra,
    )
    assert stage2 == []
    assert list(exact) == ["locIndel"]
    assert exact["locIndel"].allele_id == "1"
    assert exact["locIndel"].alignment_length == 198


def test_ultrafast_stage1_reuse_caps_non_cigar_identity_below_exact() -> None:
    from gmlst.aligners.base import AlignmentResult, AlleleMatch
    from gmlst.core.cluster_typing import _reuse_stage1_for_ultrafast

    m_full = AlleleMatch(
        locus="locA",
        allele_id="1",
        identity=100.0,
        coverage=1.0,
        score=100.0,
        alignment_length=400,
    )
    m_other = AlleleMatch(
        locus="locB",
        allele_id="2",
        identity=98.2,
        coverage=1.0,
        score=98.2,
        alignment_length=400,
    )
    aln = AlignmentResult(
        sample_id="s1",
        matches=[m_full, m_other],
        fragments=[m_full, m_other],
        failed_loci=[],
        backend="minimap2",
    )
    reused = _reuse_stage1_for_ultrafast(
        stage1_aln=aln,
        stage2_loci=["locA", "locC"],
        stage1_emitted_cigar=False,
    )
    assert len(reused.matches) == 1
    assert reused.matches[0].locus == "locA"
    assert reused.matches[0].identity == pytest.approx(99.9)
    assert reused.failed_loci == ["locC"]


def test_balanced_selective_rescue_picks_boundary_loci_only() -> None:
    from gmlst.aligners.base import AlignmentResult, AlleleMatch
    from gmlst.core.cluster_typing import (
        _merge_selective_rescue,
        _select_balanced_rescue_loci,
    )

    clean_novel = AlleleMatch(
        locus="locClean",
        allele_id="1",
        identity=99.4,
        coverage=1.0,
        score=99.4,
        alignment_length=500,
    )
    partial_hit = AlleleMatch(
        locus="locPartial",
        allele_id="2",
        identity=99.0,
        coverage=0.80,
        score=79.2,
        alignment_length=400,
    )
    div_hit = AlleleMatch(
        locus="locDiv",
        allele_id="3",
        identity=97.0,
        coverage=1.0,
        score=97.0,
        alignment_length=500,
    )
    rep_aln = AlignmentResult(
        sample_id="s1",
        matches=[clean_novel, partial_hit, div_hit],
        fragments=[],
        failed_loci=["locMiss"],
        backend="minimap2",
    )
    selected = _select_balanced_rescue_loci(
        rep_aln=rep_aln,
        stage2_loci=["locClean", "locPartial", "locDiv", "locMiss"],
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
        min_join_overlap=10,
    )
    assert selected == ["locMiss", "locPartial", "locDiv"]

    rescue_match = AlleleMatch(
        locus="locPartial",
        allele_id="99",
        identity=100.0,
        coverage=1.0,
        score=100.0,
        alignment_length=500,
    )
    merged = _merge_selective_rescue(
        rep_aln,
        AlignmentResult(
            sample_id="s1",
            matches=[rescue_match],
            fragments=[],
            failed_loci=["locMiss"],
            backend="minimap2",
        ),
        selected,
    )
    assert {m.locus: m.allele_id for m in merged.matches} == {
        "locClean": "1",
        "locPartial": "99",
    }
    assert merged.failed_loci == ["locMiss"]


# ---------------------------------------------------------------------------
# Wave 2 W2-A tests: V3 global lookup, Stage-0 parity, dedup/parallel, flock
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("threshold", [0, 10**9])
def test_cluster_hash_store_v3_global_lookup_and_v2_backward_compat(
    tmp_path: Path,
    threshold: int,
) -> None:
    import struct

    from gmlst.core.cluster_hash_store import (
        _BINARY_MAGIC_V3,
        _GLOBAL_DIR_BYTES,
        _GLOBAL_REC_SIZE,
        _HEADER_V3_STRUCT,
        MmapClusterHashStore,
        MmapGlobalLocusTable,
        open_exact_hashes_v3,
        write_exact_hashes_v2,
        write_exact_hashes_v3,
    )
    from gmlst.core.cluster_index import _read_exact_hashes_bin

    # Craft digests that intentionally share the same 16-bit prefix (0xAB, 0xCD)
    # and 64-bit d_hi (0xABCD00...) to exercise prefix-bounded binary search,
    # reverse-locus d_lo tie resolution, multi-locus collisions, and misses.
    d_b_first = b"\xab\xcd" + b"\x00" * 13 + b"\x00"
    d_p0 = b"\xab\xcd" + b"\x00" * 13 + b"\x01"
    d_shared = b"\xab\xcd" + b"\x00" * 13 + b"\x05"
    d_p2 = b"\xab\xcd" + b"\x00" * 13 + b"\x09"
    d_between = b"\xab\xcd" + b"\x00" * 13 + b"\x03"
    d_before = b"\xab\xcc" + b"\xff" * 14
    d_after = b"\xab\xcd" + b"\xff" * 14
    d_other = b"\x12\x34" + b"\x56" * 14
    d_empty_bucket = b"\xfe\xdc" + b"\x00" * 14

    hashes = {
        "locA": {
            d_p0: ("42",),
            d_shared: ("007",),
        },
        "locEmpty": {},
        "locB": {
            d_b_first: ("3",),
            d_shared: ("9", "10"),
            d_p2: ("new_1",),
            d_other: ("77",),
        },
    }
    lengths = {"locA": (100,), "locEmpty": (), "locB": (100, 120)}

    v3_path = tmp_path / f"v3_{threshold}.bin"
    write_exact_hashes_v3(v3_path, hashes, lengths, 7, 3)

    store, out_lengths, out_total, out_reps = open_exact_hashes_v3(
        v3_path,
        mmap_threshold_bytes=threshold,
    )
    locus_a_view = store["locA"]
    try:
        assert isinstance(store, MmapClusterHashStore)
        assert isinstance(locus_a_view, MmapGlobalLocusTable)
        assert store.has_global_index is True
        assert out_lengths == lengths
        assert out_total == 7
        assert out_reps == 3
        assert store == hashes
        assert locus_a_view[d_p0] == ("42",)
        assert locus_a_view[d_shared] == ("007",)
        assert d_p0 in locus_a_view
        assert d_p2 not in locus_a_view
        assert 123 not in locus_a_view
        with pytest.raises(KeyError):
            _ = locus_a_view[d_p2]
        assert list(store["locEmpty"]) == []
        assert len(store["locB"]) == 4
        assert store.lookup_global_digest(d_b_first) == [("locB", ("3",))]
        assert store.lookup_global_digest(d_p0) == [("locA", ("42",))]
        assert store.lookup_global_digest(d_shared) == [
            ("locA", ("007",)),
            ("locB", ("9", "10")),
        ]
        assert store.lookup_global_digest(d_p2) == [("locB", ("new_1",))]
        assert store.lookup_global_digest(d_other) == [("locB", ("77",))]
        raw_ba: Any = bytearray(d_other)
        assert store.lookup_global_digest(raw_ba) == [("locB", ("77",))]
        assert store.lookup_global_digest(d_between) == []
        assert store.lookup_global_digest(d_before) == []
        assert store.lookup_global_digest(d_after) == []
        assert store.lookup_global_digest(d_empty_bucket) == []
        assert store.lookup_global_digest(b"too_short") == []
    finally:
        store.close()

    with pytest.raises(ValueError, match="closed"):
        store.lookup_global_digest(d_p0)
    with pytest.raises(ValueError, match="closed"):
        locus_a_view.get(d_p0)

    # Empty V3 store works cleanly
    empty_v3 = tmp_path / f"empty_v3_{threshold}.bin"
    write_exact_hashes_v3(empty_v3, {"locEmpty": {}}, {"locEmpty": ()}, 0, 0)
    empty_store, _, _, _ = open_exact_hashes_v3(
        empty_v3,
        mmap_threshold_bytes=threshold,
    )
    try:
        assert empty_store.has_global_index is True
        assert empty_store.lookup_global_digest(d_p0) == []
    finally:
        empty_store.close()

    # Corrupt V3 prefix-directory endpoint is rejected on open
    bad_v3 = tmp_path / f"bad_v3_{threshold}.bin"
    hdr_size = len(_BINARY_MAGIC_V3) + _HEADER_V3_STRUCT.size
    bad_dir = bytearray(_GLOBAL_DIR_BYTES)
    struct.pack_into("<I", bad_dir, 0, 1)  # first_idx must be 0
    bad_v3.write_bytes(
        _BINARY_MAGIC_V3
        + _HEADER_V3_STRUCT.pack(
            0, 0, 0, hdr_size, hdr_size, hdr_size, hdr_size + _GLOBAL_DIR_BYTES, 0
        )
        + bytes(bad_dir)
    )
    with pytest.raises(ValueError, match="endpoints"):
        open_exact_hashes_v3(bad_v3, mmap_threshold_bytes=threshold)

    # V2 backward compatibility: loads cleanly without global index, matches V3
    v2_path = tmp_path / f"v2_{threshold}.bin"
    write_exact_hashes_v2(v2_path, hashes, lengths, 7, 3)
    # Single-table V3 omits V2's duplicate per-locus entry section.
    assert (
        v3_path.stat().st_size
        < v2_path.stat().st_size + _GLOBAL_DIR_BYTES + 6 * _GLOBAL_REC_SIZE
    )
    v2_idx = _read_exact_hashes_bin(v2_path, tmp_path)
    v3_idx = _read_exact_hashes_bin(v3_path, tmp_path)
    assert v2_idx.has_global_digest_index is False
    assert v3_idx.has_global_digest_index is True
    assert v2_idx == v3_idx
    with pytest.raises(ValueError, match="not available"):
        v2_idx.lookup_global_digest(d_p0)


def test_cluster_stage0_global_lookup_parity_with_per_locus_fallback(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from types import SimpleNamespace

    import xxhash

    from gmlst.aligners.base import AlleleMatch
    from gmlst.core import cluster_stage0
    from gmlst.core.cluster_hash_store import (
        write_exact_hashes_v2,
        write_exact_hashes_v3,
    )
    from gmlst.core.cluster_index import _read_exact_hashes_bin
    from gmlst.core.gene_predictor import PredictedGene

    s1 = "ATG" + "GCT" * 30 + "TAA"
    s_multi = "ATG" + "CGA" * 30 + "TAG"
    s_shared = "ATG" + "TTA" * 30 + "TGA"
    s_dup = "ATG" + "CCA" * 30 + "TAA"
    s_excl = "ATG" + "GGA" * 30 + "TAA"
    s_miss = "ATG" + "AAA" * 30 + "TAA"

    hashes = {
        "loc1": {xxhash.xxh3_128_digest(s1.encode()): ("7",)},
        "locMulti": {xxhash.xxh3_128_digest(s_multi.encode()): ("1", "22")},
        "locSharedA": {xxhash.xxh3_128_digest(s_shared.encode()): ("3",)},
        "locSharedB": {xxhash.xxh3_128_digest(s_shared.encode()): ("8",)},
        "locDup": {xxhash.xxh3_128_digest(s_dup.encode()): ("5",)},
        "locExcluded": {xxhash.xxh3_128_digest(s_excl.encode()): ("9",)},
    }
    lengths = {loc: (len(s1),) for loc in hashes}

    v2_path = tmp_path / "exact_v2.bin"
    v3_path = tmp_path / "exact_v3.bin"
    write_exact_hashes_v2(v2_path, hashes, lengths, 7, 6)
    write_exact_hashes_v3(v3_path, hashes, lengths, 7, 6)
    v2_idx = _read_exact_hashes_bin(v2_path, tmp_path)
    v3_idx = _read_exact_hashes_bin(v3_path, tmp_path)

    genes = [
        PredictedGene("s", "g0", "", contig_id="c1", start=1, end=1, strand="+"),
        PredictedGene(
            "s", "g1", s1.lower(), contig_id="c1", start=10, end=105, strand="+"
        ),
        PredictedGene(
            "s", "g2", s_multi, contig_id="c1", start=200, end=295, strand="-"
        ),
        PredictedGene(
            "s", "g3", s_shared, contig_id="c1", start=400, end=495, strand="+"
        ),
        PredictedGene("s", "g4", s_dup, contig_id="c1", start=600, end=695, strand="+"),
        PredictedGene("s", "g5", s_dup, contig_id="c2", start=10, end=105, strand="-"),
        PredictedGene(
            "s", "g6", s_excl, contig_id="c2", start=200, end=295, strand="+"
        ),
        PredictedGene(
            "s", "g7", s_miss, contig_id="c2", start=400, end=495, strand="+"
        ),
    ]
    ctx = SimpleNamespace(
        core=SimpleNamespace(
            _exact_hash_prefilter_flag=lambda: None,
            _predict_cds_genes=lambda *_a, **_k: genes,
        ),
        count_same_copy=False,
        cds_prediction_mode="single",
        cds_training_file=None,
        cds_closed_ends=False,
    )
    req_loci = ["loc1", "locMulti", "locSharedA", "locSharedB", "locDup"]

    extra_v2: list[AlleleMatch] = []
    exact_v2 = cluster_stage0.resolve_cds_exact_matches(
        ctx=ctx,
        sample_path=tmp_path / "sample.fna",
        cluster_index=v2_idx,
        loci=req_loci,
        backend="minimap2",
        extra_matches_out=extra_v2,
    )

    # Confirm V3 global lookup never invokes per-locus length_to_loci fallback
    def _forbid_len_to_loci(_idx: object) -> dict[int, tuple[str, ...]]:
        raise AssertionError("V3 global path must not call length_to_loci")

    monkeypatch.setattr(cluster_stage0, "length_to_loci", _forbid_len_to_loci)
    extra_v3: list[AlleleMatch] = []
    exact_v3 = cluster_stage0.resolve_cds_exact_matches(
        ctx=ctx,
        sample_path=tmp_path / "sample.fna",
        cluster_index=v3_idx,
        loci=req_loci,
        backend="minimap2",
        extra_matches_out=extra_v3,
    )

    assert exact_v3 == exact_v2
    assert extra_v3 == extra_v2
    # the two identical copies of locDup are reported with their copy count
    # and the locus still goes to the alignment stages
    assert set(exact_v3) == {"loc1", "locMulti", "locSharedA", "locSharedB"}
    assert sorted(m.allele_id for m in extra_v3) == ["22", "5"]
    dup = next(m for m in extra_v3 if m.allele_id == "5")
    assert dup.copy_count == 2 and dup.locus == "locDup"


def test_cluster_index_build_dedup_parallel_determinism(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import os

    from gmlst.core import cluster_index as ci_mod

    clear_scheme_load_memos()
    allele_files: dict[str, Path] = {}
    for idx in range(6):
        locus = f"loc{idx:02d}"
        base = _seq(800 + idx, 300)
        alt = _mutate(base, [5, 100, 250])
        div = _mutate(base, list(range(0, 300, 6)))
        # Include repeated identical sequences under distinct allele IDs
        records = [
            ("1", base),
            ("2", base),
            ("3", alt),
            ("4", alt),
            ("5", base),
            ("6", div),
            ("7", div),
        ]
        tfa = tmp_path / f"{locus}.tfa"
        tfa.write_text(
            "".join(f">{locus}_{aid}\n{seq}\n" for aid, seq in records),
            encoding="utf-8",
        )
        allele_files[locus] = tfa

    orig_cluster_group = ci_mod._cluster_equal_length_group
    seen_group_sizes: list[int] = []

    def _recording_cluster_group(
        group: list[tuple[str, str]],
        length: int,
        max_mismatch_ratio: float,
    ) -> list[tuple[str, str]]:
        # Identical sequences must be deduplicated before greedy clustering
        seqs = [seq for _, seq in group]
        assert len(seqs) == len(set(seqs))
        seen_group_sizes.append(len(group))
        return orig_cluster_group(group, length, max_mismatch_ratio)

    monkeypatch.setattr(ci_mod, "_cluster_equal_length_group", _recording_cluster_group)

    log = logging.getLogger(__name__)
    dir_seq = tmp_path / "idx_seq"
    dir_par = tmp_path / "idx_par"

    monkeypatch.setattr(os, "cpu_count", lambda: 1)
    idx_seq = load_or_build_cluster_index_impl(
        allele_files=allele_files,
        index_dir=dir_seq,
        force_reindex=True,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=log,
    )

    monkeypatch.setattr(os, "cpu_count", lambda: 4)
    idx_par = load_or_build_cluster_index_impl(
        allele_files=allele_files,
        index_dir=dir_par,
        force_reindex=True,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=log,
    )

    # 7 raw alleles per locus -> 3 unique sequences passed into clustering
    assert seen_group_sizes == [3] * 12
    assert idx_seq.total_alleles == 42
    assert idx_par.total_alleles == 42
    assert idx_seq.representative_alleles == idx_par.representative_alleles == 12
    assert (dir_seq / "alleles.fasta").read_bytes() == (
        dir_par / "alleles.fasta"
    ).read_bytes()
    assert (dir_seq / "exact_hashes.bin").read_bytes() == (
        dir_par / "exact_hashes.bin"
    ).read_bytes()
    offsets_seq = json.loads((dir_seq / "reps_offsets.json").read_text())["offsets"]
    offsets_par = json.loads((dir_par / "reps_offsets.json").read_text())["offsets"]
    assert offsets_seq == offsets_par
    assert idx_par.has_global_digest_index is True


def test_cluster_index_build_flock_serializes_and_degrades_gracefully(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import threading
    import time
    from concurrent.futures import ThreadPoolExecutor

    from gmlst.core import cluster_index as ci_mod

    clear_scheme_load_memos()
    tfa = tmp_path / "loc.tfa"
    tfa.write_text(">loc_1\n" + _seq(901, 240) + "\n", encoding="utf-8")
    idx_dir = tmp_path / "clustered_locked"
    log = logging.getLogger(__name__)

    orig_build = ci_mod._build_and_persist_cluster_index
    state_lock = threading.Lock()
    active = 0
    max_active = 0
    builds = 0
    barrier = threading.Barrier(4)

    def _slow_build(**kwargs: Any) -> ci_mod.ClusteredSchemeIndex:
        nonlocal active, max_active, builds
        with state_lock:
            active += 1
            max_active = max(max_active, active)
            builds += 1
        try:
            time.sleep(0.05)
            return orig_build(**kwargs)
        finally:
            with state_lock:
                active -= 1

    monkeypatch.setattr(ci_mod, "_build_and_persist_cluster_index", _slow_build)

    def _worker() -> ci_mod.ClusteredSchemeIndex:
        barrier.wait()
        return load_or_build_cluster_index_impl(
            allele_files={"loc": tfa},
            index_dir=idx_dir,
            force_reindex=False,
            allele_files_fingerprint_fn=allele_files_fingerprint_impl,
            logger=log,
        )

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = [fut.result() for fut in [pool.submit(_worker) for _ in range(4)]]

    assert max_active == 1
    assert builds == 1
    assert all(res.total_alleles == 1 for res in results)
    assert (tmp_path / f".{idx_dir.name}.lock").is_file()
    assert not (idx_dir / f".{idx_dir.name}.lock").exists()

    # Graceful no-op when fcntl is unavailable
    monkeypatch.setattr(ci_mod, "_fcntl", None)
    clear_scheme_load_memos()
    idx_no_fcntl = tmp_path / "clustered_no_fcntl"
    built = load_or_build_cluster_index_impl(
        allele_files={"loc": tfa},
        index_dir=idx_no_fcntl,
        force_reindex=False,
        allele_files_fingerprint_fn=allele_files_fingerprint_impl,
        logger=log,
    )
    assert built.total_alleles == 1
    assert not (tmp_path / f".{idx_no_fcntl.name}.lock").exists()
