"""Unit tests covering chewBBACA length statistics, persistence, and lazy maps."""

from __future__ import annotations

import hashlib
import json
import os
from collections.abc import Iterable
from pathlib import Path

import pytest

import gmlst.calling.chew_metadata as cm
from gmlst.scheme_load_cache import clear_scheme_load_memos


@pytest.fixture(autouse=True)
def _reset_chew_memos() -> None:
    clear_scheme_load_memos()


def _write_locus_fasta(
    directory: Path,
    locus: str,
    records: list[tuple[str, str]],
) -> Path:
    path = directory / f"{locus}.tfa"
    lines: list[str] = []
    for header, seq in records:
        lines.append(f">{header}\n{seq}\n")
    path.write_text("".join(lines), encoding="utf-8")
    return path


def _make_fifty_locus_scheme(directory: Path, count: int = 50) -> dict[str, Path]:
    allele_files: dict[str, Path] = {}
    for idx in range(count):
        locus = f"LOC{idx:04d}"
        allele_files[locus] = _write_locus_fasta(
            directory,
            locus,
            [
                (f"{locus}_1", "ATG" * 10),
                (f"{locus}_2", "ATG" * 10),
                (f"{locus}_5", "ATG" * 12),
            ],
        )
    return allele_files


def test_lookup_allele_sequence_missing_locus_and_missing_file(
    tmp_path: Path,
) -> None:
    missing_file = tmp_path / "gone.tfa"
    allele_files = {"L1": missing_file}

    assert cm.lookup_allele_sequence(allele_files, "UNKNOWN", "1") is None
    assert cm.lookup_allele_sequence(allele_files, "L1", "1") is None


def test_lookup_allele_sequence_caches_hits_misses_and_evicts_lru(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    f1 = _write_locus_fasta(
        tmp_path,
        "L1",
        [("L1_1", "atgccc"), ("L1_2", "gggttt"), ("L1_3", "cccaaa")],
    )
    allele_files = {"L1": f1}
    reads = 0

    def _counting_iter(path: Path) -> Iterable[tuple[str, str]]:
        nonlocal reads
        reads += 1
        return cm.iter_fasta_records(path)

    monkeypatch.setattr(cm, "_CHEW_ALLELE_SEQ_MAX", 2)

    assert (
        cm.lookup_allele_sequence(
            allele_files, "L1", "1", iter_records_fn=_counting_iter
        )
        == "ATGCCC"
    )
    assert reads == 1
    # Cached hit does not re-read FASTA.
    assert (
        cm.lookup_allele_sequence(
            allele_files, "L1", "1", iter_records_fn=_counting_iter
        )
        == "ATGCCC"
    )
    assert reads == 1

    # Missing allele_id is also cached as None.
    assert (
        cm.lookup_allele_sequence(
            allele_files, "L1", "999", iter_records_fn=_counting_iter
        )
        is None
    )
    assert reads == 2
    assert (
        cm.lookup_allele_sequence(
            allele_files, "L1", "999", iter_records_fn=_counting_iter
        )
        is None
    )
    assert reads == 2

    # Refresh "1" so "999" becomes least recently used, then insert "2" to evict "999".
    assert (
        cm.lookup_allele_sequence(
            allele_files, "L1", "1", iter_records_fn=_counting_iter
        )
        == "ATGCCC"
    )
    assert (
        cm.lookup_allele_sequence(
            allele_files, "L1", "2", iter_records_fn=_counting_iter
        )
        == "GGGTTT"
    )
    assert reads == 3
    assert len(cm._CHEW_ALLELE_SEQ_CACHE) == 2

    # "999" was evicted so querying it triggers a fresh scan.
    assert (
        cm.lookup_allele_sequence(
            allele_files, "L1", "999", iter_records_fn=_counting_iter
        )
        is None
    )
    assert reads == 4


def test_lazy_allele_sequence_map_mapping_interface(tmp_path: Path) -> None:
    f1 = _write_locus_fasta(tmp_path, "L1", [("L1_1", "atgtaa")])
    seq_map = cm.LazyAlleleSequenceMap({"L1": f1})

    assert seq_map[("L1", "1")] == "ATGTAA"
    assert ("L1", "1") in seq_map
    assert ("L1", "2") not in seq_map
    assert seq_map.get(("L1", "2")) is None
    assert seq_map.get(("L1", "2"), "FALLBACK") == "FALLBACK"
    assert list(seq_map) == []
    assert len(seq_map) == 0

    with pytest.raises(KeyError):
        _ = seq_map[("L1", "2")]


def test_lazy_allele_hash_map_mapping_interface(tmp_path: Path) -> None:
    f1 = _write_locus_fasta(tmp_path, "L1", [("L1_1", "atgtaa")])
    hash_map = cm.LazyAlleleHashMap({"L1": f1})
    expected_hash = hashlib.sha256(b"ATGTAA").hexdigest()

    assert hash_map[("L1", "1")] == expected_hash
    assert ("L1", "1") in hash_map
    assert ("L1", "2") not in hash_map
    assert hash_map.get(("L1", "2")) is None
    assert hash_map.get(("L1", "2"), "MISSING") == "MISSING"
    assert list(hash_map) == []
    assert len(hash_map) == 0

    with pytest.raises(KeyError):
        _ = hash_map[("L1", "2")]


def test_stats_cache_path_threshold_and_fingerprint(tmp_path: Path) -> None:
    small = {f"L{i}": tmp_path / f"L{i}.tfa" for i in range(49)}
    assert cm._stats_cache_path(small) is None

    large = {f"L{i}": tmp_path / f"L{i}.tfa" for i in range(50)}
    expected = tmp_path / "pre_computed" / "chew_length_stats.json"
    assert cm._stats_cache_path(large) == expected

    key1 = (("L0", str(tmp_path / "L0.tfa"), 100, 12345),)
    key2 = (("L0", str(tmp_path / "L0.tfa"), 101, 12345),)
    fp1 = cm._stats_fingerprint(key1)
    fp2 = cm._stats_fingerprint(key2)
    assert len(fp1) == 32
    assert fp1 == cm._stats_fingerprint(key1)
    assert fp1 != fp2


def test_load_persisted_stats_validation_and_corrupt_cases(tmp_path: Path) -> None:
    cache_path = tmp_path / "pre_computed" / "chew_length_stats.json"
    fp = "deadbeef" * 4

    # Missing file
    assert cm._load_persisted_stats(cache_path, fp) is None

    cache_path.parent.mkdir(parents=True, exist_ok=True)

    # Wrong version
    cache_path.write_text(
        json.dumps({"version": 1, "fingerprint": fp, "stats": {}, "max_ids": {}}),
        encoding="utf-8",
    )
    assert cm._load_persisted_stats(cache_path, fp) is None

    # Wrong fingerprint
    cache_path.write_text(
        json.dumps(
            {
                "version": cm._STATS_CACHE_VERSION,
                "fingerprint": "0000",
                "stats": {},
                "max_ids": {},
            }
        ),
        encoding="utf-8",
    )
    assert cm._load_persisted_stats(cache_path, fp) is None

    # Non-dict stats/max_ids
    cache_path.write_text(
        json.dumps(
            {
                "version": cm._STATS_CACHE_VERSION,
                "fingerprint": fp,
                "stats": [],
                "max_ids": {},
            }
        ),
        encoding="utf-8",
    )
    assert cm._load_persisted_stats(cache_path, fp) is None

    # Truncated stats tuple triggers IndexError -> returns None
    cache_path.write_text(
        json.dumps(
            {
                "version": cm._STATS_CACHE_VERSION,
                "fingerprint": fp,
                "stats": {"L1": [10, 20]},
                "max_ids": {"L1": 1},
            }
        ),
        encoding="utf-8",
    )
    assert cm._load_persisted_stats(cache_path, fp) is None

    # Invalid JSON triggers ValueError -> returns None
    cache_path.write_text("{not-valid-json", encoding="utf-8")
    assert cm._load_persisted_stats(cache_path, fp) is None

    # Valid payload loads cleanly
    cache_path.write_text(
        json.dumps(
            {
                "version": cm._STATS_CACHE_VERSION,
                "fingerprint": fp,
                "stats": {"L1": [30, 30, 36]},
                "max_ids": {"L1": 5},
            }
        ),
        encoding="utf-8",
    )
    loaded = cm._load_persisted_stats(cache_path, fp)
    assert loaded == ({"L1": (30, 30, 36)}, {"L1": 5})


def test_save_persisted_stats_handles_oserror_and_cleans_temp_on_failure(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    cache_path = tmp_path / "pre_computed" / "chew_length_stats.json"
    fp = "abcd" * 8

    # OSError during replace (e.g. read-only directory) is swallowed cleanly.
    def _fail_replace(_src: Path, _dst: Path) -> None:
        raise OSError("read-only filesystem")

    monkeypatch.setattr(cm.os, "replace", _fail_replace)
    cm._save_persisted_stats(cache_path, fp, {"L1": (30, 30, 30)}, {"L1": 1})
    assert not cache_path.exists()
    assert list(cache_path.parent.iterdir()) == []

    # Non-OSError failure during json.dump unlinks temp file and propagates.
    monkeypatch.setattr(cm.os, "replace", os.replace)

    def _boom_dump(*_args: object, **_kwargs: object) -> None:
        raise RuntimeError("json serialization interrupted")

    monkeypatch.setattr(cm.json, "dump", _boom_dump)
    with pytest.raises(RuntimeError, match="json serialization interrupted"):
        cm._save_persisted_stats(cache_path, fp, {"L1": (30, 30, 30)}, {"L1": 1})
    assert list(cache_path.parent.iterdir()) == []


def test_load_chew_metadata_persists_and_reloads_from_disk_for_large_scheme(
    tmp_path: Path,
) -> None:
    allele_files = _make_fifty_locus_scheme(tmp_path, count=50)
    cache_path = tmp_path / "pre_computed" / "chew_length_stats.json"

    first_scans = 0

    def _scan_first(path: Path) -> Iterable[tuple[str, str]]:
        nonlocal first_scans
        first_scans += 1
        return cm.iter_fasta_records(path)

    stats, hash_map, seq_map = cm.load_chew_metadata(
        allele_files, iter_records_fn=_scan_first
    )
    assert first_scans == 50
    assert cache_path.is_file()
    assert stats["LOC0000"] == (30, 30, 36)
    assert seq_map[("LOC0000", "5")] == "ATG" * 12
    expected_hash = hashlib.sha256(("ATG" * 10).encode()).hexdigest()
    assert hash_map[("LOC0000", "1")] == expected_hash

    # Clear in-memory memos; second load must read persisted JSON without scanning.
    clear_scheme_load_memos()

    def _forbid_scan(_path: Path) -> Iterable[tuple[str, str]]:
        raise AssertionError("should have loaded persisted stats from disk")

    reloaded_stats, _, _ = cm.load_chew_metadata(
        allele_files, iter_records_fn=_forbid_scan
    )
    assert reloaded_stats == stats

    max_ids = cm.load_chew_max_allele_ids(allele_files, iter_records_fn=_forbid_scan)
    assert max_ids["LOC0000"] == 5
    assert max_ids["LOC0049"] == 5


def test_load_chew_max_allele_ids_mode_tiebreak_empty_and_non_numeric(
    tmp_path: Path,
) -> None:
    tied = _write_locus_fasta(
        tmp_path,
        "TIED",
        [("TIED_1", "A" * 30), ("TIED_2", "A" * 20), ("TIED_novel", "A" * 25)],
    )
    empty = _write_locus_fasta(tmp_path, "EMPTY", [])
    allele_files = {"TIED": tied, "EMPTY": empty}

    max_ids = cm.load_chew_max_allele_ids(allele_files)
    assert max_ids == {"TIED": 2, "EMPTY": 0}

    # Second call hits in-memory memo cache.
    assert cm.load_chew_max_allele_ids(allele_files) == {"TIED": 2, "EMPTY": 0}

    stats, _, _ = cm.load_chew_metadata(allele_files)
    # All three lengths (20, 25, 30) occur once; smallest (20) wins mode tie-break.
    assert stats["TIED"] == (20, 20, 30)
    assert "EMPTY" not in stats

    # Double-checked cache hit inside _load_chew_bundle returns cached bundle directly.
    key = cm._metadata_key(allele_files)
    cached_stats, cached_max = cm._load_chew_bundle(
        allele_files, key, cm.iter_fasta_records
    )
    assert cached_stats == stats
    assert cached_max == max_ids


def test_locus_cache_loads_all_alleles_once_and_evicts_by_byte_budget(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    f1 = _write_locus_fasta(
        tmp_path,
        "L1",
        [("L1_1", "atg" * 10), ("L1_2", "ggg" * 10), ("L1_3", "ccc" * 10)],
    )
    f2 = _write_locus_fasta(
        tmp_path,
        "L2",
        [("L2_1", "aaa" * 10), ("L2_2", "ttt" * 10), ("L2_3", "acg" * 10)],
    )
    f3 = _write_locus_fasta(
        tmp_path,
        "L3",
        [("L3_1", "cga" * 10), ("L3_2", "tac" * 10), ("L3_3", "gat" * 10)],
    )
    big = _write_locus_fasta(
        tmp_path,
        "BIG",
        [("BIG_1", "A" * 2000)],
    )
    allele_files = {"L1": f1, "L2": f2, "L3": f3, "BIG": big}

    real_iter = cm.iter_fasta_records
    read_counts: dict[Path, int] = {}

    def _counting_default_iter(path: Path) -> Iterable[tuple[str, str]]:
        read_counts[path] = read_counts.get(path, 0) + 1
        return real_iter(path)

    monkeypatch.setattr(cm, "iter_fasta_records", _counting_default_iter)

    # First lookup of L1 reads the entire locus once; other alleles and misses hit RAM.
    assert cm.lookup_allele_sequence(allele_files, "L1", "1") == "ATG" * 10
    assert cm.lookup_allele_sequence(allele_files, "L1", "2") == "GGG" * 10
    assert cm.lookup_allele_sequence(allele_files, "L1", "3") == "CCC" * 10
    assert cm.lookup_allele_sequence(allele_files, "L1", "999") is None
    assert read_counts[f1] == 1

    # Budget fits L1 + L2 (2 loci) but not 3 loci.
    one_locus_bytes = cm._CHEW_LOCUS_SEQS_CACHE.total_bytes
    assert one_locus_bytes > 0
    monkeypatch.setattr(cm, "_CHEW_LOCUS_SEQS_MAX_BYTES", one_locus_bytes * 2 + 16)

    assert cm.lookup_allele_sequence(allele_files, "L2", "1") == "AAA" * 10
    assert len(cm._CHEW_LOCUS_SEQS_CACHE) == 2
    assert read_counts[f2] == 1

    # Touch L1 so L2 becomes LRU, then load L3 -> L2 is evicted.
    assert cm.lookup_allele_sequence(allele_files, "L1", "2") == "GGG" * 10
    assert cm.lookup_allele_sequence(allele_files, "L3", "1") == "CGA" * 10
    assert len(cm._CHEW_LOCUS_SEQS_CACHE) == 2
    assert cm._CHEW_LOCUS_SEQS_CACHE.total_bytes <= cm._CHEW_LOCUS_SEQS_MAX_BYTES
    assert read_counts[f1] == 1
    assert read_counts[f3] == 1

    # Oversized locus does not evict L1/L3 and falls back to per-allele cache.
    assert cm.lookup_allele_sequence(allele_files, "BIG", "1") == "A" * 2000
    assert cm.lookup_allele_sequence(allele_files, "BIG", "1") == "A" * 2000
    assert read_counts[big] == 1
    assert len(cm._CHEW_LOCUS_SEQS_CACHE) == 2
    assert cm.lookup_allele_sequence(allele_files, "L1", "3") == "CCC" * 10
    assert read_counts[f1] == 1

    # L2 was evicted so looking it up again triggers a second read.
    assert cm.lookup_allele_sequence(allele_files, "L2", "2") == "TTT" * 10
    assert read_counts[f2] == 2

    # clear_scheme_load_memos resets total_bytes cleanly.
    clear_scheme_load_memos()
    assert len(cm._CHEW_LOCUS_SEQS_CACHE) == 0
    assert cm._CHEW_LOCUS_SEQS_CACHE.total_bytes == 0


def test_lazy_maps_cache_stat_per_instance_and_hash_map_caches_sha256(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    f1 = _write_locus_fasta(
        tmp_path,
        "L1",
        [("L1_1", "atgtaa"), ("L1_2", "gggccctaa")],
    )
    allele_files = {"L1": f1}

    orig_stat = Path.stat
    stat_calls = 0

    def _tracking_stat(self: Path, *args: object, **kwargs: object) -> os.stat_result:
        nonlocal stat_calls
        if self == f1:
            stat_calls += 1
        return orig_stat(self, *args, **kwargs)  # type: ignore[arg-type]  # forwarding Path.stat signature

    orig_sha256 = hashlib.sha256
    sha_calls = 0

    def _counting_sha256(data: bytes = b"") -> object:
        nonlocal sha_calls
        sha_calls += 1
        return orig_sha256(data)

    monkeypatch.setattr(Path, "stat", _tracking_stat)
    monkeypatch.setattr(cm.hashlib, "sha256", _counting_sha256)

    seq_map = cm.LazyAlleleSequenceMap(allele_files)
    assert seq_map[("L1", "1")] == "ATGTAA"
    assert seq_map[("L1", "2")] == "GGGCCCTAA"
    assert seq_map.get(("L1", "999")) is None
    assert stat_calls == 1

    hash_map = cm.LazyAlleleHashMap(allele_files)
    h1 = hash_map[("L1", "1")]
    assert hash_map[("L1", "1")] == h1
    assert hash_map[("L1", "2")] == orig_sha256(b"GGGCCCTAA").hexdigest()
    assert hash_map[("L1", "2")] == orig_sha256(b"GGGCCCTAA").hexdigest()
    assert stat_calls == 2
    assert sha_calls == 2

    # A second LazyAlleleHashMap instance reuses cached SHA-256 digests.
    hash_map_2 = cm.LazyAlleleHashMap(allele_files)
    assert hash_map_2[("L1", "1")] == h1
    assert sha_calls == 2

    # load_chew_metadata seeds per-instance stat caches from _metadata_key
    # so subsequent lookups incur zero extra stat() calls.
    stat_calls = 0
    _, meta_hash_map, meta_seq_map = cm.load_chew_metadata(allele_files)
    assert stat_calls == 1
    assert meta_seq_map[("L1", "1")] == "ATGTAA"
    assert meta_hash_map[("L1", "1")] == h1
    assert stat_calls == 1
