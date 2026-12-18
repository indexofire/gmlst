"""Regression tests for WP-L (P1.4): unified FASTA header parsing,
chew_metadata cache synchronization/LRU, and database/schema hardening.
"""

from __future__ import annotations

import concurrent.futures
import os
import pickle
import subprocess
import sys
import time
from pathlib import Path

import pytest

from gmlst import scheme_load_cache
from gmlst.aligners.base import split_allele_header, split_allele_id
from gmlst.aligners.blastn import _parse_blast_output
from gmlst.calling import chew_metadata
from gmlst.calling.chew_metadata import (
    _CHEW_MAX_IDS_CACHE,
    _CHEW_METADATA_CACHE,
    _metadata_key,
    load_chew_max_allele_ids,
    load_chew_metadata,
    lookup_allele_sequence,
    resolve_allele_id,
)
from gmlst.core.prefilter import allele_order_key_impl
from gmlst.core.sequences import (
    load_representative_allele_sequences_impl,
    load_scheme_allele_sequences_impl,
    split_allele_header_impl,
    write_candidate_fastas_impl,
)
from gmlst.database import schema as schema_mod
from gmlst.database.schema import (
    Scheme,
    _ensure_profile_hash_db,
    _load_profile_table,
    _parse_allele_fasta,
    _profile_db_is_fresh,
    _query_profile_hash_db,
)
from gmlst.scheme_load_cache import _MAX_MEMO_ENTRIES, clear_scheme_load_memos

# ---------------------------------------------------------------------------
# 1. Unified allele FASTA header / allele_id parsing
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("header", "locus", "expected_pair", "expected_id"),
    [
        ("abcZ_12", "abcZ", ("abcZ", "12"), "12"),
        ("SAUR0001_5", "SAUR0001", ("SAUR0001", "5"), "5"),
        ("STMMW_00001_3", "STMMW_00001", ("STMMW_00001", "3"), "3"),
        ("foo-1", "foo", ("foo", "1"), "1"),
        ("foo_bar-12", "foo_bar", ("foo_bar", "12"), "12"),
        ("foo-bar_12", "foo-bar", ("foo-bar", "12"), "12"),
        ("lmo0001_v2-7 extra comment", "lmo0001_v2", ("lmo0001_v2", "7"), "7"),
        ("LOC_01_2", "LOC_01", ("LOC_01", "2"), "2"),
        ("dna-pol_2", "dna-pol", ("dna-pol", "2"), "2"),
        ("arcC_1_v2", "arcC", ("arcC", "1_v2"), "1_v2"),
        ("arcC-1-v2", "arcC", ("arcC", "1-v2"), "1-v2"),
        ("12", "arcC", ("arcC", "12"), "12"),
        ("abc", "arcC", ("arcC", "abc"), "abc"),
        ("arcC", "arcC", ("arcC", "1"), "1"),
        ("LOC_01", "LOC_01", ("LOC_01", "1"), "1"),
        ("arcc_5", "arcC", ("arcc", "5"), "5"),
    ],
)
def test_unified_header_parsing_with_known_locus(
    tmp_path: Path,
    header: str,
    locus: str,
    expected_pair: tuple[str, str],
    expected_id: str,
) -> None:
    assert split_allele_header(header, locus=locus) == expected_pair
    assert split_allele_header_impl(header, locus=locus) == expected_pair
    assert resolve_allele_id(locus, header) == expected_id

    fasta = tmp_path / f"{locus}.tfa"
    fasta.write_text(f">{header}\nATGAAATAG\n", encoding="utf-8")
    alleles = _parse_allele_fasta(fasta, locus)
    assert len(alleles) == 1
    assert alleles[0].locus == locus
    assert alleles[0].allele_id == expected_id
    assert alleles[0].full_id == f"{locus}_{expected_id}"

    clear_scheme_load_memos()
    loaded = load_scheme_allele_sequences_impl(
        {locus: fasta},
        split_allele_header_fn=split_allele_header_impl,
    )
    assert loaded == {locus: {expected_id: "ATGAAATAG"}}


@pytest.mark.parametrize(
    ("header", "expected_header_split", "expected_aligner_split"),
    [
        ("abcZ_12", ("abcZ", "12"), ("abcZ", "12")),
        ("SAUR0001_5", ("SAUR0001", "5"), ("SAUR0001", "5")),
        ("STMMW_00001_3", ("STMMW_00001", "3"), ("STMMW_00001", "3")),
        ("foo-1", ("foo", "1"), ("foo", "1")),
        ("foo_bar-12", ("foo_bar", "12"), ("foo_bar", "12")),
        ("foo-bar_12", ("foo-bar", "12"), ("foo-bar", "12")),
        ("lmo0001_v2-7", ("lmo0001_v2", "7"), ("lmo0001_v2", "7")),
        ("12", ("", "12"), ("12", "1")),
        ("abc", ("", "abc"), ("abc", "1")),
        ("arcC", ("", "arcC"), ("arcC", "1")),
        ("_12", ("", "12"), ("", "12")),
        ("", ("", ""), ("", "")),
        ("   ", ("", ""), ("", "")),
    ],
)
def test_unified_header_parsing_without_locus(
    header: str,
    expected_header_split: tuple[str, str],
    expected_aligner_split: tuple[str, str],
) -> None:
    assert split_allele_header(header) == expected_header_split
    assert split_allele_header_impl(header) == expected_header_split
    assert split_allele_id(header) == expected_aligner_split


def test_sequences_preserves_hyphenated_and_bare_alleles(tmp_path: Path) -> None:
    clear_scheme_load_memos()
    hyphen_fa = tmp_path / "arcC.tfa"
    hyphen_fa.write_text(
        ">arcC-10\nATGAAATAG\n>arcC-2\nATGAAGTAG\n",
        encoding="utf-8",
    )
    bare_fa = tmp_path / "aroE.tfa"
    bare_fa.write_text(
        ">12\nATGACCTAG\n>3\nATGACGTAG\n>custom\nATGATCTAG\n",
        encoding="utf-8",
    )
    allele_files = {"arcC": hyphen_fa, "aroE": bare_fa}

    seqs = load_scheme_allele_sequences_impl(
        allele_files,
        split_allele_header_fn=split_allele_header_impl,
    )
    assert seqs["arcC"] == {"10": "ATGAAATAG", "2": "ATGAAGTAG"}
    assert seqs["aroE"] == {"12": "ATGACCTAG", "3": "ATGACGTAG", "custom": "ATGATCTAG"}

    reps = load_representative_allele_sequences_impl(
        allele_files,
        split_allele_header_fn=split_allele_header_impl,
        allele_order_key_fn=allele_order_key_impl,
    )
    assert reps == {("arcC", "2"): "ATGAAGTAG", ("aroE", "3"): "ATGACGTAG"}

    out_dir = tmp_path / "candidates"
    out_dir.mkdir()
    written = write_candidate_fastas_impl(
        seqs,
        {"arcC": [("2", 1.0), ("10", 0.9)], "aroE": [("12", 1.0)]},
        out_dir,
    )
    assert {p.name for p in written} == {"arcC.tfa", "aroE.tfa"}
    assert (out_dir / "arcC.tfa").read_text(
        encoding="utf-8"
    ) == ">arcC_2\nATGAAGTAG\n>arcC_10\nATGAAATAG\n"
    assert (out_dir / "aroE.tfa").read_text(encoding="utf-8") == ">aroE_12\nATGACCTAG\n"


def test_blast_parser_accepts_multi_underscore_locus_with_hyphen_separator(
    tmp_path: Path,
) -> None:
    blast = tmp_path / "hits.tsv"
    blast.write_text(
        "lmo0001_v2-7\tcontig1\t100.0\t480\t480\t1\t480\t100\t579\t0.0\t900\n",
        encoding="utf-8",
    )
    matches, _fragments = _parse_blast_output(blast, ["lmo0001_v2"])
    assert len(matches) == 1
    assert matches[0].locus == "lmo0001_v2"
    assert matches[0].allele_id == "7"


def test_chew_metadata_resolves_hyphenated_multipart_and_bare_headers(
    tmp_path: Path,
) -> None:
    clear_scheme_load_memos()
    loc_h = "lmo0001_v2"
    f_h = tmp_path / f"{loc_h}.tfa"
    f_h.write_text(
        f">{loc_h}-42\nATGAAATAG\n>{loc_h}_1_v2\nATGAAGTAG\n",
        encoding="utf-8",
    )
    loc_bare = "arcC"
    f_bare = tmp_path / f"{loc_bare}.tfa"
    f_bare.write_text(">arcC\nATGACCTAG\n", encoding="utf-8")

    allele_files = {loc_h: f_h, loc_bare: f_bare}
    assert lookup_allele_sequence(allele_files, loc_h, "42") == "ATGAAATAG"
    assert lookup_allele_sequence(allele_files, loc_h, "1_v2") == "ATGAAGTAG"
    assert lookup_allele_sequence(allele_files, loc_bare, "1") == "ATGACCTAG"

    max_ids = load_chew_max_allele_ids(allele_files)
    assert max_ids == {loc_h: 42, loc_bare: 1}


# ---------------------------------------------------------------------------
# 2. calling/chew_metadata.py cache locking, LRU eviction, single stat()
# ---------------------------------------------------------------------------


def _make_chew_scheme(root: Path, idx: int) -> dict[str, Path]:
    d = root / f"scheme_{idx}"
    d.mkdir(parents=True, exist_ok=True)
    fa = d / f"L{idx}.tfa"
    fa.write_text(
        f">L{idx}_1\n{'ATG' + 'GCT' * (idx + 1) + 'TAA'}\n>L{idx}_{idx + 5}\n"
        f"{'ATG' + 'GCA' * (idx + 1) + 'TAA'}\n",
        encoding="utf-8",
    )
    return {f"L{idx}": fa}


def test_chew_metadata_caches_enforce_lru_bound_for_both_entry_points(
    tmp_path: Path,
) -> None:
    clear_scheme_load_memos()
    schemes = [
        _make_chew_scheme(tmp_path / "a", i) for i in range(_MAX_MEMO_ENTRIES + 3)
    ]

    for af in schemes:
        load_chew_metadata(af)
        assert len(_CHEW_METADATA_CACHE) <= _MAX_MEMO_ENTRIES
        assert len(_CHEW_MAX_IDS_CACHE) <= _MAX_MEMO_ENTRIES

    clear_scheme_load_memos()
    schemes_b = [
        _make_chew_scheme(tmp_path / "b", i) for i in range(_MAX_MEMO_ENTRIES + 3)
    ]
    for af in schemes_b:
        load_chew_max_allele_ids(af)
        assert len(_CHEW_METADATA_CACHE) <= _MAX_MEMO_ENTRIES
        assert len(_CHEW_MAX_IDS_CACHE) <= _MAX_MEMO_ENTRIES


def test_chew_metadata_concurrent_access_and_single_build(tmp_path: Path) -> None:
    clear_scheme_load_memos()
    af = _make_chew_scheme(tmp_path, 0)
    build_calls = 0

    def counting_iter(path: Path):
        nonlocal build_calls
        build_calls += 1
        time.sleep(0.02)
        return chew_metadata.iter_fasta_records(path)

    def worker(i: int) -> tuple[int, int]:
        if i % 2 == 0:
            stats, _, _ = load_chew_metadata(af, iter_records_fn=counting_iter)
            return stats["L0"][1], 0
        max_ids = load_chew_max_allele_ids(af, iter_records_fn=counting_iter)
        return 0, max_ids["L0"]

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        results = list(pool.map(worker, range(16)))

    assert build_calls == 1
    assert all(r in {(9, 0), (0, 5)} for r in results)

    # Concurrent mixed reads + clears across many schemes must never raise.
    many = [_make_chew_scheme(tmp_path / "mt", i) for i in range(8)]

    def stress_worker(step: int) -> None:
        target = many[step % len(many)]
        loc = next(iter(target))
        if step % 7 == 0:
            clear_scheme_load_memos()
        elif step % 3 == 0:
            load_chew_metadata(target)
        elif step % 3 == 1:
            load_chew_max_allele_ids(target)
        else:
            assert lookup_allele_sequence(target, loc, "1") is not None

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(stress_worker, range(64)))

    assert len(_CHEW_METADATA_CACHE) <= _MAX_MEMO_ENTRIES
    assert len(_CHEW_MAX_IDS_CACHE) <= _MAX_MEMO_ENTRIES


def test_chew_metadata_key_calls_stat_once_per_locus(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    f1 = tmp_path / "L1.tfa"
    f2 = tmp_path / "L2.tfa"
    f1.write_text(">L1_1\nATGAAATAG\n", encoding="utf-8")
    f2.write_text(">L2_1\nATGAAATAG\n", encoding="utf-8")

    orig_stat = Path.stat
    calls: list[Path] = []

    def tracking_stat(self: Path, *args: object, **kwargs: object) -> os.stat_result:
        if self in {f1, f2}:
            calls.append(self)
        return orig_stat(self, *args, **kwargs)  # type: ignore[arg-type]  # forwarding Path.stat signature

    monkeypatch.setattr(Path, "stat", tracking_stat)
    key = _metadata_key({"L2": f2, "L1": f1})
    assert [entry[0] for entry in key] == ["L1", "L2"]
    assert len(calls) == 2


# ---------------------------------------------------------------------------
# 3. database/schema.py hardening
# ---------------------------------------------------------------------------


def test_profile_hash_db_escapes_sqlite_uri_special_chars(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(schema_mod, "_MAX_IN_MEMORY_PROFILE_BYTES", 1)
    weird_dir = tmp_path / "cache#1?q%20space"
    weird_dir.mkdir(parents=True)
    allele_file = weird_dir / "dnaN.tfa"
    allele_file.write_text(">dnaN_1\nATGC\n", encoding="utf-8")
    profile_file = weird_dir / "scheme#2?ver%25.txt"
    profile_file.write_text(
        "ST\tdnaN\tgyrB\r\n1\t1\t2\r\n42\t3\t7\r\n",
        encoding="utf-8",
    )

    scheme = Scheme(
        name="weird",
        loci=["dnaN", "gyrB"],
        allele_files={"dnaN": allele_file},
        profile_file=profile_file,
    )
    assert scheme.lookup_st({"dnaN": "1", "gyrB": "2"}) == 1
    assert scheme.lookup_st({"dnaN": "3", "gyrB": "7"}) == 42
    assert scheme.lookup_st({"dnaN": "9", "gyrB": "9"}) is None
    assert scheme._profile_db_path is not None

    st_info = profile_file.stat()
    assert _profile_db_is_fresh(
        scheme._profile_db_path,
        size=st_info.st_size,
        mtime_ns=st_info.st_mtime_ns,
        loci_sig=schema_mod._loci_signature(("dnaN", "gyrB")),
    )
    assert (
        _query_profile_hash_db(
            scheme._profile_db_path,
            schema_mod._profile_hash(["3", "7"]),
        )
        == 42
    )


def test_empty_loci_and_missing_header_columns_do_not_crash_or_mark_fresh(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    profile_file = tmp_path / "profiles.txt"
    profile_file.write_text("ST\tdnaN\n1\t1\n", encoding="utf-8")

    # Small (in-memory) path with empty loci
    scheme_small = Scheme(
        name="empty_small",
        loci=[],
        allele_files={},
        profile_file=profile_file,
    )
    assert scheme_small.lookup_st({}) is None
    assert _load_profile_table(profile_file, ()) == {}

    # Large (SQLite) path with empty loci
    monkeypatch.setattr(schema_mod, "_MAX_IN_MEMORY_PROFILE_BYTES", 1)
    scheme_large = Scheme(
        name="empty_large",
        loci=[],
        allele_files={},
        profile_file=profile_file,
    )
    assert scheme_large.lookup_st({}) is None
    assert _ensure_profile_hash_db(profile_file, ()) is None

    # Missing ST header column -> returns None and does NOT write DB
    no_st = tmp_path / "no_st.txt"
    no_st.write_text("id\tdnaN\n1\t1\n", encoding="utf-8")
    assert _ensure_profile_hash_db(no_st, ("dnaN",)) is None
    assert not (tmp_path / "pre_computed" / "no_st_profile_hashes.sqlite").exists()

    # Missing locus column -> returns None and does NOT write DB
    missing_loc = tmp_path / "missing_loc.txt"
    missing_loc.write_text("ST\tdnaN\n1\t1\n", encoding="utf-8")
    assert _ensure_profile_hash_db(missing_loc, ("dnaN", "gyrB")) is None
    assert not (
        tmp_path / "pre_computed" / "missing_loc_profile_hashes.sqlite"
    ).exists()
    assert list((tmp_path / "pre_computed").glob(".profile_hashes_*.sqlite")) == []


def test_profile_hash_db_multiprocess_file_lock_and_atomic_swap(
    tmp_path: Path,
) -> None:
    profile_file = tmp_path / "mp_profiles.txt"
    rows = ["ST\tdnaN\tgyrB"] + [f"{i}\t{i}\t{i + 1}" for i in range(1, 200)]
    profile_file.write_text("\n".join(rows) + "\n", encoding="utf-8")

    # 1) Verify cross-process flock blocks until holder releases.
    pre_dir = tmp_path / "pre_computed"
    pre_dir.mkdir(parents=True)
    lock_path = pre_dir / ".mp_profiles_profile_hashes.lock"
    ready_file = tmp_path / "lock_ready"

    holder_code = (
        "import fcntl, pathlib, time\n"
        f"lock_path = pathlib.Path({str(lock_path)!r})\n"
        f"ready = pathlib.Path({str(ready_file)!r})\n"
        "with lock_path.open('a+b') as fh:\n"
        "    fcntl.flock(fh.fileno(), fcntl.LOCK_EX)\n"
        "    ready.write_text('1')\n"
        "    time.sleep(0.25)\n"
        "    fcntl.flock(fh.fileno(), fcntl.LOCK_UN)\n"
    )
    proc = subprocess.Popen([sys.executable, "-c", holder_code])
    try:
        deadline = time.monotonic() + 5.0
        while not ready_file.exists() and time.monotonic() < deadline:
            time.sleep(0.01)
        assert ready_file.exists()

        t0 = time.monotonic()
        db_path = _ensure_profile_hash_db(profile_file, ("dnaN", "gyrB"))
        elapsed = time.monotonic() - t0
        assert db_path is not None and db_path.is_file()
        assert elapsed >= 0.15
    finally:
        proc.wait(timeout=5)

    # 2) Concurrent subprocesses racing fresh build all succeed cleanly.
    profile_file2 = tmp_path / "race_profiles.txt"
    profile_file2.write_text("\n".join(rows) + "\n", encoding="utf-8")
    worker_code = (
        "import pathlib\n"
        "from gmlst.database.schema import _ensure_profile_hash_db, "
        "_profile_hash, _query_profile_hash_db\n"
        f"p = pathlib.Path({str(profile_file2)!r})\n"
        "db = _ensure_profile_hash_db(p, ('dnaN', 'gyrB'))\n"
        "assert db is not None\n"
        "st = _query_profile_hash_db(db, _profile_hash(['150', '151']))\n"
        "assert st == 150, f'unexpected st={st}'\n"
    )
    procs = [subprocess.Popen([sys.executable, "-c", worker_code]) for _ in range(4)]
    for p in procs:
        assert p.wait(timeout=15) == 0

    # No stray temp SQLite files left behind after atomic swap.
    assert list(pre_dir.glob(".profile_hashes_*.sqlite")) == []


def test_all_alleles_fasta_handles_empty_missing_and_staleness(
    tmp_path: Path,
) -> None:
    clear_scheme_load_memos()

    empty_scheme = Scheme(name="empty", loci=[], allele_files={})
    with pytest.raises(ValueError, match="no allele files"):
        empty_scheme.all_alleles_fasta()

    missing_scheme = Scheme(
        name="missing",
        loci=["arcC"],
        allele_files={"arcC": tmp_path / "does_not_exist.tfa"},
    )
    with pytest.raises(FileNotFoundError, match="does_not_exist.tfa"):
        missing_scheme.all_alleles_fasta()

    fa_a = tmp_path / "arcC.tfa"
    fa_b = tmp_path / "aroE.tfa"
    fa_a.write_text(">arcC_1\nATGAAATAG\n", encoding="utf-8")
    fa_b.write_text(">aroE_1\nATGACCTAG\n", encoding="utf-8")

    scheme = Scheme(
        name="demo",
        loci=["arcC", "aroE"],
        allele_files={"arcC": fa_a, "aroE": fa_b},
    )
    merged = scheme.all_alleles_fasta()
    assert merged.name == "_all_alleles.fasta"
    assert ">arcC_1\nATGAAATAG" in merged.read_text(encoding="utf-8")
    assert ">aroE_1\nATGACCTAG" in merged.read_text(encoding="utf-8")

    # Immediate update (even within same filesystem mtime tick) triggers rebuild.
    fa_a.write_text(
        ">arcC_1\nATGAAATAG\n>arcC_2\nATGGGGTAG\n",
        encoding="utf-8",
    )
    merged_updated = scheme.all_alleles_fasta()
    assert ">arcC_2\nATGGGGTAG" in merged_updated.read_text(encoding="utf-8")

    # Cross-process simulation (memos cleared) with newer mtime triggers rebuild.
    clear_scheme_load_memos()
    fa_b.write_text(">aroE_1\nATGACCTAG\n>aroE_2\nATGTTTTAG\n", encoding="utf-8")
    st = merged.stat()
    os.utime(fa_b, ns=(st.st_atime_ns + 1_000_000, st.st_mtime_ns + 1_000_000))
    merged_rebuilt = scheme.all_alleles_fasta()
    assert ">aroE_2\nATGTTTTAG" in merged_rebuilt.read_text(encoding="utf-8")

    # Truncated empty merged file with cleared memos triggers rebuild.
    clear_scheme_load_memos()
    merged.write_text("", encoding="utf-8")
    merged_healed = scheme.all_alleles_fasta()
    assert ">arcC_2\nATGGGGTAG" in merged_healed.read_text(encoding="utf-8")

    # Unchanged sources reuse existing _all_alleles.fasta without rewriting.
    before_inode = merged_healed.stat().st_ino
    reused = scheme.all_alleles_fasta()
    assert reused == merged_healed
    assert reused.stat().st_ino == before_inode

    # Adding/removing a locus triggers rebuild even without modifying existing files.
    reduced = Scheme(name="demo", loci=["arcC"], allele_files={"arcC": fa_a})
    rebuilt_reduced = reduced.all_alleles_fasta()
    reduced_text = rebuilt_reduced.read_text(encoding="utf-8")
    assert ">arcC_2\nATGGGGTAG" in reduced_text
    assert ">aroE_1" not in reduced_text


def test_profile_rows_memo_removed_and_scheme_thread_and_pickle_safe(
    tmp_path: Path,
) -> None:
    clear_scheme_load_memos()
    assert not hasattr(schema_mod, "_PROFILE_ROWS_MEMO")
    assert "profile_rows" not in scheme_load_cache._MEMOS
    assert "profile_tables" in scheme_load_cache._MEMOS

    allele_file = tmp_path / "LOC_01.tfa"
    allele_file.write_text(
        ">LOC_01_1\nATGAAATAG\n>LOC_01_2\nATGAAGTAG\n",
        encoding="utf-8",
    )
    profile_file = tmp_path / "profiles.txt"
    profile_file.write_text(
        "st\tLOC_01\tclonal_complex\r\n"
        "bad\t1\tCC1\r\n"
        "7\t1\r\n"
        "8\t\tCC2\r\n"
        "9\t2\tCC3\r\n",
        encoding="utf-8",
    )

    scheme = Scheme(
        name="demo",
        loci=["LOC_01"],
        allele_files={"LOC_01": allele_file},
        profile_file=profile_file,
    )

    # Thread-safe concurrent load_alleles + lookup_st on one shared Scheme.
    def _run(i: int) -> tuple[int | None, int]:
        alleles = scheme.load_alleles("LOC_01")
        st = scheme.lookup_st({"LOC_01": "1" if i % 2 == 0 else "2"})
        return st, len(alleles)

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        out = list(pool.map(_run, range(16)))
    assert all(res == (7 if i % 2 == 0 else 9, 2) for i, res in enumerate(out))

    # Pickle round-trip preserves behavior and recreates lock cleanly.
    restored: Scheme = pickle.loads(pickle.dumps(scheme))
    assert restored.lookup_st({"LOC_01": "1"}) == 7
    assert restored.lookup_st({"LOC_01": "2"}) == 9
    assert [a.allele_id for a in restored.load_alleles("LOC_01")] == ["1", "2"]
