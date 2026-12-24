"""Data structures for MLST schemes, alleles, and ST profiles."""

from __future__ import annotations

import contextlib
import csv
import fcntl
import hashlib
import os
import sqlite3
import tempfile
import threading
from collections import OrderedDict
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from gmlst.aligners.base import split_allele_header
from gmlst.fasta_io import iter_fasta_records
from gmlst.scheme_load_cache import _MEMO_LOCK, memo_store, memoized, register_memo
from gmlst.utils import open_text

ProfileTable = dict[tuple[str, ...], int]
_MergedFastaEntry = tuple[int, int, tuple[tuple[str, int, int], ...]]

_MAX_IN_MEMORY_PROFILE_BYTES = 32 * 1024 * 1024  # 32 MB -> on-disk SQLite hash index
_PROFILE_HASH_BYTES = 16
_PROFILE_DB_LOCK = threading.Lock()
_SQLITE_RO_CACHE_MAX_CONNS = 8
_SQLITE_RO_LOCAL = threading.local()

_SqliteCacheKey = tuple[str, int, int, int]

# Shared per-process: results are immutable after build and never mutated.
_PROFILE_TABLE_MEMO: OrderedDict[tuple[Any, ...], ProfileTable] = OrderedDict()
_MERGED_FASTA_MEMO: OrderedDict[Path, _MergedFastaEntry] = OrderedDict()
register_memo("profile_tables", _PROFILE_TABLE_MEMO)
register_memo("merged_allele_fastas", _MERGED_FASTA_MEMO)

# ---------------------------------------------------------------------------
# Allele
# ---------------------------------------------------------------------------


@dataclass
class Allele:
    """A single allele sequence for one locus."""

    locus: str
    allele_id: str
    sequence: str

    @property
    def full_id(self) -> str:
        """Composite identifier used in FASTA headers, e.g. ``arcC_1``."""
        return f"{self.locus}_{self.allele_id}"

    @property
    def length(self) -> int:
        """Number of bases in the allele sequence."""
        return len(self.sequence)


# ---------------------------------------------------------------------------
# Scheme
# ---------------------------------------------------------------------------


@dataclass
class Scheme:
    """One MLST scheme as downloaded from PubMLST.

    Attributes
    ----------
    name:
        Scheme name used internally, e.g. ``"saureus"``.
    loci:
        Ordered list of locus names, e.g. ``["arcC", "aroE", ...]``.
    allele_files:
        Mapping from locus name to its ``.tfa`` FASTA file.
    profile_file:
        TSV file defining ST → allele combination mappings.
    """

    name: str
    loci: list[str]
    allele_files: dict[str, Path]
    profile_file: Path | None = None

    # Lazy-loaded caches
    _alleles: dict[str, list[Allele]] = field(default_factory=dict, repr=False)
    _profiles: dict[tuple[str, ...], int] = field(default_factory=dict, repr=False)
    _profile_db_path: Path | None = field(default=None, repr=False)
    _profiles_loaded: bool = field(default=False, repr=False)
    _load_lock: threading.Lock = field(
        default_factory=threading.Lock, init=False, repr=False, compare=False
    )

    def __getstate__(self) -> dict[str, object]:
        state = self.__dict__.copy()
        state.pop("_load_lock", None)
        return state

    def __setstate__(self, state: dict[str, object]) -> None:
        self.__dict__.update(state)
        self._load_lock = threading.Lock()

    # ------------------------------------------------------------------
    # Allele loading
    # ------------------------------------------------------------------

    def load_alleles(self, locus: str) -> list[Allele]:
        """Parse allele FASTA for *locus* and return all alleles."""
        cached = self._alleles.get(locus)
        if cached is not None:
            return cached

        with self._load_lock:
            cached = self._alleles.get(locus)
            if cached is not None:
                return cached
            path = self.allele_files.get(locus)
            if path is None:
                raise KeyError(f"Locus '{locus}' not found in scheme '{self.name}'")
            alleles = _parse_allele_fasta(path, locus)
            self._alleles[locus] = alleles
            return alleles

    def all_alleles_fasta(self) -> Path:
        """Return a fresh merged FASTA path containing all loci.

        Writes atomically to ``_all_alleles.fasta`` in the allele directory
        and rebuilds whenever any source allele file is newer or changed, or
        the merged file is missing/empty.
        """
        from gmlst.fasta_io import merge_fasta_files

        if not self.allele_files:
            raise ValueError(f"Scheme '{self.name}' has no allele files")

        allele_paths = sorted(self.allele_files.values())
        source_entries: list[tuple[str, int, int]] = []
        latest_src_mtime_ns = 0
        has_nonempty_source = False
        for path in allele_paths:
            try:
                st = path.stat()
            except FileNotFoundError as exc:
                raise FileNotFoundError(
                    f"Allele FASTA file not found for scheme '{self.name}': {path}"
                ) from exc
            source_entries.append((str(path.resolve()), st.st_size, st.st_mtime_ns))
            if st.st_mtime_ns > latest_src_mtime_ns:
                latest_src_mtime_ns = st.st_mtime_ns
            if st.st_size > 0:
                has_nonempty_source = True
        source_sig = tuple(source_entries)

        merged = allele_paths[0].parent / "_all_alleles.fasta"
        merged_key = merged.resolve()
        with self._load_lock:
            if merged.is_file():
                merged_st = merged.stat()
                non_empty_ok = (not has_nonempty_source) or merged_st.st_size > 0
                with _MEMO_LOCK:
                    recorded = _MERGED_FASTA_MEMO.get(merged_key)
                if recorded is not None:
                    is_fresh = non_empty_ok and recorded == (
                        merged_st.st_size,
                        merged_st.st_mtime_ns,
                        source_sig,
                    )
                else:
                    is_fresh = (
                        non_empty_ok and merged_st.st_mtime_ns >= latest_src_mtime_ns
                    )
                if is_fresh:
                    return merged

            result = merge_fasta_files(allele_paths, merged)
            result_st = result.stat()
            if result_st.st_mtime_ns < latest_src_mtime_ns:
                os.utime(result, ns=(result_st.st_atime_ns, latest_src_mtime_ns))
                result_st = result.stat()
            memo_store(
                _MERGED_FASTA_MEMO,
                merged_key,
                (result_st.st_size, result_st.st_mtime_ns, source_sig),
            )
            return result

    # ------------------------------------------------------------------
    # ST profile lookup
    # ------------------------------------------------------------------

    def _load_profiles(self) -> None:
        if self._profiles_loaded:
            return
        with self._load_lock:
            if self._profiles_loaded:
                return
            if (
                not self.loci
                or self.profile_file is None
                or not self.profile_file.exists()
            ):
                self._profiles_loaded = True
                return
            if self.profile_file.stat().st_size > _MAX_IN_MEMORY_PROFILE_BYTES:
                self._profile_db_path = _ensure_profile_hash_db(
                    self.profile_file, tuple(self.loci)
                )
                self._profiles_loaded = True
                return
            self._profiles = _load_profile_table(self.profile_file, tuple(self.loci))
            self._profiles_loaded = True

    def lookup_st(self, allele_ids: dict[str, str]) -> int | None:
        """Return ST for the given allele combination, or ``None`` if novel.

        Parameters
        ----------
        allele_ids:
            Mapping from locus name to called allele ID string.
        """
        if not self.loci:
            return None
        self._load_profiles()
        if self._profile_db_path is not None:
            values = [allele_ids.get(loc, "-") for loc in self.loci]
            if any(v in ("", "-") for v in values):
                return None
            return _query_profile_hash_db(self._profile_db_path, _profile_hash(values))
        key = tuple(allele_ids.get(loc, "-") for loc in self.loci)
        return self._profiles.get(key)


# ---------------------------------------------------------------------------
# Memoized profile parsing helpers
# ---------------------------------------------------------------------------


def _file_stat_key(path: Path) -> tuple[str, int, int]:
    stat = path.stat()
    return (str(path), stat.st_mtime_ns, stat.st_size)


def _load_profile_table(path: Path, loci: tuple[str, ...]) -> ProfileTable:
    """Build the ``locus-tuple -> ST`` table for *loci*, memoized per file."""
    if not loci:
        return {}

    def build() -> ProfileTable:
        profiles: ProfileTable = {}
        with open_text(path) as fh:
            reader = csv.reader(fh, delimiter="\t")
            header = next(reader, None)
            if not header:
                return profiles
            col_idx = {name: idx for idx, name in enumerate(header)}
            st_idx = col_idx.get("ST")
            if st_idx is None:
                st_idx = col_idx.get("st")
            if st_idx is None:
                return profiles
            locus_indices: list[int] = []
            for loc in loci:
                idx = col_idx.get(loc)
                if idx is None:
                    return profiles
                locus_indices.append(idx)
            max_idx = max(st_idx, max(locus_indices))
            for row in reader:
                if len(row) <= max_idx:
                    continue
                st_str = row[st_idx]
                if not st_str:
                    continue
                try:
                    st = int(st_str)
                except ValueError:
                    continue
                values = tuple(row[i] for i in locus_indices)
                if any(v == "" for v in values):
                    continue
                profiles[values] = st
        return profiles

    key = (*_file_stat_key(path), loci)
    return memoized(_PROFILE_TABLE_MEMO, key, build)


def _profile_hash(values: list[str]) -> bytes:
    payload = "\t".join(values).encode("utf-8")
    return hashlib.blake2b(payload, digest_size=_PROFILE_HASH_BYTES).digest()


def _loci_signature(loci: tuple[str, ...]) -> str:
    return hashlib.blake2b("\t".join(loci).encode("utf-8"), digest_size=16).hexdigest()


def _sqlite_ro_uri(db_path: Path) -> str:
    """Return a percent-escaped read-only SQLite URI for *db_path*."""
    return f"{db_path.resolve().as_uri()}?mode=ro"


@contextlib.contextmanager
def _profile_db_file_lock(lock_path: Path) -> Iterator[None]:
    """Acquire an exclusive inter-process advisory lock for DB builds."""
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_path.open("a+b") as lock_file:
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)


def _profile_db_is_fresh(
    db_path: Path, *, size: int, mtime_ns: int, loci_sig: str
) -> bool:
    if not db_path.is_file():
        return False
    try:
        conn = sqlite3.connect(_sqlite_ro_uri(db_path), uri=True)
        try:
            rows = dict(conn.execute("SELECT key, val FROM meta").fetchall())
        finally:
            conn.close()
    except sqlite3.Error:
        return False
    return (
        rows.get("size") == str(size)
        and rows.get("mtime_ns") == str(mtime_ns)
        and rows.get("loci_sig") == loci_sig
    )


def _ensure_profile_hash_db(path: Path, loci: tuple[str, ...]) -> Path | None:
    """Build or reuse an on-disk SQLite exact-hash ST index for large profile TSVs."""
    if not loci:
        return None
    resolved = path.resolve()
    st_info = resolved.stat()
    loci_sig = _loci_signature(loci)
    pre_dir = resolved.parent / "pre_computed"
    db_path = pre_dir / f"{resolved.stem}_profile_hashes.sqlite"

    if _profile_db_is_fresh(
        db_path, size=st_info.st_size, mtime_ns=st_info.st_mtime_ns, loci_sig=loci_sig
    ):
        return db_path

    lock_path = pre_dir / f".{resolved.stem}_profile_hashes.lock"
    with _PROFILE_DB_LOCK:
        if _profile_db_is_fresh(
            db_path,
            size=st_info.st_size,
            mtime_ns=st_info.st_mtime_ns,
            loci_sig=loci_sig,
        ):
            return db_path
        with _profile_db_file_lock(lock_path):
            st_info = resolved.stat()
            if _profile_db_is_fresh(
                db_path,
                size=st_info.st_size,
                mtime_ns=st_info.st_mtime_ns,
                loci_sig=loci_sig,
            ):
                return db_path
            with open_text(resolved) as fh:
                header_line = fh.readline()
                if not header_line:
                    return None
                cols = header_line.rstrip("\r\n").split("\t")
                col_idx = {name: idx for idx, name in enumerate(cols)}
                st_idx = col_idx.get("ST")
                if st_idx is None:
                    st_idx = col_idx.get("st")
                locus_indices = [col_idx.get(loc) for loc in loci]
                if st_idx is None or any(i is None for i in locus_indices):
                    return None
                valid_indices = [i for i in locus_indices if i is not None]
                max_idx = max(st_idx, max(valid_indices))

                fd, tmp_name = tempfile.mkstemp(
                    prefix=".profile_hashes_", suffix=".sqlite", dir=pre_dir
                )
                os.close(fd)
                tmp_path = Path(tmp_name)
                try:
                    conn = sqlite3.connect(str(tmp_path))
                    try:
                        conn.execute("PRAGMA synchronous = OFF")
                        conn.execute("PRAGMA journal_mode = OFF")
                        conn.execute("PRAGMA temp_store = MEMORY")
                        conn.execute(
                            "CREATE TABLE meta ("
                            "key TEXT PRIMARY KEY, val TEXT NOT NULL)"
                        )
                        conn.execute(
                            "CREATE TABLE st_profiles ("
                            "h BLOB PRIMARY KEY, "
                            "st INTEGER NOT NULL"
                            ") WITHOUT ROWID"
                        )
                        batch: list[tuple[bytes, int]] = []
                        for raw_line in fh:
                            parts = raw_line.rstrip("\r\n").split("\t")
                            if len(parts) <= max_idx:
                                continue
                            try:
                                st_val = int(parts[st_idx])
                            except ValueError:
                                continue
                            vals = [parts[i] for i in valid_indices]
                            if any(v == "" for v in vals):
                                continue
                            batch.append((_profile_hash(vals), st_val))
                            if len(batch) >= 20_000:
                                conn.executemany(
                                    "INSERT OR IGNORE INTO st_profiles VALUES (?, ?)",
                                    batch,
                                )
                                batch.clear()
                        if batch:
                            conn.executemany(
                                "INSERT OR IGNORE INTO st_profiles VALUES (?, ?)",
                                batch,
                            )
                        conn.executemany(
                            "INSERT INTO meta VALUES (?, ?)",
                            [
                                ("size", str(st_info.st_size)),
                                ("mtime_ns", str(st_info.st_mtime_ns)),
                                ("loci_sig", loci_sig),
                            ],
                        )
                        conn.commit()
                    finally:
                        conn.close()
                    os.replace(tmp_path, db_path)
                    _evict_stale_profile_db_conns(
                        _thread_profile_db_conns(), str(db_path)
                    )
                except BaseException:
                    tmp_path.unlink(missing_ok=True)
                    raise
    return db_path


def _thread_profile_db_conns() -> OrderedDict[_SqliteCacheKey, sqlite3.Connection]:
    conns: OrderedDict[_SqliteCacheKey, sqlite3.Connection] | None = getattr(
        _SQLITE_RO_LOCAL, "conns", None
    )
    if conns is None:
        conns = OrderedDict()
        _SQLITE_RO_LOCAL.conns = conns
    return conns


def _close_sqlite_quietly(conn: sqlite3.Connection) -> None:
    with contextlib.suppress(sqlite3.Error):  # best-effort read-only handle teardown
        conn.close()


def _evict_stale_profile_db_conns(
    conns: OrderedDict[_SqliteCacheKey, sqlite3.Connection],
    path_str: str,
    *,
    keep_key: _SqliteCacheKey | None = None,
) -> None:
    stale_keys = [k for k in conns if k[0] == path_str and k != keep_key]
    for stale_key in stale_keys:
        old_conn = conns.pop(stale_key, None)
        if old_conn is not None:
            _close_sqlite_quietly(old_conn)


def reset_thread_profile_db_connections() -> None:
    """Close and discard all cached read-only profile SQLite connections."""
    conns: OrderedDict[_SqliteCacheKey, sqlite3.Connection] | None = getattr(
        _SQLITE_RO_LOCAL, "conns", None
    )
    if not conns:
        return
    for conn in list(conns.values()):
        _close_sqlite_quietly(conn)
    conns.clear()


def _get_cached_profile_db_conn(
    db_path: Path,
) -> tuple[sqlite3.Connection, _SqliteCacheKey] | None:
    try:
        st = db_path.stat()
    except OSError:
        return None
    path_str = str(db_path)
    key: _SqliteCacheKey = (path_str, st.st_mtime_ns, st.st_size, st.st_ino)
    conns = _thread_profile_db_conns()
    existing = conns.get(key)
    if existing is not None:
        conns.move_to_end(key)
        return (existing, key)

    _evict_stale_profile_db_conns(conns, path_str, keep_key=key)
    conn = sqlite3.connect(_sqlite_ro_uri(db_path), uri=True)
    conns[key] = conn
    conns.move_to_end(key)
    while len(conns) > _SQLITE_RO_CACHE_MAX_CONNS:
        _evicted_key, evicted_conn = conns.popitem(last=False)
        _close_sqlite_quietly(evicted_conn)
    return (conn, key)


def _query_profile_hash_db(db_path: Path, digest: bytes) -> int | None:
    cached = _get_cached_profile_db_conn(db_path)
    if cached is None:
        conn = sqlite3.connect(_sqlite_ro_uri(db_path), uri=True)
        try:
            row = conn.execute(
                "SELECT st FROM st_profiles WHERE h = ?", (digest,)
            ).fetchone()
        finally:
            conn.close()
        return int(row[0]) if row is not None else None

    conn, key = cached
    try:
        row = conn.execute(
            "SELECT st FROM st_profiles WHERE h = ?", (digest,)
        ).fetchone()
    except sqlite3.Error:
        conns = _thread_profile_db_conns()
        conns.pop(key, None)
        _close_sqlite_quietly(conn)
        raise
    return int(row[0]) if row is not None else None


# ---------------------------------------------------------------------------
# FASTA parsing helper
# ---------------------------------------------------------------------------


def _parse_allele_fasta(path: Path, locus: str) -> list[Allele]:
    """Return :class:`Allele` objects parsed from a locus ``.tfa`` file."""
    alleles: list[Allele] = []
    for header, sequence in iter_fasta_records(path):
        _, allele_id = split_allele_header(header, locus=locus)
        alleles.append(Allele(locus, allele_id, sequence))
    return alleles
