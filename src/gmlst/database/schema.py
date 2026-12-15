"""Data structures for MLST schemes, alleles, and ST profiles."""

from __future__ import annotations

import csv
import hashlib
import os
import sqlite3
import tempfile
import threading
from collections import OrderedDict
from dataclasses import dataclass, field
from pathlib import Path

from gmlst.fasta_io import iter_fasta_records
from gmlst.scheme_load_cache import memoized, register_memo
from gmlst.utils import open_text

ProfileRows = tuple[tuple[int, dict[str, str]], ...]
ProfileTable = dict[tuple[str, ...], int]

_MAX_IN_MEMORY_PROFILE_BYTES = 32 * 1024 * 1024  # 32 MB -> on-disk SQLite hash index
_PROFILE_HASH_BYTES = 16
_PROFILE_DB_LOCK = threading.Lock()

# Shared per-process: results are immutable after build and never mutated.
_PROFILE_ROWS_MEMO: OrderedDict[tuple, ProfileRows] = OrderedDict()
_PROFILE_TABLE_MEMO: OrderedDict[tuple, ProfileTable] = OrderedDict()
register_memo("profile_rows", _PROFILE_ROWS_MEMO)
register_memo("profile_tables", _PROFILE_TABLE_MEMO)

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

    # ------------------------------------------------------------------
    # Allele loading
    # ------------------------------------------------------------------

    def load_alleles(self, locus: str) -> list[Allele]:
        """Parse allele FASTA for *locus* and return all alleles."""
        if locus in self._alleles:
            return self._alleles[locus]

        path = self.allele_files.get(locus)
        if path is None:
            raise KeyError(f"Locus '{locus}' not found in scheme '{self.name}'")

        alleles = list(_parse_allele_fasta(path, locus))
        self._alleles[locus] = alleles
        return alleles

    def all_alleles_fasta(self) -> Path:
        """Return a merged FASTA path containing all loci.

        The file is written to the same directory as the allele files the
        first time this method is called.
        """
        from gmlst.fasta_io import merge_fasta_files

        merged = next(iter(self.allele_files.values())).parent / "_all_alleles.fasta"
        if merged.exists():
            return merged
        return merge_fasta_files(list(self.allele_files.values()), merged)

    # ------------------------------------------------------------------
    # ST profile lookup
    # ------------------------------------------------------------------

    def _load_profiles(self) -> None:
        if self._profiles_loaded:
            return
        if self.profile_file is None or not self.profile_file.exists():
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


def _read_profile_rows(path: Path) -> ProfileRows:
    """Parse the profile TSV into ``(st, row)`` pairs, memoized by file identity."""

    def build() -> ProfileRows:
        rows: list[tuple[int, dict[str, str]]] = []
        with open_text(path) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                st_str = row.get("ST") or row.get("st")
                if st_str is None:
                    continue
                try:
                    st = int(st_str)
                except ValueError:
                    continue
                rows.append((st, row))
        return tuple(rows)

    return memoized(_PROFILE_ROWS_MEMO, _file_stat_key(path), build)


def _load_profile_table(path: Path, loci: tuple[str, ...]) -> ProfileTable:
    """Build the ``locus-tuple -> ST`` table for *loci*, memoized per file."""

    def build() -> ProfileTable:
        profiles: ProfileTable = {}
        for st, row in _read_profile_rows(path):
            if any(loc not in row or row.get(loc) in (None, "") for loc in loci):
                continue
            profiles[tuple(str(row[loc]) for loc in loci)] = st
        return profiles

    key = (*_file_stat_key(path), loci)
    return memoized(_PROFILE_TABLE_MEMO, key, build)


def _profile_hash(values: list[str]) -> bytes:
    payload = "\t".join(values).encode("utf-8")
    return hashlib.blake2b(payload, digest_size=_PROFILE_HASH_BYTES).digest()


def _loci_signature(loci: tuple[str, ...]) -> str:
    return hashlib.blake2b("\t".join(loci).encode("utf-8"), digest_size=16).hexdigest()


def _profile_db_is_fresh(
    db_path: Path, *, size: int, mtime_ns: int, loci_sig: str
) -> bool:
    if not db_path.is_file():
        return False
    try:
        conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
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


def _ensure_profile_hash_db(path: Path, loci: tuple[str, ...]) -> Path:
    """Build or reuse an on-disk SQLite exact-hash ST index for large profile TSVs."""
    resolved = path.resolve()
    st_info = resolved.stat()
    loci_sig = _loci_signature(loci)
    pre_dir = resolved.parent / "pre_computed"
    db_path = pre_dir / f"{resolved.stem}_profile_hashes.sqlite"

    if _profile_db_is_fresh(
        db_path, size=st_info.st_size, mtime_ns=st_info.st_mtime_ns, loci_sig=loci_sig
    ):
        return db_path

    with _PROFILE_DB_LOCK:
        if _profile_db_is_fresh(
            db_path,
            size=st_info.st_size,
            mtime_ns=st_info.st_mtime_ns,
            loci_sig=loci_sig,
        ):
            return db_path
        pre_dir.mkdir(parents=True, exist_ok=True)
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
                    "CREATE TABLE meta (key TEXT PRIMARY KEY, val TEXT NOT NULL)"
                )
                conn.execute(
                    "CREATE TABLE st_profiles ("
                    "h BLOB PRIMARY KEY, "
                    "st INTEGER NOT NULL"
                    ") WITHOUT ROWID"
                )
                with open_text(resolved) as fh:
                    header_line = fh.readline()
                    if header_line:
                        cols = header_line.rstrip("\r\n").split("\t")
                        col_idx = {name: idx for idx, name in enumerate(cols)}
                        st_idx = col_idx.get("ST")
                        if st_idx is None:
                            st_idx = col_idx.get("st")
                        locus_indices = [col_idx.get(loc) for loc in loci]
                        if st_idx is not None and all(
                            i is not None for i in locus_indices
                        ):
                            valid_indices = [i for i in locus_indices if i is not None]
                            max_idx = max(st_idx, max(valid_indices))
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
                                        "INSERT OR IGNORE INTO st_profiles "
                                        "VALUES (?, ?)",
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
        except BaseException:
            tmp_path.unlink(missing_ok=True)
            raise
    return db_path


def _query_profile_hash_db(db_path: Path, digest: bytes) -> int | None:
    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        row = conn.execute(
            "SELECT st FROM st_profiles WHERE h = ?", (digest,)
        ).fetchone()
    finally:
        conn.close()
    return int(row[0]) if row is not None else None


# ---------------------------------------------------------------------------
# FASTA parsing helper
# ---------------------------------------------------------------------------


def _parse_allele_fasta(path: Path, locus: str) -> list[Allele]:
    """Yield :class:`Allele` objects from a locus ``.tfa`` file."""
    alleles: list[Allele] = []
    for header, sequence in iter_fasta_records(path):
        current_id = header
        for sep in ("_", "-"):
            if sep in header:
                current_id = header.split(sep, 1)[1]
                break
        alleles.append(Allele(locus, current_id, sequence))
    return alleles
