"""Per-locus length statistics and lazy allele lookup for chewBBACA classification.

Stores only compact per-locus ``(min, mode, max)`` length statistics in memory
(and persists them to ``pre_computed/chew_length_stats.json`` for large cgMLST
schemes), while fetching individual called allele sequences/hashes on demand
through a bounded LRU cache to avoid loading multi-GB allele databases into RAM.
"""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
import threading
from collections import Counter, OrderedDict
from collections.abc import Callable, Iterable, Iterator, Mapping
from pathlib import Path
from typing import overload

from gmlst.aligners.base import split_allele_header
from gmlst.fasta_io import iter_fasta_records
from gmlst.scheme_load_cache import _MEMO_LOCK, memo_store, register_memo

_ChewMetadataKey = tuple[tuple[str, str, int, int], ...]
_ChewStatsMap = dict[str, tuple[int, int, int]]
_ChewMaxIdsMap = dict[str, int]
_ChewBundle = tuple[_ChewStatsMap, _ChewMaxIdsMap]
_CHEW_METADATA_CACHE: OrderedDict[_ChewMetadataKey, _ChewStatsMap] = OrderedDict()
_CHEW_MAX_IDS_CACHE: OrderedDict[_ChewMetadataKey, _ChewMaxIdsMap] = OrderedDict()
register_memo("chew_metadata", _CHEW_METADATA_CACHE)
register_memo("chew_max_ids", _CHEW_MAX_IDS_CACHE)
_STATS_CACHE_VERSION = 2

_AlleleSeqKey = tuple[str, int, int, str]
_LocusFileKey = tuple[str, int, int]
_CHEW_ALLELE_SEQ_CACHE: OrderedDict[_AlleleSeqKey, str | None] = OrderedDict()
_CHEW_ALLELE_SEQ_MAX = 8192
_CHEW_LOCUS_SEQS_MAX_BYTES = 64 * 1024 * 1024
_CHEW_ALLELE_HASH_CACHE: OrderedDict[_AlleleSeqKey, str | None] = OrderedDict()
_CHEW_ALLELE_HASH_MAX = 65536
_CHEW_BUILD_LOCK = threading.RLock()

_IterRecordsFn = Callable[[Path], Iterable[tuple[str, str]]]
_DEFAULT_ITER_FASTA_RECORDS: _IterRecordsFn = iter_fasta_records


def _estimate_locus_dict_bytes(seqs: dict[str, str]) -> int:
    """Estimate memory footprint (bytes) of a cached ``{allele_id: seq}`` dict."""
    return sum(len(aid) + len(seq) + 64 for aid, seq in seqs.items()) + 64


class _LocusSeqCache(OrderedDict[_LocusFileKey, dict[str, str]]):
    """Byte-budgeted LRU cache mapping locus file identity to ``{allele_id: seq}``."""

    def __init__(self) -> None:
        super().__init__()
        self._entry_bytes: dict[_LocusFileKey, int] = {}
        self.total_bytes: int = 0

    def clear(self) -> None:
        super().clear()
        self._entry_bytes.clear()
        self.total_bytes = 0

    def __delitem__(self, key: _LocusFileKey) -> None:
        super().__delitem__(key)
        self.total_bytes -= self._entry_bytes.pop(key, 0)

    def popitem(self, last: bool = True) -> tuple[_LocusFileKey, dict[str, str]]:
        key, value = super().popitem(last=last)
        self.total_bytes -= self._entry_bytes.pop(key, 0)
        return key, value

    def get_locus(self, key: _LocusFileKey) -> dict[str, str] | None:
        seqs = self.get(key)
        if seqs is not None:
            self.move_to_end(key)
        return seqs

    def put_locus(
        self,
        key: _LocusFileKey,
        seqs: dict[str, str],
        max_bytes: int,
    ) -> bool:
        entry_size = _estimate_locus_dict_bytes(seqs)
        if max_bytes <= 0 or entry_size > max_bytes:
            return False
        if key in self:
            del self[key]
        while self and self.total_bytes + entry_size > max_bytes:
            self.popitem(last=False)
        self[key] = seqs
        self._entry_bytes[key] = entry_size
        self.total_bytes += entry_size
        self.move_to_end(key)
        return True


_CHEW_LOCUS_SEQS_CACHE = _LocusSeqCache()
register_memo("chew_allele_seq", _CHEW_ALLELE_SEQ_CACHE)
register_memo("chew_locus_seqs", _CHEW_LOCUS_SEQS_CACHE)
register_memo("chew_allele_hash", _CHEW_ALLELE_HASH_CACHE)


def _stat_locus_file(path: Path) -> _LocusFileKey | None:
    try:
        st = path.stat()
    except OSError:
        return None
    return (str(path), st.st_size, st.st_mtime_ns)


def _is_default_iter(iter_records_fn: _IterRecordsFn | None) -> bool:
    return (
        iter_records_fn is None
        or iter_records_fn is iter_fasta_records
        or iter_records_fn is _DEFAULT_ITER_FASTA_RECORDS
    )


def resolve_allele_id(locus: str, header: str) -> str:
    """Extract the allele identifier from a FASTA header for *locus*."""
    _, allele_id = split_allele_header(header, locus=locus)
    return allele_id


def _mode(values: list[int]) -> int:
    counts = Counter(values)
    best = max(counts.items(), key=lambda item: (item[1], -item[0]))
    return best[0]


def lookup_allele_sequence(
    allele_files: dict[str, Path],
    locus: str,
    allele_id: str,
    *,
    iter_records_fn: _IterRecordsFn | None = None,
    _file_key: _LocusFileKey | None = None,
) -> str | None:
    """Fetch one ``(locus, allele_id)`` sequence on demand with bounded LRU cache."""
    path = allele_files.get(locus)
    if path is None:
        return None
    file_key = _file_key if _file_key is not None else _stat_locus_file(path)
    if file_key is None:
        return None

    if _is_default_iter(iter_records_fn):
        with _MEMO_LOCK:
            locus_seqs = _CHEW_LOCUS_SEQS_CACHE.get_locus(file_key)
            if locus_seqs is not None:
                return locus_seqs.get(allele_id)
            fallback_key: _AlleleSeqKey = (*file_key, allele_id)
            if fallback_key in _CHEW_ALLELE_SEQ_CACHE:
                _CHEW_ALLELE_SEQ_CACHE.move_to_end(fallback_key)
                return _CHEW_ALLELE_SEQ_CACHE[fallback_key]

        effective_iter = (
            iter_fasta_records if iter_records_fn is None else iter_records_fn
        )
        loaded: dict[str, str] = {}
        for header, sequence in effective_iter(path):
            aid = resolve_allele_id(locus, header)
            if aid not in loaded:
                loaded[aid] = sequence.upper()

        found = loaded.get(allele_id)
        with _MEMO_LOCK:
            stored = _CHEW_LOCUS_SEQS_CACHE.put_locus(
                file_key,
                loaded,
                _CHEW_LOCUS_SEQS_MAX_BYTES,
            )
            if not stored:
                fallback_key = (*file_key, allele_id)
                _CHEW_ALLELE_SEQ_CACHE[fallback_key] = found
                _CHEW_ALLELE_SEQ_CACHE.move_to_end(fallback_key)
                while len(_CHEW_ALLELE_SEQ_CACHE) > _CHEW_ALLELE_SEQ_MAX:
                    _CHEW_ALLELE_SEQ_CACHE.popitem(last=False)
        return found

    assert iter_records_fn is not None
    cache_key: _AlleleSeqKey = (*file_key, allele_id)
    with _MEMO_LOCK:
        if cache_key in _CHEW_ALLELE_SEQ_CACHE:
            _CHEW_ALLELE_SEQ_CACHE.move_to_end(cache_key)
            return _CHEW_ALLELE_SEQ_CACHE[cache_key]

    found = None
    for header, sequence in iter_records_fn(path):
        if resolve_allele_id(locus, header) == allele_id:
            found = sequence.upper()
            break

    with _MEMO_LOCK:
        _CHEW_ALLELE_SEQ_CACHE[cache_key] = found
        _CHEW_ALLELE_SEQ_CACHE.move_to_end(cache_key)
        while len(_CHEW_ALLELE_SEQ_CACHE) > _CHEW_ALLELE_SEQ_MAX:
            _CHEW_ALLELE_SEQ_CACHE.popitem(last=False)
    return found


class _LazyAlleleMapBase(Mapping[tuple[str, str], str]):
    """Shared per-instance stat-caching base for lazy allele lookup mappings."""

    def __init__(
        self,
        allele_files: dict[str, Path],
        *,
        iter_records_fn: _IterRecordsFn | None = None,
        _stat_cache: Mapping[str, _LocusFileKey | None] | None = None,
    ) -> None:
        self._allele_files = allele_files
        self._iter_records_fn = iter_records_fn
        self._stat_cache: dict[str, _LocusFileKey | None] = (
            dict(_stat_cache) if _stat_cache is not None else {}
        )

    def _resolve_file_key(self, locus: str) -> _LocusFileKey | None:
        if locus in self._stat_cache:
            return self._stat_cache[locus]
        path = self._allele_files.get(locus)
        file_key = _stat_locus_file(path) if path is not None else None
        self._stat_cache[locus] = file_key
        return file_key

    def __getitem__(self, key: tuple[str, str]) -> str:
        val = self.get(key)
        if val is None:
            raise KeyError(key)
        return val

    def __iter__(self) -> Iterator[tuple[str, str]]:
        return iter(())

    def __len__(self) -> int:
        return 0


class LazyAlleleSequenceMap(_LazyAlleleMapBase):
    """On-demand ``{(locus, allele_id): sequence}`` lookup avoiding full-DB RAM."""

    @overload
    def get(self, key: tuple[str, str]) -> str | None: ...

    @overload
    def get(self, key: tuple[str, str], default: str) -> str: ...

    @overload
    def get[T](self, key: tuple[str, str], default: T) -> str | T: ...

    def get[T](
        self,
        key: tuple[str, str],
        default: T | None = None,
    ) -> str | T | None:
        locus, allele_id = key
        file_key = self._resolve_file_key(locus)
        if file_key is None:
            return default
        seq = lookup_allele_sequence(
            self._allele_files,
            locus,
            allele_id,
            iter_records_fn=self._iter_records_fn,
            _file_key=file_key,
        )
        return default if seq is None else seq


class LazyAlleleHashMap(_LazyAlleleMapBase):
    """On-demand ``{(locus, allele_id): sha256_hex}`` lookup avoiding full-DB RAM."""

    @overload
    def get(self, key: tuple[str, str]) -> str | None: ...

    @overload
    def get(self, key: tuple[str, str], default: str) -> str: ...

    @overload
    def get[T](self, key: tuple[str, str], default: T) -> str | T: ...

    def get[T](
        self,
        key: tuple[str, str],
        default: T | None = None,
    ) -> str | T | None:
        locus, allele_id = key
        file_key = self._resolve_file_key(locus)
        if file_key is None:
            return default
        hash_key: _AlleleSeqKey = (*file_key, allele_id)
        with _MEMO_LOCK:
            if hash_key in _CHEW_ALLELE_HASH_CACHE:
                _CHEW_ALLELE_HASH_CACHE.move_to_end(hash_key)
                cached = _CHEW_ALLELE_HASH_CACHE[hash_key]
                return default if cached is None else cached

        seq = lookup_allele_sequence(
            self._allele_files,
            locus,
            allele_id,
            iter_records_fn=self._iter_records_fn,
            _file_key=file_key,
        )
        digest = (
            hashlib.sha256(seq.encode("ascii")).hexdigest() if seq is not None else None
        )
        with _MEMO_LOCK:
            _CHEW_ALLELE_HASH_CACHE[hash_key] = digest
            _CHEW_ALLELE_HASH_CACHE.move_to_end(hash_key)
            while len(_CHEW_ALLELE_HASH_CACHE) > _CHEW_ALLELE_HASH_MAX:
                _CHEW_ALLELE_HASH_CACHE.popitem(last=False)
        return default if digest is None else digest


def _stats_fingerprint(key: _ChewMetadataKey) -> str:
    h = hashlib.blake2b(digest_size=16)
    for locus, path_str, size, mtime_ns in key:
        h.update(f"{locus}\0{Path(path_str).name}\0{size}\0{mtime_ns}\n".encode())
    return h.hexdigest()


def _stats_cache_path(allele_files: dict[str, Path]) -> Path | None:
    if len(allele_files) < 50:
        return None
    sample_path = next(iter(allele_files.values()), None)
    if sample_path is None:
        return None
    return sample_path.parent / "pre_computed" / "chew_length_stats.json"


def _load_persisted_stats(
    cache_path: Path,
    fingerprint: str,
) -> _ChewBundle | None:
    if not cache_path.is_file():
        return None
    try:
        payload = json.loads(cache_path.read_text(encoding="utf-8"))
        if payload.get("version") != _STATS_CACHE_VERSION:
            return None
        if payload.get("fingerprint") != fingerprint:
            return None
        raw = payload.get("stats")
        raw_max_ids = payload.get("max_ids")
        if not isinstance(raw, dict) or not isinstance(raw_max_ids, dict):
            return None
        stats = {
            str(loc): (int(vals[0]), int(vals[1]), int(vals[2]))
            for loc, vals in raw.items()
        }
        max_ids = {str(loc): int(val) for loc, val in raw_max_ids.items()}
        return stats, max_ids
    except (OSError, ValueError, KeyError, TypeError, IndexError):
        return None


def _save_persisted_stats(
    cache_path: Path,
    fingerprint: str,
    stats: _ChewStatsMap,
    max_ids: _ChewMaxIdsMap,
) -> None:
    try:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp_name = tempfile.mkstemp(
            prefix=".chew_length_stats_",
            suffix=".json",
            dir=cache_path.parent,
        )
        tmp_path = Path(tmp_name)
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                json.dump(
                    {
                        "version": _STATS_CACHE_VERSION,
                        "fingerprint": fingerprint,
                        "stats": stats,
                        "max_ids": max_ids,
                    },
                    fh,
                )
            os.replace(tmp_path, cache_path)
        except BaseException:
            tmp_path.unlink(missing_ok=True)
            raise
    except OSError:
        # Read-only scheme directory: keep stats in memory only.
        return


def _metadata_key(allele_files: dict[str, Path]) -> _ChewMetadataKey:
    entries: list[tuple[str, str, int, int]] = []
    for locus, path in sorted(allele_files.items()):
        st = path.stat()
        entries.append((locus, str(path), st.st_size, st.st_mtime_ns))
    return tuple(entries)


def _compute_stats_and_max_ids(
    allele_files: dict[str, Path],
    key: _ChewMetadataKey,
    iter_records_fn: _IterRecordsFn,
) -> _ChewBundle:
    cache_path = _stats_cache_path(allele_files)
    fp = _stats_fingerprint(key) if cache_path is not None else ""
    if cache_path is not None:
        loaded = _load_persisted_stats(cache_path, fp)
        if loaded is not None:
            return loaded

    stats: _ChewStatsMap = {}
    max_ids: _ChewMaxIdsMap = {}
    for locus, allele_file in allele_files.items():
        lengths: list[int] = []
        max_id = 0
        for header, seq in iter_records_fn(allele_file):
            lengths.append(len(seq))
            aid = resolve_allele_id(locus, header)
            if aid.isdigit():
                aid_int = int(aid)
                if aid_int > max_id:
                    max_id = aid_int
        if lengths:
            stats[locus] = (min(lengths), _mode(lengths), max(lengths))
        max_ids[locus] = max_id

    if cache_path is not None:
        _save_persisted_stats(cache_path, fp, stats, max_ids)
    return stats, max_ids


def _load_chew_bundle(
    allele_files: dict[str, Path],
    key: _ChewMetadataKey,
    iter_records_fn: _IterRecordsFn,
) -> _ChewBundle:
    with _CHEW_BUILD_LOCK:
        with _MEMO_LOCK:
            cached_stats = _CHEW_METADATA_CACHE.get(key)
            cached_max_ids = _CHEW_MAX_IDS_CACHE.get(key)
            if cached_stats is not None and cached_max_ids is not None:
                _CHEW_METADATA_CACHE.move_to_end(key)
                _CHEW_MAX_IDS_CACHE.move_to_end(key)
                return cached_stats, cached_max_ids

        stats, max_ids = _compute_stats_and_max_ids(allele_files, key, iter_records_fn)
        with _MEMO_LOCK:
            memo_store(_CHEW_METADATA_CACHE, key, stats)
            _CHEW_METADATA_CACHE.move_to_end(key)
            memo_store(_CHEW_MAX_IDS_CACHE, key, max_ids)
            _CHEW_MAX_IDS_CACHE.move_to_end(key)
        return stats, max_ids


def load_chew_metadata(
    allele_files: dict[str, Path],
    *,
    iter_records_fn: _IterRecordsFn | None = None,
) -> tuple[
    dict[str, tuple[int, int, int]],
    Mapping[tuple[str, str], str],
    Mapping[tuple[str, str], str],
]:
    """Load per-locus length stats (memoized + persisted) and lazy allele maps."""
    effective_iter = iter_fasta_records if iter_records_fn is None else iter_records_fn
    key = _metadata_key(allele_files)
    with _MEMO_LOCK:
        stats = _CHEW_METADATA_CACHE.get(key)
        if stats is not None:
            _CHEW_METADATA_CACHE.move_to_end(key)
    if stats is None:
        stats, _ = _load_chew_bundle(allele_files, key, effective_iter)
    stat_cache: dict[str, _LocusFileKey | None] = {
        locus: (path_str, size, mtime_ns) for locus, path_str, size, mtime_ns in key
    }
    return (
        stats,
        LazyAlleleHashMap(
            allele_files,
            iter_records_fn=iter_records_fn,
            _stat_cache=stat_cache,
        ),
        LazyAlleleSequenceMap(
            allele_files,
            iter_records_fn=iter_records_fn,
            _stat_cache=stat_cache,
        ),
    )


def load_chew_max_allele_ids(
    allele_files: dict[str, Path],
    *,
    iter_records_fn: _IterRecordsFn | None = None,
) -> dict[str, int]:
    """Return ``{locus: max_numeric_allele_id}`` (memoized + persisted)."""
    effective_iter = iter_fasta_records if iter_records_fn is None else iter_records_fn
    key = _metadata_key(allele_files)
    with _MEMO_LOCK:
        max_ids = _CHEW_MAX_IDS_CACHE.get(key)
        if max_ids is not None:
            _CHEW_MAX_IDS_CACHE.move_to_end(key)
    if max_ids is None:
        _, max_ids = _load_chew_bundle(allele_files, key, effective_iter)
    return max_ids
