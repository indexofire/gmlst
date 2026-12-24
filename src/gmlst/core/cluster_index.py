"""Persistent per-(locus, length) clustered representative & xxh3_128 index.

Compresses large MLST and cgMLST allele databases offline using vectorized
NumPy 95%-identity Hamming clustering stratified by ``(locus, length)``,
and persists a compact binary ``exact_hashes.bin`` table of 128-bit
``xxhash.xxh3_128`` digests alongside ``alleles.fasta`` (the clustered
representatives) and ``cluster_meta.json``.
"""

from __future__ import annotations

import contextlib
import json
import logging
import os
import struct
import tempfile
from collections import OrderedDict
from collections.abc import Callable, Iterator, Mapping
from dataclasses import dataclass
from pathlib import Path
from types import ModuleType

import xxhash

from gmlst.aligners.base import split_allele_id
from gmlst.core.cluster_hash_store import (
    _BINARY_MAGIC_V2,
    _BINARY_MAGIC_V3,
    MmapClusterHashStore,
    StreamingV3HashBuilder,
    open_exact_hashes_v2,
    open_exact_hashes_v3,
    write_exact_hashes_v2,
)
from gmlst.database.atomic import atomic_write_bytes, atomic_write_text
from gmlst.fasta_io import count_fasta_records, iter_fasta_records
from gmlst.metadata_io import read_json_metadata
from gmlst.scheme_load_cache import _MEMO_LOCK, memo_store, register_memo

_fcntl: ModuleType | None
try:
    import fcntl as _fcntl
except ImportError:  # pragma: no cover
    _fcntl = None

_BINARY_MAGIC = b"GMLSTCH1"
_INDEX_VERSION = 1
_DEFAULT_IDENTITY_THRESHOLD = 95.0

_HEADER_STRUCT = struct.Struct("<III")
_U16_STRUCT = struct.Struct("<H")
_U32_STRUCT = struct.Struct("<I")


@dataclass(frozen=True)
class ClusteredSchemeIndex:
    """In-memory view of a persisted clustered representative & hash index."""

    index_dir: Path
    locus_hashes: Mapping[str, Mapping[bytes, tuple[str, ...]]]
    locus_lengths: dict[str, tuple[int, ...]]
    total_alleles: int
    representative_alleles: int

    @property
    def has_global_digest_index(self) -> bool:
        """Return True when the backing hash store exposes V3 global lookup."""
        return (
            isinstance(self.locus_hashes, MmapClusterHashStore)
            and self.locus_hashes.has_global_index
        )

    def lookup_global_digest(
        self,
        digest: bytes,
    ) -> list[tuple[str, tuple[str, ...]]]:
        """Return all ``(locus, allele_ids)`` matching *digest* via V3 global table."""
        if (
            isinstance(self.locus_hashes, MmapClusterHashStore)
            and self.locus_hashes.has_global_index
        ):
            return self.locus_hashes.lookup_global_digest(digest)
        raise ValueError("Global digest lookup is not available on this index")


_ClusterMemoKey = tuple[str, int, int, int, int, str, float]
_CLUSTER_INDEX_MEMO: OrderedDict[_ClusterMemoKey, ClusteredSchemeIndex] = OrderedDict()
register_memo("cluster_index", _CLUSTER_INDEX_MEMO)


def scheme_exceeds_allele_threshold(
    allele_files: dict[str, Path],
    min_alleles: int,
) -> bool:
    """Return True when total allele records across *allele_files* >= *min_alleles*.

    Short-circuits as soon as the running count reaches *min_alleles* so large
    cgMLST schemes only touch the first few files.
    """
    if not allele_files:
        return False
    if min_alleles <= 0:
        return True

    total = 0
    for path in allele_files.values():
        try:
            if path.name.endswith(".gz"):
                total += count_fasta_records(path)
            else:
                data = path.read_bytes()
                if data:
                    total += data.count(b"\n>") + (1 if data.startswith(b">") else 0)
        except OSError:
            continue
        if total >= min_alleles:
            return True
    return False


def extract_allele_id(header: str, locus: str) -> str:
    """Extract the allele identifier from a FASTA header for *locus*.

    Handles multi-underscore locus names (``lmo0001_v2_42`` -> ``"42"``),
    hyphen separators (``arcC-42`` -> ``"42"``), and bare numeric headers
    (``42`` -> ``"42"``).
    """
    token = header.split(None, 1)[0]
    for sep in ("_", "-"):
        prefix = f"{locus}{sep}"
        if token.startswith(prefix):
            return token[len(prefix) :]
    if "_" not in token and "-" not in token:
        return "1" if token == locus else token
    _, allele_id = split_allele_id(token)
    return allele_id


def _cluster_equal_length_group(
    group: list[tuple[str, str]],
    length: int,
    max_mismatch_ratio: float,
) -> list[tuple[str, str]]:
    """Select greedy representatives covering sequences within *max_mismatch_ratio*."""
    if len(group) <= 1:
        return list(group)

    import numpy as np

    joined = "".join(seq for _, seq in group).encode("ascii")
    arr = np.frombuffer(joined, dtype=np.uint8).reshape(len(group), length)
    max_mm = int(length * max_mismatch_ratio)
    alive = np.ones(len(group), dtype=bool)
    representatives: list[tuple[str, str]] = []

    while np.any(alive):
        first = int(np.argmax(alive))
        representatives.append(group[first])
        alive_idx = np.flatnonzero(alive)
        mm = np.count_nonzero(arr[alive_idx] != arr[first], axis=1)
        alive[alive_idx[mm <= max_mm]] = False

    return representatives


def _write_exact_hashes_bin(
    path: Path,
    locus_hashes: dict[str, dict[bytes, tuple[str, ...]]],
    locus_lengths: dict[str, tuple[int, ...]],
    total_alleles: int,
    representative_alleles: int,
) -> None:
    chunks: list[bytes] = [
        _BINARY_MAGIC,
        _HEADER_STRUCT.pack(total_alleles, representative_alleles, len(locus_hashes)),
    ]
    for locus, digest_map in locus_hashes.items():
        locus_bytes = locus.encode("utf-8")
        lengths = locus_lengths.get(locus, ())
        chunks.append(_U16_STRUCT.pack(len(locus_bytes)))
        chunks.append(locus_bytes)
        chunks.append(_U16_STRUCT.pack(len(lengths)))
        if lengths:
            chunks.append(struct.pack(f"<{len(lengths)}I", *lengths))
        chunks.append(_U32_STRUCT.pack(len(digest_map)))
        for digest, allele_ids in digest_map.items():
            ids_bytes = "\t".join(allele_ids).encode("utf-8")
            chunks.append(digest)
            chunks.append(_U16_STRUCT.pack(len(ids_bytes)))
            chunks.append(ids_bytes)
    atomic_write_bytes(path, b"".join(chunks))


def _read_exact_hashes_v1(path: Path, index_dir: Path) -> ClusteredSchemeIndex:
    buf = path.read_bytes()
    mv = memoryview(buf)
    magic_len = len(_BINARY_MAGIC)
    if len(buf) < magic_len + _HEADER_STRUCT.size or buf[:magic_len] != _BINARY_MAGIC:
        raise ValueError(f"Invalid clustered hash index magic in {path}")

    offset = magic_len
    total_alleles, representative_alleles, num_loci = _HEADER_STRUCT.unpack_from(
        buf, offset
    )
    offset += _HEADER_STRUCT.size

    locus_hashes: dict[str, dict[bytes, tuple[str, ...]]] = {}
    locus_lengths: dict[str, tuple[int, ...]] = {}
    u16_unpack = _U16_STRUCT.unpack_from
    u32_unpack = _U32_STRUCT.unpack_from

    for _ in range(num_loci):
        (name_len,) = u16_unpack(buf, offset)
        offset += 2
        locus = bytes(mv[offset : offset + name_len]).decode("utf-8")
        offset += name_len

        (num_lengths,) = u16_unpack(buf, offset)
        offset += 2
        if num_lengths:
            lengths = struct.unpack_from(f"<{num_lengths}I", buf, offset)
            offset += 4 * num_lengths
        else:
            lengths = ()
        locus_lengths[locus] = tuple(int(v) for v in lengths)

        (num_digests,) = u32_unpack(buf, offset)
        offset += 4
        digest_map: dict[bytes, tuple[str, ...]] = {}
        for _ in range(num_digests):
            digest = bytes(mv[offset : offset + 16])
            offset += 16
            (ids_len,) = u16_unpack(buf, offset)
            offset += 2
            ids_raw = bytes(mv[offset : offset + ids_len]).decode("utf-8")
            offset += ids_len
            digest_map[digest] = (
                tuple(ids_raw.split("\t")) if "\t" in ids_raw else (ids_raw,)
            )
        locus_hashes[locus] = digest_map

    if offset != len(buf):
        raise ValueError(
            f"Trailing or truncated bytes in {path}: parsed {offset} of {len(buf)}"
        )

    return ClusteredSchemeIndex(
        index_dir=index_dir,
        locus_hashes=locus_hashes,
        locus_lengths=locus_lengths,
        total_alleles=total_alleles,
        representative_alleles=representative_alleles,
    )


def _open_v2_index(path: Path, index_dir: Path) -> ClusteredSchemeIndex:
    store, locus_lengths, total_alleles, rep_alleles = open_exact_hashes_v2(path)
    return ClusteredSchemeIndex(
        index_dir=index_dir,
        locus_hashes=store,
        locus_lengths=locus_lengths,
        total_alleles=total_alleles,
        representative_alleles=rep_alleles,
    )


def _open_v3_index(path: Path, index_dir: Path) -> ClusteredSchemeIndex:
    store, locus_lengths, total_alleles, rep_alleles = open_exact_hashes_v3(path)
    return ClusteredSchemeIndex(
        index_dir=index_dir,
        locus_hashes=store,
        locus_lengths=locus_lengths,
        total_alleles=total_alleles,
        representative_alleles=rep_alleles,
    )


def _read_exact_hashes_bin(path: Path, index_dir: Path) -> ClusteredSchemeIndex:
    with path.open("rb") as fh:
        magic = fh.read(len(_BINARY_MAGIC_V3))
    if magic == _BINARY_MAGIC_V3:
        return _open_v3_index(path, index_dir)
    if magic == _BINARY_MAGIC_V2:
        return _open_v2_index(path, index_dir)
    if magic != _BINARY_MAGIC:
        raise ValueError(f"Invalid clustered hash index magic in {path}")

    # Legacy V1 index: prefer or auto-build a read-only mmap V2 sidecar
    v2_sidecar = path.parent / "exact_hashes.v2.bin"
    try:
        src_mtime = path.stat().st_mtime_ns
        if v2_sidecar.is_file() and v2_sidecar.stat().st_mtime_ns >= src_mtime:
            return _open_v2_index(v2_sidecar, index_dir)
    except (OSError, ValueError, struct.error):
        pass

    v1_index = _read_exact_hashes_v1(path, index_dir)
    try:
        write_exact_hashes_v2(
            v2_sidecar,
            v1_index.locus_hashes,
            v1_index.locus_lengths,
            v1_index.total_alleles,
            v1_index.representative_alleles,
        )
        return _open_v2_index(v2_sidecar, index_dir)
    except (OSError, ValueError):
        # Read-only cache directory: fall back to the loaded V1 dict
        return v1_index


def _format_rep_header_id(rep_id: str) -> str:
    """Escape ``_``/``-`` in *rep_id* so ``>{locus}_{id}`` splits back to *locus*."""
    if "_" in rep_id or "-" in rep_id:
        return rep_id.replace("_", ".").replace("-", ".")
    return rep_id


@dataclass(frozen=True)
class _LocusClusterBuild:
    """Per-locus clustering output assembled in deterministic locus order."""

    locus: str
    digest_lists: dict[bytes, list[str]]
    sorted_lengths: tuple[int, ...]
    rep_records: bytes
    total_alleles: int
    representative_alleles: int


def _build_locus_cluster(
    locus: str,
    tfa_path: Path,
    max_mismatch_ratio: float,
) -> _LocusClusterBuild:
    """Parse one locus FASTA, deduplicate identical alleles, and cluster reps."""
    by_len: dict[int, list[tuple[str, str]]] = {}
    digest_lists: dict[bytes, list[str]] = {}
    locus_total = 0

    for header, seq in iter_fasta_records(tfa_path):
        if not seq:
            continue
        allele_id = extract_allele_id(header, locus)
        locus_total += 1
        digest = xxhash.xxh3_128_digest(seq.encode("ascii"))
        existing = digest_lists.get(digest)
        if existing is None:
            digest_lists[digest] = [allele_id]
            by_len.setdefault(len(seq), []).append((allele_id, seq))
        elif allele_id not in existing:
            existing.append(allele_id)

    sorted_lengths = tuple(sorted(by_len, reverse=True))
    rep_chunks: list[bytes] = []
    locus_reps = 0
    for length in sorted_lengths:
        reps = _cluster_equal_length_group(
            by_len[length],
            length,
            max_mismatch_ratio,
        )
        locus_reps += len(reps)
        for rep_id, rep_seq in reps:
            safe_rep_id = _format_rep_header_id(rep_id)
            rep_chunks.append(f">{locus}_{safe_rep_id}\n{rep_seq}\n".encode())

    return _LocusClusterBuild(
        locus=locus,
        digest_lists=digest_lists,
        sorted_lengths=sorted_lengths,
        rep_records=b"".join(rep_chunks),
        total_alleles=locus_total,
        representative_alleles=locus_reps,
    )


def _build_and_persist_cluster_index(
    *,
    allele_files: dict[str, Path],
    index_dir: Path,
    fingerprint: str,
    identity_threshold: float,
) -> ClusteredSchemeIndex:
    index_dir.mkdir(parents=True, exist_ok=True)
    reps_fasta = index_dir / "alleles.fasta"
    offsets_file = index_dir / "reps_offsets.json"
    hashes_bin = index_dir / "exact_hashes.bin"
    meta_file = index_dir / "cluster_meta.json"

    # Invalidate cached metadata before mutating any index artifact so an
    # interrupted rebuild cannot leave stale metadata paired with new files.
    meta_file.unlink(missing_ok=True)
    offsets_file.unlink(missing_ok=True)

    max_mismatch_ratio = max(0.0, (100.0 - identity_threshold) / 100.0)
    sorted_loci = sorted(allele_files)
    v3_builder = StreamingV3HashBuilder()
    rep_offsets: dict[str, tuple[int, int]] = {}
    total_alleles = 0
    representative_alleles = 0

    fd, tmp_reps_name = tempfile.mkstemp(
        prefix=".alleles.fasta.",
        suffix=".tmp",
        dir=index_dir,
    )
    tmp_reps_path = Path(tmp_reps_name)
    try:
        pos = 0
        with os.fdopen(fd, "wb") as reps_fh:
            for locus in sorted_loci:
                result = _build_locus_cluster(
                    locus, allele_files[locus], max_mismatch_ratio
                )
                total_alleles += result.total_alleles
                representative_alleles += result.representative_alleles
                if result.rep_records:
                    reps_fh.write(result.rep_records)
                    new_pos = pos + len(result.rep_records)
                    rep_offsets[locus] = (pos, new_pos)
                    pos = new_pos
                v3_builder.add_locus(locus, result.sorted_lengths, result.digest_lists)
        os.replace(tmp_reps_path, reps_fasta)
    except BaseException:
        tmp_reps_path.unlink(missing_ok=True)
        raise

    reps_stat = reps_fasta.stat()
    atomic_write_text(
        offsets_file,
        json.dumps(
            {
                "size": reps_stat.st_size,
                "mtime_ns": reps_stat.st_mtime_ns,
                "offsets": rep_offsets,
            }
        ),
    )
    v3_builder.finish(
        hashes_bin,
        total_alleles=total_alleles,
        representative_alleles=representative_alleles,
    )
    atomic_write_text(
        meta_file,
        json.dumps(
            {
                "version": _INDEX_VERSION,
                "fingerprint": fingerprint,
                "identity_threshold": identity_threshold,
                "total_alleles": total_alleles,
                "representative_alleles": representative_alleles,
            }
        ),
    )
    return _open_v3_index(hashes_bin, index_dir)


@contextlib.contextmanager
def _locked_cluster_index_dir(index_dir: Path) -> Iterator[None]:
    """Serialize clustered index builds across threads and processes via ``flock``.

    Places the lockfile at ``index_dir.parent / f".{index_dir.name}.lock"`` so
    *index_dir* stays clean. Degrades gracefully to an unlocked no-op when
    ``fcntl`` is unavailable or the parent directory is read-only.
    """
    if _fcntl is None:
        yield
        return
    lock_file = None
    try:
        index_dir.parent.mkdir(parents=True, exist_ok=True)
        lock_path = index_dir.parent / f".{index_dir.name or 'root'}.lock"
        lock_file = lock_path.open("a+", encoding="utf-8")
        _fcntl.flock(lock_file.fileno(), _fcntl.LOCK_EX)
    except OSError:
        if lock_file is not None:
            lock_file.close()
        yield
        return
    try:
        yield
    finally:
        try:
            _fcntl.flock(lock_file.fileno(), _fcntl.LOCK_UN)
        finally:
            lock_file.close()


def load_or_build_cluster_index_impl(
    *,
    allele_files: dict[str, Path],
    index_dir: Path,
    force_reindex: bool,
    allele_files_fingerprint_fn: Callable[[dict[str, Path]], str],
    logger: logging.Logger,
    identity_threshold: float = _DEFAULT_IDENTITY_THRESHOLD,
) -> ClusteredSchemeIndex:
    """Load a cached clustered representative/hash index, rebuilding if stale."""
    reps_fasta = index_dir / "alleles.fasta"
    hashes_bin = index_dir / "exact_hashes.bin"
    meta_file = index_dir / "cluster_meta.json"
    fingerprint = allele_files_fingerprint_fn(allele_files)

    def memo_key() -> _ClusterMemoKey | None:
        if not reps_fasta.is_file() or not hashes_bin.is_file():
            return None
        try:
            stat = hashes_bin.stat()
            reps_stat = reps_fasta.stat()
        except OSError:
            return None
        return (
            str(hashes_bin),
            stat.st_mtime_ns,
            stat.st_size,
            reps_stat.st_mtime_ns,
            reps_stat.st_size,
            fingerprint,
            float(identity_threshold),
        )

    def _try_memo_hit() -> ClusteredSchemeIndex | None:
        key = memo_key()
        if key is None:
            return None
        with _MEMO_LOCK:
            if key in _CLUSTER_INDEX_MEMO:
                _CLUSTER_INDEX_MEMO.move_to_end(key)
                return _CLUSTER_INDEX_MEMO[key]
        return None

    def _try_load_from_disk(*, warn_on_error: bool) -> ClusteredSchemeIndex | None:
        if not (reps_fasta.is_file() and hashes_bin.is_file() and meta_file.is_file()):
            return None
        try:
            meta = read_json_metadata(meta_file, default={})
            if (
                isinstance(meta, dict)
                and meta.get("version") == _INDEX_VERSION
                and meta.get("fingerprint") == fingerprint
                and float(meta.get("identity_threshold", -1.0)) == identity_threshold
            ):
                loaded = _read_exact_hashes_bin(hashes_bin, index_dir)
                key = memo_key()
                if key is not None:
                    memo_store(_CLUSTER_INDEX_MEMO, key, loaded)
                logger.info(
                    "Loaded clustered index from %s (%d -> %d reps)",
                    index_dir,
                    loaded.total_alleles,
                    loaded.representative_alleles,
                )
                return loaded
        except (OSError, ValueError, TypeError, struct.error):
            if warn_on_error:
                logger.warning(
                    "Failed to load clustered index from %s; rebuilding",
                    index_dir,
                    exc_info=True,
                )
        return None

    if not force_reindex:
        cached = _try_memo_hit()
        if cached is not None:
            return cached
        loaded = _try_load_from_disk(warn_on_error=False)
        if loaded is not None:
            return loaded

    with _locked_cluster_index_dir(index_dir):
        if not force_reindex:
            cached = _try_memo_hit()
            if cached is not None:
                return cached
            loaded = _try_load_from_disk(warn_on_error=True)
            if loaded is not None:
                return loaded

        built = _build_and_persist_cluster_index(
            allele_files=allele_files,
            index_dir=index_dir,
            fingerprint=fingerprint,
            identity_threshold=identity_threshold,
        )
        new_key = memo_key()
        if new_key is not None:
            memo_store(_CLUSTER_INDEX_MEMO, new_key, built)
        logger.info(
            "Built clustered index at %s (%d alleles -> %d representatives)",
            index_dir,
            built.total_alleles,
            built.representative_alleles,
        )
        return built
