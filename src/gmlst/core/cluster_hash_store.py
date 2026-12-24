"""Memory-mapped compact binary storage for clustered exact-match hashes.

Stores ``xxh3_128`` allele digests backed by read-only ``mmap``.
- V2 stores per-locus sorted 20-byte records (16-byte digest + 4-byte inline
  integer ID or string-pool offset).
- V3 stores a single global sorted digest table (24-byte records: 16-byte
  digest + ``uint32`` locus index + ``uint32`` encoded allele ID) with a
  65,537-entry 16-bit prefix offset directory, serving both Stage-0 global
  CDS lookups and per-locus :class:`MmapGlobalLocusTable` views without
  duplicating a per-locus entry section.

This reduces per-process memory on large cgMLST schemes (e.g. 10.5M alleles
in EnteroBase ``senterica_2``) from ~2.4 GB of Python dictionaries to <20 MB
private RSS while cutting load time from ~3.5s to a few milliseconds and
sharing pages across worker processes.
"""

from __future__ import annotations

import contextlib
import mmap
import os
import struct
import tempfile
from collections.abc import Iterator, Mapping, Sequence
from pathlib import Path
from typing import overload

_BINARY_MAGIC_V2 = b"GMLSTCH2"
_BINARY_MAGIC_V3 = b"GMLSTCH3"
_HEADER_V2_STRUCT = struct.Struct("<IIIQQ")
_HEADER_V3_STRUCT = struct.Struct("<IIIQQQQI")
_U16_STRUCT = struct.Struct("<H")
_U32_STRUCT = struct.Struct("<I")
_U32_PAIR_STRUCT = struct.Struct("<II")
_LOCUS_META_STRUCT = struct.Struct("<QI")
_REC_SIZE = 20
_GLOBAL_REC_SIZE = 24
_GLOBAL_PREFIX_SLOTS = 65537
_GLOBAL_DIR_BYTES = _GLOBAL_PREFIX_SLOTS * 4
_POOL_BIT = 0x80000000
_POOL_MASK = 0x7FFFFFFF
_DEFAULT_MMAP_THRESHOLD_BYTES = 4 * 1024 * 1024


def _encode_inline_id(allele_ids: Sequence[str]) -> int | None:
    """Return an inline uint31 encoding when *allele_ids* is a single canonical int."""
    if len(allele_ids) != 1:
        return None
    aid = allele_ids[0]
    if not aid or not aid.isascii() or not aid.isdigit():
        return None
    if len(aid) > 1 and aid[0] == "0":
        return None
    val = int(aid)
    if 0 <= val < _POOL_BIT:
        return val
    return None


def _decode_encoded_ids(
    mm: mmap.mmap | bytes,
    encoded: int,
    pool_offset: int,
    pool_limit: int,
) -> tuple[str, ...]:
    """Decode an inline uint31 or string-pool allele ID tuple from *mm*."""
    if not (encoded & _POOL_BIT):
        return (str(encoded),)
    pool_pos = pool_offset + (encoded & _POOL_MASK)
    if pool_pos + 2 > pool_limit:
        raise ValueError("Corrupt clustered hash string pool offset")
    (raw_len,) = _U16_STRUCT.unpack_from(mm, pool_pos)
    if pool_pos + 2 + raw_len > pool_limit:
        raise ValueError("Truncated clustered hash string pool entry")
    raw = mm[pool_pos + 2 : pool_pos + 2 + raw_len].decode("utf-8")
    return tuple(raw.split("\t")) if "\t" in raw else (raw,)


def write_exact_hashes_v2(
    path: Path,
    locus_hashes: Mapping[str, Mapping[bytes, tuple[str, ...]]],
    locus_lengths: Mapping[str, tuple[int, ...]],
    total_alleles: int,
    representative_alleles: int,
) -> None:
    """Atomically write a V2 sorted mmap-friendly exact-hash table to *path*."""
    header_size = len(_BINARY_MAGIC_V2) + _HEADER_V2_STRUCT.size
    entry_chunks: list[bytes] = []
    pool_chunks: list[bytes] = []
    pool_pos = 0
    toc_entries: list[tuple[str, tuple[int, ...], int, int]] = []
    cur_offset = header_size

    pack_u16 = _U16_STRUCT.pack
    pack_u32 = _U32_STRUCT.pack

    for locus, digest_map in locus_hashes.items():
        lengths = tuple(locus_lengths.get(locus, ()))
        sorted_items = sorted(digest_map.items(), key=lambda kv: kv[0])
        entries_offset = cur_offset
        num_digests = len(sorted_items)

        if num_digests:
            rec_parts: list[bytes] = []
            for digest, allele_ids in sorted_items:
                inline = _encode_inline_id(allele_ids)
                if inline is not None:
                    encoded = inline
                else:
                    if pool_pos > _POOL_MASK:
                        raise ValueError("String pool exceeded 2 GiB limit")
                    encoded = _POOL_BIT | pool_pos
                    raw_ids = "\t".join(allele_ids).encode("utf-8")
                    if len(raw_ids) > 0xFFFF:
                        raise ValueError(
                            f"Allele ID list too large for {locus}: {len(raw_ids)}B"
                        )
                    pool_chunks.append(pack_u16(len(raw_ids)))
                    pool_chunks.append(raw_ids)
                    pool_pos += 2 + len(raw_ids)
                rec_parts.append(digest)
                rec_parts.append(pack_u32(encoded))
            entry_chunks.append(b"".join(rec_parts))
            cur_offset += num_digests * _REC_SIZE

        toc_entries.append((locus, lengths, entries_offset, num_digests))

    pool_offset = cur_offset
    toc_offset = pool_offset + pool_pos

    toc_chunks: list[bytes] = []
    for locus, lengths, entries_offset, num_digests in toc_entries:
        name_bytes = locus.encode("utf-8")
        toc_chunks.append(pack_u16(len(name_bytes)))
        toc_chunks.append(name_bytes)
        toc_chunks.append(pack_u16(len(lengths)))
        if lengths:
            toc_chunks.append(struct.pack(f"<{len(lengths)}I", *lengths))
        toc_chunks.append(_LOCUS_META_STRUCT.pack(entries_offset, num_digests))

    header = _BINARY_MAGIC_V2 + _HEADER_V2_STRUCT.pack(
        total_alleles,
        representative_alleles,
        len(toc_entries),
        toc_offset,
        pool_offset,
    )

    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
    )
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(header)
            for chunk in entry_chunks:
                fh.write(chunk)
            for chunk in pool_chunks:
                fh.write(chunk)
            for chunk in toc_chunks:
                fh.write(chunk)
        os.replace(tmp_path, path)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise


class StreamingV3HashBuilder:
    """Incrementally build a single-table V3 global exact-hash file.

    Accepts one locus at a time via :meth:`add_locus` so callers never hold a
    full scheme's Python hash dictionaries in RAM, then sorts each of the 256
    radix buckets in C via NumPy during :meth:`finish`.
    """

    def __init__(self) -> None:
        self._pool_chunks: list[bytes] = []
        self._pool_pos = 0
        self._toc_entries: list[tuple[str, tuple[int, ...], int]] = []
        self._global_buckets: list[bytearray] = [bytearray() for _ in range(256)]
        self._global_count = 0

    def add_locus(
        self,
        locus: str,
        lengths: Sequence[int],
        digest_map: Mapping[bytes, Sequence[str]],
    ) -> None:
        """Append all ``(digest, allele_ids)`` records for *locus*."""
        locus_idx = len(self._toc_entries)
        if locus_idx > 0xFFFFFFFF:
            raise ValueError("Locus count exceeded uint32 limit")

        num_digests = len(digest_map)
        if self._global_count + num_digests > 0xFFFFFFFF:
            raise ValueError("Global digest count exceeded uint32 limit")

        if num_digests:
            pack_u16 = _U16_STRUCT.pack
            pack_pair = _U32_PAIR_STRUCT.pack
            buckets = self._global_buckets
            pool_chunks = self._pool_chunks
            pool_pos = self._pool_pos

            for digest, allele_ids in digest_map.items():
                if len(digest) != 16:
                    raise ValueError(
                        f"Expected 16-byte digest for {locus}, got {len(digest)}B"
                    )
                inline = _encode_inline_id(allele_ids)
                if inline is not None:
                    encoded = inline
                else:
                    if pool_pos > _POOL_MASK:
                        raise ValueError("String pool exceeded 2 GiB limit")
                    encoded = _POOL_BIT | pool_pos
                    raw_ids = "\t".join(allele_ids).encode("utf-8")
                    if len(raw_ids) > 0xFFFF:
                        raise ValueError(
                            f"Allele ID list too large for {locus}: {len(raw_ids)}B"
                        )
                    pool_chunks.append(pack_u16(len(raw_ids)))
                    pool_chunks.append(raw_ids)
                    pool_pos += 2 + len(raw_ids)
                bucket = buckets[digest[0]]
                bucket += digest
                bucket += pack_pair(locus_idx, encoded)

            self._pool_pos = pool_pos
            self._global_count += num_digests

        self._toc_entries.append((locus, tuple(int(v) for v in lengths), num_digests))

    def finish(
        self,
        path: Path,
        *,
        total_alleles: int,
        representative_alleles: int,
    ) -> None:
        """Sort radix buckets in C via NumPy and atomically write V3 to *path*."""
        import numpy as np

        pack_u16 = _U16_STRUCT.pack
        pack_u32 = _U32_STRUCT.pack
        toc_chunks: list[bytes] = []
        for locus, lengths, num_digests in self._toc_entries:
            name_bytes = locus.encode("utf-8")
            toc_chunks.append(pack_u16(len(name_bytes)))
            toc_chunks.append(name_bytes)
            toc_chunks.append(pack_u16(len(lengths)))
            if lengths:
                toc_chunks.append(struct.pack(f"<{len(lengths)}I", *lengths))
            toc_chunks.append(pack_u32(num_digests))
        toc_bytes = b"".join(toc_chunks)

        header_size = len(_BINARY_MAGIC_V3) + _HEADER_V3_STRUCT.size
        pool_offset = header_size
        toc_offset = pool_offset + self._pool_pos
        global_dir_offset = toc_offset + len(toc_bytes)
        global_entries_offset = global_dir_offset + _GLOBAL_DIR_BYTES

        header = _BINARY_MAGIC_V3 + _HEADER_V3_STRUCT.pack(
            total_alleles,
            representative_alleles,
            len(self._toc_entries),
            toc_offset,
            pool_offset,
            global_dir_offset,
            global_entries_offset,
            self._global_count,
        )

        path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp_name = tempfile.mkstemp(
            prefix=f".{path.name}.",
            suffix=".tmp",
            dir=path.parent,
        )
        tmp_path = Path(tmp_name)
        try:
            with os.fdopen(fd, "wb") as fh:
                fh.write(header)
                for chunk in self._pool_chunks:
                    fh.write(chunk)
                fh.write(toc_bytes)
                fh.write(b"\x00" * _GLOBAL_DIR_BYTES)

                prefix_dir = [0] * _GLOBAL_PREFIX_SLOTS
                running = 0
                for b0 in range(256):
                    bucket = self._global_buckets[b0]
                    self._global_buckets[b0] = bytearray()
                    base_prefix = b0 << 8
                    if bucket:
                        u8 = np.frombuffer(bucket, dtype=np.uint8).reshape(
                            -1, _GLOBAL_REC_SIZE
                        )
                        be_u64 = np.frombuffer(bucket, dtype=">u8")
                        d_hi = be_u64[0::3].astype(np.uint64)
                        order = np.argsort(d_hi, kind="stable")
                        d_hi_sorted = d_hi[order]
                        if len(d_hi_sorted) > 1:
                            eq = d_hi_sorted[1:] == d_hi_sorted[:-1]
                            if bool(np.any(eq)):
                                be_lo = be_u64[1::3]
                                diff_mask = np.empty(len(d_hi_sorted) + 1, dtype=bool)
                                diff_mask[0] = True
                                diff_mask[-1] = True
                                diff_mask[1:-1] = ~eq
                                bounds = np.flatnonzero(diff_mask)
                                run_lens = bounds[1:] - bounds[:-1]
                                for s_idx in np.flatnonzero(run_lens > 1):
                                    a = int(bounds[s_idx])
                                    b_end = int(bounds[s_idx + 1])
                                    sub_idx = order[a:b_end]
                                    sub_lo = be_lo[sub_idx].astype(np.uint64)
                                    order[a:b_end] = sub_idx[
                                        np.argsort(sub_lo, kind="stable")
                                    ]
                        sorted_u8 = u8[order]
                        del d_hi_sorted, d_hi, order, be_u64, u8
                        b1_counts: list[int] = np.bincount(
                            sorted_u8[:, 1], minlength=256
                        ).tolist()
                        for b1 in range(256):
                            prefix_dir[base_prefix | b1] = running
                            running += b1_counts[b1]
                        fh.write(memoryview(sorted_u8.ravel()))
                        del sorted_u8
                    else:
                        for b1 in range(256):
                            prefix_dir[base_prefix | b1] = running
                prefix_dir[65536] = running

                fh.seek(global_dir_offset)
                fh.write(struct.pack(f"<{_GLOBAL_PREFIX_SLOTS}I", *prefix_dir))

            os.replace(tmp_path, path)
        except BaseException:
            tmp_path.unlink(missing_ok=True)
            raise


def write_exact_hashes_v3(
    path: Path,
    locus_hashes: Mapping[str, Mapping[bytes, tuple[str, ...]]],
    locus_lengths: Mapping[str, tuple[int, ...]],
    total_alleles: int,
    representative_alleles: int,
) -> None:
    """Atomically write a single-table V3 global prefix-indexed exact-hash file."""
    builder = StreamingV3HashBuilder()
    for locus, digest_map in locus_hashes.items():
        builder.add_locus(locus, locus_lengths.get(locus, ()), digest_map)
    builder.finish(
        path,
        total_alleles=total_alleles,
        representative_alleles=representative_alleles,
    )


class _MmapBuffer:
    """Refcounted owner of a ``(buf, fh)`` backing buffer shared by views.

    Both :class:`MmapClusterHashStore` and every :class:`MmapLocusHashTable`
    hold a reference to the same :class:`_MmapBuffer`, so GC'ing the parent
    store while a caller still retains a per-locus table keeps the ``mmap``
    alive until the last view is released. Explicit :meth:`close` closes the
    mapping deterministically and marks all views closed with a clear error.
    """

    __slots__ = ("buf", "_fh", "_closed")

    def __init__(self, buf: mmap.mmap | bytes, fh: object | None) -> None:
        self.buf: mmap.mmap | bytes = buf
        self._fh: object | None = fh
        self._closed = False

    @property
    def closed(self) -> bool:
        return self._closed

    def require_open(self) -> mmap.mmap | bytes:
        if self._closed:
            raise ValueError("MmapClusterHashStore is closed")
        return self.buf

    def close(self) -> None:
        if self._closed:
            return
        self._closed = True
        buf = self.buf
        self.buf = b""
        if isinstance(buf, mmap.mmap):
            # Exported memoryviews may still reference the buffer during GC.
            with contextlib.suppress(BufferError):
                buf.close()
        fh = self._fh
        self._fh = None
        if fh is not None:
            close_fn = getattr(fh, "close", None)
            if callable(close_fn):
                close_fn()

    def __del__(self) -> None:
        self.close()


class MmapLocusHashTable(Mapping[bytes, tuple[str, ...]]):
    """Read-only sorted binary-search mapping for a single locus's xxh3_128 hashes."""

    __slots__ = ("_owner", "_start", "_count", "_pool_offset", "_pool_end")

    def __init__(
        self,
        mm: _MmapBuffer | mmap.mmap | bytes,
        start: int,
        count: int,
        pool_offset: int,
        pool_end: int | None = None,
    ) -> None:
        self._owner = mm if isinstance(mm, _MmapBuffer) else _MmapBuffer(mm, None)
        self._start = start
        self._count = count
        self._pool_offset = pool_offset
        self._pool_end = pool_end

    def _decode_at(self, mm: mmap.mmap | bytes, val_pos: int) -> tuple[str, ...]:
        (encoded,) = _U32_STRUCT.unpack_from(mm, val_pos)
        pool_limit = self._pool_end if self._pool_end is not None else len(mm)
        return _decode_encoded_ids(mm, encoded, self._pool_offset, pool_limit)

    def _find_pos(self, mm: mmap.mmap | bytes, digest: bytes) -> int:
        if not isinstance(digest, (bytes, bytearray)) or len(digest) != 16:
            return -1
        lo = 0
        hi = self._count
        base = self._start
        while lo < hi:
            mid = (lo + hi) >> 1
            pos = base + mid * _REC_SIZE
            cur = mm[pos : pos + 16]
            if cur < digest:
                lo = mid + 1
            elif cur > digest:
                hi = mid
            else:
                return pos
        return -1

    @overload
    def get(self, key: bytes) -> tuple[str, ...] | None: ...

    @overload
    def get(self, key: bytes, default: tuple[str, ...]) -> tuple[str, ...]: ...

    @overload
    def get[T](self, key: bytes, default: T) -> tuple[str, ...] | T: ...

    def get[T](
        self,
        key: bytes,
        default: T | None = None,
    ) -> tuple[str, ...] | T | None:
        mm = self._owner.require_open()
        pos = self._find_pos(mm, key)
        if pos < 0:
            return default
        return self._decode_at(mm, pos + 16)

    def __getitem__(self, key: bytes) -> tuple[str, ...]:
        mm = self._owner.require_open()
        pos = self._find_pos(mm, key)
        if pos < 0:
            raise KeyError(key)
        return self._decode_at(mm, pos + 16)

    def __contains__(self, key: object) -> bool:
        mm = self._owner.require_open()
        if not isinstance(key, (bytes, bytearray)):
            return False
        return self._find_pos(mm, bytes(key)) >= 0

    def __len__(self) -> int:
        return self._count

    def __iter__(self) -> Iterator[bytes]:
        self._owner.require_open()
        base = self._start
        for idx in range(self._count):
            mm = self._owner.require_open()
            pos = base + idx * _REC_SIZE
            yield mm[pos : pos + 16]


class MmapGlobalLocusTable(Mapping[bytes, tuple[str, ...]]):
    """Per-locus view over a V3 global prefix-indexed digest table."""

    __slots__ = (
        "_owner",
        "_locus_idx",
        "_count",
        "_pool_offset",
        "_pool_end",
        "_global_dir_offset",
        "_global_entries_offset",
        "_global_count",
    )

    def __init__(
        self,
        mm: _MmapBuffer | mmap.mmap | bytes,
        *,
        locus_idx: int,
        count: int,
        pool_offset: int,
        pool_end: int,
        global_dir_offset: int,
        global_entries_offset: int,
        global_count: int,
    ) -> None:
        self._owner = mm if isinstance(mm, _MmapBuffer) else _MmapBuffer(mm, None)
        self._locus_idx = locus_idx
        self._count = count
        self._pool_offset = pool_offset
        self._pool_end = pool_end
        self._global_dir_offset = global_dir_offset
        self._global_entries_offset = global_entries_offset
        self._global_count = global_count

    def _find_encoded(self, mm: mmap.mmap | bytes, digest: bytes) -> int | None:
        if (
            not isinstance(digest, (bytes, bytearray))
            or len(digest) != 16
            or self._count == 0
            or self._global_count == 0
        ):
            return None
        if isinstance(digest, bytearray):
            digest = bytes(digest)

        prefix = (digest[0] << 8) | digest[1]
        lo, hi = _U32_PAIR_STRUCT.unpack_from(
            mm, self._global_dir_offset + (prefix << 2)
        )
        if lo > hi or hi > self._global_count:
            raise ValueError("Corrupt V3 global prefix directory")
        if lo == hi:
            return None

        ent_off = self._global_entries_offset
        left = lo
        right = hi
        while left < right:
            mid = (left + right) >> 1
            pos = ent_off + mid * _GLOBAL_REC_SIZE
            if mm[pos : pos + 16] < digest:
                left = mid + 1
            else:
                right = mid

        target_locus = self._locus_idx
        idx = left
        while idx < hi:
            pos = ent_off + idx * _GLOBAL_REC_SIZE
            if mm[pos : pos + 16] != digest:
                break
            rec_locus_idx, encoded = _U32_PAIR_STRUCT.unpack_from(mm, pos + 16)
            if rec_locus_idx == target_locus:
                return encoded
            if rec_locus_idx > target_locus:
                break
            idx += 1
        return None

    @overload
    def get(self, key: bytes) -> tuple[str, ...] | None: ...

    @overload
    def get(self, key: bytes, default: tuple[str, ...]) -> tuple[str, ...]: ...

    @overload
    def get[T](self, key: bytes, default: T) -> tuple[str, ...] | T: ...

    def get[T](
        self,
        key: bytes,
        default: T | None = None,
    ) -> tuple[str, ...] | T | None:
        mm = self._owner.require_open()
        encoded = self._find_encoded(mm, key)
        if encoded is None:
            return default
        return _decode_encoded_ids(mm, encoded, self._pool_offset, self._pool_end)

    def __getitem__(self, key: bytes) -> tuple[str, ...]:
        mm = self._owner.require_open()
        encoded = self._find_encoded(mm, key)
        if encoded is None:
            raise KeyError(key)
        return _decode_encoded_ids(mm, encoded, self._pool_offset, self._pool_end)

    def __contains__(self, key: object) -> bool:
        mm = self._owner.require_open()
        if not isinstance(key, (bytes, bytearray)):
            return False
        return self._find_encoded(mm, bytes(key)) is not None

    def __len__(self) -> int:
        return self._count

    def __iter__(self) -> Iterator[bytes]:
        self._owner.require_open()
        if self._count == 0 or self._global_count == 0:
            return
        ent_off = self._global_entries_offset
        end_off = ent_off + self._global_count * _GLOBAL_REC_SIZE
        target = _U32_STRUCT.pack(self._locus_idx)
        yielded = 0
        for pos in range(ent_off, end_off, _GLOBAL_REC_SIZE):
            mm = self._owner.require_open()
            if mm[pos + 16 : pos + 20] == target:
                yield bytes(mm[pos : pos + 16])
                yielded += 1
                if yielded >= self._count:
                    break


class MmapClusterHashStore(Mapping[str, Mapping[bytes, tuple[str, ...]]]):
    """Read-only mmap-backed ``{locus: {digest: (allele_id, ...)}}`` mapping."""

    def __init__(
        self,
        path: Path,
        fh: object | None,
        mm: _MmapBuffer | mmap.mmap | bytes,
        tables: Mapping[str, Mapping[bytes, tuple[str, ...]]],
        file_identity: tuple[str, int, int],
        *,
        locus_names: tuple[str, ...] = (),
        pool_offset: int = 0,
        pool_end: int = 0,
        global_dir_offset: int | None = None,
        global_entries_offset: int | None = None,
        global_count: int = 0,
    ) -> None:
        self._path = path
        self._owner = mm if isinstance(mm, _MmapBuffer) else _MmapBuffer(mm, fh)
        self._tables = tables
        self._file_identity = file_identity
        self._locus_names = locus_names
        self._pool_offset = pool_offset
        self._pool_end = pool_end
        self._global_dir_offset = global_dir_offset
        self._global_entries_offset = global_entries_offset
        self._global_count = global_count

    @property
    def closed(self) -> bool:
        return self._owner.closed

    @property
    def has_global_index(self) -> bool:
        """Return True when a V3 global digest table is present."""
        return (
            self._global_dir_offset is not None
            and self._global_entries_offset is not None
        )

    def close(self) -> None:
        self._owner.close()

    def lookup_global_digest(
        self,
        digest: bytes,
    ) -> list[tuple[str, tuple[str, ...]]]:
        """Return all ``(locus_name, allele_ids)`` matching 16-byte *digest*."""
        mm = self._owner.require_open()
        dir_off = self._global_dir_offset
        ent_off = self._global_entries_offset
        if dir_off is None or ent_off is None:
            raise ValueError("Global digest table is not available in this store")
        if not isinstance(digest, (bytes, bytearray)) or len(digest) != 16:
            return []
        if self._global_count == 0:
            return []
        if isinstance(digest, bytearray):
            digest = bytes(digest)

        prefix = (digest[0] << 8) | digest[1]
        lo, hi = _U32_PAIR_STRUCT.unpack_from(mm, dir_off + (prefix << 2))
        if lo > hi or hi > self._global_count:
            raise ValueError("Corrupt V3 global prefix directory")
        if lo == hi:
            return []

        left = lo
        right = hi
        while left < right:
            mid = (left + right) >> 1
            pos = ent_off + mid * _GLOBAL_REC_SIZE
            if mm[pos : pos + 16] < digest:
                left = mid + 1
            else:
                right = mid

        hits: list[tuple[str, tuple[str, ...]]] = []
        idx = left
        locus_names = self._locus_names
        num_loci = len(locus_names)
        while idx < hi:
            pos = ent_off + idx * _GLOBAL_REC_SIZE
            if mm[pos : pos + 16] != digest:
                break
            locus_idx, encoded = _U32_PAIR_STRUCT.unpack_from(mm, pos + 16)
            if locus_idx >= num_loci:
                raise ValueError("Corrupt V3 global locus index")
            allele_ids = _decode_encoded_ids(
                mm, encoded, self._pool_offset, self._pool_end
            )
            hits.append((locus_names[locus_idx], allele_ids))
            idx += 1
        return hits

    @overload
    def get(self, key: str) -> Mapping[bytes, tuple[str, ...]] | None: ...

    @overload
    def get(
        self, key: str, default: Mapping[bytes, tuple[str, ...]]
    ) -> Mapping[bytes, tuple[str, ...]]: ...

    @overload
    def get[T](self, key: str, default: T) -> Mapping[bytes, tuple[str, ...]] | T: ...

    def get[T](
        self,
        key: str,
        default: T | None = None,
    ) -> Mapping[bytes, tuple[str, ...]] | T | None:
        self._owner.require_open()
        return self._tables.get(key, default)

    def __getitem__(self, key: str) -> Mapping[bytes, tuple[str, ...]]:
        self._owner.require_open()
        return self._tables[key]

    def __contains__(self, key: object) -> bool:
        return key in self._tables

    def __len__(self) -> int:
        return len(self._tables)

    def __iter__(self) -> Iterator[str]:
        return iter(self._tables)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, MmapClusterHashStore) and (
            self._file_identity == other._file_identity
        ):
            return True
        return super().__eq__(other)


def _open_backing_buffer(
    resolved: Path,
    file_size: int,
    mmap_threshold_bytes: int,
) -> _MmapBuffer:
    """Open *resolved* via ``mmap`` when large, or compact ``bytes`` when small."""
    use_mmap = file_size >= mmap_threshold_bytes
    fh: object | None = None
    buf: mmap.mmap | bytes
    if use_mmap:
        fh = resolved.open("rb")
        try:
            buf = mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ)
        except BaseException:
            fh.close()
            raise
    else:
        buf = resolved.read_bytes()
    return _MmapBuffer(buf, fh)


def _parse_toc(
    buf: mmap.mmap | bytes,
    owner: _MmapBuffer,
    *,
    num_loci: int,
    header_size: int,
    pool_offset: int,
    toc_offset: int,
    toc_end: int,
    resolved: Path,
    version_label: str,
) -> tuple[
    dict[str, MmapLocusHashTable],
    dict[str, tuple[int, ...]],
    tuple[str, ...],
]:
    """Parse and validate per-locus TOC entries in ``[toc_offset, toc_end)``."""
    offset = toc_offset
    tables: dict[str, MmapLocusHashTable] = {}
    locus_lengths: dict[str, tuple[int, ...]] = {}
    locus_names: list[str] = []
    u16_unpack = _U16_STRUCT.unpack_from
    meta_unpack = _LOCUS_META_STRUCT.unpack_from

    for _ in range(num_loci):
        if offset + 2 > toc_end:
            raise ValueError(
                f"Truncated {version_label} TOC locus name length in {resolved}"
            )
        (name_len,) = u16_unpack(buf, offset)
        offset += 2
        if offset + name_len > toc_end:
            raise ValueError(f"Truncated {version_label} TOC locus name in {resolved}")
        locus = buf[offset : offset + name_len].decode("utf-8")
        offset += name_len

        if offset + 2 > toc_end:
            raise ValueError(
                f"Truncated {version_label} TOC lengths count in {resolved}"
            )
        (num_lengths,) = u16_unpack(buf, offset)
        offset += 2
        lengths_bytes = 4 * num_lengths
        if offset + lengths_bytes > toc_end:
            raise ValueError(
                f"Truncated {version_label} TOC lengths for {locus} in {resolved}"
            )
        if num_lengths:
            lengths = struct.unpack_from(f"<{num_lengths}I", buf, offset)
            offset += lengths_bytes
        else:
            lengths = ()
        locus_lengths[locus] = tuple(int(v) for v in lengths)

        if offset + _LOCUS_META_STRUCT.size > toc_end:
            raise ValueError(
                f"Truncated {version_label} TOC metadata for {locus} in {resolved}"
            )
        entries_offset, num_digests = meta_unpack(buf, offset)
        offset += _LOCUS_META_STRUCT.size
        end_offset = entries_offset + num_digests * _REC_SIZE
        if (
            (num_digests > 0 and entries_offset < header_size)
            or entries_offset > pool_offset
            or end_offset > pool_offset
        ):
            raise ValueError(
                f"Corrupt {version_label} locus span for {locus} in {resolved}"
            )
        tables[locus] = MmapLocusHashTable(
            owner,
            entries_offset,
            num_digests,
            pool_offset,
            pool_end=toc_offset,
        )
        locus_names.append(locus)

    if offset != toc_end:
        raise ValueError(
            f"Trailing or truncated TOC bytes in {resolved}: "
            f"parsed {offset} of {toc_end}"
        )

    return tables, locus_lengths, tuple(locus_names)


def open_exact_hashes_v2(
    path: Path,
    *,
    mmap_threshold_bytes: int = _DEFAULT_MMAP_THRESHOLD_BYTES,
) -> tuple[MmapClusterHashStore, dict[str, tuple[int, ...]], int, int]:
    """Open a V2 exact-hash file (``mmap`` when large, compact ``bytes`` when small)."""
    resolved = path.resolve()
    st = resolved.stat()
    header_size = len(_BINARY_MAGIC_V2) + _HEADER_V2_STRUCT.size
    if st.st_size < header_size:
        raise ValueError(f"Truncated V2 clustered hash index: {resolved}")

    owner = _open_backing_buffer(resolved, st.st_size, mmap_threshold_bytes)
    try:
        buf = owner.buf
        buf_len = len(buf)
        if buf_len < header_size:
            raise ValueError(f"Truncated V2 clustered hash index: {resolved}")
        if buf[: len(_BINARY_MAGIC_V2)] != _BINARY_MAGIC_V2:
            raise ValueError(f"Invalid V2 clustered hash index magic in {resolved}")

        total_alleles, rep_alleles, num_loci, toc_offset, pool_offset = (
            _HEADER_V2_STRUCT.unpack_from(buf, len(_BINARY_MAGIC_V2))
        )
        if (
            pool_offset < header_size
            or toc_offset < pool_offset
            or toc_offset > buf_len
        ):
            raise ValueError(f"Corrupt V2 section offsets in {resolved}")

        tables, locus_lengths, locus_names = _parse_toc(
            buf,
            owner,
            num_loci=num_loci,
            header_size=header_size,
            pool_offset=pool_offset,
            toc_offset=toc_offset,
            toc_end=buf_len,
            resolved=resolved,
            version_label="V2",
        )
    except BaseException:
        owner.close()
        raise

    store = MmapClusterHashStore(
        path=resolved,
        fh=None,
        mm=owner,
        tables=tables,
        file_identity=(str(resolved), st.st_mtime_ns, buf_len),
        locus_names=locus_names,
        pool_offset=pool_offset,
        pool_end=toc_offset,
    )
    return store, locus_lengths, total_alleles, rep_alleles


def _parse_v3_toc(
    buf: mmap.mmap | bytes,
    owner: _MmapBuffer,
    *,
    num_loci: int,
    pool_offset: int,
    toc_offset: int,
    toc_end: int,
    global_dir_offset: int,
    global_entries_offset: int,
    global_count: int,
    resolved: Path,
) -> tuple[
    dict[str, MmapGlobalLocusTable],
    dict[str, tuple[int, ...]],
    tuple[str, ...],
]:
    """Parse and validate V3 per-locus TOC entries in ``[toc_offset, toc_end)``."""
    offset = toc_offset
    tables: dict[str, MmapGlobalLocusTable] = {}
    locus_lengths: dict[str, tuple[int, ...]] = {}
    locus_names: list[str] = []
    total_digests = 0
    u16_unpack = _U16_STRUCT.unpack_from
    u32_unpack = _U32_STRUCT.unpack_from

    for locus_idx in range(num_loci):
        if offset + 2 > toc_end:
            raise ValueError(f"Truncated V3 TOC locus name length in {resolved}")
        (name_len,) = u16_unpack(buf, offset)
        offset += 2
        if offset + name_len > toc_end:
            raise ValueError(f"Truncated V3 TOC locus name in {resolved}")
        locus = buf[offset : offset + name_len].decode("utf-8")
        offset += name_len

        if offset + 2 > toc_end:
            raise ValueError(f"Truncated V3 TOC lengths count in {resolved}")
        (num_lengths,) = u16_unpack(buf, offset)
        offset += 2
        lengths_bytes = 4 * num_lengths
        if offset + lengths_bytes > toc_end:
            raise ValueError(f"Truncated V3 TOC lengths for {locus} in {resolved}")
        if num_lengths:
            lengths = struct.unpack_from(f"<{num_lengths}I", buf, offset)
            offset += lengths_bytes
        else:
            lengths = ()
        locus_lengths[locus] = tuple(int(v) for v in lengths)

        if offset + 4 > toc_end:
            raise ValueError(f"Truncated V3 TOC digest count for {locus} in {resolved}")
        (num_digests,) = u32_unpack(buf, offset)
        offset += 4
        total_digests += num_digests
        tables[locus] = MmapGlobalLocusTable(
            owner,
            locus_idx=locus_idx,
            count=num_digests,
            pool_offset=pool_offset,
            pool_end=toc_offset,
            global_dir_offset=global_dir_offset,
            global_entries_offset=global_entries_offset,
            global_count=global_count,
        )
        locus_names.append(locus)

    if offset != toc_end:
        raise ValueError(
            f"Trailing or truncated TOC bytes in {resolved}: "
            f"parsed {offset} of {toc_end}"
        )
    if total_digests != global_count:
        raise ValueError(
            f"Corrupt V3 TOC digest count sum in {resolved}: "
            f"{total_digests} != {global_count}"
        )

    return tables, locus_lengths, tuple(locus_names)


def open_exact_hashes_v3(
    path: Path,
    *,
    mmap_threshold_bytes: int = _DEFAULT_MMAP_THRESHOLD_BYTES,
) -> tuple[MmapClusterHashStore, dict[str, tuple[int, ...]], int, int]:
    """Open a V3 exact-hash file with global prefix-indexed digest lookups."""
    resolved = path.resolve()
    st = resolved.stat()
    header_size = len(_BINARY_MAGIC_V3) + _HEADER_V3_STRUCT.size
    if st.st_size < header_size:
        raise ValueError(f"Truncated V3 clustered hash index: {resolved}")

    owner = _open_backing_buffer(resolved, st.st_size, mmap_threshold_bytes)
    try:
        buf = owner.buf
        buf_len = len(buf)
        if buf_len < header_size:
            raise ValueError(f"Truncated V3 clustered hash index: {resolved}")
        if buf[: len(_BINARY_MAGIC_V3)] != _BINARY_MAGIC_V3:
            raise ValueError(f"Invalid V3 clustered hash index magic in {resolved}")

        (
            total_alleles,
            rep_alleles,
            num_loci,
            toc_offset,
            pool_offset,
            global_dir_offset,
            global_entries_offset,
            global_count,
        ) = _HEADER_V3_STRUCT.unpack_from(buf, len(_BINARY_MAGIC_V3))
        if (
            pool_offset < header_size
            or toc_offset < pool_offset
            or global_dir_offset < toc_offset
            or global_dir_offset + _GLOBAL_DIR_BYTES != global_entries_offset
            or global_entries_offset + global_count * _GLOBAL_REC_SIZE != buf_len
        ):
            raise ValueError(f"Corrupt V3 section offsets in {resolved}")

        tables, locus_lengths, locus_names = _parse_v3_toc(
            buf,
            owner,
            num_loci=num_loci,
            pool_offset=pool_offset,
            toc_offset=toc_offset,
            toc_end=global_dir_offset,
            global_dir_offset=global_dir_offset,
            global_entries_offset=global_entries_offset,
            global_count=global_count,
            resolved=resolved,
        )

        (first_idx,) = _U32_STRUCT.unpack_from(buf, global_dir_offset)
        (last_idx,) = _U32_STRUCT.unpack_from(
            buf,
            global_dir_offset + (_GLOBAL_PREFIX_SLOTS - 1) * 4,
        )
        if first_idx != 0 or last_idx != global_count:
            raise ValueError(
                f"Corrupt V3 global prefix directory endpoints in {resolved}"
            )
    except BaseException:
        owner.close()
        raise

    store = MmapClusterHashStore(
        path=resolved,
        fh=None,
        mm=owner,
        tables=tables,
        file_identity=(str(resolved), st.st_mtime_ns, buf_len),
        locus_names=locus_names,
        pool_offset=pool_offset,
        pool_end=toc_offset,
        global_dir_offset=global_dir_offset,
        global_entries_offset=global_entries_offset,
        global_count=global_count,
    )
    return store, locus_lengths, total_alleles, rep_alleles
