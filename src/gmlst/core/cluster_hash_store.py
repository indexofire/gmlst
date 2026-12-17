"""Memory-mapped compact binary storage for clustered exact-match hashes.

Stores per-locus ``xxh3_128`` allele digests in sorted fixed-width 20-byte
records (16-byte digest + 4-byte inline integer ID or string-pool offset)
backed by read-only ``mmap``. This reduces per-process memory on large cgMLST
schemes (e.g. 10.5M alleles in EnteroBase ``senterica_2``) from ~2.4 GB of
Python dictionaries to <20 MB private RSS while cutting load time from ~3.5s
to a few milliseconds and sharing pages across worker processes.
"""

from __future__ import annotations

import contextlib
import mmap
import os
import struct
import tempfile
from collections.abc import Iterator, Mapping
from pathlib import Path
from typing import overload

_BINARY_MAGIC_V2 = b"GMLSTCH2"
_HEADER_V2_STRUCT = struct.Struct("<IIIQQ")
_U16_STRUCT = struct.Struct("<H")
_U32_STRUCT = struct.Struct("<I")
_LOCUS_META_STRUCT = struct.Struct("<QI")
_REC_SIZE = 20
_POOL_BIT = 0x80000000
_POOL_MASK = 0x7FFFFFFF
_DEFAULT_MMAP_THRESHOLD_BYTES = 4 * 1024 * 1024


def _encode_inline_id(allele_ids: tuple[str, ...]) -> int | None:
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


class MmapLocusHashTable(Mapping[bytes, tuple[str, ...]]):
    """Read-only sorted binary-search mapping for a single locus's xxh3_128 hashes."""

    __slots__ = ("_mm", "_start", "_count", "_pool_offset")

    def __init__(
        self,
        mm: mmap.mmap | bytes,
        start: int,
        count: int,
        pool_offset: int,
    ) -> None:
        self._mm = mm
        self._start = start
        self._count = count
        self._pool_offset = pool_offset

    def _decode_at(self, val_pos: int) -> tuple[str, ...]:
        (encoded,) = _U32_STRUCT.unpack_from(self._mm, val_pos)
        if not (encoded & _POOL_BIT):
            return (str(encoded),)
        pool_pos = self._pool_offset + (encoded & _POOL_MASK)
        (raw_len,) = _U16_STRUCT.unpack_from(self._mm, pool_pos)
        raw = self._mm[pool_pos + 2 : pool_pos + 2 + raw_len].decode("utf-8")
        return tuple(raw.split("\t")) if "\t" in raw else (raw,)

    def _find_pos(self, digest: bytes) -> int:
        if not isinstance(digest, (bytes, bytearray)) or len(digest) != 16:
            return -1
        lo = 0
        hi = self._count
        base = self._start
        mm = self._mm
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
        pos = self._find_pos(key)
        if pos < 0:
            return default
        return self._decode_at(pos + 16)

    def __getitem__(self, key: bytes) -> tuple[str, ...]:
        pos = self._find_pos(key)
        if pos < 0:
            raise KeyError(key)
        return self._decode_at(pos + 16)

    def __contains__(self, key: object) -> bool:
        if not isinstance(key, (bytes, bytearray)):
            return False
        return self._find_pos(bytes(key)) >= 0

    def __len__(self) -> int:
        return self._count

    def __iter__(self) -> Iterator[bytes]:
        base = self._start
        mm = self._mm
        for idx in range(self._count):
            pos = base + idx * _REC_SIZE
            yield mm[pos : pos + 16]


class MmapClusterHashStore(Mapping[str, Mapping[bytes, tuple[str, ...]]]):
    """Read-only mmap-backed ``{locus: {digest: (allele_id, ...)}}`` mapping."""

    def __init__(
        self,
        path: Path,
        fh: object | None,
        mm: mmap.mmap | bytes,
        tables: dict[str, MmapLocusHashTable],
        file_identity: tuple[str, int, int],
    ) -> None:
        self._path = path
        self._fh = fh
        self._mm = mm
        self._tables = tables
        self._file_identity = file_identity

    def close(self) -> None:
        mm = getattr(self, "_mm", None)
        if mm is not None:
            self._mm = b""
            if isinstance(mm, mmap.mmap):
                # Exported memoryviews may still reference the buffer during GC.
                with contextlib.suppress(BufferError):
                    mm.close()
        fh = getattr(self, "_fh", None)
        if fh is not None:
            self._fh = None
            close_fn = getattr(fh, "close", None)
            if callable(close_fn):
                close_fn()

    def __del__(self) -> None:
        self.close()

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
        return self._tables.get(key, default)

    def __getitem__(self, key: str) -> Mapping[bytes, tuple[str, ...]]:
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

    use_mmap = st.st_size >= mmap_threshold_bytes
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

    try:
        if buf[: len(_BINARY_MAGIC_V2)] != _BINARY_MAGIC_V2:
            raise ValueError(f"Invalid V2 clustered hash index magic in {resolved}")

        total_alleles, rep_alleles, num_loci, toc_offset, pool_offset = (
            _HEADER_V2_STRUCT.unpack_from(buf, len(_BINARY_MAGIC_V2))
        )
        if toc_offset > st.st_size or pool_offset > toc_offset:
            raise ValueError(f"Corrupt V2 section offsets in {resolved}")

        offset = toc_offset
        tables: dict[str, MmapLocusHashTable] = {}
        locus_lengths: dict[str, tuple[int, ...]] = {}
        u16_unpack = _U16_STRUCT.unpack_from
        meta_unpack = _LOCUS_META_STRUCT.unpack_from

        for _ in range(num_loci):
            (name_len,) = u16_unpack(buf, offset)
            offset += 2
            locus = buf[offset : offset + name_len].decode("utf-8")
            offset += name_len

            (num_lengths,) = u16_unpack(buf, offset)
            offset += 2
            if num_lengths:
                lengths = struct.unpack_from(f"<{num_lengths}I", buf, offset)
                offset += 4 * num_lengths
            else:
                lengths = ()
            locus_lengths[locus] = tuple(int(v) for v in lengths)

            entries_offset, num_digests = meta_unpack(buf, offset)
            offset += _LOCUS_META_STRUCT.size
            end_offset = entries_offset + num_digests * _REC_SIZE
            if end_offset > pool_offset:
                raise ValueError(f"Corrupt V2 locus span for {locus} in {resolved}")
            tables[locus] = MmapLocusHashTable(
                buf, entries_offset, num_digests, pool_offset
            )

        if offset != st.st_size:
            raise ValueError(
                f"Trailing or truncated TOC bytes in {resolved}: "
                f"parsed {offset} of {st.st_size}"
            )
    except BaseException:
        if isinstance(buf, mmap.mmap):
            buf.close()
        if fh is not None:
            close_fn = getattr(fh, "close", None)
            if callable(close_fn):
                close_fn()
        raise

    store = MmapClusterHashStore(
        path=resolved,
        fh=fh,
        mm=buf,
        tables=tables,
        file_identity=(str(resolved), st.st_mtime_ns, st.st_size),
    )
    return store, locus_lengths, total_alleles, rep_alleles
