"""Overlapping FASTA contig windowing shared by KMA and MUMmer4 backends.

Multi-megabase complete chromosome contigs trigger two distinct performance
pathologies in external aligners:

* ``kma -asm`` runs ConClave/DP over the full query contig when multiple loci
  or tied templates appear on a single 2–5 Mbp chromosome, causing multi-second
  or indefinite stalls.
* ``nucmer`` (MUMmer4) parallelizes ``-t`` threads across query sequences; a
  single 3 Mbp chromosome forces single-threaded execution even with ``-t 4``.

Slicing contigs longer than *max_contig_len* into overlapping windows whose
overlap exceeds the longest scheme allele eliminates both bottlenecks while
preserving exact contig coordinate remapping and ensuring no allele is ever
split across every window.
"""

from __future__ import annotations

import threading
from collections import OrderedDict
from pathlib import Path

from gmlst.fasta_io import iter_fasta_records

_COMPRESSED_SUFFIXES = frozenset({".gz", ".bz2", ".xz"})
_MAX_LEN_CACHE_LOCK = threading.Lock()
_MAX_LEN_CACHE: OrderedDict[tuple[str, int, int], int] = OrderedDict()
_MAX_LEN_CACHE_ENTRIES = 16


def max_allele_length_cached(alleles_fasta: Path, *, default: int = 2_000) -> int:
    """Return the maximum sequence length in *alleles_fasta*, cached by mtime/size."""
    try:
        resolved = alleles_fasta.resolve()
        st = resolved.stat()
    except OSError:
        return default
    key = (str(resolved), st.st_mtime_ns, st.st_size)
    with _MAX_LEN_CACHE_LOCK:
        cached = _MAX_LEN_CACHE.get(key)
        if cached is not None:
            _MAX_LEN_CACHE.move_to_end(key)
            return cached

    max_len = 0
    try:
        for _header, seq in iter_fasta_records(resolved):
            if len(seq) > max_len:
                max_len = len(seq)
    except OSError:
        return default

    result = max_len if max_len > 0 else default
    with _MAX_LEN_CACHE_LOCK:
        _MAX_LEN_CACHE[key] = result
        _MAX_LEN_CACHE.move_to_end(key)
        while len(_MAX_LEN_CACHE) > _MAX_LEN_CACHE_ENTRIES:
            _MAX_LEN_CACHE.popitem(last=False)
    return result


def shred_fasta_if_needed(
    sample_path: Path,
    dst_path: Path,
    *,
    max_contig_len: int,
    window_size: int,
    overlap: int,
) -> tuple[Path, dict[str, tuple[str, int, int]] | None]:
    """Slice contigs exceeding *max_contig_len* into overlapping FASTA windows.

    Returns ``(effective_path, chunk_map)``. When no contig exceeds
    *max_contig_len* and *sample_path* is uncompressed, returns
    ``(sample_path, None)`` without writing *dst_path*. Otherwise writes
    *dst_path* and returns a map ``chunk_id -> (orig_contig_id, offset, orig_len)``.
    """
    if window_size <= 0:
        raise ValueError(f"window_size must be > 0, got {window_size}")
    eff_overlap = max(0, min(overlap, window_size - 1))
    step = window_size - eff_overlap

    records: list[tuple[str, str]] = []
    needs_shred = sample_path.suffix.lower() in _COMPRESSED_SUFFIXES
    for header, seq in iter_fasta_records(sample_path):
        contig_id = header.split(None, 1)[0] if header else ""
        if len(seq) > max_contig_len:
            needs_shred = True
        records.append((contig_id, seq))

    if not needs_shred:
        return sample_path, None

    chunk_map: dict[str, tuple[str, int, int]] = {}
    dst_path.parent.mkdir(parents=True, exist_ok=True)
    with dst_path.open("w", encoding="utf-8") as handle:
        for contig_idx, (contig_id, seq) in enumerate(records):
            seq_len = len(seq)
            if seq_len <= window_size:
                chunk_id = contig_id or f"c{contig_idx}"
                if chunk_id in chunk_map:
                    chunk_id = f"{chunk_id}__c{contig_idx}"
                chunk_map[chunk_id] = (contig_id, 0, seq_len)
                handle.write(f">{chunk_id}\n{seq}\n")
                continue
            pos = 0
            win_idx = 0
            while pos < seq_len:
                end = min(seq_len, pos + window_size)
                chunk_id = f"c{contig_idx}_w{win_idx}"
                chunk_map[chunk_id] = (contig_id, pos, seq_len)
                handle.write(f">{chunk_id}\n{seq[pos:end]}\n")
                if end >= seq_len:
                    break
                pos += step
                win_idx += 1
    return dst_path, chunk_map
