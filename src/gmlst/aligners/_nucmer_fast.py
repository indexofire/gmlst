"""Two-stage MUMmer4 / nucmer acceleration (reps + exact hash + local Stage 2).

Standard ``nucmer --maxmatch -c 20 -l 20`` aligns every allele of every locus
against the full multi-megabase assembly (e.g. 5,112–13,497 alleles in an MLST
scheme), performing thousands of redundant Smith-Waterman extensions over the
same few genomic regions.  Additionally, MUMmer4 builds a full suffix array
over the entire reference or walks 3–5 Mbp of query sequence per sample.

This module accelerates :class:`gmlst.aligners.nucmer.NucmerAligner` for
multi-allele schemes without sacrificing accuracy:

1. **Stage 0 (MLST/rMLST window locator, <=64 loci):** zero-copy NumPy strided
   15-mer pigeonhole scan against up to 8 spread alleles per locus (~9–16 ms
   on a single core, 100% recall for any >=29 bp exact match) shrinks a 3–5 Mbp
   assembly to ~15–20 KB of candidate genomic windows.
2. **Stage 1 (representative MUMmer4 alignment):** runs real ``nucmer`` with
   1–3 representative alleles per locus against the localized windows (~7 ms)
   or against the full/shredded assembly for large cgMLST schemes.
3. **Stage 1.5 (O(1) exact resolution):** projects Stage-1 coordinates onto the
   assembly, hashes oriented slices with ``xxh3_128``, and resolves exact
   alleles directly while ignoring tiny low-coverage (<35%) spurious motif hits
   when an exact copy is already resolved.
4. **Stage 2 (selective local-window nucmer):** runs full-allele ``nucmer`` ONLY
   for unresolved loci (novel/partial/split-contig/mixed-paralog) against tiny
   extracted windows around their Stage-1 hits (plus full-genome rescue for
   small zero-hit locus sets so divergent alleles are never missed).
"""

from __future__ import annotations

import dataclasses
import os
import tempfile
import threading
from collections import OrderedDict
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np
import xxhash

from gmlst._gseek_adapters import (
    disabled_index_store,
    fast_mummer_adapter,
    shared_executor,
    tool_resolver,
)
from gmlst._gseek_parsers import _revcomp, split_cached
from gmlst.aligners._fasta_shred import shred_fasta_if_needed
from gmlst.aligners.base import AlleleMatch
from gmlst.fasta_io import iter_fasta_records

_TWO_STAGE_MIN_ALLELES = 64
_MAX_INDEX_CACHE_ENTRIES = 4
_INDEX_CACHE_LOCK = threading.Lock()
_INDEX_CACHE: OrderedDict[tuple[str, int, int], _NucmerSchemeIndex] = OrderedDict()
_MAX_FLIPPED_REPS_BYTES = 512 * 1024
_FLIPPED_MAX_CONTIG_LEN = 80_000
_FLIPPED_WINDOW_SIZE = 50_000
_MAX_LENGTH_PROBES = 32
_MAX_ZERO_HIT_RESCUE_ALLELES = 10_000
_NOISE_REGION_MIN_COV = 0.35

# Zero-copy NumPy strided 15-mer window locator constants (MLST/rMLST <= 64 loci).
_KMER_LOCATOR_MAX_LOCI = 64
_KMER_LOCATOR_K = 15
_KMER_LOCATOR_BLOOM_BITS = 20
_KMER_LOCATOR_BLOOM_MASK = np.uint32((1 << _KMER_LOCATOR_BLOOM_BITS) - 1)
_KMER_LOCATOR_REPS_PER_LOCUS = 8
_KMER_LUT = np.full(256, 4, dtype=np.uint8)
_KMER_LUT[ord("A")] = _KMER_LUT[ord("a")] = 0
_KMER_LUT[ord("C")] = _KMER_LUT[ord("c")] = 1
_KMER_LUT[ord("G")] = _KMER_LUT[ord("g")] = 2
_KMER_LUT[ord("T")] = _KMER_LUT[ord("t")] = 3


@dataclasses.dataclass(slots=True)
class _KmerWindowLocator:
    """Pigeonhole 15-mer bloom + exact table for rapid MLST window localization."""

    loci: tuple[str, ...]
    bloom: np.ndarray
    kmer_to_loci: dict[int, tuple[int, ...]]


@dataclasses.dataclass(slots=True)
class _NucmerSchemeIndex:
    """Cached per-scheme metadata for two-stage nucmer alignment."""

    alleles_fasta: Path
    total_alleles: int
    max_allele_len: int
    reps: dict[str, list[tuple[str, str]]]
    locus_hashes: dict[str, dict[bytes, tuple[str, int]]]
    locus_lengths: dict[str, tuple[int, ...]]
    locus_spans: dict[str, list[tuple[int, int]]]
    kmer_locator: _KmerWindowLocator | None = None


@dataclasses.dataclass(slots=True)
class _Stage1Hit:
    """Normalized Stage-1 hit in original assembly contig coordinates."""

    locus: str
    contig: str
    contig_len: int
    c_start: int
    c_end: int
    strand: str
    a_start: int
    a_end: int
    a_len: int


def _build_kmer_window_locator(
    seed_seqs_by_locus: dict[str, list[str]],
) -> _KmerWindowLocator | None:
    """Build a 1 MiB bloom + 30-bit exact 15-mer map across representative alleles."""
    if not seed_seqs_by_locus or len(seed_seqs_by_locus) > _KMER_LOCATOR_MAX_LOCI:
        return None
    k = _KMER_LOCATOR_K
    loci = tuple(sorted(seed_seqs_by_locus.keys()))
    bloom = np.zeros(1 << _KMER_LOCATOR_BLOOM_BITS, dtype=np.bool_)
    raw_map: dict[int, list[int]] = {}
    for loc_idx, locus in enumerate(loci):
        for seq in seed_seqs_by_locus[locus]:
            for oriented in (seq, _revcomp(seq)):
                if len(oriented) < k:
                    continue
                arr = _KMER_LUT[np.frombuffer(oriented.encode("ascii"), dtype=np.uint8)]
                wins = np.lib.stride_tricks.sliding_window_view(arr, k)
                good = wins[np.all(wins < 4, axis=1)].astype(np.uint32)
                if len(good) == 0:
                    continue
                codes = good[:, 0]
                for j in range(1, k):
                    codes = (codes << np.uint32(2)) | good[:, j]
                h = (codes ^ (codes >> np.uint32(10))) & _KMER_LOCATOR_BLOOM_MASK
                bloom[h] = True
                for code in np.unique(codes).tolist():
                    lst = raw_map.setdefault(code, [])
                    if not lst or lst[-1] != loc_idx:
                        lst.append(loc_idx)
    if not raw_map:
        return None
    return _KmerWindowLocator(
        loci=loci,
        bloom=bloom,
        kmer_to_loci={c: tuple(v) for c, v in raw_map.items()},
    )


def _locate_candidate_windows(
    contigs: dict[str, str],
    locator: _KmerWindowLocator,
    loci_set: set[str],
    pad: int,
) -> tuple[dict[str, list[tuple[int, int]]], set[str]]:
    """Scan *contigs* with zero-copy strided 15-mers and return merged windows."""
    k = _KMER_LOCATOR_K
    wanted_indices = {idx for idx, loc in enumerate(locator.loci) if loc in loci_set}
    if not wanted_indices:
        return {}, set()

    bloom = locator.bloom
    kmap = locator.kmer_to_loci
    # Record hit positions per (locus_idx, contig) so multi-hit clusters filter noise.
    hits_by_loc_contig: dict[int, dict[str, list[int]]] = {}
    for contig, seq in contigs.items():
        n = len(seq)
        if n < k:
            continue
        n_pos = n // k
        raw = np.frombuffer(seq.encode("ascii"), dtype=np.uint8, count=n_pos * k)
        mat = _KMER_LUT[raw].reshape(n_pos, k)
        col0 = mat[:, 0]
        codes = col0.astype(np.uint32)
        bad = col0 >= 4
        for j in range(1, k):
            col = mat[:, j]
            bad |= col >= 4
            codes = (codes << np.uint32(2)) | col.astype(np.uint32)
        h = (codes ^ (codes >> np.uint32(10))) & _KMER_LOCATOR_BLOOM_MASK
        cand_idx = np.flatnonzero(bloom[h] & ~bad)
        for idx in cand_idx.tolist():
            loc_ids = kmap.get(int(codes[idx]))
            if loc_ids is None:
                continue
            pos = idx * k
            for lid in loc_ids:
                if lid in wanted_indices:
                    hits_by_loc_contig.setdefault(lid, {}).setdefault(
                        contig, []
                    ).append(pos)

    # Cluster per-locus hits; prefer clusters with >=2 hits when present to drop
    # isolated random single-15-mer noise hits across multi-Mbp genomes.
    intervals_by_contig: dict[str, list[tuple[int, int]]] = {}
    found_loci: set[str] = set()
    cluster_gap = pad * 2
    for lid, by_contig in hits_by_loc_contig.items():
        found_loci.add(locator.loci[lid])
        multi_clusters: list[tuple[str, int, int]] = []
        single_clusters: list[tuple[str, int, int]] = []
        for contig, positions in by_contig.items():
            positions.sort()
            c_start = positions[0]
            c_end = positions[0] + k
            count = 1
            for p in positions[1:]:
                if p <= c_end + cluster_gap:
                    c_end = p + k
                    count += 1
                else:
                    bucket = multi_clusters if count >= 2 else single_clusters
                    bucket.append((contig, c_start, c_end))
                    c_start = p
                    c_end = p + k
                    count = 1
            bucket = multi_clusters if count >= 2 else single_clusters
            bucket.append((contig, c_start, c_end))
        chosen = multi_clusters if multi_clusters else single_clusters
        for contig, s, e in chosen:
            clen = len(contigs[contig])
            intervals_by_contig.setdefault(contig, []).append(
                (max(0, s - pad), min(clen, e + pad))
            )

    merged_by_contig: dict[str, list[tuple[int, int]]] = {}
    for contig, ivs in intervals_by_contig.items():
        ivs.sort()
        merged: list[tuple[int, int]] = []
        for s, e in ivs:
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        merged_by_contig[contig] = merged
    return merged_by_contig, found_loci


def load_nucmer_scheme_index(alleles_fasta: Path) -> _NucmerSchemeIndex | None:
    """Load or build the cached scheme index for *alleles_fasta*."""
    try:
        resolved = alleles_fasta.resolve()
        st = resolved.stat()
    except OSError:
        return None
    if st.st_size == 0:
        return None

    key = (str(resolved), st.st_mtime_ns, st.st_size)
    with _INDEX_CACHE_LOCK:
        cached = _INDEX_CACHE.get(key)
        if cached is not None:
            _INDEX_CACHE.move_to_end(key)
            return cached

    locus_hashes: dict[str, dict[bytes, tuple[str, int]]] = {}
    locus_len_sets: dict[str, set[int]] = {}
    locus_spans: dict[str, list[tuple[int, int]]] = {}
    # Track first, shortest, and longest alleles per locus for representative choice.
    rep_candidates: dict[str, list[tuple[int, str, str]]] = {}
    # Keep evenly spaced sample alleles per locus for MLST k-mer window locator.
    locator_reservoir: dict[str, list[str]] = {}
    locus_counts: dict[str, int] = {}
    total_alleles = 0
    max_allele_len = 0

    with resolved.open("rb") as fh:
        rec_start = -1
        cur_header: str | None = None
        seq_parts: list[bytes] = []

        def _flush(rec_end: int) -> None:
            nonlocal total_alleles, max_allele_len
            if cur_header is None:
                return
            seq = b"".join(seq_parts).upper().decode("ascii", errors="ignore")
            if not seq:
                return
            locus, aid = split_cached(cur_header)
            if not aid:
                return
            total_alleles += 1
            slen = len(seq)
            if slen > max_allele_len:
                max_allele_len = slen
            digest = xxhash.xxh3_128_digest(seq.encode("ascii"))
            locus_hashes.setdefault(locus, {}).setdefault(digest, (aid, slen))
            locus_len_sets.setdefault(locus, set()).add(slen)
            spans = locus_spans.setdefault(locus, [])
            if spans and spans[-1][1] == rec_start:
                spans[-1] = (spans[-1][0], rec_end)
            else:
                spans.append((rec_start, rec_end))
            cands = rep_candidates.setdefault(locus, [])
            if not cands:
                cands.append((slen, cur_header, seq))
            elif len(cands) == 1:
                cands.append((slen, cur_header, seq))
                cands.append((slen, cur_header, seq))
            else:
                if slen < cands[1][0]:
                    cands[1] = (slen, cur_header, seq)
                if slen > cands[2][0]:
                    cands[2] = (slen, cur_header, seq)

            n_loc = locus_counts.get(locus, 0) + 1
            locus_counts[locus] = n_loc
            if len(locus_counts) <= _KMER_LOCATOR_MAX_LOCI:
                res = locator_reservoir.setdefault(locus, [])
                if len(res) < _KMER_LOCATOR_REPS_PER_LOCUS:
                    res.append(seq)
                elif n_loc % 16 == 0:
                    slot = (n_loc // 16) % _KMER_LOCATOR_REPS_PER_LOCUS
                    res[slot] = seq

        while True:
            pos = fh.tell()
            raw = fh.readline()
            if not raw:
                _flush(pos)
                break
            if raw.startswith(b">"):
                _flush(pos)
                rec_start = pos
                cur_header = raw[1:].decode("utf-8", errors="replace").strip()
                if cur_header:
                    cur_header = cur_header.split(None, 1)[0]
                seq_parts = []
            elif cur_header is not None:
                seq_parts.append(raw.strip())

    reps: dict[str, list[tuple[str, str]]] = {}
    for locus, cands in rep_candidates.items():
        first_len, first_h, first_s = cands[0]
        picked: list[tuple[str, str]] = [(first_h, first_s)]
        seen_headers = {first_h}
        if len(cands) >= 3:
            min_len, min_h, min_s = cands[1]
            max_len, max_h, max_s = cands[2]
            if max_len > int(min_len * 1.15):
                for _l, h, s in ((min_len, min_h, min_s), (max_len, max_h, max_s)):
                    if h not in seen_headers:
                        seen_headers.add(h)
                        picked.append((h, s))
        reps[locus] = picked

    kmer_locator = (
        _build_kmer_window_locator(locator_reservoir)
        if len(locus_counts) <= _KMER_LOCATOR_MAX_LOCI
        and total_alleles >= _TWO_STAGE_MIN_ALLELES
        else None
    )

    index = _NucmerSchemeIndex(
        alleles_fasta=resolved,
        total_alleles=total_alleles,
        max_allele_len=max_allele_len or 1_000,
        reps=reps,
        locus_hashes=locus_hashes,
        locus_lengths={
            loc: tuple(sorted(lens)) for loc, lens in locus_len_sets.items()
        },
        locus_spans=locus_spans,
        kmer_locator=kmer_locator,
    )
    with _INDEX_CACHE_LOCK:
        _INDEX_CACHE[key] = index
        _INDEX_CACHE.move_to_end(key)
        while len(_INDEX_CACHE) > _MAX_INDEX_CACHE_ENTRIES:
            _INDEX_CACHE.popitem(last=False)
    return index


def _write_subset_alleles(
    alleles_fasta: Path,
    locus_spans: dict[str, list[tuple[int, int]]],
    loci: list[str],
    out_path: Path,
) -> int:
    """Byte-slice *loci* allele records from *alleles_fasta* into *out_path*."""
    spans: list[tuple[int, int]] = []
    for locus in loci:
        spans.extend(locus_spans.get(locus, ()))
    if not spans:
        return 0
    spans.sort()
    merged: list[tuple[int, int]] = []
    for start, end in spans:
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))

    written = 0
    with alleles_fasta.open("rb") as src, out_path.open("wb") as dst:
        for start, end in merged:
            src.seek(start)
            remaining = end - start
            while remaining > 0:
                chunk = src.read(min(remaining, 1 << 20))
                if not chunk:
                    break
                dst.write(chunk)
                written += len(chunk)
                remaining -= len(chunk)
    return written


# a gene overlapping another one in a different frame (filed under the same
# locus by some schemes) starts this many bases away from it
_MAX_SHIFT_PROBES = 30


def _probe_exact_for_hit(
    hit: _Stage1Hit,
    contig_seq: str,
    locus_hash_map: dict[bytes, tuple[str, int]],
    locus_lengths: tuple[int, ...],
) -> list[AlleleMatch]:
    """The exact alleles a hit projects to in *contig_seq*.

    Every allele length is tried anchored at the hit's start and at its end
    (the aligned representative may be shorter or longer than the allele),
    and the register found is also probed shifted by up to
    ``_MAX_SHIFT_PROBES`` bases either way, which is where an overlapping
    gene in another frame starts.  All exact alleles found are returned, as
    the back-ends that align every representative report them.
    """
    clen = len(contig_seq)
    if len(locus_lengths) <= _MAX_LENGTH_PROBES:
        lengths = sorted(locus_lengths, key=lambda length: abs(length - hit.a_len))
    else:
        lengths = sorted(locus_lengths, key=lambda length: abs(length - hit.a_len))[
            :_MAX_LENGTH_PROBES
        ]

    def _match(start: int, length: int) -> AlleleMatch | None:
        end = start + length
        if start < 0 or end > clen:
            return None
        raw = contig_seq[start:end]
        seq = _revcomp(raw) if hit.strand == "-" else raw
        found = locus_hash_map.get(xxhash.xxh3_128_digest(seq.encode("ascii")))
        if found is None:
            return None
        aid, exact_len = found
        return AlleleMatch(
            locus=hit.locus,
            allele_id=aid,
            identity=100.0,
            coverage=1.0,
            strand=hit.strand,
            alignment_length=exact_len,
            score=100.0,
            query_contig=hit.contig,
            query_contig_length=clen,
            query_start=start,
            query_end=end,
            allele_length=exact_len,
            allele_start=0,
            allele_end=exact_len,
            sequence=seq,
        )

    seen_bounds: set[tuple[int, int]] = set()
    found: list[AlleleMatch] = []
    for length in lengths:
        if hit.strand == "+":
            s5 = hit.c_start - hit.a_start
            s3 = hit.c_end + (hit.a_len - hit.a_end) - length
        else:
            s5 = hit.c_start - (hit.a_len - hit.a_end)
            s3 = hit.c_end + hit.a_start - length

        for start in (s5, s3):
            if (start, length) in seen_bounds:
                continue
            seen_bounds.add((start, length))
            match = _match(start, length)
            if match is None:
                continue
            found.append(match)
            for shift in range(1, _MAX_SHIFT_PROBES + 1):
                for shifted in (start - shift, start + shift):
                    if (shifted, length) in seen_bounds:
                        continue
                    seen_bounds.add((shifted, length))
                    extra = _match(shifted, length)
                    if extra is not None and all(
                        (e.query_start, e.query_end)
                        != (extra.query_start, extra.query_end)
                        for e in found
                    ):
                        found.append(extra)
    return found


def _run_nucmer_records(
    *,
    iter_align_fn: Callable[..., Any],
    query: Path,
    target: Path,
    params: dict[str, Any],
    threads: int,
) -> Any:
    return iter_align_fn(
        adapter=fast_mummer_adapter(),
        query=query,
        target=target,
        params=params,
        index="none",
        resolver=tool_resolver(),
        executor=shared_executor(),
        store=disabled_index_store(),
        prepare_refs=False,
        threads=threads,
    )


def _records_to_matches(
    records: Any,
    loci_set: set[str],
    win_map: dict[str, tuple[str, int, int]] | None = None,
) -> list[AlleleMatch]:
    """Convert gseek MUMmer records (query=alleles, target=genome) to matches."""
    frags: list[AlleleMatch] = []
    for record in records:
        locus, allele_id = split_cached(record.query_id)
        if locus not in loci_set:
            continue
        coverage = record.query_coverage or 0.0
        identity = record.identity or 0.0
        tstart = record.target_start
        tend = record.target_end
        if tstart is not None and tend is not None and tstart > tend:
            tstart, tend = tend, tstart
        qstart = record.query_start
        qend = record.query_end
        if qstart is not None and qend is not None and qstart > qend:
            qstart, qend = qend, qstart
        strand = (
            record.strand.value
            if hasattr(record.strand, "value")
            else str(record.strand)
        )
        contig = record.target_id
        contig_len = record.target_length
        if win_map is not None and contig in win_map:
            orig_contig, win_offset, orig_len = win_map[contig]
            contig = orig_contig
            contig_len = orig_len
            if tstart is not None:
                tstart += win_offset
            if tend is not None:
                tend += win_offset
        frags.append(
            AlleleMatch(
                locus=locus,
                allele_id=allele_id,
                identity=identity,
                coverage=coverage,
                strand=strand,
                alignment_length=record.aligned_length or 0,
                score=identity * coverage,
                query_contig=contig,
                query_contig_length=contig_len,
                query_start=tstart,
                query_end=tend,
                allele_length=record.query_length,
                allele_start=qstart,
                allele_end=qend,
            )
        )
    return frags


def _cluster_hit_regions(hits: list[_Stage1Hit]) -> list[list[_Stage1Hit]]:
    """Group overlapping Stage-1 hits on the same contig into distinct copy regions."""
    ordered = sorted(hits, key=lambda h: (h.contig, h.c_start, h.c_end))
    groups: list[list[_Stage1Hit]] = []
    cur_contig = ""
    cur_end = -1
    for hit in ordered:
        if groups and hit.contig == cur_contig and hit.c_start <= cur_end:
            groups[-1].append(hit)
            if hit.c_end > cur_end:
                cur_end = hit.c_end
        else:
            groups.append([hit])
            cur_contig = hit.contig
            cur_end = hit.c_end
    return groups


def _write_windows_fasta(
    contigs: dict[str, str],
    intervals_by_contig: dict[str, list[tuple[int, int]]],
    out_path: Path,
) -> dict[str, tuple[str, int, int]]:
    """Write merged contig windows to *out_path* and return window coordinate map."""
    win_map: dict[str, tuple[str, int, int]] = {}
    win_idx = 0
    with out_path.open("w", encoding="utf-8") as wf:
        for contig, ivs in intervals_by_contig.items():
            ivs_sorted = sorted(ivs)
            merged: list[tuple[int, int]] = []
            for s, e in ivs_sorted:
                if merged and s <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], e))
                else:
                    merged.append((s, e))
            cseq = contigs[contig]
            clen = len(cseq)
            for s, e in merged:
                wid = f"w{win_idx}"
                win_idx += 1
                win_map[wid] = (contig, s, clen)
                wf.write(f">{wid}\n{cseq[s:e]}\n")
    return win_map


def _parse_stage1_records(
    records: Any,
    loci_set: set[str],
    win_map: dict[str, tuple[str, int, int]] | None = None,
) -> list[_Stage1Hit]:
    """Normalize ``query=reps, target=genome/windows`` records into Stage-1 hits."""
    hits: list[_Stage1Hit] = []
    for rec in records:
        locus, _aid = split_cached(rec.query_id)
        if locus not in loci_set:
            continue
        qs, qe = rec.query_start, rec.query_end
        ts, te = rec.target_start, rec.target_end
        if qs is None or qe is None or ts is None or te is None:
            continue
        if qs > qe:
            qs, qe = qe, qs
        if ts > te:
            ts, te = te, ts
        contig = rec.target_id
        contig_len = rec.target_length or 0
        if win_map is not None and contig in win_map:
            orig_c, offset, orig_len = win_map[contig]
            contig = orig_c
            contig_len = orig_len
            ts += offset
            te += offset
        strand = rec.strand.value if hasattr(rec.strand, "value") else str(rec.strand)
        hits.append(
            _Stage1Hit(
                locus=locus,
                contig=contig,
                contig_len=contig_len,
                c_start=ts,
                c_end=te,
                strand=strand,
                a_start=qs,
                a_end=qe,
                a_len=rec.query_length or (qe - qs),
            )
        )
    return hits


def align_nucmer_two_stage(
    *,
    sample: Path,
    alleles_fasta: Path,
    loci: list[str],
    threads: int,
    params: dict[str, Any],
    iter_align_fn: Callable[..., Any],
) -> tuple[list[AlleleMatch], dict[str, str]] | None:
    """Run two-stage MUMmer4 alignment when the scheme benefits from it.

    Returns ``(all_fragments, contigs)`` or ``None`` to fall back to 1-pass.
    """
    scheme_idx = load_nucmer_scheme_index(alleles_fasta)
    if scheme_idx is None:
        return None
    if scheme_idx.total_alleles < max(_TWO_STAGE_MIN_ALLELES, len(loci) * 3):
        return None

    loci_set = set(loci)
    tmp_root = os.getenv("GMLST_TMPDIR") or None
    if tmp_root is not None:
        Path(tmp_root).mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="gmlst-nucmer-2s-", dir=tmp_root) as td_str:
        td = Path(td_str)
        reps_fa = td / "reps.fasta"
        reps_count = 0
        with reps_fa.open("w", encoding="utf-8") as fh:
            for locus in loci:
                for header, seq in scheme_idx.reps.get(locus, ()):
                    fh.write(f">{header}\n{seq}\n")
                    reps_count += 1
        if reps_count == 0:
            return None

        contigs = {
            header.split(None, 1)[0]: seq
            for header, seq in iter_fasta_records(sample)
            if header
        }
        pad = max(1_000, scheme_idx.max_allele_len)

        stage1_hits: list[_Stage1Hit] = []
        used_kmer_windows = False
        if scheme_idx.kmer_locator is not None:
            cand_intervals, _found = _locate_candidate_windows(
                contigs, scheme_idx.kmer_locator, loci_set, pad=pad
            )
            if cand_intervals:
                s1_win_fa = td / "s1_windows.fasta"
                s1_win_map = _write_windows_fasta(contigs, cand_intervals, s1_win_fa)
                records = _run_nucmer_records(
                    iter_align_fn=iter_align_fn,
                    query=reps_fa,
                    target=s1_win_fa,
                    params=params,
                    threads=1,
                )
                stage1_hits = _parse_stage1_records(records, loci_set, s1_win_map)
                used_kmer_windows = True

        if not used_kmer_windows:
            reps_bytes = reps_fa.stat().st_size
            use_flipped = threads > 1 and reps_bytes <= _MAX_FLIPPED_REPS_BYTES
            if use_flipped:
                overlap = max(4_000, min(scheme_idx.max_allele_len + 1_000, 12_000))
                shred_path, chunk_map = shred_fasta_if_needed(
                    sample,
                    td / "sample_shred.fasta",
                    max_contig_len=_FLIPPED_MAX_CONTIG_LEN,
                    window_size=_FLIPPED_WINDOW_SIZE,
                    overlap=overlap,
                )
                records = _run_nucmer_records(
                    iter_align_fn=iter_align_fn,
                    query=shred_path,
                    target=reps_fa,
                    params=params,
                    threads=threads,
                )
                for rec in records:
                    locus, _aid = split_cached(rec.target_id)
                    if locus not in loci_set:
                        continue
                    qs, qe = rec.query_start, rec.query_end
                    ts, te = rec.target_start, rec.target_end
                    if qs is None or qe is None or ts is None or te is None:
                        continue
                    if qs > qe:
                        qs, qe = qe, qs
                    if ts > te:
                        ts, te = te, ts
                    contig = rec.query_id
                    contig_len = rec.query_length or 0
                    if chunk_map is not None and contig in chunk_map:
                        orig_c, offset, orig_len = chunk_map[contig]
                        contig = orig_c
                        contig_len = orig_len
                        qs += offset
                        qe += offset
                    strand = (
                        rec.strand.value
                        if hasattr(rec.strand, "value")
                        else str(rec.strand)
                    )
                    stage1_hits.append(
                        _Stage1Hit(
                            locus=locus,
                            contig=contig,
                            contig_len=contig_len,
                            c_start=qs,
                            c_end=qe,
                            strand=strand,
                            a_start=ts,
                            a_end=te,
                            a_len=rec.target_length or (te - ts),
                        )
                    )
            else:
                records = _run_nucmer_records(
                    iter_align_fn=iter_align_fn,
                    query=reps_fa,
                    target=sample,
                    params=params,
                    threads=threads,
                )
                stage1_hits = _parse_stage1_records(records, loci_set)

        # Group Stage-1 hits by locus and attempt exact-hash resolution.
        hits_by_locus: dict[str, list[_Stage1Hit]] = {}
        for hit in stage1_hits:
            hits_by_locus.setdefault(hit.locus, []).append(hit)

        all_frags: list[AlleleMatch] = []
        hit_unresolved: list[str] = []
        zero_hit_loci: list[str] = []

        for locus in loci:
            loc_hits = hits_by_locus.get(locus)
            if not loc_hits:
                zero_hit_loci.append(locus)
                continue
            hash_map = scheme_idx.locus_hashes.get(locus, {})
            lengths = scheme_idx.locus_lengths.get(locus, ())
            regions = _cluster_hit_regions(loc_hits)
            exact_for_locus: dict[tuple[str, str, int, int, str], AlleleMatch] = {}
            unresolved_substantial = False
            for region in regions:
                region_resolved = False
                max_cov = 0.0
                for hit in region:
                    if hit.a_len > 0:
                        cov = (hit.a_end - hit.a_start) / hit.a_len
                        if cov > max_cov:
                            max_cov = cov
                    cseq = contigs.get(hit.contig)
                    if not cseq:
                        continue
                    for exact in _probe_exact_for_hit(hit, cseq, hash_map, lengths):
                        region_resolved = True
                        dedup_key = (
                            exact.allele_id,
                            exact.query_contig or "",
                            exact.query_start or 0,
                            exact.query_end or 0,
                            exact.strand,
                        )
                        exact_for_locus[dedup_key] = exact
                if not region_resolved and max_cov >= _NOISE_REGION_MIN_COV:
                    unresolved_substantial = True

            if exact_for_locus and not unresolved_substantial:
                all_frags.extend(exact_for_locus.values())
            else:
                hit_unresolved.append(locus)

        # Stage 2a: align unresolved hit loci against tiny local genomic windows.
        if hit_unresolved:
            intervals_by_contig: dict[str, list[tuple[int, int]]] = {}
            for locus in hit_unresolved:
                for hit in hits_by_locus.get(locus, ()):
                    cseq = contigs.get(hit.contig)
                    if not cseq:
                        continue
                    clen = len(cseq)
                    intervals_by_contig.setdefault(hit.contig, []).append(
                        (max(0, hit.c_start - pad), min(clen, hit.c_end + pad))
                    )
            win_fa = td / "windows.fasta"
            win_map = _write_windows_fasta(contigs, intervals_by_contig, win_fa)

            sub_alleles = td / "stage2_alleles.fasta"
            if (
                win_map
                and _write_subset_alleles(
                    alleles_fasta, scheme_idx.locus_spans, hit_unresolved, sub_alleles
                )
                > 0
            ):
                s2_records = _run_nucmer_records(
                    iter_align_fn=iter_align_fn,
                    query=sub_alleles,
                    target=win_fa,
                    params=params,
                    threads=threads,
                )
                all_frags.extend(
                    _records_to_matches(s2_records, set(hit_unresolved), win_map)
                )

        # Stage 2b: full-genome rescue for small zero-hit locus sets (e.g. MLST).
        if zero_hit_loci:
            zero_allele_count = sum(
                len(scheme_idx.locus_hashes.get(loc, ())) for loc in zero_hit_loci
            )
            if 0 < zero_allele_count <= _MAX_ZERO_HIT_RESCUE_ALLELES:
                zero_alleles = td / "zero_alleles.fasta"
                if (
                    _write_subset_alleles(
                        alleles_fasta,
                        scheme_idx.locus_spans,
                        zero_hit_loci,
                        zero_alleles,
                    )
                    > 0
                ):
                    z_records = _run_nucmer_records(
                        iter_align_fn=iter_align_fn,
                        query=zero_alleles,
                        target=sample,
                        params=params,
                        threads=threads,
                    )
                    all_frags.extend(_records_to_matches(z_records, set(zero_hit_loci)))

        return all_frags, contigs
