"""KMA consensus post-processing: case-aware remapping, k-mer rescue, noise filter.

KMA maps reads against full allele databases where closely related alleles
differ by as little as 1 SNP (often at the 5'/3' locus boundary).  Four
failure modes occur in raw ``.res`` tabular output alone:

1. Indels in a consensus sequence inflate ``Template_Coverage`` above 100 %
   while dropping ``Query_Identity`` / ``Query_Coverage`` below 100 %.  The
   parsers in :mod:`gmlst.aligners.kma` and :mod:`gmlst._gseek_parsers` guard
   against this by taking ``min(Template_Identity, Query_Identity)`` and
   ``min(Template_Coverage, Query_Coverage)``.
2. ConClave template selection can route reads to a 1-SNP neighbour template
   whose all-uppercase assembled ``.fsa`` consensus is nonetheless 100 %
   identical to the true known allele.  Exact-sequence lookup against
   ``alleles.fasta`` recovers the true allele without extra alignment cost.
3. Redundant neighbour templates can steal boundary-spanning reads, causing
   KMA either to truncate 1–15 bp from the 5'/3' end of ``.fsa`` OR to emit
   **lowercase** (statistically unconfirmed template-fill) bases while still
   reporting ``100.00%`` in ``.res``.  For any locus with truncation or
   lowercase bases in ``.fsa``, streaming KMA's already-filtered ``.frag.gz``
   read subset verifies the unconfirmed positions via exact 31-mer counts
   across all candidate alleles matching every confirmed uppercase base.
4. At high sequencing depth (150x–300x), sequencing errors / overhang reads
   can yield a secondary ghost exact hit at < 10.5 % of the primary allele's
   depth.  Filtering low-ratio secondary hits preserves true mixed strains
   (typically >= 11–50 % minor fraction) while avoiding false multi-hit calls.
"""

from __future__ import annotations

import dataclasses
import gzip
import re
import threading
from collections import OrderedDict
from pathlib import Path
from typing import Literal

from gmlst.aligners.base import AlleleMatch, split_allele_id
from gmlst.fasta_io import iter_fasta_records

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_UPPER_RUN_RE = re.compile(r"[A-Z]+")
_CACHE_LOCK = threading.Lock()
_ALLELE_LOOKUP_CACHE: OrderedDict[
    tuple[str, int, int],
    tuple[dict[str, dict[str, str]], dict[str, dict[str, str]]],
] = OrderedDict()
_ALLELE_LOOKUP_CACHE_BYTES = 0
_MAX_CACHE_ENTRIES = 4
_MAX_CACHE_BYTES = 64 * 1024 * 1024  # Cap total cached raw FASTA bytes at 64 MB
_SUBSET_LOAD_MIN_BYTES = 4 * 1024 * 1024  # Stream subset for >4 MB uncached FASTAs
_MAX_BOUNDARY_TRUNCATION_BP = 15
_END_KMER_LEN = 31
_SECONDARY_MIN_PRIMARY_DEPTH = 50.0
_SECONDARY_MIN_DEPTH_RATIO = 0.105
_MAX_IN_MEMORY_ALLELES_BYTES = 64 * 1024 * 1024  # 64 MB guard (skip huge cgMLST FASTAs)
_KMER_INDEX_THRESHOLD = 32


def _revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _evict_lookup_cache_locked(incoming_bytes: int) -> None:
    """Evict stale or LRU entries so cache stays within entry and byte caps."""
    global _ALLELE_LOOKUP_CACHE_BYTES
    # Drop entries whose backing files were removed (e.g. deleted temp dirs).
    stale_keys = [k for k in _ALLELE_LOOKUP_CACHE if not Path(k[0]).is_file()]
    for stale in stale_keys:
        _ALLELE_LOOKUP_CACHE.pop(stale, None)
        _ALLELE_LOOKUP_CACHE_BYTES = max(0, _ALLELE_LOOKUP_CACHE_BYTES - stale[2])

    while _ALLELE_LOOKUP_CACHE and (
        len(_ALLELE_LOOKUP_CACHE) >= _MAX_CACHE_ENTRIES
        or _ALLELE_LOOKUP_CACHE_BYTES + incoming_bytes > _MAX_CACHE_BYTES
    ):
        evicted_key, _ = _ALLELE_LOOKUP_CACHE.popitem(last=False)
        _ALLELE_LOOKUP_CACHE_BYTES = max(0, _ALLELE_LOOKUP_CACHE_BYTES - evicted_key[2])


def load_allele_lookup(
    alleles_fasta: Path,
) -> tuple[dict[str, dict[str, str]], dict[str, dict[str, str]]]:
    """Load cached ``(seq->allele_id, allele_id->seq)`` maps grouped by locus."""
    global _ALLELE_LOOKUP_CACHE_BYTES
    resolved = alleles_fasta.resolve()
    st = resolved.stat()
    key = (str(resolved), st.st_mtime_ns, st.st_size)

    with _CACHE_LOCK:
        cached = _ALLELE_LOOKUP_CACHE.get(key)
        if cached is not None:
            _ALLELE_LOOKUP_CACHE.move_to_end(key)
            return cached

    seq_to_id: dict[str, dict[str, str]] = {}
    id_to_seq: dict[str, dict[str, str]] = {}
    for header, seq in iter_fasta_records(resolved):
        locus, allele_id = split_allele_id(header)
        if not allele_id:
            continue
        seq_to_id.setdefault(locus, {}).setdefault(seq, allele_id)
        id_to_seq.setdefault(locus, {})[allele_id] = seq

    result = (seq_to_id, id_to_seq)
    if st.st_size <= _MAX_CACHE_BYTES:
        with _CACHE_LOCK:
            if key not in _ALLELE_LOOKUP_CACHE:
                _evict_lookup_cache_locked(st.st_size)
                _ALLELE_LOOKUP_CACHE[key] = result
                _ALLELE_LOOKUP_CACHE_BYTES += st.st_size
            else:
                _ALLELE_LOOKUP_CACHE.move_to_end(key)
    return result


def load_allele_lookup_for_loci(
    alleles_fasta: Path,
    needed_loci: set[str],
) -> tuple[dict[str, dict[str, str]], dict[str, dict[str, str]]]:
    """Load allele maps for *needed_loci*, reusing full cache or streaming subset."""
    if not needed_loci:
        return {}, {}
    resolved = alleles_fasta.resolve()
    st = resolved.stat()
    key = (str(resolved), st.st_mtime_ns, st.st_size)

    with _CACHE_LOCK:
        cached = _ALLELE_LOOKUP_CACHE.get(key)
        if cached is not None:
            _ALLELE_LOOKUP_CACHE.move_to_end(key)
            return cached

    if st.st_size <= _SUBSET_LOAD_MIN_BYTES:
        return load_allele_lookup(resolved)

    # Stream only the requested loci to avoid pinning a full cgMLST dict in RAM.
    seq_to_id: dict[str, dict[str, str]] = {}
    id_to_seq: dict[str, dict[str, str]] = {}
    for header, seq in iter_fasta_records(resolved):
        locus, allele_id = split_allele_id(header)
        if not allele_id or locus not in needed_loci:
            continue
        seq_to_id.setdefault(locus, {}).setdefault(seq, allele_id)
        id_to_seq.setdefault(locus, {})[allele_id] = seq
    return seq_to_id, id_to_seq


def _read_fsa_sequences(
    fsa_path: Path,
    needed_headers: set[str] | None = None,
) -> dict[str, str]:
    """Read KMA ``.fsa`` consensus sequences preserving case (gaps stripped).

    Note: ``gmlst.fasta_io.iter_fasta_records`` uppercases sequences, which
    would erase KMA's lowercase markers for statistically unconfirmed bases.
    When *needed_headers* is provided, records for other templates are skipped.
    """
    if not fsa_path.is_file():
        return {}
    seqs: dict[str, str] = {}
    header: str | None = None
    chunks: list[str] = []
    with fsa_path.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line[0] == ">":
                if header is not None:
                    seqs[header] = "".join(chunks).replace("-", "")
                cand = line[1:].split(None, 1)[0]
                if needed_headers is None or cand in needed_headers:
                    header = cand
                    chunks = []
                else:
                    header = None
                continue
            if header is not None:
                chunks.append(line)
    if header is not None:
        seqs[header] = "".join(chunks).replace("-", "")
    return seqs


def _lookup_fsa_for_match(
    fsa_seqs: dict[str, str], locus: str, allele_id: str
) -> str | None:
    if not fsa_seqs:
        return None
    for sep in ("_", "-"):
        seq = fsa_seqs.get(f"{locus}{sep}{allele_id}")
        if seq is not None:
            return seq
    return None


def _merge_duplicate_matches(matches: list[AlleleMatch]) -> list[AlleleMatch]:
    """Collapse hits that resolved to the same ``(locus, allele_id)``."""
    merged: dict[tuple[str, str], AlleleMatch] = {}
    for match in matches:
        key = (match.locus, match.allele_id)
        prev = merged.get(key)
        if prev is None:
            merged[key] = match
            continue
        prev_rank = (prev.identity, prev.coverage, prev.score)
        cur_rank = (match.identity, match.coverage, match.score)
        winner = match if cur_rank > prev_rank else prev
        combined_depth: float | None
        if prev.depth is not None and match.depth is not None:
            combined_depth = prev.depth + match.depth
        else:
            combined_depth = winner.depth
        merged[key] = dataclasses.replace(
            winner,
            score=prev.score + match.score,
            depth=combined_depth,
        )
    return list(merged.values())


def _collect_frag_reads_for_loci(
    frag_path: Path, target_loci: set[str]
) -> dict[str, list[str]]:
    """Stream KMA ``.frag.gz`` and keep read sequences for *target_loci* only."""
    reads_by_locus: dict[str, list[str]] = {locus: [] for locus in target_loci}
    if not target_loci or not frag_path.is_file():
        return reads_by_locus
    tpl_cache: dict[bytes, str | None] = {}
    with gzip.open(frag_path, "rb") as handle:
        for raw_line in handle:
            cols = raw_line.split(b"\t", 6)
            if len(cols) < 6:
                continue
            tpl_b = cols[5].strip()
            locus = tpl_cache.get(tpl_b)
            if locus is None and tpl_b not in tpl_cache:
                parsed, _ = split_allele_id(tpl_b.decode("utf-8", errors="replace"))
                locus = parsed if parsed in target_loci else None
                tpl_cache[tpl_b] = locus
            if locus is not None:
                reads_by_locus[locus].append(
                    cols[0].decode("ascii", errors="replace").upper()
                )
    return reads_by_locus


@dataclasses.dataclass(slots=True, frozen=True)
class _CompiledUnconfirmedPattern:
    """Precomputed uppercase runs and lowercase positions of a ``.fsa`` consensus."""

    fsa_len: int
    best_start: int
    anchor: str
    other_upper_runs: tuple[tuple[int, int, str], ...]
    lower_positions: tuple[int, ...]


def _compile_unconfirmed_pattern(raw_fsa: str) -> _CompiledUnconfirmedPattern | None:
    """Precompute longest uppercase anchor and uppercase segments once per consensus."""
    runs = [(m.start(), m.end(), m.group(0)) for m in _UPPER_RUN_RE.finditer(raw_fsa)]
    if not runs:
        return None
    best_start, best_end, anchor = max(runs, key=lambda item: item[1] - item[0])
    if best_end - best_start < 16:
        return None
    other_runs = tuple(item for item in runs if item[0] != best_start)
    if raw_fsa.isupper():
        lower_positions: tuple[int, ...] = ()
    else:
        lower_positions = tuple(
            idx for idx, ch in enumerate(raw_fsa) if not ch.isupper()
        )
    return _CompiledUnconfirmedPattern(
        fsa_len=len(raw_fsa),
        best_start=best_start,
        anchor=anchor,
        other_upper_runs=other_runs,
        lower_positions=lower_positions,
    )


def _match_compiled_pattern(
    compiled: _CompiledUnconfirmedPattern, ref_seq: str
) -> tuple[int, list[int]] | None:
    """Match a precompiled consensus pattern against *ref_seq*."""
    fsa_len = compiled.fsa_len
    ref_len = len(ref_seq)
    delta = ref_len - fsa_len
    if delta < 0 or delta > _MAX_BOUNDARY_TRUNCATION_BP:
        return None

    anchor = compiled.anchor
    best_start = compiled.best_start
    other_runs = compiled.other_upper_runs
    search_from = 0
    while True:
        hit = ref_seq.find(anchor, search_from)
        if hit == -1:
            return None
        offset = hit - best_start
        search_from = hit + 1
        if offset < 0 or offset + fsa_len > ref_len:
            continue
        ok = True
        for s, e, seg in other_runs:
            if ref_seq[offset + s : offset + e] != seg:
                ok = False
                break
        if not ok:
            continue
        unconfirmed: list[int] = list(range(0, offset))
        if compiled.lower_positions:
            unconfirmed.extend(offset + pos for pos in compiled.lower_positions)
        unconfirmed.extend(range(offset + fsa_len, ref_len))
        return offset, unconfirmed


def _match_unconfirmed_pattern(
    raw_fsa: str, ref_seq: str
) -> tuple[int, list[int]] | None:
    """Match *raw_fsa* (uppercase=confirmed, lowercase=wildcard) against *ref_seq*.

    Returns ``(offset, unconfirmed_ref_positions)`` if every uppercase base of
    *raw_fsa* matches *ref_seq* at some boundary-clipped offset, else ``None``.
    """
    delta = len(ref_seq) - len(raw_fsa)
    if delta < 0 or delta > _MAX_BOUNDARY_TRUNCATION_BP:
        return None
    compiled = _compile_unconfirmed_pattern(raw_fsa)
    if compiled is None:
        return None
    return _match_compiled_pattern(compiled, ref_seq)


def _kmer_windows_for_positions(ref_len: int, positions: list[int]) -> list[int]:
    """Return deduplicated start offsets for 31-mers covering *positions*."""
    k = min(_END_KMER_LEN, ref_len)
    if not positions or k <= 0:
        return [0, max(0, ref_len - k)]
    starts: list[int] = []
    covered_until = -1
    for pos in sorted(positions):
        if pos <= covered_until:
            continue
        if pos < k:
            start = 0
        elif pos >= ref_len - k:
            start = ref_len - k
        else:
            start = max(0, min(ref_len - k, pos - k // 2))
        if not starts or starts[-1] != start:
            starts.append(start)
        covered_until = start + k - 1
    return starts


def _count_frag_kmers_streaming(
    frag_path: Path,
    locus_kmer_pairs: dict[str, list[tuple[bytes, bytes]]],
) -> dict[str, list[int]]:
    """Stream ``.frag.gz`` in binary mode and count k-mer support without buffering."""
    counts_by_locus: dict[str, list[int]] = {
        locus: [0] * len(pairs) for locus, pairs in locus_kmer_pairs.items()
    }
    if not locus_kmer_pairs or not frag_path.is_file():
        return counts_by_locus

    # Build O(read_len) k-mer index for loci with many unique k-mer pairs of uniform k.
    indexed_loci: dict[str, tuple[int, dict[bytes, list[int]]]] = {}
    for locus, pairs in locus_kmer_pairs.items():
        if len(pairs) > _KMER_INDEX_THRESHOLD:
            k_lens = {len(km) for km, _ in pairs}
            if len(k_lens) == 1:
                k = next(iter(k_lens))
                if k > 0:
                    idx_map: dict[bytes, list[int]] = {}
                    for pid, (km, km_rc) in enumerate(pairs):
                        idx_map.setdefault(km, []).append(pid)
                        if km_rc != km:
                            idx_map.setdefault(km_rc, []).append(pid)
                    indexed_loci[locus] = (k, idx_map)

    target_loci = set(locus_kmer_pairs.keys())
    tpl_cache: dict[bytes, str | None] = {}
    with gzip.open(frag_path, "rb") as handle:
        for raw_line in handle:
            cols = raw_line.split(b"\t", 6)
            if len(cols) < 6:
                continue
            tpl_b = cols[5].strip()
            locus = tpl_cache.get(tpl_b)
            if locus is None and tpl_b not in tpl_cache:
                parsed, _ = split_allele_id(tpl_b.decode("utf-8", errors="replace"))
                locus = parsed if parsed in target_loci else None
                tpl_cache[tpl_b] = locus
            if locus is None:
                continue

            read_b = cols[0].upper()
            loc_counts = counts_by_locus[locus]
            indexed = indexed_loci.get(locus)
            if indexed is not None:
                k, idx_map = indexed
                rlen = len(read_b)
                if rlen >= k:
                    seen: set[int] = set()
                    for i in range(rlen - k + 1):
                        pids = idx_map.get(read_b[i : i + k])
                        if pids is not None:
                            for pid in pids:
                                if pid not in seen:
                                    seen.add(pid)
                                    loc_counts[pid] += 1
            else:
                for pid, (km_b, km_rc_b) in enumerate(locus_kmer_pairs[locus]):
                    if km_b in read_b or km_rc_b in read_b:
                        loc_counts[pid] += 1
    return counts_by_locus


def _verify_unconfirmed_loci(
    matches: list[AlleleMatch],
    *,
    fsa_seqs: dict[str, str],
    frag_path: Path,
    seq_to_id: dict[str, dict[str, str]],
    id_to_seq: dict[str, dict[str, str]],
    loci: list[str],
) -> list[AlleleMatch]:
    """Resolve KMA lowercase template-fill or end truncation via ``.frag.gz``."""
    if not fsa_seqs or not frag_path.is_file():
        return matches

    by_locus: dict[str, list[AlleleMatch]] = {locus: [] for locus in loci}
    for match in matches:
        if match.locus in by_locus:
            by_locus[match.locus].append(match)

    # Identify primary / major hits whose .fsa has lowercase bases or truncation
    # and deduplicate their candidate k-mer pairs per locus before streaming .frag.gz.
    locus_kmer_pairs: dict[str, list[tuple[bytes, bytes]]] = {}
    candidates_by_locus: dict[
        str, list[tuple[AlleleMatch, list[tuple[str, int, list[int]]]]]
    ] = {}
    for locus, locus_hits in by_locus.items():
        if not locus_hits:
            continue
        locus_seqs = seq_to_id.get(locus)
        if not locus_seqs:
            continue
        locus_id_map = id_to_seq.get(locus, {})
        max_depth = max((m.depth or 0.0) for m in locus_hits)
        min_hit_depth = max_depth * _SECONDARY_MIN_DEPTH_RATIO
        pair_to_idx: dict[tuple[bytes, bytes], int] = {}
        pairs_list: list[tuple[bytes, bytes]] = []
        locus_entries: list[tuple[AlleleMatch, list[tuple[str, int, list[int]]]]] = []
        for hit in locus_hits:
            if hit.identity < 95.0 or hit.coverage < 0.90:
                continue
            if hit.depth is not None and max_depth > 0.0 and hit.depth < min_hit_depth:
                continue
            raw_fsa = _lookup_fsa_for_match(fsa_seqs, hit.locus, hit.allele_id)
            if not raw_fsa:
                continue
            has_lowercase = not raw_fsa.isupper()
            is_exact = hit.identity == 100.0 and hit.coverage >= 1.0
            if is_exact and not has_lowercase:
                continue

            compiled = _compile_unconfirmed_pattern(raw_fsa)
            if compiled is None:
                continue

            matched_cands: list[tuple[str, int, list[int]]] = []
            for ref_seq, aid in locus_seqs.items():
                pat = _match_compiled_pattern(compiled, ref_seq)
                if pat is None or not pat[1]:
                    continue
                full_seq = locus_id_map.get(aid, ref_seq)
                if not full_seq:
                    continue
                k = min(_END_KMER_LEN, len(full_seq))
                starts = _kmer_windows_for_positions(len(full_seq), pat[1])
                win_pair_ids: list[int] = []
                for s in starts:
                    km = full_seq[s : s + k]
                    pair = (km.encode("ascii"), _revcomp(km).encode("ascii"))
                    pid = pair_to_idx.get(pair)
                    if pid is None:
                        pid = len(pairs_list)
                        pair_to_idx[pair] = pid
                        pairs_list.append(pair)
                    win_pair_ids.append(pid)
                matched_cands.append((aid, len(full_seq), win_pair_ids))
            if matched_cands:
                locus_entries.append((hit, matched_cands))
        if locus_entries and pairs_list:
            candidates_by_locus[locus] = locus_entries
            locus_kmer_pairs[locus] = pairs_list

    if not candidates_by_locus:
        return matches

    counts_by_locus = _count_frag_kmers_streaming(frag_path, locus_kmer_pairs)
    rescued_by_id: dict[int, AlleleMatch] = {}

    for locus, locus_entries in candidates_by_locus.items():
        loc_counts = counts_by_locus.get(locus)
        if not loc_counts:
            continue
        for hit, matched_cands in locus_entries:
            scored: list[tuple[int, int, str, int]] = []
            for aid, ref_len, win_pair_ids in matched_cands:
                win_counts = [loc_counts[pid] for pid in win_pair_ids]
                scored.append((min(win_counts), sum(win_counts), aid, ref_len))

            if not scored:
                continue
            scored.sort(key=lambda item: (item[0], item[1]), reverse=True)
            best_min, _best_tot, best_aid, best_len = scored[0]
            second_min = scored[1][0] if len(scored) > 1 else 0
            min_support = 3 if (hit.depth is not None and hit.depth < 15.0) else 5
            if best_min >= min_support and (
                len(scored) == 1 or best_min >= max(second_min, 1) * 3
            ):
                rescued_by_id[id(hit)] = dataclasses.replace(
                    hit,
                    allele_id=best_aid,
                    identity=100.0,
                    coverage=1.0,
                    alignment_length=best_len,
                )

    if not rescued_by_id:
        return matches

    updated = [rescued_by_id.get(id(match), match) for match in matches]
    return _merge_duplicate_matches(updated)


def _filter_low_ratio_secondary_hits(matches: list[AlleleMatch]) -> list[AlleleMatch]:
    """Drop high-depth ghost secondary KMA hits below 10.5% of the primary exact hit."""
    max_exact_depth: dict[str, float] = {}
    for match in matches:
        if (
            match.identity == 100.0
            and match.coverage >= 1.0
            and match.depth is not None
        ):
            prev = max_exact_depth.get(match.locus, 0.0)
            if match.depth > prev:
                max_exact_depth[match.locus] = match.depth

    filtered: list[AlleleMatch] = []
    for match in matches:
        primary_depth = max_exact_depth.get(match.locus, 0.0)
        if (
            primary_depth >= _SECONDARY_MIN_PRIMARY_DEPTH
            and match.depth is not None
            and match.depth < primary_depth * _SECONDARY_MIN_DEPTH_RATIO
        ):
            continue
        filtered.append(match)
    return filtered


def refine_kma_matches(
    matches: list[AlleleMatch],
    *,
    res_path: Path,
    alleles_fasta: Path | None,
    loci: list[str],
    input_type: Literal["fasta", "fastq"],
) -> list[AlleleMatch]:
    """Refine parsed KMA ``.res`` hits using ``.fsa`` consensus and ``.frag.gz``.

    Gracefully returns *matches* unchanged when inputs are FASTA or when
    ``alleles.fasta`` / ``.fsa`` artifacts are absent (e.g. unit-test mocks).
    """
    if input_type != "fastq" or not matches:
        return matches
    if alleles_fasta is None or not alleles_fasta.is_file():
        return matches
    if alleles_fasta.stat().st_size > _MAX_IN_MEMORY_ALLELES_BYTES:
        return _filter_low_ratio_secondary_hits(matches)

    needed_headers = {
        f"{match.locus}{sep}{match.allele_id}"
        for match in matches
        for sep in ("_", "-")
    }
    fsa_seqs = _read_fsa_sequences(
        res_path.with_suffix(".fsa"), needed_headers=needed_headers
    )
    if not fsa_seqs:
        return matches

    # Skip allele FASTA loading completely when every match is already an exact
    # 100%/100% uppercase consensus hit (no remapping or k-mer rescue possible).
    needed_loci: set[str] = set()
    for match in matches:
        raw_fsa = _lookup_fsa_for_match(fsa_seqs, match.locus, match.allele_id)
        if not raw_fsa:
            continue
        is_exact = match.identity == 100.0 and match.coverage >= 1.0
        if not is_exact or not raw_fsa.isupper():
            needed_loci.add(match.locus)

    if not needed_loci:
        return _filter_low_ratio_secondary_hits(_merge_duplicate_matches(matches))

    seq_to_id, id_to_seq = load_allele_lookup_for_loci(alleles_fasta, needed_loci)
    remapped: list[AlleleMatch] = []
    for match in matches:
        if match.locus in needed_loci:
            raw_fsa = _lookup_fsa_for_match(fsa_seqs, match.locus, match.allele_id)
            if raw_fsa and raw_fsa.isupper():
                exact_aid = seq_to_id.get(match.locus, {}).get(raw_fsa)
                if exact_aid is not None:
                    remapped.append(
                        dataclasses.replace(
                            match,
                            allele_id=exact_aid,
                            identity=100.0,
                            coverage=1.0,
                            alignment_length=len(raw_fsa),
                        )
                    )
                    continue
        remapped.append(match)

    merged = _merge_duplicate_matches(remapped)
    verified = _verify_unconfirmed_loci(
        merged,
        fsa_seqs=fsa_seqs,
        frag_path=res_path.with_suffix(".frag.gz"),
        seq_to_id=seq_to_id,
        id_to_seq=id_to_seq,
        loci=loci,
    )
    return _filter_low_ratio_secondary_hits(verified)
