"""Stage-1 clustered representative byte-slicing and coordinate exact hashing."""

from __future__ import annotations

import json
import os
import tempfile
import threading
from collections import defaultdict
from collections.abc import Collection
from pathlib import Path

import xxhash

from gmlst.aligners.base import AlignmentResult, AlleleMatch, split_allele_id
from gmlst.core.cluster_index import ClusteredSchemeIndex
from gmlst.core.cluster_stage0 import make_exact_match, revcomp_iupac
from gmlst.core.types import CGMLST_SCHEME_TYPES
from gmlst.fasta_io import iter_fasta_records

_OFFSET_LOCK = threading.Lock()
_REP_OFFSETS_CACHE: dict[tuple[str, int, int], dict[str, tuple[int, int]]] = {}
_MAX_INDEL_LENGTH_PROBES = 32


def _iter_indel_probe_candidates(
    *,
    tstart: int,
    tend: int,
    qlen: int,
    qstart: int,
    qend: int,
    strand: str,
    locus_lengths: tuple[int, ...],
) -> list[tuple[int, int]]:
    """Generate anchored genomic ``(start, end)`` slices for indel-length alleles."""
    obs_span = tend - tstart
    implied_span = obs_span + qstart + (qlen - qend)
    max_delta = max(60, qlen // 4)

    alt_lens: list[int] = []
    if obs_span != qlen and obs_span in locus_lengths:
        alt_lens.append(obs_span)
    ranked = sorted(
        (
            length
            for length in locus_lengths
            if length != qlen
            and length != obs_span
            and abs(length - implied_span) <= max_delta
        ),
        key=lambda length: abs(length - implied_span),
    )
    alt_lens.extend(ranked[: _MAX_INDEL_LENGTH_PROBES - len(alt_lens)])

    out: list[tuple[int, int]] = []
    if strand == "-":
        e5 = tend + qstart
        s3 = tstart - (qlen - qend)
        for length in alt_lens:
            if length == obs_span:
                out.append((tstart, tend))
            out.append((e5 - length, e5))
            out.append((s3, s3 + length))
            out.append((tstart, tstart + length))
            out.append((tend - length, tend))
    else:
        s5 = tstart - qstart
        e3 = tend + (qlen - qend)
        for length in alt_lens:
            if length == obs_span:
                out.append((tstart, tend))
            out.append((s5, s5 + length))
            out.append((e3 - length, e3))
            out.append((tstart, tstart + length))
            out.append((tend - length, tend))
    return out


def _resolve_rep_header_locus(
    header: str,
    known_loci: frozenset[str] | None,
) -> str:
    """Extract locus name from a representative FASTA header.

    Uses ``split_allele_id`` on the fast path, and when *known_loci* is
    provided falls back to longest-prefix matching before ``_``/``-`` so
    legacy headers with underscores inside the allele ID (e.g. ``locA_new_1``)
    still map back to ``locA``.
    """
    locus, _ = split_allele_id(header)
    if known_loci is None or locus in known_loci:
        return locus
    idx = len(header)
    while idx > 0:
        sep_pos = max(header.rfind("_", 0, idx), header.rfind("-", 0, idx))
        if sep_pos <= 0:
            break
        candidate = header[:sep_pos]
        if candidate in known_loci:
            return candidate
        idx = sep_pos
    if header in known_loci:
        return header
    return locus


def _offsets_match_known_loci(
    offsets: dict[str, tuple[int, int]],
    known_loci: frozenset[str] | None,
) -> bool:
    """Return True when *offsets* is consistent with *known_loci* (if supplied)."""
    if known_loci is None:
        return True
    return bool(offsets) and all(loc in known_loci for loc in offsets)


def load_or_build_rep_offsets(
    reps_fasta: Path,
    *,
    known_loci: Collection[str] | None = None,
) -> dict[str, tuple[int, int]]:
    """Return contiguous byte ``(start, end)`` spans per locus in *reps_fasta*."""
    resolved = reps_fasta.resolve()
    st = resolved.stat()
    if st.st_size == 0:
        return {}
    known_loci_set = frozenset(known_loci) if known_loci is not None else None
    cache_key = (str(resolved), st.st_mtime_ns, st.st_size)
    cached = _REP_OFFSETS_CACHE.get(cache_key)
    if cached is not None and _offsets_match_known_loci(cached, known_loci_set):
        return cached

    offsets_file = resolved.parent / "reps_offsets.json"
    with _OFFSET_LOCK:
        cached = _REP_OFFSETS_CACHE.get(cache_key)
        if cached is not None and _offsets_match_known_loci(cached, known_loci_set):
            return cached
        if offsets_file.is_file():
            try:
                payload = json.loads(offsets_file.read_text(encoding="utf-8"))
                raw_offsets = (
                    payload.get("offsets") if isinstance(payload, dict) else None
                )
                if (
                    isinstance(payload, dict)
                    and payload.get("size") == st.st_size
                    and payload.get("mtime_ns") == st.st_mtime_ns
                    and isinstance(raw_offsets, dict)
                ):
                    loaded: dict[str, tuple[int, int]] = {}
                    for loc, span in raw_offsets.items():
                        if not isinstance(span, (list, tuple)) or len(span) != 2:
                            raise ValueError("Invalid rep offset span")
                        loaded[str(loc)] = (int(span[0]), int(span[1]))
                    if _offsets_match_known_loci(loaded, known_loci_set):
                        _REP_OFFSETS_CACHE[cache_key] = loaded
                        return loaded
            except (OSError, ValueError, KeyError, TypeError):
                pass

        offsets: dict[str, tuple[int, int]] = {}
        cur_locus: str | None = None
        cur_start = 0
        pos = 0
        with resolved.open("rb") as fh:
            for raw_line in fh:
                line_len = len(raw_line)
                if raw_line.startswith(b">"):
                    header = raw_line[1:].split(None, 1)[0].decode("utf-8", "replace")
                    locus = _resolve_rep_header_locus(header, known_loci_set)
                    if locus != cur_locus:
                        if cur_locus is not None:
                            prev = offsets.get(cur_locus)
                            offsets[cur_locus] = (
                                (cur_start, pos) if prev is None else (-1, -1)
                            )
                        cur_locus = locus
                        cur_start = pos
                pos += line_len
        if cur_locus is not None:
            prev = offsets.get(cur_locus)
            offsets[cur_locus] = (cur_start, pos) if prev is None else (-1, -1)

        if any(span == (-1, -1) for span in offsets.values()):
            offsets = {}
        else:
            try:
                fd, tmp_name = tempfile.mkstemp(
                    prefix=".reps_offsets_", suffix=".json", dir=resolved.parent
                )
                tmp_path = Path(tmp_name)
                try:
                    with os.fdopen(fd, "w", encoding="utf-8") as fh:
                        json.dump(
                            {
                                "size": st.st_size,
                                "mtime_ns": st.st_mtime_ns,
                                "offsets": offsets,
                            },
                            fh,
                        )
                    os.replace(tmp_path, offsets_file)
                except BaseException:
                    tmp_path.unlink(missing_ok=True)
                    raise
            except OSError:
                pass  # Read-only index dir; keep offsets in memory

        if len(_REP_OFFSETS_CACHE) >= 8:
            _REP_OFFSETS_CACHE.clear()
        _REP_OFFSETS_CACHE[cache_key] = offsets
        return offsets


def write_subset_representatives(
    reps_fasta: Path,
    offsets: dict[str, tuple[int, int]],
    loci: list[str],
    out_path: Path,
) -> int:
    """Copy contiguous byte ranges for *loci* from *reps_fasta* to *out_path*."""
    written = 0
    with reps_fasta.open("rb") as src, out_path.open("wb") as dst:
        for loc in loci:
            span = offsets.get(loc)
            if span is None:
                continue
            start, end = span
            if end <= start:
                continue
            src.seek(start)
            dst.write(src.read(end - start))
            written += 1
    return written


def resolve_stage1_exact_matches(
    *,
    stage1_aln: AlignmentResult,
    cluster_index: ClusteredSchemeIndex,
    sample_path: Path,
    loci: list[str],
    backend: str,
    scheme_type: str,
    cgmlst_refine_missing_cap: int = 0,
    extra_matches_out: list[AlleleMatch] | None = None,
    count_same_copy: bool = False,
    sample_contigs: dict[str, str] | None = None,
) -> tuple[dict[str, AlleleMatch], list[str]]:
    """Resolve unambiguous exact allele matches from Stage 1 hits.

    Returns ``(exact_matches, stage2_loci)`` where *exact_matches* maps each
    cleanly resolved locus to its primary exact :class:`AlleleMatch` and
    *stage2_loci* lists the remaining loci requiring Stage-2 alignment.
    When *extra_matches_out* is provided, identical-sequence sibling allele IDs
    (or distinct paralogous exact alleles when ``count_same_copy`` is False)
    are appended so downstream calling produces full multi-hit exact calls
    without needing Stage 2. When *sample_contigs* is provided, populated
    contigs are reused directly and an empty dict is populated lazily on first
    need so subsequent calls avoid re-reading *sample_path*.
    """
    source_hits = stage1_aln.fragments if stage1_aln.fragments else stage1_aln.matches
    by_locus: dict[str, list[AlleleMatch]] = defaultdict(list)
    for frag in source_hits:
        by_locus[frag.locus].append(frag)
    hit_loci = set(by_locus)

    contigs: dict[str, str] = sample_contigs if sample_contigs is not None else {}
    contigs_loaded = bool(contigs)
    exact_matches: dict[str, AlleleMatch] = {}
    is_blastn = backend == "blastn"

    for locus in loci:
        locus_frags = by_locus.get(locus)
        locus_table = cluster_index.locus_hashes.get(locus)
        if not locus_frags or not locus_table:
            continue

        locus_lengths = cluster_index.locus_lengths.get(locus, ())
        seen_slices: set[tuple[str, int, int, str]] = set()
        matched_slices: set[tuple[str, int, int, str]] = set()
        matched_alleles: dict[str, AlleleMatch] = {}
        matched_intervals: set[tuple[str, int, int]] = set()

        def _record_hits(
            hit_ids: tuple[str, ...],
            contig: str,
            contig_len: int | None,
            s: int,
            e: int,
            strand: str,
            qlen: int,
            seq_oriented: str,
            *,
            _locus: str = locus,
            _matched_alleles: dict[str, AlleleMatch] = matched_alleles,
            _matched_intervals: set[tuple[str, int, int]] = matched_intervals,
        ) -> None:
            _matched_intervals.add((contig, s, e))
            for aid in hit_ids:
                if aid not in _matched_alleles:
                    _matched_alleles[aid] = make_exact_match(
                        locus=_locus,
                        allele_id=aid,
                        strand=strand,
                        qlen=qlen,
                        backend=backend,
                        seq_oriented=seq_oriented,
                        contig=contig,
                        contig_len=contig_len,
                        slice_start=s,
                        slice_end=e,
                    )

        for frag in locus_frags:
            if (
                backend == "kma"
                and frag.query_contig is None
                and frag.sequence
                and "-" not in frag.sequence
            ):
                seq_oriented = frag.sequence.upper()
                hit_ids = locus_table.get(
                    xxhash.xxh3_128_digest(seq_oriented.encode("ascii"))
                )
                if hit_ids is not None:
                    matched_intervals.add(("kma_consensus", 0, len(seq_oriented)))
                    for aid in hit_ids:
                        if aid not in matched_alleles:
                            matched_alleles[aid] = AlleleMatch(
                                locus=locus,
                                allele_id=aid,
                                identity=100.0,
                                coverage=1.0,
                                strand=frag.strand or "+",
                                alignment_length=len(seq_oriented),
                                score=100.0,
                                depth=frag.depth,
                                sequence=seq_oriented,
                                copy_count=1,
                            )
                continue
            if (
                frag.query_contig is None
                or frag.query_start is None
                or frag.query_end is None
                or frag.allele_length is None
                or frag.allele_start is None
                or frag.allele_end is None
                or frag.allele_length <= 0
            ):
                continue

            contig = frag.query_contig
            tstart = (frag.query_start - 1) if is_blastn else frag.query_start
            tend = frag.query_end
            qlen = frag.allele_length
            qstart = frag.allele_start
            qend = frag.allele_end
            strand = frag.strand or "+"

            frag_matched = False
            if (
                qstart == 0
                and qend == qlen
                and (tend - tstart) == qlen
                and frag.sequence is not None
                and len(frag.sequence) == qlen
                and (not is_blastn or "-" not in frag.sequence)
            ):
                slice_key = (contig, tstart, tend, strand)
                if slice_key in seen_slices:
                    if slice_key in matched_slices:
                        frag_matched = True
                else:
                    seen_slices.add(slice_key)
                    seq_oriented = frag.sequence.upper()
                    hit_ids = locus_table.get(
                        xxhash.xxh3_128_digest(seq_oriented.encode("ascii"))
                    )
                    if hit_ids is not None:
                        matched_slices.add(slice_key)
                        _record_hits(
                            hit_ids,
                            contig,
                            frag.query_contig_length,
                            tstart,
                            tend,
                            strand,
                            qlen,
                            seq_oriented,
                        )
                        frag_matched = True
                if frag_matched:
                    continue

            if not contigs_loaded:
                contigs.update(iter_fasta_records(sample_path))
                contigs_loaded = True
            contig_seq = contigs.get(contig)
            if contig_seq is None:
                continue
            contig_len = len(contig_seq)

            if strand == "-":
                e5 = tend + qstart
                cand_5 = (e5 - qlen, e5)
                s3 = tstart - (qlen - qend)
                cand_3 = (s3, s3 + qlen)
            else:
                s5 = tstart - qstart
                cand_5 = (s5, s5 + qlen)
                e3 = tend + (qlen - qend)
                cand_3 = (e3 - qlen, e3)

            candidates = (cand_5,) if cand_3 == cand_5 else (cand_5, cand_3)
            for s, e in candidates:
                if s < 0 or e > contig_len:
                    continue
                slice_key = (contig, s, e, strand)
                if slice_key in seen_slices:
                    if slice_key in matched_slices:
                        frag_matched = True
                    continue
                seen_slices.add(slice_key)
                raw = contig_seq[s:e]
                seq_oriented = revcomp_iupac(raw) if strand == "-" else raw
                hit_ids = locus_table.get(
                    xxhash.xxh3_128_digest(seq_oriented.encode("ascii"))
                )
                if hit_ids is not None:
                    matched_slices.add(slice_key)
                    _record_hits(
                        hit_ids,
                        contig,
                        contig_len,
                        s,
                        e,
                        strand,
                        e - s,
                        seq_oriented,
                    )
                    frag_matched = True

            if not frag_matched and len(locus_lengths) > 1:
                for s, e in _iter_indel_probe_candidates(
                    tstart=tstart,
                    tend=tend,
                    qlen=qlen,
                    qstart=qstart,
                    qend=qend,
                    strand=strand,
                    locus_lengths=locus_lengths,
                ):
                    if s < 0 or e > contig_len or e <= s:
                        continue
                    slice_key = (contig, s, e, strand)
                    if slice_key in seen_slices:
                        if slice_key in matched_slices:
                            break
                        continue
                    seen_slices.add(slice_key)
                    raw = contig_seq[s:e]
                    seq_oriented = revcomp_iupac(raw) if strand == "-" else raw
                    hit_ids = locus_table.get(
                        xxhash.xxh3_128_digest(seq_oriented.encode("ascii"))
                    )
                    if hit_ids is not None:
                        matched_slices.add(slice_key)
                        _record_hits(
                            hit_ids,
                            contig,
                            contig_len,
                            s,
                            e,
                            strand,
                            e - s,
                            seq_oriented,
                        )
                        break

        if matched_alleles and (len(matched_intervals) == 1 or not count_same_copy):
            if len(matched_alleles) == 1:
                exact_matches[locus] = next(iter(matched_alleles.values()))
            elif extra_matches_out is not None:
                allele_list = list(matched_alleles.values())
                exact_matches[locus] = allele_list[0]
                extra_matches_out.extend(allele_list[1:])

    if scheme_type not in CGMLST_SCHEME_TYPES:
        stage2_loci = [loc for loc in loci if loc not in exact_matches]
    else:
        hit_unresolved = [
            loc for loc in loci if loc not in exact_matches and loc in hit_loci
        ]
        zero_hit = [
            loc for loc in loci if loc not in exact_matches and loc not in hit_loci
        ]
        if cgmlst_refine_missing_cap > 0 and len(zero_hit) <= cgmlst_refine_missing_cap:
            stage2_loci = [loc for loc in loci if loc not in exact_matches]
        else:
            stage2_loci = hit_unresolved

    return exact_matches, stage2_loci
