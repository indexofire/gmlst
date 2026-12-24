"""Single-pass direct output parsers for the gseek alignment engine.

Avoids per-row ``AlignmentRecord`` frozen-dataclass materialization and
redundant ``AlleleMatch`` cloning on large scheme outputs (10k+ rows/sample)
while preserving exact parity with the legacy aligner parsers.
"""

from __future__ import annotations

import dataclasses
from collections import defaultdict
from pathlib import Path
from typing import Literal

from gmlst.aligners.base import (
    _MAX_FRAGMENTS_PER_LOCUS,
    AlleleMatch,
    split_allele_id,
)
from gmlst.fasta_io import iter_fasta_records

_COMPLEMENT = str.maketrans(
    "ACGTURYKMSWBDHVNacgturykmswbdhvn",
    "TGCAAYRMKSWVHDBNtgcaayrmkswvhdbn",
)
_ALLELE_ID_CACHE: dict[str, tuple[str, str]] = {}
_ALLELE_ID_CACHE_MAX = 250_000


def _revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def split_cached(raw_id: str) -> tuple[str, str]:
    """Split ``<locus>_<allele_id>`` with a bounded process-wide cache."""
    pair = _ALLELE_ID_CACHE.get(raw_id)
    if pair is None:
        if len(_ALLELE_ID_CACHE) >= _ALLELE_ID_CACHE_MAX:
            _ALLELE_ID_CACHE.clear()
        pair = split_allele_id(raw_id)
        _ALLELE_ID_CACHE[raw_id] = pair
    return pair


def _cap_grouped_fragments(
    grouped: dict[str, list[AlleleMatch]],
    limit: int = _MAX_FRAGMENTS_PER_LOCUS,
) -> list[AlleleMatch]:
    capped: list[AlleleMatch] = []
    for locus_frags in grouped.values():
        locus_frags.sort(key=lambda f: (f.identity, f.alignment_length), reverse=True)
        capped.extend(locus_frags[:limit])
    return capped


def extract_contig_match_sequence(
    contigs: dict[str, str],
    match: AlleleMatch,
    *,
    extend_clips: bool = False,
) -> str | None:
    """Slice oriented allele sequence from *contigs* for *match*.

    When *extend_clips* is True and *match* has small terminal soft-clips
    (e.g. a 5'/3' boundary SNP clipped by minimap2/nucmer) that fit inside the
    contig bounds, extend to the full allele span before slicing.
    """
    if match.sequence is not None:
        return match.sequence
    contig_seq = contigs.get(match.query_contig or "")
    if not contig_seq or match.query_start is None or match.query_end is None:
        return None
    start = match.query_start
    end = match.query_end
    if (
        extend_clips
        and match.allele_length is not None
        and match.allele_start is not None
        and match.allele_end is not None
        and match.allele_length > 0
    ):
        left_clip = match.allele_start
        right_clip = match.allele_length - match.allele_end
        max_clip = max(20, int(0.05 * match.allele_length))
        if (
            left_clip >= 0
            and right_clip >= 0
            and 0 < left_clip + right_clip <= max_clip
        ):
            if match.strand == "-":
                ext_start = start - right_clip
                ext_end = end + left_clip
            else:
                ext_start = start - left_clip
                ext_end = end + right_clip
            if 0 <= ext_start < ext_end <= len(contig_seq):
                start, end = ext_start, ext_end
    if start < 0 or end > len(contig_seq) or end <= start:
        return None
    block = contig_seq[start:end]
    if match.strand == "-":
        block = _revcomp(block)
    return block


def parse_minimap2_paf_fast(
    paf_path: Path,
    loci: list[str],
    sample: Path | dict[str, str],
) -> tuple[list[AlleleMatch], list[AlleleMatch]]:
    """Parse minimap2 PAF directly into ``(best_matches, capped_fragments)``."""
    if not paf_path.is_file():
        return [], []

    loci_set = set(loci)
    best: dict[tuple[str, str], AlleleMatch] = {}
    grouped: dict[str, list[AlleleMatch]] = defaultdict(list)
    id_cache = _ALLELE_ID_CACHE

    with paf_path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line[0] == "#" or line[0] == "\n":
                continue
            cols = line.split("\t", 13)
            if len(cols) < 12:
                continue

            qname = cols[0]
            pair = id_cache.get(qname)
            if pair is None:
                pair = split_cached(qname)
            locus, allele_id = pair
            if locus not in loci_set:
                continue

            qlen = int(cols[1])
            qstart = int(cols[2])
            qend = int(cols[3])
            strand = cols[4]
            contig_name = cols[5]
            contig_len = int(cols[6])
            tstart = int(cols[7])
            tend = int(cols[8])
            nmatch = int(cols[9])
            blen = int(cols[10])

            nm: int | None = None
            dv: float | None = None
            if len(cols) > 12:
                c12 = cols[12]
                if c12.startswith("NM:i:"):
                    nm = int(c12[5:])
                else:
                    if c12.startswith("dv:f:"):
                        dv = float(c12[5:])
                    if len(cols) > 13:
                        for tag in cols[13].split("\t"):
                            if tag.startswith("NM:i:"):
                                nm = int(tag[5:])
                                break
                            if dv is None and tag.startswith("dv:f:"):
                                dv = float(tag[5:])

            if nm is not None:
                total = nmatch + nm
                identity = (nmatch / total * 100.0) if total > 0 else 0.0
            elif dv is not None:
                identity = max(0.0, min(100.0, (1.0 - dv) * 100.0))
            else:
                identity = (nmatch / blen * 100.0) if blen > 0 else 0.0
            if tstart > tend:
                tstart, tend = tend, tstart
            if qstart > qend:
                qstart, qend = qend, qstart
            coverage = ((qend - qstart) / qlen) if qlen > 0 else 0.0

            frag = AlleleMatch(
                locus=locus,
                allele_id=allele_id,
                identity=identity,
                coverage=coverage,
                strand=strand,
                alignment_length=blen,
                score=identity * coverage,
                query_contig=contig_name,
                query_contig_length=contig_len,
                query_start=tstart,
                query_end=tend,
                allele_length=qlen,
                allele_start=qstart,
                allele_end=qend,
            )

            key = (locus, allele_id)
            prev = best.get(key)
            if (
                prev is None
                or identity > prev.identity
                or (identity == prev.identity and coverage > prev.coverage)
            ):
                best[key] = frag
            grouped[locus].append(frag)

    raw_matches = list(best.values())
    raw_capped = _cap_grouped_fragments(grouped)
    if not raw_matches and not raw_capped:
        return [], []

    contigs = sample if isinstance(sample, dict) else dict(iter_fasta_records(sample))
    matches = [
        dataclasses.replace(
            m,
            sequence=extract_contig_match_sequence(contigs, m, extend_clips=True),
        )
        for m in raw_matches
    ]
    capped = [
        dataclasses.replace(
            frag,
            sequence=extract_contig_match_sequence(contigs, frag, extend_clips=False),
        )
        for frag in raw_capped
    ]
    return matches, capped


def parse_blast_tsv_fast(
    tsv_path: Path,
    loci: list[str],
    *,
    count_same_copy: bool = False,
) -> tuple[list[AlleleMatch], list[AlleleMatch]]:
    """Parse BLAST tabular outfmt 6 into ``(best_matches, capped_fragments)``."""
    if not tsv_path.is_file():
        return [], []

    loci_set = set(loci)
    best: dict[tuple[str, str], AlleleMatch] = {}
    grouped: dict[str, list[AlleleMatch]] = defaultdict(list)
    copies: dict[tuple[str, str], set[tuple[str, int, int]]] = {}
    id_cache = _ALLELE_ID_CACHE

    with tsv_path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            raw = line.rstrip("\r\n")
            if not raw or raw[0] == "#":
                continue
            parts = raw.split("\t")
            if len(parts) < 11:
                continue

            qseqid = parts[0]
            pair = id_cache.get(qseqid)
            if pair is None:
                pair = split_cached(qseqid)
            locus, allele_id = pair
            if locus not in loci_set:
                continue

            sseqid = parts[1]
            pident = float(parts[2])
            aln_len = int(parts[3])
            qlen = int(parts[4])
            qs = int(parts[5])
            qe = int(parts[6])
            ss = int(parts[7])
            se = int(parts[8])
            score = float(parts[10])
            sseq = (parts[11].strip() or None) if len(parts) > 11 else None

            if ss <= se:
                strand = "+"
                seq_start, seq_end = ss, se
            else:
                strand = "-"
                seq_start, seq_end = se, ss
            a_start, a_end = (qs - 1, qe) if qs <= qe else (qe - 1, qs)
            coverage = min(max((a_end - a_start) / qlen, 0.0), 1.0) if qlen > 0 else 0.0

            key = (locus, allele_id)
            if count_same_copy:
                seen = copies.get(key)
                if seen is None:
                    seen = set()
                    copies[key] = seen
                seen.add((sseqid, seq_start, seq_end))

            frag = AlleleMatch(
                locus=locus,
                allele_id=allele_id,
                identity=pident,
                coverage=coverage,
                alignment_length=aln_len,
                score=score,
                sequence=sseq,
                strand=strand,
                query_contig=sseqid,
                query_start=seq_start,
                query_end=seq_end,
                allele_length=qlen,
                allele_start=a_start,
                allele_end=a_end,
            )

            prev = best.get(key)
            if (
                prev is None
                or pident > prev.identity
                or (pident == prev.identity and coverage > prev.coverage)
            ):
                best[key] = frag
            grouped[locus].append(frag)

    if count_same_copy:
        matches = [
            dataclasses.replace(
                frag,
                copy_count=max(1, len(copies.get((frag.locus, frag.allele_id), ()))),
            )
            for frag in best.values()
        ]
    else:
        matches = list(best.values())
    capped = _cap_grouped_fragments(grouped)
    return matches, capped


def parse_kma_res_fast(
    res_path: Path,
    loci: list[str],
    input_type: Literal["fasta", "fastq"],
) -> list[AlleleMatch]:
    """Parse KMA ``.res`` tabular output directly into ``AlleleMatch`` rows."""
    if not res_path.is_file():
        return []

    loci_set = set(loci)
    id_cache = _ALLELE_ID_CACHE
    keep_depth = input_type == "fastq"
    matches: list[AlleleMatch] = []

    t_idx = 0
    sc_idx = 1
    len_idx = 3
    id_idx = 4
    cov_idx = 5
    qid_idx: int | None = 6
    qcov_idx: int | None = 7
    dep_idx = 8
    min_cols = (
        max(t_idx, sc_idx, len_idx, id_idx, cov_idx, dep_idx) + 1
        if keep_depth
        else max(t_idx, sc_idx, len_idx, id_idx, cov_idx) + 1
    )
    header_seen = False

    with res_path.open(encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            if line[0] == "#":
                cols = [col.strip() for col in line.lstrip("#").split("\t")]
                col_map = {name: idx for idx, name in enumerate(cols)}
                t_idx = col_map.get("Template", 0)
                sc_idx = col_map.get("Score", 1)
                len_idx = col_map.get("Template_length", 3)
                id_idx = col_map.get("Template_Identity", 4)
                cov_idx = col_map.get("Template_Coverage", 5)
                qid_idx = col_map.get("Query_Identity")
                qcov_idx = col_map.get("Query_Coverage")
                dep_idx = col_map.get("Depth", 8)
                min_cols = (
                    max(t_idx, sc_idx, len_idx, id_idx, cov_idx, dep_idx) + 1
                    if keep_depth
                    else max(t_idx, sc_idx, len_idx, id_idx, cov_idx) + 1
                )
                header_seen = True
                continue
            if not header_seen:
                continue

            cols = line.split("\t")
            if len(cols) < min_cols:
                continue
            template = cols[t_idx].strip()
            if not template:
                continue
            pair = id_cache.get(template)
            if pair is None:
                pair = split_cached(template)
            locus, allele_id = pair
            if locus not in loci_set:
                continue

            try:
                t_id = float(cols[id_idx])
                t_cov = float(cols[cov_idx])
                score = float(cols[sc_idx])
                alignment_length = int(float(cols[len_idx]))
                depth = float(cols[dep_idx]) if keep_depth else None
                if (
                    qid_idx is not None
                    and qid_idx < len(cols)
                    and cols[qid_idx].strip()
                ):
                    identity = min(t_id, float(cols[qid_idx]))
                else:
                    identity = t_id
                if (
                    qcov_idx is not None
                    and qcov_idx < len(cols)
                    and cols[qcov_idx].strip()
                ):
                    coverage = min(t_cov, float(cols[qcov_idx])) / 100.0
                else:
                    coverage = t_cov / 100.0
            except ValueError:
                continue

            matches.append(
                AlleleMatch(
                    locus=locus,
                    allele_id=allele_id,
                    identity=identity,
                    coverage=coverage,
                    score=score,
                    depth=depth,
                    alignment_length=alignment_length,
                )
            )
    return matches
