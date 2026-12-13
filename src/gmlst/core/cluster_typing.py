"""Two-stage clustered FASTA typing: representative mapping + xxh3_128 + fallback.

Stage 1 aligns clustered representative alleles against the sample assembly
(with multi-hit secondary alignments enabled for minimap2 so paralogous copies
are preserved), then projects each alignment onto exact genomic slice
coordinates and verifies 100%-identical alleles via 128-bit ``xxh3_128``.

Only loci with a single unambiguous exact genomic hit fast-path out of Stage 1;
novel/closest, partial/split, missing (in MLST), and multi-copy loci fall back
per-locus to Stage 2 alignment against their full ``<locus>.tfa`` files,
guaranteeing lossless parity with full-database alignment.
"""

from __future__ import annotations

import logging
from collections import defaultdict
from collections.abc import Callable
from pathlib import Path
from typing import Any

import xxhash

from gmlst.aligners.base import AlignmentResult, AlleleMatch
from gmlst.core.cluster_index import ClusteredSchemeIndex
from gmlst.fasta_io import iter_fasta_records
from gmlst.utils import temp_dir

logger = logging.getLogger(__name__)

_COMPLEMENT = str.maketrans(
    "ACGTRYKMSWBDHVNacgtrykmswbdhvn",
    "TGCAYRMKSWVHDBNtgcayrmkswvhdbn",
)


def _revcomp(seq: str) -> str:
    """Reverse-complement an IUPAC nucleotide string."""
    return seq.translate(_COMPLEMENT)[::-1]


def _make_exact_match(
    *,
    locus: str,
    allele_id: str,
    strand: str,
    qlen: int,
    backend: str,
    seq_oriented: str,
    contig: str,
    contig_len: int | None,
    slice_start: int,
    slice_end: int,
) -> AlleleMatch:
    return AlleleMatch(
        locus=locus,
        allele_id=allele_id,
        identity=100.0,
        coverage=1.0,
        strand=strand,
        alignment_length=qlen,
        score=100.0,
        sequence=seq_oriented if backend == "blastn" else None,
        copy_count=1,
        query_contig=contig,
        query_contig_length=contig_len,
        query_start=(slice_start + 1) if backend == "blastn" else slice_start,
        query_end=slice_end,
        allele_length=qlen,
        allele_start=0,
        allele_end=qlen,
    )


def resolve_stage1_exact_matches(
    *,
    stage1_aln: AlignmentResult,
    cluster_index: ClusteredSchemeIndex,
    sample_path: Path,
    loci: list[str],
    backend: str,
    scheme_type: str,
    cgmlst_refine_missing_cap: int = 0,
) -> tuple[dict[str, AlleleMatch], list[str]]:
    """Resolve unambiguous exact allele matches from Stage 1 hits.

    Returns ``(exact_matches, stage2_loci)`` where *exact_matches* maps each
    cleanly resolved locus to its single exact :class:`AlleleMatch` and
    *stage2_loci* lists the remaining loci requiring full ``<locus>.tfa``
    alignment.
    """
    source_hits = stage1_aln.fragments if stage1_aln.fragments else stage1_aln.matches
    by_locus: dict[str, list[AlleleMatch]] = defaultdict(list)
    for frag in source_hits:
        by_locus[frag.locus].append(frag)
    hit_loci = set(by_locus)

    contigs: dict[str, str] | None = None
    exact_matches: dict[str, AlleleMatch] = {}
    is_blastn = backend == "blastn"

    for locus in loci:
        locus_frags = by_locus.get(locus)
        locus_table = cluster_index.locus_hashes.get(locus)
        if not locus_frags or not locus_table:
            continue

        seen_slices: set[tuple[str, int, int, str]] = set()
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
                    _matched_alleles[aid] = _make_exact_match(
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

            if (
                qstart == 0
                and qend == qlen
                and (tend - tstart) == qlen
                and frag.sequence is not None
                and len(frag.sequence) == qlen
                and (not is_blastn or "-" not in frag.sequence)
            ):
                slice_key = (contig, tstart, tend, strand)
                if slice_key not in seen_slices:
                    seen_slices.add(slice_key)
                    seq_oriented = frag.sequence.upper()
                    hit_ids = locus_table.get(
                        xxhash.xxh3_128_digest(seq_oriented.encode("ascii"))
                    )
                    if hit_ids is not None:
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
                continue

            if contigs is None:
                contigs = dict(iter_fasta_records(sample_path))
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
                    continue
                seen_slices.add(slice_key)
                raw = contig_seq[s:e]
                seq_oriented = _revcomp(raw) if strand == "-" else raw
                hit_ids = locus_table.get(
                    xxhash.xxh3_128_digest(seq_oriented.encode("ascii"))
                )
                if hit_ids is not None:
                    _record_hits(
                        hit_ids,
                        contig,
                        contig_len,
                        s,
                        e,
                        strand,
                        qlen,
                        seq_oriented,
                    )

        if len(matched_alleles) == 1 and len(matched_intervals) == 1:
            exact_matches[locus] = next(iter(matched_alleles.values()))

    if scheme_type != "cgmlst":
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


def run_clustered_alignment_phase_impl(
    *,
    ctx: Any,
    sample: Any,
    scheme: Any,
    aligner: Any,
    backend: str,
    sample_source: Path | tuple[Path, Path],
    write_merged_fasta_fn: Callable[[list[Path], Path], None],
    cgmlst_refine_missing_cap: int = 0,
) -> tuple[dict[str, AlleleMatch], AlignmentResult]:
    """Execute Stage 1 clustered alignment + Stage 2 targeted lossless fallback."""
    cluster_index: ClusteredSchemeIndex = ctx.cluster_index
    stage1_aligner = ctx.cluster_stage1_aligner or aligner
    stage1_index_path = (
        cluster_index.index_dir
        if backend == "minimap2"
        else (cluster_index.index_dir / "alleles")
    )

    stage1_aln: AlignmentResult = stage1_aligner.align(
        sample.path,
        stage1_index_path,
        scheme.loci,
        "fasta",
    )
    exact_matches, stage2_loci = resolve_stage1_exact_matches(
        stage1_aln=stage1_aln,
        cluster_index=cluster_index,
        sample_path=sample.path,
        loci=scheme.loci,
        backend=backend,
        scheme_type=ctx.scheme_type,
        cgmlst_refine_missing_cap=cgmlst_refine_missing_cap,
    )

    if not stage2_loci:
        logger.info(
            "Clustered Stage 1 resolved %d/%d exact loci for %s (Stage 2 skipped)",
            len(exact_matches),
            len(scheme.loci),
            sample.path.name,
        )
        return (
            exact_matches,
            AlignmentResult(
                sample_id=sample.sample_id,
                matches=[],
                failed_loci=[],
                backend=backend,
                runtime_seconds=stage1_aln.runtime_seconds,
            ),
        )

    targeted_fastas = [
        scheme.allele_files[loc] for loc in stage2_loci if loc in scheme.allele_files
    ]
    if not targeted_fastas:
        return (
            exact_matches,
            AlignmentResult(
                sample_id=sample.sample_id,
                matches=[],
                failed_loci=stage2_loci,
                backend=backend,
                runtime_seconds=stage1_aln.runtime_seconds,
            ),
        )

    with temp_dir("gmlst_cstage2_") as tmp:
        idx_dir = tmp / "idx"
        idx_dir.mkdir(parents=True, exist_ok=True)
        write_merged_fasta_fn(targeted_fastas, idx_dir / "alleles.fasta")
        stage2_idx = (idx_dir / "alleles") if backend == "blastn" else idx_dir
        stage2_aln: AlignmentResult = aligner.align(
            sample_source,
            stage2_idx,
            stage2_loci,
            "fasta",
        )

    logger.info(
        "Clustered Stage 1 resolved %d exact loci; Stage 2 aligned %d loci for %s",
        len(exact_matches),
        len(stage2_loci),
        sample.path.name,
    )
    return (
        exact_matches,
        AlignmentResult(
            sample_id=stage2_aln.sample_id,
            matches=stage2_aln.matches,
            failed_loci=stage2_aln.failed_loci,
            backend=stage2_aln.backend,
            runtime_seconds=stage1_aln.runtime_seconds + stage2_aln.runtime_seconds,
            fragments=stage2_aln.fragments,
        ),
    )
