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

import json
import logging
import os
import tempfile
import threading
from collections import defaultdict
from collections.abc import Callable
from pathlib import Path
from typing import Any

import xxhash

from gmlst.aligners.base import AlignmentResult, AlleleMatch, split_allele_id
from gmlst.core.chunked_align import align_targeted_fastas_chunked
from gmlst.core.cluster_index import ClusteredSchemeIndex
from gmlst.fasta_io import iter_fasta_records
from gmlst.utils import temp_dir

logger = logging.getLogger(__name__)

_CDS_PREFILTER_MIN_LOCI = 50
_OFFSET_LOCK = threading.Lock()
_LENGTH_TO_LOCI_CACHE: dict[int, dict[int, tuple[str, ...]]] = {}
_REP_OFFSETS_CACHE: dict[tuple[str, int, int], dict[str, tuple[int, int]]] = {}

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


def _length_to_loci(cluster_index: ClusteredSchemeIndex) -> dict[int, tuple[str, ...]]:
    """Invert ``cluster_index.locus_lengths`` into ``length -> (locus, ...)``."""
    key = id(cluster_index)
    cached = _LENGTH_TO_LOCI_CACHE.get(key)
    if cached is not None:
        return cached
    buckets: dict[int, list[str]] = defaultdict(list)
    for locus, lengths in cluster_index.locus_lengths.items():
        for length in lengths:
            buckets[length].append(locus)
    result = {length: tuple(loci_list) for length, loci_list in buckets.items()}
    if len(_LENGTH_TO_LOCI_CACHE) >= 8:
        _LENGTH_TO_LOCI_CACHE.clear()
    _LENGTH_TO_LOCI_CACHE[key] = result
    return result


def _load_or_build_rep_offsets(reps_fasta: Path) -> dict[str, tuple[int, int]]:
    """Return contiguous byte ``(start, end)`` spans per locus in *reps_fasta*."""
    resolved = reps_fasta.resolve()
    st = resolved.stat()
    cache_key = (str(resolved), st.st_mtime_ns, st.st_size)
    cached = _REP_OFFSETS_CACHE.get(cache_key)
    if cached is not None:
        return cached

    offsets_file = resolved.parent / "reps_offsets.json"
    with _OFFSET_LOCK:
        cached = _REP_OFFSETS_CACHE.get(cache_key)
        if cached is not None:
            return cached
        if offsets_file.is_file():
            try:
                payload = json.loads(offsets_file.read_text(encoding="utf-8"))
                if (
                    payload.get("size") == st.st_size
                    and payload.get("mtime_ns") == st.st_mtime_ns
                ):
                    loaded = {
                        str(loc): (int(span[0]), int(span[1]))
                        for loc, span in payload["offsets"].items()
                    }
                    _REP_OFFSETS_CACHE[cache_key] = loaded
                    return loaded
            except (OSError, ValueError, KeyError, TypeError):
                pass

        # Scan reps_fasta once (records are grouped contiguously per locus)
        offsets: dict[str, tuple[int, int]] = {}
        cur_locus: str | None = None
        cur_start = 0
        pos = 0
        with resolved.open("rb") as fh:
            for raw_line in fh:
                line_len = len(raw_line)
                if raw_line.startswith(b">"):
                    header = raw_line[1:].split(None, 1)[0].decode("utf-8", "replace")
                    locus, _ = split_allele_id(header)
                    if locus != cur_locus:
                        if cur_locus is not None:
                            prev = offsets.get(cur_locus)
                            if prev is None:
                                offsets[cur_locus] = (cur_start, pos)
                            else:
                                # Non-contiguous locus -> disable byte slicing safely
                                offsets[cur_locus] = (-1, -1)
                        cur_locus = locus
                        cur_start = pos
                pos += line_len
        if cur_locus is not None:
            prev = offsets.get(cur_locus)
            if prev is None:
                offsets[cur_locus] = (cur_start, pos)
            else:
                offsets[cur_locus] = (-1, -1)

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


def _write_subset_representatives(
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


def _resolve_cds_exact_matches(
    *,
    ctx: Any,
    sample_path: Path,
    cluster_index: ClusteredSchemeIndex,
    loci: list[str],
    backend: str,
) -> dict[str, AlleleMatch]:
    """Stage-0 Pyrodigal CDS exact-hash fast path using ``cluster_index`` xxh3_128."""
    core_mod = getattr(ctx, "core", None)
    if core_mod is None:
        return {}
    eh_flag = core_mod._exact_hash_prefilter_flag()
    if eh_flag is False:
        return {}
    if getattr(ctx, "count_same_copy", False):
        return {}

    try:
        genes = core_mod._predict_cds_genes(
            sample_path,
            cds_prediction_mode=getattr(ctx, "cds_prediction_mode", "single"),
            cds_training_file=getattr(ctx, "cds_training_file", None),
            cds_closed_ends=getattr(ctx, "cds_closed_ends", False),
        )
    except Exception as exc:  # noqa: BLE001  # fall back cleanly to Stage 1 alignment
        logger.debug(
            "Clustered Stage-0 CDS prediction skipped for %s: %s", sample_path, exc
        )
        return {}

    if not genes:
        return {}

    len_to_loci = _length_to_loci(cluster_index)
    loci_set = set(loci)
    hits_by_locus: dict[str, list[tuple[Any, tuple[str, ...], str]]] = defaultdict(list)

    for gene in genes:
        seq = gene.sequence.upper()
        cand_loci = len_to_loci.get(len(seq))
        if not cand_loci:
            continue
        digest = xxhash.xxh3_128_digest(seq.encode("ascii"))
        for loc in cand_loci:
            if loc not in loci_set:
                continue
            hit_ids = cluster_index.locus_hashes.get(loc, {}).get(digest)
            if hit_ids:
                hits_by_locus[loc].append((gene, hit_ids, seq))

    exact_matches: dict[str, AlleleMatch] = {}
    for loc, entries in hits_by_locus.items():
        if len(entries) != 1:
            continue
        gene, hit_ids, seq = entries[0]
        if len(hit_ids) != 1:
            continue
        exact_matches[loc] = _make_exact_match(
            locus=loc,
            allele_id=hit_ids[0],
            strand=gene.strand or "+",
            qlen=len(seq),
            backend=backend,
            seq_oriented=seq,
            contig=gene.contig_id or "",
            contig_len=None,
            slice_start=gene.start if gene.start is not None else 0,
            slice_end=gene.end if gene.end is not None else len(seq),
        )
    return exact_matches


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
    """Execute Stage-0 CDS hash + Stage-1 clustered reps + Stage-2 lossless fallback."""
    cluster_index: ClusteredSchemeIndex = ctx.cluster_index
    stage1_aligner = ctx.cluster_stage1_aligner or aligner

    # Stage 0: Pyrodigal CDS exact-hash fast path (~90-97% of cgMLST loci)
    cds_exact_matches: dict[str, AlleleMatch] = {}
    if ctx.scheme_type == "cgmlst" and len(scheme.loci) >= _CDS_PREFILTER_MIN_LOCI:
        cds_exact_matches = _resolve_cds_exact_matches(
            ctx=ctx,
            sample_path=sample.path,
            cluster_index=cluster_index,
            loci=scheme.loci,
            backend=backend,
        )

    remaining_loci = [loc for loc in scheme.loci if loc not in cds_exact_matches]
    if not remaining_loci:
        logger.info(
            "Clustered Stage 0 (CDS exact hash) resolved %d/%d loci for %s",
            len(cds_exact_matches),
            len(scheme.loci),
            sample.path.name,
        )
        return (
            cds_exact_matches,
            AlignmentResult(
                sample_id=sample.sample_id,
                matches=[],
                failed_loci=[],
                backend=backend,
                runtime_seconds=0.0,
            ),
        )

    # Stage 1: align clustered reps (subset-sliced when Stage 0 resolved >=50%)
    reps_fasta = cluster_index.index_dir / "alleles.fasta"
    use_subset_reps = (
        bool(cds_exact_matches)
        and len(remaining_loci) * 2 <= len(scheme.loci)
        and reps_fasta.is_file()
    )
    stage1_aln: AlignmentResult | None = None
    if use_subset_reps:
        offsets = _load_or_build_rep_offsets(reps_fasta)
        if offsets:
            with temp_dir("gmlst_cstage1_") as s1_tmp:
                s1_idx_dir = s1_tmp / "idx"
                s1_idx_dir.mkdir(parents=True, exist_ok=True)
                s1_fa = s1_idx_dir / "alleles.fasta"
                n_written = _write_subset_representatives(
                    reps_fasta, offsets, remaining_loci, s1_fa
                )
                if n_written > 0:
                    s1_index_path = (
                        s1_idx_dir
                        if backend == "minimap2"
                        else (s1_idx_dir / "alleles")
                    )
                    stage1_aln = stage1_aligner.align(
                        sample.path,
                        s1_index_path,
                        remaining_loci,
                        "fasta",
                    )

    if stage1_aln is None:
        stage1_index_path = (
            cluster_index.index_dir
            if backend == "minimap2"
            else (cluster_index.index_dir / "alleles")
        )
        stage1_aln = stage1_aligner.align(
            sample.path,
            stage1_index_path,
            remaining_loci,
            "fasta",
        )

    stage1_exact, stage2_loci = resolve_stage1_exact_matches(
        stage1_aln=stage1_aln,
        cluster_index=cluster_index,
        sample_path=sample.path,
        loci=remaining_loci,
        backend=backend,
        scheme_type=ctx.scheme_type,
        cgmlst_refine_missing_cap=cgmlst_refine_missing_cap,
    )
    exact_matches = {**cds_exact_matches, **stage1_exact}

    if not stage2_loci:
        logger.info(
            "Clustered Stage 0/1 resolved %d/%d exact loci (%d CDS, %d Stage 1) "
            "for %s (Stage 2 skipped)",
            len(exact_matches),
            len(scheme.loci),
            len(cds_exact_matches),
            len(stage1_exact),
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

    stage2_pairs = [
        (loc, scheme.allele_files[loc])
        for loc in stage2_loci
        if loc in scheme.allele_files
    ]
    if not stage2_pairs:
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

    # Ensure Stage-2 minimap2 emits CIGAR to avoid redundant Stage-3 BSR pass
    stage2_aligner = aligner
    if (
        backend == "minimap2"
        and ctx.scheme_type == "cgmlst"
        and not getattr(aligner, "fasta_emit_cigar", True)
        and getattr(ctx, "core", None) is not None
    ):
        stage2_aligner = ctx.core.get_aligner(
            "minimap2",
            threads=ctx.threads,
            count_same_copy=ctx.count_same_copy,
            fasta_emit_cigar=True,
            fasta_speed_profile="fast",
        )

    stage2_aln, _ = align_targeted_fastas_chunked(
        aligner=stage2_aligner,
        backend=backend,
        sample_source=sample_source,
        sample_id=sample.sample_id,
        sample_input_type="fasta",
        loci=[loc for loc, _ in stage2_pairs],
        targeted_fastas=[path for _, path in stage2_pairs],
        locus_fastas=stage2_pairs,
        temp_prefix="gmlst_cstage2_",
        write_merged_fasta_fn=write_merged_fasta_fn,
        merge_fasta_for_fasta=True,
        force_build_index=False,
    )

    logger.info(
        "Clustered Stage 0/1 resolved %d exact loci (%d CDS, %d Stage 1); "
        "Stage 2 aligned %d loci for %s",
        len(exact_matches),
        len(cds_exact_matches),
        len(stage1_exact),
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
