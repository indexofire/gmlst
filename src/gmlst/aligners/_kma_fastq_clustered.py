"""Clustered representative + exact-hash KMA FASTQ typing for cgMLST/wgMLST.

Classical MLST schemes continue to use native full KMA indexes, while large
cgMLST/wgMLST schemes (e.g. EnteroBase ``senterica_2``, 13 GB / 10.5M alleles)
would exceed host RAM under ``kma index``.  This module:

1. Persists a compact modal-length representative KMA database (1 template per
   locus, ~3 MB FASTA / ~38 MB KMA DB for ``senterica_2``).
2. Runs Pass-1 KMA against the modal DB and resolves exact alleles in O(1) via
   the shared :class:`~gmlst.core.cluster_index.ClusteredSchemeIndex`
   ``xxh3_128`` hash table (plus ``.frag.gz`` 31-mer verification for hits with
   lowercase boundary bases).
3. Runs targeted Pass-2 KMA on only the remaining unresolved/missing loci using
   byte-sliced 95%-clustered representatives from ``clustered/alleles.fasta``,
   recovering length-variant and divergent-lineage exact alleles in low RAM.
"""

from __future__ import annotations

import dataclasses
import json
import logging
import os
import tempfile
import threading
import time
from collections import Counter
from pathlib import Path
from typing import Any

import xxhash
from gseek.adapter import AlignRequest
from gseek.index import IndexPolicy
from gseek.types import InputKind

from gmlst._gseek_adapters import fast_kma_adapter, run_adapter_plan, tool_resolver
from gmlst._gseek_parsers import parse_kma_res_fast
from gmlst.aligners._kma_consensus import (
    _END_KMER_LEN,
    _count_frag_kmers_streaming,
    _filter_low_ratio_secondary_hits,
    _kmer_windows_for_positions,
    _lookup_fsa_for_match,
    _merge_duplicate_matches,
    _read_fsa_sequences,
    _revcomp,
)
from gmlst.aligners._minimap2_fastq_index import (
    _MAX_CACHED_LENGTHS_PER_LOCUS,
    _compute_source_stamp,
    _is_artifact_stale,
    _resolve_sources,
)
from gmlst.aligners.base import AlignmentResult, AlleleMatch, build_alignment_result
from gmlst.core.cluster_index import ClusteredSchemeIndex, extract_allele_id
from gmlst.core.cluster_stage1 import (
    load_or_build_rep_offsets,
    write_subset_representatives,
)
from gmlst.fasta_io import iter_fasta_records
from gmlst.readers.sample import SampleInput
from gmlst.utils import temp_dir

logger = logging.getLogger(__name__)

_INDEX_LOCK = threading.Lock()
_MODAL_META_FILENAME = ".kma_cgmlst.meta.json"
_MODAL_FASTA_FILENAME = "modal_reps.fasta"
_KMA_DB_FILES = (
    "kma_db.name",
    "kma_db.length.b",
    "kma_db.seq.b",
    "kma_db.comp.b",
)
_MAX_ZERO_HIT_PASS2_LOCI = 150
_PASS2_MAX_FASTA_BYTES = 48 * 1024 * 1024  # 48 MiB -> <300 MiB KMA RAM


def _format_safe_id(allele_id: str) -> str:
    if "_" in allele_id or "-" in allele_id:
        return allele_id.replace("_", ".").replace("-", ".")
    return allele_id


def _has_complete_db(index_dir: Path) -> bool:
    return all(
        (index_dir / name).is_file() and (index_dir / name).stat().st_size > 0
        for name in _KMA_DB_FILES
    )


def _read_modal_meta(index_dir: Path) -> dict[str, int | str] | None:
    meta_path = index_dir / _MODAL_META_FILENAME
    if not meta_path.is_file():
        return None
    try:
        raw = json.loads(meta_path.read_text(encoding="utf-8"))
        if not isinstance(raw, dict):
            return None
        return {
            "source_hash": str(raw["source_hash"]),
            "inode_hash": str(raw["inode_hash"]),
            "count": int(raw["count"]),
            "total_size": int(raw["total_size"]),
            "latest_mtime_ns": int(raw["latest_mtime_ns"]),
        }
    except (OSError, ValueError, TypeError, KeyError):
        return None


def _write_modal_meta(index_dir: Path, stamp: dict[str, int | str]) -> None:
    meta_path = index_dir / _MODAL_META_FILENAME
    fd, tmp_name = tempfile.mkstemp(
        prefix=".kma_cgmlst_meta_", suffix=".json", dir=index_dir
    )
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(stamp, fh, sort_keys=True)
        os.replace(tmp_path, meta_path)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise


def _write_modal_reps_fasta(
    allele_files: dict[str, Path],
    out_path: Path,
) -> int:
    """Write one modal-length representative per locus in O(num_loci) memory."""
    fd, tmp_name = tempfile.mkstemp(
        prefix=".modal_reps_", suffix=".fasta", dir=out_path.parent
    )
    tmp_path = Path(tmp_name)
    written = 0
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            for locus in sorted(allele_files):
                src = allele_files[locus]
                if not src.is_file():
                    continue
                len_counts: Counter[int] = Counter()
                first_by_len: dict[int, tuple[str, str]] = {}
                for header, seq in iter_fasta_records(src):
                    if not seq:
                        continue
                    aid = extract_allele_id(header, locus)
                    seq_len = len(seq)
                    len_counts[seq_len] += 1
                    if (
                        seq_len not in first_by_len
                        and len(first_by_len) < _MAX_CACHED_LENGTHS_PER_LOCUS
                    ):
                        first_by_len[seq_len] = (aid, seq)
                if not len_counts:
                    continue
                modal_len = len_counts.most_common(1)[0][0]
                chosen = first_by_len.get(modal_len)
                if chosen is None:
                    for header, seq in iter_fasta_records(src):
                        if len(seq) == modal_len:
                            chosen = (extract_allele_id(header, locus), seq)
                            break
                if chosen is None:
                    continue
                aid, seq = chosen
                fh.write(f">{locus}_{_format_safe_id(aid)}\n{seq}\n")
                written += 1
        os.replace(tmp_path, out_path)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise
    return written


def ensure_kma_cgmlst_fastq_index(
    *,
    allele_files: dict[str, Path],
    index_dir: Path,
    aligner: Any,
    force_reindex: bool = False,
) -> Path:
    """Build or reuse the compact modal-representative KMA DB for cgMLST FASTQ."""
    sources = _resolve_sources(list(allele_files.values()))
    index_dir.mkdir(parents=True, exist_ok=True)
    modal_fasta = index_dir / _MODAL_FASTA_FILENAME
    current_stamp = _compute_source_stamp(sources)

    with _INDEX_LOCK:
        recorded = _read_modal_meta(index_dir)
        stale = (
            force_reindex
            or _is_artifact_stale(modal_fasta, recorded, current_stamp)
            or not _has_complete_db(index_dir)
        )
        if not stale:
            return index_dir

        for name in (*_KMA_DB_FILES, _MODAL_META_FILENAME):
            (index_dir / name).unlink(missing_ok=True)
        _write_modal_reps_fasta(allele_files, modal_fasta)
        aligner.index([modal_fasta], index_dir)
        _write_modal_meta(index_dir, current_stamp)
    return index_dir


def _resolve_pass_hits(
    *,
    matches: list[AlleleMatch],
    res_path: Path,
    cluster_index: ClusteredSchemeIndex,
    allow_frag_rescue: bool = True,
) -> tuple[dict[str, AlleleMatch], dict[str, AlleleMatch]]:
    """Hash ``.fsa`` consensus against *cluster_index* and verify lowercase bases."""
    if not matches:
        return {}, {}

    needed_headers = {
        f"{m.locus}{sep}{m.allele_id}" for m in matches for sep in ("_", "-")
    }
    fsa_seqs = _read_fsa_sequences(
        res_path.with_suffix(".fsa"), needed_headers=needed_headers
    )
    exact_by_locus: dict[str, AlleleMatch] = {}
    fallback_by_locus: dict[str, AlleleMatch] = {}
    lower_candidates: list[tuple[AlleleMatch, str, str, list[int]]] = []

    for hit in matches:
        raw_fsa = _lookup_fsa_for_match(fsa_seqs, hit.locus, hit.allele_id)
        seq_upper = raw_fsa.upper() if raw_fsa else None
        hit_with_seq = (
            dataclasses.replace(hit, sequence=seq_upper) if seq_upper else hit
        )
        prev = fallback_by_locus.get(hit.locus)
        if prev is None or (hit.identity * hit.coverage, hit.depth or 0.0) > (
            prev.identity * prev.coverage,
            prev.depth or 0.0,
        ):
            fallback_by_locus[hit.locus] = hit_with_seq

        if not raw_fsa or not seq_upper:
            continue
        locus_table = cluster_index.locus_hashes.get(hit.locus)
        if not locus_table:
            continue
        hit_ids = locus_table.get(xxhash.xxh3_128_digest(seq_upper.encode("ascii")))
        if not hit_ids:
            continue

        if raw_fsa.isupper():
            exact_hit = dataclasses.replace(
                hit,
                allele_id=hit_ids[0],
                identity=100.0,
                coverage=1.0,
                alignment_length=len(seq_upper),
                sequence=seq_upper,
            )
            cur = exact_by_locus.get(hit.locus)
            if cur is None or (exact_hit.depth or 0.0) > (cur.depth or 0.0):
                exact_by_locus[hit.locus] = exact_hit
        else:
            lower_pos = [i for i, ch in enumerate(raw_fsa) if ch.islower()]
            lower_candidates.append((hit, hit_ids[0], seq_upper, lower_pos))

    # Verify lowercase positions on exact-hash consensus candidates via .frag.gz
    # (Pass 1 only: single modal template avoids inter-template read splitting).
    frag_path = res_path.with_suffix(".frag.gz")
    pending = (
        [item for item in lower_candidates if item[0].locus not in exact_by_locus]
        if allow_frag_rescue
        else []
    )
    if pending and frag_path.is_file():
        locus_kmer_pairs: dict[str, list[tuple[bytes, bytes]]] = {}
        checked: list[tuple[AlleleMatch, str, str, list[int]]] = []
        for hit, aid, seq_upper, lower_pos in pending:
            k = min(_END_KMER_LEN, len(seq_upper))
            starts = _kmer_windows_for_positions(len(seq_upper), lower_pos)
            pairs = locus_kmer_pairs.setdefault(hit.locus, [])
            win_ids: list[int] = []
            for start in starts:
                km = seq_upper[start : start + k]
                pair = (km.encode("ascii"), _revcomp(km).encode("ascii"))
                win_ids.append(len(pairs))
                pairs.append(pair)
            checked.append((hit, aid, seq_upper, win_ids))

        counts = _count_frag_kmers_streaming(frag_path, locus_kmer_pairs)
        for hit, aid, seq_upper, win_ids in checked:
            if hit.locus in exact_by_locus:
                continue
            loc_counts = counts.get(hit.locus)
            if not loc_counts:
                continue
            min_cov = min(loc_counts[idx] for idx in win_ids)
            min_support = 3 if (hit.depth is not None and hit.depth < 15.0) else 5
            if min_cov >= min_support:
                exact_by_locus[hit.locus] = dataclasses.replace(
                    hit,
                    allele_id=aid,
                    identity=100.0,
                    coverage=1.0,
                    alignment_length=len(seq_upper),
                    sequence=seq_upper,
                )

    return exact_by_locus, fallback_by_locus


def _run_kma_against_db(
    *,
    sample: Path | tuple[Path, Path],
    alleles_fasta: Path,
    db_prefix: Path,
    loci: list[str],
    threads: int,
    cluster_index: ClusteredSchemeIndex,
    allow_frag_rescue: bool = True,
) -> tuple[dict[str, AlleleMatch], dict[str, AlleleMatch]]:
    query_paths = sample if isinstance(sample, tuple) else (sample,)
    request = AlignRequest(
        query=query_paths,
        target=(alleles_fasta,),
        query_kind=InputKind.FASTQ,
        paired=isinstance(sample, tuple),
        params={"external_db": str(db_prefix)},
        threads=threads,
        index_policy=IndexPolicy.NONE,
    )
    with run_adapter_plan(fast_kma_adapter(), request, tool_resolver()) as res_path:
        raw_matches = parse_kma_res_fast(res_path, loci, "fastq")
        raw_matches = _filter_low_ratio_secondary_hits(
            _merge_duplicate_matches(raw_matches)
        )
        return _resolve_pass_hits(
            matches=raw_matches,
            res_path=res_path,
            cluster_index=cluster_index,
            allow_frag_rescue=allow_frag_rescue,
        )


def align_fastq_kma_clustered(
    *,
    sample: Path | tuple[Path, Path],
    index_dir: Path,
    cluster_index: ClusteredSchemeIndex,
    loci: list[str],
    aligner: Any,
    threads: int = 1,
) -> AlignmentResult:
    """Run 2-pass clustered KMA FASTQ typing against modal + clustered reps."""
    sample_path = sample[0] if isinstance(sample, tuple) else sample
    sample_id = SampleInput.from_path(sample_path).sample_id
    if not loci:
        return build_alignment_result(
            sample_id=sample_id,
            backend="kma",
            matches=[],
            fragments=[],
            loci=[],
            runtime_seconds=0.0,
        )

    started = time.perf_counter()
    modal_fasta = index_dir / _MODAL_FASTA_FILENAME
    alleles_ref = (
        modal_fasta if modal_fasta.is_file() else (index_dir / "alleles.fasta")
    )
    exact_by_locus, fallback_by_locus = _run_kma_against_db(
        sample=sample,
        alleles_fasta=alleles_ref,
        db_prefix=index_dir / "kma_db",
        loci=loci,
        threads=threads,
        cluster_index=cluster_index,
    )

    unresolved_hit = [
        loc for loc in loci if loc not in exact_by_locus and loc in fallback_by_locus
    ]
    zero_hit = [
        loc
        for loc in loci
        if loc not in exact_by_locus and loc not in fallback_by_locus
    ]
    pass2_loci = list(unresolved_hit)
    if len(zero_hit) <= _MAX_ZERO_HIT_PASS2_LOCI:
        pass2_loci.extend(zero_hit)

    reps_fasta = cluster_index.index_dir / "alleles.fasta"
    if pass2_loci and reps_fasta.is_file():
        offsets = load_or_build_rep_offsets(
            reps_fasta, known_loci=cluster_index.locus_lengths
        )
        if offsets:
            with temp_dir("gmlst_kma_fq_p2_") as p2_tmp:
                p2_idx_dir = p2_tmp / "idx"
                p2_idx_dir.mkdir(parents=True, exist_ok=True)
                p2_fa = p2_tmp / "p2_reps.fasta"
                n_written = write_subset_representatives(
                    reps_fasta, offsets, pass2_loci, p2_fa
                )
                if n_written > 0 and p2_fa.stat().st_size <= _PASS2_MAX_FASTA_BYTES:
                    aligner.index([p2_fa], p2_idx_dir)
                    p2_exact, p2_fallback = _run_kma_against_db(
                        sample=sample,
                        alleles_fasta=p2_idx_dir / "alleles.fasta",
                        db_prefix=p2_idx_dir / "kma_db",
                        loci=pass2_loci,
                        threads=threads,
                        cluster_index=cluster_index,
                        allow_frag_rescue=False,
                    )
                    exact_by_locus.update(p2_exact)
                    for loc, hit in p2_fallback.items():
                        if loc in exact_by_locus:
                            continue
                        prev = fallback_by_locus.get(loc)
                        if prev is None or (
                            hit.identity * hit.coverage,
                            hit.depth or 0.0,
                        ) > (prev.identity * prev.coverage, prev.depth or 0.0):
                            fallback_by_locus[loc] = hit

    final_matches: list[AlleleMatch] = []
    for loc in loci:
        hit = exact_by_locus.get(loc) or fallback_by_locus.get(loc)
        if hit is not None:
            final_matches.append(hit)

    elapsed = time.perf_counter() - started
    logger.info(
        "Clustered KMA FASTQ resolved %d/%d exact loci (%d Pass-2 loci) "
        "in %.2fs for %s",
        len(exact_by_locus),
        len(loci),
        len(pass2_loci),
        elapsed,
        sample_path.name,
    )
    return build_alignment_result(
        sample_id=sample_id,
        backend="kma",
        matches=final_matches,
        fragments=[],
        loci=loci,
        runtime_seconds=elapsed,
    )
