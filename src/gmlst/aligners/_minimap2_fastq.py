"""minimap2 FASTQ short-read alignment and consensus allele calling orchestrator.

Delegates index materialization to :mod:`gmlst.aligners._minimap2_fastq_index`
and vectorized SAM pileup / consensus reconstruction to
:mod:`gmlst.aligners._minimap2_fastq_pileup`.
"""

from __future__ import annotations

import sqlite3
import subprocess
import tempfile
import time
from pathlib import Path

from gmlst.aligners._kma_consensus import load_allele_lookup
from gmlst.aligners._minimap2_fastq_index import (
    MAX_IN_MEMORY_ALLELES_BYTES,
    SqliteLocusLookup,
    ensure_fastq_exact_hash_db,
    ensure_fastq_rep_fasta,
    load_rep_fasta_subset,
    sqlite_readonly_uri,
)
from gmlst.aligners._minimap2_fastq_pileup import (
    build_locus_matches,
    stream_minimap2_pileup,
)
from gmlst.aligners.base import (
    AlignmentResult,
    AlleleMatch,
    build_alignment_result,
)
from gmlst.readers.sample import SampleInput


def _seq_diverges(seq_a: str, seq_b: str, min_diff_frac: float = 0.03) -> bool:
    if len(seq_a) != len(seq_b):
        return True
    if not seq_a:
        return False
    diffs = sum(a != b for a, b in zip(seq_a, seq_b, strict=True))
    return (diffs / len(seq_a)) >= min_diff_frac


def align_fastq_minimap2(
    sample: Path | tuple[Path, Path],
    index_path: Path,
    loci: list[str],
    *,
    threads: int = 1,
    minimap2_bin: str = "minimap2",
) -> AlignmentResult:
    """Align single-end or paired-end FASTQ reads with minimap2 and call alleles.

    Pass 1 maps reads against one modal representative per locus (avoiding
    inter-allele read splitting).  When any locus fails to obtain an exact
    match and its closest known allele diverges from the Pass-1 representative
    (e.g. a secondary phylogenetic lineage such as *L. monocytogenes* ``dat``),
    a targeted Pass 2 re-aligns only those loci against their closest allele.
    """
    sample_path = sample[0] if isinstance(sample, tuple) else sample
    sample_id = SampleInput.from_path(sample_path).sample_id
    if not loci:
        return build_alignment_result(
            sample_id=sample_id,
            backend="minimap2",
            matches=[],
            fragments=[],
            loci=[],
            runtime_seconds=0.0,
        )
    t0 = time.perf_counter()

    alleles_fasta = index_path / "alleles.fasta"
    db_path = index_path / "fastq_exact_hashes.sqlite"
    has_alleles_fasta = alleles_fasta.is_file()
    use_sqlite = db_path.is_file() or (
        has_alleles_fasta and alleles_fasta.stat().st_size > MAX_IN_MEMORY_ALLELES_BYTES
    )

    if use_sqlite:
        rep_fasta = index_path / "fastq_reps.fasta"
        if has_alleles_fasta:
            rep_fasta, rep_seqs, rep_ids = ensure_fastq_rep_fasta(
                alleles_fasta, loci, index_dir=index_path
            )
            db_path = ensure_fastq_exact_hash_db(alleles_fasta, index_dir=index_path)
        else:
            if not rep_fasta.is_file():
                raise FileNotFoundError(
                    f"Prebuilt FASTQ index in '{index_path}' is missing "
                    f"'{rep_fasta.name}' and source '{alleles_fasta.name}'"
                )
            rep_seqs, rep_ids = load_rep_fasta_subset(rep_fasta, loci)

        counts, ins_counts = stream_minimap2_pileup(
            sample=sample,
            rep_fasta=rep_fasta,
            rep_seqs=rep_seqs,
            threads=threads,
            minimap2_bin=minimap2_bin,
            popen_fn=subprocess.Popen,
        )
        conn = sqlite3.connect(sqlite_readonly_uri(db_path), uri=True)
        try:
            conn.execute("PRAGMA query_only = ON")
            conn.execute("PRAGMA mmap_size = 67108864")
            matches: list[AlleleMatch] = []
            for locus in loci:
                loc_cnt = counts.pop(locus, None)
                if loc_cnt is None:
                    continue
                loc_ins = ins_counts.pop(locus, None) or {}
                rep_aid = rep_ids.get(locus, "1")
                loc_matches = build_locus_matches(
                    locus=locus,
                    loc_counts=loc_cnt,
                    loc_ins=loc_ins,
                    seq_to_id=SqliteLocusLookup(conn, locus),
                    id_to_seq={rep_aid: rep_seqs[locus]},
                )
                matches.extend(loc_matches)
        finally:
            conn.close()
        counts.clear()
        ins_counts.clear()

        return build_alignment_result(
            sample_id=sample_id,
            backend="minimap2",
            matches=matches,
            fragments=[],
            loci=loci,
            runtime_seconds=time.perf_counter() - t0,
        )

    rep_fasta, rep_seqs, _rep_ids = ensure_fastq_rep_fasta(
        alleles_fasta, loci, index_dir=index_path
    )
    seq_to_id, id_to_seq = load_allele_lookup(alleles_fasta)

    counts, ins_counts = stream_minimap2_pileup(
        sample=sample,
        rep_fasta=rep_fasta,
        rep_seqs=rep_seqs,
        threads=threads,
        minimap2_bin=minimap2_bin,
        popen_fn=subprocess.Popen,
    )

    matches_by_locus: dict[str, list[AlleleMatch]] = {}
    retry_reps: dict[str, str] = {}
    for locus in loci:
        loc_cnt = counts.pop(locus, None)
        if loc_cnt is None:
            continue
        loc_ins = ins_counts.pop(locus, None) or {}
        loc_matches = build_locus_matches(
            locus=locus,
            loc_counts=loc_cnt,
            loc_ins=loc_ins,
            seq_to_id=seq_to_id.get(locus, {}),
            id_to_seq=id_to_seq.get(locus, {}),
        )
        matches_by_locus[locus] = loc_matches
        if loc_matches and not any(
            m.identity == 100.0 and m.coverage >= 1.0 for m in loc_matches
        ):
            best_m = max(loc_matches, key=lambda m: (m.identity, m.coverage))
            cand_seq = id_to_seq.get(locus, {}).get(best_m.allele_id, "")
            if cand_seq and _seq_diverges(cand_seq, rep_seqs[locus]):
                retry_reps[locus] = cand_seq

    # Release Pass-1 pileup buffers before starting any Pass-2 re-alignment.
    counts.clear()
    ins_counts.clear()
    del counts, ins_counts

    if retry_reps:
        with tempfile.TemporaryDirectory(prefix="gmlst_mm2_fq_p2_") as tmp_dir:
            p2_fa = Path(tmp_dir) / "retry_reps.fasta"
            with p2_fa.open("w", encoding="utf-8") as fh:
                for locus, seq in retry_reps.items():
                    fh.write(f">{locus}\n{seq}\n")
            p2_counts, p2_ins = stream_minimap2_pileup(
                sample=sample,
                rep_fasta=p2_fa,
                rep_seqs=retry_reps,
                threads=threads,
                minimap2_bin=minimap2_bin,
                popen_fn=subprocess.Popen,
            )
        for locus in retry_reps:
            loc_cnt = p2_counts.pop(locus, None)
            if loc_cnt is None:
                continue
            p2_matches = build_locus_matches(
                locus=locus,
                loc_counts=loc_cnt,
                loc_ins=p2_ins.pop(locus, None) or {},
                seq_to_id=seq_to_id.get(locus, {}),
                id_to_seq=id_to_seq.get(locus, {}),
            )
            if p2_matches:
                old_matches = matches_by_locus.get(locus, [])
                old_rank = max(
                    ((m.identity, m.coverage, m.depth or 0.0) for m in old_matches),
                    default=(0.0, 0.0, 0.0),
                )
                new_rank = max(
                    (m.identity, m.coverage, m.depth or 0.0) for m in p2_matches
                )
                if new_rank > old_rank:
                    matches_by_locus[locus] = p2_matches

    matches = [m for locus in loci for m in matches_by_locus.get(locus, [])]
    return build_alignment_result(
        sample_id=sample_id,
        backend="minimap2",
        matches=matches,
        fragments=[],
        loci=loci,
        runtime_seconds=time.perf_counter() - t0,
    )


__all__ = [
    "align_fastq_minimap2",
    "ensure_fastq_exact_hash_db",
    "ensure_fastq_rep_fasta",
]
