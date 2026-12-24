"""minimap2 FASTQ short-read alignment and consensus allele calling orchestrator.

Delegates shared pileup consensus calling to :mod:`gmlst.aligners._fastq_pileup`
and index materialization to :mod:`gmlst.aligners._minimap2_fastq_index`, with
vectorized SAM pileup reconstruction in
:mod:`gmlst.aligners._minimap2_fastq_pileup`.
"""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Any

from gmlst.aligners._fastq_pileup import align_fastq_pileup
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
from gmlst.aligners.base import AlignmentResult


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

    def _stream(rep_fasta: Path, rep_seqs: dict[str, str]) -> Any:
        return stream_minimap2_pileup(
            sample=sample,
            rep_fasta=rep_fasta,
            rep_seqs=rep_seqs,
            threads=threads,
            minimap2_bin=minimap2_bin,
            popen_fn=subprocess.Popen,
        )

    return align_fastq_pileup(
        sample=sample,
        index_path=index_path,
        loci=loci,
        backend="minimap2",
        stream_pileup_fn=_stream,
    )


__all__ = [
    "MAX_IN_MEMORY_ALLELES_BYTES",
    "SqliteLocusLookup",
    "align_fastq_minimap2",
    "build_locus_matches",
    "ensure_fastq_exact_hash_db",
    "ensure_fastq_rep_fasta",
    "load_rep_fasta_subset",
    "sqlite_readonly_uri",
]
