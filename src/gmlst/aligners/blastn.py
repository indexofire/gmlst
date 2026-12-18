"""BLASTN alignment backend powered by gseek.

Aligns merged allele sequences against an assembled genome via gseek's
direct subject-mode BLAST adapter and parses hits with the single-pass
:func:`gmlst._gseek_parsers.parse_blast_tsv_fast` parser.
"""

from __future__ import annotations

import logging
import time
from pathlib import Path
from typing import Any, Literal

from gseek.adapter import AlignRequest
from gseek.index import IndexPolicy

from gmlst._gseek_adapters import fast_blast_adapter, run_adapter_plan, tool_resolver
from gmlst._gseek_parsers import parse_blast_tsv_fast
from gmlst.aligners.base import AlignmentResult, build_alignment_result
from gmlst.fasta_io import merge_fasta_files
from gmlst.readers.sample import SampleInput
from gmlst.utils import require_tool, run_cmd

logger = logging.getLogger(__name__)

_MIN_BLAST_IDENTITY = 80.0
_FASTA_PATH_SUFFIXES = frozenset({".fasta", ".fa", ".fna", ".tfa", ".gz"})
_BLAST_PARAMS: dict[str, Any] = {
    "task": "megablast",
    "evalue": 10.0,
    "dust": False,
    "min_identity": _MIN_BLAST_IDENTITY,
    "sseq": True,
}

# Re-exported for parser unit & golden tests.
_parse_blast_output = parse_blast_tsv_fast


def _extract_sample_id(sample: Path) -> str:
    """Derive sample ID without truncating multi-dot names."""
    try:
        return SampleInput.from_path(sample).sample_id
    except ValueError:
        p = sample
        if p.suffix.lower() in {".gz", ".bz2", ".xz"}:
            p = p.with_suffix("")
        return p.stem if p.suffix else p.name


def _resolve_alleles_fasta(index_path: Path) -> Path:
    """Resolve an allele FASTA path from a directory, file, or BLAST DB prefix."""
    if index_path.is_dir():
        return index_path / "alleles.fasta"
    if index_path.is_file() or index_path.suffix.lower() in _FASTA_PATH_SUFFIXES:
        return index_path
    return index_path.parent / "alleles.fasta"


class BlastnAligner:
    """MLST/cgMLST aligner using NCBI BLAST+ (``blastn``) via gseek."""

    def __init__(self, threads: int = 1, **kwargs: Any) -> None:
        self.threads = threads
        self.count_same_copy = bool(kwargs.get("count_same_copy", False))

    @property
    def name(self) -> str:
        return "blastn"

    @property
    def supports_fastq(self) -> bool:
        return False

    def check_dependencies(self) -> None:
        require_tool("blastn")
        require_tool("makeblastdb")

    def index(self, allele_fastas: list[Path], index_dir: Path) -> Path:
        """Merge allele FASTAs and build a BLAST nucleotide database."""
        require_tool("makeblastdb")
        index_dir.mkdir(parents=True, exist_ok=True)
        merged = merge_fasta_files(allele_fastas, index_dir / "alleles.fasta")
        db_prefix = index_dir / "alleles"

        nhr = db_prefix.with_suffix(".nhr")
        if not nhr.exists() or nhr.stat().st_mtime < merged.stat().st_mtime:
            logger.info("Building BLAST database at %s …", db_prefix)
            run_cmd(
                [
                    "makeblastdb",
                    "-in",
                    str(merged),
                    "-dbtype",
                    "nucl",
                    "-out",
                    str(db_prefix),
                    "-title",
                    "gmlst_alleles",
                ]
            )
        return db_prefix

    def align(
        self,
        sample: Path | tuple[Path, Path],
        index_path: Path,
        loci: list[str],
        input_type: Literal["fasta", "fastq"],
    ) -> AlignmentResult:
        """Run BLASTN: allele sequences -> assembled genome."""
        if isinstance(sample, tuple):
            raise ValueError("BlastnAligner does not support paired input")
        if input_type != "fasta":
            raise ValueError(
                "BlastnAligner does not support FASTQ input. Use kma backend."
            )

        sample_id = _extract_sample_id(sample)
        if not loci:
            return build_alignment_result(
                sample_id=sample_id,
                backend=self.name,
                matches=[],
                fragments=[],
                loci=[],
                runtime_seconds=0.0,
            )

        alleles_fasta = _resolve_alleles_fasta(index_path)
        started = time.perf_counter()

        request = AlignRequest(
            query=(alleles_fasta,),
            target=(sample,),
            params=dict(_BLAST_PARAMS),
            threads=self.threads,
            index_policy=IndexPolicy.NONE,
        )
        with run_adapter_plan(
            fast_blast_adapter(), request, tool_resolver()
        ) as tsv_path:
            best, capped = parse_blast_tsv_fast(
                tsv_path, loci, count_same_copy=self.count_same_copy
            )

        return build_alignment_result(
            sample_id=sample_id,
            backend=self.name,
            matches=best,
            fragments=capped,
            loci=loci,
            runtime_seconds=time.perf_counter() - started,
        )
