"""MUMmer4 / nucmer alignment backend powered by gseek."""

from __future__ import annotations

import logging
import time
from pathlib import Path
from typing import Literal

import gseek

from gmlst._gseek_adapters import (
    disabled_index_store,
    shared_executor,
    tool_resolver,
)
from gmlst._gseek_parsers import split_cached
from gmlst.aligners.base import AlignmentResult, AlleleMatch
from gmlst.fasta_io import merge_fasta_files
from gmlst.utils import require_tool

logger = logging.getLogger(__name__)

_NUCMER_PARAMS = {"maxmatch": True, "min_cluster": 20, "min_match": 20}


class NucmerAligner:
    """MLST/cgMLST aligner using MUMmer4 ``nucmer`` via gseek."""

    def __init__(self, threads: int = 1, **kwargs) -> None:
        self.threads = threads

    @property
    def name(self) -> str:
        return "nucmer"

    @property
    def supports_fastq(self) -> bool:
        return False

    def check_dependencies(self) -> None:
        require_tool("nucmer")
        require_tool("show-coords")

    def index(self, allele_fastas: list[Path], index_dir: Path) -> Path:
        """Merge allele FASTAs into one file and return the merged FASTA path."""
        index_dir.mkdir(parents=True, exist_ok=True)
        merged = index_dir / "alleles.fasta"
        if not merged.exists():
            merge_fasta_files(allele_fastas, merged)
        return merged

    def align(
        self,
        sample: Path | tuple[Path, Path],
        index_path: Path,
        loci: list[str],
        input_type: Literal["fasta", "fastq"],
    ) -> AlignmentResult:
        """Align an assembly against the merged allele FASTA via gseek MUMmer."""
        if isinstance(sample, tuple):
            raise ValueError("NucmerAligner does not support paired input")
        if input_type != "fasta":
            raise ValueError(
                "NucmerAligner does not support FASTQ input. Use kma backend."
            )

        started = time.perf_counter()
        records = gseek.iter_align(
            backend="mummer",
            query=index_path,
            target=sample,
            params=_NUCMER_PARAMS,
            index="none",
            resolver=tool_resolver(),
            executor=shared_executor(),
            store=disabled_index_store(),
            prepare_refs=False,
            threads=self.threads,
        )

        loci_set = set(loci)
        best: dict[tuple[str, str], AlleleMatch] = {}
        for record in records:
            locus, allele_id = split_cached(record.query_id)
            if locus not in loci_set:
                continue
            coverage = record.query_coverage or 0.0
            identity = record.identity or 0.0
            key = (locus, allele_id)
            existing = best.get(key)
            if (
                existing is None
                or identity > existing.identity
                or (identity == existing.identity and coverage > existing.coverage)
            ):
                best[key] = AlleleMatch(
                    locus=locus,
                    allele_id=allele_id,
                    identity=identity,
                    coverage=coverage,
                    alignment_length=record.aligned_length or 0,
                    score=identity * coverage / 100.0,
                )

        matches = list(best.values())
        called = {match.locus for match in matches}
        return AlignmentResult(
            sample_id=sample.stem.split(".")[0],
            matches=matches,
            failed_loci=[locus for locus in loci if locus not in called],
            backend=self.name,
            runtime_seconds=time.perf_counter() - started,
        )
