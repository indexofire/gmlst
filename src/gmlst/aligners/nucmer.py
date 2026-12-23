"""MUMmer4 / nucmer alignment backend powered by gseek."""

from __future__ import annotations

import dataclasses
import logging
import time
from pathlib import Path
from typing import Any, Literal

import gseek

from gmlst._gseek_adapters import (
    disabled_index_store,
    fast_mummer_adapter,
    shared_executor,
    tool_resolver,
)
from gmlst._gseek_parsers import (
    extract_contig_match_sequence,
    split_cached,
)
from gmlst.aligners._nucmer_fast import align_nucmer_two_stage
from gmlst.aligners.base import (
    AlignmentResult,
    AlleleMatch,
    build_alignment_result,
    cap_fragments,
    select_best_matches,
)
from gmlst.fasta_io import iter_fasta_records, merge_fasta_files
from gmlst.readers.sample import SampleInput
from gmlst.utils import require_tool

logger = logging.getLogger(__name__)

_NUCMER_PARAMS = {"maxmatch": True, "min_cluster": 20, "min_match": 20}
_FASTA_PATH_SUFFIXES = frozenset({".fasta", ".fa", ".fna", ".tfa", ".gz"})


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
    """Resolve an allele FASTA path from a directory, file, or prefix path."""
    if index_path.is_dir():
        return index_path / "alleles.fasta"
    if index_path.is_file() or index_path.suffix.lower() in _FASTA_PATH_SUFFIXES:
        return index_path
    return index_path.parent / "alleles.fasta"


class NucmerAligner:
    """MLST/cgMLST aligner using MUMmer4 ``nucmer`` via gseek."""

    def __init__(self, threads: int = 1, **kwargs: Any) -> None:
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
        return merge_fasta_files(allele_fastas, merged)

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
        two_stage = (
            align_nucmer_two_stage(
                sample=sample,
                alleles_fasta=alleles_fasta,
                loci=loci,
                threads=self.threads,
                params=_NUCMER_PARAMS,
                iter_align_fn=gseek.iter_align,
            )
            if sample.is_file() and alleles_fasta.is_file()
            else None
        )

        contigs: dict[str, str] | None = None
        if two_stage is not None:
            frags, contigs = two_stage
        else:
            records = gseek.iter_align(
                adapter=fast_mummer_adapter(),
                query=alleles_fasta,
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
            frags = []
            for record in records:
                locus, allele_id = split_cached(record.query_id)
                if locus not in loci_set:
                    continue
                coverage = record.query_coverage or 0.0
                identity = record.identity or 0.0
                tstart = record.target_start
                tend = record.target_end
                if tstart is not None and tend is not None and tstart > tend:
                    tstart, tend = tend, tstart
                qstart = record.query_start
                qend = record.query_end
                if qstart is not None and qend is not None and qstart > qend:
                    qstart, qend = qend, qstart
                strand = (
                    record.strand.value
                    if hasattr(record.strand, "value")
                    else str(record.strand)
                )
                frags.append(
                    AlleleMatch(
                        locus=locus,
                        allele_id=allele_id,
                        identity=identity,
                        coverage=coverage,
                        strand=strand,
                        alignment_length=record.aligned_length or 0,
                        score=identity * coverage,
                        query_contig=record.target_id,
                        query_contig_length=record.target_length,
                        query_start=tstart,
                        query_end=tend,
                        allele_length=record.query_length,
                        allele_start=qstart,
                        allele_end=qend,
                    )
                )

        raw_matches = select_best_matches(frags)
        raw_capped = cap_fragments(frags)
        if (raw_matches or raw_capped) and sample.is_file():
            if contigs is None:
                contigs = dict(iter_fasta_records(sample))
            matches = [
                m
                if m.sequence is not None
                else dataclasses.replace(
                    m,
                    sequence=extract_contig_match_sequence(
                        contigs, m, extend_clips=True
                    ),
                )
                for m in raw_matches
            ]
            capped = [
                frag
                if frag.sequence is not None
                else dataclasses.replace(
                    frag,
                    sequence=extract_contig_match_sequence(
                        contigs, frag, extend_clips=False
                    ),
                )
                for frag in raw_capped
            ]
        else:
            matches = raw_matches
            capped = raw_capped

        return build_alignment_result(
            sample_id=sample_id,
            backend=self.name,
            matches=matches,
            fragments=capped,
            loci=loci,
            runtime_seconds=time.perf_counter() - started,
        )
