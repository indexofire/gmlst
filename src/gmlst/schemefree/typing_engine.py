"""Scheme-free typing engine.

This module provides the main typing engine for scheme-free MLST analysis,
tying together gene prediction, clustering, and hashing to generate profiles.
"""

from __future__ import annotations

import time
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

from gmlst.core.gene_predictor import ProdigalPredictor, train_pyrodigal_bytes
from gmlst.readers.sample import SampleInput
from gmlst.schemefree._prediction_pool import (
    SampleGenesOutcome,
    SampleProcessingError,
    is_default_predictor,
    parse_sample_inputs,
    predictor_worker_kwargs,
    prepare_sample_genes,
    prepare_shared_training,
    run_sample_predictions,
)
from gmlst.schemefree._scheme_anchor import (
    SCHEME_ANCHOR_SAMPLE_ID,
    cluster_with_scheme_anchors,
    compute_sequence_hash,
    filter_loci_by_min_presence,
    group_genes_by_sample_locus,
    max_locus_number,
)
from gmlst.schemefree._scheme_anchor import (
    locus_sort_key as _locus_sort_key,
)
from gmlst.schemefree._scheme_state import (
    SampleProfile,
    build_run_stats,
    config_to_scheme_dict,
    load_scheme_state,
)
from gmlst.schemefree.assembly_engine import MegahitAssembler
from gmlst.schemefree.cluster_engine import MMseqsClusterEngine
from gmlst.schemefree.config import SchemaFreeConfig
from gmlst.schemefree.hasher import (
    HashStrategy,
    HashStrategyManager,
    SafeHashStrategy,
)
from gmlst.schemefree.io_handler import write_scheme_json

__all__ = [
    "SCHEME_ANCHOR_SAMPLE_ID",
    "SampleGenesOutcome",
    "SampleProcessingError",
    "SampleProfile",
    "SchemeFreeTyper",
    "train_pyrodigal_bytes",
]


class SchemeFreeTyper:
    """Main typing engine for scheme-free MLST analysis.

    Coordinates gene prediction (Prodigal/Pyrodigal), locus clustering
    (MMseqs2), allele hashing, and profile generation.
    """

    def __init__(self, config: SchemaFreeConfig | None = None) -> None:
        """Initialize the typing engine."""
        self.config = config or SchemaFreeConfig()
        self.hash_strategy: HashStrategy = HashStrategyManager.get_strategy(
            self.config.hash.strategy,
            self.config.get_hash_config(),
        )
        gp = self.config.gene_prediction
        self.gene_predictor = ProdigalPredictor(
            tool=gp.tool,
            mode=gp.mode,
            training_file=gp.training_file,
            closed_ends=gp.closed_ends,
            min_gene_len=gp.min_gene_len,
            max_gene_len=gp.max_gene_len,
            timeout_sec=gp.timeout_sec,
        )
        asm = self.config.assembly
        self.assembly_engine = MegahitAssembler(
            min_contig_len=asm.min_contig_len,
            preset=asm.preset,
            retries=asm.retries,
            timeout_sec=asm.assemble_timeout_sec,
            allow_fallback=asm.allow_fallback,
        )
        cl = self.config.clustering
        self.cluster_engine = MMseqsClusterEngine(
            min_seq_id=cl.min_seq_id,
            coverage=cl.coverage,
            cov_mode=cl.cov_mode,
            cluster_mode=cl.cluster_mode,
            method=cl.method,
            threads=cl.threads,
            timeout_sec=cl.timeout_sec,
        )
        self.locus_alleles: dict[str, dict[str, str]] = {}
        self.locus_representatives: dict[str, str] = {}
        self._scheme_hash_to_allele: dict[str, str] = {}
        self._scheme_max_locus_number: int = 0
        self._has_loaded_scheme: bool = False
        self._seq_hash_cache: dict[str, str] = {}
        self.profiles: dict[str, dict[str, Any]] = {}
        self.last_run_stats: dict[str, Any] = {}
        self.last_run_errors: list[dict[str, str]] = []

    def _is_default_predictor(self) -> bool:
        return is_default_predictor(self.gene_predictor)

    def _prepare_shared_training(self, sample_inputs: list[SampleInput]) -> None:
        """Train Pyrodigal once on a representative genome when in auto/single mode."""
        prepare_shared_training(
            self.gene_predictor,
            sample_inputs,
            train_fn=train_pyrodigal_bytes,
        )

    def _predictor_worker_kwargs(self) -> dict[str, Any]:
        return predictor_worker_kwargs(self.gene_predictor)

    def _prepare_sample_genes(
        self,
        sample: SampleInput,
        temp_path: Path,
        *,
        max_workers: int = 1,
    ) -> SampleGenesOutcome:
        return prepare_sample_genes(
            sample,
            temp_path,
            assembly_engine=self.assembly_engine,
            gene_predictor=self.gene_predictor,
            clustering_threads=self.config.clustering.threads,
            max_workers=max_workers,
        )

    def type_sample_files(
        self,
        sample_paths: Sequence[Path | SampleInput],
        *,
        on_progress: Callable[[str, int, int], None] | None = None,
    ) -> list[SampleProfile]:
        """Run the full tgMLST pipeline over FASTA/FASTQ sample files."""
        run_start = time.perf_counter()
        sample_inputs, input_errors = parse_sample_inputs(sample_paths)
        self.last_run_errors = input_errors

        self._prepare_shared_training(sample_inputs)
        effective_workers = min(
            max(1, self.config.assembly.max_parallel_samples),
            max(1, len(sample_inputs)),
        )
        batch = run_sample_predictions(
            sample_inputs,
            gene_predictor=self.gene_predictor,
            max_parallel_samples=self.config.assembly.max_parallel_samples,
            prepare_sample_fn=lambda sample, temp_path: self._prepare_sample_genes(
                sample,
                temp_path,
                max_workers=effective_workers,
            ),
            on_progress=on_progress,
        )
        self.last_run_errors.extend(batch.errors)

        if on_progress is not None:
            on_progress("clustering", 0, 1)
        cluster_start = time.perf_counter()
        freeze_active = bool(
            self.config.clustering.freeze_loci
            and (
                self._has_loaded_scheme
                or bool(self.locus_representatives)
                or bool(self._scheme_hash_to_allele)
            )
        )
        assignments, scheme_locus_ids = cluster_with_scheme_anchors(
            batch.all_genes,
            cluster_fn=self.cluster_engine.cluster_genes,
            locus_representatives=self.locus_representatives,
            scheme_hash_to_allele=self._scheme_hash_to_allele,
            locus_alleles=self.locus_alleles,
            scheme_max_locus_number=self._scheme_max_locus_number,
            freeze_loci=freeze_active,
            seq_hash_cache=self._seq_hash_cache,
        )
        cluster_seconds = time.perf_counter() - cluster_start
        unanchored_dropped = (
            sum(1 for gene in batch.all_genes if gene.key not in assignments)
            if freeze_active
            else 0
        )
        if on_progress is not None:
            on_progress("clustering", 1, 1)

        sample_loci_seqs = group_genes_by_sample_locus(
            [sample.sample_id for sample in sample_inputs],
            batch.all_genes,
            assignments,
        )
        total_loci_before_filter = len(set(assignments.values()))
        min_presence = self.config.clustering.min_presence
        min_presence_applied, retained_loci = filter_loci_by_min_presence(
            sample_loci_seqs,
            batch.successful_sample_ids,
            min_presence=min_presence,
            has_loaded_scheme=(
                self._has_loaded_scheme or bool(self._scheme_hash_to_allele)
            ),
        )

        n_ok = len(batch.successful_sample_ids)
        if on_progress is not None and n_ok:
            on_progress("typing", 0, n_ok)
        results: list[SampleProfile] = []
        multicopy_same_count = 0
        multicopy_conflict_count = 0
        for idx, sample_id in enumerate(batch.successful_sample_ids, start=1):
            profile, same_mc, conflict_mc = self._type_sample_with_copies(
                sample_loci_seqs[sample_id], sample_id
            )
            multicopy_same_count += same_mc
            multicopy_conflict_count += conflict_mc
            results.append(profile)
            if on_progress is not None and (idx == n_ok or idx % 10 == 0):
                on_progress("typing", idx, n_ok)

        self._scheme_max_locus_number = max(
            self._scheme_max_locus_number,
            max_locus_number(self.locus_alleles),
        )
        final_loci = (
            retained_loci if retained_loci is not None else set(assignments.values())
        )
        self.last_run_stats = build_run_stats(
            batch,
            samples_total=len(sample_paths),
            samples_failed=len(self.last_run_errors),
            loci_total_discovered=total_loci_before_filter,
            final_loci=final_loci,
            scheme_locus_ids=scheme_locus_ids,
            min_presence_applied=min_presence if min_presence_applied else 0.0,
            multicopy_same_calls=multicopy_same_count,
            multicopy_conflicting_calls=multicopy_conflict_count,
            seconds_clustering=cluster_seconds,
            seconds_total=time.perf_counter() - run_start,
            frozen_loci=freeze_active,
            unanchored_genes_dropped=unanchored_dropped,
        )
        if len(self._seq_hash_cache) > 500_000:
            self._seq_hash_cache.clear()
        return results

    def type_sequence(self, sequence: str, locus_id: str, sample_id: str) -> str:
        """Type a single sequence and return its allele ID (e.g. ``locus_1_42``)."""
        if locus_id not in self.locus_alleles:
            self.locus_alleles[locus_id] = {}
        if locus_id not in self.locus_representatives:
            self.locus_representatives[locus_id] = sequence

        seq_hash = self._compute_hash(sequence)
        allele_id: str | None = None
        if self._scheme_hash_to_allele:
            candidate = self._scheme_hash_to_allele.get(seq_hash)
            if (
                candidate is not None
                and "_" in candidate
                and candidate.rsplit("_", 1)[0] == locus_id
            ):
                allele_id = candidate
        if allele_id is None:
            if isinstance(self.hash_strategy, SafeHashStrategy):
                allele_id = self.hash_strategy.get_allele_id(
                    sequence, locus_id, precomputed_md5=seq_hash
                )
            else:
                allele_id = self.hash_strategy.get_allele_id(sequence, locus_id)

        self.locus_alleles[locus_id][allele_id] = seq_hash
        return allele_id

    def _record_profile(self, sample_id: str, profile: dict[str, str]) -> SampleProfile:
        self.profiles[sample_id] = {
            "sample_id": sample_id,
            "profile": profile,
            "loci_count": len(profile),
        }
        return SampleProfile(
            sample_id=sample_id,
            profile=profile,
            loci_count=len(profile),
        )

    def _type_sample_with_copies(
        self,
        loci_seqs: dict[str, list[str]],
        sample_id: str,
    ) -> tuple[SampleProfile, int, int]:
        """Type one sample keeping same-copy (``*``) and conflicting (``,``) calls."""
        profile: dict[str, str] = {}
        same_mc = 0
        conflict_mc = 0
        for locus_id, seqs in loci_seqs.items():
            if len(seqs) == 1:
                profile[locus_id] = self.type_sequence(seqs[0], locus_id, sample_id)
                continue
            allele_ids = [self.type_sequence(seq, locus_id, sample_id) for seq in seqs]
            unique_ids = sorted(set(allele_ids), key=_locus_sort_key)
            if len(unique_ids) == 1:
                same_mc += 1
                profile[locus_id] = f"{unique_ids[0]}*"
            else:
                conflict_mc += 1
                profile[locus_id] = ",".join(unique_ids)

        return self._record_profile(sample_id, profile), same_mc, conflict_mc

    def type_sample(self, genes: dict[str, str], sample_id: str) -> SampleProfile:
        """Type a sample with multiple genes."""
        profile = {
            locus_id: self.type_sequence(sequence, locus_id, sample_id)
            for locus_id, sequence in genes.items()
        }
        return self._record_profile(sample_id, profile)

    def type_multiple_samples(
        self,
        samples: dict[str, dict[str, str]],
    ) -> list[SampleProfile]:
        """Type multiple samples."""
        return [
            self.type_sample(genes, sample_id) for sample_id, genes in samples.items()
        ]

    def get_stats(self) -> dict[str, Any]:
        """Get typing statistics."""
        return {
            "samples_typed": len(self.profiles),
            "loci_discovered": len(self.locus_alleles),
            "total_alleles": sum(
                len(alleles) for alleles in self.locus_alleles.values()
            ),
            **self.hash_strategy.get_stats(),
        }

    def export_scheme(self, output_path: Path | str) -> None:
        """Export the discovered scheme to a JSON file."""
        write_scheme_json(
            Path(output_path),
            self._config_to_dict(),
            self.locus_alleles,
            self.profiles,
            self.locus_representatives,
        )

    def load_scheme(self, input_path: Path | str) -> None:
        """Load a previously discovered scheme and restore anchoring state."""
        scheme_path = Path(input_path)
        prev_highest = dict(self.hash_strategy._locus_highest)
        state = load_scheme_state(scheme_path, self.hash_strategy)
        profiles_raw: object = state.profiles
        if not isinstance(profiles_raw, dict) or not all(
            isinstance(sample_id, str) and isinstance(entry, dict)
            for sample_id, entry in profiles_raw.items()
        ):
            self.hash_strategy._locus_highest = prev_highest
            raise ValueError(
                "Invalid scheme JSON ('profiles' must be an object mapping "
                f"sample IDs to objects): {scheme_path}"
            )
        self.locus_alleles = state.locus_alleles
        self.locus_representatives = state.locus_representatives
        self._scheme_hash_to_allele = state.hash_to_allele
        self._scheme_max_locus_number = state.max_locus_num
        self.profiles = dict(profiles_raw)
        self._has_loaded_scheme = True
        if (
            state.training_info_bytes is not None
            and self.gene_predictor.training_file is None
        ):
            self.gene_predictor.training_info_bytes = state.training_info_bytes
            self.gene_predictor._cached_training_info = None

    def _compute_hash(self, sequence: str) -> str:
        """Compute MD5 hash for a sequence (for tracking)."""
        return compute_sequence_hash(sequence, cache=self._seq_hash_cache)

    def _config_to_dict(self) -> dict[str, Any]:
        """Convert config to dictionary for serialization."""
        trn_bytes = self.gene_predictor.training_info_bytes
        if (
            trn_bytes is None
            and self.gene_predictor.training_file is not None
            and self.gene_predictor.training_file.is_file()
        ):
            trn_bytes = self.gene_predictor.training_file.read_bytes()
        return config_to_scheme_dict(
            self.config,
            training_info_bytes=trn_bytes,
        )
