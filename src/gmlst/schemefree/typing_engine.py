"""Scheme-free typing engine.

This module provides the main typing engine for scheme-free MLST analysis,
tying together gene prediction, clustering, and hashing to generate profiles.
"""

from __future__ import annotations

import concurrent.futures
import hashlib
import sys
import time
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

from gmlst.core.gene_predictor import (
    PredictedGene,
    ProdigalPredictor,
    train_pyrodigal_bytes,
)
from gmlst.readers.sample import SampleInput
from gmlst.schemefree.assembly_engine import MegahitAssembler
from gmlst.schemefree.cluster_engine import MMseqsClusterEngine
from gmlst.schemefree.config import SchemaFreeConfig
from gmlst.schemefree.hasher import HashStrategy, HashStrategyManager
from gmlst.schemefree.io_handler import read_scheme_json, write_scheme_json
from gmlst.utils import temp_dir

_WORKER_PREDICTOR: ProdigalPredictor | None = None
_MIN_TRAIN_FILE_BYTES = 20_000


def _init_prediction_worker(predictor_kwargs: dict[str, Any]) -> None:
    """Initialize a reusable per-process :class:`ProdigalPredictor`."""
    global _WORKER_PREDICTOR
    _WORKER_PREDICTOR = ProdigalPredictor(**predictor_kwargs)


def _predict_fasta_sample_worker(
    sample_path: Path,
    sample_id: str,
) -> SampleGenesOutcome:
    """Predict genes for one FASTA sample inside a worker process."""
    assert _WORKER_PREDICTOR is not None
    try:
        prediction_start = time.perf_counter()
        predicted = _WORKER_PREDICTOR.predict(sample_path, sample_id)
        prediction_dur = time.perf_counter() - prediction_start
    except Exception as exc:
        raise SampleProcessingError(sample_id, "prediction", str(exc)) from exc
    return sample_id, predicted, False, 0.0, prediction_dur


class SampleProcessingError(RuntimeError):
    """Pipeline failure for one sample, tagged with its failing stage."""

    def __init__(self, sample_id: str, stage: str, message: str) -> None:
        super().__init__(message)
        self.sample_id = sample_id
        self.stage = stage


SampleGenesOutcome = tuple[str, list[PredictedGene], bool, float, float]

# Sentinel sample_id for scheme anchor pseudo-genes; anchors are excluded
# from profiles and stats, so this ID never reaches output.
SCHEME_ANCHOR_SAMPLE_ID = "__scheme_anchor__"


def _trailing_int(identifier: str) -> int:
    """Trailing integer of a ``..._N`` ID; 0 when non-numeric."""
    try:
        return int(identifier.rsplit("_", 1)[1])
    except (IndexError, ValueError):
        return 0


def _locus_sort_key(locus_id: str) -> tuple[int, str]:
    """Deterministic locus order: number first, ID as tiebreak."""
    return (_trailing_int(locus_id), locus_id)


def _run_status(samples_succeeded: int, samples_failed: int) -> str:
    if samples_failed == 0:
        return "success"
    if samples_succeeded == 0:
        return "failed"
    return "partial_failed"


class SchemeFreeTyper:
    """Main typing engine for scheme-free MLST analysis.

    This class coordinates the typing process:
    1. Gene prediction (Prodigal)
    2. Gene clustering (MMseqs2)
    3. Allele assignment (Hash strategies)
    4. Profile generation

    Example:
        >>> typer = SchemeFreeTyper()
        >>> result = typer.type_sample("ATCG...", "sample_1")
        >>> print(result.profile)
    """

    def __init__(self, config: SchemaFreeConfig | None = None):
        """Initialize the typing engine.

        Args:
            config: Configuration object. Uses default if None.
        """
        self.config = config or SchemaFreeConfig()
        self.hash_strategy: HashStrategy = HashStrategyManager.get_strategy(
            self.config.hash.strategy,
            self.config.get_hash_config(),
        )
        self.gene_predictor = ProdigalPredictor(
            tool=self.config.gene_prediction.tool,
            mode=self.config.gene_prediction.mode,
            training_file=self.config.gene_prediction.training_file,
            closed_ends=self.config.gene_prediction.closed_ends,
            min_gene_len=self.config.gene_prediction.min_gene_len,
            max_gene_len=self.config.gene_prediction.max_gene_len,
            timeout_sec=self.config.gene_prediction.timeout_sec,
        )
        self.assembly_engine = MegahitAssembler(
            min_contig_len=self.config.assembly.min_contig_len,
            preset=self.config.assembly.preset,
            retries=self.config.assembly.retries,
            timeout_sec=self.config.assembly.assemble_timeout_sec,
        )
        self.cluster_engine = MMseqsClusterEngine(
            min_seq_id=self.config.clustering.min_seq_id,
            coverage=self.config.clustering.coverage,
            cov_mode=self.config.clustering.cov_mode,
            cluster_mode=self.config.clustering.cluster_mode,
            method=self.config.clustering.method,
            threads=self.config.clustering.threads,
            timeout_sec=self.config.clustering.timeout_sec,
        )
        # Map of locus_id -> {allele_id -> sequence_hash}
        self.locus_alleles: dict[str, dict[str, str]] = {}
        # Representative sequence per locus (first allele seen)
        self.locus_representatives: dict[str, str] = {}
        # md5 -> allele_id for exact scheme allele reuse (load mode)
        self._scheme_hash_to_allele: dict[str, str] = {}
        # Highest scheme locus number; novel loci continue after it
        self._scheme_max_locus_number: int = 0
        # Map of sample_id -> profile
        self.profiles: dict[str, dict[str, Any]] = {}
        self.last_run_stats: dict[str, Any] = {}
        self.last_run_errors: list[dict[str, str]] = []

    def _is_default_predictor(self) -> bool:
        """Return True when gene_predictor is an unpatched ProdigalPredictor."""
        return (
            type(self.gene_predictor) is ProdigalPredictor
            and "predict" not in self.gene_predictor.__dict__
        )

    def _prepare_shared_training(self, sample_inputs: list[SampleInput]) -> None:
        """Train Pyrodigal once on a representative genome when in auto/single mode."""
        if not self._is_default_predictor():
            return
        mode = self.gene_predictor.mode.strip().lower()
        if mode not in {"auto", "single"}:
            return
        if (
            self.gene_predictor.training_file is not None
            or self.gene_predictor.training_info_bytes is not None
        ):
            return
        fasta_samples = sorted(
            (s for s in sample_inputs if s.input_type == "fasta" and s.path.is_file()),
            key=lambda s: s.sample_id,
        )
        if not fasta_samples:
            return
        rep_path: Path | None = None
        for sample in fasta_samples:
            try:
                if sample.path.stat().st_size >= _MIN_TRAIN_FILE_BYTES:
                    rep_path = sample.path
                    break
            except OSError:
                continue
        if rep_path is None:
            return
        try:
            trained_bytes = train_pyrodigal_bytes(rep_path)
        except Exception:
            trained_bytes = None
        if trained_bytes is not None:
            self.gene_predictor.training_info_bytes = trained_bytes
            self.gene_predictor._cached_training_info = None

    def _predictor_worker_kwargs(self) -> dict[str, Any]:
        return {
            "tool": self.gene_predictor.tool,
            "mode": self.gene_predictor.mode,
            "min_gene_len": self.gene_predictor.min_gene_len,
            "max_gene_len": self.gene_predictor.max_gene_len,
            "training_file": self.gene_predictor.training_file,
            "training_info_bytes": self.gene_predictor.training_info_bytes,
            "closed_ends": self.gene_predictor.closed_ends,
            "prodigal_bin": self.gene_predictor.prodigal_bin,
            "enable_fallback": self.gene_predictor.enable_fallback,
            "timeout_sec": self.gene_predictor.timeout_sec,
        }

    def type_sample_files(
        self,
        sample_paths: Sequence[Path | SampleInput],
        *,
        on_progress: Callable[[str, int, int], None] | None = None,
    ) -> list[SampleProfile]:
        """Run the full tgMLST pipeline over FASTA/FASTQ sample files.

        Stages: input parsing, optional FASTQ assembly (megahit), gene
        prediction (Prodigal/Pyrodigal), locus clustering (mmseqs2, longest
        gene per sample wins a locus), optional core-locus presence filtering,
        and allele hashing into profiles. Per-sample failures are captured in
        ``last_run_errors`` (with stage tags) instead of aborting the run;
        ``last_run_stats`` carries stage timings and counts.
        """
        run_start = time.perf_counter()
        all_genes: list[PredictedGene] = []
        sample_inputs: list[SampleInput] = []
        self.last_run_errors = []
        for entry in sample_paths:
            if isinstance(entry, SampleInput):
                sample_inputs.append(entry)
                continue
            try:
                sample_inputs.append(SampleInput.from_path(entry))
            except Exception as exc:
                self.last_run_errors.append(
                    {
                        "sample_id": entry.name,
                        "stage": "input",
                        "severity": "error",
                        "error": str(exc),
                    }
                )

        self._prepare_shared_training(sample_inputs)

        sample_ids = [sample.sample_id for sample in sample_inputs]
        successful_sample_ids: list[str] = []
        assembly_count = 0
        prediction_seconds = 0.0
        assembly_seconds = 0.0
        max_workers = min(
            max(1, self.config.assembly.max_parallel_samples),
            max(1, len(sample_inputs)),
        )
        total_inputs = len(sample_inputs)
        use_process_pool = (
            max_workers > 1
            and total_inputs > 1
            and self._is_default_predictor()
            and all(s.input_type == "fasta" for s in sample_inputs)
        )
        if on_progress is not None and total_inputs > 0:
            on_progress("prediction", 0, total_inputs)

        with temp_dir("gmlst_schemefree_") as tmp:
            temp_path = Path(tmp)
            if max_workers == 1:
                for done_idx, sample in enumerate(sample_inputs, start=1):
                    try:
                        _, predicted, used_fastq, assembly_dur, prediction_dur = (
                            self._prepare_sample_genes(sample, temp_path)
                        )
                    except SampleProcessingError as exc:
                        self.last_run_errors.append(
                            {
                                "sample_id": exc.sample_id,
                                "stage": exc.stage,
                                "severity": "error",
                                "error": str(exc),
                            }
                        )
                        if on_progress is not None:
                            on_progress("prediction", done_idx, total_inputs)
                        continue

                    successful_sample_ids.append(sample.sample_id)
                    if used_fastq:
                        assembly_count += 1
                    assembly_seconds += assembly_dur
                    prediction_seconds += prediction_dur
                    all_genes.extend(predicted)
                    if on_progress is not None:
                        on_progress("prediction", done_idx, total_inputs)
            else:
                outcomes: dict[int, SampleGenesOutcome | SampleProcessingError] = {}
                if use_process_pool:
                    executor_cm: Any = concurrent.futures.ProcessPoolExecutor(
                        max_workers=max_workers,
                        initializer=_init_prediction_worker,
                        initargs=(self._predictor_worker_kwargs(),),
                    )
                else:
                    executor_cm = concurrent.futures.ThreadPoolExecutor(
                        max_workers=max_workers
                    )

                with executor_cm as executor:
                    if use_process_pool:
                        future_to_index = {
                            executor.submit(
                                _predict_fasta_sample_worker,
                                sample.path,
                                sample.sample_id,
                            ): index
                            for index, sample in enumerate(sample_inputs)
                        }
                    else:
                        future_to_index = {
                            executor.submit(
                                self._prepare_sample_genes, sample, temp_path
                            ): index
                            for index, sample in enumerate(sample_inputs)
                        }
                    for completed, future in enumerate(
                        concurrent.futures.as_completed(future_to_index),
                        start=1,
                    ):
                        index = future_to_index[future]
                        try:
                            outcomes[index] = future.result()
                        except SampleProcessingError as exc:
                            outcomes[index] = exc
                        if on_progress is not None:
                            on_progress("prediction", completed, total_inputs)

                # Input-order replay keeps gene order, sample order, and
                # allele numbering identical to the serial path.
                for index, _sample in enumerate(sample_inputs):
                    outcome = outcomes[index]
                    if isinstance(outcome, SampleProcessingError):
                        self.last_run_errors.append(
                            {
                                "sample_id": outcome.sample_id,
                                "stage": outcome.stage,
                                "severity": "error",
                                "error": str(outcome),
                            }
                        )
                        continue

                    sample_id, predicted, used_fastq, assembly_dur, prediction_dur = (
                        outcome
                    )
                    successful_sample_ids.append(sample_id)
                    if used_fastq:
                        assembly_count += 1
                    assembly_seconds += assembly_dur
                    prediction_seconds += prediction_dur
                    all_genes.extend(predicted)

        if on_progress is not None:
            on_progress("clustering", 0, 1)
        cluster_start = time.perf_counter()
        anchor_genes = self._build_anchor_genes()
        exact_assignments, unmatched_genes = self._resolve_exact_scheme_genes(all_genes)
        if unmatched_genes:
            clustered = self.cluster_engine.cluster_genes(
                unmatched_genes + anchor_genes
            )
            if anchor_genes:
                clustered = self._remap_anchor_clusters(
                    clustered,
                    {gene.key: gene.gene_id for gene in anchor_genes},
                )
            assignments = {**clustered, **exact_assignments}
        else:
            assignments = exact_assignments
        self._override_locus_for_exact_alleles(all_genes, assignments)
        cluster_seconds = time.perf_counter() - cluster_start
        if on_progress is not None:
            on_progress("clustering", 1, 1)

        sample_loci_seqs: dict[str, dict[str, list[str]]] = {
            sample_id: {} for sample_id in sample_ids
        }
        for gene in all_genes:
            locus_id = assignments.get(gene.key)
            if locus_id is None:
                continue
            sample_loci_seqs[gene.sample_id].setdefault(locus_id, []).append(
                gene.sequence
            )

        total_loci_before_filter = len(set(assignments.values()))
        min_presence = self.config.clustering.min_presence
        min_presence_applied = (
            min_presence > 0.0
            and len(successful_sample_ids) >= 3
            and not self._scheme_hash_to_allele
        )
        retained_loci: set[str] | None = None
        if min_presence_applied:
            n_ok = len(successful_sample_ids)
            presence_counts: dict[str, int] = {}
            for sample_id in successful_sample_ids:
                for locus_id in sample_loci_seqs[sample_id]:
                    presence_counts[locus_id] = presence_counts.get(locus_id, 0) + 1
            retained_loci = {
                locus_id
                for locus_id, count in presence_counts.items()
                if (count / n_ok) >= (min_presence - 1e-12)
            }
            for sample_id in successful_sample_ids:
                sample_loci_seqs[sample_id] = {
                    locus_id: seqs
                    for locus_id, seqs in sample_loci_seqs[sample_id].items()
                    if locus_id in retained_loci
                }

        if on_progress is not None and successful_sample_ids:
            on_progress("typing", 0, len(successful_sample_ids))
        results: list[SampleProfile] = []
        multicopy_same_count = 0
        multicopy_conflict_count = 0
        for idx, sample_id in enumerate(successful_sample_ids, start=1):
            profile, same_mc, conflict_mc = self._type_sample_with_copies(
                sample_loci_seqs[sample_id], sample_id
            )
            multicopy_same_count += same_mc
            multicopy_conflict_count += conflict_mc
            results.append(profile)
            if on_progress is not None and (
                idx == len(successful_sample_ids) or idx % 10 == 0
            ):
                on_progress("typing", idx, len(successful_sample_ids))

        self._scheme_max_locus_number = max(
            self._scheme_max_locus_number,
            max(
                (_trailing_int(locus_id) for locus_id in self.locus_alleles),
                default=0,
            ),
        )

        final_loci = (
            retained_loci if retained_loci is not None else set(assignments.values())
        )
        scheme_locus_ids = {gene.gene_id for gene in anchor_genes}
        self.last_run_stats = {
            "samples_total": len(sample_paths),
            "samples_succeeded": len(successful_sample_ids),
            "samples_failed": len(self.last_run_errors),
            "samples_fastq": assembly_count,
            "samples_fasta": len(successful_sample_ids) - assembly_count,
            "genes_predicted": len(all_genes),
            "loci_total_discovered": total_loci_before_filter,
            "loci_discovered": len(final_loci),
            "min_presence_applied": min_presence if min_presence_applied else 0.0,
            "multicopy_same_calls": multicopy_same_count,
            "multicopy_conflicting_calls": multicopy_conflict_count,
            "scheme_loci_anchored": len(final_loci & scheme_locus_ids),
            "novel_loci": len(final_loci - scheme_locus_ids),
            "seconds_assembly": round(assembly_seconds, 6),
            "seconds_prediction": round(prediction_seconds, 6),
            "seconds_clustering": round(cluster_seconds, 6),
            "seconds_total": round(time.perf_counter() - run_start, 6),
            "max_workers_used": max_workers,
            "run_status": _run_status(
                len(successful_sample_ids),
                len(self.last_run_errors),
            ),
        }
        return results

    def _resolve_exact_scheme_genes(
        self,
        genes: list[PredictedGene],
    ) -> tuple[dict[str, str], list[PredictedGene]]:
        """Pre-resolve genes matching loaded scheme alleles before clustering."""
        if not self._scheme_hash_to_allele:
            return {}, genes
        exact_assignments: dict[str, str] = {}
        unmatched: list[PredictedGene] = []
        for gene in genes:
            allele_id = self._scheme_hash_to_allele.get(
                self._compute_hash(gene.sequence)
            )
            if allele_id is not None:
                locus_id = allele_id.rsplit("_", 1)[0]
                if locus_id in self.locus_alleles:
                    exact_assignments[gene.key] = locus_id
                    continue
            unmatched.append(gene)
        return exact_assignments, unmatched

    def _build_anchor_genes(self) -> list[PredictedGene]:
        """Create pseudo-genes carrying each scheme locus representative.

        Anchors ride along into clustering so sample genes can be pinned
        to scheme loci; they never enter profiles or per-sample stats.
        """
        if not self.locus_representatives:
            return []
        return [
            PredictedGene(
                sample_id=SCHEME_ANCHOR_SAMPLE_ID,
                gene_id=locus_id,
                sequence=sequence,
            )
            for locus_id, sequence in sorted(
                self.locus_representatives.items(),
                key=lambda item: _locus_sort_key(item[0]),
            )
        ]

    def _remap_anchor_clusters(
        self,
        assignments: dict[str, str],
        anchor_loci: dict[str, str],
    ) -> dict[str, str]:
        """Resolve raw cluster IDs to final locus IDs against scheme anchors.

        A cluster adopts the locus of its lowest-numbered anchor; an
        anchorless cluster gets a novel ID continuing after the scheme's
        highest locus number. Novel IDs are assigned in canonical order
        (sorted by smallest real-gene key) so numbering never depends on
        cluster iteration order.
        """
        clusters: dict[str, list[str]] = {}
        for gene_key, cluster_id in assignments.items():
            clusters.setdefault(cluster_id, []).append(gene_key)

        def canonical_key(cluster_id: str) -> str:
            members = clusters[cluster_id]
            # Anchor-only clusters still need a total sort key.
            real_keys = [key for key in members if key not in anchor_loci]
            return min(real_keys) if real_keys else min(members)

        final: dict[str, str] = {}
        novel_counter = self._scheme_max_locus_number
        for cluster_id in sorted(clusters, key=canonical_key):
            members = clusters[cluster_id]
            real_keys = [key for key in members if key not in anchor_loci]
            if not real_keys:
                continue
            anchored = sorted(
                (anchor_loci[key] for key in members if key in anchor_loci),
                key=_locus_sort_key,
            )
            if anchored:
                locus_id = anchored[0]
            else:
                novel_counter += 1
                locus_id = f"locus_{novel_counter}"
            for gene_key in real_keys:
                final[gene_key] = locus_id
        return final

    def _override_locus_for_exact_alleles(
        self,
        genes: list[PredictedGene],
        assignments: dict[str, str],
    ) -> None:
        """Pin exact scheme-allele matches to their allele's own locus.

        Anchored clustering decides locus membership for diverged genes;
        a byte-identical match to a scheme allele derives both locus and
        allele from the hit itself, immune to borderline cluster
        assignments between paralogous loci.
        """
        if not self._scheme_hash_to_allele:
            return
        for gene in genes:
            allele_id = self._scheme_hash_to_allele.get(
                self._compute_hash(gene.sequence)
            )
            if allele_id is None:
                continue
            locus_id = allele_id.rsplit("_", 1)[0]
            if locus_id in self.locus_alleles:
                assignments[gene.key] = locus_id

    def _prepare_sample_genes(
        self,
        sample: SampleInput,
        temp_path: Path,
    ) -> tuple[str, list[PredictedGene], bool, float, float]:
        input_path = sample.path
        used_fastq = sample.input_type == "fastq"
        assembly_dur = 0.0

        if used_fastq:
            try:
                assembly_start = time.perf_counter()
                assemble_threads = (
                    int(self.config.clustering.threads)
                    if str(self.config.clustering.threads).isdigit()
                    else 1
                )
                if sample.mate_path is not None:
                    input_path = self.assembly_engine.assemble(
                        sample.path,
                        sample.sample_id,
                        temp_path,
                        mate_path=sample.mate_path,
                        threads=assemble_threads,
                    )
                else:
                    input_path = self.assembly_engine.assemble(
                        sample.path,
                        sample.sample_id,
                        temp_path,
                    )
                assembly_dur = time.perf_counter() - assembly_start
            except Exception as exc:
                raise SampleProcessingError(
                    sample.sample_id,
                    "assembly",
                    str(exc),
                ) from exc

        try:
            prediction_start = time.perf_counter()
            predicted = self.gene_predictor.predict(input_path, sample.sample_id)
            prediction_dur = time.perf_counter() - prediction_start
        except Exception as exc:
            raise SampleProcessingError(
                sample.sample_id,
                "prediction",
                str(exc),
            ) from exc
        return sample.sample_id, predicted, used_fastq, assembly_dur, prediction_dur

    def type_sequence(self, sequence: str, locus_id: str, sample_id: str) -> str:
        """Type a single sequence and return allele ID.

        In load mode, a sequence whose md5 matches a scheme allele of the
        same locus reuses that exact allele ID, bypassing the strategy.

        Args:
            sequence: DNA sequence
            locus_id: Locus identifier
            sample_id: Sample identifier

        Returns:
            Allele ID (e.g., "locus_1_42")
        """
        if locus_id not in self.locus_alleles:
            self.locus_alleles[locus_id] = {}
        if locus_id not in self.locus_representatives:
            self.locus_representatives[locus_id] = sequence

        seq_hash = self._compute_hash(sequence)
        allele_id: str | None = None
        if self._scheme_hash_to_allele:
            candidate = self._scheme_hash_to_allele.get(seq_hash)
            # Reuse only alleles of this locus: a hash shared across loci
            # must not leak a foreign locus ID into the profile.
            if candidate is not None and candidate.startswith(f"{locus_id}_"):
                allele_id = candidate
        if allele_id is None:
            allele_id = self.hash_strategy.get_allele_id(sequence, locus_id)

        # Store the allele assignment
        self.locus_alleles[locus_id][allele_id] = seq_hash

        return allele_id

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

        self.profiles[sample_id] = {
            "sample_id": sample_id,
            "profile": profile,
            "loci_count": len(profile),
        }
        return (
            SampleProfile(
                sample_id=sample_id,
                profile=profile,
                loci_count=len(profile),
            ),
            same_mc,
            conflict_mc,
        )

    def type_sample(
        self,
        genes: dict[str, str],
        sample_id: str,
    ) -> SampleProfile:
        """Type a sample with multiple genes.

        Args:
            genes: Dictionary mapping locus_id -> sequence
            sample_id: Sample identifier

        Returns:
            SampleProfile object with typing results
        """
        profile: dict[str, str] = {}

        for locus_id, sequence in genes.items():
            allele_id = self.type_sequence(sequence, locus_id, sample_id)
            profile[locus_id] = allele_id

        # Store profile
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

    def type_multiple_samples(
        self,
        samples: dict[str, dict[str, str]],
    ) -> list[SampleProfile]:
        """Type multiple samples.

        Args:
            samples: Dictionary mapping sample_id -> {locus_id -> sequence}

        Returns:
            List of SampleProfile objects
        """
        results = []
        for sample_id, genes in samples.items():
            result = self.type_sample(genes, sample_id)
            results.append(result)
        return results

    def get_stats(self) -> dict[str, Any]:
        """Get typing statistics.

        Returns:
            Dictionary with statistics
        """
        hash_stats = self.hash_strategy.get_stats()
        return {
            "samples_typed": len(self.profiles),
            "loci_discovered": len(self.locus_alleles),
            "total_alleles": sum(
                len(alleles) for alleles in self.locus_alleles.values()
            ),
            **hash_stats,
        }

    def export_scheme(self, output_path: Path | str) -> None:
        """Export the discovered scheme to a JSON file.

        Includes per-locus allele-to-hash maps and one representative
        sequence per locus so a later ``--load-scheme`` run can reuse
        allele IDs and anchor genes to these loci.

        Args:
            output_path: Path to save the scheme
        """
        path = Path(output_path)
        write_scheme_json(
            path,
            self._config_to_dict(),
            self.locus_alleles,
            self.profiles,
            self.locus_representatives,
        )

    def load_scheme(self, input_path: Path | str) -> None:
        """Load a previously discovered scheme.

        Restores allele hashes and per-locus representatives so typing
        reuses scheme allele IDs on exact matches, anchors genes to
        scheme loci, and continues novel numbering after the scheme's
        highest locus and allele numbers.

        Args:
            input_path: Path to the scheme JSON file
        """
        path = Path(input_path)
        scheme = read_scheme_json(path)

        # Restore loci and alleles
        self.locus_alleles = {
            locus_id: dict(alleles) for locus_id, alleles in scheme["loci"].items()
        }

        representatives = scheme.get("representatives", {})
        if not representatives:
            print(
                "Warning: legacy scheme lacks representative sequences; "
                "locus anchoring is disabled. Re-export it with "
                "--save-scheme to enable anchoring.",
                file=sys.stderr,
            )
        self.locus_representatives = dict(representatives)

        # md5 -> allele_id; on a hash shared by two loci the lowest locus
        # number wins so the map is deterministic.
        self._scheme_hash_to_allele = {}
        for locus_id in sorted(self.locus_alleles, key=_locus_sort_key):
            for allele_id, seq_hash in self.locus_alleles[locus_id].items():
                if seq_hash and seq_hash not in self._scheme_hash_to_allele:
                    self._scheme_hash_to_allele[seq_hash] = allele_id

        self._scheme_max_locus_number = max(
            (_trailing_int(locus_id) for locus_id in self.locus_alleles),
            default=0,
        )

        for locus_id, alleles in self.locus_alleles.items():
            highest = max(
                (_trailing_int(allele_id) for allele_id in alleles), default=0
            )
            if highest:
                self.hash_strategy.reserve_allele_numbers(locus_id, highest)

        # Restore profiles
        self.profiles = scheme.get("profiles", {})

    def _compute_hash(self, sequence: str) -> str:
        """Compute MD5 hash for a sequence (for tracking)."""
        if "-" in sequence or " " in sequence:
            clean_seq = sequence.upper().replace("-", "").replace(" ", "")
        else:
            clean_seq = sequence.upper()
        return hashlib.md5(clean_seq.encode()).hexdigest()

    def _config_to_dict(self) -> dict[str, Any]:
        """Convert config to dictionary for serialization."""
        return {
            "hash_strategy": self.config.hash.strategy,
            "clustering": {
                "min_seq_id": self.config.clustering.min_seq_id,
                "coverage": self.config.clustering.coverage,
                "timeout_sec": self.config.clustering.timeout_sec,
            },
            "gene_prediction": {
                "mode": self.config.gene_prediction.mode,
                "min_gene_len": self.config.gene_prediction.min_gene_len,
                "max_gene_len": self.config.gene_prediction.max_gene_len,
                "timeout_sec": self.config.gene_prediction.timeout_sec,
            },
        }


class SampleProfile:
    """Represents a typed sample profile.

    Attributes:
        sample_id: Sample identifier
        profile: Dictionary mapping locus_id -> allele_id
        loci_count: Number of loci typed
    """

    def __init__(self, sample_id: str, profile: dict[str, str], loci_count: int):
        self.sample_id = sample_id
        self.profile = profile
        self.loci_count = loci_count

    def to_dict(self) -> dict[str, Any]:
        """Convert to dictionary."""
        return {
            "sample_id": self.sample_id,
            "profile": self.profile,
            "loci_count": self.loci_count,
        }

    def __repr__(self) -> str:
        return f"SampleProfile({self.sample_id}: {self.loci_count} loci)"
