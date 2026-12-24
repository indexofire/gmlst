"""Sample input parsing, shared Pyrodigal training, and prediction pool helpers."""

from __future__ import annotations

import concurrent.futures
import inspect
import os
import shutil
import tempfile
import time
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

from gmlst.core.gene_predictor import (
    PredictedGene,
    ProdigalPredictor,
    train_pyrodigal_bytes,
)
from gmlst.readers.sample import SampleInput
from gmlst.schemefree.assembly_engine import MegahitAssembler
from gmlst.utils import temp_dir

_WORKER_PREDICTOR: ProdigalPredictor | None = None
_MIN_TRAIN_FILE_BYTES = 20_000


class SampleProcessingError(RuntimeError):
    """Pipeline failure for one sample, tagged with its failing stage."""

    def __init__(self, sample_id: str, stage: str, message: str) -> None:
        super().__init__(message)
        self.sample_id = sample_id
        self.stage = stage

    def __reduce__(self) -> tuple[type[SampleProcessingError], tuple[str, str, str]]:
        return (type(self), (self.sample_id, self.stage, str(self)))


SampleGenesOutcome = tuple[str, list[PredictedGene], bool, float, float]


@dataclass(frozen=True, slots=True)
class PredictionBatchResult:
    """Aggregated outcome of predicting genes across a batch of samples."""

    all_genes: list[PredictedGene]
    successful_sample_ids: list[str]
    errors: list[dict[str, str]]
    assembly_count: int
    assembly_seconds: float
    prediction_seconds: float
    max_workers: int


def _init_prediction_worker(predictor_kwargs: dict[str, Any]) -> None:
    """Initialize a reusable per-process :class:`ProdigalPredictor`."""
    global _WORKER_PREDICTOR
    _WORKER_PREDICTOR = ProdigalPredictor(**predictor_kwargs)


def _predict_fasta_sample_worker(
    sample_path: Path,
    sample_id: str,
) -> SampleGenesOutcome:
    """Predict genes for one FASTA sample inside a worker process."""
    if _WORKER_PREDICTOR is None:
        raise RuntimeError("Prediction worker was not initialized")
    try:
        prediction_start = time.perf_counter()
        predicted = _WORKER_PREDICTOR.predict(sample_path, sample_id)
        prediction_dur = time.perf_counter() - prediction_start
    except Exception as exc:
        raise SampleProcessingError(sample_id, "prediction", str(exc)) from exc
    return sample_id, predicted, False, 0.0, prediction_dur


def _check_unique_sample_ids(sample_inputs: Sequence[SampleInput]) -> None:
    """Raise ``ValueError`` if any ``sample_id`` appears more than once."""
    seen: set[str] = set()
    duplicates: set[str] = set()
    for sample in sample_inputs:
        if sample.sample_id in seen:
            duplicates.add(sample.sample_id)
        else:
            seen.add(sample.sample_id)
    if duplicates:
        dup_list = ", ".join(repr(sid) for sid in sorted(duplicates))
        raise ValueError(f"Duplicate sample ID(s) detected: {dup_list}")


def parse_sample_inputs(
    sample_paths: Sequence[Path | SampleInput],
) -> tuple[list[SampleInput], list[dict[str, str]]]:
    """Normalize sample path inputs and collect per-sample input errors."""
    sample_inputs: list[SampleInput] = []
    errors: list[dict[str, str]] = []
    for entry in sample_paths:
        if isinstance(entry, SampleInput):
            sample_inputs.append(entry)
            continue
        try:
            sample_inputs.append(SampleInput.from_path(entry))
        except Exception as exc:
            errors.append(
                {
                    "sample_id": entry.name,
                    "stage": "input",
                    "severity": "error",
                    "error": str(exc),
                }
            )
    _check_unique_sample_ids(sample_inputs)
    return sample_inputs, errors


def is_default_predictor(predictor: ProdigalPredictor) -> bool:
    """Return True when predictor is an unpatched :class:`ProdigalPredictor`."""
    return type(predictor) is ProdigalPredictor and "predict" not in predictor.__dict__


def predictor_worker_kwargs(predictor: ProdigalPredictor) -> dict[str, Any]:
    """Build pickle-safe constructor kwargs for a worker-process predictor."""
    return {
        "tool": predictor.tool,
        "mode": predictor.mode,
        "min_gene_len": predictor.min_gene_len,
        "max_gene_len": predictor.max_gene_len,
        "training_file": predictor.training_file,
        "training_info_bytes": predictor.training_info_bytes,
        "closed_ends": predictor.closed_ends,
        "prodigal_bin": predictor.prodigal_bin,
        "enable_fallback": predictor.enable_fallback,
        "timeout_sec": predictor.timeout_sec,
    }


def prepare_shared_training(
    predictor: ProdigalPredictor,
    sample_inputs: list[SampleInput],
    *,
    train_fn: Callable[[Path], bytes | None] = train_pyrodigal_bytes,
) -> None:
    """Train Pyrodigal once on a representative genome when in auto/single mode."""
    if not is_default_predictor(predictor):
        return
    if predictor.mode.strip().lower() not in {"auto", "single"}:
        return
    if predictor.training_file is not None or predictor.training_info_bytes is not None:
        return
    fasta_samples = sorted(
        (s for s in sample_inputs if s.input_type == "fasta" and s.path.is_file()),
        key=lambda s: s.sample_id,
    )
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
        trained_bytes = train_fn(rep_path)
    except Exception:
        trained_bytes = None
    if trained_bytes is not None:
        predictor.training_info_bytes = trained_bytes
        predictor._cached_training_info = None


def resolve_assembly_threads(
    clustering_threads: int | str,
    max_workers: int = 1,
) -> int:
    """Resolve per-sample assembly threads without oversubscribing workers."""
    if isinstance(clustering_threads, int):
        total_threads = max(1, clustering_threads)
    else:
        raw = str(clustering_threads).strip().lower()
        if raw == "auto":
            total_threads = max(1, os.cpu_count() or 1)
        elif raw.isdigit():
            total_threads = max(1, int(raw))
        else:
            total_threads = 1
    return max(1, total_threads // max(1, max_workers))


def _assemble_accepts_threads(assemble_fn: Any) -> bool:
    """Return True when *assemble_fn* accepts a ``threads`` keyword argument."""
    try:
        sig = inspect.signature(assemble_fn)
    except (TypeError, ValueError):
        return True
    if "threads" in sig.parameters:
        return True
    return any(
        param.kind == inspect.Parameter.VAR_KEYWORD for param in sig.parameters.values()
    )


def prepare_sample_genes(
    sample: SampleInput,
    temp_path: Path,
    *,
    assembly_engine: MegahitAssembler,
    gene_predictor: ProdigalPredictor,
    clustering_threads: int | str,
    max_workers: int = 1,
) -> SampleGenesOutcome:
    """Optionally assemble FASTQ reads and predict genes for a single sample."""
    input_path = sample.path
    used_fastq = sample.input_type == "fastq"
    assembly_dur = 0.0
    sample_tmp: Path | None = None

    try:
        if used_fastq:
            try:
                temp_path.mkdir(parents=True, exist_ok=True)
                sample_tmp = Path(tempfile.mkdtemp(prefix="sample_", dir=temp_path))
                assembly_start = time.perf_counter()
                assemble_threads = resolve_assembly_threads(
                    clustering_threads, max_workers=max_workers
                )
                if sample.mate_path is not None:
                    input_path = assembly_engine.assemble(
                        sample.path,
                        sample.sample_id,
                        sample_tmp,
                        mate_path=sample.mate_path,
                        threads=assemble_threads,
                    )
                elif _assemble_accepts_threads(assembly_engine.assemble):
                    input_path = assembly_engine.assemble(
                        sample.path,
                        sample.sample_id,
                        sample_tmp,
                        threads=assemble_threads,
                    )
                else:
                    input_path = assembly_engine.assemble(
                        sample.path,
                        sample.sample_id,
                        sample_tmp,
                    )
                assembly_dur = time.perf_counter() - assembly_start
            except Exception as exc:
                raise SampleProcessingError(
                    sample.sample_id, "assembly", str(exc)
                ) from exc

        try:
            prediction_start = time.perf_counter()
            predicted = gene_predictor.predict(input_path, sample.sample_id)
            prediction_dur = time.perf_counter() - prediction_start
        except Exception as exc:
            raise SampleProcessingError(
                sample.sample_id, "prediction", str(exc)
            ) from exc
        return sample.sample_id, predicted, used_fastq, assembly_dur, prediction_dur
    finally:
        if sample_tmp is not None:
            shutil.rmtree(sample_tmp, ignore_errors=True)


def _collect_outcomes(
    ordered_outcomes: Sequence[SampleGenesOutcome | SampleProcessingError],
    max_workers: int,
) -> PredictionBatchResult:
    """Replay per-sample outcomes in deterministic input order."""
    all_genes: list[PredictedGene] = []
    successful_sample_ids: list[str] = []
    errors: list[dict[str, str]] = []
    assembly_count = 0
    assembly_seconds = 0.0
    prediction_seconds = 0.0
    seq_pool: dict[str, str] = {}

    for outcome in ordered_outcomes:
        if isinstance(outcome, SampleProcessingError):
            errors.append(
                {
                    "sample_id": outcome.sample_id,
                    "stage": outcome.stage,
                    "severity": "error",
                    "error": str(outcome),
                }
            )
            continue
        sample_id, predicted, used_fastq, assembly_dur, prediction_dur = outcome
        successful_sample_ids.append(sample_id)
        if used_fastq:
            assembly_count += 1
        assembly_seconds += assembly_dur
        prediction_seconds += prediction_dur
        for gene in predicted:
            canonical = seq_pool.get(gene.sequence)
            if canonical is None:
                seq_pool[gene.sequence] = gene.sequence
                all_genes.append(gene)
            elif canonical is gene.sequence:
                all_genes.append(gene)
            else:
                all_genes.append(replace(gene, sequence=canonical))

    return PredictionBatchResult(
        all_genes=all_genes,
        successful_sample_ids=successful_sample_ids,
        errors=errors,
        assembly_count=assembly_count,
        assembly_seconds=assembly_seconds,
        prediction_seconds=prediction_seconds,
        max_workers=max_workers,
    )


def run_sample_predictions(
    sample_inputs: list[SampleInput],
    *,
    gene_predictor: ProdigalPredictor,
    max_parallel_samples: int,
    prepare_sample_fn: Callable[[SampleInput, Path], SampleGenesOutcome],
    on_progress: Callable[[str, int, int], None] | None = None,
) -> PredictionBatchResult:
    """Predict genes across samples serially or via a thread/process pool."""
    _check_unique_sample_ids(sample_inputs)
    total_inputs = len(sample_inputs)
    max_workers = min(max(1, max_parallel_samples), max(1, total_inputs))
    use_process_pool = (
        max_workers > 1
        and total_inputs > 1
        and is_default_predictor(gene_predictor)
        and all(s.input_type == "fasta" for s in sample_inputs)
    )
    if on_progress is not None and total_inputs > 0:
        on_progress("prediction", 0, total_inputs)

    ordered: list[SampleGenesOutcome | SampleProcessingError] = []
    with temp_dir("gmlst_schemefree_") as tmp:
        temp_path = Path(tmp)

        def _run_in_sample_dir(sample: SampleInput) -> SampleGenesOutcome:
            sample_tmp = Path(tempfile.mkdtemp(prefix="sample_", dir=temp_path))
            try:
                return prepare_sample_fn(sample, sample_tmp)
            finally:
                shutil.rmtree(sample_tmp, ignore_errors=True)

        if max_workers == 1:
            for done_idx, sample in enumerate(sample_inputs, start=1):
                try:
                    ordered.append(_run_in_sample_dir(sample))
                except SampleProcessingError as exc:
                    ordered.append(exc)
                if on_progress is not None:
                    on_progress("prediction", done_idx, total_inputs)
        else:
            outcomes: dict[int, SampleGenesOutcome | SampleProcessingError] = {}
            if use_process_pool:
                executor_cm: Any = concurrent.futures.ProcessPoolExecutor(
                    max_workers=max_workers,
                    initializer=_init_prediction_worker,
                    initargs=(predictor_worker_kwargs(gene_predictor),),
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
                        executor.submit(_run_in_sample_dir, sample): index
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
            ordered = [outcomes[index] for index in range(total_inputs)]

    return _collect_outcomes(ordered, max_workers)
