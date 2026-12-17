"""Typing execution driver — serial and sample-parallel run orchestration."""

from __future__ import annotations

import os
import threading
from concurrent.futures import (
    Future,
    ProcessPoolExecutor,
    ThreadPoolExecutor,
    as_completed,
)
from pathlib import Path
from typing import Any, Protocol, runtime_checkable

from rich.progress import (
    BarColumn,
    MofNCompleteColumn,
    Progress,
    SpinnerColumn,
    TaskProgressColumn,
    TextColumn,
    TimeElapsedColumn,
    TimeRemainingColumn,
)

from gmlst.commands.common import status_console
from gmlst.readers.sample import SampleInput

# Process-local cached TypingContext initialized once per ProcessPoolExecutor worker.
_PROCESS_WORKER_CTX: Any = None


@runtime_checkable
class _HasAlleleFiles(Protocol):
    allele_files: dict[str, Path]


def _make_progress(quiet: bool) -> Progress | None:
    if quiet:
        return None
    return Progress(
        SpinnerColumn(),
        TextColumn("[progress.description]{task.description}"),
        BarColumn(),
        MofNCompleteColumn(),
        TaskProgressColumn(),
        TimeElapsedColumn(),
        TimeRemainingColumn(),
        transient=False,
        console=status_console,
    )


def _init_process_worker(
    probe_sample: Any,
    base_kwargs: dict[str, Any],
    worker_threads: int,
) -> None:
    """Initialize a reusable per-process :class:`TypingContext` (zero-copy mmap)."""
    global _PROCESS_WORKER_CTX
    from gmlst.core.pipeline import prepare_parallel_typing_context

    worker_kwargs = dict(base_kwargs)
    worker_kwargs["cds_coordinates_out"] = None
    worker_kwargs["write_cds_coordinates"] = False
    _PROCESS_WORKER_CTX, _ = prepare_parallel_typing_context(
        sample_paths=[probe_sample],
        **worker_kwargs,
        force_reindex=False,
        threads=worker_threads,
    )


def _run_process_sample_worker(
    sample_entry: Any,
    base_kwargs: dict[str, Any],
    worker_threads: int = 1,
) -> list:
    """Top-level picklable worker avoiding Python GIL across cgMLST/FASTQ samples."""
    if _PROCESS_WORKER_CTX is not None:
        from gmlst.core.pipeline import type_single_prepared_sample

        return [type_single_prepared_sample(_PROCESS_WORKER_CTX, sample_entry)]

    from gmlst.core import run_typing

    return run_typing(
        sample_paths=[sample_entry],
        **base_kwargs,
        force_reindex=False,
        threads=worker_threads,
        on_result=None,
    )


def _should_use_process_pool(
    *,
    shared_ctx: Any,
    backend: str,
    scheme_type: str,
    prepared_inputs: list[Any],
) -> bool:
    """Return True when sample workers benefit from escaping the Python GIL."""
    if getattr(shared_ctx, "use_cluster_index", False):
        return True
    if scheme_type in {"cgmlst", "wgmlst"}:
        return True
    return backend.lower() == "minimap2" and any(
        getattr(s, "input_type", "") == "fastq" for s in prepared_inputs
    )


def execute_typing_run(
    *,
    run_typing_fn,
    prepared_samples: list[Path | SampleInput],
    scheme_name: str,
    backend: str,
    provider: str,
    scheme_type: str,
    cgmlst_mode: str,
    cache_root,
    min_identity: float,
    min_coverage: float,
    min_depth: float,
    min_join_overlap: int = 10,
    force_reindex: bool = False,
    threads: int,
    count_same_copy: bool,
    prefilter_enabled: bool,
    prefilter_k: int,
    prefilter_top_n: int,
    prefilter_min_loci_fraction: float,
    cds_coordinates_out,
    call_policy: str,
    chew_cds_gate: bool,
    max_workers: int,
    on_result,
    quiet: bool = False,
) -> list:
    """Run typing over all prepared samples, returning results in input order.

    With ``max_workers > 1`` (and more than one sample), samples execute in
    parallel using *threads* per worker: cgMLST, clustered-index FASTA, and
    minimap2 FASTQ runs use a :class:`ProcessPoolExecutor` with per-worker
    reused :class:`TypingContext` (zero-copy ``mmap`` hash tables, no Python
    GIL contention), while lightweight MLST runs use a thread pool. Results are
    flushed to *on_result* in original input order.
    """
    total = len(prepared_samples)
    progress = _make_progress(quiet or total <= 1)
    show_progress = progress is not None and total > 1

    base_kwargs: dict[str, Any] = {
        "scheme_name": scheme_name,
        "backend": backend,
        "provider": provider,
        "scheme_type": scheme_type,
        "cgmlst_mode": cgmlst_mode,
        "cache_root": cache_root,
        "min_identity": min_identity,
        "min_coverage": min_coverage,
        "min_depth": min_depth,
        "min_join_overlap": min_join_overlap,
        "count_same_copy": count_same_copy,
        "prefilter_enabled": prefilter_enabled,
        "prefilter_k": prefilter_k,
        "prefilter_top_n": prefilter_top_n,
        "prefilter_min_loci_fraction": prefilter_min_loci_fraction,
        "cds_coordinates_out": cds_coordinates_out,
        "call_policy": call_policy,
        "chew_cds_gate": chew_cds_gate,
    }

    if max_workers > 1 and total > 1:
        worker_threads = max(1, int(threads))
        effective_workers = min(max_workers, total)
        cpu_count = os.cpu_count() or 0
        if (
            cpu_count > 0
            and worker_threads > 1
            and effective_workers * worker_threads > cpu_count
        ):
            status_console.print(
                f"[yellow]Warning:[/yellow] -j/--jobs {effective_workers} x "
                f"-t/--threads {worker_threads} ({effective_workers * worker_threads}) "
                f"exceeds detected CPU cores ({cpu_count}); consider lowering "
                "one of them to avoid CPU oversubscription."
            )
        from gmlst.core import run_typing as _default_run_typing

        use_process_pool = False
        chew_assigner: Any = None
        work_items: list[Any]
        if run_typing_fn is _default_run_typing:
            from gmlst.core.pipeline import (
                prepare_parallel_typing_context,
                type_single_prepared_sample,
            )

            shared_ctx, prepared_inputs = prepare_parallel_typing_context(
                sample_paths=prepared_samples,
                **base_kwargs,
                force_reindex=force_reindex,
                threads=worker_threads,
            )
            if shared_ctx.normalized_policy == "chewbbaca":
                from gmlst.calling.chew_inferred import ChewInferredAssigner
                from gmlst.calling.chew_metadata import load_chew_max_allele_ids

                scheme = shared_ctx.scheme
                if not isinstance(scheme, _HasAlleleFiles):
                    raise AttributeError(
                        "chewbbaca policy requires a scheme with allele_files"
                    )
                chew_assigner = ChewInferredAssigner(
                    load_chew_max_allele_ids(scheme.allele_files)
                )
            work_items = list(prepared_inputs)
            use_process_pool = _should_use_process_pool(
                shared_ctx=shared_ctx,
                backend=backend,
                scheme_type=scheme_type,
                prepared_inputs=prepared_inputs,
            )

            def _worker(sample_entry: Any) -> list:
                return [type_single_prepared_sample(shared_ctx, sample_entry)]
        else:
            if backend.lower() in {"kma", "minimap2"} or force_reindex:
                _ = run_typing_fn(
                    sample_paths=[],
                    **base_kwargs,
                    force_reindex=force_reindex,
                    threads=worker_threads,
                    on_result=None,
                )
            work_items = list(prepared_samples)

            def _worker(sample_entry: Any) -> list:
                return run_typing_fn(
                    sample_paths=[sample_entry],
                    **base_kwargs,
                    force_reindex=False,
                    threads=worker_threads,
                    on_result=None,
                )

        pending_sentinel = object()
        futures: dict[Future[list], int] = {}
        ordered_results: list[object] = [pending_sentinel for _ in work_items]
        next_flush_idx = 0
        flush_lock = threading.Lock()
        completed_count = 0

        def _try_flush() -> None:
            nonlocal next_flush_idx
            with flush_lock:
                while next_flush_idx < len(ordered_results):
                    result = ordered_results[next_flush_idx]
                    if result is pending_sentinel:
                        break
                    if result is not None:
                        if chew_assigner is not None:
                            chew_assigner.assign_result(result)
                        on_result(result)
                    next_flush_idx += 1

        task_id = None
        ctx = progress if progress is not None else _NullCtx()

        with ctx:
            if show_progress:
                assert progress is not None
                task_id = progress.add_task(
                    f"Typing ({effective_workers} workers)", total=total
                )
            if use_process_pool:
                executor_cm: Any = ProcessPoolExecutor(
                    max_workers=effective_workers,
                    initializer=_init_process_worker,
                    initargs=(work_items[0], base_kwargs, worker_threads),
                )
            else:
                executor_cm = ThreadPoolExecutor(max_workers=effective_workers)
            with executor_cm as executor:
                for idx, sample_entry in enumerate(work_items):
                    if use_process_pool:
                        future = executor.submit(
                            _run_process_sample_worker,
                            sample_entry,
                            base_kwargs,
                            worker_threads,
                        )
                    else:
                        future = executor.submit(_worker, sample_entry)
                    futures[future] = idx
                for future in as_completed(futures):
                    idx = futures[future]
                    batch = future.result()
                    ordered_results[idx] = batch[0] if batch else None
                    completed_count += 1
                    if task_id is not None and progress is not None:
                        progress.update(task_id, completed=completed_count)
                    _try_flush()

        results = [
            r for r in ordered_results if r is not pending_sentinel and r is not None
        ]
        return results

    task_id = None
    ctx = progress if progress is not None else _NullCtx()

    with ctx:
        if show_progress:
            assert progress is not None
            task_id = progress.add_task(f"Typing ({backend})", total=total)
        original_on_result = on_result

        def _progress_on_result(result: Any) -> None:
            original_on_result(result)
            if task_id is not None and progress is not None:
                nonlocal_count[0] += 1
                progress.update(task_id, completed=nonlocal_count[0])

        nonlocal_count = [0]

        results = run_typing_fn(
            sample_paths=prepared_samples,
            **base_kwargs,
            force_reindex=force_reindex,
            threads=threads,
            on_result=_progress_on_result if show_progress else on_result,
        )

    return results


class _NullCtx:
    def __enter__(self):
        return self

    def __exit__(self, *args):
        pass
