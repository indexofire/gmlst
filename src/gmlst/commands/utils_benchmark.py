"""Benchmark engine — compare alignment backends and gate cgMLST prefilter behavior."""

from __future__ import annotations

import json
import logging
import resource
import statistics
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import click

from gmlst.commands.common import render_delimited_rows
from gmlst.commands.scheme_common import resolve_effective_scheme_type
from gmlst.database.cache import DatabaseCache
from gmlst.readers.sample import SampleInput
from gmlst.schema_versions import BENCHMARK_V1

logger = logging.getLogger(__name__)


@dataclass
class BackendMetrics:
    """Per-backend timing, memory, and ST-outcome metrics across repeat runs."""

    backend: str
    n_samples: int = 0
    total_wall_time: float = 0.0
    peak_memory_mb: float = 0.0
    n_exact_sts: int = 0
    n_novel_sts: int = 0
    n_failed: int = 0
    n_repeats: int = 1
    n_failed_runs: int = 0
    repeat_wall_times: list[float] = field(default_factory=list)

    @property
    def avg_time_per_sample(self) -> float:
        """Average wall time per run divided by the sample count (seconds)."""
        return self.avg_time_per_run / self.n_samples if self.n_samples else 0.0

    @property
    def avg_time_per_run(self) -> float:
        """Mean wall time per repeat run (seconds)."""
        return self.total_wall_time / self.n_repeats if self.n_repeats else 0.0

    @property
    def std_time_per_run(self) -> float:
        """Population standard deviation of repeat wall times (0 for a single run)."""
        if len(self.repeat_wall_times) <= 1:
            return 0.0
        return statistics.pstdev(self.repeat_wall_times)

    @property
    def success_rate(self) -> float:
        """Fraction of samples that produced an ST call (0.0-1.0)."""
        return (
            (self.n_samples - self.n_failed) / self.n_samples if self.n_samples else 0.0
        )


@dataclass
class BenchmarkResult:
    """Benchmark outcome: the scheme, its samples, and metrics keyed by backend."""

    scheme: str
    samples: list[Path | SampleInput]
    metrics: dict[str, BackendMetrics] = field(default_factory=dict)


def run_benchmark(
    scheme_name: str,
    sample_paths: list[Path | SampleInput],
    backends: list[str],
    *,
    provider: str | None = None,
    repeat: int = 1,
    cache_root: Path | None = None,
    force_reindex: bool = False,
) -> BenchmarkResult:
    """Type all samples with each backend, collecting timing and ST metrics.

    Each backend runs *repeat* times against the resolved scheme; wall time
    per run, exact/novel/failed ST counts (from the first successful run),
    failed run count, and peak RSS (``ru_maxrss``, where available) are
    recorded per backend.
    """
    cache = DatabaseCache(cache_root)
    resolved_provider = provider or cache.detect_provider(scheme_name) or "pubmlst"
    resolved_scheme_type = resolve_effective_scheme_type(
        cache, scheme_name, resolved_provider
    )
    cache.ensure_scheme(
        scheme_name,
        provider=resolved_provider,
        scheme_type=resolved_scheme_type,
    )
    result = BenchmarkResult(scheme=scheme_name, samples=sample_paths)

    repeats = max(1, repeat)
    for backend_name in backends:
        logger.info("Benchmarking backend: %s", backend_name)
        metrics = BackendMetrics(
            backend=backend_name,
            n_samples=len(sample_paths),
            n_repeats=repeats,
        )
        recorded_counts = False
        for run_index in range(repeats):
            t_wall_start = time.perf_counter()
            run_succeeded = True
            try:
                from gmlst.core import run_typing

                backend_results = run_typing(
                    sample_paths=sample_paths,
                    scheme_name=scheme_name,
                    backend=backend_name,
                    provider=resolved_provider,
                    scheme_type=resolved_scheme_type,
                    cache_root=cache_root,
                    force_reindex=force_reindex,
                )
            except Exception as exc:
                logger.error(
                    "Error running benchmark backend %s (run %d/%d): %s",
                    backend_name,
                    run_index + 1,
                    repeats,
                    exc,
                )
                metrics.n_failed_runs += 1
                backend_results = []
                run_succeeded = False
            elapsed = time.perf_counter() - t_wall_start
            metrics.repeat_wall_times.append(elapsed)
            metrics.total_wall_time += elapsed

            if not run_succeeded or recorded_counts:
                continue

            for st_result in backend_results:
                is_novel = bool(getattr(st_result, "is_novel", False))
                is_complete = bool(getattr(st_result, "is_complete", False))
                has_conflict = bool(
                    getattr(st_result, "has_conflicting_multicopy", False)
                )
                locus_calls = getattr(st_result, "locus_calls", None)
                has_loci = locus_calls is None or bool(locus_calls)
                if st_result.st is not None and not is_novel and not has_conflict:
                    metrics.n_exact_sts += 1
                elif (
                    has_loci
                    and is_complete
                    and not has_conflict
                    and (st_result.st is None or is_novel)
                ):
                    metrics.n_novel_sts += 1
                else:
                    metrics.n_failed += 1

            if len(backend_results) < len(sample_paths):
                metrics.n_failed += len(sample_paths) - len(backend_results)
            recorded_counts = True

        if not recorded_counts:
            metrics.n_failed = len(sample_paths)

        try:
            ru = resource.getrusage(resource.RUSAGE_SELF)
            divisor = 1024 * 1024 if sys.platform == "darwin" else 1024
            metrics.peak_memory_mb = ru.ru_maxrss / divisor
        except AttributeError:
            # resource.getrusage not available on Windows
            pass

        result.metrics[backend_name] = metrics

    return result


def print_report(result: BenchmarkResult) -> None:
    """Echo the human-readable benchmark report to stdout."""
    click.echo(render_report(result), nl=False)


def render_report(result: BenchmarkResult) -> str:
    """Render the benchmark report as a fixed-width text table."""
    lines = [
        f"\n{'=' * 70}",
        f"Benchmark results — scheme: {result.scheme}",
        f"Samples tested: {len(result.samples)}",
        f"{'=' * 70}",
        (
            f"{'Backend':<12} {'Avg(s)':>8} {'Std(s)':>8} {'ms/sample':>10} "
            f"{'ExactST':>8} {'Novel':>6} {'Failed':>6} {'FailRun':>7} {'Mem(MB)':>8}"
        ),
        "-" * 70,
    ]
    for _backend_name, metrics in sorted(result.metrics.items()):
        ms_per = metrics.avg_time_per_sample * 1000
        lines.append(
            f"{metrics.backend:<12} {metrics.avg_time_per_run:>8.2f} "
            f"{metrics.std_time_per_run:>8.2f} {ms_per:>10.1f} "
            f"{metrics.n_exact_sts:>8} {metrics.n_novel_sts:>6} "
            f"{metrics.n_failed:>6} {metrics.n_failed_runs:>7} "
            f"{metrics.peak_memory_mb:>8.1f}"
        )
    lines.append(f"{'=' * 70}\n")
    return "\n".join(lines)


def to_tsv(result: BenchmarkResult) -> str:
    """Render benchmark metrics as a TSV table (one row per backend)."""
    lines = [
        "\t".join(
            [
                "backend",
                "total_time_s",
                "avg_time_s",
                "std_time_s",
                "ms_per_sample",
                "n_repeats",
                "n_exact_st",
                "n_novel_st",
                "n_failed",
                "n_failed_runs",
                "peak_mem_mb",
                "success_rate",
            ]
        )
    ]
    for _backend_name, metrics in sorted(result.metrics.items()):
        lines.append(
            "\t".join(
                [
                    metrics.backend,
                    f"{metrics.total_wall_time:.3f}",
                    f"{metrics.avg_time_per_run:.3f}",
                    f"{metrics.std_time_per_run:.3f}",
                    f"{metrics.avg_time_per_sample * 1000:.1f}",
                    str(metrics.n_repeats),
                    str(metrics.n_exact_sts),
                    str(metrics.n_novel_sts),
                    str(metrics.n_failed),
                    str(metrics.n_failed_runs),
                    f"{metrics.peak_memory_mb:.1f}",
                    f"{metrics.success_rate:.3f}",
                ]
            )
        )
    return "\n".join(lines)


def to_json(result: BenchmarkResult) -> str:
    """Render benchmark metrics as an indented, schema-versioned JSON document."""
    payload = {
        "scheme": result.scheme,
        "n_samples": len(result.samples),
        "metrics": {
            backend: {
                "backend": metric.backend,
                "total_time_s": metric.total_wall_time,
                "avg_time_s": metric.avg_time_per_run,
                "std_time_s": metric.std_time_per_run,
                "ms_per_sample": metric.avg_time_per_sample * 1000,
                "n_repeats": metric.n_repeats,
                "n_exact_st": metric.n_exact_sts,
                "n_novel_st": metric.n_novel_sts,
                "n_failed": metric.n_failed,
                "n_failed_runs": metric.n_failed_runs,
                "peak_mem_mb": metric.peak_memory_mb,
                "success_rate": metric.success_rate,
            }
            for backend, metric in sorted(result.metrics.items())
        },
    }
    return json.dumps({"schema_version": BENCHMARK_V1, "data": payload}, indent=2)


def _index_results_by_sample_id(results: list[Any], *, label: str) -> dict[str, Any]:
    indexed: dict[str, Any] = {}
    for result in results:
        sample_id = str(result.sample_id)
        if sample_id in indexed:
            raise ValueError(
                f"Duplicate sample_id '{sample_id}' in cgmlst-gate {label} results"
            )
        indexed[sample_id] = result
    return indexed


def run_cgmlst_gate(
    *,
    scheme_name: str,
    sample_paths: list[Path | SampleInput],
    backend: str,
    provider: str | None = None,
    cache_root: Path | None = None,
    force_reindex: bool = False,
) -> dict[str, Any]:
    """Run cgMLST typing with the prefilter on and off and diff the outcomes.

    Returns a gate payload (scheme, backend, sample count, mismatch count,
    and per-sample details with differing STs/loci). A sample counts as a
    mismatch when it is missing from either run, its ST differs, or any
    locus call differs.
    """
    from gmlst.core import run_typing

    cache = DatabaseCache(cache_root)
    resolved_provider = (
        provider
        or cache.detect_provider(scheme_name, prefer_type="cgmlst")
        or "pubmlst"
    )

    on_results = run_typing(
        sample_paths=sample_paths,
        scheme_name=scheme_name,
        backend=backend,
        provider=resolved_provider,
        scheme_type="cgmlst",
        cache_root=cache_root,
        force_reindex=force_reindex,
        prefilter_enabled=True,
    )
    off_results = run_typing(
        sample_paths=sample_paths,
        scheme_name=scheme_name,
        backend=backend,
        provider=resolved_provider,
        scheme_type="cgmlst",
        cache_root=cache_root,
        force_reindex=force_reindex,
        prefilter_enabled=False,
    )
    by_sample_on = _index_results_by_sample_id(on_results, label="prefilter-on")
    by_sample_off = _index_results_by_sample_id(off_results, label="prefilter-off")
    sample_ids = sorted(set(by_sample_on) | set(by_sample_off))

    mismatches: list[str] = []
    mismatch_details: list[dict[str, Any]] = []
    for sample_id in sample_ids:
        result_on = by_sample_on.get(sample_id)
        result_off = by_sample_off.get(sample_id)
        if result_on is None or result_off is None:
            mismatches.append(sample_id)
            mismatch_details.append(
                {
                    "sample_id": sample_id,
                    "st_on": None if result_on is None else result_on.st,
                    "st_off": None if result_off is None else result_off.st,
                    "differing_loci": [{"locus": "*missing*", "on": "", "off": ""}],
                }
            )
            continue
        differing_loci = _diff_loci(result_on, result_off)
        if result_on.st != result_off.st or differing_loci:
            mismatches.append(sample_id)
            mismatch_details.append(
                {
                    "sample_id": sample_id,
                    "st_on": result_on.st,
                    "st_off": result_off.st,
                    "differing_loci": differing_loci,
                }
            )

    return {
        "mode": "cgmlst-gate",
        "scheme": scheme_name,
        "backend": backend,
        "n_samples": len(sample_ids),
        "mismatch_count": len(mismatches),
        "mismatches": mismatches,
        "mismatch_details": mismatch_details,
    }


def _locus_call_signature(
    call: Any,
) -> tuple[str, str | None, bool, tuple[str, ...]]:
    if call is None:
        return ("", None, False, ())
    allele_id = str(getattr(call, "allele_id", "") or "")
    raw_call_type = getattr(call, "call_type", None)
    call_type = str(raw_call_type) if raw_call_type is not None else None
    multiple_hits = bool(getattr(call, "multiple_hits", False))
    raw_allele_ids = getattr(call, "allele_ids", None) or ()
    allele_ids = tuple(sorted(str(item) for item in raw_allele_ids))
    return (allele_id, call_type, multiple_hits, allele_ids)


def _format_locus_call(
    signature: tuple[str, str | None, bool, tuple[str, ...]],
    *,
    include_allele_ids: bool = False,
) -> str:
    allele_id, call_type, multiple_hits, allele_ids = signature
    base = ",".join(allele_ids) if multiple_hits and allele_ids else allele_id
    qualifiers: list[str] = []
    if call_type is not None:
        qualifiers.append(call_type)
    if multiple_hits:
        qualifiers.append("multiple_hits")
    if include_allele_ids and allele_ids and not multiple_hits:
        qualifiers.append(f"allele_ids={','.join(allele_ids)}")
    if qualifiers:
        suffix = f"({', '.join(qualifiers)})"
        return f"{base} {suffix}" if base else suffix
    return base


def _diff_loci(result_on: Any, result_off: Any) -> list[dict[str, str]]:
    on_calls = result_on.locus_calls
    off_calls = result_off.locus_calls
    diffs: list[dict[str, str]] = []
    for locus in sorted(set(on_calls) | set(off_calls)):
        sig_on = _locus_call_signature(on_calls.get(locus))
        sig_off = _locus_call_signature(off_calls.get(locus))
        if sig_on != sig_off:
            on_value = _format_locus_call(sig_on)
            off_value = _format_locus_call(sig_off)
            if on_value == off_value:
                on_value = _format_locus_call(sig_on, include_allele_ids=True)
                off_value = _format_locus_call(sig_off, include_allele_ids=True)
            diffs.append({"locus": locus, "on": on_value, "off": off_value})
    return diffs


def _render_cgmlst_gate_tsv(gate_result: dict[str, Any]) -> str:
    rows = [
        {
            "mode": "cgmlst-gate",
            "scheme": str(gate_result.get("scheme", "")),
            "backend": str(gate_result.get("backend", "")),
            "n_samples": str(gate_result.get("n_samples", "")),
            "mismatch_count": str(gate_result.get("mismatch_count", "")),
            "mismatches": ",".join(gate_result.get("mismatches", [])),
            "mismatch_details": json.dumps(gate_result.get("mismatch_details", [])),
        }
    ]
    columns = [
        "mode",
        "scheme",
        "backend",
        "n_samples",
        "mismatch_count",
        "mismatches",
        "mismatch_details",
    ]
    return render_delimited_rows(rows, columns, "\t")
