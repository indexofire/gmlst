"""tgmlst (scheme-free) typing runner behind ``gmlst typing tgmlst``."""

from __future__ import annotations

import json
import math
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import click
from rich.progress import (
    BarColumn,
    MofNCompleteColumn,
    Progress,
    SpinnerColumn,
    TaskID,
    TaskProgressColumn,
    TextColumn,
    TimeElapsedColumn,
)

from gmlst.commands.common import (
    HELP_SETTINGS,
    emit_output_text,
    err_console,
    status_console,
)
from gmlst.commands.typing_fastq import prepare_sample_paths_for_pairing
from gmlst.commands.typing_schemefree_exit import (
    count_errors_by_stage,
    schemefree_exit_decision,
)
from gmlst.genbank_io import ensure_fasta_samples
from gmlst.readers.sample import SampleInput
from gmlst.schema_versions import TGMLST_PROFILES_V1, TGMLST_STATS_V1
from gmlst.schemefree import (
    SchemaFreeConfig,
    SchemeFreeTyper,
    profiles_to_tsv,
    write_error_report_json,
    write_summary_report_json,
)
from gmlst.utils import setup_logging


def _strip_locus_prefix(locus: str, token: str) -> str:
    prefix = f"{locus}_"
    if token.startswith(prefix):
        suffix = token[len(prefix) :]
        if suffix.isdigit() or (suffix.endswith("*") and suffix[:-1].isdigit()):
            return suffix
    return token


def _normalize_allele_call(locus: str, call: object) -> str:
    """Normalize one allele call to the schemefree JSON string form.

    Mirrors ``gmlst.schemefree.io_handler._normalize_allele_call`` so the
    CLI can build the JSON payload in memory without a dumps/loads
    round-trip through the engine module.
    """
    if call is None:
        return "0"
    if isinstance(call, int):
        return str(call)

    call_str = str(call).strip()
    if call_str in {"", "-"}:
        return "0"
    if call_str.isdigit():
        return call_str

    if "," in call_str:
        parts = [
            _strip_locus_prefix(locus, part.strip()) for part in call_str.split(",")
        ]
        return ",".join(parts)

    return _strip_locus_prefix(locus, call_str)


def _normalize_profile_dicts(
    profile_dicts: list[dict[str, object]],
) -> list[dict[str, object]]:
    """Apply the schemefree ``profiles_to_json`` normalization in memory.

    Equivalence is locked by ``test_typing_serialization_round_trip``.
    """
    normalized: list[dict[str, object]] = []
    for profile in profile_dicts:
        profile_copy = dict(profile)
        calls_map = profile_copy.get("profile")
        if isinstance(calls_map, dict):
            profile_copy["profile"] = {
                locus: _normalize_allele_call(locus, call)
                for locus, call in calls_map.items()
            }
        normalized.append(profile_copy)
    return normalized


def _make_tgmlst_progress(quiet: bool) -> Progress | None:
    if quiet:
        return None
    return Progress(
        SpinnerColumn(),
        TextColumn("[progress.description]{task.description}"),
        BarColumn(),
        MofNCompleteColumn(),
        TaskProgressColumn(),
        TimeElapsedColumn(),
        transient=False,
        console=status_console,
        redirect_stdout=False,
    )


def _format_pretty_profiles(profiles: list[Any], total_loci: int) -> str:
    lines: list[str] = []
    for p in profiles:
        if total_loci > 0:
            pct = 100.0 * p.loci_count / total_loci
            lines.append(
                f"{p.sample_id}: scheme=tgmlst loci={p.loci_count}/{total_loci} "
                f"({pct:.1f}%)"
            )
        else:
            lines.append(f"{p.sample_id}: {p.loci_count} loci")
    return "\n".join(lines)


def _validate_positive_timeout(
    ctx: click.Context, param: click.Parameter, value: float | None
) -> float | None:
    if value is not None and (not math.isfinite(value) or value <= 0):
        raise click.BadParameter("must be > 0.", ctx=ctx, param=param)
    return value


def _validate_output_target(path: Path | None, label: str) -> None:
    """Exit cleanly when *path* points to an existing directory or file-parent."""
    if path is None:
        return
    if path.exists() and path.is_dir():
        err_console.print(f"[red]Error:[/red] {label} '{path}' is a directory.")
        sys.exit(1)
    if path.parent.exists() and not path.parent.is_dir():
        err_console.print(
            f"[red]Error:[/red] Parent of {label.lower()} '{path}' is not a directory."
        )
        sys.exit(1)


def _run_schemefree_typing(
    samples: Sequence[Path | SampleInput],
    hash_strategy: str,
    fmt: str,
    output: Path | None,
    no_header: bool,
    save_scheme_path: Path | None,
    load_scheme_path: Path | None,
    show_stats: bool,
    max_workers: int | None,
    threads: int | None,
    assemble_timeout: float | None,
    error_report_path: Path | None,
    fail_on_error: bool,
    summary_report_path: Path | None,
    *,
    min_id: float = 95.0,
    min_cov: float = 0.80,
    min_presence: float = 0.95,
    prediction_mode: str = "auto",
    cluster_mode: str = "fast",
    freeze_loci: bool = False,
    quiet: bool = False,
) -> int:
    if freeze_loci and load_scheme_path is None:
        err_console.print("[red]Error:[/red] --freeze-loci requires --load-scheme.")
        sys.exit(1)
    if max_workers is not None and max_workers < 1:
        err_console.print("[red]Error:[/red] --jobs/--max-workers must be >= 1.")
        sys.exit(1)
    if threads is not None and threads < 1:
        err_console.print("[red]Error:[/red] --threads must be >= 1.")
        sys.exit(1)
    if assemble_timeout is not None and (
        not math.isfinite(assemble_timeout) or assemble_timeout <= 0
    ):
        err_console.print("[red]Error:[/red] --assemble-timeout must be > 0.")
        sys.exit(1)
    _validate_output_target(output, "Output path")
    _validate_output_target(save_scheme_path, "Scheme output path")
    _validate_output_target(error_report_path, "Error report path")
    _validate_output_target(summary_report_path, "Summary report path")

    config = SchemaFreeConfig()
    config.hash.strategy = hash_strategy
    config.clustering.min_seq_id = min_id / 100.0
    config.clustering.coverage = min_cov
    config.clustering.min_presence = min_presence
    config.clustering.method = cluster_mode
    config.clustering.freeze_loci = freeze_loci
    config.gene_prediction.mode = prediction_mode

    if max_workers is None and threads is not None:
        max_workers = threads
    if max_workers is not None:
        config.assembly.max_parallel_samples = max_workers
    if threads is not None:
        effective_threads = threads
        if max_workers is not None and threads == 1 and max_workers > 1:
            effective_threads = max_workers
        config.clustering.threads = str(effective_threads)
    elif max_workers is not None:
        config.clustering.threads = str(max_workers)
    if assemble_timeout is not None:
        config.assembly.assemble_timeout_sec = assemble_timeout

    try:
        typer = SchemeFreeTyper(config)
    except (ImportError, ValueError) as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        sys.exit(1)

    if load_scheme_path:
        try:
            typer.load_scheme(load_scheme_path)
        except Exception as exc:
            err_console.print(
                f"[red]Error:[/red] Failed to load scheme from "
                f"'{load_scheme_path}': {exc}"
            )
            sys.exit(1)

    try:
        prepared: list[Path | SampleInput] = (
            prepare_sample_paths_for_pairing(
                tuple(p for p in samples if isinstance(p, Path))
            )
            if all(isinstance(p, Path) for p in samples)
            else list(samples)
        )
    except ValueError as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        sys.exit(1)
    progress = _make_tgmlst_progress(quiet or len(prepared) <= 1)
    try:
        if progress is not None:
            stage_tasks: dict[str, TaskID] = {}
            workers = config.assembly.max_parallel_samples
            stage_labels = {
                "prediction": f"Predicting genes ({workers}w)",
                "clustering": f"Clustering loci ({cluster_mode})",
                "typing": "Hashing alleles",
            }

            def _on_progress(stage: str, completed: int, total: int) -> None:
                task_id = stage_tasks.get(stage)
                if task_id is None:
                    task_id = progress.add_task(
                        stage_labels.get(stage, stage), total=max(1, total)
                    )
                    stage_tasks[stage] = task_id
                progress.update(task_id, completed=completed, total=max(1, total))

            with progress:
                profiles = typer.type_sample_files(prepared, on_progress=_on_progress)
        else:
            profiles = typer.type_sample_files(prepared)
    except (
        ValueError,
        RuntimeError,
        OSError,
        ImportError,
        subprocess.SubprocessError,
    ) as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        sys.exit(1)

    if save_scheme_path:
        if not profiles:
            status_console.print(
                "[yellow]Schemefree warning:[/yellow] Skipping --save-scheme "
                f"('{save_scheme_path}') because no samples were typed."
            )
        else:
            try:
                typer.export_scheme(save_scheme_path)
            except OSError as exc:
                err_console.print(
                    f"[red]Error:[/red] Failed to save scheme to "
                    f"'{save_scheme_path}': {exc}"
                )
                sys.exit(1)

    total_loci = int(typer.last_run_stats.get("loci_discovered", 0))
    if fmt == "pretty":
        output_text = _format_pretty_profiles(profiles, total_loci)
    else:
        profile_dicts = [p.to_dict() for p in profiles]
        if fmt == "json":
            # Wrap at the CLI boundary: schemefree io_handler stays a pure engine.
            output_text = json.dumps(
                {
                    "schema_version": TGMLST_PROFILES_V1,
                    "data": _normalize_profile_dicts(profile_dicts),
                },
                indent=2,
            )
        else:
            output_text = profiles_to_tsv(profile_dicts, include_header=not no_header)

    try:
        if output is not None:
            output.parent.mkdir(parents=True, exist_ok=True)
        wrote_file = emit_output_text(output_text, output)
    except OSError as exc:
        err_console.print(
            f"[red]Error:[/red] Failed to write output to '{output}': {exc}"
        )
        sys.exit(1)
    if wrote_file and output is not None:
        status_console.print(f"Results written to [cyan]{output}[/cyan]")

    if error_report_path:
        try:
            write_error_report_json(error_report_path, typer.last_run_errors)
        except OSError as exc:
            err_console.print(
                f"[red]Error:[/red] Failed to write error report to "
                f"'{error_report_path}': {exc}"
            )
            sys.exit(1)
        status_console.print(
            f"Schemefree errors written to [cyan]{error_report_path}[/cyan]"
        )

    if typer.last_run_errors:
        failed_count = len(typer.last_run_errors)
        status_console.print(
            f"[yellow]Schemefree warning:[/yellow] {failed_count} sample(s) failed."
        )

    if show_stats:
        # Stats go to stderr so stdout carries exactly one parseable document.
        stats_envelope = {
            "schema_version": TGMLST_STATS_V1,
            "data": typer.last_run_stats,
        }
        click.echo(json.dumps(stats_envelope, indent=2), err=True)

    exit_code, exit_reason, primary_failed_stage = schemefree_exit_decision(
        success_count=len(profiles),
        failed_count=len(typer.last_run_errors),
        errors=typer.last_run_errors,
        fail_on_error=fail_on_error,
    )

    if summary_report_path:
        summary_payload = {
            **typer.last_run_stats,
            "exit_code": exit_code,
            "exit_reason": exit_reason,
            "primary_failed_stage": primary_failed_stage,
            "failed_by_stage": count_errors_by_stage(typer.last_run_errors),
        }
        try:
            write_summary_report_json(summary_report_path, summary_payload)
        except OSError as exc:
            err_console.print(
                f"[red]Error:[/red] Failed to write summary report to "
                f"'{summary_report_path}': {exc}"
            )
            sys.exit(1)
        status_console.print(
            f"Schemefree summary written to [cyan]{summary_report_path}[/cyan]"
        )

    return exit_code


@click.command("tgmlst", context_settings=HELP_SETTINGS, no_args_is_help=True)
@click.argument(
    "samples",
    nargs=-1,
    type=click.Path(exists=True, path_type=Path),
    required=True,
)
@click.option(
    "--min-id",
    default=95.0,
    show_default=True,
    type=click.FloatRange(min=50.0, max=100.0),
    help="Minimum percent identity for locus clustering.",
)
@click.option(
    "--min-cov",
    default=0.80,
    show_default=True,
    type=click.FloatRange(min=0.1, max=1.0),
    help="Minimum sequence coverage (0-1) for locus clustering.",
)
@click.option(
    "--min-presence",
    default=0.95,
    show_default=True,
    type=click.FloatRange(min=0.0, max=1.0),
    help=(
        "Minimum fraction of samples carrying a locus to retain it when >=3 "
        "samples are typed (0 keeps all pan-genome loci)."
    ),
)
@click.option(
    "--prediction-mode",
    default="auto",
    show_default=True,
    type=click.Choice(["auto", "single", "meta"], case_sensitive=False),
    help="Pyrodigal gene prediction mode (auto uses shared single-genome model).",
)
@click.option(
    "--cluster-mode",
    default="fast",
    show_default=True,
    type=click.Choice(["fast", "sensitive"], case_sensitive=False),
    help="MMseqs2 clustering mode (fast=linclust, sensitive=cluster).",
)
@click.option(
    "--format",
    "fmt",
    default="tsv",
    show_default=True,
    type=click.Choice(["tsv", "json", "pretty"]),
    help="Output format.",
)
@click.option(
    "--output", "-o", type=click.Path(path_type=Path), help="Write output to file."
)
@click.option("--no-header", is_flag=True, help="Suppress TSV header line")
@click.option("--quiet", "-q", is_flag=True, help="Suppress non-error logging.")
@click.option(
    "--hash-strategy",
    default="safe",
    show_default=True,
    type=click.Choice(
        ["safe", "fast", "ultra", "strict", "blast"], case_sensitive=False
    ),
    help="Hash strategy for allele identification.",
)
@click.option(
    "--save-scheme",
    "save_scheme",
    type=click.Path(path_type=Path),
    help="Write discovered schemefree scheme JSON.",
)
@click.option(
    "--schemefree-save-scheme",
    "save_scheme",
    type=click.Path(path_type=Path),
    hidden=True,
)
@click.option(
    "--load-scheme",
    "load_scheme",
    type=click.Path(exists=True, path_type=Path),
    help="Load an existing schemefree scheme JSON before typing.",
)
@click.option(
    "--schemefree-load-scheme",
    "load_scheme",
    type=click.Path(exists=True, path_type=Path),
    hidden=True,
)
@click.option(
    "--freeze-loci",
    "freeze_loci",
    is_flag=True,
    help=(
        "Do not create new loci for unanchored clusters when --load-scheme is active."
    ),
)
@click.option(
    "--schemefree-freeze-loci",
    "freeze_loci",
    is_flag=True,
    hidden=True,
)
@click.option(
    "--stats",
    "show_stats",
    is_flag=True,
    help="Print pipeline run stats to stderr.",
)
@click.option("--schemefree-stats", "show_stats", is_flag=True, hidden=True)
@click.option(
    "-j",
    "--jobs",
    "max_workers",
    type=click.IntRange(min=1),
    default=None,
    help="Number of samples to process in parallel (default: 1, or -t if set).",
)
@click.option("--max-workers", "max_workers", type=click.IntRange(min=1), hidden=True)
@click.option(
    "--schemefree-max-workers",
    "max_workers",
    type=click.IntRange(min=1),
    hidden=True,
)
@click.option(
    "--threads",
    "threads",
    "-t",
    type=click.IntRange(min=1),
    default=1,
    show_default=True,
    help="Threads for MMseqs clustering / FASTQ assembly.",
)
@click.option(
    "--assemble-timeout",
    "assemble_timeout",
    type=float,
    callback=_validate_positive_timeout,
    help="Override schemefree assembly timeout seconds.",
)
@click.option(
    "--schemefree-assemble-timeout",
    "assemble_timeout",
    type=float,
    callback=_validate_positive_timeout,
    hidden=True,
)
@click.option(
    "--error-report",
    "error_report",
    type=click.Path(path_type=Path),
    help="Write per-sample schemefree errors to JSON.",
)
@click.option(
    "--schemefree-error-report",
    "error_report",
    type=click.Path(path_type=Path),
    hidden=True,
)
@click.option(
    "--fail-on-error",
    "fail_on_error",
    is_flag=True,
    help="Return non-zero if any schemefree sample fails.",
)
@click.option("--schemefree-fail-on-error", "fail_on_error", is_flag=True, hidden=True)
@click.option(
    "--summary-report",
    "summary_report",
    type=click.Path(path_type=Path),
    help="Write machine-readable schemefree run summary JSON.",
)
@click.option(
    "--schemefree-summary-report",
    "summary_report",
    type=click.Path(path_type=Path),
    hidden=True,
)
def cmd_typing_tgmlst(
    samples: tuple[Path, ...],
    min_id: float,
    min_cov: float,
    min_presence: float,
    prediction_mode: str,
    cluster_mode: str,
    fmt: str,
    output: Path | None,
    no_header: bool,
    quiet: bool,
    hash_strategy: str,
    save_scheme: Path | None,
    load_scheme: Path | None,
    freeze_loci: bool,
    show_stats: bool,
    max_workers: int | None,
    threads: int,
    assemble_timeout: float | None,
    error_report: Path | None,
    fail_on_error: bool,
    summary_report: Path | None,
) -> None:
    """Run scheme-free typing pipeline (tgMLST)."""
    if quiet:
        setup_logging(verbose=False, quiet=True)

    with ensure_fasta_samples(samples) as samples_fasta:
        exit_code = _run_schemefree_typing(
            samples=list(samples_fasta),
            hash_strategy=hash_strategy,
            fmt=fmt,
            output=output,
            no_header=no_header,
            save_scheme_path=save_scheme,
            load_scheme_path=load_scheme,
            show_stats=show_stats,
            max_workers=max_workers,
            threads=threads,
            assemble_timeout=assemble_timeout,
            error_report_path=error_report,
            fail_on_error=fail_on_error,
            summary_report_path=summary_report,
            min_id=min_id,
            min_cov=min_cov,
            min_presence=min_presence,
            prediction_mode=prediction_mode.lower(),
            cluster_mode=cluster_mode.lower(),
            freeze_loci=freeze_loci,
            quiet=quiet,
        )
    if exit_code != 0:
        sys.exit(exit_code)
