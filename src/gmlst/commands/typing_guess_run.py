"""Unattended mixed-species typing runner behind ``--guess``."""

from __future__ import annotations

import dataclasses
import json
import zlib
from contextlib import ExitStack
from pathlib import Path
from typing import Any

from gmlst.calling.st_lookup import STResult
from gmlst.commands.common import err_console, status_console
from gmlst.commands.typing_fastq import temp_root_from_output
from gmlst.commands.typing_options import TypingOptions
from gmlst.commands.typing_output import emit_final_typing_output
from gmlst.commands.typing_scheme import effective_scheme_type, resolve_scheme_type
from gmlst.core import species_id
from gmlst.utils import temp_dir


def _validate_guess_output_path(output: Path | None) -> bool:
    """Return True if *output* is usable, else print a clear error and return False."""
    if output is None:
        return True
    if output.exists() and output.is_dir():
        err_console.print(f"[red]Error:[/red] Output path '{output}' is a directory.")
        return False
    parent = output.resolve().parent
    if not parent.exists():
        err_console.print(
            f"[red]Error:[/red] Output directory '{output.parent}' does not exist."
        )
        return False
    if not parent.is_dir():
        err_console.print(
            f"[red]Error:[/red] Output parent '{output.parent}' is not a directory."
        )
        return False
    return True


def _load_guess_fingerprints(path: Path) -> dict[str, Any] | None:
    """Load *path* safely, reporting corruption/I/O errors without a traceback."""
    try:
        payload = species_id.load_fingerprints(path)
    except (OSError, json.JSONDecodeError, zlib.error, UnicodeDecodeError) as exc:
        err_console.print(
            f"[red]Error:[/red] Species fingerprint database '{path}' is corrupt or "
            f"unreadable ({exc}). Rebuild it with: gmlst scheme update-fingerprints"
        )
        return None
    if not isinstance(payload, dict):
        err_console.print(
            f"[red]Error:[/red] Species fingerprint database '{path}' is invalid. "
            "Rebuild it with: gmlst scheme update-fingerprints"
        )
        return None
    return payload


def _merge_cds_coordinate_files(source_paths: list[Path], destination: Path) -> None:
    """Merge per-route CDS coordinate TSVs into *destination* with one header."""
    existing_sources = [path for path in source_paths if path.is_file()]
    if not existing_sources:
        return
    destination.parent.mkdir(parents=True, exist_ok=True)
    header_written = False
    with destination.open("w", encoding="utf-8") as out_handle:
        for src in existing_sources:
            with src.open("r", encoding="utf-8") as in_handle:
                for line_idx, line in enumerate(in_handle):
                    if line_idx == 0:
                        if not header_written:
                            out_handle.write(line)
                            header_written = True
                        continue
                    out_handle.write(line)


def _run_guess_typing(
    *,
    mode: str,
    samples: tuple[Path, ...],
    backend: str | None,
    cgmlst_mode: str,
    min_id: float,
    min_cov: float,
    min_depth: float,
    min_join_overlap: int,
    minscore: float,
    fmt: str,
    output: Path | None,
    cache_dir: Path | None,
    force_reindex: bool,
    no_header: bool,
    threads: int,
    max_workers: int,
    count_same_copy: bool,
    quiet: bool,
    detail: bool,
    call_policy: str = "default",
    chew_cds_gate: bool = True,
    prefilter_enabled: bool = True,
    prefilter_k: int = 31,
    prefilter_top_n: int = 20,
    prefilter_min_loci_fraction: float = 0.3,
    cds_coordinates_out: Path | None = None,
) -> int:
    """Type a mixed-species batch unattended (--guess).

    Detects each assembly's species, picks one scheme per organism
    (preference list → lone cached candidate → natural order), downloads
    missing schemes without asking, and runs the typing engine once per
    scheme group. Skipped samples are reported on stderr; the exit code
    is 0 when at least one sample typed, 1 otherwise.
    """
    # Resolved through gmlst.commands.typing at call time: that module
    # imports this one, and tests patch run_typing/DatabaseCache there.
    from gmlst.commands import typing as typing_cmd
    from gmlst.commands.scheme_common import build_fingerprints_with_progress
    from gmlst.commands.typing_guess import resolve_guess_routes
    from gmlst.commands.typing_output import (
        announce_stream_output_written,
        close_stream_output,
        emit_streamed_result,
        open_stream_output,
        stream_header_if_needed,
    )
    from gmlst.commands.typing_species import _scheme_types_for_mode
    from gmlst.database.scheme_prefs import load_scheme_preferences

    _, output_policy = typing_cmd._normalize_call_policy(call_policy, mode)
    if threads < 1:
        err_console.print("[red]Error:[/red] --threads must be >= 1.")
        return 1
    if cds_coordinates_out is not None and max_workers > 1:
        err_console.print(
            "[red]Error:[/red] --cds-coordinates-out does not support -j/--jobs > 1."
        )
        return 1
    if (
        cds_coordinates_out is not None
        and cds_coordinates_out.exists()
        and cds_coordinates_out.is_dir()
    ):
        err_console.print(
            f"[red]Error:[/red] CDS coordinates path '{cds_coordinates_out}' "
            "is a directory."
        )
        return 1
    if not _validate_guess_output_path(output):
        return 1

    cache = typing_cmd.DatabaseCache(cache_dir)
    fingerprints_file = species_id.fingerprints_path(cache)
    payload: dict[str, Any] | None = None
    if fingerprints_file.exists():
        candidate = _load_guess_fingerprints(fingerprints_file)
        if candidate is None:
            return 1
        if species_id.is_compatible_fingerprints(candidate):
            payload = candidate
        else:
            status_console.print(
                "[yellow]guess:[/yellow] fingerprint database is outdated; "
                "using the bundled database"
            )
    if payload is None:
        bundled = species_id.bundled_fingerprints_path()
        if bundled is not None:
            bundled_payload = _load_guess_fingerprints(bundled)
            if bundled_payload is None:
                return 1
            if species_id.is_compatible_fingerprints(bundled_payload):
                payload = bundled_payload
    if payload is None:
        status_console.print("[yellow]guess:[/yellow] building fingerprint database…")
        built, _counts = build_fingerprints_with_progress(cache)
        if not species_id.is_compatible_fingerprints(built):
            err_console.print(
                "[red]Error:[/red] built fingerprint database has an "
                "unexpected format; rebuild it with: "
                "gmlst scheme update-fingerprints"
            )
            return 1
        payload = built
        species_id.save_fingerprints(payload, fingerprints_file)

    type_set, _type_label = _scheme_types_for_mode(mode)
    plan = resolve_guess_routes(
        samples,
        type_set=type_set,
        cache=cache,
        fingerprints=payload,
        preferences=load_scheme_preferences(),
    )

    skipped: list[tuple[Path, str]] = list(plan.skipped)
    for sample, reason in plan.skipped:
        err_console.print(f"[yellow]skip:[/yellow] {sample.name}: {reason}")

    if not plan.routes:
        err_console.print("[red]Error:[/red] no samples resolved to a scheme.")
        return 1

    options = TypingOptions(
        mode=mode,
        backend=backend,
        cgmlst_mode=cgmlst_mode,
        min_id=min_id,
        min_cov=min_cov,
        min_depth=min_depth,
        min_join_overlap=min_join_overlap,
        minscore=minscore,
        fmt=fmt,
        cache_dir=cache_dir,
        force_reindex=force_reindex,
        no_header=no_header,
        threads=threads,
        max_workers=max_workers,
        count_same_copy=count_same_copy,
        quiet=quiet,
        detail=detail,
        call_policy=call_policy,
        chew_cds_gate=chew_cds_gate,
        prefilter_enabled=prefilter_enabled,
        prefilter_k=prefilter_k,
        prefilter_top_n=prefilter_top_n,
        prefilter_min_loci_fraction=prefilter_min_loci_fraction,
        cds_coordinates_out=cds_coordinates_out,
    )

    results_by_route: dict[tuple[str, str], list[STResult]] = {}
    route_cds_files: list[Path] = []
    with ExitStack() as stack:
        stack.enter_context(temp_root_from_output(output))
        cds_tmp_dir = (
            stack.enter_context(temp_dir("gmlst_guess_cds_"))
            if cds_coordinates_out is not None and len(plan.routes) > 1
            else None
        )
        for route_idx, route in enumerate(plan.routes):
            route_key = (route.scheme, route.provider)
            status_console.print(
                f"[guess] {route.scheme}: {len(route.samples)} sample(s)"
            )
            sink: list[STResult] = []
            route_options = options
            route_cds_path: Path | None = None
            if cds_tmp_dir is not None:
                route_cds_path = cds_tmp_dir / f"route_{route_idx}.tsv"
                route_options = dataclasses.replace(
                    options, cds_coordinates_out=route_cds_path
                )
            try:
                route_options.run_scheme(
                    samples=tuple(route.samples),
                    scheme=route.scheme,
                    provider=route.provider,
                    result_sink=sink,
                )
            except (SystemExit, Exception) as exc:
                reason = (
                    f"typing failed for {route.scheme} (exit {exc.code})"
                    if isinstance(exc, SystemExit)
                    else f"typing failed for {route.scheme}: {exc}"
                )
                for sample in route.samples:
                    err_console.print(f"[yellow]skip:[/yellow] {sample.name}: {reason}")
                    skipped.append((sample, reason))
                results_by_route[route_key] = []
                continue
            results_by_route[route_key] = sink
            if route_cds_path is not None:
                route_cds_files.append(route_cds_path)

        if cds_coordinates_out is not None and route_cds_files:
            try:
                _merge_cds_coordinate_files(route_cds_files, cds_coordinates_out)
            except OSError as exc:
                err_console.print(
                    f"[red]Error:[/red] Could not write CDS coordinates to "
                    f"'{cds_coordinates_out}': {exc}"
                )
                return 1

    active_routes = [
        route
        for route in plan.routes
        if results_by_route.get((route.scheme, route.provider))
    ]
    typed = sum(len(rows) for rows in results_by_route.values())

    if fmt == "json":
        try:
            emit_final_typing_output(
                results=[
                    r
                    for route in active_routes
                    for r in results_by_route[(route.scheme, route.provider)]
                ],
                fmt=fmt,
                output=output,
                emit_output_json_fn=typing_cmd._emit_typing_results_json,
            )
        except OSError as exc:
            err_console.print(
                f"[red]Error:[/red] Could not write output to '{output}': {exc}"
            )
            return 1
    elif fmt in {"tsv", "pretty"} and active_routes:
        try:
            stream_file = open_stream_output(fmt=fmt, output=output)
        except OSError as exc:
            err_console.print(
                f"[red]Error:[/red] Could not open output file '{output}': {exc}"
            )
            return 1
        try:
            for route in active_routes:
                route_key = (route.scheme, route.provider)
                resolved_type = resolve_scheme_type(cache, route.scheme, route.provider)
                ensure_scheme_type = effective_scheme_type(
                    mode=mode, resolved_type=resolved_type
                )
                scheme_obj = cache.ensure_scheme(
                    route.scheme,
                    provider=route.provider,
                    scheme_type=ensure_scheme_type,
                )
                if fmt == "tsv":
                    stream_header_if_needed(
                        fmt=fmt,
                        no_header=no_header,
                        loci=scheme_obj.loci,
                        stream_file=stream_file,
                    )
                for result in results_by_route[route_key]:
                    emit_streamed_result(
                        result=result,
                        fmt=fmt,
                        loci=scheme_obj.loci,
                        count_same_copy=count_same_copy,
                        call_policy=output_policy,
                        format_st_for_tsv_fn=typing_cmd._format_st_for_tsv,
                        format_tsv_row_fn=typing_cmd._format_tsv_row,
                        stream_file=stream_file,
                        detail=detail,
                    )
            announce_stream_output_written(output=output)
        finally:
            close_stream_output(stream_file)

    status_console.print(
        f"[guess] typed {typed} sample(s) across {len(active_routes)} scheme(s); "
        f"skipped {len(skipped)}"
    )
    return 0 if typed > 0 else 1
