"""`gmlst visual` CLI — web app launcher and MST/matrix/heatmap export commands."""

from __future__ import annotations

import functools
import threading
import webbrowser
from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING, Any

import click

from gmlst.schema_versions import (
    VISUAL_COMPARE_V1,
    VISUAL_HEATMAP_V1,
    VISUAL_LOCUS_DIFF_V1,
    VISUAL_MATRIX_V1,
    VISUAL_MST_SUMMARY_V1,
    VISUAL_MST_V1,
)

if TYPE_CHECKING:
    from gmlst.visual.mst import MstMethod

HELP_SETTINGS = {"help_option_names": ["-h", "--help"]}
TABULAR_FORMATS = click.Choice(["json", "tsv", "table"], case_sensitive=False)
MST_FORMATS = click.Choice(
    ["json", "tsv", "table", "summary", "newick"], case_sensitive=False
)
EXPORT_SCHEMA_VERSION = "gmlst-visual-export-v1"
VALID_MST_METHODS: tuple[str, ...] = (
    "edmonds",
    "grapetree_v2",
    "grapetree_classic",
)

# Lazily resolved inside ``cmd_visual_web`` so importing this module does not
# pull in Flask; kept at module scope so tests can monkeypatch it directly.
create_visual_app: Callable[..., Any] | None = None


def _cli_catch_value_errors[**P, R](fn: Callable[P, R]) -> Callable[P, R]:
    """Decorator: convert builder ValueError to click.UsageError (no tracebacks)."""

    @functools.wraps(fn)
    def wrapper(*args: P.args, **kwargs: P.kwargs) -> R:
        try:
            return fn(*args, **kwargs)
        except ValueError as exc:
            raise click.UsageError(str(exc)) from exc

    return wrapper


@click.group(
    "visual",
    context_settings=HELP_SETTINGS,
    short_help="Interactive visualization tools.",
)
@click.option(
    "--force-large",
    is_flag=True,
    default=False,
    help="Bypass input scale limits.",
)
@click.pass_context
def visual_group(ctx: click.Context, force_large: bool) -> None:
    """Launch interactive visualization tools for MST/profile exploration."""
    ctx.ensure_object(dict)
    _ = force_large


@visual_group.command(
    "web",
    context_settings=HELP_SETTINGS,
    short_help="Start the local MST web app.",
)
@click.option("--host", default="127.0.0.1", show_default=True)
@click.option("--port", type=click.IntRange(1, 65535), default=8787, show_default=True)
@click.option("--open-browser", is_flag=True, help="Open browser automatically.")
def cmd_visual_web(host: str, port: int, open_browser: bool) -> None:
    """Run the local web UI for Grapetree-style MST visualization."""
    is_loopback = host.strip().lower() in ("127.0.0.1", "localhost", "::1", "[::1]")
    if not is_loopback:
        click.echo(
            click.style(
                f"WARNING: binding to {host} — the visual server has no "
                "authentication. Anyone on this network can submit data.",
                fg="yellow",
                bold=True,
            ),
            err=True,
        )
    app_factory = create_visual_app
    if app_factory is None:
        from gmlst.visual.app import create_visual_app as app_factory

    app = app_factory(
        title="gmlst visual web",
        enforce_host_allowlist=is_loopback,
    )
    url_host = (
        f"[{host}]"
        if ":" in host and not (host.startswith("[") and host.endswith("]"))
        else host
    )
    url = f"http://{url_host}:{port}"
    click.echo(f"Serving MST web app on {url}")
    browser_timer: threading.Timer | None = None
    if open_browser:
        browser_timer = threading.Timer(0.2, lambda: webbrowser.open(url))
        browser_timer.daemon = True
        browser_timer.start()
    try:
        app.run(host=host, port=port, threaded=True, use_reloader=False)
    finally:
        if browser_timer is not None:
            browser_timer.cancel()


@visual_group.command(
    "mst",
    context_settings=HELP_SETTINGS,
    short_help="Build MST data from profile TSV/CSV.",
)
@click.option(
    "--input",
    "input_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path, allow_dash=True),
    help="Profile TSV/CSV input file. Use '-' to read from stdin.",
)
@click.option(
    "--metadata",
    type=click.Path(exists=True, dir_okay=False, path_type=Path, allow_dash=True),
    help="Optional metadata TSV/CSV input file. Use '-' to read from stdin.",
)
@click.option(
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Write output to file.",
)
@click.option(
    "--format",
    "output_format",
    type=MST_FORMATS,
    default="json",
    show_default=True,
    help="Output format ('summary' emits a compact LLM-oriented digest).",
)
@click.option(
    "--include-missing/--no-include-missing",
    default=False,
    show_default=True,
    help="Count asymmetric missing-token mismatches.",
)
@click.option(
    "--multicopy-as-missing/--no-multicopy-as-missing",
    default=False,
    show_default=True,
    help="Treat comma-separated multicopy calls (e.g. 1,2) as missing (NIPH-like).",
)
@click.option(
    "--aggregate-profiles/--no-aggregate-profiles",
    default=True,
    show_default=True,
    help="Collapse duplicate profiles before tree building.",
)
@click.option(
    "--method",
    type=click.Choice(VALID_MST_METHODS, case_sensitive=False),
    default="grapetree_classic",
    show_default=True,
    help="MST algorithm method.",
)
@click.pass_context
@_cli_catch_value_errors
def cmd_visual_mst(
    ctx: click.Context,
    input_path: Path,
    metadata: Path | None,
    output_path: Path | None,
    output_format: str,
    include_missing: bool,
    multicopy_as_missing: bool,
    aggregate_profiles: bool,
    method: MstMethod,
) -> None:
    """Generate MST node/edge payload without starting the web server."""
    from gmlst.visual._cli_helpers import (
        emit_rows_by_format,
        emit_versioned_json_payload,
        is_force_large,
        maybe_validate_tsv_scale,
        read_input_text,
    )
    from gmlst.visual.mst import build_mst_from_tsv
    from gmlst.visual.mst_shared import _MAX_MST_CELLS

    tsv_text = read_input_text(input_path, label="input")
    maybe_validate_tsv_scale(ctx, tsv_text, max_cells=_MAX_MST_CELLS)
    metadata_text = (
        read_input_text(metadata, label="metadata") if metadata is not None else None
    )
    nodes, edges, metadata_fields = build_mst_from_tsv(
        tsv_text,
        include_missing=include_missing,
        multicopy_as_missing=multicopy_as_missing,
        aggregate_profiles=aggregate_profiles,
        metadata_text=metadata_text,
        method=method,
        force_large=is_force_large(ctx),
    )
    if output_format.lower() == "newick":
        from gmlst.visual._api_helpers import _choose_root_id
        from gmlst.visual.render_layout import build_newick_from_mst

        root_id = _choose_root_id(nodes, edges)
        newick_text = build_newick_from_mst(nodes, edges, root_id=root_id)
        if output_path is not None:
            output_path.parent.mkdir(parents=True, exist_ok=True)
            output_path.write_text(newick_text, encoding="utf-8")
        else:
            click.echo(newick_text, nl=not newick_text.endswith("\n"))
        return
    if output_format.lower() == "summary":
        from gmlst.visual.mst_summary import summarize_mst_payload

        summary = summarize_mst_payload(
            {
                "nodes": nodes,
                "edges": edges,
                "metadata_fields": metadata_fields,
                "aggregate_profiles": aggregate_profiles,
            },
            method=method,
            include_missing=include_missing,
        )
        emit_versioned_json_payload(
            summary,
            output=output_path,
            schema_version=VISUAL_MST_SUMMARY_V1,
        )
        return
    if output_format.lower() == "json":
        emit_versioned_json_payload(
            {
                "nodes": nodes,
                "edges": edges,
                "metadata_fields": metadata_fields,
                "aggregate_profiles": aggregate_profiles,
            },
            output=output_path,
            schema_version=VISUAL_MST_V1,
        )
        return

    rows = [
        {
            "source_label": edge["source_label"],
            "target_label": edge["target_label"],
            "weight": edge["weight"],
            "asymmetric_weight": edge["asymmetric_weight"],
        }
        for edge in edges
    ]
    emit_rows_by_format(
        rows=rows,
        columns=["source_label", "target_label", "weight", "asymmetric_weight"],
        output=output_path,
        output_format=output_format,
        summary_lines=[
            f"nodes: {len(nodes)}",
            f"edges: {len(edges)}",
            f"aggregate_profiles: {aggregate_profiles}",
        ],
    )


@visual_group.command(
    "matrix",
    context_settings=HELP_SETTINGS,
    short_help="Build pairwise distance matrix from profile TSV/CSV.",
)
@click.option(
    "--input",
    "input_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path, allow_dash=True),
    help="Profile TSV/CSV input file. Use '-' to read from stdin.",
)
@click.option(
    "--metadata",
    type=click.Path(exists=True, dir_okay=False, path_type=Path, allow_dash=True),
    help="Optional metadata TSV/CSV input file. Use '-' to read from stdin.",
)
@click.option(
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Write output to file.",
)
@click.option(
    "--format",
    "output_format",
    type=TABULAR_FORMATS,
    default="json",
    show_default=True,
    help="Output format.",
)
@click.option(
    "--include-missing/--no-include-missing",
    default=False,
    show_default=True,
    help="Count asymmetric missing-token mismatches.",
)
@click.option(
    "--multicopy-as-missing/--no-multicopy-as-missing",
    default=False,
    show_default=True,
    help="Treat comma-separated multicopy calls (e.g. 1,2) as missing (NIPH-like).",
)
@click.option(
    "--aggregate-profiles/--no-aggregate-profiles",
    default=True,
    show_default=True,
    help="Collapse duplicate profiles before distance calculation.",
)
@click.pass_context
@_cli_catch_value_errors
def cmd_visual_matrix(
    ctx: click.Context,
    input_path: Path,
    metadata: Path | None,
    output_path: Path | None,
    output_format: str,
    include_missing: bool,
    multicopy_as_missing: bool,
    aggregate_profiles: bool,
) -> None:
    """Generate a full pairwise allele distance matrix payload."""
    from gmlst.visual._cli_helpers import (
        emit_rows_by_format,
        emit_versioned_json_payload,
        is_force_large,
        matrix_rows,
        maybe_validate_tsv_scale,
        read_input_text,
    )
    from gmlst.visual.mst import build_distance_matrix_from_tsv

    tsv_text = read_input_text(input_path, label="input")
    maybe_validate_tsv_scale(ctx, tsv_text)
    metadata_text = (
        read_input_text(metadata, label="metadata") if metadata is not None else None
    )
    labels, matrix, nodes, metadata_fields = build_distance_matrix_from_tsv(
        tsv_text,
        include_missing=include_missing,
        multicopy_as_missing=multicopy_as_missing,
        aggregate_profiles=aggregate_profiles,
        metadata_text=metadata_text,
        force_large=is_force_large(ctx),
    )
    if output_format.lower() == "json":
        emit_versioned_json_payload(
            {
                "labels": labels,
                "matrix": matrix,
                "nodes": nodes,
                "metadata_fields": metadata_fields,
                "aggregate_profiles": aggregate_profiles,
            },
            output=output_path,
            schema_version=VISUAL_MATRIX_V1,
        )
        return

    rows = matrix_rows(labels, matrix)
    emit_rows_by_format(
        rows=rows,
        columns=["sample_id", *labels],
        output=output_path,
        output_format=output_format,
        summary_lines=[
            f"samples: {len(labels)}",
            f"aggregate_profiles: {aggregate_profiles}",
        ],
    )


@visual_group.command(
    "heatmap",
    context_settings=HELP_SETTINGS,
    short_help="Build allele heatmap payload from profile TSV/CSV.",
)
@click.option(
    "--input",
    "input_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path, allow_dash=True),
    help="Profile TSV/CSV input file. Use '-' to read from stdin.",
)
@click.option(
    "--metadata",
    type=click.Path(exists=True, dir_okay=False, path_type=Path, allow_dash=True),
    help="Optional metadata TSV/CSV input file. Use '-' to read from stdin.",
)
@click.option(
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Write output to file.",
)
@click.option(
    "--format",
    "output_format",
    type=TABULAR_FORMATS,
    default="json",
    show_default=True,
    help="Output format.",
)
@click.option(
    "--aggregate-profiles/--no-aggregate-profiles",
    default=True,
    show_default=True,
    help="Collapse duplicate profiles before heatmap generation.",
)
@click.pass_context
@_cli_catch_value_errors
def cmd_visual_heatmap(
    ctx: click.Context,
    input_path: Path,
    metadata: Path | None,
    output_path: Path | None,
    output_format: str,
    aggregate_profiles: bool,
) -> None:
    """Generate allele heatmap rows/cells without web startup."""
    from gmlst.visual._cli_helpers import (
        emit_rows_by_format,
        emit_versioned_json_payload,
        heatmap_rows,
        is_force_large,
        maybe_validate_tsv_scale,
        read_input_text,
    )
    from gmlst.visual.mst import build_allele_heatmap_from_tsv

    tsv_text = read_input_text(input_path, label="input")
    maybe_validate_tsv_scale(ctx, tsv_text)
    metadata_text = (
        read_input_text(metadata, label="metadata") if metadata is not None else None
    )
    labels, loci, cells, nodes, metadata_fields = build_allele_heatmap_from_tsv(
        tsv_text,
        aggregate_profiles=aggregate_profiles,
        metadata_text=metadata_text,
        force_large=is_force_large(ctx),
    )
    if output_format.lower() == "json":
        emit_versioned_json_payload(
            {
                "labels": labels,
                "loci": loci,
                "cells": cells,
                "nodes": nodes,
                "metadata_fields": metadata_fields,
                "aggregate_profiles": aggregate_profiles,
            },
            output=output_path,
            schema_version=VISUAL_HEATMAP_V1,
        )
        return

    rows = heatmap_rows(labels, loci, cells)
    emit_rows_by_format(
        rows=rows,
        columns=["sample_id", *loci],
        output=output_path,
        output_format=output_format,
        summary_lines=[
            f"samples: {len(labels)}",
            f"loci: {len(loci)}",
            f"aggregate_profiles: {aggregate_profiles}",
        ],
    )


@visual_group.command(
    "compare",
    context_settings=HELP_SETTINGS,
    short_help="Compare two typing result TSV/CSV files.",
)
@click.option(
    "--left",
    "left_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path, allow_dash=True),
    help="Left typing result TSV/CSV file. Use '-' to read from stdin.",
)
@click.option(
    "--right",
    "right_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path, allow_dash=True),
    help="Right typing result TSV/CSV file. Use '-' to read from stdin.",
)
@click.option(
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Write output to file.",
)
@click.option(
    "--format",
    "output_format",
    type=TABULAR_FORMATS,
    default="json",
    show_default=True,
    help="Output format.",
)
@click.pass_context
@_cli_catch_value_errors
def cmd_visual_compare(
    ctx: click.Context,
    left_path: Path,
    right_path: Path,
    output_path: Path | None,
    output_format: str,
) -> None:
    """Compare ST and locus-level differences between two result sets."""
    from gmlst.visual._cli_helpers import (
        emit_rows_by_format,
        emit_versioned_json_payload,
        maybe_validate_tsv_scale,
        read_input_text,
    )
    from gmlst.visual.mst import build_result_comparison_from_tsv

    left_tsv = read_input_text(left_path, label="left")
    right_tsv = read_input_text(right_path, label="right")
    maybe_validate_tsv_scale(ctx, left_tsv)
    maybe_validate_tsv_scale(ctx, right_tsv)
    comparison = build_result_comparison_from_tsv(left_tsv, right_tsv)
    if output_format.lower() == "json":
        emit_versioned_json_payload(
            comparison,
            output=output_path,
            schema_version=VISUAL_COMPARE_V1,
        )
        return

    summary = comparison["summary"]
    summary_lines = [
        f"matched_samples: {summary['matched_samples']}",
        f"same_st: {summary['same_st']}",
        f"different_st: {summary['different_st']}",
        f"samples_with_locus_differences: {summary['samples_with_locus_differences']}",
        f"left_only: {summary['left_only']}",
        f"right_only: {summary['right_only']}",
    ]
    emit_rows_by_format(
        rows=comparison["rows"],
        columns=["sample_id", "left_st", "right_st", "status", "differing_loci_count"],
        output=output_path,
        output_format=output_format,
        summary_lines=summary_lines,
    )


@visual_group.command(
    "locus-diff",
    context_settings=HELP_SETTINGS,
    short_help="Compare locus-level differences between two samples.",
)
@click.option(
    "--input",
    "input_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path, allow_dash=True),
    help="Profile TSV/CSV input file. Use '-' to read from stdin.",
)
@click.option(
    "--metadata",
    type=click.Path(exists=True, dir_okay=False, path_type=Path, allow_dash=True),
    help="Optional metadata TSV/CSV input file. Use '-' to read from stdin.",
)
@click.option("--left-label", required=True, help="Left sample label.")
@click.option("--right-label", required=True, help="Right sample label.")
@click.option(
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Write output to file.",
)
@click.option(
    "--format",
    "output_format",
    type=TABULAR_FORMATS,
    default="json",
    show_default=True,
    help="Output format.",
)
@click.option(
    "--include-missing/--no-include-missing",
    default=False,
    show_default=True,
    help="Count asymmetric missing-token mismatches.",
)
@click.option(
    "--multicopy-as-missing/--no-multicopy-as-missing",
    default=False,
    show_default=True,
    help="Treat comma-separated multicopy calls (e.g. 1,2) as missing (NIPH-like).",
)
@click.pass_context
@_cli_catch_value_errors
def cmd_visual_locus_diff(
    ctx: click.Context,
    input_path: Path,
    metadata: Path | None,
    left_label: str,
    right_label: str,
    output_path: Path | None,
    output_format: str,
    include_missing: bool,
    multicopy_as_missing: bool,
) -> None:
    """Generate pairwise locus diff payload for two sample labels."""
    from gmlst.visual._cli_helpers import (
        emit_rows_by_format,
        emit_versioned_json_payload,
        maybe_validate_tsv_scale,
        read_input_text,
    )
    from gmlst.visual.mst import build_locus_diff_from_tsv
    from gmlst.visual.mst_shared import _MAX_MST_CELLS

    tsv_text = read_input_text(input_path, label="input")
    maybe_validate_tsv_scale(ctx, tsv_text, max_cells=_MAX_MST_CELLS)
    metadata_text = (
        read_input_text(metadata, label="metadata") if metadata is not None else None
    )
    diff = build_locus_diff_from_tsv(
        tsv_text,
        left_label=left_label,
        right_label=right_label,
        include_missing=include_missing,
        multicopy_as_missing=multicopy_as_missing,
        metadata_text=metadata_text,
    )
    if output_format.lower() == "json":
        emit_versioned_json_payload(
            diff,
            output=output_path,
            schema_version=VISUAL_LOCUS_DIFF_V1,
        )
        return

    emit_rows_by_format(
        rows=diff["differences"],
        columns=["locus", "left", "right", "type"],
        output=output_path,
        output_format=output_format,
        summary_lines=[
            f"left_label: {diff['left_label']}",
            f"right_label: {diff['right_label']}",
            f"distance: {diff['distance']}",
        ],
    )


@visual_group.command(
    "export",
    context_settings=HELP_SETTINGS,
    short_help="Export visual payload in one command.",
)
@click.option(
    "--kind",
    type=click.Choice(["mst", "newick", "matrix", "heatmap", "compare", "locus-diff"]),
    required=True,
    help="Payload type to export.",
)
@click.option(
    "--input",
    "input_path",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Profile TSV/CSV input file.",
)
@click.option(
    "--metadata",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Optional metadata TSV/CSV input file.",
)
@click.option(
    "--left",
    "left_path",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Left typing result TSV/CSV file (compare kind).",
)
@click.option(
    "--right",
    "right_path",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Right typing result TSV/CSV file (compare kind).",
)
@click.option("--left-label", help="Left sample label (locus-diff kind).")
@click.option("--right-label", help="Right sample label (locus-diff kind).")
@click.option(
    "--include-missing/--no-include-missing",
    default=False,
    show_default=True,
    help="Count asymmetric missing-token mismatches.",
)
@click.option(
    "--aggregate-profiles/--no-aggregate-profiles",
    default=True,
    show_default=True,
    help="Collapse duplicate profiles where applicable.",
)
@click.option(
    "--method",
    type=click.Choice(VALID_MST_METHODS, case_sensitive=False),
    default="grapetree_classic",
    show_default=True,
    help="MST algorithm method for kind=mst.",
)
@click.option(
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Write output to file.",
)
@click.option(
    "--format",
    "output_format",
    type=TABULAR_FORMATS,
    default="json",
    show_default=True,
    help="Output format.",
)
@click.option(
    "--schema-version",
    default=EXPORT_SCHEMA_VERSION,
    show_default=True,
    help="Schema version to embed in export output.",
)
@click.option(
    "--include-meta/--no-include-meta",
    default=False,
    show_default=True,
    help="Include metadata columns in tabular exports when available.",
)
@click.option(
    "--columns",
    "columns_spec",
    help="Comma-separated column list for tabular export formats.",
)
@click.pass_context
@_cli_catch_value_errors
def cmd_visual_export(
    ctx: click.Context,
    kind: str,
    input_path: Path | None,
    metadata: Path | None,
    left_path: Path | None,
    right_path: Path | None,
    left_label: str | None,
    right_label: str | None,
    include_missing: bool,
    aggregate_profiles: bool,
    method: MstMethod,
    output_path: Path | None,
    output_format: str,
    schema_version: str,
    include_meta: bool,
    columns_spec: str | None,
) -> None:
    """Export visual payload without choosing a specific generation subcommand."""
    from gmlst.visual._cli_export import emit_export_payload
    from gmlst.visual._cli_helpers import (
        is_force_large,
        maybe_validate_tsv_scale,
        read_input_text,
    )
    from gmlst.visual.mst import (
        build_allele_heatmap_from_tsv,
        build_distance_matrix_from_tsv,
        build_locus_diff_from_tsv,
        build_mst_from_tsv,
        build_result_comparison_from_tsv,
    )
    from gmlst.visual.mst_shared import _MAX_COMBINED_CELLS, _MAX_MST_CELLS

    metadata_text = (
        read_input_text(metadata, label="metadata") if metadata is not None else None
    )
    payload: dict[str, Any]

    if kind == "compare":
        if left_path is None or right_path is None:
            raise click.UsageError("--left and --right are required for kind=compare")
        left_tsv = read_input_text(left_path, label="left")
        right_tsv = read_input_text(right_path, label="right")
        maybe_validate_tsv_scale(ctx, left_tsv)
        maybe_validate_tsv_scale(ctx, right_tsv)
        payload = build_result_comparison_from_tsv(left_tsv, right_tsv)
    else:
        if input_path is None:
            raise click.UsageError("--input is required for this export kind")
        tsv_text = read_input_text(input_path, label="input")
        scale_limit = (
            _MAX_MST_CELLS
            if kind in ("mst", "newick", "locus-diff")
            else _MAX_COMBINED_CELLS
        )
        maybe_validate_tsv_scale(ctx, tsv_text, max_cells=scale_limit)
        if kind == "newick":
            from gmlst.visual._api_helpers import _choose_root_id
            from gmlst.visual.render_layout import build_newick_from_mst

            nodes, edges, _metadata_fields = build_mst_from_tsv(
                tsv_text,
                include_missing=include_missing,
                aggregate_profiles=aggregate_profiles,
                metadata_text=metadata_text,
                method=method,
                force_large=is_force_large(ctx),
            )
            root_id = _choose_root_id(nodes, edges)
            newick_text = build_newick_from_mst(nodes, edges, root_id=root_id)
            if output_format.lower() != "json":
                if output_path is not None:
                    output_path.parent.mkdir(parents=True, exist_ok=True)
                    output_path.write_text(newick_text, encoding="utf-8")
                else:
                    click.echo(newick_text, nl=not newick_text.endswith("\n"))
                return
            payload = {
                "newick": newick_text,
                "root_id": root_id,
                "node_count": len(nodes),
                "edge_count": len(edges),
            }
        elif kind == "mst":
            nodes, edges, metadata_fields = build_mst_from_tsv(
                tsv_text,
                include_missing=include_missing,
                aggregate_profiles=aggregate_profiles,
                metadata_text=metadata_text,
                method=method,
                force_large=is_force_large(ctx),
            )
            payload = {
                "nodes": nodes,
                "edges": edges,
                "metadata_fields": metadata_fields,
                "aggregate_profiles": aggregate_profiles,
            }
        elif kind == "matrix":
            labels, matrix, nodes, metadata_fields = build_distance_matrix_from_tsv(
                tsv_text,
                include_missing=include_missing,
                aggregate_profiles=aggregate_profiles,
                metadata_text=metadata_text,
                force_large=is_force_large(ctx),
            )
            payload = {
                "labels": labels,
                "matrix": matrix,
                "nodes": nodes,
                "metadata_fields": metadata_fields,
                "aggregate_profiles": aggregate_profiles,
            }
        elif kind == "heatmap":
            labels, loci, cells, nodes, metadata_fields = build_allele_heatmap_from_tsv(
                tsv_text,
                aggregate_profiles=aggregate_profiles,
                metadata_text=metadata_text,
                force_large=is_force_large(ctx),
            )
            payload = {
                "labels": labels,
                "loci": loci,
                "cells": cells,
                "nodes": nodes,
                "metadata_fields": metadata_fields,
                "aggregate_profiles": aggregate_profiles,
            }
        else:
            if not left_label or not right_label:
                raise click.UsageError(
                    "--left-label and --right-label are required for kind=locus-diff"
                )
            payload = build_locus_diff_from_tsv(
                tsv_text,
                left_label=left_label,
                right_label=right_label,
                include_missing=include_missing,
                metadata_text=metadata_text,
            )

    emit_export_payload(
        kind=kind,
        payload=payload,
        output=output_path,
        output_format=output_format,
        schema_version=schema_version,
        include_meta=include_meta,
        columns_spec=columns_spec,
    )


@visual_group.command(
    "render",
    context_settings=HELP_SETTINGS,
    short_help="Render publication-grade MST SVG or PNG without a browser.",
)
@click.option(
    "--input",
    "input_path",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Profile TSV/CSV input file.",
)
@click.option(
    "--metadata",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Optional metadata TSV/CSV file.",
)
@click.option(
    "--session",
    "session_json_path",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Optional gmlst_session.json exported from gmlst visual web.",
)
@click.option(
    "--config",
    "config_path",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Optional JSON file with visual style/layout options.",
)
@click.option(
    "--output",
    "-o",
    "output_path",
    required=True,
    type=click.Path(path_type=Path),
    help="Output SVG or PNG file path.",
)
@click.option(
    "--format",
    "render_format",
    type=click.Choice(["auto", "svg", "png"], case_sensitive=False),
    default="auto",
    show_default=True,
    help="Output image format ('auto' infers from --output extension).",
)
@click.option(
    "--method",
    type=click.Choice(VALID_MST_METHODS, case_sensitive=False),
    default="grapetree_classic",
    show_default=True,
    help="MST algorithm method.",
)
@click.option(
    "--cluster-threshold",
    type=click.IntRange(min=0),
    default=1,
    show_default=True,
    help="Maximum allele distance for outbreak clustering.",
)
@click.option(
    "--layout",
    "layout_mode",
    type=click.Choice(["grapetree", "radial", "tree"], case_sensitive=False),
    default=None,
    help="Tree layout mode (overrides --config/--session).",
)
@click.option(
    "--color-by",
    default=None,
    help="Metadata field or 'cluster_id' used for node colors.",
)
@click.option(
    "--shape-by",
    default=None,
    help="Optional metadata field used for node shapes.",
)
@click.option(
    "--theme",
    type=click.Choice(["light", "dark"], case_sensitive=False),
    default=None,
    help="Color theme for rendered figure.",
)
@click.option(
    "--width",
    type=click.IntRange(320, 6000),
    default=None,
    help="Viewport width in pixels.",
)
@click.option(
    "--height",
    type=click.IntRange(240, 6000),
    default=None,
    help="Viewport height in pixels.",
)
@click.option(
    "--scale",
    type=float,
    default=2.0,
    show_default=True,
    help="PNG rasterization scale factor.",
)
@click.option(
    "--export-session",
    "export_session_path",
    type=click.Path(path_type=Path),
    default=None,
    help="Also export a gmlst_session.json for handoff to gmlst visual web.",
)
@click.pass_context
@_cli_catch_value_errors
def cmd_visual_render(
    ctx: click.Context,
    input_path: Path | None,
    metadata: Path | None,
    session_json_path: Path | None,
    config_path: Path | None,
    output_path: Path,
    render_format: str,
    method: MstMethod,
    cluster_threshold: int,
    layout_mode: str | None,
    color_by: str | None,
    shape_by: str | None,
    theme: str | None,
    width: int | None,
    height: int | None,
    scale: float,
    export_session_path: Path | None,
) -> None:
    """Render an MST figure (SVG/PNG) using declarative visual options."""
    import json as _json

    from gmlst.visual._cli_helpers import is_force_large
    from gmlst.visual.session import VisualSessionStore

    if input_path is None and session_json_path is None:
        raise click.UsageError("Provide --input or --session")

    store = VisualSessionStore(max_sessions=1)
    session = store.open_session(
        profile_path=str(input_path) if input_path else None,
        metadata_path=str(metadata) if metadata else None,
        session_json_path=str(session_json_path) if session_json_path else None,
        method=method,
        cluster_threshold=cluster_threshold,
        force_large=is_force_large(ctx),
    )

    patch: dict[str, Any] = {}
    if config_path is not None:
        raw_cfg = _json.loads(config_path.read_text(encoding="utf-8"))
        if not isinstance(raw_cfg, dict):
            raise ValueError("--config must be a JSON object")
        patch.update(raw_cfg)
    if layout_mode is not None:
        patch["layout_mode"] = layout_mode.lower()
    if color_by is not None:
        patch["color_by"] = color_by
    if shape_by is not None:
        patch["shape_by"] = shape_by
    if theme is not None:
        patch["theme"] = theme.lower()
    if width is not None:
        patch["width"] = width
    if height is not None:
        patch["height"] = height
    if patch:
        session.configure(patch)

    fmt = render_format.lower()
    if fmt == "auto":
        fmt = "png" if output_path.suffix.lower() == ".png" else "svg"

    _svg, _png, meta = session.render(fmt=fmt, output_path=output_path, scale=scale)
    if export_session_path is not None:
        session.export("session_json", output_path=export_session_path)
    click.echo(
        f"Rendered {fmt.upper()} ({meta['visible_nodes']} nodes, "
        f"{meta['visible_edges']} edges) -> {output_path}"
    )


@visual_group.command(
    "mcp",
    context_settings=HELP_SETTINGS,
    short_help="Start the stdio MCP server for AI-agent visual analysis.",
)
@click.option(
    "--max-sessions",
    type=click.IntRange(1, 128),
    default=16,
    show_default=True,
    help="Maximum concurrent in-memory visual sessions.",
)
def cmd_visual_mcp(max_sessions: int) -> None:
    """Serve stateful MST exploration and SVG/PNG rendering over MCP stdio."""
    from gmlst.visual.mcp_server import VisualMcpServer

    server = VisualMcpServer(max_sessions=max_sessions)
    server.serve_stdio()
