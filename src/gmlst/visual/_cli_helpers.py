"""Shared I/O and formatting helpers for `gmlst visual` CLI subcommands."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import click

from gmlst.commands.common import (
    emit_output_json,
    emit_output_text,
    emit_versioned_json,
    render_delimited_rows,
)
from gmlst.visual.mst_shared import _MAX_COMBINED_CELLS, validate_tsv_scale


def is_force_large(ctx: click.Context) -> bool:
    """Return True when ``--force-large`` was passed on the visual group."""
    if ctx.params.get("force_large"):
        return True
    return bool(ctx.parent is not None and ctx.parent.params.get("force_large"))


def maybe_validate_tsv_scale(
    ctx: click.Context,
    tsv_text: str,
    *,
    max_cells: int = _MAX_COMBINED_CELLS,
) -> None:
    """Enforce TSV size limits unless the parent ``--force-large`` flag is set.

    Scale violations from :func:`validate_tsv_scale` are re-raised as
    Click usage errors.
    """
    if is_force_large(ctx):
        target_ctx = ctx.parent if ctx.parent is not None else ctx
        state = target_ctx.ensure_object(dict)
        if not state.get("force_large_warned"):
            click.echo(
                "Warning: bypassing TSV scale limits because --force-large is active.",
                err=True,
            )
            state["force_large_warned"] = True
        return
    try:
        validate_tsv_scale(tsv_text, max_cells=max_cells)
    except ValueError as exc:
        raise click.UsageError(str(exc)) from exc


def read_input_text(path: Path, *, label: str) -> str:
    """Read a text input file, converting OS errors into a Click usage error.

    A *path* of ``-`` reads the content from standard input instead.
    """
    if str(path) == "-":
        return sys.stdin.read()
    try:
        return path.read_text()
    except OSError as exc:
        raise click.UsageError(f"Failed to read {label} file: {path}") from exc


def emit_json_payload(payload: dict[str, Any], *, output: Path | None) -> None:
    """Emit a JSON payload to *output* (or stdout), announcing file writes."""
    try:
        wrote_file = emit_output_json(payload, output)
    except OSError as exc:
        raise click.UsageError(f"Failed to write output file: {output}") from exc
    if wrote_file and output is not None:
        click.echo(f"Results written to {output}")


def emit_versioned_json_payload(
    payload: dict[str, Any],
    *,
    output: Path | None,
    schema_version: str,
) -> None:
    """Emit a schema-versioned JSON payload (see :mod:`gmlst.schema_versions`)."""
    try:
        wrote_file = emit_versioned_json(payload, output, schema_version)
    except OSError as exc:
        raise click.UsageError(f"Failed to write output file: {output}") from exc
    if wrote_file and output is not None:
        click.echo(f"Results written to {output}")


def render_simple_table(rows: list[dict[str, Any]], columns: list[str]) -> str:
    """Render rows as a plain `` | ``-separated table with a dashed separator."""
    if not rows:
        return "(no rows)"
    widths = {column: len(column) for column in columns}
    for row in rows:
        for column in columns:
            widths[column] = max(widths[column], len(str(row.get(column, ""))))

    def _line(values: list[str]) -> str:
        return " | ".join(
            value.ljust(widths[column])
            for value, column in zip(values, columns, strict=True)
        )

    header = _line(columns)
    sep = "-+-".join("-" * widths[column] for column in columns)
    body = [_line([str(row.get(column, "")) for column in columns]) for row in rows]
    return "\n".join([header, sep, *body])


def emit_rows_by_format(
    *,
    rows: list[dict[str, Any]],
    columns: list[str],
    output: Path | None,
    output_format: str,
    summary_lines: list[str] | None = None,
) -> None:
    """Emit tabular rows as json (``{"rows", "summary"}``), tsv, or a text table.

    Text/table output is prefixed with *summary_lines* when provided; file
    writes are announced on stdout.
    """
    normalized_format = output_format.lower()
    if normalized_format == "json":
        payload: dict[str, Any] = {"rows": rows}
        if summary_lines:
            payload["summary"] = summary_lines
        emit_json_payload(payload, output=output)
        return

    if normalized_format == "tsv":
        tsv_payload = render_delimited_rows(rows, columns, "\t")
        try:
            wrote_file = emit_output_text(tsv_payload, output)
        except OSError as exc:
            raise click.UsageError(f"Failed to write output file: {output}") from exc
        if wrote_file and output is not None:
            click.echo(f"Results written to {output}")
        return

    table_text = render_simple_table(rows, columns)
    if summary_lines:
        table_text = "\n".join([*summary_lines, "", table_text])
    try:
        wrote_file = emit_output_text(table_text, output)
    except OSError as exc:
        raise click.UsageError(f"Failed to write output file: {output}") from exc
    if wrote_file and output is not None:
        click.echo(f"Results written to {output}")


def matrix_rows(labels: list[str], matrix: list[list[int]]) -> list[dict[str, Any]]:
    """Convert a square distance matrix into per-sample row dicts."""
    return [
        {
            "sample_id": row_label,
            **{label: value for label, value in zip(labels, row, strict=True)},
        }
        for row_label, row in zip(labels, matrix, strict=True)
    ]


def heatmap_rows(
    labels: list[str],
    loci: list[str],
    cells: list[list[dict[str, str]]],
) -> list[dict[str, Any]]:
    """Convert per-sample heatmap cells into row dicts keyed by locus."""
    rows: list[dict[str, Any]] = []
    for label, row_cells in zip(labels, cells, strict=True):
        row = {"sample_id": label}
        for cell_index, cell in enumerate(row_cells):
            row[str(loci[cell_index])] = str(cell["value"])
        rows.append(row)
    return rows


def cli_catch_value_errors(fn):
    """Decorator: convert builder ValueError to click.UsageError (no tracebacks)."""
    import functools

    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except ValueError as exc:
            raise click.UsageError(str(exc)) from exc

    return wrapper
