"""Shared helpers and constants for scheme management commands."""

from __future__ import annotations

import contextlib
import fcntl
import json
import logging
import sys
from collections.abc import Callable, Iterator
from typing import NoReturn

from rich.progress import TaskID

from gmlst.commands.common import (
    _load_blocked_schemes,
    emit_output_csv,
    emit_output_text,
    emit_output_tsv,
    emit_versioned_json,
    err_console,
    make_progress,
)
from gmlst.core.species_id import build_fingerprints
from gmlst.database.cache import DatabaseCache, is_scheme_blocked
from gmlst.database.download import DownloadTool
from gmlst.database.providers import AVAILABLE_PROVIDERS
from gmlst.database.providers.base import SchemeInfo
from gmlst.schema_versions import SCHEME_LIST_V1


@contextlib.contextmanager
def _locked_local_catalog(cache: DatabaseCache) -> Iterator[None]:
    catalog_path = cache.local_catalog_path()
    catalog_path.parent.mkdir(parents=True, exist_ok=True)
    lock_path = catalog_path.with_suffix(".lock")
    with open(lock_path, "w") as lock_file:
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)


logger = logging.getLogger(__name__)


def _reject_if_blocked(scheme: str, match_info: SchemeInfo, provider: str) -> None:
    """Exit with error if scheme is blocked."""
    blocked = _load_blocked_schemes()
    if is_scheme_blocked(provider, scheme, match_info.extra, blocked):
        err_console.print(
            f"[red]Error:[/red] Scheme '{scheme}' is blocked for provider '{provider}'."
        )
        sys.exit(1)


DOWNLOAD_TOOL_CHOICES: tuple[DownloadTool, ...] = (
    "auto",
    "aria2c",
    "curl",
    "wget",
    "httpx",
    "requests",
)


def _download_tool_choice(value: str) -> DownloadTool:
    lowered = value.lower()
    if lowered == "auto":
        return "auto"
    if lowered == "aria2c":
        return "aria2c"
    if lowered == "curl":
        return "curl"
    if lowered == "wget":
        return "wget"
    if lowered == "httpx":
        return "httpx"
    if lowered == "requests":
        return "requests"
    raise ValueError(f"Unsupported download tool: {value}")


def _provider_choices(
    *, include_local: bool = True, include_all: bool = True
) -> list[str]:
    choices = list(AVAILABLE_PROVIDERS)
    if include_local and "local" not in choices:
        choices.append("local")
    if include_all and "all" not in choices:
        choices.append("all")
    return choices


def _catalog_providers(*, include_local: bool = False) -> list[str]:
    providers = list(AVAILABLE_PROVIDERS)
    if include_local:
        providers.append("local")
    return providers


def _find_catalog_scheme_matches(
    cache: DatabaseCache,
    scheme_name: str,
    *,
    include_local: bool = False,
    ignore_catalog_errors: bool = False,
) -> list[tuple[str, SchemeInfo]]:
    matches: list[tuple[str, SchemeInfo]] = []
    for prov in _catalog_providers(include_local=include_local):
        try:
            scheme_dicts = cache.load_catalog(prov)
        except (OSError, json.JSONDecodeError) as exc:
            if ignore_catalog_errors:
                logger.debug("Skipping catalog for provider '%s': %s", prov, exc)
                continue
            raise
        if not scheme_dicts:
            continue
        for item in scheme_dicts:
            if item.get("scheme_name") == scheme_name:
                normalized = dict(item)
                if not normalized.get("provider"):
                    normalized["provider"] = prov
                matches.append((prov, SchemeInfo.from_dict(normalized)))
                break
    return matches


def _exit_scheme_not_found(scheme_name: str) -> None:
    err_console.print(f"[red]Error:[/red] Scheme '{scheme_name}' not found in catalog.")
    err_console.print("Run [bold]gmlst scheme list[/bold] to see available schemes.")
    sys.exit(1)


def _exit_scheme_not_in_cache(
    scheme_name: str, provider: str | None = None
) -> NoReturn:
    if provider is None:
        err_console.print(
            f"[red]Error:[/red] Scheme '{scheme_name}' not found in cache."
        )
    else:
        err_console.print(
            f"[red]Error:[/red] Scheme '{scheme_name}' not found in cache "
            f"for provider '{provider}'."
        )
    err_console.print(
        "Run [bold]gmlst scheme list --available[/bold] to see cached schemes."
    )
    sys.exit(1)


def _exit_no_novel_data(*, show_expected_hint: bool) -> None:
    err_console.print("[red]Error:[/red] No novel data found in directory.")
    if show_expected_hint:
        err_console.print("Expected: *_novel.fasta and/or profiles_novel.txt")
    sys.exit(1)


def _exit_validation_errors(errors: list[str]) -> None:
    if not errors:
        return
    err_console.print("[red]Validation errors:[/red]")
    for error in errors:
        err_console.print(f"  - {error}")
    sys.exit(1)


def _load_schemes(
    cache: DatabaseCache,
    provider: str,
    scheme_type: str,
) -> list[SchemeInfo]:
    """Load schemes from cache, filtered by provider, type, and blocked list."""
    normalized_provider = provider.lower()
    providers_to_check = (
        _catalog_providers(include_local=True)
        if normalized_provider == "all"
        else [normalized_provider]
    )
    all_schemes: list[SchemeInfo] = []
    for prov in providers_to_check:
        scheme_dicts = cache.load_catalog(prov)
        if scheme_dicts:
            for item in scheme_dicts:
                normalized = dict(item)
                if not normalized.get("provider"):
                    normalized["provider"] = prov
                all_schemes.append(SchemeInfo.from_dict(normalized))

    if scheme_type != "all":
        target_type = scheme_type.lower()
        all_schemes = [s for s in all_schemes if s.scheme_type.lower() == target_type]
    else:
        all_schemes = [
            s
            for s in all_schemes
            if s.scheme_type.lower() in ("mlst", "cgmlst", "wgmlst", "rmlst")
        ]

    blocked_schemes = _load_blocked_schemes()
    if blocked_schemes:
        all_schemes = [
            s
            for s in all_schemes
            if not is_scheme_blocked(
                s.provider, s.scheme_name, s.extra, blocked_schemes
            )
        ]

    return all_schemes


def emit_scheme_format(
    fmt: str,
    json_payload: object,
    rows: list[dict],
    columns: list[str],
    text_fn: Callable[[list[dict]], str],
    *,
    json_schema_version: str = SCHEME_LIST_V1,
) -> bool:
    """Dispatch non-table output formats for scheme commands.

    ``json_schema_version`` selects the envelope constant for the json branch
    (``gmlst-scheme-list-v1`` for list/search, ``gmlst-scheme-show-v1`` for
    show). Returns True if the format was handled (caller should return).
    Returns False for table format (caller should render table).
    """
    mode = fmt.lower()
    if mode == "json":
        emit_versioned_json(json_payload, None, json_schema_version)
    elif mode == "tsv":
        emit_output_tsv(rows, columns, None)
    elif mode == "csv":
        emit_output_csv(rows, columns, None)
    elif mode == "text":
        emit_output_text(text_fn(rows), None)
    else:
        return False
    return True


def resolve_scheme_or_exit(
    cache: DatabaseCache,
    scheme: str,
    *,
    include_local: bool = False,
) -> tuple[str, SchemeInfo]:
    """Find scheme in catalogs, exit on not found or blocked."""
    matches = _find_catalog_scheme_matches(cache, scheme, include_local=include_local)
    if not matches:
        _exit_scheme_not_found(scheme)
    provider, match_info = matches[0]
    _reject_if_blocked(scheme, match_info, provider)
    return provider, match_info


def resolve_effective_scheme_type(
    cache: DatabaseCache,
    scheme_name: str,
    provider: str,
) -> str:
    """Resolve scheme typing mode from catalogs or cached metadata (default: 'mlst')."""
    matches = _find_catalog_scheme_matches(
        cache, scheme_name, include_local=True, ignore_catalog_errors=True
    )
    for prov, info in matches:
        if prov != provider:
            continue
        value = (info.compute_type or info.scheme_type or "").strip().lower()
        if value in {"mlst", "cgmlst", "wgmlst"}:
            return value
    meta = cache.get_scheme_metadata(scheme_name, provider)
    meta_type = str(meta.get("scheme_type", "")).strip().lower()
    if meta_type in {"mlst", "cgmlst", "wgmlst"}:
        return meta_type
    return "mlst"


def refresh_all_catalogs(
    cache: DatabaseCache,
    token: str | None = None,
) -> None:
    """Refresh all provider catalogs, ignoring individual failures."""
    for prov in _catalog_providers():
        try:
            cache.update_catalog(prov, scheme_type="all", token=token)
        except (OSError, ValueError, RuntimeError) as exc:
            logger.warning("Failed to refresh catalog for provider '%s': %s", prov, exc)
            continue


def build_fingerprints_with_progress(
    cache: DatabaseCache,
    *,
    organisms: set[str] | None = None,
    exclude: set[str] | None = None,
    max_connections: int | None = None,
) -> tuple[dict, dict[str, int]]:
    """Build species fingerprints behind a stderr progress bar.

    Shared by ``gmlst scheme update-fingerprints`` and the typing
    auto-detection flow. Returns ``(payload, counts)`` where counts has
    ``sketch`` (organisms sketched), ``download`` (schemes downloaded),
    and ``skip`` (organisms skipped) tallies.
    """
    counts = {"sketch": 0, "download": 0, "skip": 0}
    progress = make_progress()
    task_id: TaskID | None = None

    def on_event(event: str, detail: str) -> None:
        nonlocal task_id
        if event == "total":
            task_id = progress.add_task("Building fingerprints", total=int(detail))
            return
        if event in counts:
            counts[event] += 1
        if event == "download":
            progress.console.print(f"  [dim]downloading {detail}[/dim]")
        if task_id is not None:
            progress.update(task_id, description=f"{event}: {detail}")
        if event in {"sketch", "skip"} and task_id is not None:
            progress.advance(task_id)

    with progress:
        payload = build_fingerprints(
            cache,
            organisms=organisms,
            exclude=exclude,
            max_connections=max_connections,
            progress_cb=on_event,
        )
    return payload, counts
