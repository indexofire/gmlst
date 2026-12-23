"""Service functions behind the novel-allele workflow.

Covers extraction bookkeeping and custom-scheme metadata handling.
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path
from typing import Any, Protocol

from rich.console import Console

# Local stderr console — importing from gmlst.commands.common would create a
# circular import (commands.scheme → scheme_custom → novel.service).
status_console = Console(stderr=True)


class _NovelAlleleWriter(Protocol):
    def add_novel_allele(
        self,
        locus: str,
        sample: str,
        sequence: str,
    ) -> str | None: ...


class _Logger(Protocol):
    def debug(self, msg: object, *args: object) -> object: ...
    def info(self, msg: object, *args: object) -> object: ...
    def warning(self, msg: object, *args: object) -> object: ...


def max_novel_st_number(st_ids: Iterable[object]) -> int:
    """Return the highest integer suffix among ``N<int>`` profile identifiers."""
    max_num = 0
    for st_str in st_ids:
        if isinstance(st_str, str) and st_str.startswith("N"):
            suffix = st_str[1:]
            if suffix.isascii() and suffix.isdigit():
                max_num = max(max_num, int(suffix))
    return max_num


def last_allele_numbers(novel_alleles: dict[str, list]) -> dict[str, int]:
    """Map each locus to its highest novel allele number (from ``nX`` ids)."""
    last_numbers: dict[str, int] = {}
    for locus, alleles in novel_alleles.items():
        max_number = 0
        for allele in alleles:
            allele_id = getattr(allele, "allele_id", "")
            if allele_id.startswith("n"):
                try:
                    max_number = max(max_number, int(allele_id[1:]))
                except ValueError:
                    continue
        if max_number > 0:
            last_numbers[locus] = max_number
    return last_numbers


def build_custom_scheme_metadata(
    *,
    custom_name: str,
    scheme_type: str,
    source: str,
    source_provider: str | None,
    description: str,
    created_at: str,
    loci: list[str],
    novel_alleles: dict[str, list],
    novel_profiles: list,
) -> dict:
    """Build the metadata document for a newly created custom scheme."""
    return {
        "scheme": custom_name,
        "provider": "local",
        "scheme_type": scheme_type,
        "based_on": source,
        "based_on_provider": source_provider,
        "description": description,
        "created_at": created_at,
        "loci": loci,
        "novel_alleles": {
            locus: [a.allele_id for a in alleles]
            for locus, alleles in novel_alleles.items()
        },
        "novel_profiles": [p.st for p in novel_profiles],
        "last_allele_number": last_allele_numbers(novel_alleles),
    }


def merge_custom_scheme_update_metadata(
    meta: dict[str, Any],
    *,
    last_allele_numbers: dict[str, int],
    current_st_num: int,
    novel_alleles: dict[str, list],
    updated_at: str,
) -> dict:
    """Merge an update round into existing custom-scheme metadata.

    Records the new per-locus last allele numbers, appends N-numbered novel
    profile IDs from the highest existing ``N<int>`` up to *current_st_num*,
    appends the new allele ids, and stamps ``updated_at``. Returns a new dict;
    *meta* is not mutated.
    """
    updated = dict(meta)
    updated["last_allele_number"] = dict(last_allele_numbers)

    existing_novel_profiles = list(updated.get("novel_profiles", []))
    existing_max_st = max_novel_st_number(existing_novel_profiles)
    for index in range(existing_max_st + 1, current_st_num + 1):
        existing_novel_profiles.append(f"N{index}")
    updated["novel_profiles"] = existing_novel_profiles

    existing_novel_alleles = {
        locus: list(ids) for locus, ids in updated.get("novel_alleles", {}).items()
    }
    for locus, alleles in novel_alleles.items():
        existing_novel_alleles.setdefault(locus, [])
        for allele in alleles:
            existing_novel_alleles[locus].append(allele.allele_id)
    updated["novel_alleles"] = existing_novel_alleles
    updated["updated_at"] = updated_at
    return updated


def is_novel_st_candidate(
    st: int | None,
    is_complete: bool,
    has_conflicting_multicopy: bool,
) -> bool:
    """True when a profile may define a novel ST.

    Only complete, unambiguous profiles without a resolved ST qualify:
    a resolved ST means the scheme already knows this exact allele
    combination, an incomplete profile cannot anchor an ST, and
    conflicting multi-copy loci leave the profile ambiguous.
    """
    return st is None and is_complete and not has_conflicting_multicopy


def resolve_novel_profile_allele(
    *,
    locus: str,
    sample: str,
    call_type: str,
    allele_id: str | None,
    novel_sequence: str | None,
    allele_writer: _NovelAlleleWriter | None,
    logger: _Logger,
    record_profile: bool,
) -> str:
    """Resolve one locus call into an allele token for novel-profile output.

    Only ``exact`` calls preserve *allele_id*. Full-coverage non-exact calls
    (``closest`` and ``novel``, rendered as ``~X``) receive a newly assigned
    ``nX`` identifier when *allele_writer* accepts a non-empty
    *novel_sequence*. ``partial`` calls and unassigned or sequence-less
    ``closest``/``novel`` calls emit a warning and map to ``"-"`` so template
    allele IDs are never recorded as exact calls.
    """
    if call_type in ("novel", "closest"):
        if allele_writer is not None and novel_sequence:
            assigned = allele_writer.add_novel_allele(
                locus=locus,
                sample=sample,
                sequence=novel_sequence,
            )
            if assigned:
                bare_id = assigned.removeprefix(f"{locus}_")
                logger.debug(
                    "Assigned %s_%s to sample %s",
                    locus,
                    bare_id,
                    sample,
                )
                return bare_id
            logger.warning(
                "Skipping %s allele for sample %s locus %s; recording as '-' "
                "because locus, sample, or sequence is invalid.",
                call_type,
                sample,
                locus,
            )
            return "-"
        if record_profile or not novel_sequence:
            logger.warning(
                "Recording %s call without a valid assigned sequence as '-' "
                "for sample %s locus %s (template allele_id=%r is not used).",
                call_type,
                sample,
                locus,
                allele_id,
            )
        return "-"

    if call_type == "exact":
        return allele_id if allele_id else "-"

    if record_profile and call_type != "missing":
        logger.warning(
            "Recording non-exact '%s' call as '-' for sample %s locus %s "
            "(template allele_id=%r is not used).",
            call_type or "unknown",
            sample,
            locus,
            allele_id,
        )
    return "-"


def collect_novel_typing_results(
    *,
    results: list[Any],
    allele_writer: Any,
    profile_writer: Any,
    logger: Any,
) -> None:
    """Feed typing results into the novel allele/profile writers.

    Assignments are logged as they are made.
    """
    if not allele_writer and not profile_writer:
        return

    record_profile = profile_writer is not None
    for result in results:
        sample_name = result.sample_id
        allele_calls: dict[str, str] = {}

        for locus, call in result.locus_calls.items():
            allele_calls[locus] = resolve_novel_profile_allele(
                locus=locus,
                sample=sample_name,
                call_type=str(call.call_type),
                allele_id=call.allele_id,
                novel_sequence=call.novel_sequence,
                allele_writer=allele_writer,
                logger=logger,
                record_profile=record_profile,
            )

        # Only complete, unambiguous profiles missing from the scheme's
        # profile table are novel ST candidates; a resolved ST means the
        # scheme already knows this exact combination.
        if profile_writer and is_novel_st_candidate(
            result.st,
            result.is_complete,
            result.has_conflicting_multicopy,
        ):
            st = profile_writer.add_profile(
                sample=sample_name,
                allele_calls=allele_calls,
            )
            if st:
                logger.info("Assigned ST %s to sample %s", st, sample_name)


def create_novel_writers(
    *,
    novel_allele: bool,
    novel_profile: bool,
    output_dir: Path | None,
    loci: list[str],
    allele_writer_cls,
    profile_writer_cls,
) -> tuple[object | None, object | None]:
    """Create the novel writers requested by CLI flags.

    Returns ``(allele_writer, profile_writer)``; both None unless
    ``novel_allele`` is set (the profile writer also requires
    ``novel_profile``). Output defaults to the current directory.
    """
    if not novel_allele:
        return None, None
    novel_dir = output_dir or Path.cwd()
    allele_writer = allele_writer_cls(novel_dir)
    profile_writer = profile_writer_cls(novel_dir, loci) if novel_profile else None
    return allele_writer, profile_writer


def write_novel_outputs(*, allele_writer, profile_writer) -> None:
    """Flush both writers and report written paths (or "none detected") to console."""
    if allele_writer:
        written = allele_writer.write()
        if written:
            status_console.print("[green]Novel alleles written:[/green]")
            for locus, path in written.items():
                status_console.print(f"  {locus}: {path}")
        else:
            status_console.print("[yellow]No novel alleles detected.[/yellow]")

    if profile_writer:
        profile_path = profile_writer.write()
        if profile_path:
            status_console.print(
                f"[green]Novel profiles written:[/green] {profile_path}"
            )
        else:
            status_console.print("[yellow]No novel profiles detected.[/yellow]")


def finalize_novel_typing_outputs(
    *,
    results: list,
    allele_writer,
    profile_writer,
    logger,
) -> None:
    """Collect results into the writers, then write and announce the outputs."""
    collect_novel_typing_results(
        results=results,
        allele_writer=allele_writer,
        profile_writer=profile_writer,
        logger=logger,
    )
    write_novel_outputs(
        allele_writer=allele_writer,
        profile_writer=profile_writer,
    )
