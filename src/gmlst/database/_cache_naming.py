"""Pure scheme naming, identity tracking, conflict resolution, and reclassification."""

from __future__ import annotations

import logging
from collections import defaultdict
from typing import Any

logger = logging.getLogger(__name__)


def reclassify_catalog(provider: str, schemes: list[dict[str, Any]]) -> None:
    """Apply the current display/compute classifier to cached catalogs.

    Cached catalogs can predate classifier fixes (notably Pasteur panels
    once stored as ``mlst``).  Reclassifying on load keeps ``scheme list
    -t mlst`` and ``typing`` correct without requiring a full catalog
    refresh; the next ``scheme update`` persists the values.
    """
    if provider in {"pubmlst", "pasteur"}:
        from gmlst.database.providers.bigsdb import (
            _classify_scheme_type,
            _compute_scheme_type,
        )

        for scheme in schemes:
            display = str(scheme.get("display_name", "")).strip()
            if not display:
                scheme.setdefault("compute_type", str(scheme.get("scheme_type", "")))
                continue
            scheme["scheme_type"] = _classify_scheme_type(display)
            scheme["compute_type"] = _compute_scheme_type(display)
    else:
        for scheme in schemes:
            scheme.setdefault("compute_type", str(scheme.get("scheme_type", "")))


def scheme_identity_keys(schemes: list[dict[str, Any]]) -> list[str]:
    """Stable upstream identity per scheme, used to keep names sticky.

    BIGSdb schemes are keyed by scheme URL, Enterobase by directory,
    others by type + display name (falling back to organism + loci).
    Repeated keys within one listing get an occurrence suffix.
    """
    keys: list[str] = []
    seen: dict[str, int] = defaultdict(int)
    for scheme in schemes:
        extra = scheme.get("extra") or {}
        raw = (
            extra.get("scheme_url")
            or extra.get("directory")
            or (
                f"{scheme.get('scheme_type', '')}:{scheme['display_name']}"
                if scheme.get("display_name")
                else f"{scheme.get('scheme_type', '')}:"
                f"{scheme.get('organism', '')}:{scheme.get('n_loci', '')}"
            )
        )
        seen[raw] += 1
        keys.append(raw if seen[raw] == 1 else f"{raw}#{seen[raw]}")
    return keys


def next_free_name(base: str, taken: set[str]) -> str:
    """Return the next unused ``<base>_<n>`` name strictly above all in *taken*."""
    highest = 0
    for name in taken:
        head, _, suffix = name.rpartition("_")
        if head == base and suffix.isdigit():
            highest = max(highest, int(suffix))
    return f"{base}_{highest + 1}"


def normalize_scheme_names(
    schemes: list[dict[str, Any]],
    history: dict[str, str] | None = None,
    reserved: set[str] | None = None,
) -> list[dict[str, Any]]:
    """Assign short names (e.g. 'lmonocytogenes_1').

    Without *history* (first save) names follow organism grouping and
    listing order. With history, known schemes keep their names and
    only new ones are numbered after every name ever used here or in
    *reserved* (other providers' names), so names never shift or get
    recycled onto different data.
    """
    from gmlst.database.providers.base import generate_scheme_base_name

    keys = scheme_identity_keys(schemes)
    if history is None:
        organism_groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for scheme in schemes:
            organism_groups[scheme.get("organism", "")].append(scheme)
        name_counters: dict[str, int] = defaultdict(int)
        for organism, group_schemes in organism_groups.items():
            base_name = generate_scheme_base_name(organism)
            for scheme in group_schemes:
                name_counters[base_name] += 1
                scheme["scheme_name"] = f"{base_name}_{name_counters[base_name]}"
        return schemes

    taken = set(history.values()) | (reserved or set())
    for key, scheme in zip(keys, schemes, strict=True):
        known = history.get(key)
        if known:
            scheme["scheme_name"] = known
            continue
        name = next_free_name(
            generate_scheme_base_name(scheme.get("organism", "")), taken
        )
        scheme["scheme_name"] = name
        taken.add(name)
    return schemes


def resolve_cross_provider_conflicts(
    provider: str,
    schemes: list[dict[str, Any]],
    owners: dict[str, str],
    retired: set[str] | None = None,
) -> list[dict[str, Any]]:
    """Rename schemes whose names collide with higher-priority providers.

    Names owned by lower-priority providers are kept as-is — the stale
    owner is repaired by its own load-time heal. Names not present in
    any other catalog never change.
    """
    from gmlst.database.providers import AVAILABLE_PROVIDERS

    priority = {p: i for i, p in enumerate(AVAILABLE_PROVIDERS)}
    my_priority = priority.get(provider, len(priority))

    existing_max_suffix: dict[str, int] = {}
    for name in owners:
        base, _, suffix_str = name.rpartition("_")
        if base and suffix_str.isdigit():
            existing_max_suffix[base] = max(
                existing_max_suffix.get(base, 0), int(suffix_str)
            )

    current = {s["scheme_name"] for s in schemes}
    taken = set(owners) | ((retired or set()) - current)
    for scheme in schemes:
        name = scheme["scheme_name"]
        if name not in taken:
            taken.add(name)
            continue
        owner = owners.get(name)
        if owner is not None and priority.get(owner, len(priority)) >= my_priority:
            continue
        base, _, suffix_str = name.rpartition("_")
        if not suffix_str.isdigit():
            base, suffix_str = name, "0"
        new_suffix = max(existing_max_suffix.get(base, 0), int(suffix_str)) + 1
        while f"{base}_{new_suffix}" in taken or f"{base}_{new_suffix}" in current:
            new_suffix += 1
        new_name = f"{base}_{new_suffix}"
        logger.info(
            "Renamed scheme '%s' -> '%s' to ensure global uniqueness",
            name,
            new_name,
        )
        scheme["scheme_name"] = new_name
        taken.add(new_name)
    return schemes


def has_higher_priority_collision(
    provider: str,
    schemes: list[dict[str, Any]],
    owners: dict[str, str],
) -> bool:
    """Return True when any entry in *schemes* collides with a higher-priority owner."""
    from gmlst.database.providers import AVAILABLE_PROVIDERS

    priority = {p: i for i, p in enumerate(AVAILABLE_PROVIDERS)}
    my_priority = priority.get(provider, len(priority))
    return any(
        scheme.get("scheme_name") in owners
        and priority.get(owners[scheme["scheme_name"]], len(priority)) < my_priority
        for scheme in schemes
    )
