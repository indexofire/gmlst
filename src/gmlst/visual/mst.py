"""Public MST builders — parse profile TSV into trees, matrices, and comparisons."""

from __future__ import annotations

import csv
import io
from typing import Any, Literal, TypedDict, cast

from gmlst.visual.fast_mst import (
    FAST_PATH_CELLS,
    FAST_PATH_SAMPLES,
    build_fast_mst,
)
from gmlst.visual.mst_edmonds import build_edmonds_mst
from gmlst.visual.mst_grapetree import (
    build_grapetree_classic_mst,
    build_grapetree_v2_mst,
)
from gmlst.visual.mst_shared import (
    META_COLUMNS,
    _aggregate_profiles,
    _build_payload,
    _detect_non_allele_columns,
    _extract_tsv_sample_labels,
    _parse_metadata_text,
    _parse_rows,
    _profile_difference,
    _restore_duplicate_leaves,
    _sample_key_for,
    _sniff_delimiter,
    _strip_utf8_bom,
    _validate_mst,
    is_missing,
    normalize_allele,
    pack_profiles,
    profile_distance,
    profile_scale,
)
from gmlst.visual.pair_detail import strip_aggregated_suffix

MstMethod = Literal["edmonds", "grapetree_v2", "grapetree_classic"]

VALID_MST_METHODS: tuple[MstMethod, ...] = (
    "edmonds",
    "grapetree_v2",
    "grapetree_classic",
)

# Method-specific guards: Edmonds builds 2-part int64 lexicographic matrices
# and subtree-resolution recrafting; grapetree_v2 and grapetree_classic both
# use packed integer tables and Numba-accelerated dense solvers up to 15k nodes.
MAX_MST_NODES: dict[str, int] = {
    "edmonds": 2_000,
    "grapetree_v2": 15_000,
    # The packed path makes 10k+ samples feasible; the dense distance
    # matrix is n^2 float32 (400 MB at 10k, 900 MB at 15k).
    "grapetree_classic": 15_000,
}
# All three methods route large inputs through the packed integer parser,
# so raw cell caps match the MST scale limit and node caps apply post-aggregation.
MAX_MST_CELLS: dict[str, int] = {
    "edmonds": 50_000_000,
    "grapetree_v2": 50_000_000,
    "grapetree_classic": 50_000_000,
}
# A full n x n JSON matrix is quadratic in bytes and browser memory.
MAX_MATRIX_NODES = 1000


def build_mst_from_tsv(
    tsv_text: str,
    *,
    metadata_text: str | None = None,
    include_missing: bool = False,
    multicopy_as_missing: bool = False,
    aggregate_profiles: bool = True,
    method: MstMethod = "grapetree_classic",
    force_large: bool = False,
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[str]]:
    """Build a minimum spanning tree from profile TSV text.

    Returns ``(nodes, edges, metadata_fields)``. With
    ``aggregate_profiles=True`` identical profiles collapse into one MST
    node and *method* selects the backend (edmonds, grapetree_v2,
    grapetree_classic); otherwise duplicate leaves are re-attached via
    zero-weight edges. Set ``force_large=True`` to bypass per-method
    node and cell caps. A single-node input yields an edgeless tree.
    """
    if not tsv_text.strip():
        raise ValueError("No TSV content provided")
    if method not in VALID_MST_METHODS:
        raise ValueError(
            f"Unknown MST method: {method!r}. Choose from {VALID_MST_METHODS}"
        )

    sample_count, loci_count = profile_scale(tsv_text)
    cells = sample_count * loci_count
    if not force_large:
        cell_cap = MAX_MST_CELLS.get(method)
        if cell_cap is not None and cells > cell_cap:
            raise ValueError(
                f"too many cells for MST method {method!r}: "
                f"{cells} > {cell_cap}; use grapetree_classic or fewer samples/loci"
            )
        limit = MAX_MST_NODES.get(method)
        if (
            method != "grapetree_classic"
            and not aggregate_profiles
            and limit is not None
            and sample_count > limit
        ):
            # Without aggregation nothing can shrink the tree, so reject before
            # parsing. With aggregation the post-parse node count may fit.
            raise ValueError(
                f"too many nodes for MST method {method!r}: "
                f"{sample_count} > {limit}; use grapetree_classic or fewer samples"
            )
    if (
        sample_count * loci_count >= FAST_PATH_CELLS
        or sample_count >= FAST_PATH_SAMPLES
    ):
        return build_fast_mst(
            tsv_text,
            metadata_text=metadata_text,
            include_missing=include_missing,
            multicopy_as_missing=multicopy_as_missing,
            aggregate_profiles=aggregate_profiles,
            max_nodes=None if force_large else MAX_MST_NODES.get(method),
            method=method,
        )

    sample_labels = (
        _extract_tsv_sample_labels(tsv_text)
        if metadata_text and metadata_text.strip()
        else None
    )
    metadata_by_sample, extra_metadata_fields = _parse_metadata_text(
        metadata_text, sample_labels=sample_labels
    )
    nodes, loci, metadata_fields = _parse_rows(
        tsv_text,
        metadata_by_sample=metadata_by_sample,
        extra_metadata_fields=extra_metadata_fields,
        multicopy_as_missing=multicopy_as_missing,
    )
    meta_breakdowns = None
    if aggregate_profiles:
        nodes, meta_breakdowns = _aggregate_profiles(nodes)

    # Reject oversized trees before the O(n^2) distance/edge work starts.
    if not force_large:
        limit = MAX_MST_NODES.get(method)
        if limit is not None and len(nodes) > limit:
            raise ValueError(
                f"too many nodes for MST method {method!r}: "
                f"{len(nodes)} > {limit}; use a cheaper method or fewer samples"
            )

    if aggregate_profiles:
        payload_mst_nodes = nodes
        if method == "edmonds":
            edges = build_edmonds_mst(
                payload_mst_nodes, loci, include_missing=include_missing
            )
        elif method == "grapetree_v2":
            edges = build_grapetree_v2_mst(
                payload_mst_nodes, loci, include_missing=include_missing
            )
        elif method == "grapetree_classic":
            edges = build_grapetree_classic_mst(
                payload_mst_nodes, loci, include_missing=include_missing
            )
        else:
            raise ValueError(
                f"Unknown MST method: {method!r}. Choose from {VALID_MST_METHODS}"
            )
    else:
        payload_mst_nodes, edges = _restore_duplicate_leaves(
            nodes, loci, include_missing=include_missing, method=method
        )

    payload_nodes = _build_payload(payload_mst_nodes, meta_breakdowns)
    if len(payload_mst_nodes) == 1:
        return payload_nodes, [], metadata_fields

    _validate_mst(
        payload_mst_nodes,
        edges,
        loci,
        include_missing=include_missing,
    )
    return payload_nodes, edges, metadata_fields


def build_distance_matrix_from_tsv(
    tsv_text: str,
    *,
    include_missing: bool,
    multicopy_as_missing: bool = False,
    aggregate_profiles: bool = True,
    metadata_text: str | None = None,
    force_large: bool = False,
) -> tuple[list[str], list[list[int]], list[dict[str, object]], list[str]]:
    """Build the pairwise profile-distance matrix from profile TSV text.

    Returns ``(labels, matrix, payload_nodes, metadata_fields)``; identical
    profiles collapse into one row when ``aggregate_profiles=True``.
    """
    if not tsv_text.strip():
        raise ValueError("No TSV content provided")

    sample_labels = (
        _extract_tsv_sample_labels(tsv_text)
        if metadata_text and metadata_text.strip()
        else None
    )
    metadata_by_sample, extra_metadata_fields = _parse_metadata_text(
        metadata_text, sample_labels=sample_labels
    )
    nodes, _loci, metadata_fields = _parse_rows(
        tsv_text,
        metadata_by_sample=metadata_by_sample,
        extra_metadata_fields=extra_metadata_fields,
        multicopy_as_missing=multicopy_as_missing,
    )
    meta_breakdowns = None
    if aggregate_profiles:
        nodes, meta_breakdowns = _aggregate_profiles(nodes)

    if not force_large and len(nodes) > MAX_MATRIX_NODES:
        raise ValueError(
            f"too many samples for distance matrix: {len(nodes)} > {MAX_MATRIX_NODES}"
        )
    payload_nodes = _build_payload(nodes, meta_breakdowns)
    labels = [str(node["label"]) for node in payload_nodes]
    packed = pack_profiles(nodes, normalize=False)
    if packed is not None:
        # Lane-packed path: a 603-node cgMLST matrix drops from ~70s to
        # well under a second with identical distances.
        matrix: list[list[int]] = []
        for left in range(len(nodes)):
            row: list[int] = []
            for right in range(len(nodes)):
                if left == right:
                    row.append(0)
                    continue
                distance, _comparable = packed.counts(left, right)
                if include_missing:
                    distance += packed.missing_mismatches(left, right)
                row.append(distance)
            matrix.append(row)
        return labels, matrix, payload_nodes, metadata_fields

    matrix = []
    for left in nodes:
        row = []
        for right in nodes:
            row.append(
                profile_distance(
                    left.profile,
                    right.profile,
                    include_missing=include_missing,
                )
            )
        matrix.append(row)
    return labels, matrix, payload_nodes, metadata_fields


def build_locus_diff_from_tsv(
    tsv_text: str,
    *,
    left_label: str,
    right_label: str,
    include_missing: bool,
    multicopy_as_missing: bool = False,
    metadata_text: str | None = None,
) -> dict[str, Any]:
    """Compare two samples locus by locus.

    Returns left/right labels, the profile distance, and per-locus
    difference records typed as both_missing / left_missing /
    right_missing / allele_difference. Raises ValueError when either
    label is absent from the input.
    """
    if not tsv_text.strip():
        raise ValueError("No TSV content provided")

    # Stream the table and keep only the two requested profiles. Parsing every
    # row into MstNode objects costs gigabytes on 10k x 3k inputs, while a
    # locus diff only needs two rows.
    cleaned_text = _strip_utf8_bom(tsv_text)
    delimiter = _sniff_delimiter(cleaned_text)
    reader = csv.DictReader(io.StringIO(cleaned_text), delimiter=delimiter)
    if not reader.fieldnames:
        raise ValueError("TSV must include a header")
    fieldnames = list(reader.fieldnames)
    sample_key = _sample_key_for(fieldnames)
    loci = [
        name for name in fieldnames if name not in META_COLUMNS and name != sample_key
    ]
    if not loci:
        raise ValueError("No locus columns detected in TSV")

    peek: list[dict[str, str]] = []
    for row in reader:
        peek.append(row)
        if len(peek) >= 20:
            break
    if peek and len(loci) > 1:
        auto_meta = _detect_non_allele_columns(peek, loci)
        if auto_meta:
            loci = [name for name in loci if name not in auto_meta]
    if not loci:
        raise ValueError("No locus columns detected in TSV")

    left_base = strip_aggregated_suffix(left_label)
    right_base = strip_aggregated_suffix(right_label)
    wanted = {left_label, right_label, left_base, right_base}
    profiles: dict[str, tuple[str, ...]] = {}

    def consume(row: dict[str, str]) -> None:
        sample = (row.get(sample_key) or "").strip()
        if sample not in wanted:
            return
        if sample in profiles:
            raise ValueError(f"Duplicate sample ID: {sample!r}")
        profiles[sample] = tuple(
            normalize_allele(
                row.get(locus, ""),
                multicopy_as_missing=multicopy_as_missing,
            )
            for locus in loci
        )

    for row in peek:
        consume(row)
    if len(profiles) < len(wanted):
        for row in reader:
            consume(row)
            if len(profiles) == len(wanted):
                break

    left_profile = profiles.get(left_label) or profiles.get(left_base)
    right_profile = profiles.get(right_label) or profiles.get(right_base)
    if left_profile is None or right_profile is None:
        raise ValueError("Requested labels not found in profile input")
    distance, mismatch_loci = _profile_difference(
        left_profile,
        right_profile,
        loci,
        include_missing=include_missing,
    )
    locus_index = {locus: index for index, locus in enumerate(loci)}

    def _difference_type(left_value: str, right_value: str) -> str:
        left_missing = is_missing(left_value)
        right_missing = is_missing(right_value)
        if left_missing and right_missing:
            return "both_missing"
        if left_missing:
            return "left_missing"
        if right_missing:
            return "right_missing"
        return "allele_difference"

    differences = [
        {
            "locus": locus,
            "left": left_profile[locus_index[locus]],
            "right": right_profile[locus_index[locus]],
            "type": _difference_type(
                left_profile[locus_index[locus]],
                right_profile[locus_index[locus]],
            ),
        }
        for locus in mismatch_loci
    ]
    return {
        "left_label": left_label,
        "right_label": right_label,
        "distance": distance,
        "differences": differences,
    }


def build_allele_heatmap_from_tsv(
    tsv_text: str,
    *,
    aggregate_profiles: bool = True,
    metadata_text: str | None = None,
    force_large: bool = False,
) -> tuple[
    list[str], list[str], list[list[dict[str, str]]], list[dict[str, object]], list[str]
]:
    """Build the per-sample x per-locus allele heatmap from profile TSV text.

    Returns ``(labels, loci, cells, payload_nodes, metadata_fields)`` where
    each cell carries its raw allele value and a missing/present state.
    """
    if not tsv_text.strip():
        raise ValueError("No TSV content provided")

    sample_labels = (
        _extract_tsv_sample_labels(tsv_text)
        if metadata_text and metadata_text.strip()
        else None
    )
    metadata_by_sample, extra_metadata_fields = _parse_metadata_text(
        metadata_text, sample_labels=sample_labels
    )
    nodes, loci, metadata_fields = _parse_rows(
        tsv_text,
        metadata_by_sample=metadata_by_sample,
        extra_metadata_fields=extra_metadata_fields,
    )
    meta_breakdowns = None
    if aggregate_profiles:
        nodes, meta_breakdowns = _aggregate_profiles(nodes)

    if not force_large and len(nodes) > MAX_MATRIX_NODES:
        raise ValueError(
            f"too many samples for allele heatmap: {len(nodes)} > {MAX_MATRIX_NODES}"
        )
    payload_nodes = _build_payload(nodes, meta_breakdowns)
    labels = [str(node["label"]) for node in payload_nodes]

    def _state(value: str) -> str:
        return "missing_token" if is_missing(value) else "present_allele"

    cells = [
        [
            {
                "value": node.profile[index],
                "state": _state(node.profile[index]),
            }
            for index in range(len(loci))
        ]
        for node in nodes
    ]
    return labels, loci, cells, payload_nodes, metadata_fields


def build_result_comparison_from_tsv(
    left_tsv: str,
    right_tsv: str,
) -> dict[str, Any]:
    """Compare two typing result tables sample by sample.

    Matches samples by ID, then reports per-sample ST equality, differing
    locus counts, and left/right-only samples in ``{"summary", "rows"}``.
    Requires an ST column; duplicate sample IDs are rejected.
    """
    if not left_tsv.strip() or not right_tsv.strip():
        raise ValueError("Both left_tsv and right_tsv are required")

    class _ComparisonEntry(TypedDict):
        st: str
        profile: dict[str, str]

    def _sample_to_profile(tsv_text: str) -> dict[str, _ComparisonEntry]:
        cleaned_text = _strip_utf8_bom(tsv_text)
        reader = csv.DictReader(
            io.StringIO(cleaned_text), delimiter=_sniff_delimiter(cleaned_text)
        )
        if not reader.fieldnames:
            raise ValueError("TSV must include a header")
        fieldnames = list(reader.fieldnames)
        if "ST" not in fieldnames:
            raise ValueError("TSV must include an ST column")
        sample_key = _sample_key_for(fieldnames)
        loci = [
            name
            for name in fieldnames
            if name not in META_COLUMNS and name != sample_key
        ]
        mapping: dict[str, _ComparisonEntry] = {}
        for row in reader:
            sample = (row.get(sample_key) or "").strip()
            if not sample:
                continue
            if sample in mapping:
                raise ValueError(f"Duplicate sample ID in comparison input: {sample}")
            mapping[sample] = {
                "st": (row.get("ST") or "").strip(),
                "profile": {locus: (row.get(locus) or "").strip() for locus in loci},
            }
        return mapping

    left_map = _sample_to_profile(left_tsv)
    right_map = _sample_to_profile(right_tsv)
    all_samples = sorted(set(left_map) | set(right_map))

    rows: list[dict[str, object]] = []
    summary = {
        "matched_samples": 0,
        "same_st": 0,
        "different_st": 0,
        "samples_with_locus_differences": 0,
        "left_only": 0,
        "right_only": 0,
    }
    for sample_id in all_samples:
        left_entry = left_map.get(sample_id)
        right_entry = right_map.get(sample_id)
        left_st = str(left_entry["st"]) if left_entry else ""
        right_st = str(right_entry["st"]) if right_entry else ""
        differing_loci_count = 0
        if left_entry is not None and right_entry is not None:
            summary["matched_samples"] += 1
            if left_st == right_st:
                status = "same_st"
                summary["same_st"] += 1
            else:
                status = "different_st"
                summary["different_st"] += 1

            left_profile = cast(dict[str, str], left_entry["profile"])
            right_profile = cast(dict[str, str], right_entry["profile"])
            differing_loci_count = sum(
                1
                for locus in set(left_profile) | set(right_profile)
                if str(left_profile.get(locus, "")) != str(right_profile.get(locus, ""))
            )
            if differing_loci_count > 0:
                summary["samples_with_locus_differences"] += 1
        elif left_entry is not None:
            status = "left_only"
            summary["left_only"] += 1
        else:
            status = "right_only"
            summary["right_only"] += 1
        rows.append(
            {
                "sample_id": sample_id,
                "left_st": left_st,
                "right_st": right_st,
                "status": status,
                "differing_loci_count": differing_loci_count,
            }
        )

    return {"summary": summary, "rows": rows}
