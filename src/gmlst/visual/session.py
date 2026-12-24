"""Stateful visual analysis session & store shared by MCP and CLI rendering."""

from __future__ import annotations

import copy
import csv
import heapq
import json
import uuid
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, cast

from gmlst.visual._api_helpers import (
    DEFAULT_HC_THRESHOLDS,
    EXPORT_SCHEMA_VERSION,
    _build_table_rows,
    _choose_root_id,
    _cluster_nodes,
    _suggest_color_fields,
    compute_hierarchical_clusters,
)
from gmlst.visual.mst import (
    VALID_MST_METHODS,
    MstMethod,
    build_allele_heatmap_from_tsv,
    build_distance_matrix_from_tsv,
    build_mst_from_tsv,
)
from gmlst.visual.mst_shared import (
    META_COLUMNS,
    _sample_key_for,
    _sniff_delimiter,
)
from gmlst.visual.mst_summary import summarize_mst_payload
from gmlst.visual.pair_detail import build_pair_detail_from_tsv
from gmlst.visual.render_layout import (
    COLOR_SCHEMES,
    auto_node_scale,
    build_newick_from_mst,
    compute_mst_layout,
    node_radius,
)
from gmlst.visual.render_svg import rasterize_svg_to_png, render_mst_svg


class _MaxHeapPair:
    """Invert ``(distance, left, right)`` order for bounded top-K max-heap."""

    __slots__ = ("distance", "left", "right")

    def __init__(self, distance: int, left: str, right: str) -> None:
        self.distance = distance
        self.left = left
        self.right = right

    def __lt__(self, other: _MaxHeapPair) -> bool:
        if self.distance != other.distance:
            return self.distance > other.distance
        if self.left != other.left:
            return self.left > other.left
        return self.right > other.right


_VALID_LAYOUT_MODES = ("grapetree", "radial", "tree")
_VALID_EDGE_LENGTH_MODES = ("linear", "log", "sqrt")
_VALID_LONG_BRANCH_MODES = ("normal", "shorten", "hide")
_VALID_LABEL_MODES = ("auto", "all", "off")
_VALID_THEMES = ("light", "dark", "auto")


@dataclass(slots=True)
class VisualOptions:
    """Typed single source of truth for visual layout and styling options."""

    analysis_view: str = "graph"
    layout_mode: str = "grapetree"
    edge_length_mode: str = "log"
    edge_length_scale: float = 1.0
    long_branch_mode: str = "normal"
    long_branch_threshold: float = 0.0
    max_weight: str = ""
    collapse_threshold: int = 0
    collapsed_nodes: dict[str, Any] = field(default_factory=dict)
    color_by: str = ""
    color_scheme: str = "default"
    shape_by: str = ""
    node_label_field: str = ""
    label_mode: str = "auto"
    show_node_labels: bool = True
    show_node_counts: bool = True
    scale_node_size: bool = True
    node_scale: float = 1.0
    show_edge_labels: bool = False
    show_directed_arrows: bool = False
    show_svg_legend: bool = True
    show_scale_bar: bool = True
    svg_legend_pos: dict[str, Any] | None = None
    manual_root_id: int | None = None
    cluster_filter: str = ""
    custom_node_colors: dict[str, str] = field(default_factory=dict)
    node_position_overrides: dict[str, Any] = field(default_factory=dict)
    hidden_node_ids: dict[str, bool] = field(default_factory=dict)
    hidden_legend_values: dict[str, bool] = field(default_factory=dict)
    theme: str = "light"
    width: int = 1400
    height: int = 900

    def to_dict(self) -> dict[str, Any]:
        """Return an isolated dictionary snapshot of all visual options."""
        return asdict(self)


DEFAULT_VISUAL_OPTIONS: dict[str, Any] = VisualOptions().to_dict()

_ENUM_OPTION_CHOICES: dict[str, tuple[str, ...]] = {
    "layout_mode": _VALID_LAYOUT_MODES,
    "edge_length_mode": _VALID_EDGE_LENGTH_MODES,
    "long_branch_mode": _VALID_LONG_BRANCH_MODES,
    "label_mode": _VALID_LABEL_MODES,
    "theme": _VALID_THEMES,
}


def validate_visual_option(key: str, value: Any) -> Any:
    """Validate and clone a single visual option key/value pair."""
    if key not in DEFAULT_VISUAL_OPTIONS:
        raise ValueError(
            f"Unknown visual option {key!r}. Valid options: "
            f"{', '.join(sorted(DEFAULT_VISUAL_OPTIONS))}"
        )
    if key in _ENUM_OPTION_CHOICES:
        choices = _ENUM_OPTION_CHOICES[key]
        if value not in choices:
            if key == "layout_mode":
                raise ValueError(f"layout_mode must be one of {choices}, got {value!r}")
            raise ValueError(f"{key} must be one of {choices}")
        return value
    if key == "color_scheme":
        if value not in COLOR_SCHEMES:
            raise ValueError(
                f"color_scheme must be one of {tuple(COLOR_SCHEMES.keys())}"
            )
        return value
    if key in ("width", "height"):
        ival = int(value)
        if ival < 320 or ival > 6000:
            raise ValueError(f"{key} must be between 320 and 6000")
        return ival
    return copy.deepcopy(value)


def _extract_locus_names(tsv_text: str, metadata_fields: list[str]) -> list[str]:
    """Extract ordered locus names from the TSV header line."""
    header_line = next(
        (
            line
            for line in tsv_text.splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        ),
        "",
    )
    if not header_line:
        return []
    delimiter = _sniff_delimiter(header_line)
    headers = [
        cell.strip() for cell in next(csv.reader([header_line], delimiter=delimiter))
    ]
    if len(headers) <= 1:
        return []
    sample_key = _sample_key_for(headers)
    meta_set = {f.lower() for f in metadata_fields} | {m.lower() for m in META_COLUMNS}
    return [
        col
        for col in headers
        if col and col != sample_key and col.lower() not in meta_set
    ]


@dataclass
class VisualSession:
    """In-memory stateful session mirroring ``gmlst visual web``."""

    session_id: str
    tsv_text: str
    metadata_text: str = ""
    allele_fasta_text: str = ""
    profile_source: str = ""
    metadata_source: str = ""
    method: MstMethod = "grapetree_classic"
    cluster_threshold: int = 1
    include_missing: bool = False
    multicopy_as_missing: bool = False
    aggregate_profiles: bool = True
    force_large: bool = False
    options: dict[str, Any] = field(default_factory=lambda: VisualOptions().to_dict())
    nodes: list[dict[str, Any]] = field(default_factory=list)
    edges: list[dict[str, Any]] = field(default_factory=list)
    table_rows: list[dict[str, Any]] = field(default_factory=list)
    cluster_summary: list[dict[str, Any]] = field(default_factory=list)
    metadata_fields: list[str] = field(default_factory=list)
    suggested_color_fields: list[str] = field(default_factory=list)
    default_color_field: str | None = None
    default_root_id: int | None = None
    locus_names: list[str] = field(default_factory=list)
    _raw_mst_cache: (
        tuple[
            tuple[str, bool, bool, bool],
            tuple[list[dict[str, Any]], list[dict[str, Any]], list[str]],
        ]
        | None
    ) = None
    _graph_revision: int = 0
    _layout_cache: (
        tuple[
            tuple[Any, ...],
            tuple[dict[int, tuple[float, float]], dict[int, int], dict[int, list[int]]],
        ]
        | None
    ) = None
    _matrix_cache: tuple[tuple[bool, bool, bool], dict[str, Any]] | None = None
    _heatmap_cache: tuple[bool, dict[str, Any]] | None = None

    def build_mst(
        self,
        *,
        method: str | None = None,
        cluster_threshold: int | None = None,
        include_missing: bool | None = None,
        multicopy_as_missing: bool | None = None,
        aggregate_profiles: bool | None = None,
    ) -> dict[str, Any]:
        """Compute MST, clusters, table rows, and return compact LLM summary."""
        if method is not None:
            if method not in VALID_MST_METHODS:
                raise ValueError(
                    f"Unsupported MST method {method!r}; "
                    f"choose from {', '.join(VALID_MST_METHODS)}"
                )
            self.method = cast(MstMethod, method)
        if cluster_threshold is not None:
            if int(cluster_threshold) < 0:
                raise ValueError("cluster_threshold must be >= 0")
            self.cluster_threshold = int(cluster_threshold)
        if include_missing is not None:
            self.include_missing = bool(include_missing)
        if multicopy_as_missing is not None:
            self.multicopy_as_missing = bool(multicopy_as_missing)
        if aggregate_profiles is not None:
            self.aggregate_profiles = bool(aggregate_profiles)

        mst_key = (
            str(self.method),
            self.include_missing,
            self.multicopy_as_missing,
            self.aggregate_profiles,
        )
        if self._raw_mst_cache is not None and self._raw_mst_cache[0] == mst_key:
            raw_nodes, edges, metadata_fields = self._raw_mst_cache[1]
            rebuilt_raw = False
        else:
            raw_nodes, edges, metadata_fields = build_mst_from_tsv(
                self.tsv_text,
                include_missing=self.include_missing,
                multicopy_as_missing=self.multicopy_as_missing,
                aggregate_profiles=self.aggregate_profiles,
                metadata_text=self.metadata_text or None,
                method=self.method,
                force_large=self.force_large,
            )
            self._raw_mst_cache = (mst_key, (raw_nodes, edges, metadata_fields))
            self._graph_revision += 1
            self._layout_cache = None
            rebuilt_raw = True

        nodes, cluster_summary = _cluster_nodes(
            raw_nodes,
            edges,
            threshold=self.cluster_threshold,
        )
        suggested, default_color = _suggest_color_fields(nodes, metadata_fields)

        self.nodes = nodes
        self.edges = edges
        self.table_rows = _build_table_rows(nodes)
        self.cluster_summary = cluster_summary
        self.metadata_fields = metadata_fields
        self.suggested_color_fields = suggested
        self.default_color_field = default_color
        if rebuilt_raw or self.default_root_id is None:
            self.default_root_id = _choose_root_id(nodes, edges)
        if rebuilt_raw or not self.locus_names:
            self.locus_names = _extract_locus_names(self.tsv_text, metadata_fields)

        matrix_key = (
            self.include_missing,
            self.multicopy_as_missing,
            self.aggregate_profiles,
        )
        if self._matrix_cache is not None and self._matrix_cache[0] != matrix_key:
            self._matrix_cache = None
        if (
            self._heatmap_cache is not None
            and self._heatmap_cache[0] != self.aggregate_profiles
        ):
            self._heatmap_cache = None

        if not self.options.get("color_by") and default_color:
            self.options["color_by"] = default_color

        return self.mst_summary()

    def ensure_mst(self) -> None:
        if not self.nodes and self.tsv_text.strip():
            self.build_mst()

    def mst_summary(self) -> dict[str, Any]:
        """Return compact LLM-friendly digest of the active MST."""
        self.ensure_mst()
        summary = summarize_mst_payload(
            {
                "nodes": self.nodes,
                "edges": self.edges,
                "metadata_fields": self.metadata_fields,
                "aggregate_profiles": self.aggregate_profiles,
            }
        )
        return {
            "session_id": self.session_id,
            "method": self.method,
            "cluster_threshold": self.cluster_threshold,
            "sample_count": sum(int(n.get("member_count", 1)) for n in self.nodes),
            "node_count": len(self.nodes),
            "edge_count": len(self.edges),
            "locus_count": len(self.locus_names),
            "cluster_count": len(self.cluster_summary),
            "metadata_fields": self.metadata_fields,
            "suggested_color_fields": self.suggested_color_fields,
            "default_root_id": self.default_root_id,
            "summary": summary,
        }

    def configure(self, patch: dict[str, Any]) -> dict[str, Any]:
        """Validate and apply visual style/layout option updates."""
        if not isinstance(patch, dict):
            raise ValueError("options must be a JSON object")

        for key, value in patch.items():
            self.options[key] = validate_visual_option(key, value)

        return copy.deepcopy(self.options)

    def inspect_hiercc(
        self,
        *,
        thresholds: Sequence[int] | None = None,
        query: str = "",
        limit: int = 100,
        offset: int = 0,
    ) -> dict[str, Any]:
        """Compute multi-threshold HierCC-style clusters over the active MST."""
        self.ensure_mst()
        hc = compute_hierarchical_clusters(
            self.nodes,
            self.edges,
            thresholds=thresholds if thresholds is not None else DEFAULT_HC_THRESHOLDS,
        )
        rows = hc["rows"]
        q = query.strip().lower()
        if q:
            rows = [
                row
                for row in rows
                if q
                in " ".join(
                    [
                        str(row["node_id"]),
                        str(row["sample_id"]),
                        str(row["label"]),
                        *(str(m) for m in row.get("members", [])[:20]),
                        *(str(v) for v in (row.get("metadata") or {}).values()),
                    ]
                ).lower()
            ]
        safe_offset = max(0, int(offset))
        safe_limit = max(1, min(500, int(limit)))
        return {
            "session_id": self.session_id,
            "thresholds": hc["thresholds"],
            "columns": hc["columns"],
            "cluster_counts": hc["cluster_counts"],
            "total_nodes": len(hc["rows"]),
            "matching_nodes": len(rows),
            "offset": safe_offset,
            "limit": safe_limit,
            "rows": rows[safe_offset : safe_offset + safe_limit],
        }

    def inspect_clusters(self, limit: int = 50) -> dict[str, Any]:
        self.ensure_mst()
        safe_limit = max(1, min(500, int(limit)))
        clusters = [
            {
                "cluster_id": c["cluster_id"],
                "sample_count": c["sample_count"],
                "node_count": c["node_count"],
                "members_preview": c["members"][:20],
                "truncated_members": max(0, len(c["members"]) - 20),
            }
            for c in self.cluster_summary[:safe_limit]
        ]
        return {
            "session_id": self.session_id,
            "cluster_threshold": self.cluster_threshold,
            "total_clusters": len(self.cluster_summary),
            "clusters": clusters,
        }

    def _get_or_compute_layout(
        self,
    ) -> (
        tuple[dict[int, tuple[float, float]], dict[int, int], dict[int, list[int]]]
        | None
    ):
        """Return cached layout for active uncollapsed nodes, or compute and cache."""
        opts = self.options
        collapse_threshold = float(opts.get("collapse_threshold", 0.0) or 0.0)
        collapsed_nodes = opts.get("collapsed_nodes") or {}
        if collapse_threshold > 0.0 or any(bool(v) for v in collapsed_nodes.values()):
            return None

        cluster_filter = str(opts.get("cluster_filter", "") or "").strip()
        hidden_raw = opts.get("hidden_node_ids") or {}
        hidden_ids = tuple(sorted(int(k) for k, v in hidden_raw.items() if v))
        overrides_raw = opts.get("node_position_overrides") or {}
        overrides_key = tuple(
            sorted(
                (str(k), float(v.get("x", 0.0)), float(v.get("y", 0.0)))
                for k, v in overrides_raw.items()
                if isinstance(v, dict)
            )
        )
        manual_root = opts.get("manual_root_id")
        root_id = (
            int(manual_root) if manual_root not in (None, "") else self.default_root_id
        )
        layout_key: tuple[Any, ...] = (
            self._graph_revision,
            self.cluster_threshold if cluster_filter else -1,
            cluster_filter,
            hidden_ids,
            root_id,
            str(opts.get("layout_mode", "grapetree")),
            str(opts.get("edge_length_mode", "log")),
            float(opts.get("edge_length_scale", 1.0)),
            str(opts.get("long_branch_mode", "normal")),
            float(opts.get("long_branch_threshold", 0.0) or 0.0),
            bool(opts.get("scale_node_size", True)),
            float(opts.get("node_scale", 1.0)),
            overrides_key,
        )
        if self._layout_cache is not None and self._layout_cache[0] == layout_key:
            return self._layout_cache[1]

        hidden_set = set(hidden_ids)
        active_nodes = [
            n
            for n in self.nodes
            if int(n["id"]) not in hidden_set
            and (not cluster_filter or str(n.get("cluster_id", "")) == cluster_filter)
        ]
        active_ids = {int(n["id"]) for n in active_nodes}
        active_edges = [
            e
            for e in self.edges
            if int(e["source"]) in active_ids and int(e["target"]) in active_ids
        ]
        auto_scale = auto_node_scale(len(active_nodes))
        radii = {
            int(n["id"]): node_radius(
                n,
                scale_node_size=bool(opts.get("scale_node_size", True)),
                node_scale=float(opts.get("node_scale", 1.0)),
                auto_scale=auto_scale,
            )
            for n in active_nodes
        }
        computed = compute_mst_layout(
            active_nodes,
            active_edges,
            root_id=root_id,
            layout_mode=str(opts.get("layout_mode", "grapetree")),
            edge_length_mode=str(opts.get("edge_length_mode", "log")),
            edge_length_scale=float(opts.get("edge_length_scale", 1.0)),
            long_branch_mode=str(opts.get("long_branch_mode", "normal")),
            long_branch_threshold=float(opts.get("long_branch_threshold", 0.0) or 0.0),
            node_radii=radii,
            position_overrides=overrides_raw,
        )
        self._layout_cache = (layout_key, computed)
        return computed

    def inspect_nodes(
        self,
        *,
        cluster_id: int | None = None,
        query: str = "",
        limit: int = 100,
        offset: int = 0,
    ) -> dict[str, Any]:
        """Return paginated node IDs, metadata, and current layout coordinates."""
        self.ensure_mst()
        layout = self._get_or_compute_layout()
        positions = layout[0] if layout is not None else {}
        q = query.strip().lower()
        rows: list[dict[str, Any]] = []
        for row in self.table_rows:
            if cluster_id is not None and int(row["cluster_id"]) != int(cluster_id):
                continue
            if q:
                haystack = " ".join(
                    [
                        str(row["id"]),
                        str(row["sample_id"]),
                        str(row["label"]),
                        *(str(m) for m in row.get("members", [])[:20]),
                        *(str(v) for v in (row.get("meta") or {}).values()),
                    ]
                ).lower()
                if q not in haystack:
                    continue
            nid = int(row["id"])
            pos = positions.get(nid)
            rows.append(
                {
                    "node_id": nid,
                    "label": row["label"],
                    "sample_id": row["sample_id"],
                    "cluster_id": int(row["cluster_id"]),
                    "member_count": int(row["member_count"]),
                    "x": round(pos[0], 2) if pos is not None else None,
                    "y": round(pos[1], 2) if pos is not None else None,
                    "metadata": row["meta"],
                }
            )
        rows.sort(
            key=lambda item: (-item["member_count"], item["label"], item["node_id"])
        )
        safe_offset = max(0, int(offset))
        safe_limit = max(1, min(500, int(limit)))
        return {
            "session_id": self.session_id,
            "total_nodes": len(self.table_rows),
            "matching_nodes": len(rows),
            "offset": safe_offset,
            "limit": safe_limit,
            "nodes": rows[safe_offset : safe_offset + safe_limit],
        }

    def inspect_sample(
        self,
        sample_id: str,
        *,
        allele_query: str = "",
        allele_status: str = "all",
        limit: int = 100,
        offset: int = 0,
    ) -> dict[str, Any]:
        self.ensure_mst()
        target = sample_id.strip()
        row = next(
            (
                r
                for r in self.table_rows
                if r["sample_id"] == target
                or r["label"] == target
                or target in r.get("members", [])
            ),
            None,
        )
        if row is None:
            raise ValueError(f"Sample {sample_id!r} not found in session")

        parts = (
            str(row.get("profile_key", "")).split("|") if row.get("profile_key") else []
        )
        use_names = len(self.locus_names) == len(parts)
        entries: list[dict[str, Any]] = []
        called = 0
        for idx, raw_val in enumerate(parts):
            trimmed = raw_val.strip()
            missing = trimmed == ""
            if not missing:
                called += 1
            entries.append(
                {
                    "index": idx + 1,
                    "locus": self.locus_names[idx] if use_names else f"Locus {idx + 1}",
                    "allele": "-" if missing else trimmed,
                    "missing": missing,
                }
            )
        total = len(entries)
        missing_count = total - called
        q = allele_query.strip().lower()
        filtered = [
            e
            for e in entries
            if (allele_status != "called" or not e["missing"])
            and (allele_status != "missing" or e["missing"])
            and (not q or q in e["locus"].lower() or q in e["allele"].lower())
        ]
        safe_offset = max(0, int(offset))
        safe_limit = max(1, min(500, int(limit)))
        page = filtered[safe_offset : safe_offset + safe_limit]

        return {
            "session_id": self.session_id,
            "node_id": row["id"],
            "sample_id": row["sample_id"],
            "label": row["label"],
            "cluster_id": row["cluster_id"],
            "member_count": row["member_count"],
            "members": row["members"][:50],
            "metadata": row["meta"],
            "profile_stats": {
                "total_loci": total,
                "called_loci": called,
                "missing_loci": missing_count,
                "completeness_pct": round((called / total) * 100.0, 2)
                if total
                else 0.0,
            },
            "filtered_loci_count": len(filtered),
            "offset": safe_offset,
            "limit": safe_limit,
            "alleles": page,
        }

    def inspect_pair_diff(
        self,
        left_label: str,
        right_label: str,
        *,
        scheme_id: str = "",
        focus_locus: str = "",
        max_differences: int = 100,
    ) -> dict[str, Any]:
        self.ensure_mst()
        detail = build_pair_detail_from_tsv(
            self.tsv_text,
            left_label=left_label,
            right_label=right_label,
            include_missing=self.include_missing,
            multicopy_as_missing=self.multicopy_as_missing,
            aggregate_profiles=self.aggregate_profiles,
            metadata_text=self.metadata_text or None,
            scheme_id=scheme_id,
            allele_fasta=self.allele_fasta_text,
            focus_locus=focus_locus,
        )
        diffs = list(detail.get("differences", []))
        safe_max = max(1, min(500, int(max_differences)))
        detail["total_differences_returned"] = min(len(diffs), safe_max)
        detail["differences_truncated"] = max(0, len(diffs) - safe_max)
        detail["differences"] = diffs[:safe_max]
        return detail

    def inspect_matrix(
        self,
        *,
        threshold: int | None = None,
        cluster_id: int | None = None,
        max_pairs: int = 100,
    ) -> dict[str, Any]:
        self.ensure_mst()
        cache_key = (
            self.include_missing,
            self.multicopy_as_missing,
            self.aggregate_profiles,
        )
        if self._matrix_cache is None or self._matrix_cache[0] != cache_key:
            labels, matrix, nodes, _meta = build_distance_matrix_from_tsv(
                self.tsv_text,
                include_missing=self.include_missing,
                multicopy_as_missing=self.multicopy_as_missing,
                aggregate_profiles=self.aggregate_profiles,
                metadata_text=self.metadata_text or None,
                force_large=self.force_large,
            )
            self._matrix_cache = (
                cache_key,
                {"labels": labels, "matrix": matrix, "nodes": nodes},
            )
        cached = self._matrix_cache[1]
        labels: list[str] = cached["labels"]
        matrix: list[list[int]] = cached["matrix"]

        keep_indices = list(range(len(labels)))
        if cluster_id is not None:
            cid_by_label = {r["label"]: r["cluster_id"] for r in self.table_rows}
            keep_indices = [
                i for i, lbl in enumerate(labels) if cid_by_label.get(lbl) == cluster_id
            ]

        safe_max = max(1, min(1000, int(max_pairs)))
        matching_pair_count = 0
        top_heap: list[_MaxHeapPair] = []
        for pos_i, i in enumerate(keep_indices):
            row_i = matrix[i]
            lbl_i = labels[i]
            for j in keep_indices[pos_i + 1 :]:
                dist = int(row_i[j])
                if threshold is not None and dist > threshold:
                    continue
                matching_pair_count += 1
                cand = _MaxHeapPair(dist, lbl_i, labels[j])
                if len(top_heap) < safe_max:
                    heapq.heappush(top_heap, cand)
                elif top_heap[0] < cand:
                    heapq.heapreplace(top_heap, cand)

        top_pairs = sorted(
            top_heap, key=lambda item: (item.distance, item.left, item.right)
        )
        result: dict[str, Any] = {
            "session_id": self.session_id,
            "sample_count": len(keep_indices),
            "threshold": threshold,
            "cluster_id": cluster_id,
            "matching_pair_count": matching_pair_count,
            "pairs": [
                {"left": item.left, "right": item.right, "distance": item.distance}
                for item in top_pairs
            ],
        }
        # Include full compact square matrix only when small enough for LLM context
        if len(keep_indices) <= 30:
            result["labels"] = [labels[i] for i in keep_indices]
            result["matrix"] = [
                [int(matrix[i][j]) for j in keep_indices] for i in keep_indices
            ]
        return result

    def inspect_heatmap(
        self,
        *,
        locus_query: str = "",
        polymorphic_only: bool = True,
        max_loci: int = 40,
    ) -> dict[str, Any]:
        self.ensure_mst()
        if (
            self._heatmap_cache is None
            or self._heatmap_cache[0] != self.aggregate_profiles
        ):
            labels, loci, cells, _nodes, _meta = build_allele_heatmap_from_tsv(
                self.tsv_text,
                aggregate_profiles=self.aggregate_profiles,
                metadata_text=self.metadata_text or None,
                force_large=self.force_large,
            )
            self._heatmap_cache = (
                self.aggregate_profiles,
                {"labels": labels, "loci": loci, "cells": cells},
            )
        cached = self._heatmap_cache[1]
        labels: list[str] = cached["labels"]
        loci: list[str] = cached["loci"]
        cells: list[list[dict[str, Any]]] = cached["cells"]

        q = locus_query.strip().lower()
        selected: list[dict[str, Any]] = []
        for col_idx, locus in enumerate(loci):
            if q and q not in locus.lower():
                continue
            vals = [str(row[col_idx].get("value", "")) for row in cells]
            present_vals = [
                str(row[col_idx].get("value", ""))
                for row in cells
                if row[col_idx].get("state") != "missing"
            ]
            distinct = sorted(set(present_vals))
            missing_n = len(vals) - len(present_vals)
            if polymorphic_only and len(distinct) <= 1 and missing_n == 0:
                continue
            selected.append(
                {
                    "locus": locus,
                    "distinct_alleles": len(distinct),
                    "missing_samples": missing_n,
                    "top_alleles": distinct[:10],
                }
            )
        selected.sort(
            key=lambda item: (
                -item["distinct_alleles"],
                -item["missing_samples"],
                item["locus"],
            )
        )
        safe_max = max(1, min(300, int(max_loci)))
        return {
            "session_id": self.session_id,
            "sample_count": len(labels),
            "total_loci": len(loci),
            "matching_loci_count": len(selected),
            "loci": selected[:safe_max],
        }

    def render(
        self,
        *,
        fmt: str = "svg",
        output_path: Path | None = None,
        scale: float = 2.0,
    ) -> tuple[str, bytes | None, dict[str, Any]]:
        """Render current MST view to SVG (and optional PNG bytes)."""
        self.ensure_mst()
        precomputed = self._get_or_compute_layout()
        svg_text, meta = render_mst_svg(
            self.nodes,
            self.edges,
            options=self.options,
            default_root_id=self.default_root_id,
            precomputed_layout=precomputed,
        )
        fmt_norm = fmt.strip().lower()
        if fmt_norm not in ("svg", "png"):
            raise ValueError(f"Unsupported render format {fmt!r}; use 'svg' or 'png'")

        png_bytes: bytes | None = None
        if fmt_norm == "png":
            png_bytes, backend = rasterize_svg_to_png(
                svg_text,
                width=int(meta["width"]),
                height=int(meta["height"]),
                scale=scale,
            )
            meta["png_backend"] = backend
            meta["png_bytes"] = len(png_bytes)
            if output_path is not None:
                output_path.parent.mkdir(parents=True, exist_ok=True)
                output_path.write_bytes(png_bytes)
                meta["output_path"] = str(output_path)
        elif output_path is not None:
            output_path.parent.mkdir(parents=True, exist_ok=True)
            output_path.write_text(svg_text, encoding="utf-8")
            meta["output_path"] = str(output_path)

        return svg_text, png_bytes, meta

    def build_session_json_payload(self) -> dict[str, Any]:
        """Build a ``gmlst visual web``-compatible Session JSON snapshot."""
        self.ensure_mst()
        sample_count = sum(int(n.get("member_count", 1)) for n in self.nodes)
        return {
            "schema_version": EXPORT_SCHEMA_VERSION,
            "exported_from": "gmlst visual mcp",
            "inputs": {
                "tsv": self.tsv_text,
                "metadata_tsv": self.metadata_text,
            },
            "options": {
                **copy.deepcopy(self.options),
                "include_missing": self.include_missing,
                "aggregate_profiles": self.aggregate_profiles,
                "mst_method": self.method,
                "cluster_threshold": self.cluster_threshold,
            },
            "response": {
                "nodes": self.nodes,
                "edges": self.edges,
                "table_rows": self.table_rows,
                "cluster_summary": self.cluster_summary,
                "metadata_fields": self.metadata_fields,
                "sample_count": sample_count,
                "node_count": len(self.nodes),
                "edge_count": len(self.edges),
                "aggregate_profiles": self.aggregate_profiles,
                "layout": {
                    "root_id": self.default_root_id,
                    "mode": "cluster-aware-tree",
                    "node_size_metric": "member_count",
                },
                "suggested_color_fields": self.suggested_color_fields,
                "default_color_field": self.default_color_field,
            },
        }

    def export(
        self,
        kind: str,
        *,
        output_path: Path | None = None,
    ) -> tuple[str, dict[str, Any]]:
        """Export ``session_json``, ``newick``, ``graph_json``, or ``table_tsv``."""
        self.ensure_mst()
        kind_norm = kind.strip().lower()
        if kind_norm == "session_json":
            text = json.dumps(
                self.build_session_json_payload(), ensure_ascii=False, indent=2
            )
        elif kind_norm == "newick":
            root = self.options.get("manual_root_id")
            root_id = int(root) if root not in (None, "") else self.default_root_id
            text = build_newick_from_mst(self.nodes, self.edges, root_id=root_id)
        elif kind_norm == "graph_json":
            payload = {
                "schema_version": EXPORT_SCHEMA_VERSION,
                "exported_from": "gmlst visual mcp",
                "graph": {
                    "nodes": self.nodes,
                    "edges": self.edges,
                    "cluster_summary": self.cluster_summary,
                    "metadata_fields": self.metadata_fields,
                },
            }
            text = json.dumps(payload, ensure_ascii=False, indent=2)
        elif kind_norm == "table_tsv":
            cols = ["sample_id", "cluster_id", "member_count", *self.metadata_fields]
            lines = ["\t".join(cols)]
            for row in self.table_rows:
                meta = row.get("meta") or {}
                vals = [
                    str(row.get("sample_id", "")),
                    str(row.get("cluster_id", "")),
                    str(row.get("member_count", "")),
                    *(str(meta.get(f, "")) for f in self.metadata_fields),
                ]
                lines.append("\t".join(vals))
            text = "\n".join(lines) + "\n"
        elif kind_norm == "hiercc_tsv":
            hc = compute_hierarchical_clusters(self.nodes, self.edges)
            hc_cols: list[str] = hc["columns"]
            cols = [
                "sample_id",
                "node_id",
                "member_count",
                *hc_cols,
                *self.metadata_fields,
            ]
            lines = ["\t".join(cols)]
            for row in hc["rows"]:
                meta = row.get("metadata") or {}
                hc_vals = row["hc"]
                vals = [
                    str(row.get("sample_id", "")),
                    str(row.get("node_id", "")),
                    str(row.get("member_count", "")),
                    *(str(hc_vals[c]) for c in hc_cols),
                    *(str(meta.get(f, "")) for f in self.metadata_fields),
                ]
                lines.append("\t".join(vals))
            text = "\n".join(lines) + "\n"
        else:
            raise ValueError(
                f"Unsupported export kind {kind!r}; choose from "
                "session_json, newick, graph_json, table_tsv, hiercc_tsv"
            )

        info: dict[str, Any] = {
            "session_id": self.session_id,
            "kind": kind_norm,
            "bytes": len(text.encode("utf-8")),
        }
        if output_path is not None:
            output_path.parent.mkdir(parents=True, exist_ok=True)
            output_path.write_text(text, encoding="utf-8")
            info["output_path"] = str(output_path)
        return text, info


class VisualSessionStore:
    """Manage active in-memory ``VisualSession`` objects for an MCP server."""

    def __init__(self, max_sessions: int = 16) -> None:
        self._max_sessions = max(1, int(max_sessions))
        self._sessions: dict[str, VisualSession] = {}

    def open_session(
        self,
        *,
        profile_path: str | None = None,
        tsv_text: str | None = None,
        metadata_path: str | None = None,
        metadata_text: str | None = None,
        allele_fasta_path: str | None = None,
        allele_fasta_text: str | None = None,
        session_json_path: str | None = None,
        method: str = "grapetree_classic",
        cluster_threshold: int = 1,
        include_missing: bool = False,
        multicopy_as_missing: bool = False,
        aggregate_profiles: bool = True,
        force_large: bool = False,
        auto_build: bool = True,
    ) -> VisualSession:
        restored_opts: dict[str, Any] = {}
        if session_json_path:
            raw_json = json.loads(Path(session_json_path).read_text(encoding="utf-8"))
            if not isinstance(raw_json, dict):
                raise ValueError("session_json_path must contain a JSON object")
            inputs = raw_json.get("inputs") or {}
            tsv_text = str(inputs.get("tsv", "") or "")
            metadata_text = str(inputs.get("metadata_tsv", "") or "")
            opts = raw_json.get("options") or {}
            if isinstance(opts, dict):
                if opts.get("mst_method") in VALID_MST_METHODS:
                    method = str(opts["mst_method"])
                if opts.get("cluster_threshold") is not None:
                    cluster_threshold = int(opts["cluster_threshold"])
                if "include_missing" in opts:
                    include_missing = bool(opts["include_missing"])
                if "aggregate_profiles" in opts:
                    aggregate_profiles = bool(opts["aggregate_profiles"])
                restored_opts = {
                    k: v for k, v in opts.items() if k in DEFAULT_VISUAL_OPTIONS
                }

        resolved_tsv = (
            Path(profile_path).read_text(encoding="utf-8")
            if profile_path
            else (tsv_text or "")
        )
        if not resolved_tsv.strip():
            raise ValueError(
                "Provide profile_path, tsv_text, or a valid session_json_path"
            )

        resolved_meta = (
            Path(metadata_path).read_text(encoding="utf-8")
            if metadata_path
            else (metadata_text or "")
        )
        resolved_fasta = (
            Path(allele_fasta_path).read_text(encoding="utf-8")
            if allele_fasta_path
            else (allele_fasta_text or "")
        )

        # Evict oldest session if at capacity
        while len(self._sessions) >= self._max_sessions:
            oldest_key = next(iter(self._sessions))
            del self._sessions[oldest_key]

        sid = f"vis_{uuid.uuid4().hex[:10]}"
        session = VisualSession(
            session_id=sid,
            tsv_text=resolved_tsv,
            metadata_text=resolved_meta,
            allele_fasta_text=resolved_fasta,
            profile_source=profile_path or session_json_path or "<inline>",
            metadata_source=metadata_path or ("<inline>" if resolved_meta else ""),
            method=cast(
                MstMethod,
                method if method in VALID_MST_METHODS else "grapetree_classic",
            ),
            cluster_threshold=max(0, int(cluster_threshold)),
            include_missing=bool(include_missing),
            multicopy_as_missing=bool(multicopy_as_missing),
            aggregate_profiles=bool(aggregate_profiles),
            force_large=bool(force_large),
        )
        if restored_opts:
            session.configure(restored_opts)
        if auto_build:
            session.build_mst()

        self._sessions[sid] = session
        return session

    def get(self, session_id: str) -> VisualSession:
        if session_id not in self._sessions:
            raise ValueError(
                f"Unknown session_id {session_id!r}. Call visual_open_session first."
            )
        return self._sessions[session_id]

    def close(self, session_id: str) -> bool:
        return self._sessions.pop(session_id, None) is not None

    def list_sessions(self) -> list[dict[str, Any]]:
        return [
            {
                "session_id": s.session_id,
                "profile_source": s.profile_source,
                "metadata_source": s.metadata_source,
                "node_count": len(s.nodes),
                "sample_count": sum(int(n.get("member_count", 1)) for n in s.nodes),
                "cluster_count": len(s.cluster_summary),
                "method": s.method,
                "color_by": s.options.get("color_by", ""),
                "layout_mode": s.options.get("layout_mode", "grapetree"),
            }
            for s in self._sessions.values()
        ]
