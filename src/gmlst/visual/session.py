"""Stateful visual analysis session & store shared by MCP and CLI rendering."""

from __future__ import annotations

import copy
import csv
import json
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, cast

from gmlst.visual._api_helpers import (
    EXPORT_SCHEMA_VERSION,
    _build_table_rows,
    _choose_root_id,
    _cluster_nodes,
    _suggest_color_fields,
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
from gmlst.visual.render_layout import COLOR_SCHEMES, build_newick_from_mst
from gmlst.visual.render_svg import rasterize_svg_to_png, render_mst_svg

DEFAULT_VISUAL_OPTIONS: dict[str, Any] = {
    "analysis_view": "graph",
    "layout_mode": "grapetree",
    "edge_length_mode": "log",
    "edge_length_scale": 1.0,
    "long_branch_mode": "normal",
    "long_branch_threshold": 0.0,
    "max_weight": "",
    "collapse_threshold": 0,
    "color_by": "",
    "color_scheme": "default",
    "shape_by": "",
    "node_label_field": "",
    "label_mode": "auto",
    "show_node_labels": True,
    "show_node_counts": True,
    "scale_node_size": True,
    "node_scale": 1.0,
    "show_edge_labels": False,
    "show_directed_arrows": False,
    "show_svg_legend": True,
    "show_scale_bar": True,
    "svg_legend_pos": None,
    "manual_root_id": None,
    "cluster_filter": "",
    "custom_node_colors": {},
    "node_position_overrides": {},
    "hidden_node_ids": {},
    "hidden_legend_values": {},
    "theme": "light",
    "width": 1400,
    "height": 900,
}

_VALID_LAYOUT_MODES = ("grapetree", "radial", "tree")
_VALID_EDGE_LENGTH_MODES = ("linear", "log", "sqrt")
_VALID_LONG_BRANCH_MODES = ("normal", "shorten", "hide")
_VALID_LABEL_MODES = ("auto", "all", "off")
_VALID_THEMES = ("light", "dark", "auto")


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
    options: dict[str, Any] = field(
        default_factory=lambda: copy.deepcopy(DEFAULT_VISUAL_OPTIONS)
    )
    nodes: list[dict[str, Any]] = field(default_factory=list)
    edges: list[dict[str, Any]] = field(default_factory=list)
    table_rows: list[dict[str, Any]] = field(default_factory=list)
    cluster_summary: list[dict[str, Any]] = field(default_factory=list)
    metadata_fields: list[str] = field(default_factory=list)
    suggested_color_fields: list[str] = field(default_factory=list)
    default_color_field: str | None = None
    default_root_id: int | None = None
    locus_names: list[str] = field(default_factory=list)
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

        raw_nodes, edges, metadata_fields = build_mst_from_tsv(
            self.tsv_text,
            include_missing=self.include_missing,
            multicopy_as_missing=self.multicopy_as_missing,
            aggregate_profiles=self.aggregate_profiles,
            metadata_text=self.metadata_text or None,
            method=self.method,
            force_large=self.force_large,
        )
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
        self.default_root_id = _choose_root_id(nodes, edges)
        self.locus_names = _extract_locus_names(self.tsv_text, metadata_fields)
        self._matrix_cache = None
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
            if key not in DEFAULT_VISUAL_OPTIONS:
                raise ValueError(
                    f"Unknown visual option {key!r}. Valid options: "
                    f"{', '.join(sorted(DEFAULT_VISUAL_OPTIONS))}"
                )
            if key == "layout_mode" and value not in _VALID_LAYOUT_MODES:
                raise ValueError(
                    f"layout_mode must be one of {_VALID_LAYOUT_MODES}, got {value!r}"
                )
            if key == "edge_length_mode" and value not in _VALID_EDGE_LENGTH_MODES:
                raise ValueError(
                    f"edge_length_mode must be one of {_VALID_EDGE_LENGTH_MODES}"
                )
            if key == "long_branch_mode" and value not in _VALID_LONG_BRANCH_MODES:
                raise ValueError(
                    f"long_branch_mode must be one of {_VALID_LONG_BRANCH_MODES}"
                )
            if key == "label_mode" and value not in _VALID_LABEL_MODES:
                raise ValueError(f"label_mode must be one of {_VALID_LABEL_MODES}")
            if key == "theme" and value not in _VALID_THEMES:
                raise ValueError(f"theme must be one of {_VALID_THEMES}")
            if key == "color_scheme" and value not in COLOR_SCHEMES:
                raise ValueError(
                    f"color_scheme must be one of {tuple(COLOR_SCHEMES.keys())}"
                )
            if key in ("width", "height"):
                ival = int(value)
                if ival < 320 or ival > 6000:
                    raise ValueError(f"{key} must be between 320 and 6000")
                self.options[key] = ival
                continue
            self.options[key] = copy.deepcopy(value)

        return copy.deepcopy(self.options)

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

        pairs: list[dict[str, Any]] = []
        for pos_i, i in enumerate(keep_indices):
            for j in keep_indices[pos_i + 1 :]:
                dist = int(matrix[i][j])
                if threshold is None or dist <= threshold:
                    pairs.append(
                        {"left": labels[i], "right": labels[j], "distance": dist}
                    )
        pairs.sort(key=lambda item: (item["distance"], item["left"], item["right"]))
        safe_max = max(1, min(1000, int(max_pairs)))
        result: dict[str, Any] = {
            "session_id": self.session_id,
            "sample_count": len(keep_indices),
            "threshold": threshold,
            "cluster_id": cluster_id,
            "matching_pair_count": len(pairs),
            "pairs": pairs[:safe_max],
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
        svg_text, meta = render_mst_svg(
            self.nodes,
            self.edges,
            options=self.options,
            default_root_id=self.default_root_id,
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
        else:
            raise ValueError(
                f"Unsupported export kind {kind!r}; choose from "
                "session_json, newick, graph_json, table_tsv"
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
