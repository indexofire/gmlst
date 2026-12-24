"""Standalone publication-grade MST SVG renderer and optional PNG rasterizer.

Mirrors the visual language of ``gmlst visual web`` (GrapeTree / Radial / Tree
layouts, categorical palettes, pie-chart aggregated hubs, node shapes, dashed
shortened long branches, directed arrows, scale bar, and draggable-compatible
in-graph SVG legend) in pure Python with zero mandatory external dependencies.
"""

from __future__ import annotations

import math
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any
from xml.sax.saxutils import escape

from gmlst.visual.render_layout import (
    auto_node_scale,
    build_color_map,
    build_shape_map,
    build_spanning_forest,
    compute_mst_layout,
    effective_branch_weight,
    node_category_counts,
    node_radius,
    node_shape_path,
    prune_collapsed_subtrees,
    resolve_collapsed_node_ids,
)

LIGHT_THEME: dict[str, str] = {
    "bg": "#ffffff",
    "edge_min": "#cbd5e1",
    "edge_max": "#334155",
    "edge_label": "#475569",
    "label_halo": "#ffffff",
    "node_stroke": "#ffffff",
    "label_text": "#1f2937",
    "label_text_strong": "#0f172a",
    "scale_bg": "rgba(255, 255, 255, 0.92)",
    "scale_stroke": "rgba(203, 213, 225, 0.85)",
    "default_node": "#2563eb",
    "muted_node": "#94a3b8",
}

DARK_THEME: dict[str, str] = {
    "bg": "#0f172a",
    "edge_min": "#475569",
    "edge_max": "#cbd5e1",
    "edge_label": "#94a3b8",
    "label_halo": "#0f172a",
    "node_stroke": "#0f172a",
    "label_text": "#e2e8f0",
    "label_text_strong": "#f8fafc",
    "scale_bg": "rgba(15, 23, 42, 0.92)",
    "scale_stroke": "rgba(71, 85, 105, 0.85)",
    "default_node": "#3b82f6",
    "muted_node": "#64748b",
}

FONT_FAMILY = (
    '"IBM Plex Sans", -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif'
)


def _estimate_text_width(text: str, font_size: float = 11.0) -> float:
    cjk = sum(1 for ch in text if 0x2E80 <= ord(ch) <= 0x9FFF)
    latin = len(text) - cjk
    return cjk * font_size * 1.02 + latin * font_size * 0.62


def _truncate(text: str, max_chars: int = 26) -> str:
    if len(text) <= max_chars:
        return text
    return f"{text[: max(1, max_chars - 1)]}…"


def _pie_slice_path(radius: float, start_angle: float, end_angle: float) -> str:
    x1 = radius * math.cos(start_angle)
    y1 = radius * math.sin(start_angle)
    x2 = radius * math.cos(end_angle)
    y2 = radius * math.sin(end_angle)
    large_arc = 1 if (end_angle - start_angle) > math.pi else 0
    return (
        f"M0,0 L{x1:.2f},{y1:.2f} "
        f"A{radius:.2f},{radius:.2f} 0 {large_arc},1 {x2:.2f},{y2:.2f} Z"
    )


def _label_text_for_node(node: dict[str, Any], label_field: str) -> str:
    if not label_field:
        return str(node.get("label", node.get("id", "")))
    if label_field == "cluster_id":
        cid = node.get("cluster_id")
        return "" if cid is None else f"C{cid}"
    meta = node.get("meta") or {}
    val = str(meta.get(label_field, "")).strip()
    return val or str(node.get("label", ""))


def _nice_scale_step(raw_val: float) -> float:
    if raw_val <= 0:
        return 1.0
    exp = math.floor(math.log10(raw_val))
    base = 10.0**exp
    frac = raw_val / base
    for cand in (1.0, 2.0, 5.0, 10.0):
        if frac <= cand:
            return cand * base
    return 10.0 * base


def _render_legend_svg(
    *,
    color_by: str,
    legend_items: list[dict[str, Any]],
    hidden_legend: dict[str, bool],
    shape_by: str,
    shape_items: list[dict[str, Any]],
    svg_width: int,
    svg_height: int,
    position: dict[str, float] | None,
    theme: dict[str, str],
    max_color_items: int = 20,
    max_shape_items: int = 10,
) -> tuple[str, dict[str, int] | None]:
    has_color = bool(color_by) and bool(legend_items)
    has_shape = bool(shape_by) and bool(shape_items)
    if not has_color and not has_shape:
        return "", None

    pad_x = 12
    pad_y = 10
    title_h = 18
    row_h = 19
    section_gap = 10
    swatch_w = 18
    count_gap = 10
    margin = 20

    sections: list[dict[str, Any]] = []
    max_content_w = 120.0

    if has_color:
        title = _truncate("Cluster" if color_by == "cluster_id" else color_by)
        max_content_w = max(max_content_w, _estimate_text_width(title, 12.0) + 8.0)
        visible = legend_items[:max_color_items]
        overflow = max(0, len(legend_items) - len(visible))
        rows: list[dict[str, Any]] = []
        for item in visible:
            val = str(item["value"])
            dimmed = bool(hidden_legend.get(val))
            label = _truncate(val)
            cnt_str = str(item.get("count", ""))
            row_w = (
                swatch_w
                + _estimate_text_width(label, 11.0)
                + (count_gap + _estimate_text_width(cnt_str, 10.0) if cnt_str else 0.0)
            )
            max_content_w = max(max_content_w, row_w)
            rows.append(
                {
                    "kind": "color",
                    "label": label,
                    "color": str(item["color"]),
                    "count": cnt_str,
                    "dimmed": dimmed,
                }
            )
        more_text = f"+{overflow} more" if overflow > 0 else ""
        if more_text:
            max_content_w = max(
                max_content_w, _estimate_text_width(more_text, 10.5) + 4.0
            )
        sections.append(
            {"kind": "color", "title": title, "rows": rows, "more": more_text}
        )

    if has_shape:
        title = _truncate(shape_by)
        max_content_w = max(max_content_w, _estimate_text_width(title, 12.0) + 8.0)
        visible = shape_items[:max_shape_items]
        overflow = max(0, len(shape_items) - len(visible))
        rows = []
        for item in visible:
            label = _truncate(str(item["value"]))
            cnt_str = str(item.get("count", ""))
            row_w = (
                swatch_w
                + _estimate_text_width(label, 11.0)
                + (count_gap + _estimate_text_width(cnt_str, 10.0) if cnt_str else 0.0)
            )
            max_content_w = max(max_content_w, row_w)
            rows.append(
                {
                    "kind": "shape",
                    "label": label,
                    "shape_index": int(item.get("shape_index", 0)),
                    "count": cnt_str,
                    "dimmed": False,
                }
            )
        more_text = f"+{overflow} more" if overflow > 0 else ""
        if more_text:
            max_content_w = max(
                max_content_w, _estimate_text_width(more_text, 10.5) + 4.0
            )
        sections.append(
            {"kind": "shape", "title": title, "rows": rows, "more": more_text}
        )

    card_w = min(300, max(144, math.ceil(max_content_w + pad_x * 2)))
    cursor_y = float(pad_y)
    laid_out: list[dict[str, Any]] = []
    for s_idx, sec in enumerate(sections):
        divider_y = cursor_y - section_gap / 2.0 if s_idx > 0 else None
        title_y = cursor_y + 12.0
        cursor_y += title_h + 4.0
        placed_rows: list[dict[str, Any]] = []
        for row in sec["rows"]:
            center_y = cursor_y + row_h / 2.0
            cursor_y += row_h
            placed_rows.append({**row, "center_y": center_y})
        more_y = None
        if sec["more"]:
            more_y = cursor_y + 11.0
            cursor_y += 16.0
        if s_idx < len(sections) - 1:
            cursor_y += section_gap
        laid_out.append(
            {
                **sec,
                "divider_y": divider_y,
                "title_y": title_y,
                "rows": placed_rows,
                "more_y": more_y,
            }
        )
    card_h = math.ceil(cursor_y + pad_y)

    default_x = max(8, svg_width - card_w - margin)
    default_y = margin
    raw_x = float(position["x"]) if position and "x" in position else float(default_x)
    raw_y = float(position["y"]) if position and "y" in position else float(default_y)
    x = max(8, min(max(8, svg_width - card_w - 8), round(raw_x)))
    y = max(8, min(max(8, svg_height - card_h - 8), round(raw_y)))

    count_x = card_w - pad_x
    swatch_x = pad_x + 5
    text_x = pad_x + swatch_w
    parts = [
        f'<g class="svg-legend" transform="translate({x}, {y})">',
        (
            f'<rect x="0" y="0" width="{card_w}" height="{card_h}" rx="8" '
            f'fill="{theme["scale_bg"]}" stroke="{theme["scale_stroke"]}" '
            'stroke-width="1"/>'
        ),
    ]
    for sec in laid_out:
        if sec["divider_y"] is not None:
            parts.append(
                f'<line x1="{pad_x}" x2="{card_w - pad_x}" '
                f'y1="{sec["divider_y"]:.1f}" y2="{sec["divider_y"]:.1f}" '
                f'stroke="{theme["scale_stroke"]}" stroke-width="0.8"/>'
            )
        parts.append(
            f'<text x="{pad_x}" y="{sec["title_y"]:.1f}" '
            'font-size="12" font-weight="600" '
            f"font-family='{FONT_FAMILY}' fill=\"{theme['label_text_strong']}\">"
            f"{escape(sec['title'])}</text>"
        )
        for row in sec["rows"]:
            op = ' opacity="0.38"' if row["dimmed"] else ""
            parts.append(f'<g class="svg-legend-row"{op}>')
            cy = row["center_y"]
            if row["kind"] == "color":
                parts.append(
                    f'<circle cx="{swatch_x}" cy="{cy:.1f}" r="5" '
                    f'fill="{escape(row["color"])}" '
                    f'stroke="{theme["node_stroke"]}" stroke-width="1"/>'
                )
            else:
                d_path = node_shape_path(row["shape_index"], 5.0)
                parts.append(
                    f'<g transform="translate({swatch_x}, {cy:.1f})">'
                    f'<path d="{d_path}" fill="{theme["edge_label"]}" '
                    f'stroke="{theme["node_stroke"]}" stroke-width="0.8"/></g>'
                )
            parts.append(
                f'<text x="{text_x}" y="{cy + 3.8:.1f}" font-size="11" '
                f"font-family='{FONT_FAMILY}' fill=\"{theme['label_text']}\">"
                f"{escape(row['label'])}</text>"
            )
            if row["count"]:
                parts.append(
                    f'<text x="{count_x}" y="{cy + 3.5:.1f}" '
                    'text-anchor="end" font-size="10" '
                    f"font-family='{FONT_FAMILY}' fill=\"{theme['edge_label']}\">"
                    f"{escape(row['count'])}</text>"
                )
            parts.append("</g>")
        if sec["more"] and sec["more_y"] is not None:
            parts.append(
                f'<text x="{pad_x}" y="{sec["more_y"]:.1f}" '
                'font-size="10.5" font-style="italic" '
                f"font-family='{FONT_FAMILY}' fill=\"{theme['edge_label']}\">"
                f"{escape(sec['more'])}</text>"
            )
    parts.append("</g>")
    return "\n".join(parts), {"x": x, "y": y, "width": card_w, "height": card_h}


class _SpatialBoxIndex:
    """2D uniform grid spatial hash for O(1) amortized AABB label overlap tests."""

    __slots__ = ("_cell_size", "_cells")

    def __init__(self, cell_size: float = 64.0) -> None:
        self._cell_size = max(8.0, float(cell_size))
        self._cells: dict[tuple[int, int], list[tuple[float, float, float, float]]] = {}

    def _cell_range(
        self, box: tuple[float, float, float, float]
    ) -> tuple[int, int, int, int]:
        x1, y1, x2, y2 = box
        inv = 1.0 / self._cell_size
        return (
            math.floor(x1 * inv),
            math.floor(x2 * inv),
            math.floor(y1 * inv),
            math.floor(y2 * inv),
        )

    def overlaps(self, box: tuple[float, float, float, float]) -> bool:
        x1, y1, x2, y2 = box
        cx0, cx1, cy0, cy1 = self._cell_range(box)
        cells = self._cells
        for cx in range(cx0, cx1 + 1):
            for cy in range(cy0, cy1 + 1):
                bucket = cells.get((cx, cy))
                if not bucket:
                    continue
                for ex1, ey1, ex2, ey2 in bucket:
                    if x1 < ex2 and x2 > ex1 and y1 < ey2 and y2 > ey1:
                        return True
        return False

    def insert(self, box: tuple[float, float, float, float]) -> None:
        cx0, cx1, cy0, cy1 = self._cell_range(box)
        cells = self._cells
        for cx in range(cx0, cx1 + 1):
            for cy in range(cy0, cy1 + 1):
                cells.setdefault((cx, cy), []).append(box)


def render_mst_svg(
    nodes: list[dict[str, Any]],
    edges: list[dict[str, Any]],
    *,
    options: dict[str, Any] | None = None,
    default_root_id: int | None = None,
    precomputed_layout: tuple[
        dict[int, tuple[float, float]],
        dict[int, int],
        dict[int, list[int]],
    ]
    | None = None,
) -> tuple[str, dict[str, Any]]:
    """Render an MST graph to a standalone publication-grade SVG string.

    Returns ``(svg_text, render_meta)`` where ``render_meta`` includes viewport,
    visible node/edge counts, legend bounding box, and active color/shape maps.
    """
    opts = options or {}
    svg_w = max(320, int(opts.get("width", 1400)))
    svg_h = max(240, int(opts.get("height", 900)))
    theme_name = str(opts.get("theme", "light")).lower()
    theme = DARK_THEME if theme_name == "dark" else LIGHT_THEME

    cluster_filter = str(opts.get("cluster_filter", "") or "").strip()
    hidden_nodes_raw = opts.get("hidden_node_ids") or {}
    hidden_node_ids = {int(k) for k, v in hidden_nodes_raw.items() if v}

    active_nodes = [
        n
        for n in nodes
        if int(n["id"]) not in hidden_node_ids
        and (not cluster_filter or str(n.get("cluster_id", "")) == cluster_filter)
    ]
    active_ids = {int(n["id"]) for n in active_nodes}
    active_edges = [
        e
        for e in edges
        if int(e["source"]) in active_ids and int(e["target"]) in active_ids
    ]

    layout_mode = str(opts.get("layout_mode", "grapetree"))
    edge_length_mode = str(opts.get("edge_length_mode", "log"))
    edge_length_scale = float(opts.get("edge_length_scale", 1.0))
    long_branch_mode = str(opts.get("long_branch_mode", "normal"))
    long_branch_threshold = float(opts.get("long_branch_threshold", 0.0) or 0.0)
    scale_node_size = bool(opts.get("scale_node_size", True))
    node_scale = float(opts.get("node_scale", 1.0))
    color_by = str(opts.get("color_by", "") or "")
    color_scheme = str(opts.get("color_scheme", "default") or "default")
    shape_by = str(opts.get("shape_by", "") or "")
    show_node_labels = bool(opts.get("show_node_labels", True))
    node_label_field = str(opts.get("node_label_field", "") or "")
    label_mode = str(opts.get("label_mode", "auto") or "auto")
    show_node_counts = bool(opts.get("show_node_counts", True))
    show_edge_labels = bool(opts.get("show_edge_labels", len(active_nodes) <= 80))
    show_directed_arrows = bool(opts.get("show_directed_arrows", False))
    show_svg_legend = bool(opts.get("show_svg_legend", True))
    show_scale_bar = bool(opts.get("show_scale_bar", True))
    svg_legend_pos = opts.get("svg_legend_pos")
    custom_colors: dict[str, str] = dict(opts.get("custom_node_colors") or {})
    hidden_legend: dict[str, bool] = {
        str(k): bool(v)
        for k, v in (opts.get("hidden_legend_values") or {}).items()
        if v
    }

    raw_max_w = opts.get("max_weight", "")
    max_weight_filter: float | None = None
    if raw_max_w not in ("", None):
        try:
            parsed_mw = float(raw_max_w)
            if parsed_mw > 0:
                max_weight_filter = parsed_mw
        except (TypeError, ValueError):
            max_weight_filter = None

    manual_root = opts.get("manual_root_id")
    root_id = int(manual_root) if manual_root not in (None, "") else default_root_id
    collapse_threshold = float(opts.get("collapse_threshold", 0.0) or 0.0)
    collapsed_nodes_raw = opts.get("collapsed_nodes") or {}
    has_collapse_opts = collapse_threshold > 0.0 or any(
        bool(v) for v in collapsed_nodes_raw.values()
    )

    visible_collapsed_ids: set[int] = set()
    layout_to_use = precomputed_layout
    if has_collapse_opts and active_nodes:
        _roots, base_parent_of, _kids, _weights = build_spanning_forest(
            active_nodes, active_edges, root_id=root_id
        )
        collapsed_ids = resolve_collapsed_node_ids(
            active_nodes,
            active_edges,
            base_parent_of,
            collapsed_nodes=collapsed_nodes_raw,
            collapse_threshold=collapse_threshold,
        )
        if collapsed_ids:
            active_nodes, active_edges = prune_collapsed_subtrees(
                active_nodes, active_edges, base_parent_of, collapsed_ids
            )
            remaining_ids = {int(n["id"]) for n in active_nodes}
            visible_collapsed_ids = collapsed_ids & remaining_ids
            layout_to_use = None

    auto_scale = auto_node_scale(len(active_nodes))
    radii: dict[int, float] = {
        int(n["id"]): node_radius(
            n,
            scale_node_size=scale_node_size,
            node_scale=node_scale,
            auto_scale=auto_scale,
        )
        for n in active_nodes
    }

    if layout_to_use is not None and all(
        int(n["id"]) in layout_to_use[0] for n in active_nodes
    ):
        positions, parent_of, _children = layout_to_use
    else:
        positions, parent_of, _children = compute_mst_layout(
            active_nodes,
            active_edges,
            root_id=root_id,
            layout_mode=layout_mode,
            edge_length_mode=edge_length_mode,
            edge_length_scale=edge_length_scale,
            long_branch_mode=long_branch_mode,
            long_branch_threshold=long_branch_threshold,
            node_radii=radii,
            position_overrides=opts.get("node_position_overrides"),
        )

    color_map, legend_items = build_color_map(active_nodes, color_by, color_scheme)
    shape_map, shape_items = build_shape_map(active_nodes, shape_by)

    legend_svg, legend_box = (
        _render_legend_svg(
            color_by=color_by,
            legend_items=legend_items,
            hidden_legend=hidden_legend,
            shape_by=shape_by,
            shape_items=shape_items,
            svg_width=svg_w,
            svg_height=svg_h,
            position=svg_legend_pos if isinstance(svg_legend_pos, dict) else None,
            theme=theme,
        )
        if show_svg_legend
        else ("", None)
    )

    # Fit graph into viewport (reserving right margin for default-placed legend)
    pad_left = 56.0
    pad_top = 48.0
    pad_bottom = 68.0 if show_scale_bar else 44.0
    pad_right = (
        float(legend_box["width"] + 40)
        if (legend_box is not None and not svg_legend_pos)
        else 56.0
    )
    avail_w = max(200.0, svg_w - pad_left - pad_right)
    avail_h = max(160.0, svg_h - pad_top - pad_bottom)

    if positions:
        min_x = min(positions[nid][0] - radii[nid] for nid in positions)
        max_x = max(positions[nid][0] + radii[nid] for nid in positions)
        min_y = min(positions[nid][1] - radii[nid] for nid in positions)
        max_y = max(positions[nid][1] + radii[nid] for nid in positions)
        span_x = max(1.0, max_x - min_x)
        span_y = max(1.0, max_y - min_y)
        fit_scale = min(avail_w / span_x, avail_h / span_y, 2.2)
        cx_data = (min_x + max_x) / 2.0
        cy_data = (min_y + max_y) / 2.0
        tx = pad_left + avail_w / 2.0 - cx_data * fit_scale
        ty = pad_top + avail_h / 2.0 - cy_data * fit_scale
    else:
        fit_scale = 1.0
        tx = 0.0
        ty = 0.0

    def to_screen(nid: int) -> tuple[float, float]:
        x, y = positions[nid]
        return (tx + x * fit_scale, ty + y * fit_scale)

    # Filter displayed edges (preserving layout topology!)
    drawn_edges: list[tuple[dict[str, Any], bool]] = []
    for edge in active_edges:
        w = float(edge.get("weight", 0.0))
        if max_weight_filter is not None and w > max_weight_filter:
            continue
        if (
            long_branch_mode == "hide"
            and long_branch_threshold > 0
            and w > long_branch_threshold
        ):
            continue
        _, shortened = effective_branch_weight(
            w,
            long_branch_mode=long_branch_mode,
            long_branch_threshold=long_branch_threshold,
        )
        drawn_edges.append((edge, shortened))

    screen_radii: dict[int, float] = {
        int(n["id"]): max(3.5, radii[int(n["id"])] * min(1.35, max(0.55, fit_scale)))
        for n in active_nodes
    }

    style_block = (
        "<style>"
        f"text{{font-family:{FONT_FAMILY};}}"
        f".mst-el{{font-size:10px;text-anchor:middle;stroke:{theme['label_halo']};"
        f"stroke-width:3;paint-order:stroke;fill:{theme['edge_label']};}}"
        f".mst-nl{{font-size:11px;stroke:{theme['label_halo']};"
        f"stroke-width:3;paint-order:stroke;fill:{theme['label_text']};}}"
        ".mst-nc{font-size:10px;font-weight:700;text-anchor:middle;fill:#ffffff;}"
        f".collapse-badge{{font-size:12px;font-weight:700;fill:#f59e0b;"
        f"stroke:{theme['label_halo']};stroke-width:2.5;paint-order:stroke;}}"
        "</style>"
    )

    svg_parts: list[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {svg_w} {svg_h}" '
            f'width="{svg_w}" height="{svg_h}">'
        ),
        style_block,
        f'<rect x="0" y="0" width="{svg_w}" height="{svg_h}" fill="{theme["bg"]}"/>',
    ]

    if show_directed_arrows:
        svg_parts.append(
            "<defs>"
            '<marker id="mst-arrow" viewBox="0 0 10 10" refX="9" refY="5" '
            'markerWidth="6" markerHeight="6" orient="auto-start-reverse">'
            f'<path d="M 0 1.5 L 9 5 L 0 8.5 z" fill="{theme["edge_max"]}"/>'
            "</marker>"
            "</defs>"
        )

    # Edges layer
    svg_parts.append('<g class="mst-edges">')
    max_edge_w = max((float(e.get("weight", 0.0)) for e, _ in drawn_edges), default=1.0)
    px_per_allele_samples: list[float] = []
    for edge, shortened in drawn_edges:
        src = int(edge["source"])
        tgt = int(edge["target"])
        # Orient parent -> child when directed arrows enabled
        if parent_of.get(src) == tgt:
            src, tgt = tgt, src
        x1, y1 = to_screen(src)
        x2, y2 = to_screen(tgt)
        w = float(edge.get("weight", 0.0))
        seg_len = math.hypot(x2 - x1, y2 - y1)
        r_src = screen_radii.get(src, 4.0)
        r_tgt = screen_radii.get(tgt, 4.0)
        gap_px = seg_len - r_src - r_tgt
        if w > 0 and gap_px > 2.0 and not shortened:
            px_per_allele_samples.append(gap_px / w)
        lx2, ly2 = x2, y2
        if show_directed_arrows and seg_len > r_src + r_tgt + 4.0:
            ux = (x2 - x1) / seg_len
            uy = (y2 - y1) / seg_len
            lx2 = x2 - ux * (r_tgt + 1.5)
            ly2 = y2 - uy * (r_tgt + 1.5)
        dash = ' stroke-dasharray="6,4"' if shortened else ""
        stroke_w = (
            1.4
            if max_edge_w <= 0
            else (1.2 + 1.0 * (1.0 - min(1.0, w / max(1.0, max_edge_w))))
        )
        marker = ' marker-end="url(#mst-arrow)"' if show_directed_arrows else ""
        svg_parts.append(
            f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{lx2:.2f}" y2="{ly2:.2f}" '
            f'stroke="{theme["edge_max"]}" stroke-opacity="0.72" '
            f'stroke-width="{stroke_w:.2f}"{dash}{marker}/>'
        )
        if show_edge_labels and w > 0:
            mx = (x1 + x2) / 2.0
            my = (y1 + y2) / 2.0
            w_str = f"{int(w)}" if w.is_integer() else f"{w:.1f}"
            svg_parts.append(
                f'<text class="mst-el" x="{mx:.2f}" y="{my - 3:.2f}">{w_str}</text>'
            )
    svg_parts.append("</g>")

    # Nodes layer
    svg_parts.append('<g class="mst-nodes">')
    label_index = _SpatialBoxIndex(cell_size=64.0)
    label_elements: list[str] = []
    labels_hidden_overlap = 0
    # Sort so hubs get label priority under auto collision avoidance
    nodes_by_priority = sorted(
        active_nodes, key=lambda n: (-int(n.get("member_count", 1)), int(n["id"]))
    )

    for node in nodes_by_priority:
        nid = int(node["id"])
        sx, sy = to_screen(nid)
        r = screen_radii[nid]
        cats = node_category_counts(node, color_by) if color_by else []
        dimmed = bool(cats) and all(hidden_legend.get(c, False) for c, _ in cats)
        node_op = ' opacity="0.24"' if dimmed else ""
        shape_val = (
            str((node.get("meta") or {}).get(shape_by, "")).strip() if shape_by else ""
        )
        shape_idx = shape_map.get(shape_val, 0) if shape_by else 0

        svg_parts.append(
            f'<g class="mst-node" transform="translate({sx:.2f}, {sy:.2f})"{node_op}>'
        )
        override_color = custom_colors.get(str(nid))
        if override_color:
            fill = override_color
            if shape_idx == 0:
                svg_parts.append(
                    f'<circle r="{r:.2f}" fill="{escape(fill)}" '
                    f'stroke="{theme["node_stroke"]}" stroke-width="1.5"/>'
                )
            else:
                svg_parts.append(
                    f'<path d="{node_shape_path(shape_idx, r)}" fill="{escape(fill)}" '
                    f'stroke="{theme["node_stroke"]}" stroke-width="1.5"/>'
                )
        elif len(cats) > 1 and shape_idx == 0:
            # Multi-category pie node
            total_c = sum(cnt for _, cnt in cats) or 1
            angle = -math.pi / 2.0
            for cat, cnt in cats:
                sweep = (cnt / total_c) * math.tau
                fill = color_map.get(cat, theme["default_node"])
                svg_parts.append(
                    f'<path d="{_pie_slice_path(r, angle, angle + sweep)}" '
                    f'fill="{escape(fill)}" stroke="{theme["node_stroke"]}" '
                    'stroke-width="1"/>'
                )
                angle += sweep
            svg_parts.append(
                f'<circle r="{r:.2f}" fill="none" '
                f'stroke="{theme["node_stroke"]}" stroke-width="1.5"/>'
            )
        else:
            if cats:
                fill = color_map.get(cats[0][0], theme["default_node"])
            elif color_by:
                fill = theme["muted_node"]
            else:
                fill = theme["default_node"]
            if shape_idx == 0:
                svg_parts.append(
                    f'<circle r="{r:.2f}" fill="{escape(fill)}" '
                    f'stroke="{theme["node_stroke"]}" stroke-width="1.5"/>'
                )
            else:
                svg_parts.append(
                    f'<path d="{node_shape_path(shape_idx, r)}" fill="{escape(fill)}" '
                    f'stroke="{theme["node_stroke"]}" stroke-width="1.5"/>'
                )

        member_count = int(node.get("member_count", 1))
        if show_node_counts and member_count > 1 and r >= 8.5:
            svg_parts.append(
                f'<text class="mst-nc" x="0" y="3.5">{member_count}</text>'
            )
        if nid in visible_collapsed_ids:
            svg_parts.append(
                f'<text class="collapse-badge" x="{r + 4:.1f}" '
                f'y="{-r + 4:.1f}">+</text>'
            )
        svg_parts.append("</g>")

        if show_node_labels and label_mode != "off":
            lbl = _truncate(_label_text_for_node(node, node_label_field), 32)
            if lbl:
                lw = _estimate_text_width(lbl, 11.0)
                lx = sx + r + 5.0
                ly = sy + 3.8
                box = (lx - 2.0, ly - 11.0, lx + lw + 2.0, ly + 3.0)
                if label_mode == "all" or not label_index.overlaps(box):
                    label_index.insert(box)
                    label_elements.append(
                        f'<text class="mst-nl" x="{lx:.2f}" y="{ly:.2f}"'
                        f"{node_op}>{escape(lbl)}</text>"
                    )
                else:
                    labels_hidden_overlap += 1

    svg_parts.append("</g>")
    if label_elements:
        svg_parts.append('<g class="mst-labels">')
        svg_parts.extend(label_elements)
        svg_parts.append("</g>")

    # Scale bar (bottom-left)
    if show_scale_bar and px_per_allele_samples:
        px_per_allele_samples.sort()
        median_ppa = px_per_allele_samples[len(px_per_allele_samples) // 2]
        if median_ppa > 1e-4:
            step_alleles = _nice_scale_step(95.0 / median_ppa)
            bar_px = max(36.0, min(180.0, step_alleles * median_ppa))
            step_lbl = (
                f"{int(step_alleles)} alleles"
                if step_alleles.is_integer()
                else f"{step_alleles:g} alleles"
            )
            box_w = max(bar_px + 28.0, _estimate_text_width(step_lbl, 10.5) + 28.0)
            bx = 20
            by = svg_h - 54
            svg_parts.append(
                f'<g class="scale-bar" transform="translate({bx}, {by})">'
                f'<rect x="0" y="0" width="{box_w:.0f}" height="34" rx="7" '
                f'fill="{theme["scale_bg"]}" stroke="{theme["scale_stroke"]}" '
                'stroke-width="1"/>'
                f'<line x1="14" y1="22" x2="{14 + bar_px:.1f}" y2="22" '
                f'stroke="{theme["label_text_strong"]}" stroke-width="2"/>'
                f'<line x1="14" y1="18" x2="14" y2="26" '
                f'stroke="{theme["label_text_strong"]}" stroke-width="1.5"/>'
                f'<line x1="{14 + bar_px:.1f}" y1="18" '
                f'x2="{14 + bar_px:.1f}" y2="26" '
                f'stroke="{theme["label_text_strong"]}" stroke-width="1.5"/>'
                f'<text x="14" y="14" font-size="10.5" font-weight="600" '
                f"font-family='{FONT_FAMILY}' fill=\"{theme['label_text']}\">"
                f"{escape(step_lbl)}</text>"
                "</g>"
            )

    if legend_svg:
        svg_parts.append(legend_svg)

    svg_parts.append("</svg>\n")
    svg_text = "\n".join(svg_parts)
    render_meta = {
        "width": svg_w,
        "height": svg_h,
        "theme": theme_name,
        "layout_mode": layout_mode,
        "visible_nodes": len(active_nodes),
        "visible_edges": len(drawn_edges),
        "labels_shown": len(label_elements),
        "labels_hidden_overlap": labels_hidden_overlap,
        "collapsed_nodes": len(visible_collapsed_ids),
        "legend_box": legend_box,
        "color_by": color_by,
        "color_categories": len(legend_items),
        "shape_by": shape_by,
    }
    return svg_text, render_meta


def rasterize_svg_to_png(
    svg_text: str,
    *,
    width: int | None = None,
    height: int | None = None,
    scale: float = 2.0,
) -> tuple[bytes, str]:
    """Convert SVG markup into PNG bytes using an available local rasterizer.

    Tries ``rsvg-convert``, ``cairosvg``, and headless ``chromium`` in order.
    Returns ``(png_bytes, backend_name)`` or raises ``RuntimeError`` if none is
    installed.
    """
    safe_scale = max(0.5, min(4.0, float(scale)))
    rsvg = shutil.which("rsvg-convert")
    if rsvg:
        cmd = [rsvg, "-f", "png"]
        if width and height:
            cmd.extend(
                [
                    "-w",
                    str(int(width * safe_scale)),
                    "-h",
                    str(int(height * safe_scale)),
                ]
            )
        else:
            cmd.extend(["-z", f"{safe_scale:g}"])
        proc = subprocess.run(
            cmd,
            input=svg_text.encode("utf-8"),
            capture_output=True,
            check=False,
            timeout=30,
        )
        if proc.returncode == 0 and proc.stdout.startswith(b"\x89PNG"):
            return proc.stdout, "rsvg-convert"

    try:
        import cairosvg  # type: ignore[import-not-found]  # optional rasterizer

        png_bytes = cairosvg.svg2png(
            bytestring=svg_text.encode("utf-8"),
            scale=safe_scale,
        )
        if isinstance(png_bytes, bytes) and png_bytes.startswith(b"\x89PNG"):
            return png_bytes, "cairosvg"
    except ImportError:
        pass

    chromium = shutil.which("chromium") or shutil.which("google-chrome")
    if chromium:
        with tempfile.TemporaryDirectory(prefix="gmlst_svg_") as tmpdir:
            svg_path = Path(tmpdir) / "graph.svg"
            png_path = Path(tmpdir) / "graph.png"
            svg_path.write_text(svg_text, encoding="utf-8")
            win_w = int((width or 1400) * min(2.0, safe_scale))
            win_h = int((height or 900) * min(2.0, safe_scale))
            proc = subprocess.run(
                [
                    chromium,
                    "--headless",
                    "--disable-gpu",
                    "--no-sandbox",
                    f"--window-size={win_w},{win_h}",
                    f"--screenshot={png_path}",
                    svg_path.as_uri(),
                ],
                capture_output=True,
                check=False,
                timeout=30,
            )
            if proc.returncode == 0 and png_path.exists():
                data = png_path.read_bytes()
                if data.startswith(b"\x89PNG"):
                    return data, "chromium"

    raise RuntimeError(
        "No PNG rasterizer found. "
        "Install librsvg (rsvg-convert), cairosvg, or chromium."
    )
