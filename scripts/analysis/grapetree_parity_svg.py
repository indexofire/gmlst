#!/usr/bin/env python3
"""Pure-Python side-by-side radial SVG renderer for tree parity inspection."""

from __future__ import annotations

import html
import math
from collections import deque
from pathlib import Path

PALETTE = (
    "#2563eb",
    "#16a34a",
    "#d97706",
    "#7c3aed",
    "#0891b2",
    "#db2777",
    "#65a30d",
    "#ea580c",
    "#4f46e5",
    "#0d9488",
    "#b45309",
    "#6d28d9",
)


def _radial_layout(
    n_groups: int,
    edge_costs: dict[tuple[int, int], tuple[int, int]],
    panel_x: float,
    panel_y: float,
    panel_w: float,
    panel_h: float,
) -> dict[int, tuple[float, float]]:
    """Compute equal-angle radial layout rooted at the max-degree group."""
    if n_groups == 0:
        return {}
    if n_groups == 1:
        return {0: (panel_x + panel_w / 2.0, panel_y + panel_h / 2.0)}

    adj: list[list[tuple[int, int]]] = [[] for _ in range(n_groups)]
    deg = [0] * n_groups
    for (u, v), (_cost, raw) in edge_costs.items():
        adj[u].append((v, raw))
        adj[v].append((u, raw))
        deg[u] += 1
        deg[v] += 1

    root = max(range(n_groups), key=lambda g: (deg[g], -g))

    parent = [-1] * n_groups
    children: list[list[tuple[int, int]]] = [[] for _ in range(n_groups)]
    order: list[int] = []
    queue: deque[int] = deque([root])
    visited = [False] * n_groups
    visited[root] = True
    while queue:
        u = queue.popleft()
        order.append(u)
        for v, raw in sorted(adj[u], key=lambda item: item[0]):
            if not visited[v]:
                visited[v] = True
                parent[v] = u
                children[u].append((v, raw))
                queue.append(v)

    leaf_weight = [0] * n_groups
    for u in reversed(order):
        if not children[u]:
            leaf_weight[u] = 1
        else:
            leaf_weight[u] = sum(leaf_weight[v] for v, _ in children[u])

    raw_pos: dict[int, tuple[float, float]] = {root: (0.0, 0.0)}
    angle_span: dict[int, tuple[float, float]] = {root: (0.0, 2.0 * math.pi)}

    for u in order:
        if not children[u]:
            continue
        ux, uy = raw_pos[u]
        start_a, end_a = angle_span[u]
        total_w = max(1, sum(leaf_weight[v] for v, _ in children[u]))
        cur_a = start_a
        span = end_a - start_a
        for v, raw in children[u]:
            frac = leaf_weight[v] / total_w
            next_a = cur_a + span * frac
            mid_a = 0.5 * (cur_a + next_a)
            branch_len = math.sqrt(max(0, raw)) + 1.0
            raw_pos[v] = (
                ux + branch_len * math.cos(mid_a),
                uy + branch_len * math.sin(mid_a),
            )
            angle_span[v] = (cur_a, next_a)
            cur_a = next_a

    # Place any disconnected fallback nodes cleanly at center
    for g in range(n_groups):
        if g not in raw_pos:
            raw_pos[g] = (0.0, 0.0)

    xs = [p[0] for p in raw_pos.values()]
    ys = [p[1] for p in raw_pos.values()]
    min_x, max_x = min(xs), max(xs)
    min_y, max_y = min(ys), max(ys)
    span_x = max(max_x - min_x, 1e-6)
    span_y = max(max_y - min_y, 1e-6)

    pad = 28.0
    usable_w = max(10.0, panel_w - 2.0 * pad)
    usable_h = max(10.0, panel_h - 2.0 * pad)
    scale = min(usable_w / span_x, usable_h / span_y)

    cx = panel_x + panel_w / 2.0
    cy = panel_y + panel_h / 2.0
    mid_x = 0.5 * (min_x + max_x)
    mid_y = 0.5 * (min_y + max_y)

    return {
        g: (cx + (px - mid_x) * scale, cy + (py - mid_y) * scale)
        for g, (px, py) in raw_pos.items()
    }


def render_comparison_svg(
    *,
    output_path: Path,
    title: str,
    subtitle: str,
    label_a: str,
    label_b: str,
    n_groups: int,
    edge_costs_a: dict[tuple[int, int], tuple[int, int]],
    edge_costs_b: dict[tuple[int, int], tuple[int, int]],
    group_clades: list[str],
    group_sizes: list[int],
) -> Path:
    """Render a side-by-side radial SVG comparing two MSTs."""
    width = 1280
    height = 680
    header_h = 68
    panel_w = 600
    panel_h = height - header_h - 24
    panel_y = header_h + 8

    pos_a = _radial_layout(n_groups, edge_costs_a, 24.0, panel_y, panel_w, panel_h)
    pos_b = _radial_layout(
        n_groups, edge_costs_b, 24.0 + panel_w + 32.0, panel_y, panel_w, panel_h
    )

    set_a = set(edge_costs_a.keys())
    set_b = set(edge_costs_b.keys())
    shared = set_a & set_b

    unique_clades = sorted(set(group_clades))
    clade_color = {
        clade: PALETTE[idx % len(PALETTE)] for idx, clade in enumerate(unique_clades)
    }

    lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        "<style>"
        'text { font-family: -apple-system, "Segoe UI", sans-serif; }'
        ".title { font-size: 16px; font-weight: 700; fill: #111827; }"
        ".sub { font-size: 12px; fill: #4b5563; }"
        ".panel-title { font-size: 13px; font-weight: 600; fill: #1f2937; }"
        ".legend { font-size: 11px; fill: #374151; }"
        "</style>",
        f'<text x="24" y="28" class="title">{html.escape(title)}</text>',
        f'<text x="24" y="48" class="sub">{html.escape(subtitle)}</text>',
        '<line x1="880" y1="22" x2="904" y2="22" stroke="#9ca3af" stroke-width="2"/>',
        '<text x="910" y="26" class="legend">Shared edge</text>',
        '<line x1="1010" y1="22" x2="1034" y2="22" stroke="#ef4444" stroke-width="2"/>',
        '<text x="1040" y="26" class="legend">Tree-unique edge</text>',
    ]

    panels = [
        (label_a, 24.0, pos_a, edge_costs_a),
        (label_b, 24.0 + panel_w + 32.0, pos_b, edge_costs_b),
    ]
    for label, px, positions, edge_costs in panels:
        lines.append(
            f'<rect x="{px:.1f}" y="{panel_y:.1f}" '
            f'width="{panel_w}" height="{panel_h}" '
            f'rx="8" fill="#f9fafb" stroke="#e5e7eb" stroke-width="1"/>'
        )
        lines.append(
            f'<text x="{px + 14:.1f}" y="{panel_y + 22:.1f}" class="panel-title">'
            f"{html.escape(label)}</text>"
        )
        # Draw shared edges first, unique edges on top
        for is_unique in (False, True):
            for u, v in sorted(edge_costs.keys()):
                in_shared = (u, v) in shared
                if is_unique == in_shared:
                    continue
                x1, y1 = positions[u]
                x2, y2 = positions[v]
                stroke = "#ef4444" if is_unique else "#9ca3af"
                sw = "1.5" if is_unique else "1.0"
                op = "0.9" if is_unique else "0.7"
                lines.append(
                    f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                    f'stroke="{stroke}" stroke-width="{sw}" stroke-opacity="{op}"/>'
                )

        for g in range(n_groups):
            gx, gy = positions[g]
            color = clade_color.get(group_clades[g], "#2563eb")
            size = group_sizes[g] if g < len(group_sizes) else 1
            radius = min(6.5, 2.5 + 0.8 * math.sqrt(max(1, size)))
            lines.append(
                f'<circle cx="{gx:.2f}" cy="{gy:.2f}" r="{radius:.2f}" '
                f'fill="{color}" fill-opacity="0.88" '
                f'stroke="#ffffff" stroke-width="0.6"/>'
            )

    lines.append("</svg>")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\n".join(lines), encoding="utf-8")
    return output_path
