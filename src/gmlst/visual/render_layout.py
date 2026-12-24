"""Pure-Python MST layout, coloring, and Newick helpers mirroring visualLayout.js."""

from __future__ import annotations

import math
from collections import deque
from typing import Any

PALETTE: tuple[str, ...] = (
    "#2563eb",
    "#dc2626",
    "#16a34a",
    "#d97706",
    "#7c3aed",
    "#0891b2",
    "#ea580c",
    "#0284c7",
    "#4f46e5",
    "#db2777",
    "#059669",
    "#ca8a04",
    "#6366f1",
    "#be123c",
    "#0d9488",
    "#c2410c",
    "#4338ca",
    "#9333ea",
    "#15803d",
    "#b91c1c",
    "#0369a1",
    "#a21caf",
    "#4f46e5",
    "#b45309",
    "#0f766e",
    "#9a3412",
    "#6d28d9",
    "#be185d",
    "#166534",
    "#991b1b",
    "#1e40af",
    "#7e22ce",
    "#92400e",
    "#065f46",
    "#9f1239",
    "#1d4ed8",
    "#a855f7",
    "#65a30d",
    "#e11d48",
    "#0e7490",
    "#d946ef",
    "#84cc16",
    "#f43f5e",
    "#14b8a6",
    "#f97316",
    "#8b5cf6",
    "#22c55e",
    "#ef4444",
    "#06b6d4",
    "#eab308",
    "#ec4899",
    "#10b981",
    "#f59e0b",
    "#3b82f6",
    "#e879f9",
    "#34d399",
    "#fb923c",
    "#818cf8",
    "#f472b6",
    "#a3e635",
)

COLOR_SCHEMES: dict[str, tuple[str, ...]] = {
    "default": PALETTE,
    "pastel": (
        "#a1c9f4",
        "#ffb482",
        "#8de5a1",
        "#ff9f9b",
        "#d0bbff",
        "#debb9b",
        "#fab0e4",
        "#cfcfcf",
        "#ff3154",
        "#9bf4d4",
        "#67d5cd",
        "#f7c0bb",
        "#96ceb4",
        "#ffeaa7",
        "#dfe6e9",
        "#fd79a8",
        "#6c5ce7",
        "#00b894",
        "#fdcb6e",
        "#e17055",
    ),
    "vivid": (
        "#e6194b",
        "#3cb44b",
        "#ffe119",
        "#4363d8",
        "#f58231",
        "#911eb4",
        "#42d4f4",
        "#f032e6",
        "#bfef45",
        "#fabed4",
        "#469990",
        "#dcbeff",
        "#9a6324",
        "#fffac8",
        "#800000",
        "#aaffc3",
        "#808000",
        "#ffd8b1",
        "#000075",
        "#a9a9a9",
    ),
    "warm": (
        "#e74c3c",
        "#e67e22",
        "#f39c12",
        "#d35400",
        "#c0392b",
        "#ff6b6b",
        "#ffa07a",
        "#ff8c42",
        "#e84393",
        "#fd79a8",
        "#fab1a0",
        "#f8a5c2",
        "#f78fb3",
        "#e77f67",
        "#cf6a87",
        "#c44569",
        "#f19066",
        "#f5cd79",
        "#e15f41",
        "#b33939",
    ),
    "cool": (
        "#2980b9",
        "#27ae60",
        "#1abc9c",
        "#16a085",
        "#2ecc71",
        "#3498db",
        "#0984e3",
        "#00b894",
        "#6c5ce7",
        "#a29bfe",
        "#74b9ff",
        "#55efc4",
        "#81ecec",
        "#00cec9",
        "#0984e3",
        "#6a89cc",
        "#82ccdd",
        "#78e08f",
        "#b8e994",
        "#38ada9",
    ),
}

LAYOUT_CENTER_X = 700.0
LAYOUT_CENTER_Y = 450.0


def auto_node_scale(node_count: int) -> float:
    """Automatic radius multiplier matching ``visualLayout.js:autoNodeScale``."""
    count = max(0, int(node_count))
    if count <= 25:
        return 0.92
    if count <= 80:
        return 0.84
    if count <= 250:
        return 0.74
    if count <= 600:
        return 0.62
    if count <= 1500:
        return 0.50
    return 0.40


def node_radius(
    node: dict[str, Any],
    *,
    scale_node_size: bool = True,
    node_scale: float = 1.0,
    auto_scale: float = 1.0,
) -> float:
    """Compute node radius in layout coordinates."""
    count = max(1, int(node.get("member_count", 1)))
    if not scale_node_size:
        base = 11.0 if count > 1 else 8.0
    else:
        base = min(26.0, 7.0 + math.sqrt(count) * 4.5)
    return max(3.0, base * max(0.25, float(node_scale)) * max(0.25, float(auto_scale)))


def node_category_counts(
    node: dict[str, Any],
    color_field: str,
) -> list[tuple[str, int]]:
    """Extract atomic ``(category, count)`` pairs for a node's color field."""
    if not color_field:
        return []
    if color_field == "cluster_id":
        cid = node.get("cluster_id")
        if cid is None or str(cid).strip() == "":
            return []
        return [(str(cid), max(1, int(node.get("member_count", 1))))]

    breakdown = node.get("meta_breakdown")
    if isinstance(breakdown, dict):
        field_counts = breakdown.get(color_field)
        if isinstance(field_counts, dict) and field_counts:
            pairs: list[tuple[str, int]] = []
            for raw_key, raw_count in field_counts.items():
                key = str(raw_key).strip()
                if not key:
                    continue
                cnt = max(1, int(round(float(raw_count))))
                pairs.append((key, cnt))
            if pairs:
                pairs.sort(key=lambda item: (-item[1], item[0]))
                return pairs

    meta = node.get("meta")
    if isinstance(meta, dict):
        raw_val = str(meta.get(color_field, "")).strip()
        if raw_val:
            return [(raw_val, max(1, int(node.get("member_count", 1))))]
    return []


def build_color_map(
    nodes: list[dict[str, Any]],
    color_field: str,
    scheme_name: str = "default",
) -> tuple[dict[str, str], list[dict[str, Any]]]:
    """Assign deterministic category colors ordered by isolate frequency."""
    if not color_field:
        return {}, []
    counts: dict[str, int] = {}
    for node in nodes:
        for category, cnt in node_category_counts(node, color_field):
            counts[category] = counts.get(category, 0) + cnt
    ordered = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    palette = COLOR_SCHEMES.get(scheme_name, PALETTE)
    color_map: dict[str, str] = {}
    legend_items: list[dict[str, Any]] = []
    for idx, (value, total) in enumerate(ordered):
        if idx < len(palette):
            color = palette[idx]
        else:
            hue = int((idx * 137.508) % 360)
            sat = 58 + (idx % 3) * 8
            light = 44 + (idx % 4) * 5
            color = f"hsl({hue}, {sat}%, {light}%)"
        color_map[value] = color
        legend_items.append({"value": value, "color": color, "count": total})
    return color_map, legend_items


def build_shape_map(
    nodes: list[dict[str, Any]],
    shape_field: str,
) -> tuple[dict[str, int], list[dict[str, Any]]]:
    """Assign shape indices (0..4) for ``shape_field`` ordered by frequency."""
    if not shape_field:
        return {}, []
    counts: dict[str, int] = {}
    for node in nodes:
        meta = node.get("meta") or {}
        raw_val = str(meta.get(shape_field, "")).strip()
        if not raw_val:
            continue
        counts[raw_val] = counts.get(raw_val, 0) + max(
            1, int(node.get("member_count", 1))
        )
    ordered = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    shape_map: dict[str, int] = {}
    shape_items: list[dict[str, Any]] = []
    for idx, (value, total) in enumerate(ordered):
        s_idx = idx % 5
        shape_map[value] = s_idx
        shape_items.append({"value": value, "count": total, "shape_index": s_idx})
    return shape_map, shape_items


def effective_branch_weight(
    weight: float,
    *,
    long_branch_mode: str = "normal",
    long_branch_threshold: float = 0.0,
) -> tuple[float, bool]:
    """Return ``(effective_weight, is_shortened)`` for GrapeTree long-branch rules."""
    w = max(0.0, float(weight))
    thresh = max(0.0, float(long_branch_threshold))
    if long_branch_mode == "shorten" and thresh > 0 and w > thresh:
        compressed = thresh + math.log2(1.0 + (w - thresh)) * max(1.0, thresh * 0.12)
        return compressed, True
    return w, False


def grapetree_gap(
    weight: float,
    max_weight: float,
    *,
    mode: str = "log",
    gap_scale: float = 1.0,
) -> float:
    """Compute GrapeTree branch gap between node perimeters."""
    max_link = max(1.0, float(max_weight))
    val = min(max(0.0, float(weight)), max_link)
    if mode == "log":
        normalized = math.log2(val + 1.0) / math.log2(max_link + 1.0)
    elif mode == "sqrt":
        normalized = math.sqrt(val) / math.sqrt(max_link)
    else:
        normalized = val / max_link
    return 500.0 * max(0.2, float(gap_scale)) * normalized


def build_spanning_forest(
    nodes: list[dict[str, Any]],
    edges: list[dict[str, Any]],
    root_id: int | None = None,
) -> tuple[list[int], dict[int, int], dict[int, list[int]], dict[int, float]]:
    """Root every connected component via BFS and return parent/children/weight maps."""
    node_ids = [int(n["id"]) for n in nodes]
    node_set = set(node_ids)
    adjacency: dict[int, list[tuple[int, float]]] = {nid: [] for nid in node_ids}
    for edge in edges:
        src = int(edge["source"])
        tgt = int(edge["target"])
        if src not in node_set or tgt not in node_set:
            continue
        w = max(0.0, float(edge.get("weight", 0)))
        adjacency[src].append((tgt, w))
        adjacency[tgt].append((src, w))

    for nid in adjacency:
        adjacency[nid].sort(key=lambda item: (item[1], item[0]))

    root_int = (
        int(root_id) if root_id is not None and int(root_id) in node_set else None
    )
    ordered_starts: list[int] = [root_int] if root_int is not None else []
    ordered_starts.extend(nid for nid in node_ids if nid != root_int)

    parent_of: dict[int, int] = {}
    children: dict[int, list[int]] = {nid: [] for nid in node_ids}
    link_weight_by_child: dict[int, float] = {}
    component_roots: list[int] = []

    for start in ordered_starts:
        if start in parent_of:
            continue
        component_roots.append(start)
        parent_of[start] = -1
        queue: deque[int] = deque([start])
        while queue:
            curr = queue.popleft()
            for nxt, weight in adjacency[curr]:
                if nxt in parent_of:
                    continue
                parent_of[nxt] = curr
                children[curr].append(nxt)
                link_weight_by_child[nxt] = weight
                queue.append(nxt)

    return component_roots, parent_of, children, link_weight_by_child


def resolve_collapsed_node_ids(
    nodes: list[dict[str, Any]],
    edges: list[dict[str, Any]],
    parent_of: dict[int, int],
    *,
    collapsed_nodes: dict[str, Any] | None = None,
    collapse_threshold: float = 0.0,
) -> set[int]:
    """Resolve manual and threshold-based collapsed parent node IDs.

    Mirrors ``visualLayout.js:resolveCollapsedNodeSet``: any node whose
    parent tree edge exceeds *collapse_threshold* causes its parent to collapse.
    """
    collapsed: set[int] = set()
    if collapsed_nodes:
        for raw_id, flag in collapsed_nodes.items():
            if flag:
                try:
                    collapsed.add(int(raw_id))
                except (TypeError, ValueError):
                    continue
    thresh = float(collapse_threshold or 0.0)
    if thresh <= 0.0 or not nodes or not edges or not parent_of:
        return collapsed

    edge_by_pair: dict[tuple[int, int], dict[str, Any]] = {}
    for edge in edges:
        src = int(edge["source"])
        tgt = int(edge["target"])
        pair = (src, tgt) if src < tgt else (tgt, src)
        edge_by_pair[pair] = edge

    for node in nodes:
        nid = int(node["id"])
        if nid in collapsed:
            continue
        par = parent_of.get(nid, -1)
        if par == -1:
            continue
        pair = (nid, par) if nid < par else (par, nid)
        edge = edge_by_pair.get(pair)
        if edge is not None and float(edge.get("weight", 0.0)) > thresh:
            collapsed.add(par)
    return collapsed


def prune_collapsed_subtrees(
    nodes: list[dict[str, Any]],
    edges: list[dict[str, Any]],
    parent_of: dict[int, int],
    collapsed_ids: set[int],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Remove strict descendants of *collapsed_ids* from *nodes* and *edges*."""
    if not collapsed_ids:
        return nodes, edges

    child_map: dict[int, list[int]] = {}
    for edge in edges:
        src = int(edge["source"])
        tgt = int(edge["target"])
        if parent_of.get(src) == tgt:
            child_map.setdefault(tgt, []).append(src)
        if parent_of.get(tgt) == src:
            child_map.setdefault(src, []).append(tgt)

    removed: set[int] = set()
    queue: deque[int] = deque()
    for cid in collapsed_ids:
        queue.extend(child_map.get(cid, ()))
    while queue:
        curr = queue.popleft()
        if curr in removed:
            continue
        removed.add(curr)
        queue.extend(child_map.get(curr, ()))

    if not removed:
        return nodes, edges
    kept_nodes = [n for n in nodes if int(n["id"]) not in removed]
    kept_edges = [
        e
        for e in edges
        if int(e["source"]) not in removed and int(e["target"]) not in removed
    ]
    return kept_nodes, kept_edges


def _compute_leaf_counts(
    component_roots: list[int],
    children: dict[int, list[int]],
) -> dict[int, int]:
    leaf_count: dict[int, int] = {}
    for root_id in component_roots:
        stack: list[list[Any]] = [[root_id, False]]
        while stack:
            frame = stack[-1]
            node_id = int(frame[0])
            expanded = bool(frame[1])
            kids = children.get(node_id, [])
            if not expanded and kids:
                frame[1] = True
                for kid in kids:
                    stack.append([kid, False])
                continue
            leaves = sum(leaf_count.get(k, 1) for k in kids)
            leaf_count[node_id] = leaves or 1
            stack.pop()
    return leaf_count


def _interleave_kids(kids: list[int], leaf_count: dict[int, int]) -> list[int]:
    if len(kids) <= 2:
        return list(kids)
    ranked = sorted(kids, key=lambda k: -leaf_count.get(k, 1))
    arranged = [0] * len(ranked)
    left = 0
    right = len(ranked) - 1
    toggle = True
    for kid in ranked:
        if toggle:
            arranged[left] = kid
            left += 1
        else:
            arranged[right] = kid
            right -= 1
        toggle = not toggle
    return arranged


def compute_mst_layout(
    nodes: list[dict[str, Any]],
    edges: list[dict[str, Any]],
    *,
    root_id: int | None = None,
    layout_mode: str = "grapetree",
    edge_length_mode: str = "log",
    edge_length_scale: float = 1.0,
    long_branch_mode: str = "normal",
    long_branch_threshold: float = 0.0,
    node_radii: dict[int, float] | None = None,
    position_overrides: dict[str, dict[str, float]] | None = None,
) -> tuple[dict[int, tuple[float, float]], dict[int, int], dict[int, list[int]]]:
    """Compute crossing-free 2D coordinates for grapetree, radial, or tree."""
    if not nodes:
        return {}, {}, {}

    radii = node_radii or {int(n["id"]): 10.0 for n in nodes}
    component_roots, parent_of, children, link_weight_by_child = build_spanning_forest(
        nodes, edges, root_id=root_id
    )
    leaf_count = _compute_leaf_counts(component_roots, children)

    eff_weights: dict[int, float] = {}
    max_eff = 1.0
    for child_id, raw_w in link_weight_by_child.items():
        eff_w, _ = effective_branch_weight(
            raw_w,
            long_branch_mode=long_branch_mode,
            long_branch_threshold=long_branch_threshold,
        )
        eff_weights[child_id] = eff_w
        if eff_w > max_eff:
            max_eff = eff_w

    mode = (
        layout_mode if layout_mode in ("grapetree", "radial", "tree") else "grapetree"
    )
    positions: dict[int, tuple[float, float]] = {}

    if mode == "tree":
        positions = _layout_hierarchical_tree(
            component_roots,
            children,
            leaf_count,
            eff_weights,
            max_eff,
            edge_length_mode,
            edge_length_scale,
        )
    else:
        max_convex_half = math.pi * 0.46
        comp_results: list[
            tuple[dict[int, tuple[float, float]], float, float, float, float]
        ] = []
        for comp_root in component_roots:
            local_pos: dict[int, tuple[float, float]] = {comp_root: (0.0, 0.0)}
            pending: list[tuple[int, float, float, float, float, bool]] = [
                (comp_root, 0.0, 0.0, -math.pi, math.pi, True)
            ]
            while pending:
                parent_id, px, py, start_a, end_a, is_root = pending.pop()
                raw_kids = children.get(parent_id, [])
                if not raw_kids:
                    continue
                kids = (
                    _interleave_kids(raw_kids, leaf_count)
                    if is_root
                    else list(raw_kids)
                )
                parent_r = radii.get(parent_id, 10.0)
                exponent = 0.9 if is_root else 0.94
                weights = [float(leaf_count.get(k, 1)) ** exponent for k in kids]
                total_w = sum(weights) or 1.0
                span = end_a - start_a
                cursor = start_a

                for idx, kid_id in enumerate(kids):
                    share = weights[idx] / total_w
                    sub_start = cursor
                    sub_end = end_a if idx == len(kids) - 1 else cursor + span * share
                    cursor = sub_end
                    theta = (sub_start + sub_end) / 2.0
                    half_span = (sub_end - sub_start) / 2.0
                    child_r = radii.get(kid_id, 8.0)

                    if mode == "radial":
                        base_dist = (
                            parent_r + child_r + 56.0 * max(0.3, edge_length_scale)
                        )
                    else:
                        raw_gap = grapetree_gap(
                            eff_weights.get(kid_id, 0.0),
                            max_eff,
                            mode=edge_length_mode,
                            gap_scale=edge_length_scale,
                        )
                        base_dist = parent_r + child_r + max(6.0, raw_gap)

                    dist = base_dist
                    if len(kids) >= 3 and half_span < math.pi / 2.0:
                        sin_half = math.sin(half_span)
                        if sin_half > 1e-4 and base_dist * sin_half < child_r + 1.5:
                            needed = (child_r + 1.5) / max(0.12, sin_half)
                            dist = min(base_dist * 1.45, max(base_dist, needed))

                    cx = px + math.cos(theta) * dist
                    cy = py + math.sin(theta) * dist
                    local_pos[kid_id] = (cx, cy)

                    child_start = max(sub_start, theta - max_convex_half)
                    child_end = min(sub_end, theta + max_convex_half)
                    pending.append((kid_id, cx, cy, child_start, child_end, False))

            xs = [x - radii.get(nid, 8.0) for nid, (x, _y) in local_pos.items()]
            xs_max = [x + radii.get(nid, 8.0) for nid, (x, _y) in local_pos.items()]
            ys = [y - radii.get(nid, 8.0) for nid, (_x, y) in local_pos.items()]
            ys_max = [y + radii.get(nid, 8.0) for nid, (_x, y) in local_pos.items()]
            comp_results.append((local_pos, min(xs), max(xs_max), min(ys), max(ys_max)))

        if len(comp_results) == 1:
            for nid, (x, y) in comp_results[0][0].items():
                positions[nid] = (LAYOUT_CENTER_X + x, LAYOUT_CENTER_Y + y)
        else:
            gap_between = 140.0
            total_width = sum(c[2] - c[1] for c in comp_results) + gap_between * (
                len(comp_results) - 1
            )
            cursor_x = LAYOUT_CENTER_X - total_width / 2.0
            for local_pos, min_x, max_x, min_y, max_y in comp_results:
                off_x = cursor_x - min_x
                off_y = LAYOUT_CENTER_Y - (min_y + max_y) / 2.0
                for nid, (x, y) in local_pos.items():
                    positions[nid] = (x + off_x, y + off_y)
                cursor_x += (max_x - min_x) + gap_between

    if position_overrides:
        for raw_id, coord in position_overrides.items():
            try:
                nid = int(raw_id)
                ox = float(coord["x"])
                oy = float(coord["y"])
            except (KeyError, TypeError, ValueError):
                continue
            if nid in positions and math.isfinite(ox) and math.isfinite(oy):
                positions[nid] = (ox, oy)

    return positions, parent_of, children


def _layout_hierarchical_tree(
    component_roots: list[int],
    children: dict[int, list[int]],
    leaf_count: dict[int, int],
    eff_weights: dict[int, float],
    max_eff: float,
    edge_length_mode: str,
    edge_length_scale: float,
) -> dict[int, tuple[float, float]]:
    positions: dict[int, tuple[float, float]] = {}
    y_step = 42.0
    cursor_y = 0.0

    def place(node_id: int, x: float) -> float:
        nonlocal cursor_y
        kids = children.get(node_id, [])
        if not kids:
            y = cursor_y
            cursor_y += y_step
            positions[node_id] = (x, y)
            return y
        child_ys: list[float] = []
        for kid in kids:
            step_x = max(
                36.0,
                grapetree_gap(
                    eff_weights.get(kid, 0.0),
                    max_eff,
                    mode=edge_length_mode,
                    gap_scale=edge_length_scale,
                )
                * 0.65,
            )
            child_ys.append(place(kid, x + step_x))
        y = (child_ys[0] + child_ys[-1]) / 2.0
        positions[node_id] = (x, y)
        return y

    for idx, root_id in enumerate(component_roots):
        if idx > 0:
            cursor_y += y_step * 1.5
        place(root_id, 0.0)
    _ = leaf_count
    return positions


def node_shape_path(shape_index: int, radius: float) -> str:
    """Return local SVG path around ``(0, 0)`` matching ``visualLayout.js``."""
    r = max(0.0, float(radius))
    idx = int(shape_index) % 5
    if idx == 0:
        return (
            f"M{-r:.2f},0 a{r:.2f},{r:.2f} 0 1,0 {r * 2:.2f},0 "
            f"a{r:.2f},{r:.2f} 0 1,0 {-r * 2:.2f},0"
        )
    if idx == 1:
        s = r * 0.9
        w = r * 1.8
        return f"M{-s:.2f},{-s:.2f} h{w:.2f} v{w:.2f} h{-w:.2f} z"
    if idx == 2:
        return (
            f"M0,{-r:.2f} L{r * 0.95:.2f},{r * 0.7:.2f} "
            f"L{-r * 0.95:.2f},{r * 0.7:.2f} z"
        )
    if idx == 3:
        return f"M0,{-r:.2f} L{r:.2f},0 L0,{r:.2f} L{-r:.2f},0 z"
    ir = r * 0.5
    return (
        f"M{-r:.2f},{-r * 0.4:.2f} L{-ir:.2f},{-r:.2f} L{ir:.2f},{-r:.2f} "
        f"L{r:.2f},{-r * 0.4:.2f} L{r:.2f},{r * 0.4:.2f} L{ir:.2f},{r:.2f} "
        f"L{-ir:.2f},{r:.2f} L{-r:.2f},{r * 0.4:.2f} z"
    )


def build_newick_from_mst(
    nodes: list[dict[str, Any]],
    edges: list[dict[str, Any]],
    root_id: int | None = None,
) -> str:
    """Serialize rooted MST components into standard Newick format."""
    if not nodes:
        return ""
    by_id = {int(n["id"]): n for n in nodes}
    component_roots, _parent_of, children, link_weight = build_spanning_forest(
        nodes, edges, root_id=root_id
    )

    def sanitize(label: str) -> str:
        return (
            label.replace(":", "_")
            .replace(",", "_")
            .replace("(", "_")
            .replace(")", "_")
            .replace(";", "_")
            .replace(" ", "_")
        )

    def fmt_subtree(nid: int) -> str:
        label = sanitize(str(by_id[nid].get("label", nid)))
        kids = children.get(nid, [])
        if not kids:
            return label
        parts: list[str] = []
        for kid in kids:
            w = link_weight.get(kid, 0.0)
            parts.append(f"{fmt_subtree(kid)}:{w:g}")
        return f"({','.join(parts)}){label}"

    return "\n".join(f"{fmt_subtree(r)};" for r in component_roots) + "\n"
