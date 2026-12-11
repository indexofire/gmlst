#!/usr/bin/env python3
"""Pure tree parsing, canonical cost, oracle MST, and structural parity metrics."""

from __future__ import annotations

import json
import math
from collections import Counter, deque
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, overload

import numpy as np

MISSING_TOKENS = frozenset({"", "-", "0", "N", "n"})
PARTITION_THRESHOLDS: tuple[int, ...] = (0, 1, 2, 5, 10, 20, 50)
_ORACLE_NUMBA_MIN_CELLS = 200_000


def _import_numba() -> Any:
    try:
        import numba  # noqa: PLC0415 - optional JIT backend loaded lazily
    except Exception:
        return None
    return numba


_NUMBA: Any = _import_numba()
_ORACLE_KERNEL: Any = None


def _get_oracle_kernel() -> Any:
    global _ORACLE_KERNEL
    if _ORACLE_KERNEL is not None:
        return _ORACLE_KERNEL
    if _NUMBA is None:
        return None
    numba = _NUMBA

    @numba.njit(parallel=True, cache=False, boundscheck=False, nogil=True)
    def kernel(
        mat: np.ndarray,
        out: np.ndarray,
        use_grapetree_metric: bool,
        has_missing: bool,
    ) -> None:
        g_count = mat.shape[0]
        n_loci = mat.shape[1]
        n_loci_f = float(n_loci)
        half = (g_count + 1) // 2
        for idx in numba.prange(half):
            idx_i = np.int64(idx)
            for turn in range(2):
                i = idx_i if turn == 0 else np.int64(g_count - 1) - idx_i
                if turn == 1 and i == idx_i:
                    continue
                row_i = mat[i]
                for j in range(i + 1, g_count):
                    row_j = mat[j]
                    raw = 0
                    if has_missing:
                        comp = 0
                        for k in range(n_loci):
                            a = row_i[k]
                            b = row_j[k]
                            if a > 0 and b > 0:
                                comp += 1
                                if a != b:
                                    raw += 1
                        if use_grapetree_metric:
                            dist32 = np.float32(
                                (float(raw) + 0.01) * n_loci_f / (float(comp) + 0.01)
                            )
                            c = np.int32(np.rint(dist32))
                        elif comp > 0:
                            c = np.int32(np.rint(float(raw) * n_loci_f / float(comp)))
                        else:
                            c = np.int32(n_loci)
                    else:
                        for k in range(n_loci):
                            if row_i[k] != row_j[k]:
                                raw += 1
                        if use_grapetree_metric:
                            dist32 = np.float32(
                                (float(raw) + 0.01) * n_loci_f / (n_loci_f + 0.01)
                            )
                            c = np.int32(np.rint(dist32))
                        else:
                            c = np.int32(raw)
                    out[i, j] = c
                    out[j, i] = c

    _ORACLE_KERNEL = kernel
    return _ORACLE_KERNEL


@dataclass
class NewickNode:
    """One node in a parsed Newick tree, preserving child order."""

    name: str = ""
    length: float = 0.0
    children: list[NewickNode] = field(default_factory=list)


def load_profiles(tsv_path: Path) -> tuple[list[str], np.ndarray]:
    """Load a GrapeTree-format profile TSV into ``(names, uint32 matrix)``.

    Missing tokens (``-``, ``0``, ``N``, blank) are encoded as ``0``.
    Non-locus columns (``#...``, ``ST``, ``st_id``) are ignored, matching
    GrapeTree's column selection rules.
    """
    names: list[str] = []
    rows: list[list[int]] = []
    allele_col_indices: list[int] | None = None
    non_int_map: dict[str, int] = {}
    next_non_int = 1_000_000_000

    with tsv_path.open("r", encoding="utf-8") as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith("##"):
                continue
            parts = line.split("\t")
            if line.startswith("#") or allele_col_indices is None:
                allele_col_indices = [
                    idx
                    for idx, col in enumerate(parts)
                    if idx > 0
                    and not col.startswith("#")
                    and col.lower() not in {"st", "st_id"}
                ]
                if line.startswith("#") or any(
                    not tok.isdigit() and tok not in MISSING_TOKENS
                    for tok in (parts[i] for i in allele_col_indices)
                ):
                    continue
            if not parts[0]:
                continue
            assert allele_col_indices is not None
            row_vals: list[int] = []
            non_missing = False
            for idx in allele_col_indices:
                tok = parts[idx].strip() if idx < len(parts) else ""
                if tok in MISSING_TOKENS:
                    row_vals.append(0)
                elif tok.isdigit():
                    val = int(tok)
                    row_vals.append(val)
                    if val > 0:
                        non_missing = True
                else:
                    key = tok.upper()
                    mapped = non_int_map.get(key)
                    if mapped is None:
                        next_non_int += 1
                        mapped = next_non_int
                        non_int_map[key] = mapped
                    row_vals.append(mapped)
                    non_missing = True
            if non_missing:
                names.append(parts[0])
                rows.append(row_vals)

    if not rows:
        return [], np.zeros((0, 0), dtype=np.uint32)
    return names, np.array(rows, dtype=np.uint32)


def profile_groups(matrix: np.ndarray) -> list[int]:
    """Group identical profile rows, returning sample_idx -> group_id (0..G-1)."""
    seen: dict[bytes, int] = {}
    groups: list[int] = []
    for i in range(matrix.shape[0]):
        key = matrix[i].tobytes()
        gid = seen.get(key)
        if gid is None:
            gid = len(seen)
            seen[key] = gid
        groups.append(gid)
    return groups


def build_group_index(
    names: list[str], matrix: np.ndarray
) -> tuple[dict[str, int], np.ndarray, list[list[str]]]:
    """Build ``(sample_to_group, group_matrix, group_members)``."""
    groups = profile_groups(matrix)
    sample_to_group: dict[str, int] = {}
    rep_indices: list[int] = []
    group_members: list[list[str]] = []
    for idx, (name, gid) in enumerate(zip(names, groups, strict=True)):
        sample_to_group[name] = gid
        if gid == len(rep_indices):
            rep_indices.append(idx)
            group_members.append([name])
        else:
            group_members[gid].append(name)
    group_matrix = matrix[rep_indices] if rep_indices else matrix[:0]
    return sample_to_group, group_matrix, group_members


def parse_newick(text: str) -> NewickNode:
    """Iteratively parse a Newick string, preserving child order."""
    src = text.strip()
    if not src:
        raise ValueError("Empty Newick string")

    tokens: list[str] = []
    i = 0
    n = len(src)
    delims = set("(),:;")
    while i < n:
        ch = src[i]
        if ch.isspace():
            i += 1
            continue
        if ch in delims:
            tokens.append(ch)
            i += 1
            continue
        if ch == "'":
            j = i + 1
            buf: list[str] = []
            while j < n:
                if src[j] == "'":
                    if j + 1 < n and src[j + 1] == "'":
                        buf.append("'")
                        j += 2
                        continue
                    break
                buf.append(src[j])
                j += 1
            tokens.append("".join(buf))
            i = j + 1
            continue
        j = i
        while j < n and not src[j].isspace() and src[j] not in delims:
            j += 1
        tokens.append(src[i:j])
        i = j

    stack: list[NewickNode] = []
    last_node: NewickNode | None = None
    expect_length = False
    root: NewickNode | None = None

    for tok in tokens:
        if expect_length:
            if last_node is None:
                raise ValueError("Malformed Newick branch length")
            last_node.length = float(tok)
            expect_length = False
        elif tok == "(":
            node = NewickNode()
            if stack:
                stack[-1].children.append(node)
            stack.append(node)
            last_node = None
            root = node
        elif tok == ",":
            last_node = None
        elif tok == ")":
            if not stack:
                raise ValueError("Unbalanced ')' in Newick")
            last_node = stack.pop()
            root = last_node
        elif tok == ":":
            expect_length = True
        elif tok == ";":
            break
        else:
            if last_node is not None:
                last_node.name = tok
            else:
                node = NewickNode(name=tok)
                if stack:
                    stack[-1].children.append(node)
                else:
                    root = node
                last_node = node

    if root is None:
        raise ValueError("Failed to parse Newick root")
    return root


def newick_to_edges(tree: NewickNode) -> list[tuple[str, str, float]]:
    """Extract edges from a GrapeTree Newick tree using last-child representatives."""
    postorder: list[NewickNode] = []
    visit_stack: list[tuple[NewickNode, bool]] = [(tree, False)]
    while visit_stack:
        node, expanded = visit_stack.pop()
        if expanded:
            postorder.append(node)
        else:
            visit_stack.append((node, True))
            for child in reversed(node.children):
                visit_stack.append((child, False))

    rep: dict[int, str] = {}
    for node in postorder:
        if not node.children:
            rep[id(node)] = node.name
        else:
            rep[id(node)] = rep[id(node.children[-1])]

    edges: list[tuple[str, str, float]] = []
    for node in postorder:
        if not node.children:
            continue
        u_rep = rep[id(node)]
        for child in node.children[:-1]:
            edges.append((u_rep, rep[id(child)], float(child.length)))
    return edges


def gmlst_json_to_edges(path: Path) -> list[tuple[str, str, float]]:
    """Extract sample-level edges ``(src_sample, tgt_sample, weight)`` from JSON."""
    raw = json.loads(path.read_text(encoding="utf-8"))
    payload = raw["data"] if isinstance(raw, dict) and "data" in raw else raw
    nodes = payload["nodes"]
    edges = payload["edges"]

    id_to_sample: dict[int, str] = {}
    for node in nodes:
        nid = int(node["id"])
        members = node.get("members") or [node["label"]]
        id_to_sample[nid] = str(members[0])

    out: list[tuple[str, str, float]] = []
    for edge in edges:
        src = id_to_sample[int(edge["source"])]
        tgt = id_to_sample[int(edge["target"])]
        out.append((src, tgt, float(edge["weight"])))
    return out


def to_group_edges(
    edges: list[tuple[str, str, float]],
    sample_to_group: dict[str, int],
    n_groups: int,
) -> tuple[list[tuple[int, int, float]], dict[str, object]]:
    """Collapse sample edges to unique group edges and validate spanning tree."""
    deduped: dict[tuple[int, int], float] = {}
    duplicate_pairs = 0
    unmapped_samples = 0

    for src, tgt, weight in edges:
        gu = sample_to_group.get(src)
        gv = sample_to_group.get(tgt)
        if gu is None or gv is None:
            unmapped_samples += 1
            continue
        if gu == gv:
            continue
        pair = (gu, gv) if gu < gv else (gv, gu)
        if pair in deduped:
            duplicate_pairs += 1
            if weight < deduped[pair]:
                deduped[pair] = weight
        else:
            deduped[pair] = weight

    group_edges = [(u, v, w) for (u, v), w in sorted(deduped.items())]

    parent = list(range(n_groups))

    def _find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    components = n_groups
    has_cycle = False
    for u, v, _ in group_edges:
        ru, rv = _find(u), _find(v)
        if ru == rv:
            has_cycle = True
        else:
            parent[rv] = ru
            components -= 1

    expected_edges = max(0, n_groups - 1)
    is_valid = (
        unmapped_samples == 0
        and not has_cycle
        and len(group_edges) == expected_edges
        and (n_groups == 0 or components == 1)
    )
    info: dict[str, object] = {
        "valid_spanning_tree": is_valid,
        "n_edges": len(group_edges),
        "expected_edges": expected_edges,
        "n_components": components,
        "has_cycle": has_cycle,
        "duplicate_pairs": duplicate_pairs,
        "unmapped_samples": unmapped_samples,
    }
    return group_edges, info


@overload
def scaled_cost(raw: int, comp: int, n_loci: int, metric: str = "round") -> int: ...


@overload
def scaled_cost(
    raw: np.ndarray, comp: np.ndarray, n_loci: int, metric: str = "round"
) -> np.ndarray: ...


def scaled_cost(
    raw: np.ndarray | int,
    comp: np.ndarray | int,
    n_loci: int,
    metric: str = "round",
) -> np.ndarray | int:
    """Compute scaled integer edge cost under ``round`` or ``grapetree`` metric."""
    if metric not in ("round", "grapetree"):
        raise ValueError(f"Unknown metric {metric!r}; expected 'round' or 'grapetree'")

    if isinstance(raw, np.ndarray) or isinstance(comp, np.ndarray):
        raw_arr = np.asarray(raw, dtype=np.float64)
        comp_arr = np.asarray(comp, dtype=np.float64)
        if metric == "round":
            scaled = np.where(
                comp_arr > 0,
                np.round(raw_arr * float(n_loci) / np.maximum(comp_arr, 1.0)),
                float(n_loci),
            )
            return scaled.astype(np.int32)
        dist32 = ((raw_arr + 0.01) * float(n_loci) / (comp_arr + 0.01)).astype(
            np.float32
        )
        return np.round(dist32).astype(np.int32)

    if metric == "round":
        if comp <= 0:
            return int(n_loci)
        return int(np.round(raw * float(n_loci) / float(comp)))

    dist32_scalar = np.float32(
        (float(raw) + 0.01) * float(n_loci) / (float(comp) + 0.01)
    )
    return int(np.round(dist32_scalar))


def canonical_edge_costs(
    group_edges: list[tuple[int, int, float]],
    group_matrix: np.ndarray,
    *,
    metric: str = "round",
) -> dict[str, object]:
    """Compute canonical raw_diff and scaled costs for edges."""
    n_loci = int(group_matrix.shape[1]) if group_matrix.ndim == 2 else 0
    edge_costs: dict[tuple[int, int], tuple[int, int]] = {}
    costs: list[int] = []
    raw_diffs: list[int] = []
    tool_mismatches = 0

    for u, v, tool_weight in group_edges:
        a = group_matrix[u]
        b = group_matrix[v]
        both = (a > 0) & (b > 0)
        comparable = int(np.sum(both))
        raw_diff = int(np.sum((a != b) & both))
        cost = scaled_cost(raw_diff, comparable, n_loci, metric=metric)
        if int(round(tool_weight)) != raw_diff:
            tool_mismatches += 1
        edge_costs[(u, v)] = (cost, raw_diff)
        costs.append(cost)
        raw_diffs.append(raw_diff)

    return {
        "edge_costs": edge_costs,
        "costs": costs,
        "raw_diffs": raw_diffs,
        "total_cost": int(sum(costs)),
        "total_raw": int(sum(raw_diffs)),
        "tool_weight_mismatches": tool_mismatches,
    }


def compute_oracle_mst(
    group_matrix: np.ndarray,
    *,
    metric: str = "round",
    max_groups: int = 12_000,
    use_numba: bool = True,
) -> dict[str, object]:
    """Exact MST over scaled distances via Prim (default cap G <= 12,000)."""
    if metric not in ("round", "grapetree"):
        raise ValueError(f"Unknown metric {metric!r}; expected 'round' or 'grapetree'")
    g_count, n_loci = int(group_matrix.shape[0]), int(group_matrix.shape[1])
    if g_count <= 1:
        return {
            "oracle_total_cost": 0,
            "oracle_total_raw": 0,
            "oracle_metric": metric,
        }
    if g_count > max_groups:
        raise ValueError(f"Oracle MST capped at G <= {max_groups} (got {g_count})")

    has_missing = bool(np.any(group_matrix == 0))
    cost_mat = np.zeros((g_count, g_count), dtype=np.int32)

    used_numba = False
    if use_numba and _NUMBA is not None and g_count * n_loci >= _ORACLE_NUMBA_MIN_CELLS:
        kernel = _get_oracle_kernel()
        if kernel is not None:
            mat_contig = np.ascontiguousarray(group_matrix, dtype=np.uint32)
            kernel(mat_contig, cost_mat, metric == "grapetree", has_missing)
            used_numba = True

    if not used_numba:
        row_block = 16
        col_block = 512

        if not has_missing:
            for i0 in range(0, g_count, row_block):
                i1 = min(i0 + row_block, g_count)
                a = group_matrix[i0:i1]
                for j0 in range(i0, g_count, col_block):
                    j1 = min(j0 + col_block, g_count)
                    b = group_matrix[j0:j1]
                    diffs = np.sum(
                        a[:, None, :] != b[None, :, :], axis=2, dtype=np.int32
                    )
                    if metric == "round":
                        block_cost = diffs
                    else:
                        comp = np.full(diffs.shape, n_loci, dtype=np.int32)
                        block_cost = scaled_cost(diffs, comp, n_loci, metric=metric)
                    cost_mat[i0:i1, j0:j1] = block_cost
                    cost_mat[j0:j1, i0:i1] = block_cost.T
        else:
            present = group_matrix > 0
            for i0 in range(0, g_count, row_block):
                i1 = min(i0 + row_block, g_count)
                a = group_matrix[i0:i1]
                pa = present[i0:i1]
                for j0 in range(i0, g_count, col_block):
                    j1 = min(j0 + col_block, g_count)
                    b = group_matrix[j0:j1]
                    pb = present[j0:j1]
                    both = pa[:, None, :] & pb[None, :, :]
                    comp = np.sum(both, axis=2, dtype=np.int32)
                    raw = np.sum(
                        (a[:, None, :] != b[None, :, :]) & both, axis=2, dtype=np.int32
                    )
                    scaled = scaled_cost(raw, comp, n_loci, metric=metric)
                    cost_mat[i0:i1, j0:j1] = scaled
                    cost_mat[j0:j1, i0:i1] = scaled.T

    np.fill_diagonal(cost_mat, 0)

    in_tree = np.zeros(g_count, dtype=bool)
    in_tree[0] = True
    min_cost = cost_mat[0].astype(np.int64)
    parent = np.zeros(g_count, dtype=np.int32)
    sentinel = np.int64(10**12)

    total_cost = 0
    total_raw = 0
    for _ in range(g_count - 1):
        masked = np.where(~in_tree, min_cost, sentinel)
        u = int(np.argmin(masked))
        p = int(parent[u])
        total_cost += int(min_cost[u])
        a = group_matrix[p]
        b = group_matrix[u]
        if not has_missing:
            total_raw += int(np.sum(a != b))
        else:
            total_raw += int(np.sum((a != b) & (a > 0) & (b > 0)))
        in_tree[u] = True
        row = cost_mat[u]
        better = (~in_tree) & (row < min_cost)
        min_cost[better] = row[better]
        parent[better] = u

    return {
        "oracle_total_cost": total_cost,
        "oracle_total_raw": total_raw,
        "oracle_metric": metric,
    }


def single_linkage_partition(
    n_groups: int,
    edge_costs: dict[tuple[int, int], tuple[int, int]],
    threshold: int,
) -> list[int]:
    """Cluster groups by retaining only edges with canonical cost <= *threshold*."""
    parent = list(range(n_groups))

    def _find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for (u, v), (cost, _) in edge_costs.items():
        if cost <= threshold:
            ru, rv = _find(u), _find(v)
            if ru != rv:
                if ru < rv:
                    parent[rv] = ru
                else:
                    parent[ru] = rv

    return [_find(i) for i in range(n_groups)]


def adjusted_rand_index(labels_a: list[int], labels_b: list[int]) -> float:
    """Compute exact Adjusted Rand Index (Hubert & Arabie) without scipy."""
    if len(labels_a) != len(labels_b):
        raise ValueError("Partition label lengths must match")
    n = len(labels_a)
    if n <= 1:
        return 1.0

    contingency: Counter[tuple[int, int]] = Counter(
        zip(labels_a, labels_b, strict=True)
    )
    row_sums: Counter[int] = Counter(labels_a)
    col_sums: Counter[int] = Counter(labels_b)

    sum_comb_c = sum(c * (c - 1) // 2 for c in contingency.values())
    sum_comb_a = sum(r * (r - 1) // 2 for r in row_sums.values())
    sum_comb_b = sum(c * (c - 1) // 2 for c in col_sums.values())
    total_comb = n * (n - 1) // 2
    expected = (sum_comb_a * sum_comb_b) / total_comb
    max_idx = 0.5 * (sum_comb_a + sum_comb_b)

    if max_idx == expected:
        return 1.0 if sum_comb_c == expected else 0.0
    return (sum_comb_c - expected) / (max_idx - expected)


def partitions_equal(labels_a: list[int], labels_b: list[int]) -> bool:
    """Return True iff *labels_a* and *labels_b* induce the exact same partition."""
    if len(labels_a) != len(labels_b):
        return False
    mapping_ab: dict[int, int] = {}
    mapping_ba: dict[int, int] = {}
    for a, b in zip(labels_a, labels_b, strict=True):
        prev_b = mapping_ab.get(a)
        if prev_b is None:
            mapping_ab[a] = b
        elif prev_b != b:
            return False
        prev_a = mapping_ba.get(b)
        if prev_a is None:
            mapping_ba[b] = a
        elif prev_a != a:
            return False
    return True


def _average_ranks(arr: np.ndarray) -> np.ndarray:
    """Compute 1-based average ranks via numpy sorting (handles ties accurately)."""
    n = arr.size
    order = np.argsort(arr, kind="mergesort")
    sorted_vals = arr[order]
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i + 1
        while j < n and sorted_vals[j] == sorted_vals[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_rank
        i = j
    return ranks


def _pearson(x: np.ndarray, y: np.ndarray) -> float:
    if x.size < 2:
        return 1.0
    dx = x - np.mean(x)
    dy = y - np.mean(y)
    denom = float(np.sqrt(np.sum(dx * dx) * np.sum(dy * dy)))
    if denom == 0.0:
        return 1.0 if np.allclose(x, y) else 0.0
    return float(np.sum(dx * dy) / denom)


def _bfs_path_distances(
    n_groups: int,
    adj: list[list[tuple[int, int]]],
    sources: list[int],
) -> np.ndarray:
    """Compute raw-weight tree path distances from *sources* to all groups."""
    out = np.full((len(sources), n_groups), -1, dtype=np.int64)
    for row_idx, src in enumerate(sources):
        dists = out[row_idx]
        dists[src] = 0
        queue: deque[int] = deque([src])
        while queue:
            u = queue.popleft()
            du = int(dists[u])
            for v, w in adj[u]:
                if dists[v] < 0:
                    dists[v] = du + w
                    queue.append(v)
    return out


def path_distance_agreement(
    n_groups: int,
    edge_costs_a: dict[tuple[int, int], tuple[int, int]],
    edge_costs_b: dict[tuple[int, int], tuple[int, int]],
    *,
    max_sources: int = 200,
    seed: int = 12345,
) -> dict[str, float]:
    """Compare raw-weight tree path lengths across up to 200 sampled sources."""
    if n_groups <= 1:
        return {"pearson": 1.0, "spearman": 1.0, "median_rel_diff": 0.0}

    adj_a: list[list[tuple[int, int]]] = [[] for _ in range(n_groups)]
    adj_b: list[list[tuple[int, int]]] = [[] for _ in range(n_groups)]
    for (u, v), (_, raw) in edge_costs_a.items():
        adj_a[u].append((v, raw))
        adj_a[v].append((u, raw))
    for (u, v), (_, raw) in edge_costs_b.items():
        adj_b[u].append((v, raw))
        adj_b[v].append((u, raw))

    rng = np.random.default_rng(seed)
    if n_groups <= max_sources:
        sources = list(range(n_groups))
    else:
        sources = [
            int(x) for x in rng.choice(n_groups, size=max_sources, replace=False)
        ]

    dist_a = _bfs_path_distances(n_groups, adj_a, sources)
    dist_b = _bfs_path_distances(n_groups, adj_b, sources)

    mask = np.ones_like(dist_a, dtype=bool)
    for idx, src in enumerate(sources):
        mask[idx, src] = False
    valid = mask & (dist_a >= 0) & (dist_b >= 0)
    if not np.any(valid):
        return {"pearson": 0.0, "spearman": 0.0, "median_rel_diff": 1.0}

    va = dist_a[valid].astype(np.float64)
    vb = dist_b[valid].astype(np.float64)
    pearson = _pearson(va, vb)
    spearman = _pearson(_average_ranks(va), _average_ranks(vb))

    pos = vb > 0
    if np.any(pos):
        rel = np.abs(va[pos] - vb[pos]) / vb[pos]
        median_rel_diff = float(np.median(rel))
    else:
        median_rel_diff = 0.0

    return {
        "pearson": round(pearson, 6),
        "spearman": round(spearman, 6),
        "median_rel_diff": round(median_rel_diff, 6),
    }


def _degree_stats(
    n_groups: int, edge_costs: dict[tuple[int, int], tuple[int, int]]
) -> dict[str, object]:
    deg = [0] * n_groups
    for u, v in edge_costs:
        deg[u] += 1
        deg[v] += 1
    max_degree = max(deg) if deg else 0
    leaves = sum(1 for d in deg if d == 1)
    top10 = sorted(range(n_groups), key=lambda g: (-deg[g], g))[:10]
    return {"max_degree": max_degree, "leaves": leaves, "top10_hubs": top10}


def true_link_recall(
    truth_links: dict[str, str | None],
    sample_to_group: dict[str, int],
    edge_costs: dict[tuple[int, int], tuple[int, int]],
) -> float | None:
    """Fraction of sampled nearest-ancestor links recovered in the undirected tree."""
    true_group_edges: set[tuple[int, int]] = set()
    for sample, anc in truth_links.items():
        if anc is None:
            continue
        gs = sample_to_group.get(sample)
        ga = sample_to_group.get(anc)
        if gs is None or ga is None or gs == ga:
            continue
        true_group_edges.add((gs, ga) if gs < ga else (ga, gs))
    if not true_group_edges:
        return None
    present = sum(1 for pair in true_group_edges if pair in edge_costs)
    return round(present / len(true_group_edges), 6)


def compare_trees(
    *,
    edges_a: list[tuple[str, str, float]],
    edges_b: list[tuple[str, str, float]],
    sample_to_group: dict[str, int],
    group_matrix: np.ndarray,
    group_members: list[list[str]],
    truth_links: dict[str, str | None] | None = None,
    oracle: dict[str, object] | None = None,
) -> dict[str, object]:
    """Compute the full parity metric bundle for group-collapsed trees (A, B)."""
    n_groups = int(group_matrix.shape[0])
    g_edges_a, valid_a = to_group_edges(edges_a, sample_to_group, n_groups)
    g_edges_b, valid_b = to_group_edges(edges_b, sample_to_group, n_groups)

    canon_a = canonical_edge_costs(g_edges_a, group_matrix)
    canon_b = canonical_edge_costs(g_edges_b, group_matrix)

    edge_costs_a: dict[tuple[int, int], tuple[int, int]] = canon_a["edge_costs"]  # type: ignore[assignment]
    edge_costs_b: dict[tuple[int, int], tuple[int, int]] = canon_b["edge_costs"]  # type: ignore[assignment]

    cost_a = int(canon_a["total_cost"])  # type: ignore[arg-type]
    cost_b = int(canon_b["total_cost"])  # type: ignore[arg-type]
    raw_a = int(canon_a["total_raw"])  # type: ignore[arg-type]
    raw_b = int(canon_b["total_raw"])  # type: ignore[arg-type]

    set_a = set(edge_costs_a.keys())
    set_b = set(edge_costs_b.keys())
    union_size = len(set_a | set_b)
    jaccard = len(set_a & set_b) / union_size if union_size > 0 else 1.0

    partitions: dict[str, dict[str, object]] = {}
    for t in PARTITION_THRESHOLDS:
        pa = single_linkage_partition(n_groups, edge_costs_a, t)
        pb = single_linkage_partition(n_groups, edge_costs_b, t)
        partitions[str(t)] = {
            "ari": round(adjusted_rand_index(pa, pb), 6),
            "equal": partitions_equal(pa, pb),
        }

    path_agree = path_distance_agreement(n_groups, edge_costs_a, edge_costs_b)
    deg_a = _degree_stats(n_groups, edge_costs_a)
    deg_b = _degree_stats(n_groups, edge_costs_b)
    hubs_a = set(deg_a["top10_hubs"])  # type: ignore[arg-type]
    hubs_b = set(deg_b["top10_hubs"])  # type: ignore[arg-type]
    hub_overlap = len(hubs_a & hubs_b)

    discordant_rows: list[dict[str, object]] = []
    for pair in sorted(set_a - set_b):
        cost, raw = edge_costs_a[pair]
        discordant_rows.append(
            {
                "tree": "A_only",
                "u": group_members[pair[0]][0],
                "v": group_members[pair[1]][0],
                "cost": cost,
                "raw_diff": raw,
            }
        )
    for pair in sorted(set_b - set_a):
        cost, raw = edge_costs_b[pair]
        discordant_rows.append(
            {
                "tree": "B_only",
                "u": group_members[pair[0]][0],
                "v": group_members[pair[1]][0],
                "cost": cost,
                "raw_diff": raw,
            }
        )
    discordant_rows.sort(
        key=lambda row: (-int(row["cost"]), str(row["tree"]), str(row["u"]))  # type: ignore[arg-type]
    )

    cost_multiset_equal = sorted(canon_a["costs"]) == sorted(canon_b["costs"])  # type: ignore[arg-type]

    result: dict[str, object] = {
        "n_groups": n_groups,
        "valid_a": valid_a,
        "valid_b": valid_b,
        "total_cost_a": cost_a,
        "total_cost_b": cost_b,
        "cost_diff": cost_a - cost_b,
        "cost_rel_diff": round(abs(cost_a - cost_b) / max(cost_b, 1), 6),
        "total_raw_a": raw_a,
        "total_raw_b": raw_b,
        "raw_diff_delta": raw_a - raw_b,
        "raw_rel_diff": round(abs(raw_a - raw_b) / max(raw_b, 1), 6),
        "cost_multiset_equal": cost_multiset_equal,
        "edge_jaccard": round(jaccard, 6),
        "partitions": partitions,
        "path_agreement": path_agree,
        "degree_a": {
            "max_degree": deg_a["max_degree"],
            "leaves": deg_a["leaves"],
        },
        "degree_b": {
            "max_degree": deg_b["max_degree"],
            "leaves": deg_b["leaves"],
        },
        "top10_hub_overlap": hub_overlap,
        "tool_weight_mismatches_a": canon_a["tool_weight_mismatches"],
        "tool_weight_mismatches_b": canon_b["tool_weight_mismatches"],
        "discordant_top20": discordant_rows[:20],
    }

    if truth_links is not None:
        result["true_link_recall_a"] = true_link_recall(
            truth_links, sample_to_group, edge_costs_a
        )
        result["true_link_recall_b"] = true_link_recall(
            truth_links, sample_to_group, edge_costs_b
        )
    if oracle is not None:
        oracle_cost = int(oracle["oracle_total_cost"])  # type: ignore[arg-type]
        result["oracle_total_cost"] = oracle_cost
        result["oracle_total_raw"] = oracle["oracle_total_raw"]
        result["cost_vs_oracle_a"] = cost_a - oracle_cost
        result["cost_vs_oracle_b"] = cost_b - oracle_cost
    return result


def compute_verdict(pair_name: str, metrics: dict[str, object]) -> str:
    """Apply the parity acceptance criteria for *pair_name*."""
    valid_a = bool(metrics["valid_a"]["valid_spanning_tree"])  # type: ignore[index]
    valid_b = bool(metrics["valid_b"]["valid_spanning_tree"])  # type: ignore[index]
    if not valid_a or not valid_b:
        return "FLAG" if pair_name == "classic_vs_MSTree" else "FAIL"

    partitions: dict[str, dict[str, object]] = metrics["partitions"]  # type: ignore[assignment]
    if pair_name == "classic_vs_MSTree":
        cost_rel = float(metrics["cost_rel_diff"])  # type: ignore[arg-type]
        ari_ok = all(
            math.isclose(float(partitions[str(t)]["ari"]), 1.0, abs_tol=1e-9)  # type: ignore[arg-type]
            for t in (1, 2, 5, 10, 20, 50)
        )
        if cost_rel <= 0.0005 and ari_ok:
            return "PASS"
        return "FLAG"

    if pair_name == "v2_vs_MSTreeV2":
        raw_rel = float(metrics["raw_rel_diff"])  # type: ignore[arg-type]
        spearman = float(metrics["path_agreement"]["spearman"])  # type: ignore[index, arg-type]
        min_ari = min(
            float(partitions[str(t)]["ari"])  # type: ignore[arg-type]
            for t in (2, 5, 10)
        )
        if raw_rel <= 0.01 and spearman >= 0.98 and min_ari >= 0.99:
            return "PASS"
        if raw_rel <= 0.03 and spearman >= 0.95:
            return "WARN"
        return "FAIL"

    return "INFO"
