"""GrapeTree-compatible MST backends (MSTreeV2 and classic Kruskal)."""

from __future__ import annotations

import logging
import math
import threading
from typing import Any

import numpy as np

from gmlst.visual._numba_runtime import (
    KernelState as _KernelState,
)
from gmlst.visual._numba_runtime import (
    import_numba as _import_numba,
)
from gmlst.visual.mst_edmonds import solve_rootless_arborescence
from gmlst.visual.mst_shared import (
    DirectedEdge,
    MstNode,
    _asymmetric_profile_difference,
    _profile_difference,
    is_missing,
    normalize_allele,
    pack_profiles,
)
from gmlst.visual.mst_shared import (
    edge_sort_key as _edge_sort_key,
)

_NUMBA_MIN_CELLS = 50_000

_NUMBA: Any = _import_numba()
_PRANGE: Any = _NUMBA.prange if _NUMBA is not None else range
_logger = logging.getLogger(__name__)

_KERNEL_LOCK = threading.Lock()
_ASYM_KERNEL_STATE: tuple[_KernelState, Any] = (_KernelState.UNINITIALIZED, None)


def _asym_distance_kernel_impl(
    codes: np.ndarray,
    out: np.ndarray,
    include_missing: bool,
) -> None:
    n, n_loci = codes.shape
    for t in _PRANGE(n):
        col_t = codes[t]
        if include_missing:
            for s in range(n):
                if s == t:
                    out[s, t] = np.float32(0.0)
                    continue
                row_s = codes[s]
                diffs = 0
                for k in range(n_loci):
                    a = row_s[k]
                    b = col_t[k]
                    if (a != 0 or b != 0) and a != b:
                        diffs += 1
                out[s, t] = np.float32(diffs)
        else:
            present_t = 0
            for k in range(n_loci):
                if col_t[k] != 0:
                    present_t += 1
            if present_t == 0:
                for s in range(n):
                    out[s, t] = np.float32(0.0)
                continue
            scale = float(n_loci) / float(present_t)
            for s in range(n):
                if s == t:
                    out[s, t] = np.float32(0.0)
                    continue
                row_s = codes[s]
                diffs = 0
                for k in range(n_loci):
                    b = col_t[k]
                    if b != 0 and row_s[k] != b:
                        diffs += 1
                out[s, t] = np.float32(diffs * scale)


def _compile_asym_kernel(numba: Any) -> Any:
    global _PRANGE
    _PRANGE = numba.prange
    return numba.njit(parallel=True, cache=True, boundscheck=False, nogil=True)(
        _asym_distance_kernel_impl
    )


def _get_asym_kernel() -> Any:
    global _ASYM_KERNEL_STATE
    if _NUMBA is None:
        return None
    with _KERNEL_LOCK:
        state, kernel = _ASYM_KERNEL_STATE
        if state is _KernelState.READY:
            return kernel
        if state is _KernelState.COMPILE_FAILED:
            return None
        try:
            compiled = _compile_asym_kernel(_NUMBA)
        except Exception:  # pragma: no cover - depends on numba build
            _ASYM_KERNEL_STATE = (_KernelState.COMPILE_FAILED, None)
            _logger.warning(
                "numba asymmetric distance kernel unavailable; using numpy fallback",
                exc_info=True,
            )
            return None
        _ASYM_KERNEL_STATE = (_KernelState.READY, compiled)
        return compiled


def _encode_v2_profiles(nodes: list[MstNode], n_loci: int) -> np.ndarray:
    """Encode normalized profiles as int32 codes (0 = missing, sorted 1..K/locus)."""
    n = len(nodes)
    codes = np.zeros((n, n_loci), dtype=np.int32)
    if n == 0 or n_loci == 0:
        return codes

    for j in range(n_loci):
        col_tokens: list[str] = []
        distinct: set[str] = set()
        for node in nodes:
            raw = node.profile[j]
            if is_missing(raw):
                col_tokens.append("")
                continue
            norm = normalize_allele(raw)
            if not norm or is_missing(norm):
                col_tokens.append("")
                continue
            col_tokens.append(norm)
            distinct.add(norm)
        if not distinct:
            continue
        code_map = {token: idx for idx, token in enumerate(sorted(distinct), start=1)}
        for i, token in enumerate(col_tokens):
            if token:
                codes[i, j] = code_map[token]
    return codes


def _asymmetric_distance_matrix(
    codes: np.ndarray,
    *,
    include_missing: bool,
) -> np.ndarray:
    """GrapeTree-style directional distance matrix ``dist[source, target]``.

    With ``include_missing=False`` (default ``pair_delete``), missing loci in
    *target* are ignored and differences on target-present loci are scaled by
    ``n_loci / present(target)`` (matching GrapeTree ``distance_matrix.asymmetric``).
    """
    n, n_loci = int(codes.shape[0]), int(codes.shape[1])
    dist = np.zeros((n, n), dtype=np.float32)
    if n <= 1 or n_loci == 0:
        return dist

    if n * n_loci >= _NUMBA_MIN_CELLS and _NUMBA is not None:
        kernel = _get_asym_kernel()
        if kernel is not None:
            try:
                kernel(codes, dist, include_missing)
                return dist
            except Exception:  # pragma: no cover - depends on numba build
                dist.fill(0.0)

    present = codes != 0
    if include_missing:
        for t in range(n):
            col_t = codes[t]
            pt = present[t]
            diffs = np.sum((codes != col_t) & (present | pt), axis=1)
            dist[:, t] = diffs.astype(np.float32)
    else:
        for t in range(n):
            pt = present[t]
            ct = int(pt.sum())
            if ct == 0:
                continue
            diffs = np.sum((codes != codes[t]) & pt, axis=1)
            dist[:, t] = (diffs * (float(n_loci) / float(ct))).astype(np.float32)
    np.fill_diagonal(dist, 0.0)
    return dist


def _harmonic_weights(
    dist: np.ndarray,
    group_sizes: list[int],
) -> np.ndarray:
    """Rank nodes by outgoing harmonic mean distance (primary) and -group size."""
    n = int(dist.shape[0])
    if n <= 1:
        return np.zeros(n, dtype=np.float64)

    harmonic = float(n) / np.sum(1.0 / (dist + 0.1), axis=1)
    order = np.lexsort((-np.asarray(group_sizes, dtype=np.int64), harmonic))
    weights = np.empty(n, dtype=np.float64)
    weights[order] = np.arange(n, dtype=np.float64) / float(n)
    return weights


def _shortcut_links_and_contract(
    work: np.ndarray,
    weights: np.ndarray,
) -> tuple[list[tuple[int, int, float]], np.ndarray]:
    """Attach near-identical targets to higher-ranked sources and contract rows."""
    n = int(work.shape[0])
    if n < 3000:
        cutoff = 2
    elif n < 10000:
        cutoff = 5
    elif n < 30000:
        cutoff = 10
    else:
        cutoff = 20

    shortcuts: list[tuple[int, int, float]] = []
    for target in range(n):
        sources = np.flatnonzero(
            (work[:, target] < (cutoff + 1)) & (weights < weights[target])
        )
        if sources.size == 0:
            continue
        scores = work[sources, target] + weights[sources]
        best = int(np.argmin(scores))
        best_source = int(sources[best])
        shortcuts.append((best_source, target, float(work[best_source, target])))

    for source, target, _score in shortcuts:
        np.minimum(work[source], work[target], out=work[source])

    shortcut_targets = {target for _, target, _ in shortcuts}
    presence = np.array(
        [idx for idx in range(n) if idx not in shortcut_targets],
        dtype=np.int32,
    )
    return shortcuts, presence


def _contemporary(
    a0: float,
    a1: float,
    b: float,
    c: float,
    n_loci: int,
) -> bool:
    """GrapeTree 3-taxon contemporary vs serial likelihood-ratio test."""
    nl = float(n_loci)
    if nl <= 1.0:
        return True

    a0 = max(min(float(a0), nl - 0.5), 0.5)
    a1 = max(min(float(a1), nl - 0.5), 0.5)
    b = max(min(float(b), nl - 0.5), 0.5)
    c = max(min(float(c), nl - 0.5), 0.5)
    if b >= a0 + c and b >= a1 + c:
        return False
    if b == c:
        return True

    s11 = math.sqrt(1.0 - a0 / nl)
    s12 = (2.0 * nl - b - c) / 2.0 / math.sqrt(nl * (nl - a0))
    v = 1.0 - ((nl - a1) * (nl - c) / nl + (nl - b)) / 2.0 / nl
    denom = b - 2.0 * nl * v
    if denom == 0.0:
        return True
    s21 = 1.0 + a1 * v / denom
    s22 = 1.0 + c * v / denom

    eps = 1e-15

    def _slog(x: float) -> float:
        return math.log(max(x, eps))

    p1 = (
        a0 * _slog(1.0 - s11 * s11)
        + (nl - a0) * _slog(s11 * s11)
        + (b + c) * _slog(1.0 - s11 * s12)
        + (2.0 * nl - b - c) * _slog(s11 * s12)
    )
    p2 = (
        a1 * _slog(1.0 - s21)
        + (nl - a1) * _slog(s21)
        + b * _slog(1.0 - s21 * s22)
        + (nl - b) * _slog(s21 * s22)
        + c * _slog(1.0 - s22)
        + (nl - c) * _slog(s22)
    )
    return p1 >= p2


def _branch_recraft_v2(
    branches: list[tuple[int, int, float]],
    dist: np.ndarray,
    weights: np.ndarray,
    n_loci: int,
) -> list[tuple[int, int]]:
    """Incremental component-scoped local branch recrafting (GrapeTree MSTreeV2)."""
    if not branches:
        return []

    endpoints = {node for u, v, _ in branches for node in (u, v)}
    group_id: dict[int, int] = {node: node for node in endpoints}
    groups: dict[int, list[int]] = {node: [node] for node in endpoints}
    childrens: dict[int, list[int]] = {node: [] for node in endpoints}

    ordered = sorted(
        [(u, v, float(dist[u, v])) for u, v, _ in branches],
        key=lambda br: (
            br[2],
            min(float(weights[br[0]]), float(weights[br[1]])),
            max(float(weights[br[0]]), float(weights[br[1]])),
        ),
    )

    i = 0
    while i < len(ordered):
        src, tgt, _brlen = ordered[i]
        sources = groups[group_id[src]]
        targets = groups[group_id[tgt]]
        tried: dict[int, int] = {}

        if len(sources) > 1:
            top_sources = sorted(
                (float(weights[s]), float(dist[s, tgt]), s) for s in sources
            )[:3]
            for _w, d, s in top_sources:
                if s == src:
                    break
                cur_d = float(dist[src, tgt])
                if d < 1.5 * cur_d and _contemporary(
                    float(dist[s, src]),
                    float(dist[src, s]),
                    d,
                    cur_d,
                    n_loci,
                ):
                    tried[src] = s
                    src = s
                    break
            while src not in tried:
                tried[src] = src
                cur_d = float(dist[src, tgt])
                mid_nodes = sorted(
                    (float(weights[s]), float(dist[s, tgt]), s)
                    for s in childrens[src]
                    if s not in tried and float(dist[s, tgt]) < 2.0 * cur_d
                )
                for w_m, d_m, s_m in mid_nodes:
                    if d_m < cur_d:
                        if not _contemporary(
                            float(dist[src, s_m]),
                            float(dist[s_m, src]),
                            cur_d,
                            d_m,
                            n_loci,
                        ):
                            tried[src] = s_m
                            src = s_m
                            break
                    elif w_m < float(weights[src]) and _contemporary(
                        float(dist[s_m, src]),
                        float(dist[src, s_m]),
                        d_m,
                        cur_d,
                        n_loci,
                    ):
                        tried[src] = s_m
                        src = s_m
                        break
                    tried[s_m] = src

        if len(targets) > 1:
            top_targets = sorted(
                (float(weights[t]), float(dist[src, t]), t) for t in targets
            )[:3]
            for _w, d, t in top_targets:
                if t == tgt:
                    break
                cur_d = float(dist[src, tgt])
                if d < 1.5 * cur_d and _contemporary(
                    float(dist[t, tgt]),
                    float(dist[tgt, t]),
                    d,
                    cur_d,
                    n_loci,
                ):
                    tried[tgt] = t
                    tgt = t
                    break

        brlen = float(dist[src, tgt])
        ordered[i] = (src, tgt, brlen)
        if i >= len(ordered) - 1 or ordered[i + 1][2] >= brlen:
            src_gid = group_id[src]
            tgt_gid = group_id[tgt]
            for t_node in targets:
                group_id[t_node] = src_gid
            groups[src_gid].extend(groups.pop(tgt_gid, []))
            childrens[src].append(tgt)
            childrens[tgt].append(src)
            i += 1
        else:
            ordered[i:] = sorted(ordered[i:], key=lambda br: br[2])

    return [(src, tgt) for src, tgt, _ in ordered]


def _to_payload(edges: list[DirectedEdge]) -> list[dict[str, object]]:
    return [
        {
            "source": edge.source,
            "target": edge.target,
            "weight": edge.weight,
            "asymmetric_weight": edge.asymmetric_weight,
            "source_label": edge.source_label,
            "target_label": edge.target_label,
            "mismatch_count": edge.weight,
            "mismatch_loci": list(edge.mismatch_loci),
            "asymmetric_mismatch_loci": list(edge.asymmetric_mismatch_loci),
        }
        for edge in edges
    ]


def encode_v2_packed_codes(
    rep_codes: np.ndarray,
    locus_tokens: list[tuple[str, ...]],
) -> np.ndarray:
    """Convert PackedTable representative codes into sorted-token int32 v2 codes."""
    n = int(rep_codes.shape[0])
    n_loci = int(rep_codes.shape[1]) if rep_codes.ndim == 2 else 0
    out = np.zeros((n, n_loci), dtype=np.int32)
    if n == 0 or n_loci == 0:
        return out
    for j in range(n_loci):
        toks = locus_tokens[j]
        if len(toks) <= 1:
            continue
        ranked = sorted(
            (tok, old_code) for old_code, tok in enumerate(toks) if old_code > 0 and tok
        )
        if not ranked:
            continue
        remap = np.zeros(len(toks), dtype=np.int32)
        for new_rank, (_tok, old_code) in enumerate(ranked, start=1):
            remap[old_code] = new_rank
        out[:, j] = remap[rep_codes[:, j]]
    return out


def solve_grapetree_v2_from_codes(
    codes: np.ndarray,
    group_sizes: list[int],
    *,
    include_missing: bool,
) -> list[tuple[int, int, float]]:
    """Run GrapeTree v2 (MSTreeV2) directly on sorted-token ``int32`` codes.

    Returns ``[(orig_src, orig_tgt, combined_weight), ...]`` over ``0..n-1``.
    """
    n = int(codes.shape[0])
    if n <= 1:
        return []
    n_loci = int(codes.shape[1]) if codes.ndim == 2 else 0
    if n_loci == 0:
        return [(0, idx, 0.0) for idx in range(1, n)]

    perm = np.lexsort(codes.T)
    p_codes = codes[perm]
    p_sizes = [group_sizes[int(idx)] for idx in perm]

    dist = _asymmetric_distance_matrix(p_codes, include_missing=include_missing)
    weights = _harmonic_weights(dist, p_sizes)
    work = dist.copy()
    shortcuts, presence = _shortcut_links_and_contract(work, weights)

    branches: list[tuple[int, int, float]] = []
    if presence.size > 1:
        sub = (
            np.round(work[np.ix_(presence, presence)], 0).astype(np.float64)
            + weights[presence, None]
        )
        np.fill_diagonal(sub, np.inf)
        for u_sub, v_sub in solve_rootless_arborescence(sub):
            src_idx = int(presence[u_sub])
            tgt_idx = int(presence[v_sub])
            branches.append((src_idx, tgt_idx, float(dist[src_idx, tgt_idx])))
    branches.extend(shortcuts)

    recrafted_pairs = _branch_recraft_v2(branches, dist, weights, n_loci)
    return [
        (
            int(perm[u_p]),
            int(perm[v_p]),
            float(round(float(dist[u_p, v_p]))) + float(weights[u_p]),
        )
        for u_p, v_p in recrafted_pairs
    ]


def build_grapetree_v2_mst(
    nodes: list[MstNode],
    loci: list[str],
    *,
    include_missing: bool,
) -> list[dict[str, object]]:
    """GrapeTree v2 (MSTreeV2) MST over *nodes*.

    Computes GrapeTree-style directional asymmetric distances over canonically
    ordered unique profiles, ranks nodes by outgoing harmonic mean distance,
    contracts near-identical shortcuts before running an iterative rootless
    Edmonds arborescence, and applies component-scoped local branch recrafting.
    """
    n = len(nodes)
    if n <= 1:
        return []

    n_loci = len(loci)
    if n_loci == 0:
        zero_edges = [
            DirectedEdge(
                source=0,
                target=idx,
                weight=0,
                asymmetric_weight=0,
                combined_weight=0.0,
                source_label=nodes[0].label,
                target_label=nodes[idx].label,
                mismatch_loci=(),
                asymmetric_mismatch_loci=(),
            )
            for idx in range(1, n)
        ]
        zero_edges.sort(key=_edge_sort_key)
        return _to_payload(zero_edges)

    codes = _encode_v2_profiles(nodes, n_loci)
    group_sizes = [len(node.members) for node in nodes]
    solved = solve_grapetree_v2_from_codes(
        codes, group_sizes, include_missing=include_missing
    )

    mst_edges: list[DirectedEdge] = []
    for orig_src, orig_tgt, combined in solved:
        symmetric_weight, mismatch_loci = _profile_difference(
            nodes[orig_src].profile,
            nodes[orig_tgt].profile,
            loci,
            include_missing=include_missing,
        )
        asymmetric_weight, asymmetric_loci = _asymmetric_profile_difference(
            nodes[orig_src].profile,
            nodes[orig_tgt].profile,
            loci,
            include_missing=include_missing,
        )
        mst_edges.append(
            DirectedEdge(
                source=orig_src,
                target=orig_tgt,
                weight=symmetric_weight,
                asymmetric_weight=asymmetric_weight,
                combined_weight=combined,
                source_label=nodes[orig_src].label,
                target_label=nodes[orig_tgt].label,
                mismatch_loci=tuple(mismatch_loci),
                asymmetric_mismatch_loci=tuple(asymmetric_loci),
            )
        )

    mst_edges.sort(key=_edge_sort_key)
    return _to_payload(mst_edges)


def _normalized_symmetric_distance(
    nodes: list[MstNode],
    loci: list[str],
) -> list[list[float]]:
    """Pairwise normalized Hamming distance.

    Call strings are normalized and missing tokens masked **once per
    node** up front: the naive per-pair implementation normalized the
    same 600-token profile ~400 times each (≈10^8 string operations for a
    400-sample cgMLST table, 70s+ per build). Pairwise work is then a
    plain equality scan over prepared tuples.
    """
    n = len(nodes)
    n_total = len(loci)
    packed = pack_profiles(nodes, normalize=True)
    if packed is not None:
        # Lane-packed path: ~30x faster on cgMLST-sized tables (0.9M cells
        # dropped from ~10s to ~0.4s) with identical results.
        dist: list[list[float]] = [[0.0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                diffs, comparable = packed.counts(i, j)
                if comparable > 0:
                    distance = (diffs + 0.01) * n_total / (comparable + 0.01)
                else:
                    distance = float(n_total)
                dist[i][j] = distance
                dist[j][i] = distance
        return dist

    norms = [tuple(normalize_allele(v) for v in node.profile) for node in nodes]
    masks = [tuple(not is_missing(v) for v in node.profile) for node in nodes]
    dist = [[0.0] * n for _ in range(n)]
    for i in range(n):
        left_norm = norms[i]
        left_mask = masks[i]
        for j in range(i + 1, n):
            right_norm = norms[j]
            right_mask = masks[j]
            comparable = 0
            diffs = 0
            for k in range(n_total):
                if not left_mask[k] or not right_mask[k]:
                    continue
                comparable += 1
                if left_norm[k] != right_norm[k]:
                    diffs += 1
            if comparable > 0:
                distance = (diffs + 0.01) * n_total / (comparable + 0.01)
            else:
                distance = float(n_total)
            dist[i][j] = distance
            dist[j][i] = distance
    return dist


def _eburst_weights(
    dist: list[list[float]],
    group_sizes: list[int],
) -> list[float]:
    n = len(dist)
    if n <= 1:
        return [0.0] * n

    max_dist = max(int(dist[i][j]) for i in range(n) for j in range(i + 1, n))
    histograms: list[list[int]] = []
    for i in range(n):
        counts = [0] * (max_dist + 2)
        counts[0] = group_sizes[i]
        for j in range(n):
            if i == j:
                continue
            distance = int(dist[i][j])
            if distance <= max_dist:
                counts[distance + 1] += 1
        histograms.append(counts)

    def sort_key(idx: int) -> tuple[int, ...]:
        """Rank nodes by neighbor counts at small distances (eBURST tiers)."""
        return tuple([-histograms[idx][k] for k in range(1, max_dist + 2)]) + (
            -histograms[idx][0],
        )

    indices = list(range(n))
    indices.sort(key=sort_key)
    weights = [0.0] * n
    for rank, idx in enumerate(indices):
        weights[idx] = rank / n
    return weights


class _DSU:
    def __init__(self, n: int) -> None:
        self.parent = list(range(n))
        self.rank = [0] * n

    def find(self, x: int) -> int:
        """Return the set representative of *x* (path-halving)."""
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> bool:
        """Merge two sets; return False if already connected (cycle guard)."""
        root_a = self.find(a)
        root_b = self.find(b)
        if root_a == root_b:
            return False
        if self.rank[root_a] < self.rank[root_b]:
            root_a, root_b = root_b, root_a
        self.parent[root_b] = root_a
        if self.rank[root_a] == self.rank[root_b]:
            self.rank[root_a] += 1
        return True


def _kruskal_mst(
    nodes: list[MstNode],
    dist: list[list[float]],
    weights: list[float],
    loci: list[str],
    *,
    include_missing: bool,
) -> list[dict[str, object]]:
    n = len(nodes)
    if n <= 1:
        return []

    # Edge order: cost, truncated distance, the lower-indexed node's weight,
    # then labels and indices. The packed path's Prim (fast_mst._prim_mst_lex)
    # resolves ties by exactly this key, so both paths select the same edges.
    edge_list: list[tuple[float, int, float, int, int]] = []
    for i in range(n):
        for j in range(i + 1, n):
            cost = round(dist[i][j]) + (weights[i] + weights[j]) / 2.0
            edge_list.append((cost, int(dist[i][j]), weights[i], i, j))

    edge_list.sort(
        key=lambda edge: (
            edge[0],
            edge[1],
            edge[2],
            nodes[edge[3]].label.lower(),
            nodes[edge[4]].label.lower(),
            edge[3],
            edge[4],
        )
    )

    dsu = _DSU(n)
    mst_edges: list[dict[str, object]] = []
    for _cost, _raw_dist, _weight, i, j in edge_list:
        if not dsu.union(i, j):
            continue
        sym_weight, sym_loci = _profile_difference(
            nodes[i].profile,
            nodes[j].profile,
            loci,
            include_missing=include_missing,
        )
        asym_weight, asym_loci = _asymmetric_profile_difference(
            nodes[i].profile,
            nodes[j].profile,
            loci,
            include_missing=include_missing,
        )
        mst_edges.append(
            {
                "source": i,
                "target": j,
                "weight": sym_weight,
                "asymmetric_weight": asym_weight,
                "source_label": nodes[i].label,
                "target_label": nodes[j].label,
                "mismatch_count": sym_weight,
                "mismatch_loci": list(sym_loci),
                "asymmetric_mismatch_loci": list(asym_loci),
            }
        )
        if len(mst_edges) == n - 1:
            break

    return mst_edges


def build_grapetree_classic_mst(
    nodes: list[MstNode],
    loci: list[str],
    *,
    include_missing: bool,
) -> list[dict[str, object]]:
    """Classic GrapeTree MST: missingness-scaled distances plus Kruskal.

    eBURST-style ranks (distance histograms weighted by group size)
    break ties between equal-cost edges.
    """
    if len(nodes) <= 1:
        return []

    dist = _normalized_symmetric_distance(nodes, loci)
    group_sizes = [len(node.members) for node in nodes]
    weights = _eburst_weights(dist, group_sizes)
    return _kruskal_mst(
        nodes,
        dist,
        weights,
        loci,
        include_missing=include_missing,
    )
