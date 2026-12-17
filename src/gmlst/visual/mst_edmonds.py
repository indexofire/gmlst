"""Edmonds minimum spanning arborescence backend for MST building."""

from __future__ import annotations

from typing import Any

import numpy as np

from gmlst.visual._mst_edmonds_kernels import (
    _ARB_NUMBA_MIN_NODES as _ARB_NUMBA_MIN_NODES,
)
from gmlst.visual._mst_edmonds_kernels import (
    _NUMBA_BLOCK as _NUMBA_BLOCK,
)
from gmlst.visual._mst_edmonds_kernels import (
    _NUMBA_MIN_CELLS as _NUMBA_MIN_CELLS,
)
from gmlst.visual._mst_edmonds_kernels import (
    _compile_edmonds_contract_kernel as _compile_edmonds_contract_kernel,
)
from gmlst.visual._mst_edmonds_kernels import (
    _compile_sym_asym_kernel as _compile_sym_asym_kernel,
)
from gmlst.visual._mst_edmonds_kernels import (
    _import_numba,
    compute_sym_asym_matrices,
    get_edmonds_contract_kernel,
    get_sym_asym_kernel,
)
from gmlst.visual._mst_edmonds_kernels import (
    _KernelState as _KernelState,
)
from gmlst.visual._mst_edmonds_recraft import (
    _recraft_score as _recraft_score,
)
from gmlst.visual._mst_edmonds_recraft import (
    recraft_branching_matrix as _recraft_branching_matrix,
)
from gmlst.visual._mst_edmonds_solver import (
    _find_cycle_iterative as _find_cycle_iterative,
)
from gmlst.visual._mst_edmonds_solver import (
    _unwind_contractions as _unwind_contractions,
)
from gmlst.visual._mst_edmonds_solver import (
    solve_lex_arborescence as _solve_lex_arborescence,
)
from gmlst.visual._mst_edmonds_solver import (
    solve_rootless_arborescence_impl,
)
from gmlst.visual.mst_shared import (
    DirectedEdge,
    MstNode,
    _asymmetric_profile_difference,
    _profile_difference,
    is_missing,
)
from gmlst.visual.mst_shared import (
    edge_sort_key as _edge_sort_key,
)

__all__ = [
    "build_edmonds_mst",
    "build_edmonds_mst_rootless",
    "solve_edmonds_from_codes",
    "solve_rootless_arborescence",
]

_NUMBA: Any = _import_numba()


def _get_sym_asym_kernel() -> Any:
    return get_sym_asym_kernel(_NUMBA)


def _get_edmonds_contract_kernel() -> Any:
    return get_edmonds_contract_kernel(_NUMBA)


def _encode_raw_profiles(nodes: list[MstNode], n_loci: int) -> np.ndarray:
    """Encode raw node profiles as int32 codes (0 = missing, 1..K per locus)."""
    n = len(nodes)
    codes = np.zeros((n, n_loci), dtype=np.int32)
    if n == 0 or n_loci == 0:
        return codes

    token_maps: list[dict[str, int]] = [{} for _ in range(n_loci)]
    for i, node in enumerate(nodes):
        profile = node.profile
        for j in range(n_loci):
            val = profile[j]
            if is_missing(val):
                continue
            mapping = token_maps[j]
            code = mapping.get(val)
            if code is None:
                code = len(mapping) + 1
                mapping[val] = code
            codes[i, j] = code
    return codes


def _compute_sym_asym_matrices(
    codes: np.ndarray,
    *,
    include_missing: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute pairwise symmetric and directed asymmetric distance matrices."""
    return compute_sym_asym_matrices(
        codes, include_missing=include_missing, numba_mod=_NUMBA
    )


def solve_rootless_arborescence(cost: np.ndarray) -> list[tuple[int, int]]:
    """Iterative dense Chu-Liu/Edmonds rootless minimum spanning arborescence.

    Given a dense ``(k, k)`` ``float64`` directed cost matrix (``np.inf`` for
    forbidden edges), attaches a synthetic super-root with finite large weight
    ``big_m`` so that optimal root selection preserves cycle-break savings
    without recursion or ``inf - w`` arithmetic loss.
    """
    return solve_rootless_arborescence_impl(cost, numba_mod=_NUMBA)


def solve_edmonds_from_codes(
    codes: np.ndarray,
    labels: list[str],
    *,
    include_missing: bool,
) -> list[tuple[int, int, int]]:
    """Run Edmonds MST + subtree recrafting directly on an ``int32`` code matrix.

    Returns ``[(source, target, combined_weight), ...]`` over indices ``0..n-1``.
    """
    n = int(codes.shape[0])
    if n <= 1:
        return []
    n_loci = int(codes.shape[1]) if codes.ndim == 2 else 0

    sym_mat, asym_mat = _compute_sym_asym_matrices(
        codes, include_missing=include_missing
    )
    max_symmetric = max(1, n_loci)
    comb_mat = asym_mat.astype(np.int64) * (max_symmetric + 1) + sym_mat.astype(
        np.int64
    )

    order = sorted(range(n), key=lambda idx: (labels[idx].lower(), idx))
    label_rank = np.empty(n + 1, dtype=np.int64)
    for rank, idx in enumerate(order):
        label_rank[idx] = rank
    label_rank[n] = n

    inf_val = int(np.iinfo(np.int64).max // 4)
    max_comb = int(comb_mat.max()) if comb_mat.size > 0 else 0
    big_m = n * (max_comb + 1) + 1
    w_hi = np.full((n + 1, n + 1), inf_val, dtype=np.int64)
    w_lo = np.zeros((n + 1, n + 1), dtype=np.int64)
    w_hi[:n, :n] = comb_mat
    w_lo[:n, :n] = asym_mat.astype(np.int64) * (n + 1)
    w_hi[n, :n] = big_m
    w_lo[n, :n] = label_rank[:n]

    raw_pairs = _solve_lex_arborescence(w_hi, w_lo, label_rank, root=n)
    selected_pairs = [(u, v) for u, v in raw_pairs if u != n and v != n]
    if len(selected_pairs) != n - 1:
        raise RuntimeError("Edmonds algorithm produced no valid arborescence")

    parent_of = _recraft_branching_matrix(
        labels,
        selected_pairs,
        codes,
        sym_mat,
        asym_mat,
        comb_mat,
    )
    return [
        (source, target, int(comb_mat[source, target]))
        for target, source in parent_of.items()
    ]


def build_edmonds_mst(
    nodes: list[MstNode],
    loci: list[str],
    *,
    include_missing: bool,
) -> list[dict[str, object]]:
    """Build a directed MST over *nodes* using Edmonds' arborescence algorithm.

    Finds the globally optimal rooted branching (minimizing combined then
    asymmetric weight with deterministic root tie-breaking) in a single
    iterative dense Chu-Liu/Edmonds pass, then applies a matrix-backed
    recrafting pass toward higher-resolution profiles.
    """
    n = len(nodes)
    if n <= 1:
        return []

    n_loci = len(loci)
    codes = _encode_raw_profiles(nodes, n_loci)
    labels = [node.label for node in nodes]
    solved_edges = solve_edmonds_from_codes(
        codes, labels, include_missing=include_missing
    )

    final_edges: list[DirectedEdge] = []
    for source, target, combined_weight in solved_edges:
        symmetric_weight, mismatch_loci = _profile_difference(
            nodes[source].profile,
            nodes[target].profile,
            loci,
            include_missing=include_missing,
        )
        asymmetric_weight, asymmetric_loci = _asymmetric_profile_difference(
            nodes[source].profile,
            nodes[target].profile,
            loci,
            include_missing=include_missing,
        )
        final_edges.append(
            DirectedEdge(
                source=source,
                target=target,
                weight=symmetric_weight,
                asymmetric_weight=asymmetric_weight,
                combined_weight=combined_weight,
                source_label=nodes[source].label,
                target_label=nodes[target].label,
                mismatch_loci=tuple(mismatch_loci),
                asymmetric_mismatch_loci=tuple(asymmetric_loci),
            )
        )
    final_edges.sort(key=_edge_sort_key)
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
        for edge in final_edges
    ]


def build_edmonds_mst_rootless(
    nodes: list[MstNode],
    edges: list[DirectedEdge],
) -> list[DirectedEdge]:
    """Find minimum spanning arborescence without a pre-specified root.

    Deduplicates parallel edges deterministically, solves with the iterative
    dense rootless Chu-Liu/Edmonds solver using a finite synthetic super-root
    weight, and maps selected arcs back to their original ``DirectedEdge``.
    """
    n = len(nodes)
    if n <= 1:
        return []

    best_edge: dict[tuple[int, int], DirectedEdge] = {}
    for edge in edges:
        if (
            edge.source == edge.target
            or not (0 <= edge.source < n)
            or not (0 <= edge.target < n)
        ):
            continue
        key = (edge.source, edge.target)
        previous = best_edge.get(key)
        if previous is None or _edge_sort_key(edge) < _edge_sort_key(previous):
            best_edge[key] = edge

    cost = np.full((n, n), np.inf, dtype=np.float64)
    for (source, target), edge in best_edge.items():
        cost[source, target] = float(edge.combined_weight)

    selected_pairs = solve_rootless_arborescence(cost)
    return [best_edge[pair] for pair in selected_pairs if pair in best_edge]
