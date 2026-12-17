"""Iterative dense Chu-Liu/Edmonds directed arborescence solvers."""

from __future__ import annotations

from typing import Any

import numpy as np

from gmlst.visual._mst_edmonds_kernels import (
    _ARB_NUMBA_MIN_NODES,
    get_edmonds_contract_kernel,
)


def _find_cycle_iterative(
    act_idx: np.ndarray,
    best_u: np.ndarray,
    cur_root: int,
    m: int,
) -> list[int] | None:
    """Detect a directed cycle in *best_u* among active nodes without recursion."""
    visited = np.zeros(m, dtype=np.int8)  # 0=unseen, 1=in_path, 2=done
    visited[cur_root] = 2
    for start_np in act_idx:
        start = int(start_np)
        if visited[start] != 0:
            continue
        path: list[int] = []
        cur = start
        while visited[cur] == 0:
            visited[cur] = 1
            path.append(cur)
            cur = int(best_u[cur])
        if visited[cur] == 1:
            return path[path.index(cur) :]
        for node in path:
            visited[node] = 2
    return None


def _unwind_contractions(
    act_idx: np.ndarray,
    best_u: np.ndarray,
    orig_u: np.ndarray,
    orig_v: np.ndarray,
    comp_id: list[int],
    parent_comp: list[int],
    history: list[tuple[int, list[int], list[tuple[int, int]], int]],
    cur_root: int,
    m: int,
) -> list[tuple[int, int] | None]:
    """Expand contracted supernodes iteratively to recover original edges."""
    entering: list[tuple[int, int] | None] = [None] * (2 * m)
    for v_np in act_idx:
        v = int(v_np)
        if v == cur_root:
            continue
        u = int(best_u[v])
        entering[comp_id[v]] = (int(orig_u[u, v]), int(orig_v[u, v]))

    for s_id, child_comps, cyc_edges, root_child in reversed(history):
        if root_child != -1:
            skip_child = root_child
        else:
            parent_edge = entering[s_id]
            if parent_edge is None:
                raise RuntimeError("Missing entering edge for contracted supernode")
            eu, ev = parent_edge
            cur_c = ev
            while parent_comp[cur_c] != s_id:
                cur_c = parent_comp[cur_c]
            skip_child = cur_c
            entering[skip_child] = (eu, ev)
        for ck, ce in zip(child_comps, cyc_edges, strict=True):
            if ck != skip_child:
                entering[ck] = ce
    return entering


def _extract_finite_arcs(
    entering: list[tuple[int, int] | None],
    cost: np.ndarray,
    k: int,
    root: int,
) -> list[tuple[int, int]]:
    """Collect valid non-root arcs with finite original cost."""
    result: list[tuple[int, int]] = []
    for v in range(k):
        pair = entering[v]
        if pair is not None and pair[0] != root and np.isfinite(cost[pair[0], pair[1]]):
            result.append(pair)
    return result


def solve_rootless_arborescence_impl(
    cost: np.ndarray,
    *,
    numba_mod: Any,
) -> list[tuple[int, int]]:
    """Iterative dense Chu-Liu/Edmonds rootless minimum spanning arborescence.

    Given a dense ``(k, k)`` ``float64`` directed cost matrix (``np.inf`` for
    forbidden edges), attaches a synthetic super-root with finite large weight
    ``big_m`` so that optimal root selection preserves cycle-break savings
    without recursion or ``inf - w`` arithmetic loss.
    """
    k = int(cost.shape[0])
    if k <= 1:
        return []

    m = k + 1
    root = k
    finite_mask = np.isfinite(cost)
    finite_max = float(np.max(cost[finite_mask])) if np.any(finite_mask) else 0.0
    big_m = float(k) * (max(finite_max, 0.0) + 1.0) + 100.0

    w = np.full((m, m), np.inf, dtype=np.float64)
    w[:k, :k] = cost
    np.fill_diagonal(w, np.inf)
    w[:, root] = np.inf
    w[root, :k] = big_m

    orig_u = np.broadcast_to(np.arange(m, dtype=np.int32)[:, None], (m, m)).copy()
    orig_v = np.broadcast_to(np.arange(m, dtype=np.int32)[None, :], (m, m)).copy()

    if k >= _ARB_NUMBA_MIN_NODES and numba_mod is not None:
        kernel = get_edmonds_contract_kernel(numba_mod)
        if kernel is not None:
            (
                act_idx,
                best_u,
                comp_id_arr,
                parent_comp_arr,
                hist_sid,
                hist_root_child,
                hist_offsets,
                hist_child_comps,
                hist_eu,
                hist_ev,
                cur_root,
                n_hist,
            ) = kernel(w, orig_u, orig_v, root)
            history_fast: list[tuple[int, list[int], list[tuple[int, int]], int]] = []
            for h_idx in range(int(n_hist)):
                start = int(hist_offsets[h_idx])
                stop = int(hist_offsets[h_idx + 1])
                child_comps_h = [int(hist_child_comps[p]) for p in range(start, stop)]
                cyc_edges_h = [
                    (int(hist_eu[p]), int(hist_ev[p])) for p in range(start, stop)
                ]
                history_fast.append(
                    (
                        int(hist_sid[h_idx]),
                        child_comps_h,
                        cyc_edges_h,
                        int(hist_root_child[h_idx]),
                    )
                )
            entering = _unwind_contractions(
                act_idx,
                best_u,
                orig_u,
                orig_v,
                [int(v) for v in comp_id_arr],
                [int(v) for v in parent_comp_arr],
                history_fast,
                int(cur_root),
                m,
            )
            return _extract_finite_arcs(entering, cost, k, root)

    active = np.ones(m, dtype=bool)
    comp_id = list(range(m))
    parent_comp = [-1] * (2 * m)
    history: list[tuple[int, list[int], list[tuple[int, int]], int]] = []
    cur_root = root
    best_u = np.argmin(w, axis=0)

    while True:
        act_idx = np.flatnonzero(active)
        cycle = _find_cycle_iterative(act_idx, best_u, cur_root, m)
        if cycle is None:
            entering = _unwind_contractions(
                act_idx,
                best_u,
                orig_u,
                orig_v,
                comp_id,
                parent_comp,
                history,
                cur_root,
                m,
            )
            return _extract_finite_arcs(entering, cost, k, root)

        cyc_arr = np.asarray(cycle, dtype=np.int32)
        in_u = best_u[cyc_arr]
        in_weights = w[in_u, cyc_arr]
        child_comps = [comp_id[c] for c in cycle]
        cyc_edges = [
            (int(orig_u[int(in_u[idx]), c]), int(orig_v[int(in_u[idx]), c]))
            for idx, c in enumerate(cycle)
        ]
        s_id = m + len(history)
        for ck in child_comps:
            parent_comp[ck] = s_id
        root_child = comp_id[cur_root] if cur_root in cycle else -1
        history.append((s_id, child_comps, cyc_edges, root_child))

        rep = int(cycle[0])
        cyc_mask = np.zeros(m, dtype=bool)
        cyc_mask[cyc_arr] = True
        outside = np.flatnonzero(active & (~cyc_mask))

        if outside.size > 0:
            row_idx = np.arange(outside.size)
            adj_in = w[np.ix_(outside, cyc_arr)] - in_weights[None, :]
            best_j = np.argmin(adj_in, axis=1)
            chosen_c = cyc_arr[best_j]
            w[outside, rep] = adj_in[row_idx, best_j]
            orig_u[outside, rep] = orig_u[outside, chosen_c]
            orig_v[outside, rep] = orig_v[outside, chosen_c]

            out_sub = w[np.ix_(cyc_arr, outside)]
            best_i = np.argmin(out_sub, axis=0)
            chosen_sc = cyc_arr[best_i]
            w[rep, outside] = out_sub[best_i, row_idx]
            orig_u[rep, outside] = orig_u[chosen_sc, outside]
            orig_v[rep, outside] = orig_v[chosen_sc, outside]

        dead = cyc_arr[1:]
        active[dead] = False
        w[dead, :] = np.inf
        w[:, dead] = np.inf
        w[rep, rep] = np.inf
        comp_id[rep] = s_id
        if root_child != -1:
            cur_root = rep
            w[:, cur_root] = np.inf

        best_u[rep] = int(np.argmin(w[:, rep]))
        dirty = outside[cyc_mask[best_u[outside]]]
        if dirty.size > 0:
            best_u[dirty] = np.argmin(w[:, dirty], axis=0)


def solve_lex_arborescence(
    w_hi_in: np.ndarray,
    w_lo_in: np.ndarray,
    tie_rank: np.ndarray,
    root: int,
) -> list[tuple[int, int]]:
    """Iterative exact 2-part int64 lexicographic Chu-Liu/Edmonds solver."""
    m = int(w_hi_in.shape[0])
    inf_val = int(np.iinfo(np.int64).max // 4)
    inf_half = inf_val // 2

    w_hi = w_hi_in.copy()
    w_lo = w_lo_in.copy()
    np.fill_diagonal(w_hi, inf_val)
    w_hi[:, root] = inf_val

    orig_u = np.broadcast_to(np.arange(m, dtype=np.int32)[:, None], (m, m)).copy()
    orig_v = np.broadcast_to(np.arange(m, dtype=np.int32)[None, :], (m, m)).copy()
    tie_uv = (
        tie_rank[:, None].astype(np.int64) * m + tie_rank[None, :].astype(np.int64)
    ).copy()

    active = np.ones(m, dtype=bool)
    comp_id = list(range(m))
    parent_comp = [-1] * (2 * m)
    history: list[tuple[int, list[int], list[tuple[int, int]], int]] = []
    cur_root = root

    def _best_col_arg(col_idx: np.ndarray) -> np.ndarray:
        sub_hi = w_hi[:, col_idx]
        min_hi = np.min(sub_hi, axis=0)
        m_hi = sub_hi == min_hi[None, :]
        sub_lo = np.where(m_hi, w_lo[:, col_idx], inf_val)
        min_lo = np.min(sub_lo, axis=0)
        m_lo = m_hi & (w_lo[:, col_idx] == min_lo[None, :])
        return np.argmin(np.where(m_lo, tie_uv[:, col_idx], inf_val), axis=0)

    best_u = _best_col_arg(np.arange(m, dtype=np.intp))

    while True:
        act_idx = np.flatnonzero(active)
        cycle = _find_cycle_iterative(act_idx, best_u, cur_root, m)
        if cycle is None:
            entering = _unwind_contractions(
                act_idx,
                best_u,
                orig_u,
                orig_v,
                comp_id,
                parent_comp,
                history,
                cur_root,
                m,
            )
            result: list[tuple[int, int]] = []
            for v in range(m):
                if v == root:
                    continue
                pair = entering[v]
                if pair is not None:
                    result.append(pair)
            return result

        cyc_arr = np.asarray(cycle, dtype=np.int32)
        in_u = best_u[cyc_arr]
        in_hi = w_hi[in_u, cyc_arr]
        in_lo = w_lo[in_u, cyc_arr]
        child_comps = [comp_id[c] for c in cycle]
        cyc_edges = [
            (int(orig_u[int(in_u[idx]), c]), int(orig_v[int(in_u[idx]), c]))
            for idx, c in enumerate(cycle)
        ]
        s_id = m + len(history)
        for ck in child_comps:
            parent_comp[ck] = s_id
        root_child = comp_id[cur_root] if cur_root in cycle else -1
        history.append((s_id, child_comps, cyc_edges, root_child))

        rep = int(cycle[0])
        cyc_mask = np.zeros(m, dtype=bool)
        cyc_mask[cyc_arr] = True
        outside = np.flatnonzero(active & (~cyc_mask))

        if outside.size > 0:
            row_idx = np.arange(outside.size)
            in_hi_sub = w_hi[np.ix_(outside, cyc_arr)]
            in_lo_sub = w_lo[np.ix_(outside, cyc_arr)]
            adj_hi = np.where(
                in_hi_sub >= inf_half, inf_val, in_hi_sub - in_hi[None, :]
            )
            adj_lo = np.where(
                in_hi_sub >= inf_half, inf_val, in_lo_sub - in_lo[None, :]
            )
            adj_t = tie_uv[np.ix_(outside, cyc_arr)]
            min_hi = np.min(adj_hi, axis=1)
            m_hi = adj_hi == min_hi[:, None]
            min_lo = np.min(np.where(m_hi, adj_lo, inf_val), axis=1)
            m_lo = m_hi & (adj_lo == min_lo[:, None])
            best_j = np.argmin(np.where(m_lo, adj_t, inf_val), axis=1)
            chosen_c = cyc_arr[best_j]
            w_hi[outside, rep] = adj_hi[row_idx, best_j]
            w_lo[outside, rep] = adj_lo[row_idx, best_j]
            tie_uv[outside, rep] = adj_t[row_idx, best_j]
            orig_u[outside, rep] = orig_u[outside, chosen_c]
            orig_v[outside, rep] = orig_v[outside, chosen_c]

            out_hi = w_hi[np.ix_(cyc_arr, outside)]
            out_lo = w_lo[np.ix_(cyc_arr, outside)]
            out_t = tie_uv[np.ix_(cyc_arr, outside)]
            min_ohi = np.min(out_hi, axis=0)
            mo_hi = out_hi == min_ohi[None, :]
            min_olo = np.min(np.where(mo_hi, out_lo, inf_val), axis=0)
            mo_lo = mo_hi & (out_lo == min_olo[None, :])
            best_i = np.argmin(np.where(mo_lo, out_t, inf_val), axis=0)
            chosen_sc = cyc_arr[best_i]
            w_hi[rep, outside] = out_hi[best_i, row_idx]
            w_lo[rep, outside] = out_lo[best_i, row_idx]
            tie_uv[rep, outside] = out_t[best_i, row_idx]
            orig_u[rep, outside] = orig_u[chosen_sc, outside]
            orig_v[rep, outside] = orig_v[chosen_sc, outside]

        dead = cyc_arr[1:]
        active[dead] = False
        w_hi[dead, :] = inf_val
        w_hi[:, dead] = inf_val
        w_hi[rep, rep] = inf_val
        comp_id[rep] = s_id
        if root_child != -1:
            cur_root = rep
            w_hi[:, cur_root] = inf_val

        dirty = np.concatenate(
            (np.array([rep], dtype=np.intp), outside[cyc_mask[best_u[outside]]])
        )
        best_u[dirty] = _best_col_arg(dirty)
