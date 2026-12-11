"""Edmonds minimum spanning arborescence backend for MST building."""

from __future__ import annotations

import logging
import threading
from collections import deque
from enum import StrEnum
from typing import Any

import numpy as np

from gmlst.visual.mst_shared import (
    DirectedEdge,
    MstNode,
    _asymmetric_profile_difference,
    _profile_difference,
    is_missing,
)
from gmlst.visual.mst_shared import (
    collect_descendants as _collect_descendants,
)
from gmlst.visual.mst_shared import (
    edge_sort_key as _edge_sort_key,
)

_NUMBA_MIN_CELLS = 50_000
_NUMBA_BLOCK = 8


def _import_numba() -> Any:
    try:
        import numba  # noqa: PLC0415 - optional JIT backend loaded lazily
    except Exception:  # pragma: no cover - only when numba is unavailable
        return None
    return numba


_NUMBA: Any = _import_numba()
_logger = logging.getLogger(__name__)


class _KernelState(StrEnum):
    UNINITIALIZED = "uninitialized"
    READY = "ready"
    COMPILE_FAILED = "compile_failed"


_KERNEL_LOCK = threading.Lock()
_KERNEL_STATE: tuple[_KernelState, Any] = (_KernelState.UNINITIALIZED, None)
_ARB_KERNEL_STATE: tuple[_KernelState, Any] = (_KernelState.UNINITIALIZED, None)
_ARB_NUMBA_MIN_NODES = 64


def _compile_sym_asym_kernel(numba: Any) -> Any:
    @numba.njit(parallel=True, cache=False, boundscheck=False, nogil=True)
    def kernel(
        codes: np.ndarray,
        sym: np.ndarray,
        asym: np.ndarray,
        include_missing: bool,
        block: int,
    ) -> None:
        n, n_loci = codes.shape
        blocks = (n + block - 1) // block
        for block_idx in numba.prange(blocks):
            start = block_idx * block
            stop = min(start + block, n)
            for i in range(start, stop):
                row_i = codes[i]
                for j in range(i + 1, n):
                    row_j = codes[j]
                    d_both = 0
                    i_miss = 0
                    j_miss = 0
                    for k in range(n_loci):
                        a = row_i[k]
                        b = row_j[k]
                        if a != 0 and b != 0:
                            if a != b:
                                d_both += 1
                        elif a == 0 and b != 0:
                            i_miss += 1
                        elif a != 0 and b == 0:
                            j_miss += 1
                    if include_missing:
                        total = d_both + i_miss + j_miss
                        sym[i, j] = total
                        sym[j, i] = total
                        asym[i, j] = total
                        asym[j, i] = total
                    else:
                        sym[i, j] = d_both
                        sym[j, i] = d_both
                        asym[i, j] = d_both + i_miss
                        asym[j, i] = d_both + j_miss

    return kernel


def _get_sym_asym_kernel() -> Any:
    global _KERNEL_STATE
    if _NUMBA is None:
        return None
    with _KERNEL_LOCK:
        state, kernel = _KERNEL_STATE
        if state is _KernelState.READY:
            return kernel
        if state is _KernelState.COMPILE_FAILED:
            return None
        try:
            compiled = _compile_sym_asym_kernel(_NUMBA)
        except Exception:  # pragma: no cover - depends on numba build
            _KERNEL_STATE = (_KernelState.COMPILE_FAILED, None)
            _logger.warning(
                "numba edmonds distance kernel unavailable; using numpy fallback",
                exc_info=True,
            )
            return None
        _KERNEL_STATE = (_KernelState.READY, compiled)
        return compiled


def _compile_edmonds_contract_kernel(numba: Any) -> Any:
    @numba.njit(cache=False, boundscheck=False, nogil=True)
    def kernel(
        w: np.ndarray,
        orig_u: np.ndarray,
        orig_v: np.ndarray,
        root: int,
    ) -> tuple[
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        np.ndarray,
        int,
        int,
    ]:
        m = w.shape[0]
        act_list = np.arange(m, dtype=np.int32)
        new_act_list = np.empty(m, dtype=np.int32)
        act_len = m
        best_u = np.zeros(m, dtype=np.int32)
        comp_id = np.arange(m, dtype=np.int32)
        parent_comp = np.full(2 * m, -1, dtype=np.int32)
        visited = np.zeros(m, dtype=np.int8)
        path = np.empty(m, dtype=np.int32)
        cyc_nodes = np.empty(m, dtype=np.int32)
        cyc_mask = np.zeros(m, dtype=np.bool_)
        in_weights = np.empty(m, dtype=np.float64)

        hist_sid = np.empty(m, dtype=np.int32)
        hist_root_child = np.empty(m, dtype=np.int32)
        hist_offsets = np.zeros(m + 1, dtype=np.int32)
        hist_child_comps = np.empty(2 * m, dtype=np.int32)
        hist_eu = np.empty(2 * m, dtype=np.int32)
        hist_ev = np.empty(2 * m, dtype=np.int32)

        for v in range(m):
            b_u = 0
            b_val = w[0, v]
            for u in range(1, m):
                val = w[u, v]
                if val < b_val:
                    b_val = val
                    b_u = u
            best_u[v] = b_u

        cur_root = root
        n_hist = 0
        flat_pos = 0

        while True:
            for idx in range(act_len):
                visited[act_list[idx]] = 0
            visited[cur_root] = 2

            cyc_len = 0
            for idx in range(act_len):
                start = act_list[idx]
                if visited[start] != 0:
                    continue
                path_len = 0
                cur = start
                while visited[cur] == 0:
                    visited[cur] = 1
                    path[path_len] = cur
                    path_len += 1
                    cur = best_u[cur]
                if visited[cur] == 1:
                    pos = 0
                    while pos < path_len and path[pos] != cur:
                        pos += 1
                    cyc_len = path_len - pos
                    for j in range(cyc_len):
                        cyc_nodes[j] = path[pos + j]
                    break
                for p in range(path_len):
                    visited[path[p]] = 2

            if cyc_len == 0:
                break

            s_id = m + n_hist
            root_child = -1
            for c_idx in range(cyc_len):
                c = cyc_nodes[c_idx]
                cyc_mask[c] = True
                u_in = best_u[c]
                in_weights[c_idx] = w[u_in, c]
                ck = comp_id[c]
                if c == cur_root:
                    root_child = ck
                parent_comp[ck] = s_id
                hist_child_comps[flat_pos] = ck
                hist_eu[flat_pos] = orig_u[u_in, c]
                hist_ev[flat_pos] = orig_v[u_in, c]
                flat_pos += 1
            hist_sid[n_hist] = s_id
            hist_root_child[n_hist] = root_child
            n_hist += 1
            hist_offsets[n_hist] = flat_pos

            rep = cyc_nodes[0]
            new_act_len = 0
            for idx in range(act_len):
                node = act_list[idx]
                if (not cyc_mask[node]) or node == rep:
                    new_act_list[new_act_len] = node
                    new_act_len += 1

            c0 = cyc_nodes[0]
            rep_best_u = 0
            rep_best_val = np.inf
            for idx in range(new_act_len):
                o = new_act_list[idx]
                if o == rep:
                    continue
                best_in_val = w[o, c0] - in_weights[0]
                best_c = c0
                for c_idx in range(1, cyc_len):
                    c = cyc_nodes[c_idx]
                    val = w[o, c] - in_weights[c_idx]
                    if val < best_in_val:
                        best_in_val = val
                        best_c = c
                if root_child != -1:
                    w[o, rep] = np.inf
                else:
                    w[o, rep] = best_in_val
                    orig_u[o, rep] = orig_u[o, best_c]
                    orig_v[o, rep] = orig_v[o, best_c]
                    if best_in_val < rep_best_val:
                        rep_best_val = best_in_val
                        rep_best_u = o

                best_out_val = w[c0, o]
                best_sc = c0
                for c_idx in range(1, cyc_len):
                    c = cyc_nodes[c_idx]
                    val = w[c, o]
                    if val < best_out_val:
                        best_out_val = val
                        best_sc = c
                w[rep, o] = best_out_val
                orig_u[rep, o] = orig_u[best_sc, o]
                orig_v[rep, o] = orig_v[best_sc, o]

            w[rep, rep] = np.inf
            comp_id[rep] = s_id
            if root_child != -1:
                cur_root = rep
                best_u[rep] = 0
            else:
                best_u[rep] = rep_best_u

            for idx in range(new_act_len):
                o = new_act_list[idx]
                if o == rep:
                    continue
                if o == cur_root:
                    continue
                u_old = best_u[o]
                if cyc_mask[u_old]:
                    if rep <= u_old:
                        best_u[o] = rep
                    else:
                        m_val = w[rep, o]
                        chosen = rep
                        for j in range(new_act_len):
                            u = new_act_list[j]
                            if u <= u_old:
                                continue
                            if u >= rep:
                                break
                            if u != o and w[u, o] <= m_val:
                                chosen = u
                                break
                        best_u[o] = chosen

            for c_idx in range(cyc_len):
                cyc_mask[cyc_nodes[c_idx]] = False
            for idx in range(new_act_len):
                act_list[idx] = new_act_list[idx]
            act_len = new_act_len

        return (
            act_list[:act_len],
            best_u,
            comp_id,
            parent_comp,
            hist_sid,
            hist_root_child,
            hist_offsets,
            hist_child_comps,
            hist_eu,
            hist_ev,
            cur_root,
            n_hist,
        )

    return kernel


def _get_edmonds_contract_kernel() -> Any:
    global _ARB_KERNEL_STATE
    if _NUMBA is None:
        return None
    with _KERNEL_LOCK:
        state, kernel = _ARB_KERNEL_STATE
        if state is _KernelState.READY:
            return kernel
        if state is _KernelState.COMPILE_FAILED:
            return None
        try:
            compiled = _compile_edmonds_contract_kernel(_NUMBA)
        except Exception:  # pragma: no cover - depends on numba build
            _ARB_KERNEL_STATE = (_KernelState.COMPILE_FAILED, None)
            _logger.warning(
                "numba edmonds contraction kernel unavailable; using numpy fallback",
                exc_info=True,
            )
            return None
        _ARB_KERNEL_STATE = (_KernelState.READY, compiled)
        return compiled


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
    n, n_loci = int(codes.shape[0]), int(codes.shape[1])
    sym = np.zeros((n, n), dtype=np.int32)
    asym = np.zeros((n, n), dtype=np.int32)
    if n <= 1 or n_loci == 0:
        return sym, asym

    if n * n_loci >= _NUMBA_MIN_CELLS and _NUMBA is not None:
        kernel = _get_sym_asym_kernel()
        if kernel is not None:
            try:
                kernel(codes, sym, asym, include_missing, _NUMBA_BLOCK)
                return sym, asym
            except Exception:  # pragma: no cover - depends on numba build
                sym.fill(0)
                asym.fill(0)

    present = codes != 0
    for i in range(n - 1):
        ci = codes[i]
        pi = present[i]
        co = codes[i + 1 :]
        po = present[i + 1 :]
        both = pi[None, :] & po
        d_both = np.sum((ci[None, :] != co) & both, axis=1, dtype=np.int32)
        i_miss = np.sum((~pi[None, :]) & po, axis=1, dtype=np.int32)
        o_miss = np.sum(pi[None, :] & (~po), axis=1, dtype=np.int32)
        if include_missing:
            total = d_both + i_miss + o_miss
            sym[i, i + 1 :] = total
            sym[i + 1 :, i] = total
            asym[i, i + 1 :] = total
            asym[i + 1 :, i] = total
        else:
            sym[i, i + 1 :] = d_both
            sym[i + 1 :, i] = d_both
            asym[i, i + 1 :] = d_both + i_miss
            asym[i + 1 :, i] = d_both + o_miss
    return sym, asym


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


def solve_rootless_arborescence(cost: np.ndarray) -> list[tuple[int, int]]:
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

    if k >= _ARB_NUMBA_MIN_NODES and _NUMBA is not None:
        kernel = _get_edmonds_contract_kernel()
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
            result_fast: list[tuple[int, int]] = []
            for v in range(k):
                pair = entering[v]
                if (
                    pair is not None
                    and pair[0] != root
                    and np.isfinite(cost[pair[0], pair[1]])
                ):
                    result_fast.append(pair)
            return result_fast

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
            result: list[tuple[int, int]] = []
            for v in range(k):
                pair = entering[v]
                if (
                    pair is not None
                    and pair[0] != root
                    and np.isfinite(cost[pair[0], pair[1]])
                ):
                    result.append(pair)
            return result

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


def _solve_lex_arborescence(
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


def _recraft_score(
    source: int,
    target: int,
    target_res: int,
    desc_res: np.ndarray,
    resolved: np.ndarray,
    comb_mat: np.ndarray,
    asym_mat: np.ndarray,
    sym_mat: np.ndarray,
    labels_lower: list[str],
) -> tuple[int, int, int, int, int, int, str, int]:
    parent_res = int(resolved[source])
    res_gap = max(0, target_res - parent_res)
    sub_gap = int(np.maximum(0, desc_res - parent_res).sum())
    return (
        sub_gap,
        res_gap,
        int(comb_mat[source, target]),
        int(asym_mat[source, target]),
        -parent_res,
        int(sym_mat[source, target]),
        labels_lower[source],
        source,
    )


def _recraft_branching_matrix(
    labels: list[str],
    selected_pairs: list[tuple[int, int]],
    codes: np.ndarray,
    sym_mat: np.ndarray,
    asym_mat: np.ndarray,
    comb_mat: np.ndarray,
) -> dict[int, int]:
    """Subtree-resolution-aware branching recrafting backed by distance matrices."""
    n = len(labels)
    resolved = (codes != 0).sum(axis=1, dtype=np.int32)
    parent_of: dict[int, int] = {v: u for u, v in selected_pairs}
    children: dict[int, list[int]] = {}
    for u, v in selected_pairs:
        children.setdefault(u, []).append(v)

    pending: deque[int] = deque(range(n))
    in_pending: set[int] = set(range(n))
    all_idx = np.arange(n, dtype=np.int32)
    labels_lower = [label.lower() for label in labels]

    while pending:
        target = pending.popleft()
        in_pending.discard(target)
        cur_src = parent_of.get(target)
        if cur_src is None:
            continue

        descendants = _collect_descendants(children, target)
        desc_arr = np.fromiter(descendants, dtype=np.int32, count=len(descendants))
        cur_comb = int(comb_mat[cur_src, target])
        cur_asym = int(asym_mat[cur_src, target])
        cur_sym = int(sym_mat[cur_src, target])

        mask = (comb_mat[:, target] <= cur_comb + 1) & (asym_mat[:, target] <= cur_asym)
        if cur_sym == 0:
            mask &= comb_mat[:, target] <= cur_comb
        mask[target] = False
        mask[cur_src] = False
        mask[desc_arr] = False
        cand_srcs = all_idx[mask]
        if cand_srcs.size == 0:
            continue

        cur_sub_cost = (
            int(comb_mat[cur_src, desc_arr].sum()),
            int(asym_mat[cur_src, desc_arr].sum()),
        )
        valid_srcs: list[int] = []
        for s_np in cand_srcs:
            s = int(s_np)
            sub_cost = (
                int(comb_mat[s, desc_arr].sum()),
                int(asym_mat[s, desc_arr].sum()),
            )
            if sub_cost <= cur_sub_cost:
                valid_srcs.append(s)
        if not valid_srcs:
            continue

        target_res = int(resolved[target])
        desc_res = resolved[desc_arr]

        best_src = min(
            [cur_src, *valid_srcs],
            key=lambda source: _recraft_score(
                source,
                target,
                target_res,
                desc_res,
                resolved,
                comb_mat,
                asym_mat,
                sym_mat,
                labels_lower,
            ),
        )
        if best_src == cur_src:
            continue

        old_parent = cur_src
        parent_of[target] = best_src
        children[old_parent].remove(target)
        children.setdefault(best_src, []).append(target)

        affected = set(descendants)
        affected.update((target, old_parent, best_src))
        affected.update(children.get(old_parent, []))
        affected.update(children.get(best_src, []))
        for anc_start in (old_parent, best_src):
            cur_anc = anc_start
            seen_anc: set[int] = set()
            while cur_anc in parent_of:
                cur_anc = parent_of[cur_anc]
                if cur_anc in seen_anc:
                    break
                seen_anc.add(cur_anc)
                affected.add(cur_anc)

        for node_id in sorted(affected):
            if node_id not in in_pending:
                pending.append(node_id)
                in_pending.add(node_id)

    return parent_of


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
