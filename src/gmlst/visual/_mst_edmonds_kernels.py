"""Numba JIT kernels and NumPy fallbacks for the Edmonds MST backend."""

from __future__ import annotations

import logging
import threading
from enum import StrEnum
from typing import Any

import numpy as np

_NUMBA_MIN_CELLS = 50_000
_NUMBA_BLOCK = 8
_ARB_NUMBA_MIN_NODES = 64

_logger = logging.getLogger(__name__)


def _import_numba() -> Any:
    try:
        import numba  # noqa: PLC0415 - optional JIT backend loaded lazily
    except Exception:  # pragma: no cover - only when numba is unavailable
        return None
    return numba


class _KernelState(StrEnum):
    UNINITIALIZED = "uninitialized"
    READY = "ready"
    COMPILE_FAILED = "compile_failed"


_KERNEL_LOCK = threading.Lock()
_KERNEL_STATE: tuple[_KernelState, Any] = (_KernelState.UNINITIALIZED, None)
_ARB_KERNEL_STATE: tuple[_KernelState, Any] = (_KernelState.UNINITIALIZED, None)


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


def get_sym_asym_kernel(numba_mod: Any) -> Any:
    """Return the lazily compiled Numba pairwise distance kernel, or ``None``."""
    global _KERNEL_STATE
    if numba_mod is None:
        return None
    with _KERNEL_LOCK:
        state, kernel = _KERNEL_STATE
        if state is _KernelState.READY:
            return kernel
        if state is _KernelState.COMPILE_FAILED:
            return None
        try:
            compiled = _compile_sym_asym_kernel(numba_mod)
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


def get_edmonds_contract_kernel(numba_mod: Any) -> Any:
    """Return the lazily compiled Numba contraction kernel, or ``None``."""
    global _ARB_KERNEL_STATE
    if numba_mod is None:
        return None
    with _KERNEL_LOCK:
        state, kernel = _ARB_KERNEL_STATE
        if state is _KernelState.READY:
            return kernel
        if state is _KernelState.COMPILE_FAILED:
            return None
        try:
            compiled = _compile_edmonds_contract_kernel(numba_mod)
        except Exception:  # pragma: no cover - depends on numba build
            _ARB_KERNEL_STATE = (_KernelState.COMPILE_FAILED, None)
            _logger.warning(
                "numba edmonds contraction kernel unavailable; using numpy fallback",
                exc_info=True,
            )
            return None
        _ARB_KERNEL_STATE = (_KernelState.READY, compiled)
        return compiled


def compute_sym_asym_matrices(
    codes: np.ndarray,
    *,
    include_missing: bool,
    numba_mod: Any,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute pairwise symmetric and directed asymmetric distance matrices."""
    n, n_loci = int(codes.shape[0]), int(codes.shape[1])
    sym = np.zeros((n, n), dtype=np.int32)
    asym = np.zeros((n, n), dtype=np.int32)
    if n <= 1 or n_loci == 0:
        return sym, asym

    if n * n_loci >= _NUMBA_MIN_CELLS and numba_mod is not None:
        kernel = get_sym_asym_kernel(numba_mod)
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
