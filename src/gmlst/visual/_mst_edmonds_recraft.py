"""Subtree-resolution-aware branching recrafting for the Edmonds MST backend."""

from __future__ import annotations

from collections import deque

import numpy as np

from gmlst.visual.mst_shared import collect_descendants as _collect_descendants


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


def recraft_branching_matrix(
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
