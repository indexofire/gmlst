"""Unit tests for the GrapeTree parity metrics and tree parsing helpers."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parents[1]
_TREES_PATH = _ROOT / "scripts" / "analysis" / "grapetree_parity_trees.py"
_GEN_PATH = _ROOT / "scripts" / "analysis" / "gen_tree_profiles.py"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


trees = _load_module("grapetree_parity_trees", _TREES_PATH)
gen = _load_module("gen_tree_profiles", _GEN_PATH)


def test_newick_last_child_rep_and_duplicate_expansion() -> None:
    """Internal node's representative is its last child; duplicates collapse cleanly."""
    # Root represents B (B1, B2); children are A (dist 3) and C-group (dist 5)
    nwk = "(A:3,(C1:0,C2:0):5,(B1:0,B2:0):0);"
    root = trees.parse_newick(nwk)
    raw_edges = trees.newick_to_edges(root)

    # Expect B2--A (3), B2--C2 (5), plus intra-group C2--C1 (0), B2--B1 (0)
    assert ("B2", "A", 3.0) in raw_edges
    assert ("B2", "C2", 5.0) in raw_edges

    sample_to_group = {"A": 0, "B1": 1, "B2": 1, "C1": 2, "C2": 2}
    g_edges, info = trees.to_group_edges(raw_edges, sample_to_group, n_groups=3)
    assert info["valid_spanning_tree"] is True
    assert g_edges == [(0, 1, 3.0), (1, 2, 5.0)]


def test_profile_groups_collapse_identical_rows() -> None:
    matrix = np.array(
        [
            [1, 2, 3],
            [1, 2, 4],
            [1, 2, 3],
            [0, 2, 3],
        ],
        dtype=np.uint32,
    )
    groups = trees.profile_groups(matrix)
    assert groups == [0, 1, 0, 2]


def test_adjusted_rand_index_identical_and_known_case() -> None:
    assert trees.adjusted_rand_index([0, 0, 1, 1], [5, 5, 9, 9]) == pytest.approx(1.0)
    assert trees.partitions_equal([0, 0, 1, 1], [5, 5, 9, 9]) is True

    # Hand-computed 6-item ARI:
    # A = [0, 0, 0, 1, 1, 1] -> C(3,2)+C(3,2) = 6
    # B = [0, 0, 1, 1, 2, 2] -> C(2,2)*3 = 3
    # Contingency pairs >= 2: (0,0)->2 (C=1), (1,1)->1, (1,2)->2 (C=1) => sum_c = 2
    # Total pairs = C(6,2) = 15, expected = 6*3/15 = 1.2, max = 0.5*(6+3) = 4.5
    # ARI = (2 - 1.2) / (4.5 - 1.2) = 0.8 / 3.3 = 8/33
    ari = trees.adjusted_rand_index([0, 0, 0, 1, 1, 1], [0, 0, 1, 1, 2, 2])
    assert ari == pytest.approx(8.0 / 33.0)


def test_single_linkage_partition_at_threshold() -> None:
    edge_costs = {
        (0, 1): (1, 1),
        (1, 2): (3, 3),
        (2, 3): (10, 10),
    }
    p_t2 = trees.single_linkage_partition(4, edge_costs, threshold=2)
    assert trees.partitions_equal(p_t2, [0, 0, 1, 2]) is True

    p_t5 = trees.single_linkage_partition(4, edge_costs, threshold=5)
    assert trees.partitions_equal(p_t5, [0, 0, 0, 1]) is True


def test_oracle_prim_4x4_and_canonical_cost_with_missing() -> None:
    # 4 groups x 4 loci with missing (0)
    # G0 vs G1: 1 diff / 4 comp -> cost = round(1*4/4) = 1
    # G1 vs G2: 1 diff / 3 comp -> cost = round(1*4/3) = 1 (1.333 -> 1)
    # G2 vs G3: 2 diff / 2 comp -> cost = round(2*4/2) = 4
    # G0 vs G3: 2 diff / 3 comp -> cost = round(2*4/3) = 3 (2.667 -> 3)
    # Wait: check G1 vs G3: [1,1,1,2] vs [1,2,0,3] -> 2 diffs / 3 comp -> round(8/3)=3
    # Best MST edges: (0,1)=1, (1,2)=1, (0,3)=3 (or (1,3)=3) => total cost = 5
    mat = np.array(
        [
            [1, 1, 1, 1],
            [1, 1, 1, 2],
            [1, 1, 0, 2],
            [1, 2, 0, 3],
        ],
        dtype=np.uint32,
    )
    canon = trees.canonical_edge_costs([(0, 1, 1.0), (1, 2, 0.0), (0, 3, 2.0)], mat)
    assert canon["costs"] == [1, 0, 3]
    assert canon["raw_diffs"] == [1, 0, 2]
    assert canon["total_cost"] == 4
    assert canon["tool_weight_mismatches"] == 0

    oracle = trees.compute_oracle_mst(mat)
    # G1 vs G2 has 0 diffs over 3 comparable loci => cost 0,
    # G0 vs G1 has 1 diff / 4 => cost 1,
    # G0 vs G3 has 2 diffs / 3 => cost 3 => optimal MST cost = 4
    assert oracle["oracle_total_cost"] == 4
    assert oracle["oracle_total_raw"] == 3


def test_simulator_guarantees_no_all_missing_rows(tmp_path: Path) -> None:
    ids, mat, clades, links = gen.simulate_profiles(
        n_samples=20,
        n_loci=10,
        missing=0.8,
        mut_rate=2.0,
        hidden_frac=0.3,
        n_clades=2,
        clade_divergence=0.2,
        seed=7,
    )
    assert len(ids) == 20
    assert len(clades) == 20
    assert len(links) == 20
    assert np.all(np.sum(mat > 0, axis=1) >= 1)
    tsv = gen.write_dataset(
        output_dir=tmp_path,
        sample_ids=ids,
        matrix=mat,
        clades=clades,
        nearest_ancestor=links,
        params={"seed": 7},
    )
    loaded_names, loaded_mat = trees.load_profiles(tsv)
    assert loaded_names == ids
    assert np.array_equal(loaded_mat, mat)


def test_scaled_cost_round_vs_grapetree_and_oracle() -> None:
    """Verify .5 boundary shift under GrapeTree +0.01 smoothing and oracle run."""
    assert trees.scaled_cost(2, 800, 1000, "round") == 2
    assert trees.scaled_cost(2, 800, 1000, "grapetree") == 3
    assert trees.scaled_cost(0, 0, 1000, "grapetree") == 1000

    mat_missing = np.array(
        [
            [1, 1, 1, 1],
            [1, 1, 1, 2],
            [1, 1, 0, 2],
            [1, 2, 0, 3],
        ],
        dtype=np.uint32,
    )
    oracle_gt = trees.compute_oracle_mst(mat_missing, metric="grapetree")
    assert int(oracle_gt["oracle_total_cost"]) >= 0

    mat_full = np.array(
        [
            [1, 1, 1, 1],
            [1, 1, 1, 2],
            [1, 2, 2, 2],
        ],
        dtype=np.uint32,
    )
    oracle_full = trees.compute_oracle_mst(mat_full, metric="grapetree")
    assert int(oracle_full["oracle_total_cost"]) == 3
    assert oracle_full["oracle_metric"] == "grapetree"


def test_oracle_numba_matches_numpy_on_rounding_boundaries() -> None:
    """Numba and NumPy oracle paths produce identical costs on .5 and comp==0 cases."""
    rng = np.random.default_rng(42)
    # 210 x 1000 = 210,000 cells >= _ORACLE_NUMBA_MIN_CELLS so Numba path runs.
    n_groups = 210
    n_loci = 1000
    mat = rng.integers(1, 6, size=(n_groups, n_loci), dtype=np.uint32)
    # Inject ~15% random missingness across most rows.
    miss_mask = rng.random(size=(n_groups, n_loci)) < 0.15
    mat[miss_mask] = 0

    # Craft explicit .5 rounding boundary pair (raw=2, comp=800, L=1000 -> 2.5):
    # under "round" -> 2 (banker's rounding); under "grapetree" -> 3 (+0.01 shift).
    mat[0, :] = 1
    mat[0, 800:] = 0
    mat[1, :] = 1
    mat[1, :2] = 2
    mat[1, 800:] = 0

    # Craft explicit disjoint comp == 0 pair (rows 2 and 3 share zero present loci).
    mat[2, :] = 0
    mat[2, :450] = 3
    mat[3, :] = 0
    mat[3, 550:] = 4

    # Ensure no all-missing row.
    for idx in range(n_groups):
        if not np.any(mat[idx] > 0):
            mat[idx, 0] = 1

    for metric in ("round", "grapetree"):
        res_numba = trees.compute_oracle_mst(mat, metric=metric, use_numba=True)
        res_numpy = trees.compute_oracle_mst(mat, metric=metric, use_numba=False)
        assert res_numba["oracle_metric"] == metric
        assert res_numba["oracle_total_cost"] == res_numpy["oracle_total_cost"]
        assert res_numba["oracle_total_raw"] == res_numpy["oracle_total_raw"]

    # Also test no-missing matrix (different branch in kernel).
    mat_dense = rng.integers(1, 4, size=(n_groups, n_loci), dtype=np.uint32)
    for metric in ("round", "grapetree"):
        res_numba = trees.compute_oracle_mst(mat_dense, metric=metric, use_numba=True)
        res_numpy = trees.compute_oracle_mst(mat_dense, metric=metric, use_numba=False)
        assert res_numba["oracle_total_cost"] == res_numpy["oracle_total_cost"]
        assert res_numba["oracle_total_raw"] == res_numpy["oracle_total_raw"]
