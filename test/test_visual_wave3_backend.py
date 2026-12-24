"""Wave 3 W3-A tests: streaming pair_detail, @njit Prim MST, and visual API cache."""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from gmlst.visual import api_routes, fast_mst
from gmlst.visual._api_helpers import _VisualApiCache, clear_visual_api_caches
from gmlst.visual.app import create_visual_app
from gmlst.visual.mst_shared import (
    _aggregate_profiles,
    _extract_tsv_sample_labels,
    _parse_metadata_text,
    _parse_rows,
)
from gmlst.visual.pair_detail import (
    _resolve_pair_nodes_streaming,
    build_pair_detail_from_tsv,
)


def _reference_resolve(
    tsv_text: str,
    *,
    left_label: str,
    right_label: str,
    multicopy_as_missing: bool = False,
    aggregate_profiles: bool = True,
    metadata_text: str | None = None,
) -> tuple[Any, Any, list[str]]:
    sample_labels = (
        _extract_tsv_sample_labels(tsv_text)
        if metadata_text and metadata_text.strip()
        else None
    )
    meta_by_sample, extra_fields = _parse_metadata_text(
        metadata_text, sample_labels=sample_labels
    )
    nodes, loci, _ = _parse_rows(
        tsv_text,
        metadata_by_sample=meta_by_sample,
        extra_metadata_fields=extra_fields,
        multicopy_as_missing=multicopy_as_missing,
    )
    if aggregate_profiles:
        nodes, _ = _aggregate_profiles(nodes)

    def _find(req: str) -> Any:
        t = req.strip()
        for n in nodes:
            if n.label == t:
                return n
        for n in nodes:
            if t in n.members:
                return n
        base = t.split(" (+")[0]
        for n in nodes:
            if n.label == base or base in n.members:
                return n
        raise AssertionError(f"Missing {req}")

    return _find(left_label), _find(right_label), loci


@pytest.mark.parametrize("aggregate_profiles", [True, False])
@pytest.mark.parametrize("multicopy_as_missing", [False, True])
def test_pair_detail_streaming_exact_parity_with_reference_parser(
    aggregate_profiles: bool,
    multicopy_as_missing: bool,
) -> None:
    tsv = "\n".join(
        [
            "FILE\tST\tClade\tL1\tL2\tL3\tL4",
            "iso_a\t11\tAlpha\t1\t~2\t1,2\t-",
            "iso_a2\t11\tBeta\t1\t2\t1,2\tLNF",
            "iso_a3\t11\tAlpha\t1\t2?\t1,2\t0",
            "iso_b\t19\tGamma\t1\t3*\t4\t5",
            "iso_c\t20\tDelta\t9\t8\t7\t6",
        ]
    )
    meta = "ID\tCountry\niso_a\tCN\niso_a2\tJP\niso_b\tUS\n"

    # Query non-first sibling iso_a2 against iso_b
    s_left, s_right, s_loci, raw_l, raw_r = _resolve_pair_nodes_streaming(
        tsv,
        left_label="iso_a2",
        right_label="iso_b",
        multicopy_as_missing=multicopy_as_missing,
        aggregate_profiles=aggregate_profiles,
        metadata_text=meta,
    )
    ref_left, ref_right, ref_loci = _reference_resolve(
        tsv,
        left_label="iso_a2",
        right_label="iso_b",
        multicopy_as_missing=multicopy_as_missing,
        aggregate_profiles=aggregate_profiles,
        metadata_text=meta,
    )

    assert s_loci == ref_loci == ["L1", "L2", "L3", "L4"]
    assert s_left == ref_left
    assert s_right == ref_right
    if aggregate_profiles:
        assert s_left.label == "iso_a (+2)"
        assert s_left.members == ("iso_a", "iso_a2", "iso_a3")
        assert s_left.metadata["Clade"] == "Alpha | Beta"
        assert s_left.metadata["Country"] == "CN | JP"
        assert s_left.metadata["duplicates"] == "3"
        # Raw tokens come from representative members[0] (iso_a)
        assert raw_l["L2"] == "~2"
    else:
        assert s_left.label == "iso_a2"
        assert raw_l["L2"] == "2"
    assert raw_r["L2"] == "3*"

    # Also test CSV quoting path + aggregated suffix lookup + self comparison
    csv_tsv = (
        "FILE,Note,L1,L2\n"
        's1,"Hangzhou, CN",1,1\n'
        's2,"Tokyo, JP",1,1\n'
        's3,"Berlin, DE",2,1\n'
    )
    detail = build_pair_detail_from_tsv(
        csv_tsv,
        left_label="s1 (+1)",
        right_label="s3",
        aggregate_profiles=True,
    )
    assert detail["left_label"] == "s1 (+1)"
    assert detail["left_members"] == ["s1", "s2"]
    assert detail["left_meta"]["Note"] == "Hangzhou, CN | Tokyo, JP"
    assert detail["summary"]["distance"] == 1


def test_pair_detail_streaming_error_parity() -> None:
    with pytest.raises(ValueError, match="Duplicate sample ID"):
        build_pair_detail_from_tsv(
            "FILE\tL1\ns1\t1\ns1\t2\n",
            left_label="s1",
            right_label="s1",
        )
    with pytest.raises(ValueError, match="No locus columns"):
        build_pair_detail_from_tsv(
            "FILE\tST\ns1\t1\ns2\t2\n",
            left_label="s1",
            right_label="s2",
        )
    with pytest.raises(ValueError, match="Requested labels not found"):
        build_pair_detail_from_tsv(
            "FILE\tL1\ns1\t1\ns2\t2\n",
            left_label="s1",
            right_label="missing",
        )


@pytest.mark.parametrize("dtype", [np.int32, np.float32])
@pytest.mark.parametrize("use_weights", [False, True])
def test_prim_mst_numba_exact_parity_with_numpy_fallback(
    dtype: type[np.int32] | type[np.float32],
    use_weights: bool,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    rng = np.random.default_rng(42)
    n = 48
    # Small integer range creates frequent equal-weight ties to test tie-breaking
    raw = rng.integers(0, 8, size=(n, n)).astype(dtype)
    cost = (raw + raw.T) // 2 if dtype is np.int32 else (raw + raw.T) * np.float32(0.5)
    np.fill_diagonal(cost, 0)
    weights = rng.random(n).astype(np.float64) if use_weights else None

    parent_fast = fast_mst._prim_mst(cost, weights)

    monkeypatch.setattr(fast_mst, "_NUMBA", None)
    parent_numpy = fast_mst._prim_mst(cost, weights)

    assert np.array_equal(parent_fast, parent_numpy)
    assert parent_fast[0] == -1
    assert np.all(parent_fast[1:] >= 0)


def test_visual_api_cache_reclusters_without_rebuilding_mst_or_matrix(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    clear_visual_api_caches()
    app = create_visual_app(title="cache test")
    client = app.test_client()

    tsv = (
        "FILE\tL1\tL2\tL3\tL4\n"
        "S1\t1\t1\t1\t1\n"
        "S2\t1\t1\t1\t2\n"
        "S3\t1\t1\t2\t3\n"
        "S4\t9\t8\t7\t6\n"
    )

    mst_calls = 0
    orig_mst = api_routes.build_mst_from_tsv

    def _counting_mst(*args: Any, **kwargs: Any) -> Any:
        nonlocal mst_calls
        mst_calls += 1
        return orig_mst(*args, **kwargs)

    monkeypatch.setattr(api_routes, "build_mst_from_tsv", _counting_mst)

    r1 = client.post("/api/mst", json={"tsv": tsv, "cluster_threshold": 0})
    assert r1.status_code == 200
    assert mst_calls == 1
    assert len(r1.get_json()["cluster_summary"]) == 4

    # Changing only cluster_threshold hits cache -> mst_calls stays 1!
    r2 = client.post("/api/mst", json={"tsv": tsv, "cluster_threshold": 2})
    assert r2.status_code == 200
    assert mst_calls == 1
    assert len(r2.get_json()["cluster_summary"]) == 2

    # Changing method invalidates cache -> mst_calls increments to 2
    r3 = client.post(
        "/api/mst",
        json={"tsv": tsv, "method": "edmonds", "cluster_threshold": 2},
    )
    assert r3.status_code == 200
    assert mst_calls == 2

    # Distance matrix cache hit on cluster_threshold change
    mat_calls = 0
    orig_mat = api_routes.build_distance_matrix_from_tsv

    def _counting_mat(*args: Any, **kwargs: Any) -> Any:
        nonlocal mat_calls
        mat_calls += 1
        return orig_mat(*args, **kwargs)

    monkeypatch.setattr(api_routes, "build_distance_matrix_from_tsv", _counting_mat)

    m1 = client.post("/api/distance-matrix", json={"tsv": tsv, "cluster_threshold": 0})
    m2 = client.post("/api/distance-matrix", json={"tsv": tsv, "cluster_threshold": 2})
    assert m1.status_code == 200
    assert m2.status_code == 200
    assert mat_calls == 1
    assert len(m1.get_json()["cluster_summary"]) == 4
    assert len(m2.get_json()["cluster_summary"]) == 2

    # Eviction & oversized input bypass on _VisualApiCache directly
    tiny_cache = _VisualApiCache(max_entries=2, max_input_bytes=16)
    assert tiny_cache.make_key("mst", (), "x" * 20, "") is None
    k1 = tiny_cache.make_key("mst", (1,), "abc", "")
    k2 = tiny_cache.make_key("mst", (2,), "def", "")
    k3 = tiny_cache.make_key("mst", (3,), "ghi", "")
    assert k1 is not None and k2 is not None and k3 is not None
    tiny_cache.put(k1[0], k1[1], "v1")
    tiny_cache.put(k2[0], k2[1], "v2")
    assert tiny_cache.get(k1[0]) == "v1"  # promotes k1
    tiny_cache.put(k3[0], k3[1], "v3")  # evicts k2
    assert tiny_cache.get(k2[0]) is None
    assert tiny_cache.get(k1[0]) == "v1"
    assert tiny_cache.get(k3[0]) == "v3"
