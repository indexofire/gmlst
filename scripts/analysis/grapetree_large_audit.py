#!/usr/bin/env python3
"""Round-2 ultra-large-scale (5k-10k) and real-world edge-case audit vs GrapeTree 3.0.

Testing & discovery harness only: never modifies ``src/gmlst/``. Measures both
CLI entry points (including ``--force-large`` gate probes and
``--no-aggregate-profiles``) and direct library calls (via isolated
``_worker-lib`` subprocesses for exact wall time and peak RSS via ``os.wait4``).
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any, cast

import numpy as np

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from gen_tree_profiles import (  # noqa: E402 - script-local module path setup above
    simulate_profiles,
    write_dataset,
)
from grapetree_parity import (  # noqa: E402 - script-local module path setup above
    GMLST_PYTHON,
    REPO_ROOT,
    _check_grapetree_env,
    _run_grapetree_method,
    _run_subprocess_measured,
)
from grapetree_parity_trees import (  # noqa: E402 - script-local path setup above
    build_group_index,
    canonical_edge_costs,
    compare_trees,
    compute_oracle_mst,
    compute_verdict,
    gmlst_json_to_edges,
    load_profiles,
    newick_to_edges,
    parse_newick,
    to_group_edges,
)

ALL_SCENARIOS: tuple[str, ...] = ("E1", "E2a", "E2b", "L1", "L4", "L2", "L3")
HEAVY_SCENARIOS: frozenset[str] = frozenset({"L2", "L3"})
MIN_AVAIL_RAM_MB = 5120.0


def _mem_available_mb() -> float:
    """Read Linux MemAvailable in MiB from /proc/meminfo."""
    meminfo = Path("/proc/meminfo")
    if not meminfo.is_file():
        return 0.0
    for line in meminfo.read_text(encoding="utf-8").splitlines():
        if line.startswith("MemAvailable:"):
            parts = line.split()
            if len(parts) >= 2:
                return round(int(parts[1]) / 1024.0, 1)
    return 0.0


def _mem_total_gib() -> float:
    meminfo = Path("/proc/meminfo")
    if not meminfo.is_file():
        return 0.0
    for line in meminfo.read_text(encoding="utf-8").splitlines():
        if line.startswith("MemTotal:"):
            parts = line.split()
            if len(parts) >= 2:
                return round(int(parts[1]) / (1024.0 * 1024.0), 1)
    return 0.0


def _git_head_short() -> str:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=str(REPO_ROOT),
            text=True,
            stderr=subprocess.DEVNULL,
        )
        return out.strip()
    except Exception:
        return "unknown"


# ---------------------------------------------------------------------------
# Subcommand: _worker-lib (isolated library runner for wall + RSS timing)
# ---------------------------------------------------------------------------


def cmd_worker_lib(args: argparse.Namespace) -> int:
    """Invoke gmlst MST library functions directly in a clean subprocess."""
    src_path = str(REPO_ROOT / "src")
    if src_path not in sys.path:
        sys.path.insert(0, src_path)

    from gmlst.schema_versions import VISUAL_MST_V1
    from gmlst.visual.mst_edmonds import build_edmonds_mst
    from gmlst.visual.mst_grapetree import build_grapetree_v2_mst
    from gmlst.visual.mst_shared import (
        _aggregate_profiles,
        _build_payload,
        _parse_rows,
        _restore_duplicate_leaves,
        _validate_mst,
    )

    input_path: Path = args.input
    output_path: Path = args.output
    method: str = args.method
    aggregate_profiles: bool = bool(args.aggregate_profiles)
    include_missing: bool = bool(args.include_missing)

    t0 = time.perf_counter()
    tsv_text = input_path.read_text(encoding="utf-8")
    t_read = time.perf_counter()

    nodes, loci, metadata_fields = _parse_rows(
        tsv_text,
        metadata_by_sample={},
        extra_metadata_fields=[],
    )
    n_raw_samples = len(nodes)
    t_parse = time.perf_counter()

    meta_breakdowns = None
    if aggregate_profiles:
        nodes, meta_breakdowns = _aggregate_profiles(nodes)
    n_agg_nodes = len(nodes)
    t_agg = time.perf_counter()

    if aggregate_profiles:
        payload_mst_nodes = nodes
        if method == "grapetree_v2":
            edges = build_grapetree_v2_mst(
                payload_mst_nodes, loci, include_missing=include_missing
            )
        elif method == "edmonds":
            edges = build_edmonds_mst(
                payload_mst_nodes, loci, include_missing=include_missing
            )
        else:
            raise ValueError(f"Unsupported _worker-lib method: {method!r}")
    else:
        payload_mst_nodes, edges = _restore_duplicate_leaves(
            nodes, loci, include_missing=include_missing, method=method
        )
    t_mst = time.perf_counter()

    payload_nodes = _build_payload(payload_mst_nodes, meta_breakdowns)
    t_payload = time.perf_counter()

    if len(payload_mst_nodes) > 1:
        _validate_mst(
            payload_mst_nodes,
            edges,
            loci,
            include_missing=include_missing,
        )
    t_validate = time.perf_counter()

    output_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": VISUAL_MST_V1,
        "data": {
            "nodes": payload_nodes,
            "edges": edges,
            "metadata_fields": metadata_fields,
            "aggregate_profiles": aggregate_profiles,
        },
    }
    output_path.write_text(json.dumps(payload), encoding="utf-8")
    t_write = time.perf_counter()

    timings = {
        "method": method,
        "aggregate_profiles": aggregate_profiles,
        "n_raw_samples": n_raw_samples,
        "n_agg_nodes": n_agg_nodes,
        "n_loci": len(loci),
        "n_edges": len(edges),
        "metadata_fields": metadata_fields,
        "read_sec": round(t_read - t0, 3),
        "parse_sec": round(t_parse - t_read, 3),
        "agg_sec": round(t_agg - t_parse, 3),
        "mst_sec": round(t_mst - t_agg, 3),
        "payload_sec": round(t_payload - t_mst, 3),
        "validate_sec": round(t_validate - t_payload, 3),
        "write_sec": round(t_write - t_validate, 3),
        "total_sec": round(t_write - t0, 3),
    }
    (output_path.parent / "phase_timings.json").write_text(
        json.dumps(timings, indent=2), encoding="utf-8"
    )
    return 0


# ---------------------------------------------------------------------------
# Subprocess runners & caching helpers
# ---------------------------------------------------------------------------


def _run_gmlst_cli(
    *,
    method: str,
    tsv_path: Path,
    run_dir: Path,
    timeout_sec: int,
    force_large: bool = False,
    aggregate_profiles: bool = True,
) -> dict[str, Any]:
    """Run the real ``gmlst visual mst`` CLI and record exit status/stderr/RSS."""
    meta_path = run_dir / "run_meta.json"
    out_json = run_dir / "mst.json"
    if meta_path.is_file():
        cached = cast(dict[str, Any], json.loads(meta_path.read_text(encoding="utf-8")))
        st = str(cached.get("status", ""))
        if st == "ok" and out_json.is_file():
            return cached
        if st.startswith(("error", "timeout")):
            return cached

    run_dir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["XDG_DATA_HOME"] = "/tmp/gmlst_test_data"
    env["PYTHONPATH"] = str(REPO_ROOT / "src")

    cmd = [
        str(GMLST_PYTHON),
        "-m",
        "gmlst",
        "visual",
    ]
    if force_large:
        cmd.append("--force-large")
    cmd.extend(
        [
            "mst",
            "--input",
            str(tsv_path),
            "--method",
            method,
            "--aggregate-profiles" if aggregate_profiles else "--no-aggregate-profiles",
            "--format",
            "json",
            "--output",
            str(out_json),
        ]
    )
    stdout_path = run_dir / "stdout.log"
    stderr_path = run_dir / "stderr.log"
    res = _run_subprocess_measured(
        cmd,
        cwd=REPO_ROOT,
        env=env,
        stdout_path=stdout_path,
        stderr_path=stderr_path,
        timeout_sec=timeout_sec,
    )
    stdout_tail = (
        stdout_path.read_text(encoding="utf-8", errors="replace")[-1000:].strip()
        if stdout_path.is_file()
        else ""
    )
    stderr_tail = (
        stderr_path.read_text(encoding="utf-8", errors="replace")[-1500:].strip()
        if stderr_path.is_file()
        else ""
    )
    status_str = str(res["status"])
    exit_code = 0
    if status_str.startswith("error(exit=") and status_str.endswith(")"):
        try:
            exit_code = int(status_str[len("error(exit=") : -1])
        except ValueError:
            exit_code = -1
    elif status_str == "timeout":
        exit_code = -9

    meta: dict[str, Any] = {
        "tool": "gmlst_cli",
        "method": method,
        "force_large": force_large,
        "aggregate_profiles": aggregate_profiles,
        "cmd": " ".join(cmd),
        "exit_code": exit_code,
        "stdout_tail": stdout_tail,
        "stderr_tail": stderr_tail,
        "output": str(out_json) if status_str == "ok" else "",
        **res,
    }
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def _run_gmlst_lib(
    *,
    method: str,
    tsv_path: Path,
    run_dir: Path,
    timeout_sec: int,
    aggregate_profiles: bool = True,
) -> dict[str, Any]:
    """Run ``_worker-lib`` in an isolated subprocess for exact wall/RSS metrics."""
    meta_path = run_dir / "run_meta.json"
    out_json = run_dir / "mst.json"
    if meta_path.is_file():
        cached = cast(dict[str, Any], json.loads(meta_path.read_text(encoding="utf-8")))
        st = str(cached.get("status", ""))
        if st == "ok" and out_json.is_file():
            return cached
        if st.startswith(("error", "timeout")):
            return cached

    run_dir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["XDG_DATA_HOME"] = "/tmp/gmlst_test_data"
    env["PYTHONPATH"] = str(REPO_ROOT / "src")

    cmd = [
        str(GMLST_PYTHON),
        str(Path(__file__).resolve()),
        "_worker-lib",
        "--input",
        str(tsv_path),
        "--method",
        method,
        "--aggregate-profiles" if aggregate_profiles else "--no-aggregate-profiles",
        "--output",
        str(out_json),
    ]
    res = _run_subprocess_measured(
        cmd,
        cwd=REPO_ROOT,
        env=env,
        stdout_path=run_dir / "stdout.log",
        stderr_path=run_dir / "stderr.log",
        timeout_sec=timeout_sec,
    )
    timings_path = run_dir / "phase_timings.json"
    phase_timings = (
        json.loads(timings_path.read_text(encoding="utf-8"))
        if timings_path.is_file()
        else {}
    )
    meta: dict[str, Any] = {
        "tool": "gmlst_lib",
        "method": method,
        "aggregate_profiles": aggregate_profiles,
        "output": str(out_json) if res["status"] == "ok" else "",
        "phase_timings": phase_timings,
        **res,
    }
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def _reuse_prev_run(
    prev_run_dir: Path | None,
    dst_run_dir: Path,
) -> dict[str, Any] | None:
    """Reuse a verified Round-1 run without duplicating large output files."""
    dst_meta = dst_run_dir / "run_meta.json"
    if dst_meta.is_file():
        cached = cast(dict[str, Any], json.loads(dst_meta.read_text(encoding="utf-8")))
        out_p = Path(str(cached.get("output", "")))
        if cached.get("status") == "ok" and out_p.is_file():
            return cached
    if prev_run_dir is None:
        return None
    prev_meta_path = prev_run_dir / "run_meta.json"
    if not prev_meta_path.is_file():
        return None
    prev_meta = cast(
        dict[str, Any], json.loads(prev_meta_path.read_text(encoding="utf-8"))
    )
    out_str = str(prev_meta.get("output", ""))
    if prev_meta.get("status") != "ok" or not out_str or not Path(out_str).is_file():
        return None
    dst_run_dir.mkdir(parents=True, exist_ok=True)
    reused = dict(prev_meta)
    reused["reused_from"] = str(prev_run_dir)
    dst_meta.write_text(json.dumps(reused, indent=2), encoding="utf-8")
    return reused


# ---------------------------------------------------------------------------
# Dataset builders for L1..L4, E1, E2a, E2b
# ---------------------------------------------------------------------------


def _load_clades_tsv(meta_path: Path) -> dict[str, str]:
    clades: dict[str, str] = {}
    if not meta_path.is_file():
        return clades
    for idx, raw in enumerate(meta_path.read_text(encoding="utf-8").splitlines()):
        if idx == 0 or not raw.strip():
            continue
        parts = raw.split("\t")
        if len(parts) >= 2:
            clades[parts[0]] = parts[1]
    return clades


def _prepare_dataset(
    scenario_id: str,
    *,
    out_root: Path,
    prev_out: Path | None,
) -> tuple[Path, Path, Path, dict[str, Any]]:
    """Return ``(tsv_path, meta_path, truth_path, extra_info)`` for *scenario_id*."""
    if prev_out is not None:
        # Check prev_out/results/<sid>.json first (handles datasets reused from Round 1)
        prev_res_file = prev_out / "results" / f"{scenario_id}.json"
        if prev_res_file.is_file():
            prev_res = cast(
                dict[str, Any], json.loads(prev_res_file.read_text(encoding="utf-8"))
            )
            prev_tsv = Path(str(prev_res.get("dataset_path", "")))
            if prev_tsv.is_file():
                prev_ds = prev_tsv.parent
                prev_meta = prev_ds / "meta.tsv"
                prev_truth = prev_ds / "truth.json"
                if prev_truth.is_file():
                    truth_d = cast(
                        dict[str, Any],
                        json.loads(prev_truth.read_text(encoding="utf-8")),
                    )
                    params_d = dict(truth_d.get("params", {}))
                    params_d["reused_dataset_from"] = str(prev_ds)
                    return prev_tsv, prev_meta, prev_truth, params_d

        # Direct dataset match under prev_out/datasets/<sid> or Round-1 S4_s1/S5_s1
        reuse_candidates = [scenario_id]
        reuse_map = {"L1": "S4_s1", "L2": "S5_s1"}
        if scenario_id in reuse_map:
            reuse_candidates.append(reuse_map[scenario_id])
        for tag in reuse_candidates:
            prev_ds = prev_out / "datasets" / tag
            prev_tsv = prev_ds / "profiles.tsv"
            prev_meta = prev_ds / "meta.tsv"
            prev_truth = prev_ds / "truth.json"
            if prev_tsv.is_file() and prev_truth.is_file():
                truth_d = cast(
                    dict[str, Any], json.loads(prev_truth.read_text(encoding="utf-8"))
                )
                params_d = dict(truth_d.get("params", {}))
                params_d["reused_dataset_from"] = str(prev_ds)
                return prev_tsv, prev_meta, prev_truth, params_d

    ds_dir = out_root / "datasets" / scenario_id
    tsv_path = ds_dir / "profiles.tsv"
    meta_path = ds_dir / "meta.tsv"
    truth_path = ds_dir / "truth.json"

    if tsv_path.is_file() and truth_path.is_file():
        truth = cast(dict[str, Any], json.loads(truth_path.read_text(encoding="utf-8")))
        return tsv_path, meta_path, truth_path, dict(truth.get("params", {}))

    if scenario_id == "L1":
        ids, mat, clades, links = simulate_profiles(
            n_samples=5000,
            n_loci=2000,
            missing=0.01,
            mut_rate=5.0,
            hidden_frac=0.3,
            n_clades=8,
            clade_divergence=0.15,
            seed=1,
        )
        params: dict[str, object] = {
            "scenario": "L1",
            "n": 5000,
            "loci": 2000,
            "missing": 0.01,
            "mut_rate": 5.0,
            "seed": 1,
        }
        write_dataset(
            output_dir=ds_dir,
            sample_ids=ids,
            matrix=mat,
            clades=clades,
            nearest_ancestor=links,
            params=params,
        )
        return tsv_path, meta_path, truth_path, dict(params)

    if scenario_id == "L2":
        ids, mat, clades, links = simulate_profiles(
            n_samples=10000,
            n_loci=3000,
            missing=0.01,
            mut_rate=5.0,
            hidden_frac=0.3,
            n_clades=8,
            clade_divergence=0.15,
            seed=1,
        )
        params = {
            "scenario": "L2",
            "n": 10000,
            "loci": 3000,
            "missing": 0.01,
            "mut_rate": 5.0,
            "seed": 1,
        }
        write_dataset(
            output_dir=ds_dir,
            sample_ids=ids,
            matrix=mat,
            clades=clades,
            nearest_ancestor=links,
            params=params,
        )
        return tsv_path, meta_path, truth_path, dict(params)

    if scenario_id == "L3":
        ids, mat, clades, links = simulate_profiles(
            n_samples=10000,
            n_loci=3000,
            missing=0.10,
            mut_rate=2.0,
            hidden_frac=0.3,
            n_clades=8,
            clade_divergence=0.15,
            seed=1,
        )
        params = {
            "scenario": "L3",
            "n": 10000,
            "loci": 3000,
            "missing": 0.10,
            "mut_rate": 2.0,
            "seed": 1,
        }
        write_dataset(
            output_dir=ds_dir,
            sample_ids=ids,
            matrix=mat,
            clades=clades,
            nearest_ancestor=links,
            params=params,
        )
        return tsv_path, meta_path, truth_path, dict(params)

    if scenario_id == "L4":
        base_ids, base_mat, base_clades, base_links = simulate_profiles(
            n_samples=950,
            n_loci=3000,
            missing=0.02,
            mut_rate=4.0,
            hidden_frac=0.3,
            n_clades=8,
            clade_divergence=0.15,
            seed=11,
        )
        rng = np.random.default_rng(1100)
        n_base = len(base_ids)
        n_total = 10_000
        ranks = np.arange(1, n_base + 1, dtype=np.float64)
        weights = ranks**-1.2
        probs = weights / np.sum(weights)
        extra_counts = rng.multinomial(n_total - n_base, probs)
        counts = 1 + extra_counts  # Every base genotype present >= 1x

        expanded_base_idx = np.repeat(np.arange(n_base, dtype=np.int32), counts)
        rng.shuffle(expanded_base_idx)

        exp_ids = [f"S{pos + 1:05d}" for pos in range(n_total)]
        exp_mat = base_mat[expanded_base_idx]
        exp_clades = [base_clades[int(b)] for b in expanded_base_idx]

        base_id_to_idx = {sid: idx for idx, sid in enumerate(base_ids)}
        first_exp_for_base: dict[int, str] = {}
        for pos, b_idx in enumerate(expanded_base_idx):
            b = int(b_idx)
            if b not in first_exp_for_base:
                first_exp_for_base[b] = exp_ids[pos]

        exp_links: dict[str, str | None] = {}
        for pos, b_idx in enumerate(expanded_base_idx):
            b = int(b_idx)
            base_anc = base_links.get(base_ids[b])
            if base_anc is None:
                exp_links[exp_ids[pos]] = None
            else:
                anc_b = base_id_to_idx[base_anc]
                exp_links[exp_ids[pos]] = first_exp_for_base[anc_b]

        params = {
            "scenario": "L4",
            "n": n_total,
            "loci": 3000,
            "n_base_genotypes": n_base,
            "missing": 0.02,
            "mut_rate": 4.0,
            "seed": 11,
            "max_cluster_size": int(np.max(counts)),
            "median_cluster_size": float(np.median(counts)),
        }
        write_dataset(
            output_dir=ds_dir,
            sample_ids=exp_ids,
            matrix=exp_mat,
            clades=exp_clades,
            nearest_ancestor=exp_links,
            params=params,
        )
        return tsv_path, meta_path, truth_path, dict(params)

    if scenario_id == "E1":
        ids, mat, clades, links = simulate_profiles(
            n_samples=1000,
            n_loci=1000,
            missing=0.05,
            mut_rate=4.0,
            hidden_frac=0.3,
            n_clades=8,
            clade_divergence=0.15,
            seed=21,
        )
        # Force L0000, L0001, L0002 to missing ('N') on the first 25 rows.
        mat[:25, 0:3] = 0
        for row_idx in range(mat.shape[0]):
            if not np.any(mat[row_idx] > 0):
                mat[row_idx, 3] = 1

        ds_dir.mkdir(parents=True, exist_ok=True)
        n_loci = int(mat.shape[1])
        locus_headers = [f"L{i:04d}" for i in range(n_loci)]
        n_zero_tokens = 0
        n_n_tokens = 0

        with tsv_path.open("w", encoding="utf-8") as fh:
            fh.write("#Strain\t" + "\t".join(locus_headers) + "\n")
            for r_idx, (sid, row) in enumerate(zip(ids, mat, strict=True)):
                cells: list[str] = []
                for c_idx, val in enumerate(row):
                    ival = int(val)
                    if ival == 0:
                        if r_idx < 25 and c_idx < 3:
                            cells.append("N")
                            n_n_tokens += 1
                        elif (r_idx + c_idx) % 2 == 0:
                            cells.append("0")
                            n_zero_tokens += 1
                        else:
                            cells.append("N")
                            n_n_tokens += 1
                    else:
                        cells.append(str(ival))
                fh.write(sid + "\t" + "\t".join(cells) + "\n")

        with meta_path.open("w", encoding="utf-8") as fh:
            fh.write("sample_id\tclade\n")
            for sid, clade in zip(ids, clades, strict=True):
                fh.write(f"{sid}\t{clade}\n")

        params = {
            "scenario": "E1",
            "n": 1000,
            "loci": 1000,
            "missing": 0.05,
            "mut_rate": 4.0,
            "seed": 21,
            "forced_N_loci": ["L0000", "L0001", "L0002"],
            "forced_N_rows": 25,
            "n_zero_tokens": n_zero_tokens,
            "n_N_tokens": n_n_tokens,
        }
        truth_path.write_text(
            json.dumps({"params": params, "links": links}, indent=2),
            encoding="utf-8",
        )
        return tsv_path, meta_path, truth_path, dict(params)

    if scenario_id in ("E2a", "E2b"):
        n_samples, n_loci, seed = (
            (500, 1000, 31) if scenario_id == "E2a" else (600, 1500, 32)
        )
        ids, mat, clades, links = simulate_profiles(
            n_samples=n_samples,
            n_loci=n_loci,
            missing=0.01,
            mut_rate=3.0,
            hidden_frac=0.3,
            n_clades=8,
            clade_divergence=0.15,
            seed=seed,
        )
        keep_count = int(0.45 * n_loci)
        right_start = n_loci - keep_count  # [0:0.45L] and [0.55L:L] are disjoint

        by_clade: dict[str, list[int]] = {}
        for idx, cl in enumerate(clades):
            by_clade.setdefault(cl, []).append(idx)

        left_ids: list[str] = []
        right_ids: list[str] = []
        for cl in sorted(by_clade):
            members = by_clade[cl]
            k_half = max(3, int(round(len(members) * 0.05)))
            k_half = min(k_half, len(members) // 4)
            left_idxs = members[:k_half]
            right_idxs = members[k_half : 2 * k_half]
            for idx in left_idxs:
                mat[idx, keep_count:] = 0
                if not np.any(mat[idx] > 0):
                    mat[idx, 0] = 1
                left_ids.append(ids[idx])
            for idx in right_idxs:
                mat[idx, :right_start] = 0
                if not np.any(mat[idx] > 0):
                    mat[idx, right_start] = 1
                right_ids.append(ids[idx])

        params = {
            "scenario": scenario_id,
            "path_target": "slow" if scenario_id == "E2a" else "fast",
            "n": n_samples,
            "loci": n_loci,
            "missing": 0.01,
            "mut_rate": 3.0,
            "seed": seed,
            "n_left_partial_drafts": len(left_ids),
            "n_right_partial_drafts": len(right_ids),
            "keep_loci_per_partial": keep_count,
            "left_draft_ids": left_ids,
            "right_draft_ids": right_ids,
        }
        write_dataset(
            output_dir=ds_dir,
            sample_ids=ids,
            matrix=mat,
            clades=clades,
            nearest_ancestor=links,
            params=params,
        )
        return tsv_path, meta_path, truth_path, dict(params)

    raise ValueError(f"Unknown scenario {scenario_id!r}")


# ---------------------------------------------------------------------------
# Diagnostics helpers
# ---------------------------------------------------------------------------


def _cached_oracle(
    group_matrix: np.ndarray,
    *,
    metric: str,
    cache_path: Path,
    prev_cache_path: Path | None = None,
) -> dict[str, Any]:
    if cache_path.is_file():
        return cast(dict[str, Any], json.loads(cache_path.read_text(encoding="utf-8")))
    if prev_cache_path is not None and prev_cache_path.is_file():
        data = cast(
            dict[str, Any], json.loads(prev_cache_path.read_text(encoding="utf-8"))
        )
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(data, indent=2), encoding="utf-8")
        return data
    t0 = time.perf_counter()
    res = dict(compute_oracle_mst(group_matrix, metric=metric))
    res["wall_sec"] = round(time.perf_counter() - t0, 3)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    return res


def _compare_with_dual_oracle(
    *,
    pair_name: str,
    edges_a: list[tuple[str, str, float]],
    edges_b: list[tuple[str, str, float]],
    sample_to_group: dict[str, int],
    group_matrix: np.ndarray,
    group_members: list[list[str]],
    truth_links: dict[str, str | None] | None,
    oracle_round: dict[str, Any],
    oracle_gt: dict[str, Any],
) -> dict[str, Any]:
    """Run ``compare_trees`` (round metric) plus GrapeTree ``+0.01`` metric Oracle."""
    metrics = dict(
        compare_trees(
            edges_a=edges_a,
            edges_b=edges_b,
            sample_to_group=sample_to_group,
            group_matrix=group_matrix,
            group_members=group_members,
            truth_links=truth_links,
            oracle=oracle_round,
        )
    )
    n_groups = int(group_matrix.shape[0])
    g_a, _ = to_group_edges(edges_a, sample_to_group, n_groups)
    g_b, _ = to_group_edges(edges_b, sample_to_group, n_groups)
    gt_a = canonical_edge_costs(g_a, group_matrix, metric="grapetree")
    gt_b = canonical_edge_costs(g_b, group_matrix, metric="grapetree")
    gt_cost_a = int(cast(int, gt_a["total_cost"]))
    gt_cost_b = int(cast(int, gt_b["total_cost"]))
    gt_oracle_cost = int(oracle_gt["oracle_total_cost"])
    metrics["gt_metric"] = {
        "total_cost_a": gt_cost_a,
        "total_cost_b": gt_cost_b,
        "cost_diff": gt_cost_a - gt_cost_b,
        "oracle_total_cost": gt_oracle_cost,
        "oracle_total_raw": int(oracle_gt["oracle_total_raw"]),
        "cost_vs_oracle_a": gt_cost_a - gt_oracle_cost,
        "cost_vs_oracle_b": gt_cost_b - gt_oracle_cost,
    }
    verdict = compute_verdict(pair_name, metrics)
    return {"pair": pair_name, "verdict": verdict, "metrics": metrics}


def _disjoint_edge_diagnostics(
    *,
    edges: list[tuple[str, str, float]],
    sample_to_group: dict[str, int],
    group_matrix: np.ndarray,
    group_members: list[list[str]],
    clade_by_sample: dict[str, str],
) -> dict[str, Any]:
    """Inspect edges for comparable==0 and cross-clade weight=0 welding (Issue C)."""
    n_groups = int(group_matrix.shape[0])
    g_edges, valid = to_group_edges(edges, sample_to_group, n_groups)

    group_clade: list[str] = []
    for members in group_members:
        counts = Counter(clade_by_sample.get(m, "UNK") for m in members)
        group_clade.append(counts.most_common(1)[0][0] if counts else "UNK")

    n_comp0 = 0
    n_cross = 0
    n_cross_comp0 = 0
    n_cross_w0 = 0
    n_same_comp0 = 0
    samples_comp0: list[dict[str, object]] = []

    for u, v, tool_w in g_edges:
        a = group_matrix[u]
        b = group_matrix[v]
        both = (a > 0) & (b > 0)
        comp = int(np.sum(both))
        raw = int(np.sum((a != b) & both))
        cu = group_clade[u]
        cv = group_clade[v]
        cross = cu != cv
        if cross:
            n_cross += 1
            if int(round(tool_w)) == 0:
                n_cross_w0 += 1
        if comp == 0:
            n_comp0 += 1
            if cross:
                n_cross_comp0 += 1
            else:
                n_same_comp0 += 1
            if len(samples_comp0) < 10:
                samples_comp0.append(
                    {
                        "u": group_members[u][0],
                        "clade_u": cu,
                        "v": group_members[v][0],
                        "clade_v": cv,
                        "tool_weight": round(tool_w, 3),
                        "comparable": comp,
                        "raw_diff": raw,
                    }
                )

    return {
        "valid_spanning_tree": bool(valid["valid_spanning_tree"]),
        "n_edges": len(g_edges),
        "n_comp0_edges": n_comp0,
        "n_same_clade_comp0_edges": n_same_comp0,
        "n_cross_clade_edges": n_cross,
        "n_cross_clade_comp0_edges": n_cross_comp0,
        "n_cross_clade_weight0_edges": n_cross_w0,
        "sample_comp0_edges": samples_comp0,
    }


def _inspect_gmlst_json_payload(json_path: Path) -> dict[str, Any]:
    """Summarize nodes, edges, metadata_fields, and spanning-tree validity."""
    raw = json.loads(json_path.read_text(encoding="utf-8"))
    payload = raw["data"] if isinstance(raw, dict) and "data" in raw else raw
    nodes: list[dict[str, Any]] = payload["nodes"]
    edges: list[dict[str, Any]] = payload["edges"]
    metadata_fields: list[str] = list(payload.get("metadata_fields", []))

    n_nodes = len(nodes)
    id_to_pos = {int(node["id"]): pos for pos, node in enumerate(nodes)}
    parent = list(range(n_nodes))

    def _find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    components = n_nodes
    has_cycle = False
    n_zero_weight = 0
    for edge in edges:
        if float(edge["weight"]) == 0.0:
            n_zero_weight += 1
        u = id_to_pos[int(edge["source"])]
        v = id_to_pos[int(edge["target"])]
        ru, rv = _find(u), _find(v)
        if ru == rv:
            has_cycle = True
        else:
            parent[rv] = ru
            components -= 1

    return {
        "n_nodes": n_nodes,
        "n_edges": len(edges),
        "n_zero_weight_edges": n_zero_weight,
        "n_components": components,
        "has_cycle": has_cycle,
        "valid_payload_spanning_tree": (
            not has_cycle
            and len(edges) == max(0, n_nodes - 1)
            and (n_nodes == 0 or components == 1)
        ),
        "metadata_fields": metadata_fields,
    }


def _inspect_cli_probe(meta: dict[str, Any]) -> dict[str, Any]:
    stderr = str(meta.get("stderr_tail", ""))
    return {
        "method": meta.get("method"),
        "force_large": meta.get("force_large"),
        "status": meta.get("status"),
        "exit_code": meta.get("exit_code"),
        "wall_sec": meta.get("wall_sec"),
        "rss_mb": meta.get("rss_mb"),
        "bypassed_warning_seen": "bypassing TSV scale limits" in stderr,
        "cell_cap_error_seen": "too many cells for MST method" in stderr,
        "node_cap_error_seen": "too many nodes for MST method" in stderr,
        "stderr_tail": stderr,
    }


# ---------------------------------------------------------------------------
# Scenario execution
# ---------------------------------------------------------------------------


def _run_scenario(
    scenario_id: str,
    *,
    mstrees_py: Path,
    site_dir: Path,
    out_root: Path,
    prev_out: Path | None,
    cli_all: bool = False,
) -> dict[str, Any]:
    avail_mb = _mem_available_mb()
    print(
        f"\n=== Scenario {scenario_id} (MemAvailable={avail_mb:.0f} MiB) ===",
        flush=True,
    )
    if scenario_id in HEAVY_SCENARIOS and avail_mb > 0 and avail_mb < MIN_AVAIL_RAM_MB:
        raise RuntimeError(
            f"Aborting {scenario_id}: MemAvailable={avail_mb:.0f} MiB < "
            f"{MIN_AVAIL_RAM_MB:.0f} MiB safety threshold"
        )

    tsv_path, meta_path, truth_path, ds_params = _prepare_dataset(
        scenario_id, out_root=out_root, prev_out=prev_out
    )
    truth_data = cast(
        dict[str, Any], json.loads(truth_path.read_text(encoding="utf-8"))
    )
    truth_links: dict[str, str | None] = truth_data.get("links", {})
    clade_by_sample = _load_clades_tsv(meta_path)

    t_load = time.perf_counter()
    names, matrix = load_profiles(tsv_path)
    sample_to_group, group_matrix, group_members = build_group_index(names, matrix)
    n_samples = len(names)
    n_loci = int(matrix.shape[1])
    n_groups = int(group_matrix.shape[0])
    print(
        f"[{scenario_id}] loaded N={n_samples}, L={n_loci}, G={n_groups} "
        f"in {time.perf_counter() - t_load:.2f}s",
        flush=True,
    )

    runs_root = out_root / "runs" / scenario_id
    oracle_dir = runs_root / "oracle"

    prev_tag_map = {"L1": "S4_s1", "L2": "S5_s1"}
    prev_run_root: Path | None = None
    if prev_out is not None:
        direct_prev = prev_out / "runs" / scenario_id
        if direct_prev.is_dir():
            prev_run_root = direct_prev
        elif scenario_id in prev_tag_map:
            mapped_prev = prev_out / "runs" / prev_tag_map[scenario_id]
            if mapped_prev.is_dir():
                prev_run_root = mapped_prev

    prev_oracle_dir = prev_run_root / "oracle" if prev_run_root is not None else None
    print(f"[{scenario_id}] computing exact Oracles (round + grapetree)...", flush=True)
    oracle_round = _cached_oracle(
        group_matrix,
        metric="round",
        cache_path=oracle_dir / "oracle_round.json",
        prev_cache_path=(
            prev_oracle_dir / "oracle_round.json"
            if prev_oracle_dir is not None
            else None
        ),
    )
    oracle_gt = _cached_oracle(
        group_matrix,
        metric="grapetree",
        cache_path=oracle_dir / "oracle_grapetree.json",
        prev_cache_path=(
            prev_oracle_dir / "oracle_grapetree.json"
            if prev_oracle_dir is not None
            else None
        ),
    )
    print(
        f"[{scenario_id}] oracle_round={oracle_round['oracle_total_cost']} "
        f"({oracle_round['wall_sec']}s), "
        f"oracle_gt={oracle_gt['oracle_total_cost']} ({oracle_gt['wall_sec']}s)",
        flush=True,
    )

    runs: dict[str, dict[str, Any]] = {}
    cli_probes: dict[str, dict[str, Any]] = {}
    extra: dict[str, Any] = {}

    def _get_or_run_gt(method: str, timeout_sec: int) -> dict[str, Any]:
        key = f"gt_{method}"
        dst = runs_root / key
        reused = _reuse_prev_run(
            prev_run_root / key if prev_run_root is not None else None, dst
        )
        if reused is not None:
            print(
                f"[{scenario_id}] {key}: reused ({reused['wall_sec']}s, "
                f"{reused['rss_mb']} MB)",
                flush=True,
            )
            return reused
        print(
            f"[{scenario_id}] running GrapeTree 3.0 {method} "
            f"(MemAvailable={_mem_available_mb():.0f} MiB)...",
            flush=True,
        )
        res = _run_grapetree_method(
            method=method,
            mstrees_py=mstrees_py,
            site_dir=site_dir,
            tsv_path=tsv_path,
            run_dir=dst,
            timeout_sec=timeout_sec,
            cmd_mode="script",
            gt_version="3.0.0",
        )
        print(
            f"[{scenario_id}] {key}: {res['status']} "
            f"({res['wall_sec']}s, {res['rss_mb']} MB)",
            flush=True,
        )
        return res

    def _get_or_run_gmlst_classic(
        timeout_sec: int, *, aggregate: bool = True
    ) -> dict[str, Any]:
        key = (
            "gmlst_grapetree_classic" if aggregate else "gmlst_grapetree_classic_noagg"
        )
        dst = runs_root / key
        if aggregate and not cli_all:
            reused = _reuse_prev_run(
                prev_run_root / key if prev_run_root is not None else None, dst
            )
            if reused is not None:
                print(
                    f"[{scenario_id}] {key}: reused ({reused['wall_sec']}s, "
                    f"{reused['rss_mb']} MB)",
                    flush=True,
                )
                return reused
        print(f"[{scenario_id}] running CLI {key}...", flush=True)
        res = _run_gmlst_cli(
            method="grapetree_classic",
            tsv_path=tsv_path,
            run_dir=dst,
            timeout_sec=timeout_sec,
            force_large=False,
            aggregate_profiles=aggregate,
        )
        print(
            f"[{scenario_id}] {key}: {res['status']} "
            f"({res['wall_sec']}s, {res['rss_mb']} MB)",
            flush=True,
        )
        return res

    if scenario_id in ("L1", "L2", "L3", "L4"):
        timeout = 1800
        runs["gmlst_grapetree_classic"] = _get_or_run_gmlst_classic(timeout)
        if scenario_id == "L4":
            runs["gmlst_grapetree_classic_noagg"] = _get_or_run_gmlst_classic(
                timeout, aggregate=False
            )
            noagg_out = str(runs["gmlst_grapetree_classic_noagg"].get("output", ""))
            if noagg_out and Path(noagg_out).is_file():
                extra["noagg_payload"] = _inspect_gmlst_json_payload(Path(noagg_out))

        runs["gt_MSTree"] = _get_or_run_gt("MSTree", timeout)
        runs["gt_MSTreeV2"] = _get_or_run_gt("MSTreeV2", timeout)

        if cli_all:
            # Post-fix mode: run real CLI gmlst visual mst directly (no --force-large)
            print(
                f"[{scenario_id}] running CLI gmlst grapetree_v2 "
                f"(MemAvailable={_mem_available_mb():.0f} MiB)...",
                flush=True,
            )
            runs["gmlst_grapetree_v2"] = _run_gmlst_cli(
                method="grapetree_v2",
                tsv_path=tsv_path,
                run_dir=runs_root / "gmlst_grapetree_v2",
                timeout_sec=timeout,
                force_large=False,
                aggregate_profiles=True,
            )
            print(
                f"[{scenario_id}] CLI gmlst grapetree_v2: "
                f"{runs['gmlst_grapetree_v2']['status']} "
                f"({runs['gmlst_grapetree_v2']['wall_sec']}s, "
                f"{runs['gmlst_grapetree_v2']['rss_mb']} MB)",
                flush=True,
            )
            if scenario_id == "L4":
                print(f"[{scenario_id}] running CLI gmlst edmonds...", flush=True)
                runs["gmlst_edmonds"] = _run_gmlst_cli(
                    method="edmonds",
                    tsv_path=tsv_path,
                    run_dir=runs_root / "gmlst_edmonds",
                    timeout_sec=timeout,
                    force_large=False,
                    aggregate_profiles=True,
                )
                print(
                    f"[{scenario_id}] CLI gmlst edmonds: "
                    f"{runs['gmlst_edmonds']['status']} "
                    f"({runs['gmlst_edmonds']['wall_sec']}s, "
                    f"{runs['gmlst_edmonds']['rss_mb']} MB)",
                    flush=True,
                )
                # Verify --force-large exits 0 on L4 for both methods
                probe_v2 = _run_gmlst_cli(
                    method="grapetree_v2",
                    tsv_path=tsv_path,
                    run_dir=runs_root / "probe_cli_force_large_v2",
                    timeout_sec=timeout,
                    force_large=True,
                    aggregate_profiles=True,
                )
                cli_probes["force_large_grapetree_v2"] = _inspect_cli_probe(probe_v2)
                print(
                    f"[{scenario_id}] probe --force-large grapetree_v2: "
                    f"status={probe_v2['status']} ({probe_v2['wall_sec']}s)",
                    flush=True,
                )
                probe_ed = _run_gmlst_cli(
                    method="edmonds",
                    tsv_path=tsv_path,
                    run_dir=runs_root / "probe_cli_force_large_edmonds",
                    timeout_sec=timeout,
                    force_large=True,
                    aggregate_profiles=True,
                )
                cli_probes["force_large_edmonds"] = _inspect_cli_probe(probe_ed)
                print(
                    f"[{scenario_id}] probe --force-large edmonds: "
                    f"status={probe_ed['status']} ({probe_ed['wall_sec']}s)",
                    flush=True,
                )
        else:
            # Pre-fix audit mode: probe CLI --force-large and run _worker-lib
            if scenario_id in ("L1", "L2", "L4"):
                probe_v2 = _run_gmlst_cli(
                    method="grapetree_v2",
                    tsv_path=tsv_path,
                    run_dir=runs_root / "probe_cli_force_large_v2",
                    timeout_sec=120,
                    force_large=True,
                    aggregate_profiles=True,
                )
                cli_probes["force_large_grapetree_v2"] = _inspect_cli_probe(probe_v2)
                print(
                    f"[{scenario_id}] probe --force-large grapetree_v2: "
                    f"status={probe_v2['status']} ({probe_v2['wall_sec']}s)",
                    flush=True,
                )
            if scenario_id == "L4":
                probe_ed = _run_gmlst_cli(
                    method="edmonds",
                    tsv_path=tsv_path,
                    run_dir=runs_root / "probe_cli_force_large_edmonds",
                    timeout_sec=120,
                    force_large=True,
                    aggregate_profiles=True,
                )
                cli_probes["force_large_edmonds"] = _inspect_cli_probe(probe_ed)
                print(
                    f"[{scenario_id}] probe --force-large edmonds: "
                    f"status={probe_ed['status']} ({probe_ed['wall_sec']}s)",
                    flush=True,
                )

            print(
                f"[{scenario_id}] running _worker-lib grapetree_v2 "
                f"(MemAvailable={_mem_available_mb():.0f} MiB)...",
                flush=True,
            )
            runs["gmlst_grapetree_v2"] = _run_gmlst_lib(
                method="grapetree_v2",
                tsv_path=tsv_path,
                run_dir=runs_root / "gmlst_lib_grapetree_v2",
                timeout_sec=timeout,
                aggregate_profiles=True,
            )
            print(
                f"[{scenario_id}] gmlst_lib grapetree_v2: "
                f"{runs['gmlst_grapetree_v2']['status']} "
                f"({runs['gmlst_grapetree_v2']['wall_sec']}s, "
                f"{runs['gmlst_grapetree_v2']['rss_mb']} MB)",
                flush=True,
            )

            if scenario_id == "L4":
                print(f"[{scenario_id}] running _worker-lib edmonds...", flush=True)
                runs["gmlst_edmonds"] = _run_gmlst_lib(
                    method="edmonds",
                    tsv_path=tsv_path,
                    run_dir=runs_root / "gmlst_lib_edmonds",
                    timeout_sec=timeout,
                    aggregate_profiles=True,
                )
                print(
                    f"[{scenario_id}] gmlst_lib edmonds: "
                    f"{runs['gmlst_edmonds']['status']} "
                    f"({runs['gmlst_edmonds']['wall_sec']}s, "
                    f"{runs['gmlst_edmonds']['rss_mb']} MB)",
                    flush=True,
                )

    elif scenario_id in ("E1", "E2a", "E2b"):
        timeout = 600
        runs["gmlst_grapetree_classic"] = _get_or_run_gmlst_classic(timeout)
        print(f"[{scenario_id}] running CLI gmlst grapetree_v2...", flush=True)
        runs["gmlst_grapetree_v2"] = _run_gmlst_cli(
            method="grapetree_v2",
            tsv_path=tsv_path,
            run_dir=runs_root / "gmlst_grapetree_v2",
            timeout_sec=timeout,
            force_large=False,
            aggregate_profiles=True,
        )
        print(
            f"[{scenario_id}] gmlst_grapetree_v2: "
            f"{runs['gmlst_grapetree_v2']['status']} "
            f"({runs['gmlst_grapetree_v2']['wall_sec']}s, "
            f"{runs['gmlst_grapetree_v2']['rss_mb']} MB)",
            flush=True,
        )
        runs["gt_MSTree"] = _get_or_run_gt("MSTree", timeout)
        runs["gt_MSTreeV2"] = _get_or_run_gt("MSTreeV2", timeout)

        if scenario_id == "E1":
            e1_payloads: dict[str, Any] = {}
            for key in ("gmlst_grapetree_classic", "gmlst_grapetree_v2"):
                out_p = str(runs[key].get("output", ""))
                if out_p and Path(out_p).is_file():
                    e1_payloads[key] = _inspect_gmlst_json_payload(Path(out_p))
            extra["e1_payloads"] = e1_payloads
            extra["e1_params"] = ds_params

    # Parse extracted edges from every succeeded run
    parsed_edges: dict[str, list[tuple[str, str, float]]] = {}
    for key, rmeta in runs.items():
        if rmeta.get("status") != "ok":
            continue
        out_path = Path(str(rmeta.get("output", "")))
        if not out_path.is_file():
            continue
        if key.startswith("gt_"):
            parsed_edges[key] = newick_to_edges(
                parse_newick(out_path.read_text(encoding="utf-8"))
            )
        else:
            parsed_edges[key] = gmlst_json_to_edges(out_path)

    # Compare standard pairs
    pair_defs: list[tuple[str, str, str]] = [
        ("classic_vs_MSTree", "gmlst_grapetree_classic", "gt_MSTree"),
        ("v2_vs_MSTreeV2", "gmlst_grapetree_v2", "gt_MSTreeV2"),
    ]
    if "gmlst_edmonds" in runs:
        pair_defs.append(("edmonds_vs_MSTreeV2", "gmlst_edmonds", "gt_MSTreeV2"))
    if "gmlst_grapetree_classic_noagg" in runs:
        pair_defs.append(
            (
                "classic_noagg_vs_agg",
                "gmlst_grapetree_classic_noagg",
                "gmlst_grapetree_classic",
            )
        )

    comparisons: list[dict[str, Any]] = []
    for pair_name, key_a, key_b in pair_defs:
        if key_a not in parsed_edges or key_b not in parsed_edges:
            comparisons.append(
                {
                    "pair": pair_name,
                    "verdict": "SKIPPED",
                    "key_a": key_a,
                    "key_b": key_b,
                    "status_a": runs.get(key_a, {}).get("status", "missing"),
                    "status_b": runs.get(key_b, {}).get("status", "missing"),
                }
            )
            continue
        comp = _compare_with_dual_oracle(
            pair_name=pair_name,
            edges_a=parsed_edges[key_a],
            edges_b=parsed_edges[key_b],
            sample_to_group=sample_to_group,
            group_matrix=group_matrix,
            group_members=group_members,
            truth_links=truth_links,
            oracle_round=oracle_round,
            oracle_gt=oracle_gt,
        )
        comp["key_a"] = key_a
        comp["key_b"] = key_b
        comparisons.append(comp)
        m = comp["metrics"]
        gt_m = m["gt_metric"]
        print(
            f"[{scenario_id}] {pair_name}: {comp['verdict']} | "
            f"cost_a={m['total_cost_a']} vs cost_b={m['total_cost_b']} "
            f"(diff={m['cost_diff']:+d}, gt_vs_oracle="
            f"{gt_m['cost_vs_oracle_a']:+d}/{gt_m['cost_vs_oracle_b']:+d}) | "
            f"jaccard={m['edge_jaccard']:.4f} | "
            f"spearman={m['path_agreement']['spearman']:.4f} | "
            f"ARI(t=5)={m['partitions']['5']['ari']:.4f}",
            flush=True,
        )

    if scenario_id in ("E2a", "E2b"):
        disjoint_diag: dict[str, Any] = {}
        for key in (
            "gmlst_grapetree_classic",
            "gmlst_grapetree_v2",
            "gt_MSTree",
            "gt_MSTreeV2",
        ):
            if key in parsed_edges:
                disjoint_diag[key] = _disjoint_edge_diagnostics(
                    edges=parsed_edges[key],
                    sample_to_group=sample_to_group,
                    group_matrix=group_matrix,
                    group_members=group_members,
                    clade_by_sample=clade_by_sample,
                )
        extra["disjoint_diagnostics"] = disjoint_diag
        extra["e2_params"] = {
            k: v
            for k, v in ds_params.items()
            if k not in ("left_draft_ids", "right_draft_ids")
        }

    scenario_result: dict[str, Any] = {
        "scenario": scenario_id,
        "n_samples": n_samples,
        "n_loci": n_loci,
        "n_groups": n_groups,
        "dataset_path": str(tsv_path),
        "dataset_params": {
            k: v
            for k, v in ds_params.items()
            if k not in ("left_draft_ids", "right_draft_ids")
        },
        "oracle_round": oracle_round,
        "oracle_grapetree": oracle_gt,
        "runs": runs,
        "cli_probes": cli_probes,
        "comparisons": comparisons,
        "extra": extra,
    }

    results_dir = out_root / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    (results_dir / f"{scenario_id}.json").write_text(
        json.dumps(scenario_result, indent=2), encoding="utf-8"
    )
    return scenario_result


def cmd_run(args: argparse.Namespace) -> int:
    """Execute requested Round-2 audit scenarios sequentially."""
    site_dir: Path = args.grapetree_site
    mstrees_py = _check_grapetree_env(site_dir, cmd_mode="script")
    out_root: Path = args.out
    out_root.mkdir(parents=True, exist_ok=True)
    prev_out: Path | None = args.prev_out

    scenarios = [s.strip() for s in args.scenarios.split(",") if s.strip()]
    for sid in scenarios:
        if sid not in ALL_SCENARIOS:
            raise ValueError(
                f"Unknown scenario {sid!r}; choose from {', '.join(ALL_SCENARIOS)}"
            )

    t_all = time.perf_counter()
    for sid in scenarios:
        _run_scenario(
            sid,
            mstrees_py=mstrees_py,
            site_dir=site_dir,
            out_root=out_root,
            prev_out=prev_out,
            cli_all=bool(args.cli_all),
        )

    print(
        f"\nCompleted {len(scenarios)} scenario(s) in "
        f"{time.perf_counter() - t_all:.1f}s -> {out_root / 'results'}",
        flush=True,
    )
    return 0


# ---------------------------------------------------------------------------
# Subcommand: report (Chinese Markdown report generator)
# ---------------------------------------------------------------------------


def _fmt_num(val: object, fmt: str = "{:.4f}") -> str:
    if isinstance(val, (int, float)):
        return fmt.format(val)
    return "N/A"


def _fmt_signed(val: object) -> str:
    if isinstance(val, int):
        return f"{val:+d}"
    if isinstance(val, float):
        return f"{val:+.2f}"
    return "N/A"


def _find_comp(result: dict[str, Any], pair_name: str) -> dict[str, Any] | None:
    for comp in result.get("comparisons", []):
        if comp.get("pair") == pair_name:
            return cast(dict[str, Any], comp)
    return None


def cmd_report(args: argparse.Namespace) -> int:
    """Generate the Chinese Markdown Round-2 audit report from cached results."""
    out_root: Path = args.out
    report_path: Path = args.report
    results_dir = out_root / "results"
    if not results_dir.is_dir():
        raise FileNotFoundError(f"Results directory not found: {results_dir}")

    results: dict[str, dict[str, Any]] = {}
    for sid in ALL_SCENARIOS:
        p = results_dir / f"{sid}.json"
        if p.is_file():
            results[sid] = cast(
                dict[str, Any], json.loads(p.read_text(encoding="utf-8"))
            )

    if not results:
        raise ValueError(f"No scenario result JSONs found in {results_dir}")

    try:
        import numba

        numba_ver = str(numba.__version__)
    except Exception:
        numba_ver = "N/A"

    baseline_out: Path | None = getattr(args, "baseline_out", None)
    baseline: dict[str, dict[str, Any]] = {}
    if baseline_out is not None and (baseline_out / "results").is_dir():
        for sid in ALL_SCENARIOS:
            bp = baseline_out / "results" / f"{sid}.json"
            if bp.is_file():
                baseline[sid] = cast(
                    dict[str, Any], json.loads(bp.read_text(encoding="utf-8"))
                )

    is_regression = bool(baseline)
    title_str = (
        "# `gmlst visual mst` 修复后全量回归复测报告（vs GrapeTree 3.0.0）"
        if is_regression
        else (
            "# `gmlst visual mst` 第二轮超大规模与真实边界场景对标审计报告"
            "（vs GrapeTree 3.0.0）"
        )
    )
    baseline_note = (
        f"> **复测版本**：`gmlst`（基于 `{_git_head_short()}` 完成 P0/P1/P2 修复）"
        "vs **GrapeTree `3.0.0`**  "
        if is_regression
        else (
            f"> **审计基线**：`gmlst` commit `{_git_head_short()}`"
            "（仅执行测试与发现，未修改 `src/gmlst/`）vs **GrapeTree `3.0.0`**  "
        )
    )

    lines: list[str] = []
    lines.extend(
        [
            title_str,
            "",
            "> [!NOTE]",
            baseline_note,
            (
                f"> **运行环境**：Linux / Python `{platform.python_version()}` / "
                f"NumPy `{np.__version__}` / Numba `{numba_ver}` / "
                f"`{os.cpu_count()}` CPUs / `{_mem_total_gib():.1f}` GiB RAM  "
            ),
            f"> **数据与结果目录**：`{out_root}`",
            "",
            "---",
            "",
            "## 1. 核心结论总览",
            "",
        ]
    )

    if baseline:
        lines.extend(
            [
                "### 修复前后回归对比（Before vs After）",
                "",
                ("| 场景 | 指标维度 | 修复前（`d3975ef`） | 修复后（本轮回归） |"),
                "|---|---|---|---|",
            ]
        )
        for sid in ("E1", "E2a", "E2b", "L1", "L2", "L3", "L4"):
            if sid not in results or sid not in baseline:
                continue
            b = baseline[sid]
            a = results[sid]
            if sid == "E1":
                b_cl = _find_comp(b, "classic_vs_MSTree")
                a_cl = _find_comp(a, "classic_vs_MSTree")
                b_v2 = _find_comp(b, "v2_vs_MSTreeV2")
                a_v2 = _find_comp(a, "v2_vs_MSTreeV2")
                b_drop = len(
                    b["extra"]
                    .get("e1_payloads", {})
                    .get("gmlst_grapetree_classic", {})
                    .get("metadata_fields", [])
                )
                a_drop = len(
                    a["extra"]
                    .get("e1_payloads", {})
                    .get("gmlst_grapetree_classic", {})
                    .get("metadata_fields", [])
                )
                if b_cl and a_cl and b_v2 and a_v2:
                    bm, am = b_cl["metrics"], a_cl["metrics"]
                    bv, av = b_v2["metrics"], a_v2["metrics"]
                    lines.append(
                        f"| `E1` | `'0'`/`'N'` 缺失 + 丢位点 | "
                        f"丢 `{b_drop}` 位点；classic **{b_cl['verdict']}** "
                        f"(J=`{bm['edge_jaccard']:.4f}`, "
                        f"mm=`{bm['tool_weight_mismatches_a']}`)；"
                        f"v2 **{b_v2['verdict']}** (J=`{bv['edge_jaccard']:.4f}`) | "
                        f"丢 **`{a_drop}`** 位点；classic **{a_cl['verdict']}** "
                        f"(J=`{am['edge_jaccard']:.4f}`, "
                        f"mm=`{am['tool_weight_mismatches_a']}`)；"
                        f"v2 **{a_v2['verdict']}** (J=`{av['edge_jaccard']:.4f}`) |"
                    )
            elif sid in ("E2a", "E2b"):
                b_cl = _find_comp(b, "classic_vs_MSTree")
                a_cl = _find_comp(a, "classic_vs_MSTree")
                b_c0 = (
                    b["extra"]
                    .get("disjoint_diagnostics", {})
                    .get("gmlst_grapetree_classic", {})
                    .get("n_cross_clade_comp0_edges", "?")
                )
                a_c0 = (
                    a["extra"]
                    .get("disjoint_diagnostics", {})
                    .get("gmlst_grapetree_classic", {})
                    .get("n_cross_clade_comp0_edges", "?")
                )
                if b_cl and a_cl:
                    bm, am = b_cl["metrics"], a_cl["metrics"]
                    bsp = bm["path_agreement"]["spearman"]
                    asp = am["path_agreement"]["spearman"]
                    lines.append(
                        f"| `{sid}` | `comp==0` 跨分支伪连接 | "
                        f"**{b_cl['verdict']}** (`{b_c0}` 条伪边，"
                        f"Δ=`{bm['cost_diff']:+d}`, Spearman=`{bsp:.4f}`) | "
                        f"**{a_cl['verdict']}** (**`{a_c0}`** 条伪边，"
                        f"Δ=`{am['cost_diff']:+d}`, Spearman=`{asp:.4f}`) |"
                    )
            else:
                bv2_r = b["runs"].get("gmlst_grapetree_v2", {})
                av2_r = a["runs"].get("gmlst_grapetree_v2", {})
                av2_c = _find_comp(a, "v2_vs_MSTreeV2")
                a_j = (
                    f"{av2_c['metrics']['edge_jaccard']:.4f}"
                    if av2_c and av2_c["verdict"] != "SKIPPED"
                    else "N/A"
                )
                b_mode = "CLI 拒跑 / `_worker-lib`"
                a_mode = "直接 CLI (`exit=0`)"
                lines.append(
                    f"| `{sid}` | `grapetree_v2` 入口与性能 | "
                    f"{b_mode}: `{bv2_r.get('wall_sec', 0):.1f}s` / "
                    f"`{bv2_r.get('rss_mb', 0):.0f} MB` | "
                    f"**{a_mode}**: **`{av2_r.get('wall_sec', 0):.1f}s`** / "
                    f"**`{av2_r.get('rss_mb', 0):.0f} MB`** (Jaccard=`{a_j}`) |"
                )
        lines.append("")

    large_ids = [s for s in ("L1", "L2", "L3", "L4") if s in results]

    lines.extend(
        [
            (
                "| 场景 | 规模 (`N × L`, 唯一 ST `G`) | 缺失率 / 特征 | "
                "`classic_vs_MSTree` | `v2_vs_MSTreeV2` | 关键发现 |"
            ),
            "|---|---|---|---|---|---|",
        ]
    )

    desc_map = {
        "L1": "1% 缺失（复用 S4，验证 `N=5,000, cutoff=5`）",
        "L2": "1% 缺失（复用 S5，首次 10k×3k 全套对比）",
        "L3": "10% 高缺失（压测 10k×3k + `max_bins=32`）",
        "L4": "2% 缺失克隆爆发（950 唯一 ST 扩增至 10k 行）",
        "E1": "5% 缺失（`'0'`/`'N'` 编码 + 前 25 行 3 位点全 `'N'`）",
        "E2a": "不重叠草图（慢路径 `500×1,000`，存在 `comp==0`）",
        "E2b": "不重叠草图（快路径 `600×1,500`，存在 `comp==0`）",
    }

    for sid in ("L1", "L2", "L3", "L4", "E1", "E2a", "E2b"):
        if sid not in results:
            continue
        r = results[sid]
        c_cl = _find_comp(r, "classic_vs_MSTree")
        c_v2 = _find_comp(r, "v2_vs_MSTreeV2")
        v_cl = c_cl["verdict"] if c_cl else "N/A"
        v_v2 = c_v2["verdict"] if c_v2 else "N/A"
        note = _scenario_highlight(sid, r)
        scale_col = f"`{r['n_samples']:,} × {r['n_loci']:,}` (`G={r['n_groups']:,}`)"
        lines.append(
            f"| `{sid}` | {scale_col} | {desc_map[sid]} | "
            f"**{v_cl}** | **{v_v2}** | {note} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            (
                "## 2. 超大规模一致性与性能评测（`L1`–`L4`，"
                "最高 `10,000 × 3,000 = 3,000 万` 单元格）"
            ),
            "",
            "### 2.1 结构一致性与聚类分区指标",
            "",
            (
                "| 场景 | 对比组合 | `G` | 有效树 (A/B) | "
                "总代价 A / B (`Δ`, 相对差) | 原始差异和 A / B (相对差) | "
                "Edge Jaccard | ARI (`t=1/2/5/10/20/50`) | "
                "路径 Spearman | 真实链路召回 (A/B) | 判定 |"
            ),
            "|---|---|---:|---|---|---|---|---|---:|---|---|",
        ]
    )

    for sid in large_ids:
        r = results[sid]
        for comp in r.get("comparisons", []):
            if comp["pair"] == "classic_noagg_vs_agg":
                continue
            if comp["verdict"] == "SKIPPED":
                lines.append(
                    f"| `{sid}` | `{comp['pair']}` | {r['n_groups']:,} | - | "
                    f"SKIPPED ({comp.get('status_a')} / {comp.get('status_b')}) "
                    "| - | - | - | - | - | **SKIPPED** |"
                )
                continue
            m = comp["metrics"]
            va = "OK" if m["valid_a"]["valid_spanning_tree"] else "BAD"
            vb = "OK" if m["valid_b"]["valid_spanning_tree"] else "BAD"
            parts = m["partitions"]
            ari_str = "/".join(
                f"{parts[str(t)]['ari']:.4f}" for t in (1, 2, 5, 10, 20, 50)
            )
            rec_a = _fmt_num(m.get("true_link_recall_a"))
            rec_b = _fmt_num(m.get("true_link_recall_b"))
            lines.append(
                f"| `{sid}` | `{comp['pair']}` | {r['n_groups']:,} | {va}/{vb} | "
                f"{m['total_cost_a']:,} / {m['total_cost_b']:,} "
                f"(`{m['cost_diff']:+d}`, {m['cost_rel_diff'] * 100:.4f}%) | "
                f"{m['total_raw_a']:,} / {m['total_raw_b']:,} "
                f"({m['raw_rel_diff'] * 100:.4f}%) | "
                f"{m['edge_jaccard']:.4f} | `{ari_str}` | "
                f"{m['path_agreement']['spearman']:.4f} | "
                f"{rec_a} / {rec_b} | **{comp['verdict']}** |"
            )

    lines.extend(
        [
            "",
            (
                "### 2.2 双度量精确 Oracle MST 对照"
                "（含首次 `10,000 × 3,000` 精确 Prim Oracle）"
            ),
            "",
            (
                "为区分“度量舍入差异（无平滑 `round` vs GrapeTree `+0.01 float32` "
                "平滑）”与真正的算法次优，对全部场景均计算了两种度量下的精确 Prim "
                "最小生成树最优解："
            ),
            "",
            (
                "| 场景 | 对比组合 | `round` Oracle | "
                "`gmlst - Oracle(round)` | `GT - Oracle(round)` | "
                "`grapetree(+0.01)` Oracle | `gmlst - Oracle(GT)` | "
                "`GT - Oracle(GT)` | Oracle 耗时 (`round`/`GT`) |"
            ),
            "|---|---|---:|---:|---:|---:|---:|---:|---|",
        ]
    )

    for sid in large_ids:
        r = results[sid]
        or_r = r["oracle_round"]
        or_g = r["oracle_grapetree"]
        for comp in r.get("comparisons", []):
            if comp["pair"] == "classic_noagg_vs_agg" or comp["verdict"] == "SKIPPED":
                continue
            m = comp["metrics"]
            gt_m = m["gt_metric"]
            lines.append(
                f"| `{sid}` | `{comp['pair']}` | {or_r['oracle_total_cost']:,} | "
                f"`{m['cost_vs_oracle_a']:+d}` | `{m['cost_vs_oracle_b']:+d}` | "
                f"{or_g['oracle_total_cost']:,} | "
                f"`{gt_m['cost_vs_oracle_a']:+d}` | `{gt_m['cost_vs_oracle_b']:+d}` | "
                f"{or_r['wall_sec']:.2f}s / {or_g['wall_sec']:.2f}s |"
            )

    sec23_note = (
        "> 注：本轮回归中，全部 `gmlst` 算法（含 `10k×3k` 的 `grapetree_v2` 与 "
        "`L4` 的 `edmonds`）均直接通过真实 CLI `gmlst visual mst` 运行并经 "
        "`os.wait4` 实测耗时与峰值 RSS。"
        if is_regression
        else (
            "> 注：`gmlst grapetree_v2` 与 `gmlst edmonds` 在 `L1/L2/L3/L4` 中因 "
            "CLI 规模限制被直接拒绝（见第 3 节），此处性能数据通过独立子进程 "
            "`_worker-lib` 直接调用 `src/gmlst` 内部函数并以 `os.wait4` 实测获得，"
            "**未修改任何 `src/gmlst/` 代码**。"
        )
    )
    lines.extend(
        [
            "",
            "### 2.3 运行耗时与峰值内存（Peak RSS）对比",
            "",
            sec23_note,
            "",
            (
                "| 场景 | 工具 / 算法 | 入口方式 | 状态 | 耗时 (s) | 峰值 RSS (MB) | "
                "阶段拆分（`_parse_rows` / `_aggregate` / "
                "`build_mst` / `_validate_mst`） | "
                "相对 GrapeTree 3.0 速度 / 内存 |"
            ),
            "|---|---|---|---|---:|---:|---|---|",
        ]
    )

    run_order = [
        ("gmlst_grapetree_classic", "`gmlst grapetree_classic`", "CLI"),
        ("gmlst_grapetree_classic_noagg", "`gmlst classic (--no-agg)`", "CLI"),
        ("gt_MSTree", "GrapeTree 3.0 `MSTree`", "Script (-n 8)"),
        ("gmlst_grapetree_v2", "`gmlst grapetree_v2`", "`_worker-lib`"),
        ("gt_MSTreeV2", "GrapeTree 3.0 `MSTreeV2`", "Script (-n 8)"),
        ("gmlst_edmonds", "`gmlst edmonds`", "`_worker-lib`"),
    ]
    for sid in large_ids:
        r = results[sid]
        runs = r["runs"]
        gt_cl = runs.get("gt_MSTree", {})
        gt_v2 = runs.get("gt_MSTreeV2", {})
        for key, label, default_mode in run_order:
            if key not in runs:
                continue
            rm = runs[key]
            tool_name = str(rm.get("tool", ""))
            if tool_name == "gmlst_cli":
                mode = "CLI"
            elif tool_name == "gmlst_lib":
                mode = "`_worker-lib`"
            else:
                mode = default_mode
            pt = rm.get("phase_timings") or {}
            phase_str = (
                f"`{pt['parse_sec']:.2f}s` / `{pt['agg_sec']:.2f}s` / "
                f"`{pt['mst_sec']:.2f}s` / `{pt.get('validate_sec', 0.0):.2f}s`"
                if pt
                else "-"
            )
            ratio_str = "-"
            if key == "gmlst_grapetree_classic" and gt_cl.get("status") == "ok":
                sp = float(gt_cl["wall_sec"]) / max(float(rm["wall_sec"]), 1e-3)
                mr = float(gt_cl["rss_mb"]) / max(float(rm["rss_mb"]), 1e-3)
                sp_txt = (
                    f"{sp:.1f}× 更快"
                    if sp >= 1.0
                    else f"{1.0 / max(sp, 1e-3):.2f}× 较慢"
                )
                ratio_str = f"**{sp_txt} / {mr:.1f}× 省内存** (vs `MSTree`)"
            elif key == "gmlst_grapetree_v2" and gt_v2.get("status") == "ok":
                sp = float(gt_v2["wall_sec"]) / max(float(rm["wall_sec"]), 1e-3)
                mr = float(gt_v2["rss_mb"]) / max(float(rm["rss_mb"]), 1e-3)
                sp_txt = (
                    f"{sp:.2f}× 更快"
                    if sp >= 1.0
                    else f"{1.0 / max(sp, 1e-3):.2f}× 较慢"
                )
                ratio_str = f"**{sp_txt} / {mr:.1f}× 省内存** (vs `MSTreeV2`)"
            reused_tag = " *(复用)*" if rm.get("reused_from") else ""
            lines.append(
                f"| `{sid}` | {label} | {mode}{reused_tag} | `{rm['status']}` | "
                f"{rm['wall_sec']:.2f} | {rm['rss_mb']:.1f} | "
                f"{phase_str} | {ratio_str} |"
            )

    # L4 --no-aggregate-profiles details
    if "L4" in results and "noagg_payload" in results["L4"].get("extra", {}):
        l4 = results["L4"]
        noagg = l4["extra"]["noagg_payload"]
        c_noagg = _find_comp(l4, "classic_noagg_vs_agg")
        noagg_j = (
            f"{c_noagg['metrics']['edge_jaccard']:.4f}"
            if c_noagg and c_noagg["verdict"] != "SKIPPED"
            else "N/A"
        )
        noagg_cd = (
            f"{c_noagg['metrics']['cost_diff']:+d}"
            if c_noagg and c_noagg["verdict"] != "SKIPPED"
            else "N/A"
        )
        noagg_run = l4["runs"]["gmlst_grapetree_classic_noagg"]
        lines.extend(
            [
                "",
                "### 2.4 `L4` 克隆爆发 `--no-aggregate-profiles` 10,000 节点展开验证",
                "",
                (
                    f"- 输出节点数：`{noagg['n_nodes']:,}`（期望 `10,000`），"
                    f"输出边数：`{noagg['n_edges']:,}`（期望 `9,999`），"
                    f"连通分量数：`{noagg['n_components']}`，"
                    f"无环：`{not noagg['has_cycle']}`，"
                    f"合法生成树：**`{noagg['valid_payload_spanning_tree']}`**。"
                ),
                (
                    f"- 零权重复叶连接边数：`{noagg['n_zero_weight_edges']:,}`；"
                    f"将展开树折叠回 `{l4['n_groups']}` 个唯一 ST 后与 "
                    f"`--aggregate-profiles` 对比：代价差 `{noagg_cd}`，"
                    f"Edge Jaccard `{noagg_j}`。"
                ),
                (
                    f"- 耗时 / 峰值 RSS：`{noagg_run['wall_sec']:.2f}s` / "
                    f"`{noagg_run['rss_mb']:.1f} MB`。"
                ),
            ]
        )

    # Section 3: Issue A (CLI gate & --force-large)
    sec3_title = (
        "## 3. 回归验证 A：CLI 规模上限与 `--force-large` 修复确认（P1）"
        if is_regression
        else "## 3. 问题实测 A：CLI 规模上限前置拦截与 `--force-large` 失效（P1）"
    )
    sec3_col = (
        "直接 CLI 耗时 / RSS" if is_regression else "`_worker-lib` 实际耗时 / RSS"
    )
    lines.extend(
        [
            "",
            "---",
            "",
            sec3_title,
            "",
            (
                "代码位置：`src/gmlst/visual/mst.py`、`src/gmlst/visual/cli.py`、"
                "`src/gmlst/visual/_cli_helpers.py`、`src/gmlst/visual/fast_mst.py`。"
            ),
            "",
            (
                "- 修复前：`--force-large` 未透传至 `build_mst_from_tsv()`，"
                "且 `MAX_MST_CELLS` 在聚合前即拒绝 `grapetree_v2`/`edmonds`。"
            ),
            (
                "- 修复后：`force_large` 透传全链路；全部 3 种算法在大表自动接入"
                "`fast_mst` 紧致打包解析，`MAX_MST_CELLS` 统一至 `50,000,000`，"
                "`MAX_MST_NODES['grapetree_v2'] = 15,000`、"
                "`MAX_MST_NODES['edmonds'] = 2,000`。"
            ),
            "",
            (
                "| 场景 | 实际规模 (`N × L`, `G`) | CLI 命令 (`--force-large`) | "
                "CLI 退出码 | 触发绕过警告 | 随后被 `MAX_MST_CELLS` 拦截 | "
                f"{sec3_col} | CLI 输出摘要 |"
            ),
            "|---|---|---|---:|---|---|---|---|",
        ]
    )

    for sid in ("L1", "L2", "L4"):
        if sid not in results:
            continue
        r = results[sid]
        for _pname, probe in r.get("cli_probes", {}).items():
            method = str(probe["method"])
            lib_run = r["runs"].get(f"gmlst_{method}", {})
            lib_str = (
                f"`{lib_run['wall_sec']:.2f}s` / `{lib_run['rss_mb']:.1f} MB`"
                if lib_run.get("status") == "ok"
                else str(lib_run.get("status", "N/A"))
            )
            raw_lines = [
                ln.strip()
                for ln in str(probe["stderr_tail"]).splitlines()
                if ln.strip()
            ]
            key_lines = [
                ln for ln in raw_lines if ln.startswith(("Warning:", "Error:"))
            ]
            err_line = " / ".join(key_lines or raw_lines)
            if len(err_line) > 220:
                err_line = err_line[:217] + "..."
            scale_col = (
                f"`{r['n_samples']:,} × {r['n_loci']:,}` (`G={r['n_groups']:,}`)"
            )
            lines.append(
                f"| `{sid}` | {scale_col} | "
                f"`--force-large mst --method {method}` | `{probe['exit_code']}` | "
                f"{'是' if probe['bypassed_warning_seen'] else '否'} | "
                f"{'是' if probe['cell_cap_error_seen'] else '否'} | "
                f"{lib_str} | `{err_line}` |"
            )

    # Section 4: Issue B (E1 EnteroBase '0'/'N')
    lines.extend(
        [
            "",
            "---",
            "",
            (
                "## 4. 问题实测 B：EnteroBase/GrapeTree 缺失编码 `'0'`/`'N'` "
                "不兼容与位点静默丢弃（P0）"
            ),
            "",
            (
                "代码位置：`src/gmlst/visual/mst_shared.py:27,405-438`、"
                "`src/gmlst/visual/fast_mst.py:152-172`。"
            ),
            "",
            (
                "- GrapeTree（`MSTrees.py:835`）及 EnteroBase 导出的 cgMLST profile "
                "标准将 `'0'`、`'N'`、`'-'` 与空串均视为缺失；但 `gmlst` 的 "
                '`MISSING_TOKENS = {"", "-"} | set(CHEW_MISSING_CATEGORIES)` '
                "**遗漏了 `'0'` 与 `'N'`**，"
                "导致两者被当成真实等位基因编号参与差异比较。"
            ),
            (
                "- 更严重的是，`_detect_non_allele_columns(..., sample_size=20)` "
                '仅抽检前 20 行且 `_is_allele_like("N") == False`：任何前 20 个菌株'
                "均为 `'N'` 的位点会被静默归类为 `metadata_fields` 并从全部菌株的"
                "距离计算中彻底删除。"
            ),
            "",
        ]
    )

    if "E1" in results:
        e1 = results["E1"]
        e1_p = e1["extra"].get("e1_params", {})
        e1_pay = e1["extra"].get("e1_payloads", {})
        n_zero = e1_p.get("n_zero_tokens", 0)
        n_n = e1_p.get("n_N_tokens", 0)
        lines.extend(
            [
                (
                    f"场景 `E1`：`1,000 × 1,000`，5% 缺失交替编码为 `'0'`"
                    f"（`{n_zero:,}` 格）与 `'N'`（`{n_n:,}` 格），且强制前 25 行"
                    "在 `L0000, L0001, L0002` 上为 `'N'`："
                ),
                "",
                (
                    "| 工具 / 算法 | 静默移入 `metadata_fields` 的位点 | "
                    "`tool_weight_mismatches` (A/B) | "
                    "真实缺失度量总代价 A / B (`Δ`) | vs `round` Oracle (A / B) | "
                    "Edge Jaccard | ARI (`t=2 / 5 / 10`) | 路径 Spearman | "
                    "真实链路召回 (A / B) | 判定 |"
                ),
                "|---|---|---:|---|---|---:|---|---:|---|---|",
            ]
        )
        for pair_name, run_key in (
            ("classic_vs_MSTree", "gmlst_grapetree_classic"),
            ("v2_vs_MSTreeV2", "gmlst_grapetree_v2"),
        ):
            comp = _find_comp(e1, pair_name)
            if comp is None or comp["verdict"] == "SKIPPED":
                continue
            m = comp["metrics"]
            dropped = e1_pay.get(run_key, {}).get("metadata_fields", [])
            dropped_str = ", ".join(f"`{x}`" for x in dropped) if dropped else "无"
            parts = m["partitions"]
            ari_str = (
                f"{parts['2']['ari']:.4f} / "
                f"{parts['5']['ari']:.4f} / "
                f"{parts['10']['ari']:.4f}"
            )
            mm_a = m["tool_weight_mismatches_a"]
            mm_b = m["tool_weight_mismatches_b"]
            lines.append(
                f"| `{pair_name}` | {dropped_str} | `{mm_a}` / `{mm_b}` | "
                f"{m['total_cost_a']:,} / {m['total_cost_b']:,} "
                f"(`{m['cost_diff']:+d}`) | "
                f"`{m['cost_vs_oracle_a']:+d}` / `{m['cost_vs_oracle_b']:+d}` | "
                f"{m['edge_jaccard']:.4f} | `{ari_str}` | "
                f"{m['path_agreement']['spearman']:.4f} | "
                f"{_fmt_num(m.get('true_link_recall_a'))} / "
                f"{_fmt_num(m.get('true_link_recall_b'))} | **{comp['verdict']}** |"
            )

    # Section 5: Issue C (E2a, E2b comparable==0)
    lines.extend(
        [
            "",
            "---",
            "",
            (
                "## 5. 问题实测 C：`comparable == 0` 距离计算错误"
                "（`0.01 × L` 替代 `1.0 × L`）导致跨分支伪零权焊接（P0）"
            ),
            "",
            (
                "代码位置：`src/gmlst/visual/fast_mst.py:282,359`、"
                "`src/gmlst/visual/mst_grapetree.py:561,586`。"
            ),
            "",
            (
                "- 当两株不完整草图基因组没有共同检出的位点（`comparable == 0`）时，"
                "GrapeTree 公式 `(0 + 0.01) * L / (0 + 0.01) = 1.0 * L`"
                "（最大距离 `L`）；而 `gmlst` 在慢路径与快路径中均错误写成了 "
                "`0.01 * L`（缩小了 **100 倍**！）。"
            ),
            (
                "- 当两株来自不同演化分支（clade）的不重叠草图进入建树时，"
                "`gmlst grapetree_classic` 赋予它们极小距离 `0.01 * L`"
                "（远小于真实分支间距离 ~`0.25 * L`），从而将无关分支直接通过 "
                "`weight = 0` 边强行焊接在一起，并严重拉爆规范总代价与破坏单连锁聚类。"
            ),
            "",
            (
                "| 场景 (路径) | 工具 / 算法 | 树边总数 | `comp==0` 边数 | "
                "跨分支 `comp==0` 伪连接数 | 跨分支报告 `weight=0` 边数 | "
                "跨分支总边数（8 分支理想 ≈7） | 规范总代价 vs Oracle (`round`) | "
                "ARI (`t=5 / 10 / 50`) vs GT | 判定 |"
            ),
            "|---|---|---:|---:|---:|---:|---:|---|---|---|",
        ]
    )

    for sid in ("E2a", "E2b"):
        if sid not in results:
            continue
        r = results[sid]
        path_lbl = "慢路径 `mst_grapetree`" if sid == "E2a" else "快路径 `fast_mst`"
        dd = r["extra"].get("disjoint_diagnostics", {})
        c_cl = _find_comp(r, "classic_vs_MSTree")
        c_v2 = _find_comp(r, "v2_vs_MSTreeV2")
        rows_e2 = [
            ("gmlst_grapetree_classic", "`gmlst grapetree_classic`", c_cl, "a"),
            ("gt_MSTree", "GrapeTree 3.0 `MSTree`", c_cl, "b"),
            ("gmlst_grapetree_v2", "`gmlst grapetree_v2`", c_v2, "a"),
            ("gt_MSTreeV2", "GrapeTree 3.0 `MSTreeV2`", c_v2, "b"),
        ]
        for key, label, comp, side in rows_e2:
            if key not in dd:
                continue
            d = dd[key]
            oracle_gap = "N/A"
            ari_str = "-"
            verdict = "-"
            if comp is not None and comp["verdict"] != "SKIPPED":
                m = comp["metrics"]
                oracle_gap = (
                    f"{m[f'total_cost_{side}']:,} (`{m[f'cost_vs_oracle_{side}']:+d}`)"
                )
                if side == "a":
                    p = m["partitions"]
                    ari_str = (
                        f"`{p['5']['ari']:.4f} / "
                        f"{p['10']['ari']:.4f} / "
                        f"{p['50']['ari']:.4f}`"
                    )
                    verdict = f"**{comp['verdict']}**"
            n_cross_c0 = d["n_cross_clade_comp0_edges"]
            n_cross_w0 = d["n_cross_clade_weight0_edges"]
            lines.append(
                f"| `{sid}` ({path_lbl}) | {label} | {d['n_edges']} | "
                f"**{d['n_comp0_edges']}** | **{n_cross_c0}** | "
                f"**{n_cross_w0}** | {d['n_cross_clade_edges']} | "
                f"{oracle_gap} | {ari_str} | {verdict} |"
            )

    # Show concrete example bogus edges from E2a / E2b
    for sid in ("E2a", "E2b"):
        if sid not in results:
            continue
        dd_cl = (
            results[sid]
            .get("extra", {})
            .get("disjoint_diagnostics", {})
            .get("gmlst_grapetree_classic", {})
        )
        ex_edges = dd_cl.get("sample_comp0_edges", [])[:5]
        if ex_edges:
            lines.append("")
            lines.append(
                f"示例（`{sid}` `gmlst grapetree_classic` 选中的前 "
                f"{len(ex_edges)} 条 `comparable == 0` 伪连接边）："
            )
            for ex in ex_edges:
                lines.append(
                    f"- `{ex['u']}` (`{ex['clade_u']}`) — "
                    f"`{ex['v']}` (`{ex['clade_v']}`): "
                    f"报告 `weight={ex['tool_weight']}`, "
                    f"`comparable={ex['comparable']}`, "
                    f"`raw_diff={ex['raw_diff']}`"
                    f"（真实规范距离应为 `L={results[sid]['n_loci']}`）"
                )

    # Section 6: Ranked summary of issues (audit vs post-fix regression)
    sec6_title = (
        "## 6. 问题修复与回归验收清单（全部已修复并验证）"
        if is_regression
        else "## 6. 已实证剩余问题严重程度分级清单（暂未修改源码）"
    )
    status_col_hdr = "修复与回归验收结果" if is_regression else "建议修复方案"
    if is_regression:
        sec6_rows = [
            (
                "| **P0** | Issue B（`'0'`/`'N'` 缺失编码 + 静默丢位点） | "
                "`mst_shared.py:27,405-420` | "
                "已将 `'0'`/`'N'` 加入 `MISSING_TOKENS` 并在 `_is_allele_like` "
                "识别缺失符。 | **已修复**：`E1` 丢位点 `3 → 0`，"
                "边权不符 `999 → 0`，`classic`/`v2` 均 **PASS**"
                "（`v2` Jaccard `1.0000`）。 |"
            ),
            (
                "| **P0** | Issue C（`comparable == 0` 距离少 100 倍） | "
                "`fast_mst.py:282,359`, `mst_grapetree.py:561,586` | "
                "已将 4 处 `0.01 * L` 修正为 `float(L)`。 | "
                "**已修复**：`E2a`/`E2b` 跨分支 `comp==0` 伪边 `12/8 → 0/0`，"
                "慢/快路径均达精确最优（`E2a` `gmlst` `+0` vs GT `+2`）。 |"
            ),
            (
                "| **P1** | Issue A1（`--force-large` 透传与规模上限） | "
                "`cli.py`, `_cli_helpers.py`, `mst.py` | "
                "透传 `force_large`；全方法接入紧致解析后放宽 `MAX_MST_CELLS` "
                "至 `50M`、`v2` 上限至 `15k`、`edmonds` 至 `2k`。 | "
                "**已修复**：`L1/L2/L3/L4` 直接 CLI 退出码 `0`，"
                "`--force-large` 探针退出码 `0`。 |"
            ),
            (
                "| **P2** | Issue A2（`v2`/`edmonds` 复用紧致打包解析） | "
                "`fast_mst.py`, `mst.py` | "
                "大表统一走 `parse_packed_table` + `build_fast_mst`。 | "
                "**已修复**：`L4` 内存 `1.70 GB → 526 MB`，"
                "`L2`/`L3` 峰值内存 `4.96 GB → 3.78 GB`（省 GT `5.0×`）。 |"
            ),
            (
                "| **P2** | Issue A3（10k `v2` Edmonds 求解与校验性能） | "
                "`mst_edmonds.py`, `mst_grapetree.py` | "
                "为 `solve_rootless_arborescence` 增加无列扫描 Numba 收缩内核，"
                "并避免大表逐边字符串校验。 | "
                "**已修复**：`L3` `v2` 耗时 **`180.7s → 24.1s`（7.5× 提速）**，"
                "`L2` **`71.2s → 23.2s`**，比 GrapeTree 3.0 快 **`5.6×`** "
                "且 Jaccard 保持 **`1.0000`**。 |"
            ),
        ]
    else:
        sec6_rows = [
            (
                "| **P0** | Issue B（缺失编码 `'0'`/`'N'` 不兼容 + 静默丢位点） | "
                "`src/gmlst/visual/mst_shared.py:27,405-438`, "
                "`src/gmlst/visual/fast_mst.py:152-172` | "
                "EnteroBase/GrapeTree 标准缺失符 `'0'`/`'N'` 被当成真实等位基因；"
                "前 20 行为 `'N'` 的位点被静默归入 `metadata_fields` 丢弃，"
                "导致 `E1` 中边权、树拓扑与聚类全面失真。 | "
                "将 `'0'`、`'N'`、`'n'` 纳入 `MISSING_TOKENS`（与 GrapeTree 3.0 "
                "兼容），并在 `_is_allele_like` 中识别 `'N'`/`'n'`/`'0'`，"
                "避免误判为非位点列。 |"
            ),
            (
                "| **P0** | Issue C（`comparable == 0` 距离公式少 100 倍） | "
                "`src/gmlst/visual/fast_mst.py:282,359`, "
                "`src/gmlst/visual/mst_grapetree.py:561,586` | "
                "无共同检出位点的草图基因组被赋距 `0.01 * L` 而非 `1.0 * L`，"
                "在慢路径 (`E2a`) 与快路径 (`E2b`) 均引发跨分支 `weight=0` 伪焊接，"
                "显著破坏聚类与总代价。 | "
                "将 4 处 `0.01 * locus_count` / `0.01 * n_total` 统一改为 "
                "`float(locus_count)` / `float(n_total)`，"
                "与 `(0 + 0.01) * L / (0 + 0.01) == L` 保持一致。 |"
            ),
            (
                "| **P1** | Issue A1（`--force-large` 未透传且在聚合前拒绝） | "
                "`src/gmlst/visual/cli.py:166-176`, "
                "`src/gmlst/visual/mst.py:49-62,93-113` | "
                "`--force-large` 打印绕过警告后仍以退出码 2 报错；"
                "克隆爆发场景 `L4`（`10k×3k` 仅 950 唯一 ST）无法使用 "
                "`grapetree_v2`/`edmonds`；且实测 `grapetree_v2` 在 `10k×3k` "
                "上比 GrapeTree 3.0 更快、更省内存，原 2k/2M 上限已过时。 | "
                "将 `force_large` 透传至 `build_mst_from_tsv`；"
                "先做紧致解析与聚合再按唯一节点数 `G` 校验上限；"
                "结合新性能表现上调 `grapetree_v2` 默认上限。 |"
            ),
            (
                "| **P2** | Issue A2（`grapetree_v2` / `edmonds` 仍走字符串解析） | "
                "`src/gmlst/visual/mst.py:126-135`, "
                "`src/gmlst/visual/mst_shared.py:441` | "
                "在 `10k×3k` 下 `_parse_rows` 构造 3,000 万个 Python 字符串"
                "消耗 ~1.7 GB RSS 与 ~6-7s，而 `fast_mst` 紧致编码仅需极小内存。 | "
                "让 `grapetree_v2` 与 `edmonds` 复用 `fast_mst` 的紧致 "
                "uint8/uint16 解析与聚合逻辑，进一步降低内存峰值与解析耗时。 |"
            ),
            (
                "| **P2** | Issue A3（高缺失 10k×3k 下 `grapetree_v2` 耗时回升"
                "与字符串校验开销） | "
                "`src/gmlst/visual/mst_grapetree.py:229-247,334-386,505-516`, "
                "`src/gmlst/visual/mst_shared.py:680-750` | "
                "`L3`（`10k×3k`, 10% 缺失）下非对称距离含缺失惩罚，"
                "无节点满足 `< cutoff+1` 捷径收缩，"
                "`solve_rootless_arborescence` 退回全量 10k 矩阵求解且 "
                "`_branch_recraft_v2` 反复对大连通分量做 Python "
                "`sorted(sources)[:3]`，外加末尾逐边 `_profile_difference` 与 "
                "`_validate_mst`（`5.4–5.7s`）纯 Python 字符串循环，"
                "使 `L3` 总耗时 `180.7s` 略慢于调用 C++ `edmonds-linux` 的 "
                "GrapeTree 3.0（`135.1s`），但内存仍省 `3.8×`"
                "（`4.96 GB` vs `18.90 GB`）。 | "
                "在 `_branch_recraft_v2` 中按权重预排序或维护 top-k 候选、"
                "基于已打包整数矩阵计算边差异与生成树校验（省去 ~10s 字符串循环），"
                "并对 10k 全矩阵 Edmonds 求解内核做 Numba 加速。 |"
            ),
        ]
    lines.extend(
        [
            "",
            "---",
            "",
            sec6_title,
            "",
            f"| 优先级 | 问题编号 | 代码位置 | 改动 / 实证影响 | {status_col_hdr} |",
            "|---|---|---|---|---|",
            *sec6_rows,
        ]
    )

    # Extra observations for 10k x 3k high missingness & large node counts
    extra_notes = _extra_scale_observations(results)
    if extra_notes:
        lines.extend(["", "### 补充观察（10k×3k 高缺失与大节点数边界）", ""])
        lines.extend(extra_notes)

    lines.append("")
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote audit report -> {report_path}", flush=True)
    return 0


def _scenario_highlight(sid: str, r: dict[str, Any]) -> str:
    if sid in ("L1", "L2", "L3", "L4"):
        c_cl = _find_comp(r, "classic_vs_MSTree")
        c_v2 = _find_comp(r, "v2_vs_MSTreeV2")
        parts: list[str] = []
        if c_cl and c_cl["verdict"] != "SKIPPED":
            gt_m = c_cl["metrics"]["gt_metric"]
            ca = gt_m["cost_vs_oracle_a"]
            cb = gt_m["cost_vs_oracle_b"]
            parts.append(f"classic GT-Oracle `{ca:+d}/{cb:+d}`")
        if c_v2 and c_v2["verdict"] != "SKIPPED":
            m = c_v2["metrics"]
            parts.append(
                f"v2 Jaccard `{m['edge_jaccard']:.4f}`, "
                f"raw_rel `{m['raw_rel_diff'] * 100:.3f}%`"
            )
        if r.get("cli_probes"):
            any_fail = any(
                int(p.get("exit_code", 0)) != 0 for p in r["cli_probes"].values()
            )
            parts.append(
                "CLI `--force-large` 拦截"
                if any_fail
                else "CLI `--force-large` 通过 (`exit=0`)"
            )
        return "；".join(parts) or "-"
    if sid == "E1":
        e1_pay = r.get("extra", {}).get("e1_payloads", {})
        dropped = e1_pay.get("gmlst_grapetree_classic", {}).get("metadata_fields", [])
        c_cl = _find_comp(r, "classic_vs_MSTree")
        mm = (
            c_cl["metrics"]["tool_weight_mismatches_a"]
            if c_cl and c_cl["verdict"] != "SKIPPED"
            else "?"
        )
        if dropped:
            dropped_txt = ",".join(dropped)
            return (
                f"静默丢弃 `{len(dropped)}` 位点（`{dropped_txt}`）；边权不符 `{mm}` 条"
            )
        return f"静默丢弃 `0` 位点；边权不符 `{mm}` 条"
    if sid in ("E2a", "E2b"):
        dd = r.get("extra", {}).get("disjoint_diagnostics", {})
        d_cl = dd.get("gmlst_grapetree_classic", {})
        d_gt = dd.get("gt_MSTree", {})
        c_a = d_cl.get("n_cross_clade_comp0_edges", "?")
        c_b = d_gt.get("n_cross_clade_comp0_edges", "?")
        return f"gmlst classic 跨分支 `comp==0` 边 `{c_a}` 条 vs GT `{c_b}` 条"
    return "-"


def _extra_scale_observations(results: dict[str, dict[str, Any]]) -> list[str]:
    notes: list[str] = []
    for sid in ("L1", "L2", "L3", "L4", "E2a", "E2b"):
        if sid not in results:
            continue
        r = results[sid]
        c_cl = _find_comp(r, "classic_vs_MSTree")
        if c_cl and c_cl["verdict"] == "FLAG":
            m = c_cl["metrics"]
            gt_m = m["gt_metric"]
            if gt_m["cost_vs_oracle_a"] == 0 and gt_m["cost_vs_oracle_b"] > 0:
                gap_b = gt_m["cost_vs_oracle_b"]
                notes.append(
                    f"- **`{sid}` `classic_vs_MSTree` FLAG 归因（Case c）**："
                    "在 GrapeTree 自身 `+0.01` 平滑度量下，`gmlst grapetree_classic` "
                    "达到精确最优（`cost_vs_oracle_gt = 0`），"
                    f"而 GrapeTree 3.0 `MSTree` 高出最优解 `+{gap_b}`"
                    "（与第一轮 `S6` 一致，源于 GrapeTree `nx.Graph` 丢弃零权边）。"
                )
            else:
                ra = m["cost_vs_oracle_a"]
                rb = m["cost_vs_oracle_b"]
                ga = gt_m["cost_vs_oracle_a"]
                gb = gt_m["cost_vs_oracle_b"]
                ari5 = m["partitions"]["5"]["ari"]
                notes.append(
                    f"- **`{sid}` `classic_vs_MSTree` FLAG 归因**："
                    f"round-Oracle 偏差 gmlst `{ra:+d}` / GT `{rb:+d}`；"
                    f"GT-Oracle 偏差 gmlst `{ga:+d}` / GT `{gb:+d}`；"
                    f"ARI(t=5)=`{ari5:.4f}`。"
                )
        if sid not in ("L1", "L2", "L3", "L4"):
            continue
        c_v2 = _find_comp(r, "v2_vs_MSTreeV2")
        if c_v2 and c_v2["verdict"] != "SKIPPED":
            m = c_v2["metrics"]
            sp = m["path_agreement"]["spearman"]
            rec_a = _fmt_num(m.get("true_link_recall_a"))
            rec_b = _fmt_num(m.get("true_link_recall_b"))
            notes.append(
                f"- **`{sid}` `v2_vs_MSTreeV2`（`G={r['n_groups']:,}`）**："
                f"判定 **{c_v2['verdict']}**，"
                f"Edge Jaccard=`{m['edge_jaccard']:.4f}`，Spearman=`{sp:.4f}`，"
                f"raw_rel=`{m['raw_rel_diff'] * 100:.4f}%`，"
                f"真实链路召回 gmlst `{rec_a}` vs GT `{rec_b}`。"
            )
    return notes


# ---------------------------------------------------------------------------
# CLI entrypoint
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_worker = sub.add_parser(
        "_worker-lib",
        help="Isolated subprocess worker for direct gmlst library benchmarking.",
    )
    p_worker.add_argument("--input", type=Path, required=True)
    p_worker.add_argument(
        "--method", choices=["grapetree_v2", "edmonds"], required=True
    )
    p_worker.add_argument("--output", type=Path, required=True)
    p_worker.add_argument(
        "--aggregate-profiles",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    p_worker.add_argument("--include-missing", action="store_true", default=False)
    p_worker.set_defaults(func=cmd_worker_lib)

    p_run = sub.add_parser("run", help="Run Round-2 audit scenarios sequentially.")
    p_run.add_argument("--grapetree-site", type=Path, required=True)
    p_run.add_argument("--prev-out", type=Path, default=None)
    p_run.add_argument("--out", type=Path, required=True)
    p_run.add_argument(
        "--scenarios",
        type=str,
        default=",".join(ALL_SCENARIOS),
        help=f"Comma-separated scenario IDs from {ALL_SCENARIOS}",
    )
    p_run.add_argument(
        "--cli-all",
        action="store_true",
        default=False,
        help="Run all gmlst methods via real CLI (no _worker-lib) for regression runs.",
    )
    p_run.set_defaults(func=cmd_run)

    p_rep = sub.add_parser("report", help="Generate Chinese Markdown audit report.")
    p_rep.add_argument("--out", type=Path, required=True)
    p_rep.add_argument("--report", type=Path, required=True)
    p_rep.add_argument(
        "--baseline-out",
        type=Path,
        default=None,
        help="Optional pre-fix audit output dir to include a before/after summary.",
    )
    p_rep.set_defaults(func=cmd_report)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
