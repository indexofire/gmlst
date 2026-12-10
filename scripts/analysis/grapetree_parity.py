#!/usr/bin/env python3
"""Orchestrator for large-scale parity tests of gmlst vs GrapeTree."""

from __future__ import annotations

import argparse
import csv
import json
import os
import resource
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from gen_tree_profiles import simulate_profiles, write_dataset
from grapetree_parity_svg import render_comparison_svg
from grapetree_parity_trees import (
    PARTITION_THRESHOLDS,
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

REPO_ROOT = Path(__file__).resolve().parents[2]
GMLST_PYTHON = REPO_ROOT / ".pixi" / "envs" / "default" / "bin" / "python"

GMLST_CAPS: dict[str, tuple[int, int]] = {
    "edmonds": (1000, 1_000_000),
    "grapetree_v2": (2000, 2_000_000),
    "grapetree_classic": (15_000, 50_000_000),
}


@dataclass(frozen=True)
class ScenarioSpec:
    """One simulated scale/structure parity test scenario."""

    scenario_id: str
    n_samples: int
    n_loci: int
    missing: float
    mut_rate: float
    hidden_frac: float
    seeds: tuple[int, ...]
    gmlst_methods: tuple[str, ...]
    grapetree_methods: tuple[str, ...]
    timeout_sec: int


SCENARIOS: dict[str, ScenarioSpec] = {
    "S1": ScenarioSpec(
        "S1",
        500,
        500,
        0.0,
        3.0,
        0.3,
        (1, 2, 3),
        ("grapetree_classic", "grapetree_v2", "edmonds"),
        ("MSTree", "MSTreeV2"),
        600,
    ),
    "S2": ScenarioSpec(
        "S2",
        1000,
        1000,
        0.01,
        4.0,
        0.3,
        (1, 2),
        ("grapetree_classic", "grapetree_v2", "edmonds"),
        ("MSTree", "MSTreeV2"),
        900,
    ),
    "S3": ScenarioSpec(
        "S3",
        2000,
        1000,
        0.03,
        5.0,
        0.3,
        (1, 2),
        ("grapetree_classic", "grapetree_v2"),
        ("MSTree", "MSTreeV2"),
        1800,
    ),
    "S6": ScenarioSpec(
        "S6",
        1500,
        1000,
        0.10,
        1.0,
        0.3,
        (1, 2),
        ("grapetree_classic", "grapetree_v2"),
        ("MSTree", "MSTreeV2"),
        1800,
    ),
    "S4": ScenarioSpec(
        "S4",
        5000,
        2000,
        0.01,
        5.0,
        0.3,
        (1,),
        ("grapetree_classic",),
        ("MSTree", "MSTreeV2"),
        3600,
    ),
    "S5": ScenarioSpec(
        "S5",
        10000,
        3000,
        0.01,
        5.0,
        0.3,
        (1,),
        ("grapetree_classic",),
        ("MSTreeV2",),
        5400,
    ),
}


def _check_grapetree_env(site_dir: Path, cmd_mode: str = "script") -> Path:
    mstrees_py = site_dir / "grapetree" / "module" / "MSTrees.py"
    edmonds_bin = site_dir / "grapetree" / "binaries" / "edmonds-linux"
    if not mstrees_py.is_file():
        raise FileNotFoundError(
            f"GrapeTree MSTrees.py not found at {mstrees_py} (mode={cmd_mode})"
        )
    if not edmonds_bin.is_file() or not os.access(edmonds_bin, os.X_OK):
        print(
            f"[info] GrapeTree edmonds-linux not executable at {edmonds_bin}; "
            "relying on GrapeTree built-in solver/fallback.",
            flush=True,
        )
    return mstrees_py


def _run_subprocess_measured(
    cmd: list[str],
    *,
    cwd: Path,
    env: dict[str, str],
    stdout_path: Path,
    stderr_path: Path,
    timeout_sec: int,
) -> dict[str, object]:
    """Run *cmd* with wall-time and peak RSS measurement via ``os.wait4``."""
    stdout_path.parent.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    with (
        stdout_path.open("wb") as out_fh,
        stderr_path.open("wb") as err_fh,
    ):
        proc = subprocess.Popen(
            cmd,
            cwd=str(cwd),
            env=env,
            stdout=out_fh,
            stderr=err_fh,
        )
        deadline = started + timeout_sec
        sleep_step = 0.005
        rusage: resource.struct_rusage | None = None
        exit_status = 0
        timed_out = False

        while True:
            pid, status_code, ru = os.wait4(proc.pid, os.WNOHANG)
            if pid == proc.pid:
                rusage = ru
                exit_status = status_code
                break
            now = time.perf_counter()
            if now >= deadline:
                timed_out = True
                proc.kill()
                _, status_code, ru = os.wait4(proc.pid, 0)
                rusage = ru
                exit_status = status_code
                break
            time.sleep(min(sleep_step, max(0.001, deadline - now)))
            sleep_step = min(0.05, sleep_step * 1.5)

    elapsed = round(time.perf_counter() - started, 3)
    rss_mb = round((rusage.ru_maxrss / 1024.0) if rusage is not None else 0.0, 2)

    if timed_out:
        return {
            "status": "timeout",
            "wall_sec": elapsed,
            "rss_mb": rss_mb,
            "error": f"Exceeded timeout of {timeout_sec}s",
        }

    returncode = os.waitstatus_to_exitcode(exit_status)
    if returncode != 0:
        err_tail = stderr_path.read_text(encoding="utf-8", errors="replace")[-1000:]
        return {
            "status": f"error(exit={returncode})",
            "wall_sec": elapsed,
            "rss_mb": rss_mb,
            "error": err_tail.strip(),
        }

    return {
        "status": "ok",
        "wall_sec": elapsed,
        "rss_mb": rss_mb,
        "error": "",
    }


def _run_gmlst_method(
    *,
    method: str,
    tsv_path: Path,
    run_dir: Path,
    n_samples: int,
    n_loci: int,
    timeout_sec: int,
    edmonds_timeout: int | None = None,
    v2_timeout: int | None = None,
) -> dict[str, object]:
    meta_path = run_dir / "run_meta.json"
    out_json = run_dir / "mst.json"
    if meta_path.is_file():
        cached = json.loads(meta_path.read_text(encoding="utf-8"))
        if cached.get("status") == "ok" and out_json.is_file():
            return cached
        status = str(cached.get("status", ""))
        if (
            status.startswith("skipped")
            or status == "timeout"
            or status.startswith("error")
        ):
            return cached

    max_nodes, max_cells = GMLST_CAPS[method]
    cells = n_samples * n_loci
    if n_samples > max_nodes or cells > max_cells:
        meta = {
            "tool": "gmlst",
            "method": method,
            "status": (
                f"skipped(gmlst cap: n={n_samples}>{max_nodes} "
                f"or cells={cells}>{max_cells})"
            ),
            "wall_sec": 0.0,
            "rss_mb": 0.0,
            "output": "",
            "error": "",
        }
        run_dir.mkdir(parents=True, exist_ok=True)
        meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
        return meta

    env = dict(os.environ)
    env["XDG_DATA_HOME"] = "/tmp/gmlst_test_data"
    env["PYTHONPATH"] = str(REPO_ROOT / "src")
    cmd = [
        str(GMLST_PYTHON),
        "-m",
        "gmlst",
        "visual",
        "mst",
        "--input",
        str(tsv_path),
        "--method",
        method,
        "--format",
        "json",
        "--output",
        str(out_json),
    ]
    if method == "edmonds" and edmonds_timeout is not None:
        effective_timeout = edmonds_timeout
    elif method == "grapetree_v2" and v2_timeout is not None:
        effective_timeout = v2_timeout
    else:
        effective_timeout = timeout_sec
    res = _run_subprocess_measured(
        cmd,
        cwd=REPO_ROOT,
        env=env,
        stdout_path=run_dir / "stdout.log",
        stderr_path=run_dir / "stderr.log",
        timeout_sec=effective_timeout,
    )
    meta = {
        "tool": "gmlst",
        "method": method,
        "output": str(out_json) if res["status"] == "ok" else "",
        **res,
    }
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def _run_grapetree_method(
    *,
    method: str,
    mstrees_py: Path,
    site_dir: Path,
    tsv_path: Path,
    run_dir: Path,
    timeout_sec: int,
    cmd_mode: str = "script",
    gt_version: str = "3.0.0",
) -> dict[str, object]:
    meta_path = run_dir / "run_meta.json"
    out_nwk = run_dir / "tree.nwk"
    if meta_path.is_file():
        cached = json.loads(meta_path.read_text(encoding="utf-8"))
        if cached.get("version") == gt_version:
            if (
                cached.get("status") == "ok"
                and out_nwk.is_file()
                and out_nwk.stat().st_size > 0
            ):
                return cached
            status = str(cached.get("status", ""))
            if status.startswith("skipped") or status == "timeout":
                return cached

    run_dir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["PYTHONPATH"] = str(site_dir)
    if cmd_mode == "module":
        entry = ["-m", "grapetree.module.MSTrees"]
    else:
        entry = [str(mstrees_py)]
    cmd = [
        str(GMLST_PYTHON),
        *entry,
        "-p",
        str(tsv_path),
        "-m",
        method,
        "-n",
        "8",
    ]
    res = _run_subprocess_measured(
        cmd,
        cwd=run_dir,
        env=env,
        stdout_path=out_nwk,
        stderr_path=run_dir / "stderr.log",
        timeout_sec=timeout_sec,
    )
    if res["status"] == "ok" and (
        not out_nwk.is_file() or not out_nwk.read_text().strip()
    ):
        res["status"] = "error(empty_newick)"
        res["error"] = "GrapeTree exited 0 with empty Newick output"

    meta = {
        "tool": "grapetree",
        "version": gt_version,
        "method": method,
        "output": str(out_nwk) if res["status"] == "ok" else "",
        **res,
    }
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def _pair_specs_for(
    gmlst_runs: dict[str, dict[str, object]],
    gt_runs: dict[str, dict[str, object]],
) -> list[tuple[str, str, str]]:
    pairs: list[tuple[str, str, str]] = []
    if "grapetree_classic" in gmlst_runs and "MSTree" in gt_runs:
        pairs.append(("classic_vs_MSTree", "grapetree_classic", "MSTree"))
    if "grapetree_v2" in gmlst_runs and "MSTreeV2" in gt_runs:
        pairs.append(("v2_vs_MSTreeV2", "grapetree_v2", "MSTreeV2"))
    if "edmonds" in gmlst_runs and "MSTreeV2" in gt_runs:
        pairs.append(("edmonds_vs_MSTreeV2", "edmonds", "MSTreeV2"))
    if (
        "grapetree_classic" in gmlst_runs
        and "MSTreeV2" in gt_runs
        and "grapetree_v2" not in gmlst_runs
    ):
        pairs.append(("classic_vs_MSTreeV2", "grapetree_classic", "MSTreeV2"))
    return pairs


def cmd_run(args: argparse.Namespace) -> int:
    """Execute simulated profile generation, both tools, and parity comparison."""
    site_dir: Path = args.grapetree_site
    cmd_mode: str = args.grapetree_cmd_mode
    gt_version: str = args.gt_version
    mstrees_py = _check_grapetree_env(site_dir, cmd_mode=cmd_mode)
    out_root: Path = args.out
    out_root.mkdir(parents=True, exist_ok=True)
    results_dir = out_root / "results"
    results_dir.mkdir(parents=True, exist_ok=True)

    scenario_ids = [s.strip() for s in args.scenarios.split(",") if s.strip()]
    for sid in scenario_ids:
        if sid not in SCENARIOS:
            raise ValueError(f"Unknown scenario {sid!r}; choose from {list(SCENARIOS)}")

    seeds_override: tuple[int, ...] | None = None
    if args.seeds_override:
        seeds_override = tuple(
            int(x.strip()) for x in args.seeds_override.split(",") if x.strip()
        )

    summary_rows: list[dict[str, object]] = []

    for sid in scenario_ids:
        spec = SCENARIOS[sid]
        gt_methods = list(spec.grapetree_methods)
        if sid == "S5" and args.allow_heavy and "MSTree" not in gt_methods:
            gt_methods.insert(0, "MSTree")

        seeds = seeds_override if seeds_override is not None else spec.seeds
        for seed in seeds:
            run_tag = f"{sid}_s{seed}"
            data_dir = out_root / "datasets" / run_tag
            tsv_path = data_dir / "profiles.tsv"
            truth_path = data_dir / "truth.json"

            if not tsv_path.is_file() or not truth_path.is_file():
                sample_ids, matrix, clades, nearest = simulate_profiles(
                    n_samples=spec.n_samples,
                    n_loci=spec.n_loci,
                    missing=spec.missing,
                    mut_rate=spec.mut_rate,
                    hidden_frac=spec.hidden_frac,
                    n_clades=8,
                    clade_divergence=0.15,
                    seed=seed,
                )
                params: dict[str, object] = {
                    "scenario": sid,
                    "n": spec.n_samples,
                    "loci": spec.n_loci,
                    "missing": spec.missing,
                    "mut_rate": spec.mut_rate,
                    "hidden_frac": spec.hidden_frac,
                    "seed": seed,
                }
                write_dataset(
                    output_dir=data_dir,
                    sample_ids=sample_ids,
                    matrix=matrix,
                    clades=clades,
                    nearest_ancestor=nearest,
                    params=params,
                )

            gmlst_runs: dict[str, dict[str, object]] = {}
            for method in spec.gmlst_methods:
                print(f"[{run_tag}] running gmlst {method} ...", flush=True)
                gmlst_runs[method] = _run_gmlst_method(
                    method=method,
                    tsv_path=tsv_path,
                    run_dir=out_root / "runs" / run_tag / f"gmlst_{method}",
                    n_samples=spec.n_samples,
                    n_loci=spec.n_loci,
                    timeout_sec=spec.timeout_sec,
                    edmonds_timeout=args.edmonds_timeout,
                    v2_timeout=args.v2_timeout,
                )

            gt_runs: dict[str, dict[str, object]] = {}
            for method in gt_methods:
                print(
                    f"[{run_tag}] running GrapeTree {gt_version} {method} ...",
                    flush=True,
                )
                gt_runs[method] = _run_grapetree_method(
                    method=method,
                    mstrees_py=mstrees_py,
                    site_dir=site_dir,
                    tsv_path=tsv_path,
                    run_dir=out_root / "runs" / run_tag / f"gt_{method}",
                    timeout_sec=spec.timeout_sec,
                    cmd_mode=cmd_mode,
                    gt_version=gt_version,
                )

            names, matrix = load_profiles(tsv_path)
            sample_to_group, group_matrix, group_members = build_group_index(
                names, matrix
            )
            truth_links: dict[str, str | None] = json.loads(
                truth_path.read_text(encoding="utf-8")
            )["links"]

            oracle: dict[str, object] | None = None
            if args.oracle and group_matrix.shape[0] <= 5000:
                print(
                    f"[{run_tag}] computing oracle MST (G={group_matrix.shape[0]}) ...",
                    flush=True,
                )
                oracle = compute_oracle_mst(group_matrix)

            for pair_name, gm_method, gt_method in _pair_specs_for(gmlst_runs, gt_runs):
                gm_meta = gmlst_runs[gm_method]
                gt_meta = gt_runs[gt_method]
                result_file = results_dir / f"{run_tag}_{pair_name}.json"

                if gm_meta["status"] != "ok" or gt_meta["status"] != "ok":
                    payload: dict[str, object] = {
                        "scenario": sid,
                        "seed": seed,
                        "n_samples": spec.n_samples,
                        "n_loci": spec.n_loci,
                        "missing": spec.missing,
                        "mut_rate": spec.mut_rate,
                        "n_groups": int(group_matrix.shape[0]),
                        "pair": pair_name,
                        "grapetree_version": gt_version,
                        "gmlst_method": gm_method,
                        "grapetree_method": gt_method,
                        "gmlst_run": gm_meta,
                        "grapetree_run": gt_meta,
                        "status": "not_compared",
                        "verdict": "SKIPPED",
                        "metrics": None,
                    }
                    result_file.write_text(
                        json.dumps(payload, indent=2), encoding="utf-8"
                    )
                    summary_rows.append(
                        {
                            "scenario": sid,
                            "seed": seed,
                            "pair": pair_name,
                            "status": f"{gm_meta['status']} | {gt_meta['status']}",
                            "verdict": "SKIPPED",
                            "cost_rel_diff": "",
                            "raw_rel_diff": "",
                            "jaccard": "",
                            "spearman": "",
                            "ari_t5": "",
                            "gmlst_sec": gm_meta["wall_sec"],
                            "gt_sec": gt_meta["wall_sec"],
                        }
                    )
                    continue

                edges_a = gmlst_json_to_edges(Path(str(gm_meta["output"])))
                nwk_text = Path(str(gt_meta["output"])).read_text(encoding="utf-8")
                edges_b = newick_to_edges(parse_newick(nwk_text))

                metrics = compare_trees(
                    edges_a=edges_a,
                    edges_b=edges_b,
                    sample_to_group=sample_to_group,
                    group_matrix=group_matrix,
                    group_members=group_members,
                    truth_links=truth_links,
                    oracle=oracle,
                )
                verdict = compute_verdict(pair_name, metrics)
                payload = {
                    "scenario": sid,
                    "seed": seed,
                    "n_samples": spec.n_samples,
                    "n_loci": spec.n_loci,
                    "missing": spec.missing,
                    "mut_rate": spec.mut_rate,
                    "n_groups": int(group_matrix.shape[0]),
                    "pair": pair_name,
                    "grapetree_version": gt_version,
                    "gmlst_method": gm_method,
                    "grapetree_method": gt_method,
                    "gmlst_run": gm_meta,
                    "grapetree_run": gt_meta,
                    "status": "ok",
                    "verdict": verdict,
                    "metrics": metrics,
                }
                result_file.write_text(json.dumps(payload, indent=2), encoding="utf-8")

                parts: dict[str, dict[str, object]] = metrics["partitions"]  # type: ignore[assignment]
                path_agree: dict[str, float] = metrics["path_agreement"]  # type: ignore[assignment]
                summary_rows.append(
                    {
                        "scenario": sid,
                        "seed": seed,
                        "pair": pair_name,
                        "status": "ok",
                        "verdict": verdict,
                        "cost_rel_diff": metrics["cost_rel_diff"],
                        "raw_rel_diff": metrics["raw_rel_diff"],
                        "jaccard": metrics["edge_jaccard"],
                        "spearman": path_agree["spearman"],
                        "ari_t5": parts["5"]["ari"],
                        "gmlst_sec": gm_meta["wall_sec"],
                        "gt_sec": gt_meta["wall_sec"],
                    }
                )
                print(
                    f"[{run_tag}] {pair_name}: verdict={verdict} "
                    f"cost_diff={metrics['cost_diff']} "
                    f"raw_diff={metrics['raw_diff_delta']} "
                    f"jaccard={metrics['edge_jaccard']} "
                    f"spearman={path_agree['spearman']}",
                    flush=True,
                )

    summary_path = out_root / "summary.tsv"
    fieldnames = [
        "scenario",
        "seed",
        "pair",
        "status",
        "verdict",
        "cost_rel_diff",
        "raw_rel_diff",
        "jaccard",
        "spearman",
        "ari_t5",
        "gmlst_sec",
        "gt_sec",
    ]
    # Rebuild cumulative summary across all JSON files in results_dir
    all_rows = _load_all_summary_rows(results_dir)
    if not all_rows:
        all_rows = summary_rows
    with summary_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in all_rows:
            writer.writerow(row)
    print(f"Summary written to {summary_path}", flush=True)
    return 0


def _load_all_summary_rows(results_dir: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for path in sorted(results_dir.glob("*.json")):
        item = json.loads(path.read_text(encoding="utf-8"))
        metrics = item.get("metrics")
        gm = item["gmlst_run"]
        gt = item["grapetree_run"]
        if metrics is None:
            rows.append(
                {
                    "scenario": item["scenario"],
                    "seed": item["seed"],
                    "pair": item["pair"],
                    "status": f"{gm['status']} | {gt['status']}",
                    "verdict": item["verdict"],
                    "cost_rel_diff": "",
                    "raw_rel_diff": "",
                    "jaccard": "",
                    "spearman": "",
                    "ari_t5": "",
                    "gmlst_sec": gm["wall_sec"],
                    "gt_sec": gt["wall_sec"],
                }
            )
        else:
            rows.append(
                {
                    "scenario": item["scenario"],
                    "seed": item["seed"],
                    "pair": item["pair"],
                    "status": "ok",
                    "verdict": item["verdict"],
                    "cost_rel_diff": metrics["cost_rel_diff"],
                    "raw_rel_diff": metrics["raw_rel_diff"],
                    "jaccard": metrics["edge_jaccard"],
                    "spearman": metrics["path_agreement"]["spearman"],
                    "ari_t5": metrics["partitions"]["5"]["ari"],
                    "gmlst_sec": gm["wall_sec"],
                    "gt_sec": gt["wall_sec"],
                }
            )
    return rows


def _render_s1_svgs(
    out_root: Path, svg_dir: Path, gt_version: str
) -> list[tuple[str, Path]]:
    rendered: list[tuple[str, Path]] = []
    data_dir = out_root / "datasets" / "S1_s1"
    tsv_path = data_dir / "profiles.tsv"
    meta_path = data_dir / "meta.tsv"
    if not tsv_path.is_file() or not meta_path.is_file():
        return rendered

    names, matrix = load_profiles(tsv_path)
    sample_to_group, group_matrix, group_members = build_group_index(names, matrix)
    n_groups = int(group_matrix.shape[0])

    sample_clade: dict[str, str] = {}
    for line in meta_path.read_text(encoding="utf-8").splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) >= 2:
            sample_clade[parts[0]] = parts[1]
    group_clades = [sample_clade.get(members[0], "UNK") for members in group_members]
    group_sizes = [len(members) for members in group_members]

    targets = [
        (
            "S1_s1_classic_vs_MSTree",
            "grapetree_classic",
            "MSTree",
            "S1_s1_classic_vs_MSTree.svg",
            "S1 (n=500, L=500, seed=1): gmlst grapetree_classic vs GrapeTree MSTree",
        ),
        (
            "S1_s1_v2_vs_MSTreeV2",
            "grapetree_v2",
            "MSTreeV2",
            "S1_s1_v2_vs_MSTreeV2.svg",
            "S1 (n=500, L=500, seed=1): gmlst grapetree_v2 vs GrapeTree MSTreeV2",
        ),
    ]
    for result_stem, gm_method, gt_method, svg_name, title in targets:
        res_file = out_root / "results" / f"{result_stem}.json"
        if not res_file.is_file():
            continue
        item = json.loads(res_file.read_text(encoding="utf-8"))
        if item.get("status") != "ok":
            continue
        metrics = item["metrics"]
        edges_a = gmlst_json_to_edges(Path(item["gmlst_run"]["output"]))
        edges_b = newick_to_edges(
            parse_newick(
                Path(item["grapetree_run"]["output"]).read_text(encoding="utf-8")
            )
        )
        ga, _ = to_group_edges(edges_a, sample_to_group, n_groups)
        gb, _ = to_group_edges(edges_b, sample_to_group, n_groups)
        ca = canonical_edge_costs(ga, group_matrix)["edge_costs"]
        cb = canonical_edge_costs(gb, group_matrix)["edge_costs"]
        assert isinstance(ca, dict) and isinstance(cb, dict)

        subtitle = (
            f"Verdict: {item['verdict']} | "
            f"Cost Δ={metrics['cost_diff']} "
            f"({metrics['cost_rel_diff'] * 100:.3f}%) | "
            f"Raw Δ={metrics['raw_diff_delta']} "
            f"({metrics['raw_rel_diff'] * 100:.3f}%) | "
            f"Edge Jaccard={metrics['edge_jaccard']:.4f} | "
            f"Spearman={metrics['path_agreement']['spearman']:.4f}"
        )
        out_svg = render_comparison_svg(
            output_path=svg_dir / svg_name,
            title=title,
            subtitle=subtitle,
            label_a=f"gmlst ({gm_method})",
            label_b=f"GrapeTree {gt_version} ({gt_method})",
            n_groups=n_groups,
            edge_costs_a=ca,
            edge_costs_b=cb,
            group_clades=group_clades,
            group_sizes=group_sizes,
        )
        rendered.append((title, out_svg))
    return rendered


def _build_key_findings(
    items: list[dict[str, Any]],
    gt_version: str,
    diag_records: list[dict[str, Any]] | None = None,
) -> list[str]:
    """Build auto-generated Section 2 (关键发现) summarizing parity outcomes."""
    pair_order = [
        "classic_vs_MSTree",
        "v2_vs_MSTreeV2",
        "edmonds_vs_MSTreeV2",
        "classic_vs_MSTreeV2",
    ]
    by_pair: dict[str, list[dict[str, Any]]] = {}
    for item in items:
        if item.get("metrics") is not None:
            by_pair.setdefault(str(item["pair"]), []).append(item)

    ordered_pairs = [p for p in pair_order if p in by_pair] + sorted(
        p for p in by_pair if p not in pair_order
    )

    lines: list[str] = ["## 2. 关键发现", ""]

    if ordered_pairs:
        lines.extend(
            [
                (
                    "| 对比组合 | 已完成运行数 | 判定统计 | "
                    "平均 Oracle 代价差 (gmlst / GrapeTree) | "
                    "平均真实祖先链路召回率 (gmlst / GrapeTree) |"
                ),
                "|---|---:|---|---|---|",
            ]
        )
        for pair in ordered_pairs:
            group = by_pair[pair]
            verdicts: dict[str, int] = {}
            oracle_a: list[float] = []
            oracle_b: list[float] = []
            rec_a: list[float] = []
            rec_b: list[float] = []
            for item in group:
                v = str(item["verdict"])
                verdicts[v] = verdicts.get(v, 0) + 1
                m = item["metrics"]
                if "cost_vs_oracle_a" in m and "cost_vs_oracle_b" in m:
                    oracle_a.append(float(m["cost_vs_oracle_a"]))
                    oracle_b.append(float(m["cost_vs_oracle_b"]))
                if isinstance(m.get("true_link_recall_a"), (int, float)):
                    rec_a.append(float(m["true_link_recall_a"]))
                if isinstance(m.get("true_link_recall_b"), (int, float)):
                    rec_b.append(float(m["true_link_recall_b"]))

            verdict_str = ", ".join(f"{k}:{verdicts[k]}" for k in sorted(verdicts))
            if oracle_a:
                oracle_str = (
                    f"{sum(oracle_a) / len(oracle_a):+.2f} / "
                    f"{sum(oracle_b) / len(oracle_b):+.2f} "
                    f"(n={len(oracle_a)})"
                )
            else:
                oracle_str = "N/A"
            if rec_a and rec_b:
                rec_str = (
                    f"{sum(rec_a) / len(rec_a):.4f} / {sum(rec_b) / len(rec_b):.4f}"
                )
            else:
                rec_str = "N/A"
            lines.append(
                f"| `{pair}` | {len(group)} | {verdict_str} | "
                f"{oracle_str} | {rec_str} |"
            )
        lines.append("")

    classic_items = by_pair.get("classic_vs_MSTree", [])
    if classic_items:
        n_pass = sum(1 for x in classic_items if x["verdict"] == "PASS")
        n_flag = len(classic_items) - n_pass
        oracles_a = [
            float(x["metrics"]["cost_vs_oracle_a"])
            for x in classic_items
            if "cost_vs_oracle_a" in x["metrics"]
        ]
        oracles_b = [
            float(x["metrics"]["cost_vs_oracle_b"])
            for x in classic_items
            if "cost_vs_oracle_b" in x["metrics"]
        ]
        if n_flag == 0:
            oracle_note = ""
            if oracles_a:
                oracle_note = (
                    f"（Oracle 对照平均代价差：gmlst "
                    f"`{sum(oracles_a) / len(oracles_a):+.2f}`，GrapeTree "
                    f"`{sum(oracles_b) / len(oracles_b):+.2f}`）"
                )
            lines.append(
                f"- **`grapetree_classic` 与 GrapeTree `{gt_version}` `MSTree` 等价**："
                f"全部 `{n_pass}/{len(classic_items)}` 组对比均为 **PASS**，"
                f"`grapetree_classic` 达到精确最小生成树最优解{oracle_note}，"
                f"与 GrapeTree `{gt_version}` `MSTree` 在代价及单连锁分区上保持等价。"
            )
        else:
            flag_tags = [
                f"{x['scenario']}_s{x['seed']}"
                for x in classic_items
                if x["verdict"] != "PASS"
            ]
            diag_by_tag = {str(r["tag"]): r for r in (diag_records or []) if "tag" in r}
            diag_flags = [diag_by_tag[t] for t in flag_tags if t in diag_by_tag]
            flag_note = "需核查快速路径或边权差异。"
            if len(diag_flags) == len(flag_tags) and all(
                r["grapetree"].get("oracle") is not None for r in diag_flags
            ):
                all_eq_opt = all(
                    r["grapetree"]["a"]
                    == r["grapetree"]["b"]
                    == r["grapetree"]["oracle"]
                    for r in diag_flags
                )
                all_a_opt = all(
                    r["grapetree"]["a"] == r["grapetree"]["oracle"] for r in diag_flags
                )
                any_b_sub = any(
                    r["grapetree"]["b"] > r["grapetree"]["oracle"] for r in diag_flags
                )
                if all_eq_opt:
                    flag_note = (
                        "FLAG 源于度量定义（+0.01 平滑后 .5 边界舍入）差异，"
                        "在 GrapeTree 自身度量下等价。"
                    )
                elif all_a_opt and any_b_sub:
                    b_gaps = ", ".join(
                        f"`{r['tag']}` "
                        f"(+{r['grapetree']['b'] - r['grapetree']['oracle']})"
                        for r in diag_flags
                        if r["grapetree"]["b"] > r["grapetree"]["oracle"]
                    )
                    flag_note = (
                        "度量诊断显示在 GrapeTree 自身平滑度量下 "
                        "`gmlst` 全部达到精确最优（`a == oracle_gt`），"
                        f"而 GrapeTree `{gt_version}` `MSTree` 在高缺失 FLAG 样本"
                        f"上高于自身度量最优解（{b_gaps}，"
                        "可能与 `nx.Graph` 邻接矩阵丢弃零权边或 eBurst 权重有关）。"
                    )
                else:
                    parts_str = ", ".join(
                        f"`{r['tag']}` "
                        f"(gmlst {r['grapetree']['a'] - r['grapetree']['oracle']:+d}, "
                        f"GT {r['grapetree']['b'] - r['grapetree']['oracle']:+d})"
                        for r in diag_flags
                    )
                    flag_note = f"GrapeTree 自身平滑度量下偏离最优解情况：{parts_str}。"
            lines.append(
                f"- **`grapetree_classic` 与 GrapeTree `{gt_version}` "
                f"`MSTree` 存在 FLAG 项**："
                f"`{n_pass}` 组 PASS、`{n_flag}` 组 **FLAG**（"
                f"{', '.join(f'`{t}`' for t in flag_tags)}）；{flag_note}"
            )

    v2_items = by_pair.get("v2_vs_MSTreeV2", [])
    if v2_items:
        v2_oracles_a = [
            float(x["metrics"]["cost_vs_oracle_a"])
            for x in v2_items
            if "cost_vs_oracle_a" in x["metrics"]
        ]
        v2_oracles_b = [
            float(x["metrics"]["cost_vs_oracle_b"])
            for x in v2_items
            if "cost_vs_oracle_b" in x["metrics"]
        ]
        v2_rec_a = [
            float(x["metrics"]["true_link_recall_a"])
            for x in v2_items
            if isinstance(x["metrics"].get("true_link_recall_a"), (int, float))
        ]
        v2_rec_b = [
            float(x["metrics"]["true_link_recall_b"])
            for x in v2_items
            if isinstance(x["metrics"].get("true_link_recall_b"), (int, float))
        ]
        n_fail = sum(1 for x in v2_items if x["verdict"] == "FAIL")
        n_warn = sum(1 for x in v2_items if x["verdict"] == "WARN")
        n_pass = sum(1 for x in v2_items if x["verdict"] == "PASS")
        detail_parts: list[str] = []
        gap_note = ""
        if v2_oracles_a:
            mean_a = sum(v2_oracles_a) / len(v2_oracles_a)
            mean_b = sum(v2_oracles_b) / len(v2_oracles_b)
            detail_parts.append(
                f"偏离 Oracle 精确最优的平均总代价差为 gmlst `{mean_a:+.2f}` "
                f"vs GrapeTree `{mean_b:+.2f}`"
            )
            if mean_a > mean_b:
                gap_note = "，`gmlst grapetree_v2` 距离精确最优解更远"
            elif mean_a < mean_b:
                gap_note = f"，GrapeTree `{gt_version}` `MSTreeV2` 距离精确最优解更远"
        if v2_rec_a and v2_rec_b:
            detail_parts.append(
                f"平均真实祖先链路召回率为 gmlst `{sum(v2_rec_a) / len(v2_rec_a):.4f}` "
                f"vs GrapeTree `{sum(v2_rec_b) / len(v2_rec_b):.4f}`"
            )
        detail = "；".join(detail_parts)
        if n_warn == 0 and n_fail == 0:
            lines.append(
                f"- **`gmlst grapetree_v2` 与 GrapeTree `{gt_version}` "
                f"`MSTreeV2` 等价**："
                f"全部 `{n_pass}/{len(v2_items)}` 组对比均为 **PASS**"
                + (f"（{detail}）。" if detail else "。")
            )
        else:
            lines.append(
                f"- **`gmlst grapetree_v2` 与 GrapeTree `{gt_version}` "
                f"`MSTreeV2` 存在差异**："
                f"`{len(v2_items)}` 组对比中 PASS `{n_pass}` / WARN `{n_warn}` / "
                f"FAIL `{n_fail}`{gap_note}"
                + (f"（{detail}）" if detail else "")
                + "。"
            )

    non_ok_seen: set[tuple[str, int, str, str]] = set()
    non_ok_runs: list[dict[str, Any]] = []
    for item in items:
        for run_key in ("gmlst_run", "grapetree_run"):
            run = item[run_key]
            st = str(run.get("status", ""))
            if st == "timeout" or st.startswith("skipped") or st.startswith("error"):
                dedup_key = (
                    str(item["scenario"]),
                    int(item["seed"]),
                    str(run.get("tool", "")),
                    str(run.get("method", "")),
                )
                if dedup_key not in non_ok_seen:
                    non_ok_seen.add(dedup_key)
                    err_text = str(run.get("error", ""))
                    err_lines = err_text.strip().splitlines()
                    non_ok_runs.append(
                        {
                            "scenario": item["scenario"],
                            "seed": item["seed"],
                            "n_samples": item["n_samples"],
                            "tool": run.get("tool", ""),
                            "method": run.get("method", ""),
                            "status": st,
                            "wall_sec": float(run.get("wall_sec", 0.0)),
                            "rss_mb": float(run.get("rss_mb", 0.0)),
                            "error": err_text,
                            "error_last_line": err_lines[-1] if err_lines else "",
                        }
                    )

    edmonds_timeouts = [
        r
        for r in non_ok_runs
        if r["tool"] == "gmlst"
        and r["method"] == "edmonds"
        and r["status"] == "timeout"
    ]
    if edmonds_timeouts:
        lines.append(
            f"- **`gmlst edmonds` 发生超时**：共 `{len(edmonds_timeouts)}` 次运行"
            "在设定时限内未能完成（详见下方超时/跳过运行清单）。"
        )

    v2_failures = [
        r
        for r in non_ok_runs
        if r["tool"] == "gmlst"
        and r["method"] == "grapetree_v2"
        and (str(r["status"]).startswith("error") or r["status"] == "timeout")
    ]
    if v2_failures:
        v2_tags = ", ".join(
            f"`{r['scenario']} (s{r['seed']}, n={r['n_samples']})`" for r in v2_failures
        )
        v2_walls = [float(r["wall_sec"]) for r in v2_failures]
        v2_rss_gb = [float(r["rss_mb"]) / 1024.0 for r in v2_failures]
        wall_range = (
            f"{min(v2_walls):.1f}s"
            if len(v2_walls) == 1
            else f"{min(v2_walls):.1f}–{max(v2_walls):.1f}s"
        )
        rss_range = (
            f"{min(v2_rss_gb):.2f} GB"
            if len(v2_rss_gb) == 1
            else f"{min(v2_rss_gb):.2f}–{max(v2_rss_gb):.2f} GB"
        )
        has_recursion = any("RecursionError" in str(r["error"]) for r in v2_failures)
        n_v2_err = sum(1 for r in v2_failures if str(r["status"]).startswith("error"))
        n_v2_to = sum(1 for r in v2_failures if r["status"] == "timeout")
        if has_recursion:
            lines.append(
                f"- **`gmlst grapetree_v2` 大规模运行崩溃/超时**：受影响运行共 "
                f"`{len(v2_failures)}` 次（报错 `{n_v2_err}` 次、超时 `{n_v2_to}` 次；"
                f"{v2_tags}），耗时范围 `{wall_range}`，峰值内存 `{rss_range}`；"
                "报错运行在 `src/gmlst/visual/mst_edmonds.py` 的 "
                "`_minimum_arborescence` 触发递归深度溢出（`RecursionError`），"
                f"在未达到 `gmlst` 自身上限（`n <= 2000`）前即崩溃，"
                f"并伴随 `{rss_range}` 级内存膨胀。"
            )
        else:
            lines.append(
                f"- **`gmlst grapetree_v2` 大规模运行异常/超时**：受影响运行共 "
                f"`{len(v2_failures)}` 次（报错 `{n_v2_err}` 次、超时 `{n_v2_to}` 次；"
                f"{v2_tags}），耗时范围 `{wall_range}`，峰值内存 `{rss_range}`。"
            )

    if non_ok_runs:
        lines.append("- **超时 / 跳过 / 异常运行清单**：")
        for r in non_ok_runs:
            err_suffix = (
                f"，`{r['error_last_line']}`"
                if str(r["status"]).startswith("error") and r["error_last_line"]
                else ""
            )
            lines.append(
                f"  - `{r['scenario']} (s{r['seed']}, n={r['n_samples']})` — "
                f"`{r['tool']} {r['method']}`：`{r['status']}`"
                f"（耗时 `{r['wall_sec']}s`，峰值 RSS `{r['rss_mb']} MB`"
                f"{err_suffix}）"
            )

    lines.append("")
    return lines


def _build_metric_diag_section(
    diag_records: list[dict[str, Any]],
    sec_num: int,
    gt_version: str,
) -> list[str]:
    """Build the classic_vs_MSTree metric diagnostic section."""
    lines: list[str] = [
        "",
        (
            f"## {sec_num}. `classic_vs_MSTree` 度量诊断"
            "（GrapeTree 平滑度量 vs 四舍五入度量）"
        ),
        "",
        (
            "| 场景 (tag) | 唯一轮廓组 G | 判定 | "
            "`round` 度量 (gmlst / GT / oracle) | "
            "`grapetree` (+0.01) 度量 (gmlst / GT / oracle) |"
        ),
        "|---|---:|---|---|---|",
    ]
    for rec in diag_records:
        r = rec["round"]
        g = rec["grapetree"]
        r_or = str(r["oracle"]) if r["oracle"] is not None else "N/A"
        g_or = str(g["oracle"]) if g["oracle"] is not None else "N/A"
        lines.append(
            f"| `{rec['tag']}` | {rec['n_groups']} | **{rec['verdict']}** | "
            f"{r['a']} / {r['b']} / {r_or} | "
            f"{g['a']} / {g['b']} / {g_or} |"
        )

    with_oracle = [r for r in diag_records if r["grapetree"].get("oracle") is not None]
    if with_oracle:
        a_sub = [
            r for r in with_oracle if r["grapetree"]["a"] > r["grapetree"]["oracle"]
        ]
        b_sub = [
            r for r in with_oracle if r["grapetree"]["b"] > r["grapetree"]["oracle"]
        ]
        lines.append("")
        if not a_sub and not b_sub:
            lines.append(
                f"- **诊断结论（情形 a）**：全部 `{len(with_oracle)}` 组带 Oracle "
                "的对比在 GrapeTree 自身 `+0.01` 平滑度量下均满足 "
                "`gmlst == GrapeTree == oracle_gt`；高缺失场景的 FLAG "
                "源于度量定义（`+0.01` 平滑后 `.5` 边界舍入）差异，"
                "`gmlst grapetree_classic` 在 GrapeTree 度量下与 `MSTree` 等价。"
            )
        elif a_sub and not b_sub:
            gaps = ", ".join(
                f"`{r['tag']}` (+{r['grapetree']['a'] - r['grapetree']['oracle']})"
                for r in a_sub
            )
            lines.append(
                f"- **诊断结论（情形 b）**：在 GrapeTree 自身平滑度量下，"
                f"`gmlst` 在 {gaps} 上高于精确最优 `oracle_gt`，"
                "说明 `gmlst` 快速路径存在真实次优差异。"
            )
        elif not a_sub and b_sub:
            gaps = ", ".join(
                f"`{r['tag']}` (+{r['grapetree']['b'] - r['grapetree']['oracle']})"
                for r in b_sub
            )
            lines.append(
                f"- **诊断结论（情形 c）**：在 GrapeTree 自身 `+0.01` 平滑度量下，"
                f"`gmlst grapetree_classic` 在全部 `{len(with_oracle)}` 组对比中均"
                "达到精确最优（`a == oracle_gt`），而 GrapeTree "
                f"`{gt_version}` `MSTree` 在 {gaps} 上略高于自身度量最优解"
                "（`b > oracle_gt`；高缺失下存在 `round(dist)==0` 且与顶级 eBurst "
                "节点相连的零权边，GrapeTree 通过 `nx.Graph(dist)` 构图时可能忽略"
                "邻接矩阵中的 `0.0` 边权）。"
            )
        else:
            a_gaps = ", ".join(
                f"`{r['tag']}` (+{r['grapetree']['a'] - r['grapetree']['oracle']})"
                for r in a_sub
            )
            b_gaps = ", ".join(
                f"`{r['tag']}` (+{r['grapetree']['b'] - r['grapetree']['oracle']})"
                for r in b_sub
            )
            lines.append(
                f"- **诊断结论（情形 b+c）**：在 GrapeTree 自身平滑度量下，"
                f"`gmlst` 高于最优（{a_gaps}），GrapeTree `{gt_version}` "
                f"亦高于最优（{b_gaps}）。"
            )
    return lines


def cmd_report(args: argparse.Namespace) -> int:
    """Aggregate result JSONs into a Chinese Markdown parity report and SVGs."""
    out_root: Path = args.out
    results_dir = out_root / "results"
    report_path: Path = args.report
    svg_dir: Path = args.svg_dir
    gt_version: str = args.gt_version

    items = [
        json.loads(p.read_text(encoding="utf-8"))
        for p in sorted(results_dir.glob("*.json"))
    ]
    diag_path = out_root / "diag" / "classic_metric_diag.json"
    diag_records: list[dict[str, Any]] = (
        json.loads(diag_path.read_text(encoding="utf-8")) if diag_path.is_file() else []
    )
    svgs = _render_s1_svgs(out_root, svg_dir, gt_version)

    lines: list[str] = [
        f"# gmlst `visual mst` 与 GrapeTree {gt_version} 大规模等价性测试报告",
        "",
        "## 1. 测试环境与方法说明",
        "",
        (
            f"- **对比基线**：PyPI `grapetree=={gt_version}`（安装于独立隔离 "
            "`--target` 前缀，不修改 pixi 环境，直接调用 `MSTrees.py`；"
            "`MSTree` 默认使用对称 `pair_delete + eBurst`，`MSTreeV2` 默认使用"
            "非对称距离 + `harmonic` + `edmonds-linux` + 分支重塑 `branch_recraft`。"
            "相较 2.1，3.0.0 移除了 `numba` 运行时依赖、以 `shortcut_links` 重写了"
            "非对称捷径边选择并新增 `--total-loci` 参数，但 `MSTree`/`MSTreeV2` "
            "核心默认行为保持一致）。"
        ),
        (
            "- **历史基线参考**：切换前曾以 GrapeTree `2.1` 完成 `S1` 场景对比"
            "（`classic_vs_MSTree` 为 **PASS**，`v2_vs_MSTreeV2` 为 **FAIL**），"
            "可作为跨版本一致性参照。"
        ),
        (
            "- **被测对象**：`gmlst visual mst`（`grapetree_classic` / "
            "`grapetree_v2` / `edmonds`；当 `n >= 2500` 或 `n * L >= 750,000` 时，"
            "`grapetree_classic` 自动走 packed NumPy/Numba + Prim 快速路径）。"
        ),
        (
            "- **模拟数据集设计**：使用 `scripts/analysis/gen_tree_profiles.py` "
            "生成 8 个克隆复合体（CC01–CC08）+ 分支泊松突变（含 2% 回复突变）"
            "+ 30% 隐藏内部祖先节点的 cgMLST 轮廓表；"
            "严格使用 `-` 作为缺失符且不嵌入任何元数据列。"
        ),
        (
            "- **附带发现（现有脚本）**：仓内原有 `scripts/gen_sim_profiles.py` "
            "会在轮廓 TSV 末尾嵌入数值型 `year` 元数据列，`gmlst` 默认会将未列在 "
            "`META_COLUMNS` 中的数值列识别为位点（该字段曾出现在 `profile_key` "
            "末尾）；本测试保持 `src/gmlst/` 不变，特此记录供后续排查参考。"
        ),
        "- **判定规则**：",
        (
            "  - `grapetree_classic ↔ MSTree`：**PASS** 需满足两树均合法、"
            "标准总代价相对差 `|Δ| <= 0.05%`（容忍快速路径 `(d+0.01)/(c+0.01)` "
            "平滑带来的极小误差）且 `t >= 1` 的全部单连锁聚类分区 `ARI == 1.0`；"
            "否则记为 **FLAG**。"
        ),
        (
            "  - `grapetree_v2 ↔ MSTreeV2`：**PASS** 需满足原始总长度差 `<= 1%`、"
            "路径距离 Spearman `>= 0.98` 且 `t ∈ {2,5,10}` 最小 `ARI >= 0.99`；"
            "**WARN** 为 `<= 3%` 且 Spearman `>= 0.95`；否则 **FAIL**。"
        ),
        "  - 边集 Jaccard 仅作信息指标（等权边并列时允许存在多个等价 MST）。",
        "",
    ]
    lines.extend(_build_key_findings(items, gt_version, diag_records))
    lines.extend(
        [
            "## 3. 分场景结论总览",
            "",
            (
                "| 场景 | 样本×位点 | 缺失率 | 唯一轮廓组 G | 对比组合 | 状态 | 判定 | "
                "标准代价 Δ (相对) | 原始长度 Δ (相对) | "
                "边 Jaccard | Spearman | ARI(t=5) |"
            ),
            "|---|---|---:|---:|---|---|---|---:|---:|---:|---:|---:|",
        ]
    )

    for item in items:
        m = item.get("metrics")
        base_cols = (
            f"| {item['scenario']} (s{item['seed']}) | "
            f"{item['n_samples']}×{item['n_loci']} | "
            f"{item['missing']:.0%} | {item['n_groups']} | `{item['pair']}` | "
        )
        if m is None:
            st = f"{item['gmlst_run']['status']} / {item['grapetree_run']['status']}"
            lines.append(
                base_cols + f"{st} | **{item['verdict']}** | - | - | - | - | - |"
            )
            continue
        ari5 = m["partitions"]["5"]["ari"]
        lines.append(
            base_cols
            + f"ok | **{item['verdict']}** | "
            + f"{m['cost_diff']} ({m['cost_rel_diff'] * 100:.3f}%) | "
            + f"{m['raw_diff_delta']} ({m['raw_rel_diff'] * 100:.3f}%) | "
            + f"{m['edge_jaccard']:.4f} | "
            + f"{m['path_agreement']['spearman']:.4f} | {ari5:.4f} |"
        )

    lines.extend(
        [
            "",
            "## 4. 详细结构指标（单连锁分区 ARI / Oracle 对照 / 度分布）",
            "",
            (
                "| 场景 (seed) | 组合 | Oracle 代价差 (gmlst / GT) | "
                "代价多重集一致 | ARI t=0/1/2/5/10/20/50 | "
                "最大度 (gmlst/GT) | 叶子数 (gmlst/GT) | "
                "Top10 Hub 重合 | 工具边权校验不匹配 (A/B) |"
            ),
            "|---|---|---|---:|---|---:|---:|---:|---:|",
        ]
    )

    for item in items:
        m = item.get("metrics")
        if m is None:
            continue
        parts = m["partitions"]
        ari_str = "/".join(f"{parts[str(t)]['ari']:.3f}" for t in PARTITION_THRESHOLDS)
        oracle_str = (
            f"{m['cost_vs_oracle_a']} / {m['cost_vs_oracle_b']}"
            if "oracle_total_cost" in m
            else "N/A"
        )
        lines.append(
            f"| {item['scenario']} (s{item['seed']}) | `{item['pair']}` | "
            f"{oracle_str} | "
            f"{'是' if m['cost_multiset_equal'] else '否'} | {ari_str} | "
            f"{m['degree_a']['max_degree']} / {m['degree_b']['max_degree']} | "
            f"{m['degree_a']['leaves']} / {m['degree_b']['leaves']} | "
            f"{m['top10_hub_overlap']}/10 | "
            f"{m['tool_weight_mismatches_a']} / {m['tool_weight_mismatches_b']} |"
        )

    next_sec = 5
    if diag_records:
        lines.extend(_build_metric_diag_section(diag_records, next_sec, gt_version))
        next_sec += 1

    lines.extend(
        [
            "",
            f"## {next_sec}. 运行耗时与峰值内存 (RSS)",
            "",
            (
                "| 场景 (seed) | 组合 | gmlst 耗时 (s) | gmlst 峰值 RSS (MB) | "
                "GrapeTree 耗时 (s) | GrapeTree 峰值 RSS (MB) |"
            ),
            "|---|---|---:|---:|---:|---:|",
        ]
    )
    next_sec += 1
    for item in items:
        gm = item["gmlst_run"]
        gt = item["grapetree_run"]
        lines.append(
            f"| {item['scenario']} (s{item['seed']}) | `{item['pair']}` | "
            f"{gm['wall_sec']} | {gm['rss_mb']} | "
            f"{gt['wall_sec']} | {gt['rss_mb']} |"
        )

    lines.extend(
        [
            "",
            f"## {next_sec}. 真实祖先链路召回率 (True-Link Recall)",
            "",
            "| 场景 (seed) | 组合 | gmlst 召回率 | GrapeTree 召回率 |",
            "|---|---|---:|---:|",
        ]
    )
    next_sec += 1
    for item in items:
        m = item.get("metrics")
        if m is None:
            continue
        rec_a = m.get("true_link_recall_a", "N/A")
        rec_b = m.get("true_link_recall_b", "N/A")
        lines.append(
            f"| {item['scenario']} (s{item['seed']}) | `{item['pair']}` | "
            f"{rec_a} | {rec_b} |"
        )

    if svgs:
        lines.extend(["", f"## {next_sec}. S1 结构并排可视化 (gmlst vs GrapeTree)", ""])
        for title, svg_path in svgs:
            lines.append(f"### {title}")
            lines.append("")
            lines.append(f"![{title}]({svg_path})")
            lines.append("")
        next_sec += 1

    lines.extend(["", f"## {next_sec}. 典型差异边示例 (Discordant Edges)", ""])
    discordant_shown = 0
    for item in items:
        m = item.get("metrics")
        if not m or not m.get("discordant_top20"):
            continue
        lines.append(
            f"### {item['scenario']} (s{item['seed']}) — `{item['pair']}` (Top 10)"
        )
        lines.append("")
        lines.append("| 仅存在于 | 端点 U | 端点 V | 标准代价 | 原始差异数 |")
        lines.append("|---|---|---|---:|---:|")
        for row in m["discordant_top20"][:10]:
            side = (
                f"gmlst ({item['gmlst_method']})"
                if row["tree"] == "A_only"
                else f"GrapeTree ({item['grapetree_method']})"
            )
            lines.append(
                f"| {side} | `{row['u']}` | `{row['v']}` | "
                f"{row['cost']} | {row['raw_diff']} |"
            )
        lines.append("")
        discordant_shown += 1
        if discordant_shown >= 4:
            break

    lines.extend(
        [
            f"## {next_sec + 1}. 局限性说明",
            "",
            (
                "1. 当前主机未内置真实大规模公共 cgMLST 轮廓表，"
                "因此所有规模测试均基于受控模拟进化数据生成。"
            ),
            (
                "2. 本评估聚焦于 MST 图拓扑、边权、单连锁聚类分区及路径距离等价性，"
                "未对 GrapeTree 浏览器端 D3/Canvas 像素级渲染坐标做截图比对。"
            ),
            "",
        ]
    )

    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Report written to {report_path}", flush=True)
    return 0


def main() -> None:
    """CLI entry point for GrapeTree parity runner and report generator."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="subcmd", required=True)

    run_p = sub.add_parser("run", help="Run scenarios and collect parity metrics.")
    run_p.add_argument("--grapetree-site", type=Path, default=Path("/tmp/gt_ref/site"))
    run_p.add_argument("--out", type=Path, required=True)
    run_p.add_argument("--scenarios", type=str, default="S1,S2,S3,S6")
    run_p.add_argument("--oracle", action="store_true")
    run_p.add_argument("--seeds-override", type=str, default="")
    run_p.add_argument("--allow-heavy", action="store_true")
    run_p.add_argument(
        "--edmonds-timeout",
        type=int,
        default=120,
        help="Timeout in seconds for gmlst edmonds runs (default: 120).",
    )
    run_p.add_argument(
        "--v2-timeout",
        type=int,
        default=600,
        help="Timeout in seconds for gmlst grapetree_v2 runs (default: 600).",
    )
    run_p.add_argument(
        "--gt-version",
        type=str,
        default="3.0.0",
        help="Reference GrapeTree version label recorded in outputs (default: 3.0.0).",
    )
    run_p.add_argument(
        "--grapetree-cmd-mode",
        choices=("script", "module"),
        default="script",
        help="How to invoke GrapeTree MSTrees entry point (default: script).",
    )

    rep_p = sub.add_parser("report", help="Render Markdown report and SVGs.")
    rep_p.add_argument("--out", type=Path, required=True)
    rep_p.add_argument("--report", type=Path, required=True)
    rep_p.add_argument("--svg-dir", type=Path, required=True)
    rep_p.add_argument(
        "--gt-version",
        type=str,
        default="3.0.0",
        help="Reference GrapeTree version label rendered in report (default: 3.0.0).",
    )

    args = parser.parse_args()
    if args.subcmd == "run":
        sys.exit(cmd_run(args))
    sys.exit(cmd_report(args))


if __name__ == "__main__":
    main()
