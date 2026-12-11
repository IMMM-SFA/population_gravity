"""SSP3 reproducibility benchmark runner for population_gravity.

Runs the untouched ``population_gravity.Model`` against the Zoraghein & O'Neill
(2020) published SSP3 reference outputs across four structured benchmark suites:

1. ``teacher_forced``: Single-decade steps (2020..2100) using mosaicked Zenodo
   ``t-10`` reference inputs (isolates per-step model accuracy).
2. ``closed_loop_hawaii``: Standalone end-to-end 2010->2100 run for Hawaii
   (zero external US neighbors; measures cumulative multi-decade drift).
3. ``closed_loop_new_england``: Multi-state CONUS border cluster
   (CT, ME, MA, NH, RI, VT) run closed-loop 2010->2100 with live 100 km
   cross-border mosaicking (Maine has 100% model-generated neighbors; western
   cluster boundary uses Zenodo reference inputs for NY/NJ/PA).
4. ``scale_2020``: Single-step 2010->2020 run on California (409k cells) to
   profile large-state runtime and memory behavior.
5. ``calibration``: Probes ``Model.calibrate()`` failure modes and verifies
   ``utils.pop_min_function`` objective scores against published 2000->2010
   calibration outputs.

Usage examples
--------------
Smoke check (~20s):
    python benchmarks/run_ssp3_benchmark.py --tier tier0 --mode teacher_forced

Full Tier 1 baseline ledger:
    python benchmarks/run_ssp3_benchmark.py --tier tier1 --mode all \\
        --save-baseline benchmarks/baselines/ssp3_baseline_v1.1.2

All 51 regions (2020 single step):
    python benchmarks/run_ssp3_benchmark.py --tier all --mode step2020
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import os
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

import numpy as np

# Support direct invocation (`python benchmarks/run_ssp3_benchmark.py`) as well as `-m`
_REPO_ROOT = str(Path(__file__).resolve().parent.parent)
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)

from benchmarks.catalog import (
    CALIBRATION_BENCHMARK_STATES,
    DECADES,
    NEW_ENGLAND_CLUSTER,
    REPO_ROOT,
    SETTINGS,
    TIER0_STATES,
    TIER1_CORE_STATES,
    TIER1_SCALE_STATES,
    ZenodoCatalog,
)
from benchmarks.metrics import compare_rasters
from benchmarks.mosaic_helper import build_neighbor_mosaic


def _git_metadata() -> Dict[str, Any]:
    def _run(cmd: List[str]) -> str:
        try:
            return subprocess.check_output(
                cmd, cwd=REPO_ROOT, stderr=subprocess.DEVNULL, text=True
            ).strip()
        except Exception:
            return "unknown"

    return {
        "git_sha": _run(["git", "rev-parse", "HEAD"]),
        "git_branch": _run(["git", "rev-parse", "--abbrev-ref", "HEAD"]),
        "population_gravity_dirty": bool(
            _run(["git", "status", "--porcelain", "population_gravity/"])
        ),
    }


def _env_metadata() -> Dict[str, Any]:
    versions: Dict[str, str] = {}
    for mod_name in [
        "rasterio",
        "numpy",
        "pandas",
        "scipy",
        "pathos",
        "yaml",
        "simplejson",
        "xarray",
    ]:
        try:
            mod = __import__(mod_name)
            versions[mod_name] = str(getattr(mod, "__version__", "unknown"))
        except Exception:
            versions[mod_name] = "not_installed"
    return {
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "python_version": sys.version.split()[0],
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "cpu_count": os.cpu_count(),
        "packages": versions,
    }


def _invoke_worker(cmd_args: List[str]) -> Dict[str, Any]:
    """Run ``benchmarks._worker`` in an isolated subprocess and parse its JSON result."""
    full_cmd = [sys.executable, "-m", "benchmarks._worker", *cmd_args]
    env = os.environ.copy()
    env["PYTHONPATH"] = str(REPO_ROOT) + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else ""
    )
    proc = subprocess.run(
        full_cmd,
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
    )
    payload_line = None
    for line in proc.stdout.splitlines():
        if line.startswith("BENCHMARK_JSON:"):
            payload_line = line[len("BENCHMARK_JSON:") :]
    if proc.returncode != 0 or payload_line is None:
        raise RuntimeError(
            f"Worker failed (rc={proc.returncode}): {' '.join(full_cmd)}\n"
            f"STDOUT:\n{proc.stdout[-2000:]}\nSTDERR:\n{proc.stderr[-2000:]}"
        )
    return json.loads(payload_line)


def _run_one_step(
    catalog: ZenodoCatalog,
    suite: str,
    state: str,
    year: int,
    base_urban_raster: Path,
    base_rural_raster: Path,
    out_dir: Path,
    scenario: str = "SSP3",
    provenance: Optional[Dict[str, str]] = None,
    in_process: bool = False,
) -> tuple[List[Dict[str, Any]], Dict[str, Path]]:
    """Execute one (state, year) downscaling step and evaluate urban/rural/total metrics."""
    sp = catalog.resolve_state(state)
    params = catalog.get_params(state, year, scenario=scenario)
    targets = catalog.get_pop_targets(state, year, scenario=scenario)
    prev_targets = catalog.get_pop_targets(state, year - 10, scenario=scenario)
    widx = catalog.get_within_indices(state)

    step_out_dir = out_dir / suite / state / str(year)
    step_out_dir.mkdir(parents=True, exist_ok=True)

    if in_process:
        import io
        import resource
        from contextlib import redirect_stdout
        from population_gravity import Model

        t_start = time.perf_counter()
        buf = io.StringIO()
        t_init0 = time.perf_counter()
        with redirect_stdout(buf):
            model = Model(
                grid_coordinates_file=str(sp.coordinates_csv),
                base_rural_pop_raster=str(base_rural_raster),
                base_urban_pop_raster=str(base_urban_raster),
                historical_suitability_raster=str(sp.mask_raster),
                projected_population_file=str(sp.popproj_csv(scenario)),
                one_dimension_indices_file=str(sp.within_indices_txt),
                output_directory=str(step_out_dir),
                alpha_urban=params.alpha_urban,
                alpha_rural=params.alpha_rural,
                beta_urban=params.beta_urban,
                beta_rural=params.beta_rural,
                kernel_distance_meters=100000.0,
                scenario=scenario,
                state_name=state,
                historic_base_year=year - 10,
                projection_year=year,
                write_raster=True,
                write_csv=False,
                write_array1d=False,
                write_array2d=False,
                write_logfile=False,
                write_suitability=False,
                output_total=True,
            )
        t_init = time.perf_counter() - t_init0
        t_ds0 = time.perf_counter()
        with redirect_stdout(buf):
            model.downscale()
        t_ds = time.perf_counter() - t_ds0
        t_total = time.perf_counter() - t_start
        rss_scale = (1024.0 * 1024.0) if sys.platform == "darwin" else 1024.0
        st_l = state.lower()
        sc_l = scenario.lower()
        worker_res = {
            "init_seconds": t_init,
            "downscale_seconds": t_ds,
            "total_seconds": t_total,
            "peak_rss_self_mb": float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) / rss_scale,
            "peak_rss_children_mb": float(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) / rss_scale,
            "outputs": {
                "urban": str(step_out_dir / f"{st_l}_1km_{sc_l}_urban_{year}.tif"),
                "rural": str(step_out_dir / f"{st_l}_1km_{sc_l}_rural_{year}.tif"),
                "total": str(step_out_dir / f"{st_l}_1km_{sc_l}_total_{year}.tif"),
            },
        }
    else:
        worker_res = _invoke_worker(
            [
                "downscale",
                "--grid-coordinates-file",
                str(sp.coordinates_csv),
                "--base-rural-pop-raster",
                str(base_rural_raster),
                "--base-urban-pop-raster",
                str(base_urban_raster),
                "--historical-suitability-raster",
                str(sp.mask_raster),
                "--projected-population-file",
                str(sp.popproj_csv(scenario)),
                "--one-dimension-indices-file",
                str(sp.within_indices_txt),
                "--output-directory",
                str(step_out_dir),
                "--alpha-urban",
                repr(params.alpha_urban),
                "--alpha-rural",
                repr(params.alpha_rural),
                "--beta-urban",
                repr(params.beta_urban),
                "--beta-rural",
                repr(params.beta_rural),
                "--kernel-distance-meters",
                "100000.0",
                "--scenario",
                scenario,
                "--state-name",
                state,
                "--historic-base-year",
                str(year - 10),
                "--projection-year",
                str(year),
            ]
        )

    out_paths = {k: Path(v) for k, v in worker_res["outputs"].items()}
    target_map = {
        "urban": targets.urban,
        "rural": targets.rural,
        "total": targets.total,
    }
    delta_map = {
        "urban": targets.urban - prev_targets.urban,
        "rural": targets.rural - prev_targets.rural,
        "total": targets.total - prev_targets.total,
    }
    param_map = {
        "urban": (params.alpha_urban, params.beta_urban),
        "rural": (params.alpha_rural, params.beta_rural),
        "total": (None, None),
    }

    n_model_neighbors = (
        sum(1 for v in provenance.values() if v == "model") if provenance else 0
    )
    n_ref_neighbors = (
        sum(1 for v in provenance.values() if v == "zenodo_ref") if provenance else 0
    )

    records: List[Dict[str, Any]] = []
    for setting in SETTINGS:
        ref_path = sp.reference_raster(scenario, setting, year)
        m = compare_rasters(
            pred_raster=out_paths[setting],
            ref_raster=ref_path,
            within_indices=widx,
            target_pop_csv=target_map[setting],
        )
        alpha_v, beta_v = param_map[setting]
        rec = {
            "suite": suite,
            "scenario": scenario.upper(),
            "state": state,
            "year": year,
            "setting": setting,
            "alpha": alpha_v,
            "beta": beta_v,
            "pop_change_csv": delta_map[setting],
            "negative_mod": bool(delta_map[setting] < 0.0),
            "init_seconds": worker_res["init_seconds"],
            "downscale_seconds": worker_res["downscale_seconds"],
            "total_seconds": worker_res["total_seconds"],
            "peak_rss_self_mb": worker_res["peak_rss_self_mb"],
            "peak_rss_children_mb": worker_res["peak_rss_children_mb"],
            "n_model_neighbors": n_model_neighbors,
            "n_ref_neighbors": n_ref_neighbors,
            **m,
        }
        records.append(rec)

    return records, out_paths


def run_teacher_forced(
    catalog: ZenodoCatalog,
    states: Sequence[str],
    years: Sequence[int],
    run_dir: Path,
    suite_name: str = "teacher_forced",
    in_process: bool = False,
) -> List[Dict[str, Any]]:
    """Run each (state, year) using mosaicked Zenodo t-10 inputs."""
    all_records: List[Dict[str, Any]] = []
    mosaic_dir = run_dir / "_mosaics" / suite_name

    for state in states:
        sp = catalog.resolve_state(state)
        for yr in years:
            t0 = time.perf_counter()
            if yr == 2020:
                u_in = sp.urban_2010_raster
                r_in = sp.rural_2010_raster
                prov = None
                mosaic_s = 0.0
            else:
                tm0 = time.perf_counter()
                u_in, prov = build_neighbor_mosaic(
                    catalog,
                    state,
                    yr - 10,
                    "urban",
                    mosaic_dir / state / f"{state}_urban_{yr - 10}_mosaic.tif",
                )
                r_in, _ = build_neighbor_mosaic(
                    catalog,
                    state,
                    yr - 10,
                    "rural",
                    mosaic_dir / state / f"{state}_rural_{yr - 10}_mosaic.tif",
                )
                mosaic_s = time.perf_counter() - tm0

            recs, _ = _run_one_step(
                catalog=catalog,
                suite=suite_name,
                state=state,
                year=yr,
                base_urban_raster=u_in,
                base_rural_raster=r_in,
                out_dir=run_dir,
                provenance=prov,
                in_process=in_process,
            )
            for r in recs:
                r["mosaic_seconds"] = mosaic_s
            all_records.extend(recs)

            u_rec = recs[0]
            r_rec = recs[1]
            print(
                f"  [{suite_name}] {state:21s} {yr}: "
                f"U max_abs={u_rec['max_abs_err']:.2e} mae={u_rec['mae']:.2e} | "
                f"R max_abs={r_rec['max_abs_err']:.2e} mae={r_rec['mae']:.2e} | "
                f"t={u_rec['total_seconds']:.2f}s rss={u_rec['peak_rss_self_mb']:.0f}MB",
                flush=True,
            )
    return all_records


def run_closed_loop_cluster(
    catalog: ZenodoCatalog,
    cluster_states: Sequence[str],
    years: Sequence[int],
    run_dir: Path,
    suite_name: str,
    in_process: bool = False,
) -> List[Dict[str, Any]]:
    """Run a group of states decade-by-decade in closed loop from 2010 -> 2100.

    For each decade ``yr > 2020``, any neighbor inside ``cluster_states`` uses
    our model's own ``yr-10`` output; external neighbors outside the cluster
    fall back to Zenodo ``yr-10`` reference outputs as boundary conditions.
    """
    all_records: List[Dict[str, Any]] = []
    mosaic_dir = run_dir / "_mosaics" / suite_name
    prev_urban_outputs: Dict[str, Path] = {}
    prev_rural_outputs: Dict[str, Path] = {}

    for yr in years:
        curr_urban_outputs: Dict[str, Path] = {}
        curr_rural_outputs: Dict[str, Path] = {}
        for state in cluster_states:
            sp = catalog.resolve_state(state)
            if yr == 2020:
                u_in = sp.urban_2010_raster
                r_in = sp.rural_2010_raster
                prov = None
                mosaic_s = 0.0
            else:
                tm0 = time.perf_counter()
                u_in, prov = build_neighbor_mosaic(
                    catalog,
                    state,
                    yr - 10,
                    "urban",
                    mosaic_dir / state / f"{state}_urban_{yr - 10}_mosaic.tif",
                    override_rasters=prev_urban_outputs,
                )
                r_in, _ = build_neighbor_mosaic(
                    catalog,
                    state,
                    yr - 10,
                    "rural",
                    mosaic_dir / state / f"{state}_rural_{yr - 10}_mosaic.tif",
                    override_rasters=prev_rural_outputs,
                )
                mosaic_s = time.perf_counter() - tm0

            recs, out_paths = _run_one_step(
                catalog=catalog,
                suite=suite_name,
                state=state,
                year=yr,
                base_urban_raster=u_in,
                base_rural_raster=r_in,
                out_dir=run_dir,
                provenance=prov,
                in_process=in_process,
            )
            for r in recs:
                r["mosaic_seconds"] = mosaic_s
            all_records.extend(recs)
            curr_urban_outputs[state] = out_paths["urban"]
            curr_rural_outputs[state] = out_paths["rural"]

            u_rec = recs[0]
            r_rec = recs[1]
            print(
                f"  [{suite_name}] {state:21s} {yr}: "
                f"U max_abs={u_rec['max_abs_err']:.2e} mae={u_rec['mae']:.2e} | "
                f"R max_abs={r_rec['max_abs_err']:.2e} mae={r_rec['mae']:.2e} | "
                f"nbrs(model/ref)={u_rec['n_model_neighbors']}/{u_rec['n_ref_neighbors']} | "
                f"t={u_rec['total_seconds']:.2f}s",
                flush=True,
            )
        prev_urban_outputs = curr_urban_outputs
        prev_rural_outputs = curr_rural_outputs

    return all_records


def run_calibration_benchmarks(
    catalog: ZenodoCatalog,
    states: Sequence[str],
    run_dir: Path,
) -> List[Dict[str, Any]]:
    """Run calibration failure probe & published objective reproduction checks."""
    cal_results: List[Dict[str, Any]] = []
    cal_dir = run_dir / "calibration"
    cal_dir.mkdir(parents=True, exist_ok=True)

    for idx, state in enumerate(states):
        st_dir = cal_dir / state
        st_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            "calibration",
            "--data-dir",
            str(catalog.data_dir),
            "--state-name",
            state,
            "--output-directory",
            str(st_dir),
        ]
        if idx == 0:
            cmd.append("--probe-model-calibrate")
        res = _invoke_worker(cmd)
        cal_results.append(res)

        san = res["nodata_sanitized"]
        raw = res["raw_as_in_calibrate_py"]
        print(
            f"  [calibration] {state:21s}: "
            f"raw_rur={raw['rural'].get('computed_objective')} raw_urb={raw['urban'].get('computed_objective')} | "
            f"san_rur_rel={san['rural'].get('rel_diff')} san_urb_rel={san['urban'].get('rel_diff')}",
            flush=True,
        )
    return cal_results


def summarize_records(records: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Compute per-suite rollup summary statistics."""
    by_suite: Dict[str, List[Dict[str, Any]]] = {}
    for r in records:
        by_suite.setdefault(r["suite"], []).append(r)

    summary: Dict[str, Any] = {}
    for suite, rows in by_suite.items():
        max_abs = [r["max_abs_err"] for r in rows if np.isfinite(r["max_abs_err"])]
        maes = [r["mae"] for r in rows if np.isfinite(r["mae"])]
        mass = [r["pred_mass_err"] for r in rows if np.isfinite(r["pred_mass_err"])]
        # Each step emits 3 rows (urban, rural, total) sharing the same wall time
        step_times = {
            (r["state"], r["year"]): r["total_seconds"] for r in rows
        }
        summary[suite] = {
            "n_rows": len(rows),
            "n_steps": len(step_times),
            "n_states": len({r["state"] for r in rows}),
            "worst_max_abs_err": float(max(max_abs)) if max_abs else None,
            "median_max_abs_err": float(np.median(max_abs)) if max_abs else None,
            "worst_mae": float(max(maes)) if maes else None,
            "worst_mass_err": float(max(mass)) if mass else None,
            "any_nan": any(r["pred_nan_n"] > 0 for r in rows),
            "any_neg": any(r["pred_neg_n"] > 0 for r in rows),
            "total_step_seconds": float(sum(step_times.values())),
            "max_peak_rss_self_mb": float(max(r["peak_rss_self_mb"] for r in rows)),
        }
    return summary


CSV_COLUMNS = [
    "suite",
    "scenario",
    "state",
    "year",
    "setting",
    "n_within_cells",
    "alpha",
    "beta",
    "pop_change_csv",
    "negative_mod",
    "target_pop_csv",
    "pred_pop_within",
    "ref_pop_within",
    "pred_mass_err",
    "max_abs_err",
    "mae",
    "rmse",
    "p99_abs_err",
    "l1_total_err",
    "rel_l1_err",
    "r_squared",
    "pearson_r",
    "pred_nonzero_n",
    "ref_nonzero_n",
    "support_jaccard",
    "pred_neg_n",
    "pred_nan_n",
    "pred_outside_non_nodata_n",
    "pred_outside_non_nodata_sum",
    "ref_outside_non_nodata_n",
    "ref_outside_non_nodata_sum",
    "n_model_neighbors",
    "n_ref_neighbors",
    "init_seconds",
    "downscale_seconds",
    "mosaic_seconds",
    "total_seconds",
    "peak_rss_self_mb",
    "peak_rss_children_mb",
]


def save_outputs(
    payload: Dict[str, Any],
    base_path: Path,
) -> tuple[Path, Path]:
    base_path.parent.mkdir(parents=True, exist_ok=True)
    stem = str(base_path)
    if stem.endswith(".json"):
        stem = stem[:-5]
    elif stem.endswith(".csv"):
        stem = stem[:-4]
    json_path = Path(f"{stem}.json")
    csv_path = Path(f"{stem}.csv")

    with open(json_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    with open(csv_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=CSV_COLUMNS, extrasaction="ignore")
        writer.writeheader()
        for row in payload["records"]:
            writer.writerow(row)

    return json_path, csv_path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run SSP3 benchmark for population_gravity.")
    parser.add_argument(
        "--data-dir",
        default=None,
        help="Path to unpacked zoraghein-oneill_population_gravity_inputs_outputs archive.",
    )
    parser.add_argument(
        "--tier",
        choices=["tier0", "tier1", "new_england", "all"],
        default="tier1",
        help="State set tier to execute (default: tier1).",
    )
    parser.add_argument(
        "--mode",
        choices=["step2020", "teacher_forced", "closed_loop", "calibration", "all"],
        default="all",
        help="Benchmark execution mode (default: all).",
    )
    parser.add_argument(
        "--states",
        nargs="+",
        default=None,
        help="Explicit state list overriding --tier.",
    )
    parser.add_argument(
        "--years",
        nargs="+",
        type=int,
        default=None,
        help="Explicit list of decades (e.g. 2020 2030).",
    )
    parser.add_argument(
        "--run-dir",
        default=None,
        help="Working directory for generated rasters (default: benchmarks/runs/<timestamp>).",
    )
    parser.add_argument(
        "--keep-rasters",
        action="store_true",
        help="Keep generated GeoTIFF rasters in --run-dir (otherwise clean temporary mosaics/rasters).",
    )
    parser.add_argument(
        "--save-baseline",
        default=None,
        help="Base output path (without extension) for JSON+CSV ledger.",
    )
    parser.add_argument(
        "--in-process",
        action="store_true",
        help="Run steps in-process instead of spawning a subprocess per step (much faster for 51-state sweeps).",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    catalog = ZenodoCatalog(args.data_dir)
    t_wall0 = time.perf_counter()

    ts = dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    if args.run_dir:
        run_dir = Path(args.run_dir)
        run_dir.mkdir(parents=True, exist_ok=True)
        cleanup_dir = None
    elif args.keep_rasters:
        run_dir = REPO_ROOT / "benchmarks" / "runs" / f"ssp3_{args.tier}_{args.mode}_{ts}"
        run_dir.mkdir(parents=True, exist_ok=True)
        cleanup_dir = None
    else:
        cleanup_dir = tempfile.TemporaryDirectory(prefix="popgrav_bench_")
        run_dir = Path(cleanup_dir.name)

    records: List[Dict[str, Any]] = []
    calibration_results: List[Dict[str, Any]] = []

    try:
        print(f"=== SSP3 Benchmark | tier={args.tier} | mode={args.mode} ===", flush=True)
        print(f"Archive: {catalog.data_dir}", flush=True)

        if args.states:
            target_states = [s.lower() for s in args.states]
        elif args.tier == "tier0":
            target_states = list(TIER0_STATES)
        elif args.tier == "tier1":
            target_states = list(TIER1_CORE_STATES)
        elif args.tier == "new_england":
            target_states = list(NEW_ENGLAND_CLUSTER)
        else:
            target_states = catalog.list_states()

        if args.years:
            years = args.years
        elif args.tier == "tier0":
            years = [2020, 2030]
        elif args.mode == "step2020":
            years = [2020]
        else:
            years = list(DECADES)

        if args.mode == "step2020":
            records.extend(
                run_teacher_forced(
                    catalog, target_states, [2020], run_dir, "step2020", in_process=args.in_process
                )
            )
        elif args.mode == "teacher_forced":
            records.extend(
                run_teacher_forced(
                    catalog, target_states, years, run_dir, "teacher_forced", in_process=args.in_process
                )
            )
        elif args.mode == "closed_loop":
            suite_lbl = (
                "closed_loop_new_england"
                if set(target_states) == set(NEW_ENGLAND_CLUSTER)
                else f"closed_loop_{args.tier}"
            )
            records.extend(
                run_closed_loop_cluster(
                    catalog, target_states, years, run_dir, suite_lbl, in_process=args.in_process
                )
            )
        elif args.mode == "calibration":
            cal_states = args.states or list(CALIBRATION_BENCHMARK_STATES)
            calibration_results = run_calibration_benchmarks(catalog, cal_states, run_dir)
        elif args.mode == "all":
            # Full Tier 1 comprehensive suite
            print("\n--- 1/5 Teacher-forced 2020-2100 (Tier 1 Core) ---", flush=True)
            records.extend(
                run_teacher_forced(
                    catalog, target_states, years, run_dir, "teacher_forced", in_process=args.in_process
                )
            )

            print("\n--- 2/5 Closed-loop 2010-2100 (Standalone Hawaii) ---", flush=True)
            records.extend(
                run_closed_loop_cluster(
                    catalog, ["hawaii"], list(DECADES), run_dir, "closed_loop_hawaii", in_process=args.in_process
                )
            )

            print("\n--- 3/5 Closed-loop 2010-2100 (New England CONUS Border Cluster) ---", flush=True)
            records.extend(
                run_closed_loop_cluster(
                    catalog,
                    list(NEW_ENGLAND_CLUSTER),
                    list(DECADES),
                    run_dir,
                    "closed_loop_new_england",
                    in_process=args.in_process,
                )
            )

            print("\n--- 4/5 Large-State Scale Benchmark 2010->2020 (California) ---", flush=True)
            records.extend(
                run_teacher_forced(
                    catalog, list(TIER1_SCALE_STATES), [2020], run_dir, "scale_2020", in_process=args.in_process
                )
            )

            print("\n--- 5/5 Historical Calibration Objective & API Probes ---", flush=True)
            calibration_results = run_calibration_benchmarks(
                catalog, list(CALIBRATION_BENCHMARK_STATES), run_dir
            )

        wall_total = time.perf_counter() - t_wall0
        summary = summarize_records(records)

        payload = {
            "schema_version": "1.0",
            "benchmark_name": "ssp3_reproducibility",
            "tier": args.tier,
            "mode": args.mode,
            "data_dir": str(catalog.data_dir),
            "git": _git_metadata(),
            "environment": _env_metadata(),
            "total_wall_seconds": wall_total,
            "summary": summary,
            "calibration": calibration_results,
            "records": records,
        }

        if args.save_baseline:
            out_base = Path(args.save_baseline)
        else:
            out_base = (
                REPO_ROOT
                / "benchmarks"
                / "runs"
                / f"ssp3_{args.tier}_{args.mode}_{ts}"
                / "results"
            )

        json_path, csv_path = save_outputs(payload, out_base)
        print("\n=== Suite Summary ===", flush=True)
        for sname, sstats in summary.items():
            print(
                f"  {sname:26s}: steps={sstats['n_steps']:3d} | "
                f"worst_max_abs={sstats['worst_max_abs_err']:.3e} | "
                f"worst_mae={sstats['worst_mae']:.3e} | "
                f"worst_mass={sstats['worst_mass_err']:.3e} | "
                f"time={sstats['total_step_seconds']:.1f}s | "
                f"max_rss={sstats['max_peak_rss_self_mb']:.0f}MB",
                flush=True,
            )
        print(f"\nSaved JSON ledger: {json_path}", flush=True)
        print(f"Saved CSV ledger : {csv_path}", flush=True)
        print(f"Total wall time  : {wall_total:.1f}s", flush=True)
    finally:
        if cleanup_dir is not None:
            cleanup_dir.cleanup()


if __name__ == "__main__":
    main()
