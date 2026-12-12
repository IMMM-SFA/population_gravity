"""Isolated worker CLI invoked by ``run_ssp3_benchmark.py``.

Running each ``population_gravity.Model.downscale()`` step (or calibration probe)
in a fresh subprocess ensures:
1. Accurate per-step peak RSS memory telemetry (no contamination from larger states).
2. Isolation from ``Logger.close_logger()`` calling global ``logging.shutdown()``.
3. Zero leaked file descriptors or lingering ``pathos`` worker pools across runs.
"""

from __future__ import annotations

import argparse
import io
import json
import os
import resource
import sys
import time
import traceback
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np

from benchmarks.catalog import ZenodoCatalog


def _rss_mb(who: int) -> float:
    raw = resource.getrusage(who).ru_maxrss
    # macOS reports ru_maxrss in bytes; Linux reports kilobytes
    if sys.platform == "darwin":
        return float(raw) / (1024.0 * 1024.0)
    return float(raw) / 1024.0


def run_downscale_step(args: argparse.Namespace) -> dict:
    from population_gravity import Model

    t_start = time.perf_counter()
    buf = io.StringIO()

    t_init0 = time.perf_counter()
    with redirect_stdout(buf):
        model = Model(
            grid_coordinates_file=args.grid_coordinates_file,
            base_rural_pop_raster=args.base_rural_pop_raster,
            base_urban_pop_raster=args.base_urban_pop_raster,
            historical_suitability_raster=args.historical_suitability_raster,
            projected_population_file=args.projected_population_file,
            one_dimension_indices_file=args.one_dimension_indices_file,
            output_directory=args.output_directory,
            alpha_urban=args.alpha_urban,
            alpha_rural=args.alpha_rural,
            beta_urban=args.beta_urban,
            beta_rural=args.beta_rural,
            kernel_distance_meters=args.kernel_distance_meters,
            scenario=args.scenario,
            state_name=args.state_name,
            historic_base_year=args.historic_base_year,
            projection_year=args.projection_year,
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

    out_dir = Path(args.output_directory)
    st_l = args.state_name.lower()
    sc_l = args.scenario.lower()
    yr = args.projection_year
    return {
        "status": "ok",
        "init_seconds": t_init,
        "downscale_seconds": t_ds,
        "total_seconds": t_total,
        "peak_rss_self_mb": _rss_mb(resource.RUSAGE_SELF),
        "peak_rss_children_mb": _rss_mb(resource.RUSAGE_CHILDREN),
        "outputs": {
            "urban": str(out_dir / f"{st_l}_1km_{sc_l}_urban_{yr}.tif"),
            "rural": str(out_dir / f"{st_l}_1km_{sc_l}_rural_{yr}.tif"),
            "total": str(out_dir / f"{st_l}_1km_{sc_l}_total_{yr}.tif"),
        },
    }


def run_calibration_probe(args: argparse.Namespace) -> dict:
    """Evaluate untouched calibration paths and published objective reproduction."""
    import pandas as pd
    from population_gravity import Model
    import population_gravity.downscale_utilities as utils

    catalog = ZenodoCatalog(args.data_dir)
    sp = catalog.resolve_state(args.state_name)
    pub = catalog.get_published_calibration(args.state_name)
    widx = catalog.get_within_indices(args.state_name)

    result: dict = {
        "state": args.state_name,
        "published": {
            "alpha_rural": pub.alpha_rural,
            "beta_rural": pub.beta_rural,
            "alpha_urban": pub.alpha_urban,
            "beta_urban": pub.beta_urban,
            "rural_value": pub.rural_value,
            "urban_value": pub.urban_value,
        },
    }

    # 1. Probe documented README Example 3 Model.calibrate() invocation
    if args.probe_model_calibrate:
        try:
            with redirect_stdout(io.StringIO()):
                m = Model(
                    grid_coordinates_file=str(sp.coordinates_csv),
                    historical_suitability_raster=str(sp.mask_raster),
                    one_dimension_indices_file=str(sp.within_indices_txt),
                    output_directory=args.output_directory,
                    kernel_distance_meters=100000,
                    state_name=args.state_name,
                    scenario="SSP2",
                    calibration_urban_year_one_raster=str(sp.urban_2000_raster),
                    calibration_urban_year_two_raster=str(sp.urban_2010_raster),
                    calibration_rural_year_one_raster=str(sp.rural_2000_raster),
                    calibration_rural_year_two_raster=str(sp.rural_2010_raster),
                    brute_n_alphas=2,
                    brute_n_betas=2,
                    write_logfile=False,
                )
                m.calibrate()
            result["model_calibrate_readme_example"] = {"status": "ok"}
        except Exception as exc:
            result["model_calibrate_readme_example"] = {
                "status": "error",
                "error_type": type(exc).__name__,
                "error_message": str(exc),
                "traceback_tail": traceback.format_exc().splitlines()[-6:],
            }

    # 2. Evaluate utils.pop_min_function at the published (alpha, beta)
    #    both raw (as downscale_calibrate.py currently does) and nodata-sanitized
    rur_2000 = utils.raster_to_array(str(sp.rural_2000_raster)).flatten()
    rur_2010 = utils.raster_to_array(str(sp.rural_2010_raster)).flatten()
    urb_2000 = utils.raster_to_array(str(sp.urban_2000_raster)).flatten()
    urb_2010_2d = utils.raster_to_array(str(sp.urban_2010_raster))
    urb_2010 = urb_2010_2d.flatten()
    mask_flat = utils.raster_to_array(str(sp.mask_raster)).flatten()

    df_coords = pd.read_csv(sp.coordinates_csv)
    df_coords.sort_values("FID", inplace=True)
    coords_arr = df_coords[["XCoord", "YCoord", "FID"]].values

    df_idx = utils.all_index_retriever(urb_2010_2d, ["row", "column"])
    dm = utils.dist_matrix_calculator(widx[0], 100000, df_idx, coords_arr)

    for variant, sanitize in [("raw_as_in_calibrate_py", False), ("nodata_sanitized", True)]:
        if sanitize:
            r1 = np.where(rur_2000 < 0.0, 0.0, rur_2000)
            r2 = np.where(rur_2010 < 0.0, 0.0, rur_2010)
            u1 = np.where(urb_2000 < 0.0, 0.0, urb_2000)
            u2 = np.where(urb_2010 < 0.0, 0.0, urb_2010)
        else:
            r1, r2, u1, u2 = rur_2000, rur_2010, urb_2000, urb_2010

        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            tot1 = r1 + u1

        var_res = {}
        for setting, a1, a2, ab, pub_val in [
            ("rural", r1, r2, (pub.alpha_rural, pub.beta_rural), pub.rural_value),
            ("urban", u1, u2, (pub.alpha_urban, pub.beta_urban), pub.urban_value),
        ]:
            t0 = time.perf_counter()
            try:
                with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                    val = float(
                        utils.pop_min_function(
                            ab, a1, a2, tot1, mask_flat.copy(), dm, widx
                        )
                    )
                var_res[setting] = {
                    "computed_objective": None if np.isnan(val) else val,
                    "is_nan": bool(np.isnan(val)),
                    "published_objective": pub_val,
                    "abs_diff": None if np.isnan(val) else abs(val - pub_val),
                    "rel_diff": (
                        None
                        if (np.isnan(val) or pub_val == 0.0)
                        else abs(val - pub_val) / abs(pub_val)
                    ),
                    "seconds": time.perf_counter() - t0,
                }
            except Exception as exc:
                var_res[setting] = {
                    "error_type": type(exc).__name__,
                    "error_message": str(exc),
                    "seconds": time.perf_counter() - t0,
                }
        result[variant] = var_res

    result["peak_rss_self_mb"] = _rss_mb(resource.RUSAGE_SELF)
    result["peak_rss_children_mb"] = _rss_mb(resource.RUSAGE_CHILDREN)
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_ds = sub.add_parser("downscale")
    p_ds.add_argument("--grid-coordinates-file", required=True)
    p_ds.add_argument("--base-rural-pop-raster", required=True)
    p_ds.add_argument("--base-urban-pop-raster", required=True)
    p_ds.add_argument("--historical-suitability-raster", required=True)
    p_ds.add_argument("--projected-population-file", required=True)
    p_ds.add_argument("--one-dimension-indices-file", required=True)
    p_ds.add_argument("--output-directory", required=True)
    p_ds.add_argument("--alpha-urban", type=float, required=True)
    p_ds.add_argument("--alpha-rural", type=float, required=True)
    p_ds.add_argument("--beta-urban", type=float, required=True)
    p_ds.add_argument("--beta-rural", type=float, required=True)
    p_ds.add_argument("--kernel-distance-meters", type=float, default=100000.0)
    p_ds.add_argument("--scenario", required=True)
    p_ds.add_argument("--state-name", required=True)
    p_ds.add_argument("--historic-base-year", type=int, required=True)
    p_ds.add_argument("--projection-year", type=int, required=True)

    p_cal = sub.add_parser("calibration")
    p_cal.add_argument("--data-dir", required=True)
    p_cal.add_argument("--state-name", required=True)
    p_cal.add_argument("--output-directory", required=True)
    p_cal.add_argument("--probe-model-calibrate", action="store_true")

    args = parser.parse_args()
    if args.cmd == "downscale":
        payload = run_downscale_step(args)
    else:
        payload = run_calibration_probe(args)

    # Emit a single unambiguous sentinel-prefixed JSON line
    print("BENCHMARK_JSON:" + json.dumps(payload), flush=True)


if __name__ == "__main__":
    main()
