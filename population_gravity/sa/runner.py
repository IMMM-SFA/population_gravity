"""Run the global sensitivity analysis in parallel, with a checkpoint for each state.

For each state this runs the Morris and Sobol samples through the simulator, then
computes Morris, Sobol and Borgonovo indices for every metric and decade, ensemble
statistics for every cell, and Sobol indices and spatial modes for tiles.

Run from the command line with::

    python -m population_gravity.sa --states all --N 512 --workers 12
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
import importlib.metadata
import io
import json
import os
from pathlib import Path
import platform
import sys
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple
import warnings

import numpy as np
import pandas as pd

import population_gravity
from population_gravity.sa.engine import (
    DEFAULT_POP_MIN_THRESHOLD,
    StateContext,
    load_state_context,
    simulate_9_decades,
)
from population_gravity.sa.metrics import (
    HEADLINE_METRICS,
    METRIC_NAMES,
    compute_all_metrics,
    compute_spatial_pca_sobol,
    vectorized_jansen_sobol,
)
from population_gravity.sa.problem import (
    DECADES,
    DEFAULT_STATES,
    FACTOR_NAMES,
    SPATIAL_SNAPSHOT_DECADES,
    STATE_ARCHETYPES,
    build_sa_problem,
    generate_morris_samples,
    generate_sobol_samples,
    saltelli_base_indices,
)

# ---------------------------------------------------------------------------
# Module-level worker state (macOS spawn-safe: loaded once per worker process)
# ---------------------------------------------------------------------------
_WORKER_CTX: Optional[StateContext] = None
_WORKER_SNAP_DECADES: Tuple[int, ...] = SPATIAL_SNAPSHOT_DECADES
_WORKER_POP_THRESH: float = DEFAULT_POP_MIN_THRESHOLD


def _init_worker(
    state_name: str,
    data_dir: Optional[str],
    tile_km: Optional[int],
    snapshot_decades: Tuple[int, ...],
    pop_min_threshold: float,
) -> None:
    """Initialize each worker process once with static state rasters & geometry."""
    global _WORKER_CTX, _WORKER_SNAP_DECADES, _WORKER_POP_THRESH
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    _WORKER_CTX = load_state_context(state_name, data_dir=data_dir, tile_km=tile_km)
    _WORKER_SNAP_DECADES = snapshot_decades
    _WORKER_POP_THRESH = float(pop_min_threshold)


def _eval_batch(
    task: Tuple[np.ndarray, np.ndarray, np.ndarray, bool],
) -> Dict[str, Any]:
    """Evaluate a chunk of 9D parameter vectors in a worker process."""
    run_indices, params_batch, keep_1km_flags, keep_tiles = task
    ctx = _WORKER_CTX
    if ctx is None:
        raise RuntimeError("Worker StateContext was not initialized.")

    n_batch = int(params_batch.shape[0])
    n_dec = len(DECADES)
    n_met = len(METRIC_NAMES)
    metrics_out = np.empty((n_batch, n_dec, n_met), dtype=np.float64)

    tile_total_out: Dict[int, np.ndarray] = {}
    tile_urban_out: Dict[int, np.ndarray] = {}
    if keep_tiles:
        for yr in _WORKER_SNAP_DECADES:
            tile_total_out[yr] = np.empty((n_batch, ctx.tile_map.n_tiles), dtype=np.float32)
            tile_urban_out[yr] = np.empty((n_batch, ctx.tile_map.n_tiles), dtype=np.float32)

    km1_items: List[Tuple[int, Dict[int, np.ndarray], Dict[int, np.ndarray]]] = []
    worst_mass = 0.0

    for i in range(n_batch):
        keep_1km = bool(keep_1km_flags[i])
        res = simulate_9_decades(
            ctx,
            params_batch[i],
            snapshot_decades=_WORKER_SNAP_DECADES if (keep_tiles or keep_1km) else (),
            return_1km_snapshots=keep_1km,
            pop_min_threshold=_WORKER_POP_THRESH,
        )
        metrics_out[i] = res["metrics"]
        if res["max_rel_mass_err"] > worst_mass:
            worst_mass = res["max_rel_mass_err"]
        if keep_tiles:
            for yr in _WORKER_SNAP_DECADES:
                tile_total_out[yr][i] = res["tile_total"][yr]
                tile_urban_out[yr][i] = res["tile_urban"][yr]
        if keep_1km:
            km1_items.append((int(run_indices[i]), res["km1_total"], res["km1_urban"]))

    return {
        "run_indices": run_indices,
        "metrics": metrics_out,
        "tile_total": tile_total_out,
        "tile_urban": tile_urban_out,
        "km1_items": km1_items,
        "max_rel_mass_err": worst_mass,
    }


def _make_chunks(
    samples: np.ndarray,
    keep_1km_mask: np.ndarray,
    keep_tiles: bool,
    chunk_size: int,
) -> List[Tuple[np.ndarray, np.ndarray, np.ndarray, bool]]:
    n_total = samples.shape[0]
    chunks = []
    for start in range(0, n_total, chunk_size):
        end = min(n_total, start + chunk_size)
        idx = np.arange(start, end, dtype=np.int64)
        chunks.append((idx, samples[start:end], keep_1km_mask[start:end], keep_tiles))
    return chunks


def _run_ensemble(
    ctx: StateContext,
    samples: np.ndarray,
    keep_1km_mask: np.ndarray,
    keep_tiles: bool,
    n_workers: int,
    data_dir: Optional[str | Path],
    tile_km: Optional[int],
    snapshot_decades: Tuple[int, ...],
    pop_min_threshold: float,
    desc: str,
    show_progress: bool = True,
) -> Dict[str, Any]:
    """Run all parameter rows either in parallel (spawn pool) or sequentially (``n_workers <= 1``)."""
    n_runs = samples.shape[0]
    n_dec = len(DECADES)
    n_met = len(METRIC_NAMES)

    metrics_all = np.empty((n_runs, n_dec, n_met), dtype=np.float64)
    tile_total_all: Dict[int, np.ndarray] = {}
    tile_urban_all: Dict[int, np.ndarray] = {}
    if keep_tiles:
        for yr in snapshot_decades:
            tile_total_all[yr] = np.empty((n_runs, ctx.tile_map.n_tiles), dtype=np.float32)
            tile_urban_all[yr] = np.empty((n_runs, ctx.tile_map.n_tiles), dtype=np.float32)

    n_1km = int(keep_1km_mask.sum())
    km1_run_to_pos = {
        int(ridx): pos for pos, ridx in enumerate(np.nonzero(keep_1km_mask)[0])
    }
    km1_total_all: Dict[int, np.ndarray] = {}
    km1_urban_all: Dict[int, np.ndarray] = {}
    if n_1km > 0:
        for yr in snapshot_decades:
            km1_total_all[yr] = np.empty((n_1km, ctx.within_indices.size), dtype=np.float32)
        km1_urban_all[snapshot_decades[-1]] = np.empty(
            (n_1km, ctx.within_indices.size), dtype=np.float32
        )

    worst_mass = 0.0

    # Adaptive chunk size: smaller for big states so progress updates smoothly
    if ctx.within_indices.size > 200_000:
        chunk_size = 8
    elif ctx.within_indices.size > 50_000:
        chunk_size = 16
    else:
        chunk_size = 32

    chunks = _make_chunks(samples, keep_1km_mask, keep_tiles, chunk_size)

    pbar = None
    if show_progress:
        try:
            from tqdm import tqdm

            pbar = tqdm(total=n_runs, desc=desc, unit="run", dynamic_ncols=True)
        except ImportError:
            pbar = None

    def _consume(res_chunk: Dict[str, Any]) -> None:
        nonlocal worst_mass
        ridx = res_chunk["run_indices"]
        metrics_all[ridx] = res_chunk["metrics"]
        if res_chunk["max_rel_mass_err"] > worst_mass:
            worst_mass = res_chunk["max_rel_mass_err"]
        if keep_tiles:
            for yr in snapshot_decades:
                tile_total_all[yr][ridx] = res_chunk["tile_total"][yr]
                tile_urban_all[yr][ridx] = res_chunk["tile_urban"][yr]
        for run_i, k_tot, k_urb in res_chunk["km1_items"]:
            pos = km1_run_to_pos[run_i]
            for yr in snapshot_decades:
                km1_total_all[yr][pos] = k_tot[yr]
            last_yr = snapshot_decades[-1]
            km1_urban_all[last_yr][pos] = k_urb[last_yr]
        if pbar is not None:
            pbar.update(len(ridx))

    try:
        if n_workers <= 1 or ctx.state == "synthetic":
            # In-process path (also used by unit tests with synthetic contexts)
            global _WORKER_CTX, _WORKER_SNAP_DECADES, _WORKER_POP_THRESH
            _WORKER_CTX = ctx
            _WORKER_SNAP_DECADES = snapshot_decades
            _WORKER_POP_THRESH = pop_min_threshold
            for ch in chunks:
                _consume(_eval_batch(ch))
        else:
            data_dir_str = str(data_dir) if data_dir is not None else None
            with ProcessPoolExecutor(
                max_workers=int(n_workers),
                initializer=_init_worker,
                initargs=(
                    ctx.state,
                    data_dir_str,
                    ctx.tile_map.tile_km if tile_km is None else int(tile_km),
                    snapshot_decades,
                    float(pop_min_threshold),
                ),
            ) as ex:
                for res_chunk in ex.map(_eval_batch, chunks):
                    _consume(res_chunk)
    finally:
        if pbar is not None:
            pbar.close()

    return {
        "metrics": metrics_all,
        "tile_total": tile_total_all,
        "tile_urban": tile_urban_all,
        "km1_total": km1_total_all,
        "km1_urban": km1_urban_all,
        "max_rel_mass_err": worst_mass,
    }


def _summarize_1km_ensemble(
    arr_2d: np.ndarray,
    base_2010_w: np.ndarray,
) -> Dict[str, np.ndarray]:
    """Compute exact native 1 km ensemble statistics, Lorenz curves, and Zipf CCDFs."""
    # arr_2d: (n_base, n_within) float32
    mean = arr_2d.mean(axis=0, dtype=np.float64).astype(np.float32)
    std = arr_2d.std(axis=0, dtype=np.float64).astype(np.float32)
    cv = (std / (mean + 1.0)).astype(np.float32)

    q_vals = np.quantile(arr_2d, [0.05, 0.25, 0.50, 0.75, 0.95], axis=0).astype(np.float32)
    q05, q25, q50, q75, q95 = q_vals
    iqr = (q75 - q25).astype(np.float32)
    pi90 = (q95 - q05).astype(np.float32)
    p_ge10 = (arr_2d >= 10.0).mean(axis=0, dtype=np.float64).astype(np.float32)
    p_growth = (arr_2d > base_2010_w[None, :]).mean(axis=0, dtype=np.float64).astype(np.float32)

    # Ensemble Lorenz curves (101 evenly spaced cumulative cell-fraction grid points)
    n_base, n_cells = arr_2d.shape
    lorenz_grid = np.linspace(0.0, 1.0, 101)
    sample_idx = np.clip(np.round(lorenz_grid * n_cells).astype(np.int64), 0, n_cells)
    lorenz_all = np.empty((n_base, 101), dtype=np.float64)
    for i in range(n_base):
        sv = np.sort(arr_2d[i].astype(np.float64))
        cs = np.concatenate([[0.0], np.cumsum(sv)])
        tot = cs[-1]
        lorenz_all[i] = (cs[sample_idx] / tot) if tot > 0.0 else 0.0
    lorenz_q = np.quantile(lorenz_all, [0.05, 0.25, 0.50, 0.75, 0.95], axis=0).astype(np.float32)

    # Historical 2010 Lorenz curve
    sv0 = np.sort(base_2010_w.astype(np.float64))
    cs0 = np.concatenate([[0.0], np.cumsum(sv0)])
    lorenz_2010 = ((cs0[sample_idx] / cs0[-1]) if cs0[-1] > 0.0 else np.zeros(101)).astype(np.float32)

    # Empirical density CCDF / Zipf curves on fixed log-spaced thresholds
    zipf_bins = np.logspace(-1, 4.5, 45)  # 0.1 to ~31,600 persons/km^2
    zipf_all = np.empty((n_base, zipf_bins.size), dtype=np.float64)
    for i in range(n_base):
        # Fast searchsorted on sorted row
        sv = np.sort(arr_2d[i].astype(np.float64))
        pos = np.searchsorted(sv, zipf_bins, side="left")
        zipf_all[i] = (n_cells - pos) / float(n_cells)
    zipf_q = np.quantile(zipf_all, [0.05, 0.25, 0.50, 0.75, 0.95], axis=0).astype(np.float32)
    pos0 = np.searchsorted(sv0, zipf_bins, side="left")
    zipf_2010 = ((n_cells - pos0) / float(n_cells)).astype(np.float32)

    return {
        "mean": mean,
        "std": std,
        "cv": cv,
        "q05": q05,
        "q25": q25,
        "q50": q50,
        "q75": q75,
        "q95": q95,
        "iqr": iqr,
        "pi90": pi90,
        "p_ge10": p_ge10,
        "p_growth": p_growth,
        "lorenz_grid": lorenz_grid.astype(np.float32),
        "lorenz_q": lorenz_q,
        "lorenz_2010": lorenz_2010,
        "zipf_bins": zipf_bins.astype(np.float32),
        "zipf_q": zipf_q,
        "zipf_2010": zipf_2010,
    }


def _analyze_salib_outputs(
    state: str,
    problem: Dict[str, Any],
    sobol_X: np.ndarray,
    sobol_metrics: np.ndarray,
    morris_X: np.ndarray,
    morris_metrics: np.ndarray,
    N: int,
    calc_second_order: bool,
    num_resamples: int,
    seed: int,
    snapshot_decades: Tuple[int, ...],
) -> Dict[str, pd.DataFrame]:
    """Run SALib Sobol (S1/S2/ST + convergence), Morris, and Borgonovo Delta analyses."""
    from SALib.analyze import delta as delta_analyze
    from SALib.analyze import morris as morris_analyze
    from SALib.analyze import sobol as sobol_analyze

    D = int(problem["num_vars"])
    names = list(problem["names"])
    step = 2 * D + 2 if calc_second_order else D + 2
    idx_a, idx_b = saltelli_base_indices(sobol_X.shape[0], D, calc_second_order)
    idx_base = np.concatenate([idx_a, idx_b])
    X_base = sobol_X[idx_base]

    sobol_rows: List[Dict[str, Any]] = []
    s2_rows: List[Dict[str, Any]] = []
    budget_rows: List[Dict[str, Any]] = []
    morris_rows: List[Dict[str, Any]] = []
    delta_rows: List[Dict[str, Any]] = []
    conv_rows: List[Dict[str, Any]] = []

    snap_set = set(snapshot_decades)
    headline_set = set(HEADLINE_METRICS)

    # Convergence subsample sizes (powers of 2 up to N)
    conv_ns = sorted({max(8, N // div) for div in (8, 4, 2, 1) if N // div >= 8})
    if N not in conv_ns:
        conv_ns.append(N)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")

        for dec_idx, yr in enumerate(DECADES):
            for met_idx, met_name in enumerate(METRIC_NAMES):
                Y_sob = sobol_metrics[:, dec_idx, met_idx]
                Y_mor = morris_metrics[:, dec_idx, met_idx]
                Y_base = Y_sob[idx_base]

                is_const = float(np.std(Y_sob)) <= 1e-15

                # 1. Sobol S1, S2, ST
                if is_const:
                    s1 = np.zeros(D)
                    s1_c = np.zeros(D)
                    st = np.zeros(D)
                    st_c = np.zeros(D)
                    s2 = np.zeros((D, D))
                    s2_c = np.zeros((D, D))
                else:
                    sres = sobol_analyze.analyze(
                        problem,
                        Y_sob,
                        calc_second_order=calc_second_order,
                        num_resamples=num_resamples,
                        conf_level=0.95,
                        seed=seed + dec_idx * 100 + met_idx,
                    )
                    s1 = np.nan_to_num(sres["S1"], nan=0.0)
                    s1_c = np.nan_to_num(sres["S1_conf"], nan=0.0)
                    st = np.nan_to_num(sres["ST"], nan=0.0)
                    st_c = np.nan_to_num(sres["ST_conf"], nan=0.0)
                    if calc_second_order and "S2" in sres:
                        s2 = np.nan_to_num(sres["S2"], nan=0.0)
                        s2_c = np.nan_to_num(sres["S2_conf"], nan=0.0)
                    else:
                        s2 = np.zeros((D, D))
                        s2_c = np.zeros((D, D))

                for j, fname in enumerate(names):
                    sobol_rows.append(
                        {
                            "state": state,
                            "decade": yr,
                            "metric": met_name,
                            "factor": fname,
                            "S1": float(s1[j]),
                            "S1_conf": float(s1_c[j]),
                            "ST": float(st[j]),
                            "ST_conf": float(st_c[j]),
                            "interaction": float(st[j] - s1[j]),
                        }
                    )

                s2_pos_sum = 0.0
                s2_raw_sum = 0.0
                for i in range(D):
                    for j in range(i + 1, D):
                        val = float(s2[i, j])
                        s2_raw_sum += val
                        if val > 0.0:
                            s2_pos_sum += val
                        s2_rows.append(
                            {
                                "state": state,
                                "decade": yr,
                                "metric": met_name,
                                "factor_i": names[i],
                                "factor_j": names[j],
                                "S2": val,
                                "S2_conf": float(s2_c[i, j]),
                            }
                        )

                sum_s1 = float(np.clip(s1, 0.0, None).sum())
                sum_s1_raw = float(s1.sum())
                non_add = float(max(0.0, 1.0 - sum_s1))
                h3_plus = float(max(0.0, 1.0 - sum_s1 - s2_pos_sum))
                qs = np.quantile(Y_base, [0.05, 0.25, 0.50, 0.75, 0.95])
                budget_rows.append(
                    {
                        "state": state,
                        "decade": yr,
                        "metric": met_name,
                        "sum_S1": sum_s1,
                        "sum_S1_raw": sum_s1_raw,
                        "sum_S2_pos": s2_pos_sum,
                        "sum_S2_raw": s2_raw_sum,
                        "non_additive": non_add,
                        "H3_plus": h3_plus,
                        "mean": float(Y_base.mean()),
                        "std": float(Y_base.std()),
                        "q05": float(qs[0]),
                        "q25": float(qs[1]),
                        "q50": float(qs[2]),
                        "q75": float(qs[3]),
                        "q95": float(qs[4]),
                    }
                )

                # 2. Morris elementary effects
                if float(np.std(Y_mor)) <= 1e-15:
                    mu = np.zeros(D)
                    mu_star = np.zeros(D)
                    mu_star_c = np.zeros(D)
                    sigma = np.zeros(D)
                else:
                    mres = morris_analyze.analyze(
                        problem,
                        morris_X,
                        Y_mor,
                        num_resamples=min(num_resamples, 200),
                        conf_level=0.95,
                        num_levels=4,
                        seed=seed + dec_idx * 100 + met_idx,
                    )
                    mu = np.nan_to_num(mres["mu"], nan=0.0)
                    mu_star = np.nan_to_num(mres["mu_star"], nan=0.0)
                    mu_star_c = np.nan_to_num(mres["mu_star_conf"], nan=0.0)
                    sigma = np.nan_to_num(mres["sigma"], nan=0.0)

                for j, fname in enumerate(names):
                    ms = float(mu_star[j])
                    sg = float(sigma[j])
                    morris_rows.append(
                        {
                            "state": state,
                            "decade": yr,
                            "metric": met_name,
                            "factor": fname,
                            "mu": float(mu[j]),
                            "mu_star": ms,
                            "mu_star_conf": float(mu_star_c[j]),
                            "sigma": sg,
                            "sigma_over_mu_star": float(sg / ms) if ms > 1e-12 else 0.0,
                        }
                    )

                # 3. Borgonovo Delta moment-independent analysis (on snapshot decades, 2N base runs)
                if yr in snap_set:
                    if (
                        float(np.std(Y_base)) <= 1e-15
                        or Y_base.size < 32
                        or np.unique(Y_base).size < 5
                    ):
                        d_val = np.zeros(D)
                        d_conf = np.zeros(D)
                        d_s1 = np.zeros(D)
                        d_s1c = np.zeros(D)
                    else:
                        dres = None
                        for jitter_scale in (0.0, 1e-9):
                            y_in = Y_base
                            if jitter_scale > 0.0:
                                rng_j = np.random.default_rng(seed + dec_idx * 100 + met_idx)
                                y_in = Y_base + rng_j.normal(
                                    0.0, jitter_scale * max(float(np.std(Y_base)), 1e-12), size=Y_base.size
                                )
                            try:
                                with warnings.catch_warnings(), redirect_stdout(io.StringIO()):
                                    warnings.simplefilter("ignore")
                                    dres = delta_analyze.analyze(
                                        problem,
                                        X_base,
                                        y_in,
                                        num_resamples=min(num_resamples, 100),
                                        conf_level=0.95,
                                        seed=seed + dec_idx * 100 + met_idx,
                                    )
                                break
                            except (np.linalg.LinAlgError, ValueError):
                                dres = None

                        if dres is None:
                            d_val = np.zeros(D)
                            d_conf = np.zeros(D)
                            d_s1 = np.zeros(D)
                            d_s1c = np.zeros(D)
                        else:
                            if "delta" in dres:
                                # SALib <= 1.5
                                d_val = np.nan_to_num(dres["delta"], nan=0.0)
                                d_conf = np.nan_to_num(dres["delta_conf"], nan=0.0)
                            else:
                                # SALib >= 1.6: prefer bias-corrected delta_balanced, fallback to delta_raw
                                d_bal = np.asarray(
                                    dres.get("delta_balanced", np.full(D, np.nan)), dtype=np.float64
                                )
                                d_raw = np.asarray(
                                    dres.get("delta_raw", np.zeros(D)), dtype=np.float64
                                )
                                d_val = np.nan_to_num(np.where(np.isfinite(d_bal), d_bal, d_raw), nan=0.0)
                                c_bal = np.asarray(
                                    dres.get("delta_balanced_conf", np.full(D, np.nan)), dtype=np.float64
                                )
                                c_raw = np.asarray(
                                    dres.get("delta_raw_conf", np.zeros(D)), dtype=np.float64
                                )
                                d_conf = np.nan_to_num(np.where(np.isfinite(c_bal), c_bal, c_raw), nan=0.0)
                            d_s1 = np.nan_to_num(dres["S1"], nan=0.0)
                            d_s1c = np.nan_to_num(dres["S1_conf"], nan=0.0)

                    for j, fname in enumerate(names):
                        delta_rows.append(
                            {
                                "state": state,
                                "decade": yr,
                                "metric": met_name,
                                "factor": fname,
                                "delta": float(d_val[j]),
                                "delta_conf": float(d_conf[j]),
                                "S1_delta": float(d_s1[j]),
                                "S1_delta_conf": float(d_s1c[j]),
                            }
                        )

                # 4. Sobol convergence curves on headline metrics at snapshot decades
                if yr in snap_set and met_name in headline_set:
                    for n_sub in conv_ns:
                        y_sub = Y_sob[: n_sub * step]
                        if float(np.std(y_sub)) <= 1e-15:
                            cs1 = np.zeros(D)
                            cs1c = np.zeros(D)
                            cst = np.zeros(D)
                            cstc = np.zeros(D)
                        else:
                            cres = sobol_analyze.analyze(
                                problem,
                                y_sub,
                                calc_second_order=calc_second_order,
                                num_resamples=min(num_resamples, 200),
                                conf_level=0.95,
                                seed=seed + n_sub + met_idx,
                            )
                            cs1 = np.nan_to_num(cres["S1"], nan=0.0)
                            cs1c = np.nan_to_num(cres["S1_conf"], nan=0.0)
                            cst = np.nan_to_num(cres["ST"], nan=0.0)
                            cstc = np.nan_to_num(cres["ST_conf"], nan=0.0)
                        for j, fname in enumerate(names):
                            conv_rows.append(
                                {
                                    "state": state,
                                    "decade": yr,
                                    "metric": met_name,
                                    "N_sub": int(n_sub),
                                    "n_evals": int(n_sub * step),
                                    "factor": fname,
                                    "S1": float(cs1[j]),
                                    "S1_conf": float(cs1c[j]),
                                    "ST": float(cst[j]),
                                    "ST_conf": float(cstc[j]),
                                }
                            )

    return {
        "sobol_indices": pd.DataFrame(sobol_rows),
        "sobol_s2": pd.DataFrame(s2_rows),
        "variance_budgets": pd.DataFrame(budget_rows),
        "morris_indices": pd.DataFrame(morris_rows),
        "delta_indices": pd.DataFrame(delta_rows),
        "convergence": pd.DataFrame(conv_rows),
    }


def is_state_complete(
    state_dir: Path,
    N: int,
    morris_r: int,
    seed: int,
) -> bool:
    """Check whether a directory holds a finished run with matching settings.

    Only ``N``, ``morris_r`` and ``seed`` are compared. A change to any other setting is not
    detected.

    Parameters
    ----------
    state_dir
        Directory of the state's results.
    N
        Expected Sobol base sample size.
    morris_r
        Expected number of Morris trajectories.
    seed
        Expected random seed.

    Returns
    -------
    bool
        ``True`` if every result file exists and the settings match.
    """
    manifest_path = state_dir / "run_manifest.json"
    if not manifest_path.is_file():
        return False
    required = [
        "sobol_samples.npy",
        "sobol_metrics.parquet",
        "sobol_indices.parquet",
        "sobol_s2.parquet",
        "variance_budgets.parquet",
        "morris_indices.parquet",
        "delta_indices.parquet",
        "convergence.parquet",
        "spatial_ensemble_1km.npz",
        "spatial_sobol_tiles.npz",
    ]
    if not all((state_dir / f).is_file() for f in required):
        return False
    try:
        m = json.loads(manifest_path.read_text(encoding="utf-8"))
        return (
            m.get("status") == "complete"
            and int(m.get("N", -1)) == int(N)
            and int(m.get("morris_r", -1)) == int(morris_r)
            and int(m.get("seed", -1)) == int(seed)
        )
    except Exception:
        return False


def run_state_gsa(
    state: str,
    output_root: str | Path,
    *,
    N: int = 512,
    morris_r: int = 40,
    n_workers: int = 12,
    seed: int = 2026,
    calc_second_order: bool = True,
    num_resamples: int = 500,
    snapshot_decades: Tuple[int, ...] = SPATIAL_SNAPSHOT_DECADES,
    data_dir: Optional[str | Path] = None,
    tile_km: Optional[int] = None,
    pop_min_threshold: float = DEFAULT_POP_MIN_THRESHOLD,
    resume: bool = True,
    show_progress: bool = True,
    ctx_override: Optional[StateContext] = None,
) -> Dict[str, Any]:
    """Run the full sensitivity analysis for one state and save the results.

    Parameters
    ----------
    state
        State folder name, lowercase with underscores.
    output_root
        Directory for results. Files go in a subdirectory named after the state.
    N
        Sobol base sample size. Use a power of two. Each state needs ``20 * N`` simulations.
    morris_r
        Number of Morris trajectories. Each adds 10 simulations.
    n_workers
        Number of worker processes. Use 1 to run in the current process.
    seed
        Random seed for sampling and bootstrapping.
    calc_second_order
        Compute second-order indices.
    num_resamples
        Bootstrap resamples for confidence intervals. Capped at 200 for Morris, convergence
        and spatial modes, and at 100 for Borgonovo delta.
    snapshot_decades
        Years for which maps and Borgonovo delta are computed.
    data_dir
        Archive directory. See ``resolve_data_dir()``.
    tile_km
        Tile size in cells. Defaults to 5 or 10 depending on the state.
    pop_min_threshold
        v2-mode population threshold.
    resume
        Return the saved result if ``is_state_complete()`` finds one.
    show_progress
        Show progress bars.
    ctx_override
        Use these state inputs instead of loading them. Intended for tests.

    Returns
    -------
    dict
        The run manifest: settings, state statistics, timings, versions and mass error.

    Raises
    ------
    RuntimeError
        If any metric is not finite.
    """
    st = state.strip().lower()
    state_dir = Path(output_root) / st
    state_dir.mkdir(parents=True, exist_ok=True)

    if resume and is_state_complete(state_dir, N, morris_r, seed):
        manifest = json.loads((state_dir / "run_manifest.json").read_text(encoding="utf-8"))
        print(f"[SKIP/CACHED] {st}: already completed for N={N}, morris_r={morris_r}, seed={seed}")
        return manifest

    t_total_0 = time.perf_counter()
    ctx = ctx_override if ctx_override is not None else load_state_context(st, data_dir=data_dir, tile_km=tile_km)
    problem = build_sa_problem()
    D = int(problem["num_vars"])

    sobol_X = generate_sobol_samples(N=N, seed=seed, calc_second_order=calc_second_order)
    morris_X = generate_morris_samples(r=morris_r, num_levels=4, seed=seed)

    # Identify independent A & B base Sobol rows for native 1 km ensemble maps
    idx_a, idx_b = saltelli_base_indices(sobol_X.shape[0], D, calc_second_order)
    keep_1km_sobol = np.zeros(sobol_X.shape[0], dtype=bool)
    keep_1km_sobol[idx_a] = True
    keep_1km_sobol[idx_b] = True
    keep_1km_morris = np.zeros(morris_X.shape[0], dtype=bool)

    print(
        f"\n=== [{st.upper()}] Starting GSA (N={N} -> {sobol_X.shape[0]:,} Sobol + "
        f"{morris_X.shape[0]:,} Morris = {sobol_X.shape[0]+morris_X.shape[0]:,} 9-decade runs | "
        f"within={ctx.within_indices.size:,} cells | tiles={ctx.tile_map.n_tiles:,} @ {ctx.tile_map.tile_km}km | "
        f"workers={n_workers}) ==="
    )

    # 1. Run Morris ensemble
    t_mor0 = time.perf_counter()
    mor_res = _run_ensemble(
        ctx=ctx,
        samples=morris_X,
        keep_1km_mask=keep_1km_morris,
        keep_tiles=False,
        n_workers=n_workers,
        data_dir=data_dir,
        tile_km=tile_km,
        snapshot_decades=snapshot_decades,
        pop_min_threshold=pop_min_threshold,
        desc=f"{st:13s} Morris",
        show_progress=show_progress,
    )
    t_mor = time.perf_counter() - t_mor0

    # 2. Run Sobol ensemble
    t_sob0 = time.perf_counter()
    sob_res = _run_ensemble(
        ctx=ctx,
        samples=sobol_X,
        keep_1km_mask=keep_1km_sobol,
        keep_tiles=True,
        n_workers=n_workers,
        data_dir=data_dir,
        tile_km=tile_km,
        snapshot_decades=snapshot_decades,
        pop_min_threshold=pop_min_threshold,
        desc=f"{st:13s} Sobol ",
        show_progress=show_progress,
    )
    t_sob = time.perf_counter() - t_sob0

    # Audit numerical integrity
    n_nonfinite = int(
        (~np.isfinite(sob_res["metrics"])).sum() + (~np.isfinite(mor_res["metrics"])).sum()
    )
    if n_nonfinite > 0:
        raise RuntimeError(f"[{st}] Detected {n_nonfinite} non-finite metric values!")

    worst_mass = float(max(mor_res["max_rel_mass_err"], sob_res["max_rel_mass_err"]))

    # 3. SALib statistical analyses (Sobol S1/S2/ST + convergence, Morris, Borgonovo Delta)
    t_ana0 = time.perf_counter()
    dfs = _analyze_salib_outputs(
        state=st,
        problem=problem,
        sobol_X=sobol_X,
        sobol_metrics=sob_res["metrics"],
        morris_X=morris_X,
        morris_metrics=mor_res["metrics"],
        N=N,
        calc_second_order=calc_second_order,
        num_resamples=num_resamples,
        seed=seed,
        snapshot_decades=snapshot_decades,
    )

    # 4. Native 1 km ensemble statistics (on 2N independent base draws)
    km1_payload: Dict[str, Any] = {
        "rows_w": ctx.rows_w.astype(np.int32),
        "cols_w": ctx.cols_w.astype(np.int32),
        "raster_shape": np.asarray(ctx.raster_shape, dtype=np.int32),
        "plot_bbox": np.asarray(ctx.plot_bbox, dtype=np.int32),
        "urban_2010_w": ctx.urban_2010_w.astype(np.float32),
        "rural_2010_w": ctx.rural_2010_w.astype(np.float32),
        "total_2010_w": (ctx.urban_2010_w + ctx.rural_2010_w).astype(np.float32),
        "mask_base": ctx.mask_base.astype(np.float32),
        "snapshot_decades": np.asarray(snapshot_decades, dtype=np.int32),
    }
    base_tot_2010 = ctx.urban_2010_w + ctx.rural_2010_w
    for yr in snapshot_decades:
        stats_tot = _summarize_1km_ensemble(sob_res["km1_total"][yr], base_tot_2010)
        for k, v in stats_tot.items():
            km1_payload[f"total_{yr}_{k}"] = v
    last_yr = snapshot_decades[-1]
    stats_urb = _summarize_1km_ensemble(sob_res["km1_urban"][last_yr], ctx.urban_2010_w)
    for k, v in stats_urb.items():
        km1_payload[f"urban_{last_yr}_{k}"] = v

    # Free 1 km transient arrays promptly
    sob_res["km1_total"].clear()
    sob_res["km1_urban"].clear()

    # 5. Tile-level vectorized Jansen Sobol maps & Spatial PCA (EOF1..EOF5)
    tile_payload: Dict[str, Any] = {
        "tile_km": np.asarray(ctx.tile_map.tile_km, dtype=np.int32),
        "tile_grid_shape": np.asarray(ctx.tile_map.grid_shape, dtype=np.int32),
        "tile_rows": ctx.tile_map.tile_rows.astype(np.int32),
        "tile_cols": ctx.tile_map.tile_cols.astype(np.int32),
        "tile_cell_counts": ctx.tile_map.tile_cell_counts.astype(np.int32),
        "origin_rc": np.asarray(ctx.tile_map.origin_rc, dtype=np.int32),
        "snapshot_decades": np.asarray(snapshot_decades, dtype=np.int32),
        "factor_names": np.asarray(FACTOR_NAMES),
    }

    idx_base = np.concatenate([idx_a, idx_b])
    for setting, tile_dict in (("total", sob_res["tile_total"]), ("urban", sob_res["tile_urban"])):
        for yr in snapshot_decades:
            Y_t = tile_dict[yr]  # (n_runs, n_tiles) float32
            s1_t, st_t = vectorized_jansen_sobol(Y_t, D=D, calc_second_order=calc_second_order)
            y_base_t = Y_t[idx_base].astype(np.float64)
            t_mean = y_base_t.mean(axis=0).astype(np.float32)
            t_std = y_base_t.std(axis=0).astype(np.float32)
            dom_idx = np.argmax(st_t, axis=0).astype(np.int16)
            # Mark zero-variance tiles with -1
            dom_idx[t_std <= 1e-8] = -1
            sum_s1_t = np.clip(s1_t, 0.0, None).sum(axis=0)
            inter_t = np.clip(1.0 - sum_s1_t, 0.0, 1.0).astype(np.float32)
            inter_t[t_std <= 1e-8] = 0.0

            prefix = f"{setting}_{yr}"
            tile_payload[f"{prefix}_S1"] = s1_t.astype(np.float32)
            tile_payload[f"{prefix}_ST"] = st_t.astype(np.float32)
            tile_payload[f"{prefix}_mean"] = t_mean
            tile_payload[f"{prefix}_std"] = t_std
            tile_payload[f"{prefix}_dominant"] = dom_idx
            tile_payload[f"{prefix}_interaction"] = inter_t

            # Spatial PCA / EOF decomposition for total population snapshots
            if setting == "total":
                eof_res = compute_spatial_pca_sobol(
                    Y_t,
                    problem,
                    n_components=5,
                    calc_second_order=calc_second_order,
                    num_resamples=min(num_resamples, 200),
                    seed=seed + yr,
                )
                tile_payload[f"{prefix}_eof_loadings"] = eof_res["loadings"]
                tile_payload[f"{prefix}_eof_explained"] = eof_res["explained_variance_ratio"].astype(np.float32)
                tile_payload[f"{prefix}_eof_pc_S1"] = eof_res["pc_S1"].astype(np.float32)
                tile_payload[f"{prefix}_eof_pc_S1_conf"] = eof_res["pc_S1_conf"].astype(np.float32)
                tile_payload[f"{prefix}_eof_pc_ST"] = eof_res["pc_ST"].astype(np.float32)
                tile_payload[f"{prefix}_eof_pc_ST_conf"] = eof_res["pc_ST_conf"].astype(np.float32)
                tile_payload[f"{prefix}_eof_pc_S2"] = eof_res["pc_S2"].astype(np.float32)
                tile_payload[f"{prefix}_eof_gen_S1"] = eof_res["generalized_S1"].astype(np.float32)
                tile_payload[f"{prefix}_eof_gen_ST"] = eof_res["generalized_ST"].astype(np.float32)

    t_ana = time.perf_counter() - t_ana0

    # 6. Persist compact checkpoint files
    # Save sobol_metrics as flat Parquet: (n_runs * 9, 2 + n_metrics)
    n_runs = sobol_X.shape[0]
    n_dec = len(DECADES)
    met_flat = sob_res["metrics"].reshape(n_runs * n_dec, len(METRIC_NAMES))
    met_df = pd.DataFrame(met_flat, columns=list(METRIC_NAMES))
    met_df.insert(0, "decade", np.tile(np.asarray(DECADES, dtype=np.int32), n_runs))
    met_df.insert(0, "run_id", np.repeat(np.arange(n_runs, dtype=np.int32), n_dec))
    met_df.to_parquet(state_dir / "sobol_metrics.parquet", index=False)

    np.save(state_dir / "sobol_samples.npy", sobol_X.astype(np.float32))
    np.save(state_dir / "morris_samples.npy", morris_X.astype(np.float32))

    for name, df in dfs.items():
        df.to_parquet(state_dir / f"{name}.parquet", index=False)

    np.savez_compressed(state_dir / "spatial_ensemble_1km.npz", **km1_payload)
    np.savez_compressed(state_dir / "spatial_sobol_tiles.npz", **tile_payload)

    # Also store 2010 baseline metric vector for easy reference in notebook
    baseline_2010_metrics = {
        m: float(v)
        for m, v in zip(
            METRIC_NAMES,
            compute_all_metrics(ctx.urban_2010_w, ctx.rural_2010_w, ctx.metric_baseline),
        )
    }

    t_total = time.perf_counter() - t_total_0
    manifest = {
        "status": "complete",
        "state": st,
        "display_name": STATE_ARCHETYPES.get(st, {}).get("display_name", st.title()),
        "abbr": STATE_ARCHETYPES.get(st, {}).get("abbr", st[:2].upper()),
        "archetype": STATE_ARCHETYPES.get(st, {}).get("archetype", ""),
        "N": int(N),
        "morris_r": int(morris_r),
        "seed": int(seed),
        "calc_second_order": bool(calc_second_order),
        "num_resamples": int(num_resamples),
        "n_sobol_runs": int(sobol_X.shape[0]),
        "n_morris_runs": int(morris_X.shape[0]),
        "n_total_runs": int(sobol_X.shape[0] + morris_X.shape[0]),
        "n_workers": int(n_workers),
        "legacy_compat": False,
        "pop_min_threshold": float(pop_min_threshold),
        "crs": ctx.crs,
        "raster_shape": list(ctx.raster_shape),
        "n_within_cells": int(ctx.within_indices.size),
        "tile_km": int(ctx.tile_map.tile_km),
        "n_tiles": int(ctx.tile_map.n_tiles),
        "urban_2010_pop": float(ctx.urban_2010_sum),
        "rural_2010_pop": float(ctx.rural_2010_sum),
        "total_2010_pop": float(ctx.urban_2010_sum + ctx.rural_2010_sum),
        "buffer_2010_pop": float(ctx.buffer_2010_sum),
        "buffer_to_state_ratio": float(
            ctx.buffer_2010_sum / max(ctx.urban_2010_sum + ctx.rural_2010_sum, 1.0)
        ),
        "baseline_2010_metrics": baseline_2010_metrics,
        "max_rel_mass_err": worst_mass,
        "nonfinite_count": n_nonfinite,
        "timing_seconds": {
            "morris_sim": round(t_mor, 2),
            "sobol_sim": round(t_sob, 2),
            "analysis_and_io": round(t_ana, 2),
            "total": round(t_total, 2),
            "ms_per_9dec_run_wall": round(1000.0 * t_sob / max(sobol_X.shape[0], 1), 2),
        },
        "versions": {
            "python": platform.python_version(),
            "population_gravity": population_gravity.__version__,
            "SALib": importlib.metadata.version("SALib"),
            "numpy": np.__version__,
            "pandas": pd.__version__,
        },
        "completed_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    (state_dir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    print(
        f"=== [{st.upper()}] DONE in {t_total/60.0:.2f} min "
        f"(Sobol {t_sob/60.0:.2f}m @ {manifest['timing_seconds']['ms_per_9dec_run_wall']:.1f}ms/run wall | "
        f"max_mass_err={worst_mass:.2e} | 0 NaNs) ==="
    )
    return manifest


def run_multi_state_gsa(
    states: Sequence[str] = DEFAULT_STATES,
    output_root: str | Path = Path("notebooks/sa_outputs"),
    *,
    N: int = 512,
    morris_r: int = 40,
    n_workers: int = 12,
    seed: int = 2026,
    num_resamples: int = 500,
    data_dir: Optional[str | Path] = None,
    resume: bool = True,
    show_progress: bool = True,
) -> Dict[str, Dict[str, Any]]:
    """Run the sensitivity analysis for several states, one after another.

    Also writes ``multi_state_manifest.json`` to ``output_root``.

    Parameters
    ----------
    states
        States to run.
    output_root
        Directory for results.
    N
        Sobol base sample size. Use a power of two. Each state needs ``20 * N`` simulations.
    morris_r
        Number of Morris trajectories. Each adds 10 simulations.
    n_workers
        Number of worker processes used within each state.
    seed
        Random seed.
    num_resamples
        Bootstrap resamples for confidence intervals.
    data_dir
        Archive directory. See ``resolve_data_dir()``.
    resume
        Skip states that already have matching results.
    show_progress
        Show progress bars.

    Returns
    -------
    dict of str to dict
        Run manifest of each state.
    """
    out_root = Path(output_root)
    out_root.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    manifests: Dict[str, Dict[str, Any]] = {}
    for st in states:
        manifests[st] = run_state_gsa(
            st,
            out_root,
            N=N,
            morris_r=morris_r,
            n_workers=n_workers,
            seed=seed,
            num_resamples=num_resamples,
            data_dir=data_dir,
            resume=resume,
            show_progress=show_progress,
        )
    summary_path = out_root / "multi_state_manifest.json"
    summary_path.write_text(
        json.dumps(
            {
                "states": list(states),
                "N": int(N),
                "morris_r": int(morris_r),
                "seed": int(seed),
                "total_wall_seconds": round(time.perf_counter() - t0, 2),
                "manifests": manifests,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    return manifests


def load_state_results(
    state: str,
    output_root: str | Path = Path("notebooks/sa_outputs"),
) -> Dict[str, Any]:
    """Load everything saved by ``run_state_gsa()`` for one state.

    Parameters
    ----------
    state
        State name.
    output_root
        Directory that holds the results.

    Returns
    -------
    dict
        ``manifest``, ``sobol_samples``, ``sobol_metrics``, ``sobol_indices``,
        ``sobol_s2``, ``variance_budgets``, ``morris_indices``, ``delta_indices``,
        ``convergence``, ``spatial_1km`` and ``spatial_tiles``.

    Raises
    ------
    FileNotFoundError
        If there is no completed run for the state.
    """
    state_dir = Path(output_root) / state.strip().lower()
    if not (state_dir / "run_manifest.json").is_file():
        raise FileNotFoundError(f"No completed GSA results found in {state_dir}")
    return {
        "manifest": json.loads((state_dir / "run_manifest.json").read_text(encoding="utf-8")),
        "sobol_samples": np.load(state_dir / "sobol_samples.npy"),
        "sobol_metrics": pd.read_parquet(state_dir / "sobol_metrics.parquet"),
        "sobol_indices": pd.read_parquet(state_dir / "sobol_indices.parquet"),
        "sobol_s2": pd.read_parquet(state_dir / "sobol_s2.parquet"),
        "variance_budgets": pd.read_parquet(state_dir / "variance_budgets.parquet"),
        "morris_indices": pd.read_parquet(state_dir / "morris_indices.parquet"),
        "delta_indices": pd.read_parquet(state_dir / "delta_indices.parquet"),
        "convergence": pd.read_parquet(state_dir / "convergence.parquet"),
        "spatial_1km": dict(np.load(state_dir / "spatial_ensemble_1km.npz")),
        "spatial_tiles": dict(np.load(state_dir / "spatial_sobol_tiles.npz")),
    }


def _parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Run parallel multi-state Global Sensitivity Analysis for population_gravity (v2 mode)."
    )
    p.add_argument(
        "--states",
        nargs="+",
        default=["all"],
        help="State names (or 'all' for all 8 target states).",
    )
    p.add_argument("--N", type=int, default=512, help="Sobol base sample size (power of 2).")
    p.add_argument("--morris-r", type=int, default=40, help="Number of Morris trajectories.")
    p.add_argument("--workers", type=int, default=12, help="Parallel worker processes.")
    p.add_argument("--seed", type=int, default=2026, help="Random seed.")
    p.add_argument("--resamples", type=int, default=500, help="Bootstrap resamples for 95%% CIs.")
    p.add_argument(
        "--output-dir",
        type=str,
        default="notebooks/sa_outputs",
        help="Root directory for per-state checkpoints.",
    )
    p.add_argument("--data-dir", type=str, default=None, help="Override Zenodo data directory.")
    p.add_argument("--no-resume", action="store_true", help="Re-run even if checkpoint exists.")
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Run the command-line interface.

    Parameters
    ----------
    argv
        Command-line arguments. Defaults to ``sys.argv[1:]``.
    """
    args = _parse_args(argv)
    states = list(DEFAULT_STATES) if args.states == ["all"] else [s.lower() for s in args.states]
    run_multi_state_gsa(
        states=states,
        output_root=args.output_dir,
        N=args.N,
        morris_r=args.morris_r,
        n_workers=args.workers,
        seed=args.seed,
        num_resamples=args.resamples,
        data_dir=args.data_dir,
        resume=not args.no_resume,
        show_progress=True,
    )


if __name__ == "__main__":
    main()
