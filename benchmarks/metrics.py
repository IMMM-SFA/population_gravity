"""Accuracy, mass-conservation, sparsity, and boundary-leakage metrics."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Sequence

import numpy as np
import rasterio


def _safe_pearson(x: np.ndarray, y: np.ndarray) -> float:
    x_std = float(np.std(x))
    y_std = float(np.std(y))
    if x_std == 0.0 and y_std == 0.0:
        return 1.0 if np.allclose(x, y, atol=1e-7) else 0.0
    if x_std == 0.0 or y_std == 0.0:
        return 0.0
    r = float(np.corrcoef(x, y)[0, 1])
    return 0.0 if np.isnan(r) else r


def _safe_r2(pred: np.ndarray, ref: np.ndarray) -> float:
    ss_res = float(np.sum((pred - ref) ** 2))
    ss_tot = float(np.sum((ref - np.mean(ref)) ** 2))
    if ss_tot == 0.0:
        return 1.0 if ss_res == 0.0 else 0.0
    return 1.0 - (ss_res / ss_tot)


def _outside_valid_stats(
    flat_arr: np.ndarray, nodata: float | None, within_idx: np.ndarray
) -> tuple[int, float]:
    """Count and sum non-nodata cells outside ``within_indices`` (mask leakage check)."""
    outside_mask = np.ones(flat_arr.size, dtype=bool)
    outside_mask[within_idx] = False
    outside_vals = flat_arr[outside_mask]
    if nodata is None:
        valid = np.isfinite(outside_vals) & (outside_vals != 0.0)
    elif np.isnan(nodata):
        valid = ~np.isnan(outside_vals)
    else:
        # Handle float32 nodata (~ -3.4028235e38) robustly
        valid = np.isfinite(outside_vals) & (outside_vals != nodata) & (outside_vals > -1e30)
    n_valid = int(np.sum(valid))
    sum_valid = float(np.sum(outside_vals[valid], dtype=np.float64)) if n_valid > 0 else 0.0
    return n_valid, sum_valid


def compare_rasters(
    pred_raster: Path,
    ref_raster: Path,
    within_indices: Sequence[int],
    target_pop_csv: float,
) -> Dict[str, Any]:
    """Compare a predicted GeoTIFF against a Zenodo reference GeoTIFF.

    All primary accuracy metrics are evaluated strictly inside ``within_indices``.
    Cells outside ``within_indices`` are audited separately to quantify template
    mask-value leakage in ``array_to_raster()``.
    """
    widx = np.asarray(within_indices, dtype=np.int64)

    with rasterio.open(pred_raster) as psrc:
        pred_2d = psrc.read(1)
        pred_nodata = psrc.nodata
        pred_shape = pred_2d.shape
        pred_dtype = str(pred_2d.dtype)

    with rasterio.open(ref_raster) as rsrc:
        ref_2d = rsrc.read(1)
        ref_nodata = rsrc.nodata
        ref_shape = ref_2d.shape

    if pred_shape != ref_shape:
        raise ValueError(
            f"Raster shape mismatch: pred={pred_shape} ({pred_raster}) "
            f"vs ref={ref_shape} ({ref_raster})"
        )

    pred_flat = pred_2d.ravel()
    ref_flat = ref_2d.ravel()

    pred_w = pred_flat[widx].astype(np.float64)
    ref_w = ref_flat[widx].astype(np.float64)

    pred_nan_n = int(np.isnan(pred_w).sum())
    pred_inf_n = int(np.isinf(pred_w).sum())
    pred_neg_n = int((pred_w < 0.0).sum())

    valid_both = np.isfinite(pred_w) & np.isfinite(ref_w)
    if np.any(valid_both):
        diff = pred_w[valid_both] - ref_w[valid_both]
        abs_diff = np.abs(diff)
        max_abs_err = float(np.max(abs_diff))
        mae = float(np.mean(abs_diff))
        rmse = float(np.sqrt(np.mean(diff ** 2)))
        p99_abs_err = float(np.percentile(abs_diff, 99))
        l1_total_err = float(np.sum(abs_diff))
        ref_sum = float(np.sum(ref_w[valid_both]))
        rel_l1_err = float(l1_total_err / ref_sum) if ref_sum > 0.0 else float(l1_total_err)
        r_squared = _safe_r2(pred_w[valid_both], ref_w[valid_both])
        pearson_r = _safe_pearson(pred_w[valid_both], ref_w[valid_both])
    else:
        max_abs_err = mae = rmse = p99_abs_err = l1_total_err = rel_l1_err = float("nan")
        r_squared = pearson_r = float("nan")

    pred_pop_within = float(np.nansum(pred_w))
    ref_pop_within = float(np.nansum(ref_w))

    pred_nz = pred_w > 0.0
    ref_nz = ref_w > 0.0
    inter = int(np.sum(pred_nz & ref_nz))
    union = int(np.sum(pred_nz | ref_nz))
    support_jaccard = float(inter / union) if union > 0 else 1.0

    pred_out_n, pred_out_sum = _outside_valid_stats(pred_flat, pred_nodata, widx)
    ref_out_n, ref_out_sum = _outside_valid_stats(ref_flat, ref_nodata, widx)

    return {
        "n_within_cells": int(widx.size),
        "n_total_cells": int(pred_flat.size),
        "raster_shape": list(pred_shape),
        "pred_dtype": pred_dtype,
        "target_pop_csv": float(target_pop_csv),
        "pred_pop_within": pred_pop_within,
        "ref_pop_within": ref_pop_within,
        "pred_mass_err": abs(pred_pop_within - float(target_pop_csv)),
        "ref_mass_err": abs(ref_pop_within - float(target_pop_csv)),
        "pred_vs_ref_sum_diff": pred_pop_within - ref_pop_within,
        "max_abs_err": max_abs_err,
        "mae": mae,
        "rmse": rmse,
        "p99_abs_err": p99_abs_err,
        "l1_total_err": l1_total_err,
        "rel_l1_err": rel_l1_err,
        "r_squared": r_squared,
        "pearson_r": pearson_r,
        "pred_nonzero_n": int(np.sum(pred_nz)),
        "ref_nonzero_n": int(np.sum(ref_nz)),
        "support_jaccard": support_jaccard,
        "pred_neg_n": pred_neg_n,
        "pred_nan_n": pred_nan_n,
        "pred_inf_n": pred_inf_n,
        "pred_outside_non_nodata_n": pred_out_n,
        "pred_outside_non_nodata_sum": pred_out_sum,
        "ref_outside_non_nodata_n": ref_out_n,
        "ref_outside_non_nodata_sum": ref_out_sum,
    }
