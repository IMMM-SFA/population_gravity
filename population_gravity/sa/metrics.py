"""Vectorized spatial distribution metrics, tile aggregation, and spatial Sobol estimators."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np


# Ordered canonical list of 22 scalar metrics tracked at every decade (10 spatial metric families)
METRIC_NAMES: Tuple[str, ...] = (
    # 1. Spatial Gini coefficient (concentration / inequality)
    "gini_total",
    "gini_urban",
    "gini_rural",
    # 2. Normalized Shannon spatial entropy (evenness / dispersion)
    "entropy_total",
    "entropy_urban",
    "entropy_rural",
    # 3. Active settlement footprint fraction (cells >= 1 person; sprawl vs decline collapse)
    "footprint_total",
    "footprint_urban",
    "footprint_rural",
    # 4. Core densification (top-1% cell share & 99th-percentile density)
    "top1pct_share_total",
    "top1pct_share_urban",
    "p99_total",
    "p99_urban",
    # 5. Spatial autocorrelation (Queen-contiguity Global Moran's I)
    "morans_i_total",
    "morans_i_urban",
    # 6. Macro-geographic center-of-mass shift relative to 2010 (km)
    "centroid_shift_km_total",
    "centroid_shift_km_urban",
    # 7. Population-weighted spatial dispersion radius (standard distance, km)
    "dispersion_radius_km_total",
    # 8. Duncan spatial redistribution / dissimilarity index vs 2010
    "redistribution_total",
    "redistribution_urban",
    "redistribution_rural",
    # 9-10. Aggregate composition & Urban-Rural spatial co-location
    "urban_share",
    "urb_rur_corr",
)

METRIC_LABELS: Dict[str, str] = {
    "gini_total": "Spatial Gini (Total)",
    "gini_urban": "Spatial Gini (Urban)",
    "gini_rural": "Spatial Gini (Rural)",
    "entropy_total": "Spatial Entropy (Total)",
    "entropy_urban": "Spatial Entropy (Urban)",
    "entropy_rural": "Spatial Entropy (Rural)",
    "footprint_total": "Active Footprint ≥1p (Total)",
    "footprint_urban": "Active Footprint ≥1p (Urban)",
    "footprint_rural": "Active Footprint ≥1p (Rural)",
    "top1pct_share_total": "Top-1% Cell Pop Share (Total)",
    "top1pct_share_urban": "Top-1% Cell Pop Share (Urban)",
    "p99_total": "99th-Pct Cell Density (Total)",
    "p99_urban": "99th-Pct Cell Density (Urban)",
    "morans_i_total": "Global Moran's I (Total)",
    "morans_i_urban": "Global Moran's I (Urban)",
    "centroid_shift_km_total": "Centroid Shift vs 2010 (km, Total)",
    "centroid_shift_km_urban": "Centroid Shift vs 2010 (km, Urban)",
    "dispersion_radius_km_total": "Dispersion Radius (km, Total)",
    "redistribution_total": "Duncan Redistribution D (Total)",
    "redistribution_urban": "Duncan Redistribution D (Urban)",
    "redistribution_rural": "Duncan Redistribution D (Rural)",
    "urban_share": "Statewide Urban Pop Share",
    "urb_rur_corr": "Urban–Rural Spatial Corr. (r)",
}

# Primary subset of 8 headline metrics for compact multi-panel summary plots
HEADLINE_METRICS: Tuple[str, ...] = (
    "gini_total",
    "entropy_total",
    "footprint_urban",
    "top1pct_share_total",
    "morans_i_total",
    "centroid_shift_km_total",
    "redistribution_total",
    "urb_rur_corr",
)


@dataclass(frozen=True)
class MetricBaseline:
    """Precomputed static geometry & 2010 baseline arrays for fast metric evaluation."""

    n_within: int
    # Tight bounding-box local coordinates for fast 2D Queen-contiguity Moran's I
    box_shape: Tuple[int, int]
    local_rows: np.ndarray
    local_cols: np.ndarray
    within_box_mask: np.ndarray
    queen_s0: float
    # Physical coordinates (km) of within-state cells
    rows_km: np.ndarray
    cols_km: np.ndarray
    # 2010 baseline centroids and normalized shares
    base_centroid_total: Tuple[float, float]
    base_centroid_urban: Tuple[float, float]
    base_shares_total: np.ndarray
    base_shares_urban: np.ndarray
    base_shares_rural: np.ndarray


def build_metric_baseline(
    rows_w: np.ndarray,
    cols_w: np.ndarray,
    res_m: Tuple[float, float],
    urban_2010_w: np.ndarray,
    rural_2010_w: np.ndarray,
) -> MetricBaseline:
    """Precompute geometry, Queen contiguity S0, and 2010 reference shares/centroids."""
    rows_w = np.asarray(rows_w, dtype=np.int64)
    cols_w = np.asarray(cols_w, dtype=np.int64)
    r_min, r_max = int(rows_w.min()), int(rows_w.max())
    c_min, c_max = int(cols_w.min()), int(cols_w.max())

    local_rows = rows_w - r_min
    local_cols = cols_w - c_min
    bh = r_max - r_min + 1
    bw = c_max - c_min + 1
    within_box_mask = np.zeros((bh, bw), dtype=bool)
    within_box_mask[local_rows, local_cols] = True

    # Exact count of ordered Queen-contiguity neighbor pairs strictly inside within_box_mask
    m_int = within_box_mask.astype(np.int64)
    s_h = int(np.sum(m_int[:, :-1] * m_int[:, 1:]))
    s_v = int(np.sum(m_int[:-1, :] * m_int[1:, :]))
    s_d1 = int(np.sum(m_int[:-1, :-1] * m_int[1:, 1:]))
    s_d2 = int(np.sum(m_int[:-1, 1:] * m_int[1:, :-1]))
    queen_s0 = float(2 * (s_h + s_v + s_d1 + s_d2))

    dy_km = abs(float(res_m[1])) / 1000.0
    dx_km = abs(float(res_m[0])) / 1000.0
    rows_km = rows_w.astype(np.float64) * dy_km
    cols_km = cols_w.astype(np.float64) * dx_km

    u0 = np.asarray(urban_2010_w, dtype=np.float64)
    r0 = np.asarray(rural_2010_w, dtype=np.float64)
    t0 = u0 + r0

    def _shares(arr: np.ndarray) -> np.ndarray:
        s = float(arr.sum())
        return arr / s if s > 0.0 else np.zeros_like(arr)

    def _centroid(arr: np.ndarray) -> Tuple[float, float]:
        s = float(arr.sum())
        if s <= 0.0:
            return float(rows_km.mean()), float(cols_km.mean())
        return float(np.dot(arr, rows_km) / s), float(np.dot(arr, cols_km) / s)

    return MetricBaseline(
        n_within=int(rows_w.size),
        box_shape=(bh, bw),
        local_rows=local_rows,
        local_cols=local_cols,
        within_box_mask=within_box_mask,
        queen_s0=queen_s0,
        rows_km=rows_km,
        cols_km=cols_km,
        base_centroid_total=_centroid(t0),
        base_centroid_urban=_centroid(u0),
        base_shares_total=_shares(t0),
        base_shares_urban=_shares(u0),
        base_shares_rural=_shares(r0),
    )


def _gini_top1_p99(values: np.ndarray) -> Tuple[float, float, float]:
    """Compute (Gini, top-1% pop share, P99 cell density) using a single sort."""
    n = values.size
    if n == 0:
        return 0.0, 0.0, 0.0
    total = float(values.sum())
    if total <= 0.0:
        return 0.0, 0.0, 0.0

    sv = np.sort(values)
    idx = np.arange(1, n + 1, dtype=np.float64)
    gini = (2.0 * float(np.dot(idx, sv)) / (n * total)) - (n + 1.0) / n
    gini = float(np.clip(gini, 0.0, 1.0))

    k_top = max(1, int(np.ceil(0.01 * n)))
    top1_share = float(sv[-k_top:].sum() / total)
    p99_idx = min(n - 1, int(np.floor(0.99 * (n - 1))))
    p99_val = float(sv[p99_idx])
    return gini, top1_share, p99_val


def spatial_gini(values: np.ndarray) -> float:
    """Exact spatial Gini coefficient over 1D within-state cell values."""
    return _gini_top1_p99(np.asarray(values, dtype=np.float64))[0]


def normalized_entropy(values: np.ndarray) -> float:
    """Normalized Shannon spatial entropy in ``[0, 1]``."""
    arr = np.asarray(values, dtype=np.float64)
    n = arr.size
    if n <= 1:
        return 0.0
    total = float(arr.sum())
    if total <= 0.0:
        return 0.0
    pos = arr[arr > 0.0]
    if pos.size <= 1:
        return 0.0
    shares = pos / total
    h = -float(np.dot(shares, np.log(shares)))
    return float(np.clip(h / np.log(n), 0.0, 1.0))


def active_footprint_fraction(values: np.ndarray, threshold: float = 1.0) -> float:
    """Fraction of within-state cells with population >= ``threshold``."""
    arr = np.asarray(values, dtype=np.float64)
    if arr.size == 0:
        return 0.0
    return float(np.mean(arr >= threshold))


def global_morans_i_queen(values_w: np.ndarray, base: MetricBaseline) -> float:
    """Exact 8-neighbor Queen-contiguity Global Moran's I via fast 2D box slicing."""
    if base.queen_s0 <= 0.0 or base.n_within <= 1:
        return 0.0
    arr = np.asarray(values_w, dtype=np.float64)
    mean_v = float(arr.mean())
    z_w = arr - mean_v
    denom = float(np.dot(z_w, z_w))
    if denom <= 0.0:
        return 0.0

    z_box = np.zeros(base.box_shape, dtype=np.float64)
    z_box[base.local_rows, base.local_cols] = z_w

    s_h = float(np.sum(z_box[:, :-1] * z_box[:, 1:]))
    s_v = float(np.sum(z_box[:-1, :] * z_box[1:, :]))
    s_d1 = float(np.sum(z_box[:-1, :-1] * z_box[1:, 1:]))
    s_d2 = float(np.sum(z_box[:-1, 1:] * z_box[1:, :-1]))
    numer = 2.0 * (s_h + s_v + s_d1 + s_d2)
    return float((base.n_within / base.queen_s0) * (numer / denom))


def centroid_shift_and_dispersion(
    values_w: np.ndarray,
    base: MetricBaseline,
    ref_centroid: Tuple[float, float],
) -> Tuple[float, float]:
    """Return ``(centroid_shift_km, dispersion_radius_km)`` for within-state population."""
    arr = np.asarray(values_w, dtype=np.float64)
    total = float(arr.sum())
    if total <= 0.0:
        return 0.0, 0.0
    rc = float(np.dot(arr, base.rows_km) / total)
    cc = float(np.dot(arr, base.cols_km) / total)
    shift_km = float(np.hypot(rc - ref_centroid[0], cc - ref_centroid[1]))
    dr = base.rows_km - rc
    dc = base.cols_km - cc
    disp_km = float(np.sqrt(max(0.0, float(np.dot(arr, dr * dr + dc * dc) / total))))
    return shift_km, disp_km


def duncan_redistribution_index(values_w: np.ndarray, base_shares: np.ndarray) -> float:
    """Duncan dissimilarity / spatial redistribution index in ``[0, 1]`` relative to 2010."""
    arr = np.asarray(values_w, dtype=np.float64)
    total = float(arr.sum())
    if total <= 0.0:
        return 1.0 if float(base_shares.sum()) > 0.0 else 0.0
    return float(0.5 * np.abs(arr / total - base_shares).sum())


def urban_rural_correlation(urban_w: np.ndarray, rural_w: np.ndarray) -> float:
    """Pearson correlation between within-state 1 km urban and rural population arrays."""
    u = np.asarray(urban_w, dtype=np.float64)
    r = np.asarray(rural_w, dtype=np.float64)
    u_c = u - u.mean()
    r_c = r - r.mean()
    du = float(np.dot(u_c, u_c))
    dr = float(np.dot(r_c, r_c))
    if du <= 0.0 or dr <= 0.0:
        return 0.0
    return float(np.clip(np.dot(u_c, r_c) / np.sqrt(du * dr), -1.0, 1.0))


def compute_all_metrics(
    urban_w: np.ndarray,
    rural_w: np.ndarray,
    base: MetricBaseline,
) -> np.ndarray:
    """Compute the full vector of 23 spatial distribution metrics (aligned with ``METRIC_NAMES``)."""
    u = np.asarray(urban_w, dtype=np.float64)
    r = np.asarray(rural_w, dtype=np.float64)
    t = u + r

    gini_t, top1_t, p99_t = _gini_top1_p99(t)
    gini_u, top1_u, p99_u = _gini_top1_p99(u)
    gini_r, _, _ = _gini_top1_p99(r)

    ent_t = normalized_entropy(t)
    ent_u = normalized_entropy(u)
    ent_r = normalized_entropy(r)

    fp_t = active_footprint_fraction(t, 1.0)
    fp_u = active_footprint_fraction(u, 1.0)
    fp_r = active_footprint_fraction(r, 1.0)

    mi_t = global_morans_i_queen(t, base)
    mi_u = global_morans_i_queen(u, base)

    shift_t, disp_t = centroid_shift_and_dispersion(t, base, base.base_centroid_total)
    shift_u, _ = centroid_shift_and_dispersion(u, base, base.base_centroid_urban)

    red_t = duncan_redistribution_index(t, base.base_shares_total)
    red_u = duncan_redistribution_index(u, base.base_shares_urban)
    red_r = duncan_redistribution_index(r, base.base_shares_rural)

    tot_sum = float(t.sum())
    urb_share = float(u.sum() / tot_sum) if tot_sum > 0.0 else 0.0
    ur_corr = urban_rural_correlation(u, r)

    return np.array(
        [
            gini_t,
            gini_u,
            gini_r,
            ent_t,
            ent_u,
            ent_r,
            fp_t,
            fp_u,
            fp_r,
            top1_t,
            top1_u,
            p99_t,
            p99_u,
            mi_t,
            mi_u,
            shift_t,
            shift_u,
            disp_t,
            red_t,
            red_u,
            red_r,
            urb_share,
            ur_corr,
        ],
        dtype=np.float64,
    )


# ---------------------------------------------------------------------------
# Spatial tile aggregation, vectorized Jansen Sobol, and Spatial PCA (EOF)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TileMapping:
    """Mapping from 1 km within-state cells to regular macro-tiles (e.g., 5 km or 10 km)."""

    tile_km: int
    n_tiles: int
    grid_shape: Tuple[int, int]
    cell_to_tile: np.ndarray  # shape (n_within,), int32 in [0, n_tiles)
    tile_rows: np.ndarray  # shape (n_tiles,), row coordinate in tile grid
    tile_cols: np.ndarray  # shape (n_tiles,), col coordinate in tile grid
    tile_cell_counts: np.ndarray  # shape (n_tiles,), number of within-state 1 km cells per tile
    origin_rc: Tuple[int, int]  # (r_min, c_min) in full raster coordinates


def build_tile_mapping(rows_w: np.ndarray, cols_w: np.ndarray, tile_km: int = 5) -> TileMapping:
    """Assign within-state 1 km pixels to compact ``tile_km × tile_km`` tiles."""
    rows_w = np.asarray(rows_w, dtype=np.int64)
    cols_w = np.asarray(cols_w, dtype=np.int64)
    r_min, c_min = int(rows_w.min()), int(cols_w.min())

    tr = (rows_w - r_min) // int(tile_km)
    tc = (cols_w - c_min) // int(tile_km)
    th = int(tr.max()) + 1
    tw = int(tc.max()) + 1

    linear_id = tr * tw + tc
    unique_ids, inv_idx, counts = np.unique(linear_id, return_inverse=True, return_counts=True)
    tile_rows, tile_cols = np.divmod(unique_ids, tw)

    return TileMapping(
        tile_km=int(tile_km),
        n_tiles=int(unique_ids.size),
        grid_shape=(th, tw),
        cell_to_tile=inv_idx.astype(np.int32),
        tile_rows=tile_rows.astype(np.int32),
        tile_cols=tile_cols.astype(np.int32),
        tile_cell_counts=counts.astype(np.int32),
        origin_rc=(r_min, c_min),
    )


def aggregate_to_tiles(values_w: np.ndarray, tile_map: TileMapping) -> np.ndarray:
    """Sum 1 km within-state cell populations into macro-tiles (float32)."""
    return np.bincount(
        tile_map.cell_to_tile,
        weights=np.asarray(values_w, dtype=np.float64),
        minlength=tile_map.n_tiles,
    ).astype(np.float32)


def vectorized_jansen_sobol(
    Y_matrix: np.ndarray,
    D: int,
    calc_second_order: bool = True,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute exact SALib-equivalent Saltelli/Jansen ``(S1, ST)`` across all columns simultaneously.

    Parameters
    ----------
    Y_matrix:
        2D array of shape ``(n_runs, n_outputs)`` aligned with ``SALib.sample.sobol.sample``.
    D:
        Number of input factors.
    calc_second_order:
        Must match the ``calc_second_order`` setting used during Saltelli sampling.

    Returns
    -------
    (S1, ST)
        Arrays of shape ``(D, n_outputs)`` matching ``SALib.analyze.sobol.analyze``.
    """
    Y = np.asarray(Y_matrix, dtype=np.float64)
    if Y.ndim == 1:
        Y = Y[:, None]

    step = 2 * D + 2 if calc_second_order else D + 2
    n_runs, n_out = Y.shape
    if n_runs % step != 0:
        raise ValueError(f"Row count {n_runs} is not divisible by Saltelli step {step}.")
    N = n_runs // step

    # Center & standardize each output column exactly as SALib.analyze.sobol does
    y_mean = Y.mean(axis=0, keepdims=True)
    y_std = Y.std(axis=0, keepdims=True)
    nonconst = (y_std[0] > 0.0) & np.isfinite(y_std[0])

    S1 = np.zeros((D, n_out), dtype=np.float64)
    ST = np.zeros((D, n_out), dtype=np.float64)
    if not np.any(nonconst):
        return S1, ST

    Yn = (Y[:, nonconst] - y_mean[:, nonconst]) / y_std[:, nonconst]

    A = Yn[0::step]
    B = Yn[(step - 1) :: step]
    var_ab = np.var(np.concatenate([A, B], axis=0), axis=0)
    valid = var_ab > 1e-24

    for j in range(D):
        AB_j = Yn[(j + 1) :: step]
        s1_j = np.zeros(Yn.shape[1], dtype=np.float64)
        st_j = np.zeros(Yn.shape[1], dtype=np.float64)
        s1_j[valid] = np.mean(B[:, valid] * (AB_j[:, valid] - A[:, valid]), axis=0) / var_ab[valid]
        st_j[valid] = 0.5 * np.mean((A[:, valid] - AB_j[:, valid]) ** 2, axis=0) / var_ab[valid]
        S1[j, nonconst] = s1_j
        ST[j, nonconst] = st_j

    return S1, ST


def compute_spatial_pca_sobol(
    Y_tiles: np.ndarray,
    problem: Dict[str, Any],
    n_components: int = 5,
    calc_second_order: bool = True,
    num_resamples: int = 200,
    seed: int = 2026,
) -> Dict[str, Any]:
    """Compute Spatial PCA (EOFs) on tile ensembles and generalized multivariate Sobol indices.

    Follows Lamboni, Monod & Makowski (2011): fits EOF spatial basis vectors on the
    independent base Sobol draws (``A`` and ``B``), projects ALL Saltelli draws onto the
    leading EOFs, runs ``SALib.analyze.sobol.analyze`` on each PC score, and computes
    eigenvalue-weighted generalized first-order and total-order Sobol indices.
    """
    from SALib.analyze import sobol as sobol_analyze

    Y = np.asarray(Y_tiles, dtype=np.float64)
    D = int(problem["num_vars"])
    step = 2 * D + 2 if calc_second_order else D + 2

    idx_a = np.arange(0, Y.shape[0], step)
    idx_b = np.arange(step - 1, Y.shape[0], step)
    idx_base = np.concatenate([idx_a, idx_b])

    Y_base = Y[idx_base]
    mu = Y_base.mean(axis=0)
    Y_base_c = Y_base - mu

    # Thin SVD on independent base ensemble (n_base x n_tiles)
    _, singular_vals, Vt = np.linalg.svd(Y_base_c, full_matrices=False)
    eigvals = (singular_vals ** 2) / max(1, Y_base_c.shape[0] - 1)
    total_var = float(eigvals.sum())
    k = min(int(n_components), Vt.shape[0])

    loadings = Vt[:k]  # (k, n_tiles)
    explained_ratio = (eigvals[:k] / total_var) if total_var > 0.0 else np.zeros(k)

    # Project full Saltelli ensemble onto EOF basis
    scores_all = (Y - mu) @ loadings.T  # (n_runs, k)

    pc_s1 = np.zeros((k, D), dtype=np.float64)
    pc_s1_conf = np.zeros((k, D), dtype=np.float64)
    pc_st = np.zeros((k, D), dtype=np.float64)
    pc_st_conf = np.zeros((k, D), dtype=np.float64)
    pc_s2 = np.zeros((k, D, D), dtype=np.float64)

    for c in range(k):
        sc = scores_all[:, c]
        if float(np.std(sc)) <= 1e-12:
            continue
        res = sobol_analyze.analyze(
            problem,
            sc,
            calc_second_order=calc_second_order,
            num_resamples=num_resamples,
            seed=seed + c,
        )
        pc_s1[c] = res["S1"]
        pc_s1_conf[c] = res["S1_conf"]
        pc_st[c] = res["ST"]
        pc_st_conf[c] = res["ST_conf"]
        if calc_second_order and "S2" in res:
            s2_raw = np.nan_to_num(res["S2"], nan=0.0)
            pc_s2[c] = s2_raw + s2_raw.T

    # Generalized multivariate Sobol indices across all retained PCs (Lamboni et al. 2011)
    w = eigvals[:k]
    w_sum = float(w.sum())
    if w_sum > 0.0:
        gen_s1 = (w[:, None] * pc_s1).sum(axis=0) / w_sum
        gen_st = (w[:, None] * pc_st).sum(axis=0) / w_sum
    else:
        gen_s1 = np.zeros(D, dtype=np.float64)
        gen_st = np.zeros(D, dtype=np.float64)

    return {
        "n_components": k,
        "loadings": loadings.astype(np.float32),
        "explained_variance_ratio": explained_ratio,
        "cumulative_explained_variance": float(explained_ratio.sum()),
        "pc_S1": pc_s1,
        "pc_S1_conf": pc_s1_conf,
        "pc_ST": pc_st,
        "pc_ST_conf": pc_st_conf,
        "pc_S2": pc_s2,
        "generalized_S1": gen_s1,
        "generalized_ST": gen_st,
    }
