"""Fast v2-mode gravity engine and nine-decade simulator for sensitivity analysis.

Matches ``downscale_utilities.compute_suitability_2d(..., legacy_compat=False)`` while
running faster through four changes:

1. The grid is cropped to populated cells plus the neighborhood radius. Cells beyond
   that have exactly zero suitability.
2. Kernel distances are computed once for 100 km. For positive ``beta`` the kernel is
   truncated where its weight is negligible.
3. One real-valued FFT handles the convolution. A few extreme source cells are added
   exactly, and cells below the FFT noise floor are recomputed where it matters.
4. Urban and rural share the same neighbor-support mask when their active cells match.

``verify_engine_equivalence()`` measures agreement with the reference engine.
"""

from __future__ import annotations

from dataclasses import dataclass
import json
import os
from pathlib import Path
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import rasterio
from scipy.fft import irfft2, next_fast_len, rfft2

import population_gravity.downscale_utilities as utils
from population_gravity.sa.metrics import (
    METRIC_NAMES,
    MetricBaseline,
    TileMapping,
    aggregate_to_tiles,
    build_metric_baseline,
    build_tile_mapping,
    compute_all_metrics,
)
from population_gravity.sa.problem import (
    DECADES,
    DEFAULT_STATES,
    SPATIAL_SNAPSHOT_DECADES,
    STATE_ARCHETYPES,
)

DEFAULT_DATA_DIR = Path(
    "/Users/d3y010/projects/population/zoraghein-oneill_population_gravity_inputs_outputs"
)
DEFAULT_POP_MIN_THRESHOLD = 1e-2


@dataclass(frozen=True)
class StateContext:
    """Static inputs for one state, shared by every simulation.

    Attributes
    ----------
    state : str
        State name, lowercase with underscores.
    file_prefix : str
        Prefix of the state's file names in the archive.
    crs : str
        Coordinate reference system.
    raster_shape : tuple of int
        Grid shape as ``(rows, columns)``.
    raster_res : tuple of float
        Cell size as ``(x, y)`` in metres.
    within_indices : numpy.ndarray
        Flattened indices of the state cells.
    rows_w : numpy.ndarray
        Row of each state cell.
    cols_w : numpy.ndarray
        Column of each state cell.
    within_mask_2d : numpy.ndarray
        ``True`` for state cells.
    mask_base : numpy.ndarray
        Suitability mask of each state cell, clipped to 0.0 to 1.0.
    urban_2010_2d : numpy.ndarray
        2010 urban population grid, including the surrounding buffer.
    rural_2010_2d : numpy.ndarray
        2010 rural population grid, including the surrounding buffer.
    urban_2010_w : numpy.ndarray
        2010 urban population of each state cell.
    rural_2010_w : numpy.ndarray
        2010 rural population of each state cell.
    urban_2010_sum : float
        2010 state urban population.
    rural_2010_sum : float
        2010 state rural population.
    buffer_2010_sum : float
        2010 population of the grid outside the state.
    dist_km_100 : numpy.ndarray
        Distances of the 100 km kernel, in kilometres.
    ry_100 : int
        Half-height of the 100 km kernel in cells.
    rx_100 : int
        Half-width of the 100 km kernel in cells.
    metric_baseline : MetricBaseline
        Precomputed geometry and 2010 reference values for the metrics.
    tile_map : TileMapping
        Mapping from state cells to tiles.
    plot_bbox : tuple of int
        ``(row_min, row_max, col_min, col_max)`` for plotting.
    """

    state: str
    file_prefix: str
    crs: str
    raster_shape: Tuple[int, int]
    raster_res: Tuple[float, float]
    within_indices: np.ndarray
    rows_w: np.ndarray
    cols_w: np.ndarray
    within_mask_2d: np.ndarray
    mask_base: np.ndarray  # (n_within,), float64 clipped to [0, 1]
    urban_2010_2d: np.ndarray  # (H, W), float64 >= 0
    rural_2010_2d: np.ndarray  # (H, W), float64 >= 0
    urban_2010_w: np.ndarray  # (n_within,)
    rural_2010_w: np.ndarray  # (n_within,)
    urban_2010_sum: float
    rural_2010_sum: float
    buffer_2010_sum: float
    # Precomputed 100 km regular-grid distance array
    dist_km_100: np.ndarray
    ry_100: int
    rx_100: int
    # Metric & tile precomputations
    metric_baseline: MetricBaseline
    tile_map: TileMapping
    # Tight padded bounding box for map plotting
    plot_bbox: Tuple[int, int, int, int]  # (r_min, r_max, c_min, c_max)


def resolve_data_dir(data_dir: Optional[str | Path] = None) -> Path:
    """Find the Zenodo archive directory.

    Parameters
    ----------
    data_dir
        Directory to use. If ``None``, the ``POPGRAV_DATA_DIR`` environment variable is
        used, then ``DEFAULT_DATA_DIR``.

    Returns
    -------
    pathlib.Path
        The archive directory.

    Raises
    ------
    FileNotFoundError
        If the directory does not exist.
    """
    if data_dir is not None:
        p = Path(data_dir)
    elif os.environ.get("POPGRAV_DATA_DIR"):
        p = Path(os.environ["POPGRAV_DATA_DIR"])
    else:
        p = DEFAULT_DATA_DIR
    if not p.is_dir():
        raise FileNotFoundError(
            f"Zenodo data directory not found: {p}. Set POPGRAV_DATA_DIR or pass data_dir."
        )
    return p


def load_state_context(
    state: str,
    data_dir: Optional[str | Path] = None,
    tile_km: Optional[int] = None,
) -> StateContext:
    """Load a state's inputs from the archive and precompute what simulations share.

    Parameters
    ----------
    state
        State folder name, lowercase with underscores.
    data_dir
        Archive directory. See ``resolve_data_dir()``.
    tile_km
        Tile size in cells. Defaults to 5 or 10 depending on the state.

    Returns
    -------
    StateContext
        The loaded inputs.

    Raises
    ------
    FileNotFoundError
        If the archive or the state's inputs are missing.
    """
    st = state.strip().lower()
    root = resolve_data_dir(data_dir)
    inputs_dir = root / st / "inputs"
    if not inputs_dir.is_dir():
        raise FileNotFoundError(f"Missing inputs directory for '{st}': {inputs_dir}")

    if (inputs_dir / f"{st}_within_indices.txt").is_file():
        prefix = st
    elif (inputs_dir / f"{st.replace('_', ' ')}_within_indices.txt").is_file():
        prefix = st.replace("_", " ")
    else:
        raise FileNotFoundError(f"Could not find *_within_indices.txt in {inputs_dir}")

    with open(inputs_dir / f"{prefix}_within_indices.txt", "r", encoding="utf-8") as fh:
        widx = np.asarray(json.load(fh), dtype=np.int64)

    with rasterio.open(inputs_dir / f"{prefix}_mask_short_term.tif") as src:
        mask_2d = src.read(1).astype(np.float64)
        res = (abs(float(src.res[0])), abs(float(src.res[1])))
        h, w = int(src.height), int(src.width)
        crs = str(src.crs)

    mask_base = np.clip(mask_2d.ravel()[widx], 0.0, 1.0)

    def _read_clean(path: Path) -> np.ndarray:
        arr = utils.raster_to_array(str(path)).astype(np.float64)
        return np.where(arr < 0.0, 0.0, arr)

    u10 = _read_clean(inputs_dir / f"{prefix}_urban_2010_1km.tif")
    r10 = _read_clean(inputs_dir / f"{prefix}_rural_2010_1km.tif")

    rows_w, cols_w = np.divmod(widx, w)
    within_mask_2d = np.zeros((h, w), dtype=bool)
    within_mask_2d[rows_w, cols_w] = True

    u10_w = u10[rows_w, cols_w].copy()
    r10_w = r10[rows_w, cols_w].copy()

    dist_km_100, _, ry_100, rx_100 = utils.build_regular_grid_kernel(res, 100_000.0)
    baseline = build_metric_baseline(rows_w, cols_w, res, u10_w, r10_w)

    resolved_tile_km = (
        int(tile_km)
        if tile_km is not None
        else int(STATE_ARCHETYPES.get(st, {}).get("tile_km", 5 if widx.size < 80_000 else 10))
    )
    tmap = build_tile_mapping(rows_w, cols_w, tile_km=resolved_tile_km)

    pad = 8
    plot_bbox = (
        max(0, int(rows_w.min()) - pad),
        min(h, int(rows_w.max()) + pad + 1),
        max(0, int(cols_w.min()) - pad),
        min(w, int(cols_w.max()) + pad + 1),
    )

    return StateContext(
        state=st,
        file_prefix=prefix,
        crs=crs,
        raster_shape=(h, w),
        raster_res=res,
        within_indices=widx,
        rows_w=rows_w,
        cols_w=cols_w,
        within_mask_2d=within_mask_2d,
        mask_base=mask_base,
        urban_2010_2d=u10,
        rural_2010_2d=r10,
        urban_2010_w=u10_w,
        rural_2010_w=r10_w,
        urban_2010_sum=float(u10_w.sum()),
        rural_2010_sum=float(r10_w.sum()),
        buffer_2010_sum=float((u10 + r10)[~within_mask_2d].sum()),
        dist_km_100=dist_km_100,
        ry_100=ry_100,
        rx_100=rx_100,
        metric_baseline=baseline,
        tile_map=tmap,
        plot_bbox=plot_bbox,
    )


def build_synthetic_state_context(
    h: int = 32,
    w: int = 32,
    tile_km: int = 4,
    seed: int = 7,
) -> StateContext:
    """Create a small artificial state for tests, with no files needed.

    Parameters
    ----------
    h
        Grid height in cells.
    w
        Grid width in cells.
    tile_km
        Tile size in cells.
    seed
        Random seed.

    Returns
    -------
    StateContext
        The artificial state.
    """
    rng = np.random.default_rng(seed)
    res = (1000.0, 1000.0)
    r_lo, r_hi = 8, h - 8
    c_lo, c_hi = 8, w - 8
    widx = np.array([r * w + c for r in range(r_lo, r_hi) for c in range(c_lo, c_hi)], dtype=np.int64)
    rows_w, cols_w = np.divmod(widx, w)
    within_mask_2d = np.zeros((h, w), dtype=bool)
    within_mask_2d[rows_w, cols_w] = True

    mask_base = rng.uniform(0.2, 1.0, size=widx.size)
    mask_base[:4] = 0.0  # hard water/protected exclusion cells

    u10 = np.zeros((h, w), dtype=np.float64)
    r10 = np.zeros((h, w), dtype=np.float64)
    # Interior urban core + suburban ring + exterior neighbor cluster
    u10[h // 2 - 2 : h // 2 + 3, w // 2 - 2 : w // 2 + 3] = 250.0
    u10[h // 2, w // 2] = 2000.0
    u10[3:6, 3:6] = 400.0  # exterior buffer neighbor city
    r10[r_lo:r_hi, c_lo:c_hi] = rng.uniform(5.0, 40.0, size=(r_hi - r_lo, c_hi - c_lo))
    r10[2:7, w - 7 : w - 2] = 30.0

    u10_w = u10[rows_w, cols_w].copy()
    r10_w = r10[rows_w, cols_w].copy()
    dist_km_100, _, ry_100, rx_100 = utils.build_regular_grid_kernel(res, 100_000.0)
    baseline = build_metric_baseline(rows_w, cols_w, res, u10_w, r10_w)
    tmap = build_tile_mapping(rows_w, cols_w, tile_km=tile_km)

    return StateContext(
        state="synthetic",
        file_prefix="synthetic",
        crs="EPSG:3857",
        raster_shape=(h, w),
        raster_res=res,
        within_indices=widx,
        rows_w=rows_w,
        cols_w=cols_w,
        within_mask_2d=within_mask_2d,
        mask_base=mask_base,
        urban_2010_2d=u10,
        rural_2010_2d=r10,
        urban_2010_w=u10_w,
        rural_2010_w=r10_w,
        urban_2010_sum=float(u10_w.sum()),
        rural_2010_sum=float(r10_w.sum()),
        buffer_2010_sum=float((u10 + r10)[~within_mask_2d].sum()),
        dist_km_100=dist_km_100,
        ry_100=ry_100,
        rx_100=rx_100,
        metric_baseline=baseline,
        tile_map=tmap,
        plot_bbox=(max(0, r_lo - 2), min(h, r_hi + 2), max(0, c_lo - 2), min(w, c_hi + 2)),
    )


def _slice_kernel(
    dist_km_100: np.ndarray,
    ry_100: int,
    rx_100: int,
    res: Tuple[float, float],
    cutoff_meters: float,
) -> Tuple[np.ndarray, np.ndarray, int, int]:
    """Extract an exact Euclidean disk kernel from the precomputed 100 km distance grid."""
    cutoff_m = float(cutoff_meters) + 1.0
    dx, dy = abs(float(res[0])), abs(float(res[1]))
    rx = int(np.ceil(cutoff_m / dx))
    ry = int(np.ceil(cutoff_m / dy))
    if ry <= ry_100 and rx <= rx_100:
        dk = dist_km_100[ry_100 - ry : ry_100 + ry + 1, rx_100 - rx : rx_100 + rx + 1]
    else:
        dk, valid_mask, ry, rx = utils.build_regular_grid_kernel(res, cutoff_meters)
        return dk, valid_mask, ry, rx
    cutoff_km = cutoff_m / 1000.0
    valid_mask = (dk > 0.0) & (dk <= cutoff_km)
    return dk, valid_mask, ry, rx


def _fft_convolve_same_cached(
    arr: np.ndarray,
    kern_fft: np.ndarray,
    fshape: Tuple[int, int],
    ry: int,
    rx: int,
) -> np.ndarray:
    """2D ``mode='same'`` convolution reusing a precomputed ``rfft2`` of the kernel."""
    h, w = arr.shape
    conv_full = irfft2(rfft2(arr, s=fshape) * kern_fft, s=fshape)
    return conv_full[ry : ry + h, rx : rx + w]


def compute_suitability_v2_fast(
    total_pop_2d: np.ndarray,
    alpha: float,
    beta: float,
    dist_km_full: np.ndarray,
    valid_mask_full: np.ndarray,
    ry_full: int,
    rx_full: int,
    focal_rows: np.ndarray,
    focal_cols: np.ndarray,
    pop_min_threshold: float = DEFAULT_POP_MIN_THRESHOLD,
    has_neighbor_cache: Optional[Dict[str, np.ndarray]] = None,
    exact_focal_mask: Optional[np.ndarray] = None,
    require_exact_tail: bool = True,
) -> np.ndarray:
    """Compute v2-mode suitability at selected cells.

    Cells below the FFT noise floor are recomputed exactly only when
    ``require_exact_tail=True``. That matters for decline, where suitability is inverted
    and small values dominate. During growth their contribution is negligible.

    Parameters
    ----------
    total_pop_2d
        Total population grid, with no negative values.
    alpha
        Returns-to-scale exponent.
    beta
        Distance-decay rate per kilometre.
    dist_km_full
        Kernel distances in kilometres.
    valid_mask_full
        Kernel membership.
    ry_full
        Kernel half-height in cells.
    rx_full
        Kernel half-width in cells.
    focal_rows
        Row of each cell to evaluate.
    focal_cols
        Column of each cell to evaluate.
    pop_min_threshold
        Smallest population that contributes when ``alpha`` is negative.
    has_neighbor_cache
        Dictionary used to share neighbor-support masks between calls on the same
        population grid. It is modified in place.
    exact_focal_mask
        Limits exact recomputation to cells where this is ``True``.
    require_exact_tail
        Recompute cells below the noise floor exactly.

    Returns
    -------
    numpy.ndarray
        Unmasked suitability of each focal cell.
    """
    h, w = total_pop_2d.shape
    n_focal = focal_rows.size
    a = float(alpha)
    b = float(beta)

    # 1. Active source cells in v2 mode
    if a < 0.0 and pop_min_threshold > 0.0:
        active = total_pop_2d >= pop_min_threshold
        support_key = "neg"
    else:
        active = total_pop_2d > 0.0
        support_key = "pos"

    row_any = np.any(active, axis=1)
    if not np.any(row_any):
        return np.zeros(n_focal, dtype=np.float64)
    col_any = np.any(active, axis=0)

    # 2. Exact active-population bounding-box crop (huge win on Hawaii)
    act_r0 = int(np.argmax(row_any))
    act_r1 = h - 1 - int(np.argmax(row_any[::-1]))
    act_c0 = int(np.argmax(col_any))
    act_c1 = w - 1 - int(np.argmax(col_any[::-1]))

    sub_r0 = max(0, act_r0 - ry_full)
    sub_r1 = min(h, act_r1 + ry_full + 1)
    sub_c0 = max(0, act_c0 - rx_full)
    sub_c1 = min(w, act_c1 + rx_full + 1)

    in_sub = (
        (focal_rows >= sub_r0)
        & (focal_rows < sub_r1)
        & (focal_cols >= sub_c0)
        & (focal_cols < sub_c1)
    )
    if not np.any(in_sub):
        return np.zeros(n_focal, dtype=np.float64)

    sub_active = active[sub_r0:sub_r1, sub_c0:sub_c1]
    sh, sw = sub_active.shape
    fr_sub = focal_rows[in_sub] - sub_r0
    fc_sub = focal_cols[in_sub] - sub_c0

    # Build pa_sub on cropped window only
    pa_sub = np.zeros((sh, sw), dtype=np.float64)
    if a == 0.0:
        pa_sub[sub_active] = 1.0
    else:
        sub_pop = total_pop_2d[sub_r0:sub_r1, sub_c0:sub_c1]
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            vals = np.power(sub_pop[sub_active], a)
        pa_sub[sub_active] = np.where(np.isfinite(vals), vals, 0.0)

    pa_pos = pa_sub[sub_active]
    pa_pos = pa_pos[pa_pos > 0.0]
    if pa_pos.size == 0:
        return np.zeros(n_focal, dtype=np.float64)

    # 3. Binary neighbor-support mask (shared across urban/rural when same support_key)
    if has_neighbor_cache is not None and support_key in has_neighbor_cache:
        has_nb_focal = has_neighbor_cache[support_key][in_sub]
    else:
        kh_f, kw_f = valid_mask_full.shape
        fshape_nb = (
            next_fast_len(sh + kh_f - 1, real=True),
            next_fast_len(sw + kw_f - 1, real=True),
        )
        nb_conv = irfft2(
            rfft2(sub_active.astype(np.float64), s=fshape_nb)
            * rfft2(valid_mask_full.astype(np.float64), s=fshape_nb),
            s=fshape_nb,
        )
        has_nb_sub = nb_conv[ry_full : ry_full + sh, rx_full : rx_full + sw] >= 0.5
        has_nb_focal = has_nb_sub[fr_sub, fc_sub]
        if has_neighbor_cache is not None:
            full_nb = np.zeros(n_focal, dtype=bool)
            full_nb[in_sub] = has_nb_focal
            has_neighbor_cache[support_key] = full_nb

    # 4. Exact FFT kernel (truncated when beta > 0 so exp(-beta*d) < 1e-18 is skipped in FFT)
    if b > 0.0:
        d_eff_km = 42.0 / b
        ry_e = min(ry_full, int(np.ceil(d_eff_km)))
        rx_e = min(rx_full, int(np.ceil(d_eff_km)))
        dk_e = dist_km_full[
            ry_full - ry_e : ry_full + ry_e + 1,
            rx_full - rx_e : rx_full + rx_e + 1,
        ]
        vm_e = valid_mask_full[
            ry_full - ry_e : ry_full + ry_e + 1,
            rx_full - rx_e : rx_full + rx_e + 1,
        ]
    else:
        ry_e, rx_e = ry_full, rx_full
        dk_e, vm_e = dist_km_full, valid_mask_full

    kern_e = np.where(vm_e, np.exp(-b * dk_e), 0.0)
    kern_l2 = float(np.linalg.norm(kern_e)) if kern_e.size else 0.0

    # 5. Fast FFT convolution with Parseval-exact noise-floor guarantee:
    #    - If a small number of extreme outliers (<= 600) dominate dynamic range,
    #      split them out via exact 2D slice scatter-add (< 5 ms, zero ringing).
    #    - Otherwise run a single cached-kernel rfft2 and let the exact Parseval
    #      noise-floor pass (Step 6) guarantee relative error <= 1e-8 everywhere.
    pa_max = float(pa_pos.max())
    pa_low = float(np.percentile(pa_pos, 5))
    kh_e, kw_e = kern_e.shape
    fshape = (
        next_fast_len(sh + kh_e - 1, real=True),
        next_fast_len(sw + kw_e - 1, real=True),
    )

    use_sparse_split = False
    if pa_max / max(pa_low, 1e-300) > 1e6:
        pa_med = float(np.median(pa_pos))
        thresh = max(pa_med * 1e3, 1.0)
        outliers = pa_sub > thresh
        n_outliers = int(outliers.sum())
        if 0 < n_outliers <= 600:
            use_sparse_split = True

    if use_sparse_split:
        bulk = np.where(outliers, 0.0, pa_sub)
        kern_fft = rfft2(kern_e, s=fshape)
        suit_sub = _fft_convolve_same_cached(bulk, kern_fft, fshape, ry_e, rx_e)
        bulk_l2 = float(np.linalg.norm(bulk))
        noise_floor = 1e-11 * bulk_l2 * kern_l2

        if ry_e == ry_full and rx_e == rx_full:
            kern_scatter = kern_e
        else:
            kern_scatter = np.where(valid_mask_full, np.exp(-b * dist_km_full), 0.0)
        out_r, out_c = np.nonzero(outliers)
        for r0, c0 in zip(out_r, out_c):
            r0_i, c0_i = int(r0), int(c0)
            r_lo = max(0, r0_i - ry_full)
            r_hi = min(sh, r0_i + ry_full + 1)
            c_lo = max(0, c0_i - rx_full)
            c_hi = min(sw, c0_i + rx_full + 1)
            kr_lo = r_lo - (r0_i - ry_full)
            kr_hi = ry_full + (r_hi - r0_i)
            kc_lo = c_lo - (c0_i - rx_full)
            kc_hi = rx_full + (c_hi - c0_i)
            suit_sub[r_lo:r_hi, c_lo:c_hi] += (
                pa_sub[r0_i, c0_i] * kern_scatter[kr_lo:kr_hi, kc_lo:kc_hi]
            )
    else:
        kern_fft = rfft2(kern_e, s=fshape)
        suit_sub = _fft_convolve_same_cached(pa_sub, kern_fft, fshape, ry_e, rx_e)
        pa_l2 = float(np.linalg.norm(pa_pos))
        noise_floor = 1e-11 * pa_l2 * kern_l2

    suit_focal_sub = suit_sub[fr_sub, fc_sub].copy()
    suit_focal_sub[~has_nb_focal] = 0.0

    # 6. Exact direct 2D slice recomputation for supported focal cells below FFT noise floor
    if require_exact_tail and noise_floor > 0.0:
        cand_mask = has_nb_focal & (suit_focal_sub < noise_floor)
        if exact_focal_mask is not None:
            cand_mask &= exact_focal_mask[in_sub]
        if np.any(cand_mask):
            kern_full: Optional[np.ndarray] = None
            same_kern = (ry_e == ry_full) and (rx_e == rx_full)
            cand_indices = np.nonzero(cand_mask)[0]
            for idx in cand_indices:
                r0 = int(fr_sub[idx])
                c0 = int(fc_sub[idx])
                # Try compact effective kernel (ry_e, rx_e) first (up to 15x faster!)
                r_lo = max(0, r0 - ry_e)
                r_hi = min(sh, r0 + ry_e + 1)
                c_lo = max(0, c0 - rx_e)
                c_hi = min(sw, c0 + rx_e + 1)
                val = float(
                    np.sum(
                        pa_sub[r_lo:r_hi, c_lo:c_hi]
                        * kern_e[
                            r_lo - (r0 - ry_e) : ry_e + (r_hi - r0),
                            c_lo - (c0 - rx_e) : rx_e + (c_hi - c0),
                        ]
                    )
                )
                if val == 0.0 and not same_kern:
                    if kern_full is None:
                        kern_full = np.where(valid_mask_full, np.exp(-b * dist_km_full), 0.0)
                    r_lo = max(0, r0 - ry_full)
                    r_hi = min(sh, r0 + ry_full + 1)
                    c_lo = max(0, c0 - rx_full)
                    c_hi = min(sw, c0 + rx_full + 1)
                    val = float(
                        np.sum(
                            pa_sub[r_lo:r_hi, c_lo:c_hi]
                            * kern_full[
                                r_lo - (r0 - ry_full) : ry_full + (r_hi - r0),
                                c_lo - (c0 - rx_full) : rx_full + (c_hi - c0),
                            ]
                        )
                    )
                suit_focal_sub[idx] = val

    np.maximum(suit_focal_sub, 0.0, out=suit_focal_sub)

    out = np.zeros(n_focal, dtype=np.float64)
    out[in_sub] = suit_focal_sub
    return out


def simulate_9_decades(
    ctx: StateContext,
    params_9d: Sequence[float],
    snapshot_decades: Tuple[int, ...] = SPATIAL_SNAPSHOT_DECADES,
    return_1km_snapshots: bool = False,
    pop_min_threshold: float = DEFAULT_POP_MIN_THRESHOLD,
) -> Dict[str, Any]:
    """Simulate one state from 2010 to 2100 for one set of factor values.

    Each decade starts from the previous decade's result. Population outside the state is
    fixed at its 2010 value times ``buffer_pop_mult``.

    Parameters
    ----------
    ctx
        State inputs from ``load_state_context()``.
    params_9d
        Factor values in the order of ``FACTOR_SPECS``.
    snapshot_decades
        Years for which tile populations are kept.
    return_1km_snapshots
        Also keep cell populations for the snapshot years.
    pop_min_threshold
        v2-mode population threshold.

    Returns
    -------
    dict
        ``metrics`` (array of decades by metrics), ``tile_total``, ``tile_urban``,
        ``km1_total`` and ``km1_urban`` (arrays keyed by year), and ``max_rel_mass_err``.
    """
    (
        alpha_u,
        beta_u,
        alpha_r,
        beta_r,
        kernel_km,
        g_u,
        g_r,
        gamma_m,
        lambda_b,
    ) = (float(x) for x in params_9d)

    # Effective land-use/topographic suitability mask: M ** gamma_m on M > 0, 0 stays 0
    if gamma_m == 1.0:
        mask_eff = ctx.mask_base
    elif gamma_m == 0.0:
        mask_eff = np.where(ctx.mask_base > 0.0, 1.0, 0.0)
    else:
        mask_eff = np.where(ctx.mask_base > 0.0, np.power(ctx.mask_base, gamma_m), 0.0)

    # Slice kernel once for this draw's radius
    dk_full, vm_full, ry_full, rx_full = _slice_kernel(
        ctx.dist_km_100, ctx.ry_100, ctx.rx_100, ctx.raster_res, kernel_km * 1000.0
    )

    # Initialize 2D total population grid with scaled exterior 100 km buffer
    tot_2d = (ctx.urban_2010_2d + ctx.rural_2010_2d).copy()
    tot_2d[~ctx.within_mask_2d] *= lambda_b

    u_cur = ctx.urban_2010_w.copy()
    r_cur = ctx.rural_2010_w.copy()

    n_dec = len(DECADES)
    n_metrics = len(METRIC_NAMES)
    metrics_arr = np.empty((n_dec, n_metrics), dtype=np.float64)

    snap_set = set(snapshot_decades)
    tile_snaps_total: Dict[int, np.ndarray] = {}
    tile_snaps_urban: Dict[int, np.ndarray] = {}
    km1_snaps_total: Dict[int, np.ndarray] = {}
    km1_snaps_urban: Dict[int, np.ndarray] = {}

    max_mass_err = 0.0
    u_factor = 1.0 + g_u
    r_factor = 1.0 + g_r

    for dec_idx, yr in enumerate(DECADES):
        step_k = dec_idx + 1
        u_target = ctx.urban_2010_sum * (u_factor ** step_k)
        r_target = ctx.rural_2010_sum * (r_factor ** step_k)

        nb_cache: Dict[str, np.ndarray] = {}

        u_declining = u_target < float(u_cur.sum())
        r_declining = r_target < float(r_cur.sum())

        suit_u = compute_suitability_v2_fast(
            total_pop_2d=tot_2d,
            alpha=alpha_u,
            beta=beta_u,
            dist_km_full=dk_full,
            valid_mask_full=vm_full,
            ry_full=ry_full,
            rx_full=rx_full,
            focal_rows=ctx.rows_w,
            focal_cols=ctx.cols_w,
            pop_min_threshold=pop_min_threshold,
            has_neighbor_cache=nb_cache,
            exact_focal_mask=(u_cur > 0.0) if u_declining else None,
            require_exact_tail=u_declining,
        )
        suit_r = compute_suitability_v2_fast(
            total_pop_2d=tot_2d,
            alpha=alpha_r,
            beta=beta_r,
            dist_km_full=dk_full,
            valid_mask_full=vm_full,
            ry_full=ry_full,
            rx_full=rx_full,
            focal_rows=ctx.rows_w,
            focal_cols=ctx.cols_w,
            pop_min_threshold=pop_min_threshold,
            has_neighbor_cache=nb_cache,
            exact_focal_mask=(r_cur > 0.0) if r_declining else None,
            require_exact_tail=r_declining,
        )

        u_next, _ = utils.allocate_population(
            pop_first_year=u_cur,
            suitability_raw=suit_u,
            mask_within=mask_eff,
            pop_t2=u_target,
            legacy_compat=False,
            pop_min_threshold=pop_min_threshold,
        )
        r_next, _ = utils.allocate_population(
            pop_first_year=r_cur,
            suitability_raw=suit_r,
            mask_within=mask_eff,
            pop_t2=r_target,
            legacy_compat=False,
            pop_min_threshold=pop_min_threshold,
        )

        # Audit mass conservation
        u_err = abs(float(u_next.sum()) - u_target) / max(u_target, 1.0)
        r_err = abs(float(r_next.sum()) - r_target) / max(r_target, 1.0)
        if u_err > max_mass_err:
            max_mass_err = u_err
        if r_err > max_mass_err:
            max_mass_err = r_err

        u_cur = u_next
        r_cur = r_next
        tot_w = u_cur + r_cur

        # Feed updated interior state population into next decade's 2D gravity field
        tot_2d[ctx.rows_w, ctx.cols_w] = tot_w

        # Compute all 23 scalar spatial distribution metrics for this decade
        metrics_arr[dec_idx] = compute_all_metrics(u_cur, r_cur, ctx.metric_baseline)

        if yr in snap_set:
            tile_snaps_total[yr] = aggregate_to_tiles(tot_w, ctx.tile_map)
            tile_snaps_urban[yr] = aggregate_to_tiles(u_cur, ctx.tile_map)
            if return_1km_snapshots:
                km1_snaps_total[yr] = tot_w.astype(np.float32)
                km1_snaps_urban[yr] = u_cur.astype(np.float32)

    return {
        "metrics": metrics_arr,
        "tile_total": tile_snaps_total,
        "tile_urban": tile_snaps_urban,
        "km1_total": km1_snaps_total,
        "km1_urban": km1_snaps_urban,
        "max_rel_mass_err": max_mass_err,
    }


def verify_engine_equivalence(
    states: Sequence[str] = DEFAULT_STATES,
    data_dir: Optional[str | Path] = None,
    rel_tol: float = 1e-7,
) -> Dict[str, Dict[str, float]]:
    """Compare the fast engine with the reference engine and stress-test extreme factors.

    Parameters
    ----------
    states
        States to check.
    data_dir
        Archive directory. See ``resolve_data_dir()``.
    rel_tol
        Largest accepted relative difference in allocated population.

    Returns
    -------
    dict of str to dict
        For each state: growth and decline differences, speedup, run time and mass error.

    Raises
    ------
    AssertionError
        If a difference exceeds ``rel_tol``.
    RuntimeError
        If a metric is not finite.
    """
    test_pairs = [
        (1.9, 1.6, 100.0),
        (-1.9, 1.6, 100.0),
        (1.5, -0.4, 75.0),
        (-1.5, 0.2, 25.0),
        (0.0, 0.8, 50.0),
        (0.8, 1.95, 10.0),
    ]
    extreme_corners = [
        (-2.0, 2.0, -2.0, 2.0, 10.0, -0.08, -0.25, 2.0, 0.5),
        (2.0, -0.5, 2.0, -0.5, 100.0, 0.16, 0.08, 0.0, 1.5),
        (-2.0, -0.5, 2.0, 2.0, 10.0, 0.16, -0.25, 2.0, 0.5),
    ]

    summary: Dict[str, Dict[str, float]] = {}
    for st in states:
        ctx = load_state_context(st, data_dir=data_dir)
        tot = ctx.urban_2010_2d + ctx.rural_2010_2d
        worst_growth_l1 = 0.0
        worst_decline_l1 = 0.0
        t_ref_sum = 0.0
        t_fast_sum = 0.0

        for a, b, k_km in test_pairs:
            dk, vm, ry, rx = utils.build_regular_grid_kernel(ctx.raster_res, k_km * 1000.0)
            t0 = time.perf_counter()
            s_ref = utils.compute_suitability_2d(
                tot,
                a,
                b,
                dk,
                vm,
                ry,
                rx,
                legacy_compat=False,
                pop_min_threshold=DEFAULT_POP_MIN_THRESHOLD,
                focal_rows=ctx.rows_w,
                focal_cols=ctx.cols_w,
            )[ctx.rows_w, ctx.cols_w]
            t_ref_sum += time.perf_counter() - t0

            t1 = time.perf_counter()
            dk2, vm2, ry2, rx2 = _slice_kernel(
                ctx.dist_km_100, ctx.ry_100, ctx.rx_100, ctx.raster_res, k_km * 1000.0
            )
            s_fast_g = compute_suitability_v2_fast(
                tot,
                a,
                b,
                dk2,
                vm2,
                ry2,
                rx2,
                ctx.rows_w,
                ctx.cols_w,
                pop_min_threshold=DEFAULT_POP_MIN_THRESHOLD,
                require_exact_tail=False,
            )
            s_fast_d = compute_suitability_v2_fast(
                tot,
                a,
                b,
                dk2,
                vm2,
                ry2,
                rx2,
                ctx.rows_w,
                ctx.cols_w,
                pop_min_threshold=DEFAULT_POP_MIN_THRESHOLD,
                exact_focal_mask=(ctx.urban_2010_w > 0.0),
                require_exact_tail=True,
            )
            t_fast_sum += 0.5 * (time.perf_counter() - t1)

            # Growth allocation check
            pg_ref, _ = utils.allocate_population(
                ctx.urban_2010_w, s_ref, ctx.mask_base, ctx.urban_2010_sum * 1.15,
                legacy_compat=False, pop_min_threshold=DEFAULT_POP_MIN_THRESHOLD,
            )
            pg_fast, _ = utils.allocate_population(
                ctx.urban_2010_w, s_fast_g, ctx.mask_base, ctx.urban_2010_sum * 1.15,
                legacy_compat=False, pop_min_threshold=DEFAULT_POP_MIN_THRESHOLD,
            )
            g_rel = float(np.abs(pg_fast - pg_ref).sum() / max(ctx.urban_2010_sum * 1.15, 1.0))
            worst_growth_l1 = max(worst_growth_l1, g_rel)

            # Decline (1 / suit) allocation check (both urban & rural)
            pd_ref, _ = utils.allocate_population(
                ctx.urban_2010_w, s_ref, ctx.mask_base, ctx.urban_2010_sum * 0.85,
                legacy_compat=False, pop_min_threshold=DEFAULT_POP_MIN_THRESHOLD,
            )
            pd_fast, _ = utils.allocate_population(
                ctx.urban_2010_w, s_fast_d, ctx.mask_base, ctx.urban_2010_sum * 0.85,
                legacy_compat=False, pop_min_threshold=DEFAULT_POP_MIN_THRESHOLD,
            )
            d_rel = float(np.abs(pd_fast - pd_ref).sum() / max(ctx.urban_2010_sum * 0.85, 1.0))
            worst_decline_l1 = max(worst_decline_l1, d_rel)

        # Stress-test extreme 9D corners over full 9-decade closed loop
        corner_t0 = time.perf_counter()
        worst_mass = 0.0
        for corner in extreme_corners:
            res = simulate_9_decades(ctx, corner)
            if not np.all(np.isfinite(res["metrics"])):
                raise RuntimeError(f"Non-finite metric on {st} corner {corner}")
            worst_mass = max(worst_mass, res["max_rel_mass_err"])
        avg_9dec_ms = (time.perf_counter() - corner_t0) / len(extreme_corners) * 1000.0

        speedup = t_ref_sum / max(t_fast_sum, 1e-9)
        summary[st] = {
            "worst_growth_alloc_rel_L1": worst_growth_l1,
            "worst_decline_alloc_rel_L1": worst_decline_l1,
            "suit_speedup_x": speedup,
            "corner_9dec_ms": avg_9dec_ms,
            "worst_mass_rel_err": worst_mass,
        }
        print(
            f"{st:14s} | growth_L1={worst_growth_l1:.2e} | decline_L1={worst_decline_l1:.2e} "
            f"| speedup={speedup:5.2f}x | corner_9dec={avg_9dec_ms:6.1f}ms | mass_err={worst_mass:.2e}"
        )
        if worst_growth_l1 > rel_tol or worst_decline_l1 > rel_tol:
            raise AssertionError(
                f"Engine equivalence failed on {st}: growth_L1={worst_growth_l1:.2e}, "
                f"decline_L1={worst_decline_l1:.2e} (tol={rel_tol:.2e})"
            )

    return summary
