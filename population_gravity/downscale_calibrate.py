"""Calibrate the gravity parameters against two historical population grids.

Authors: Hamidreza Zoraghein, Chris R. Vernon. License: BSD 2-Clause, see LICENSE and DISCLAIMER.
"""

from __future__ import annotations

import logging
import os
from typing import TYPE_CHECKING, Any, Dict, List, Sequence, Tuple, Union

import numpy as np
import pandas as pd
import scipy.optimize

import population_gravity.downscale_utilities as utils

if TYPE_CHECKING:
    from population_gravity.read_config import ReadConfig


def build_iterator(
    obj_x: Union[Sequence[float], np.ndarray], obj_y: Union[Sequence[float], np.ndarray]
) -> List[Tuple[float, float]]:
    """Pair every ``alpha`` candidate with every ``beta`` candidate.

    Parameters
    ----------
    obj_x
        Candidate ``alpha`` values.
    obj_y
        Candidate ``beta`` values.

    Returns
    -------
    list of tuple of float
        ``(alpha, beta)`` pairs, with ``beta`` varying fastest.
    """
    return [(float(x), float(y)) for x in obj_x for y in obj_y]


def final_optimization(
    df: pd.DataFrame,
    params: Tuple[Any, ...],
    parameters_dict: Dict[str, np.ndarray],
    bounds: Tuple[Tuple[float, float], Tuple[float, float]],
    setting: str,
    optimizer_method: str = "SLSQP",
    logger: logging.Logger | None = None,
    grid_shape: Tuple[int, int] | None = None,
    regular_kernel: Tuple[np.ndarray, np.ndarray, int, int] | None = None,
    legacy_compat: bool = True,
    pop_min_threshold: float = 0.0,
) -> Dict[str, np.ndarray]:
    """Refine the best grid-search result with a bounded optimizer (pass two).

    Parameters
    ----------
    df
        Pass-one results with ``a``, ``b`` and ``estimate`` columns.
    params
        Arrays for the objective, in the order year-one population, year-two population,
        year-one total population, suitability mask, distance matrix, state indices.
    parameters_dict
        Dictionary that receives the result. It is modified in place.
    bounds
        ``((alpha_lower, alpha_upper), (beta_lower, beta_upper))``.
    setting
        ``"urban"`` or ``"rural"``; the key written to ``parameters_dict``.
    optimizer_method
        ``scipy.optimize.minimize`` method.
    logger
        Logger for the outcome. Defaults to the package logger.
    grid_shape
        Raster shape as ``(rows, columns)``. Together with ``regular_kernel`` this selects
        the FFT engine.
    regular_kernel
        Kernel returned by ``build_regular_grid_kernel()``.
    legacy_compat
        Reproduce the published 2020 behavior.
    pop_min_threshold
        Smallest population that contributes when ``alpha`` is negative in v2 mode.

    Returns
    -------
    dict of str to numpy.ndarray
        ``parameters_dict`` with ``[alpha, beta]`` stored under ``setting``.
    """
    log = logger or logging.getLogger("population_gravity")

    best_row = df.loc[df["estimate"].idxmin()]
    x0 = (float(best_row["a"]), float(best_row["b"]))

    arr_1st, arr_2nd, arr_tot_1st, mask_arr, dist_matrix, within_indices = params

    def _objective(z: np.ndarray) -> float:
        return utils.pop_min_function(
            z,
            arr_1st,
            arr_2nd,
            arr_tot_1st,
            mask_arr,
            dist_matrix,
            within_indices,
            grid_shape=grid_shape,
            regular_kernel=regular_kernel,
            legacy_compat=legacy_compat,
            pop_min_threshold=pop_min_threshold,
        )

    method = optimizer_method.strip()
    if method.upper() == "SLSQP":
        options: Dict[str, Any] = {"disp": False, "eps": 0.01, "ftol": 0.01}
        result = scipy.optimize.minimize(
            _objective,
            x0=x0,
            method="SLSQP",
            options=options,
            bounds=bounds,
        )
    else:
        result = scipy.optimize.minimize(
            _objective,
            x0=x0,
            method=method,
            bounds=bounds,
        )

    log.info(
        "\tOptimization Outcomes for %s (%s): x=%s, fun=%s, success=%s",
        setting,
        method,
        result.x,
        result.fun,
        result.success,
    )

    parameters_dict[setting] = np.asarray(result.x, dtype=np.float64)
    return parameters_dict


def calibration(cfg: ReadConfig) -> Tuple[float, float, float, float]:
    """Calibrate urban and rural ``alpha`` and ``beta`` for a state.

    Minimizes the sum of absolute differences between the observed year-two grid and the
    grid modeled from year one. A grid search over the pass-one bounds is followed by a
    bounded optimizer. A setting with no population in either year gets ``(0.0, 0.0)``.
    The result is also written to ``<state>_<scenario>_calibration_parameters.csv``.

    Parameters
    ----------
    cfg
        Configured ``Model`` or ``ReadConfig`` instance. Supplies the
        calibration rasters, search bounds and output directory.

    Returns
    -------
    alpha_urban : float
        Calibrated urban returns-to-scale exponent.
    alpha_rural : float
        Calibrated rural returns-to-scale exponent.
    beta_urban : float
        Calibrated urban distance-decay rate.
    beta_rural : float
        Calibrated rural distance-decay rate.
    """
    log = getattr(cfg, "logger", logging.getLogger("population_gravity"))
    legacy_compat = bool(getattr(cfg, "legacy_compat", True))
    pop_min_threshold = float(getattr(cfg, "pop_min_threshold", 0.0))
    optimizer_method = str(getattr(cfg, "optimizer_method", "SLSQP"))

    out_cal = os.path.join(
        cfg.output_directory,
        f"{cfg.state_name}_{cfg.scenario}_calibration_parameters.csv",
    )

    # Read and sanitize negative nodata to 0.0 before summing total population
    def _read_clean(path: str) -> np.ndarray:
        arr = utils.raster_to_array(path)
        return np.where(arr < 0.0, 0.0, arr)

    arr_pop_rur_1st_2d = _read_clean(cfg.calibration_rural_year_one_raster)
    arr_pop_rur_2nd_2d = _read_clean(cfg.calibration_rural_year_two_raster)
    arr_pop_urb_1st_2d = _read_clean(cfg.calibration_urban_year_one_raster)
    arr_pop_urb_2nd_2d = _read_clean(cfg.calibration_urban_year_two_raster)

    grid_shape = arr_pop_urb_2nd_2d.shape
    arr_pop_rur_1st = arr_pop_rur_1st_2d.flatten()
    arr_pop_rur_2nd = arr_pop_rur_2nd_2d.flatten()
    arr_pop_urb_1st = arr_pop_urb_1st_2d.flatten()
    arr_pop_urb_2nd = arr_pop_urb_2nd_2d.flatten()
    arr_pop_tot_1st = arr_pop_rur_1st + arr_pop_urb_1st

    raster_res = getattr(cfg, "raster_res", None)
    if raster_res is None:
        t = cfg.template_raster[4]["transform"]
        raster_res = (abs(t.a), abs(t.e))
    regular_kernel = utils.build_regular_grid_kernel(
        raster_res, cfg.kernel_distance_meters
    )

    a_list = np.linspace(
        cfg.pass_one_alpha_lower, cfg.pass_one_alpha_upper, cfg.brute_n_alphas
    )
    b_list = np.linspace(
        cfg.pass_one_beta_lower, cfg.pass_one_beta_upper, cfg.brute_n_betas
    )
    ab_iter = build_iterator(a_list, b_list)

    within_indices = cfg.one_dimension_indices
    widx_arr = np.asarray(within_indices, dtype=np.int64)
    suit_mask = cfg.historical_suitability_array
    bounds = (
        (cfg.pass_two_alpha_lower, cfg.pass_two_alpha_upper),
        (cfg.pass_two_beta_lower, cfg.pass_two_beta_upper),
    )

    parameters_dict: Dict[str, np.ndarray] = {}

    for setting in ("rural", "urban"):
        log.info("Processing calibration for: %s", setting)

        if setting == "urban":
            arr_1st, arr_2nd = arr_pop_urb_1st, arr_pop_urb_2nd
        else:
            arr_1st, arr_2nd = arr_pop_rur_1st, arr_pop_rur_2nd

        # Handle zero-population settings cleanly (e.g., District of Columbia rural)
        if float(arr_1st[widx_arr].sum()) == 0.0 and float(arr_2nd[widx_arr].sum()) == 0.0:
            log.info("\tSkipping %s optimization (zero population in both years); setting (0.0, 0.0).", setting)
            parameters_dict[setting] = np.array([0.0, 0.0], dtype=np.float64)
            continue

        fst_results = pd.DataFrame(
            {
                "a": np.repeat(a_list, cfg.brute_n_betas).astype(np.float64),
                "b": np.tile(b_list, cfg.brute_n_alphas).astype(np.float64),
                "estimate": np.full(
                    cfg.brute_n_alphas * cfg.brute_n_betas, np.nan, dtype=np.float64
                ),
            }
        )

        for index, a_b in enumerate(ab_iter):
            estimate = utils.pop_min_function(
                a_b,
                arr_1st,
                arr_2nd,
                arr_pop_tot_1st,
                suit_mask,
                None,
                within_indices,
                grid_shape=grid_shape,
                regular_kernel=regular_kernel,
                legacy_compat=legacy_compat,
                pop_min_threshold=pop_min_threshold,
            )
            fst_results.at[index, "estimate"] = estimate

        params = (arr_1st, arr_2nd, arr_pop_tot_1st, suit_mask, None, within_indices)
        parameters_dict = final_optimization(
            fst_results,
            params,
            parameters_dict,
            bounds,
            setting,
            optimizer_method=optimizer_method,
            logger=log,
            grid_shape=grid_shape,
            regular_kernel=regular_kernel,
            legacy_compat=legacy_compat,
            pop_min_threshold=pop_min_threshold,
        )

    alpha_urban = float(parameters_dict["urban"][0])
    beta_urban = float(parameters_dict["urban"][1])
    alpha_rural = float(parameters_dict["rural"][0])
    beta_rural = float(parameters_dict["rural"][1])

    log.info("\tWriting parameterization file:  %s", out_cal)
    with open(out_cal, "w", encoding="utf-8") as out_csv:
        out_csv.write("Region,SSP,Alpha_Rural,Beta_Rural,Alpha_Urban,Beta_Urban\n")
        out_csv.write(
            f"{cfg.state_name},{cfg.scenario},{alpha_rural},{beta_rural},{alpha_urban},{beta_urban}\n"
        )

    return alpha_urban, alpha_rural, beta_urban, beta_rural
