"""
Population downscaling function for the population_gravity model.

@author   Hamid Zoraghein, Chris R. Vernon
@email:   hzoraghein@popcouncil.org, chris.vernon@pnnl.gov

License:  BSD 2-Clause, see LICENSE and DISCLAIMER files
"""

from __future__ import annotations

import logging
import os
from typing import Any, Optional, Tuple

import numpy as np

import population_gravity.downscale_utilities as utils


def _get_logger(cfg: Any) -> logging.Logger:
    return getattr(cfg, "logger", logging.getLogger("population_gravity"))


def _read_raster_2d(source: Any) -> np.ndarray:
    if isinstance(source, (str, os.PathLike)):
        arr = utils.raster_to_array(os.fspath(source))
    else:
        arr = source.read(1)
    return np.where(arr < 0.0, 0.0, arr)


def pop_projection(
    cfg: Any,
    urban_raster: Any,
    rural_raster: Any,
    alpha_urban: float,
    beta_urban: float,
    alpha_rural: float,
    beta_rural: float,
    rural_pop_proj_n: Optional[float],
    urban_pop_proj_n: Optional[float],
    yr: int,
    cut_off_meters: float = 100000.0,
    return_in_memory: bool = False,
) -> Tuple[Any, Any]:
    """Downscale state-level urban and rural population projections to a 1 km grid.

    Uses an analytic regular-grid disk kernel and hybrid 2D FFT + sparse outlier
    convolution (strictly 2D-bounded, no ``pathos`` pool leaks). Respects
    ``cfg.legacy_compat`` and ``cfg.pop_min_threshold``.
    """
    legacy_compat = bool(getattr(cfg, "legacy_compat", True))
    pop_min_threshold = float(getattr(cfg, "pop_min_threshold", 0.0))

    time_one_data = {"rural": rural_raster, "urban": urban_raster}
    population_1st_2d = {
        setting: _read_raster_2d(src) for setting, src in time_one_data.items()
    }
    total_population_1st_2d = population_1st_2d["rural"] + population_1st_2d["urban"]

    h, w = total_population_1st_2d.shape
    widx = np.asarray(cfg.one_dimension_indices, dtype=np.int64)
    rows_w, cols_w = np.divmod(widx, w)
    mask_within = cfg.historical_suitability_array[widx]

    # Build analytic regular-grid kernel from raster resolution (no CSV / KDTree needed)
    raster_res = getattr(cfg, "raster_res", None)
    if raster_res is None:
        t = cfg.template_raster[4]["transform"]
        raster_res = (abs(t.a), abs(t.e))
    dist_km_2d, valid_mask, ry, rx = utils.build_regular_grid_kernel(
        raster_res, cut_off_meters
    )

    final_arrays = {}

    for setting in ("rural", "urban"):
        pop_first_year = population_1st_2d[setting].ravel()[widx]

        if cfg.df_projected is None:
            pop_t2 = urban_pop_proj_n if setting == "urban" else rural_pop_proj_n
        else:
            col = "urbanpop" if setting == "urban" else "ruralpop"
            matched = cfg.df_projected.loc[
                (cfg.df_projected["year"] == yr)
                & (cfg.df_projected["scenario"] == cfg.scenario),
                col,
            ]
            if matched.empty:
                raise KeyError(
                    f"No projection target in projected_population_file for "
                    f"year={yr}, scenario='{cfg.scenario}'."
                )
            pop_t2 = float(matched.values[0])

        if setting == "urban":
            alpha_parameter = float(alpha_urban)
            beta_parameter = float(beta_urban)
        else:
            alpha_parameter = float(alpha_rural)
            beta_parameter = float(beta_rural)

        suit_2d = utils.compute_suitability_2d(
            total_pop_2d=total_population_1st_2d,
            alpha=alpha_parameter,
            beta=beta_parameter,
            dist_km_2d=dist_km_2d,
            valid_mask=valid_mask,
            ry=ry,
            rx=rx,
            legacy_compat=legacy_compat,
            pop_min_threshold=pop_min_threshold,
            focal_rows=rows_w,
            focal_cols=cols_w,
        )
        suitability_raw = suit_2d[rows_w, cols_w]

        pop_estimates, suitability_effective = utils.allocate_population(
            pop_first_year=pop_first_year,
            suitability_raw=suitability_raw,
            mask_within=mask_within,
            pop_t2=float(pop_t2),
            legacy_compat=legacy_compat,
            pop_min_threshold=pop_min_threshold,
        )

        if cfg.write_suitability:
            write_suitability(cfg, setting, yr, suitability_effective)

        final_arrays[setting] = pop_estimates
        write_outputs(cfg, setting, yr, pop_estimates)

    total_array = final_arrays["rural"] + final_arrays["urban"]
    if cfg.output_total:
        write_outputs(cfg, "total", yr, total_array)

    if return_in_memory:
        urban_output = utils.array_to_raster_memory(
            cfg.template_raster,
            final_arrays["urban"],
            cfg.one_dimension_indices,
            legacy_compat=legacy_compat,
        )
        rural_output = utils.array_to_raster_memory(
            cfg.template_raster,
            final_arrays["rural"],
            cfg.one_dimension_indices,
            legacy_compat=legacy_compat,
        )
        return urban_output, rural_output

    return final_arrays["urban"], final_arrays["rural"]


def write_suitability(cfg: Any, setting: str, yr: int, data: np.ndarray) -> None:
    """Write suitability data to a 1D NumPy array."""
    run_num = f"{cfg.run_number}_" if isinstance(cfg.run_number, int) else ""
    output_array = os.path.join(
        cfg.output_directory,
        f"{cfg.state_name}_1km_{cfg.scenario}_{setting}_{yr}_{run_num}suitability.npy",
    )
    _get_logger(cfg).info("Saving %s suitability array to:  %s", setting, output_array)
    np.save(output_array, data)


def write_outputs(cfg: Any, setting: str, yr: int, data: np.ndarray) -> None:
    """Write user-selected outputs to disk."""
    log = _get_logger(cfg)
    legacy_compat = bool(getattr(cfg, "legacy_compat", True))

    if cfg.write_raster:
        output_raster = construct_filename(cfg, setting, ".tif", yr)
        log.info("Saving %s raster to:  %s", setting, output_raster)
        utils.array_to_raster(
            cfg.template_raster,
            data,
            cfg.one_dimension_indices,
            output_raster,
            legacy_compat=legacy_compat,
        )

    if cfg.write_array2d:
        output_array = construct_filename(cfg, setting, "_2d.npy", yr)
        log.info("Saving %s array to:  %s", setting, output_array)
        utils.reshape_array_to_raster(
            cfg.template_raster,
            data,
            cfg.one_dimension_indices,
            output_array,
            legacy_compat=legacy_compat,
        )

    if cfg.write_array1d:
        output_array = construct_filename(cfg, setting, "_1d.npy", yr)
        log.info("Saving %s array to:  %s", setting, output_array)
        np.save(output_array, data)

    if cfg.write_csv:
        output_csv = construct_filename(cfg, setting, ".csv", yr)
        if cfg.compress_csv:
            log.info("Saving %s CSV to:  %s.gz", setting, output_csv)
        else:
            log.info("Saving %s CSV to:  %s", setting, output_csv)
        utils.raster_to_csv(
            data,
            cfg.grid_coordinates_array,
            output_csv,
            compress=cfg.compress_csv,
            within_indices=cfg.one_dimension_indices,
        )


def construct_filename(cfg: Any, setting: str, extension: str, yr: int) -> str:
    """Construct full output path for a given setting, extension, and year."""
    delim = "_" if isinstance(cfg.run_number, int) else ""
    return os.path.join(
        cfg.output_directory,
        f"{cfg.state_name}_1km_{cfg.scenario}_{setting}_{yr}{delim}{cfg.run_number}{extension}",
    )
