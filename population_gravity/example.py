"""Example: downscale one state for one time step from the Zenodo archive."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Optional

import pandas as pd

from population_gravity import Model


def run_state_step(
    root_dir: str,
    state_name: str,
    scenario: str,
    hist_year: int,
    projection_year: int,
    alpha_urban: float,
    alpha_rural: float,
    beta_urban: float,
    beta_rural: float,
    output_dir: str,
    kernel_distance_meters: float = 100000.0,
    urban_pop_n: Optional[float] = None,
    rural_pop_n: Optional[float] = None,
    legacy_compat: bool = True,
) -> None:
    """Downscale one state for one time step using archive-style file names.

    Parameters
    ----------
    root_dir
        Directory that holds one folder per state, as in the Zenodo archive.
    state_name
        State folder name, lowercase with underscores.
    scenario
        ``"SSP2"``, ``"SSP3"`` or ``"SSP5"``.
    hist_year
        Year of the base population rasters.
    projection_year
        Year to downscale to.
    alpha_urban
        Urban returns-to-scale exponent.
    alpha_rural
        Rural returns-to-scale exponent.
    beta_urban
        Urban distance-decay rate per kilometre.
    beta_rural
        Rural distance-decay rate per kilometre.
    output_dir
        Directory for the output GeoTIFFs.
    kernel_distance_meters
        Neighborhood radius in metres.
    urban_pop_n
        Projected urban total. Read from the projection file unless both totals are given.
    rural_pop_n
        Projected rural total.
    legacy_compat
        Reproduce the published 2020 behavior.
    """
    input_dir = Path(root_dir) / state_name / "inputs"
    prefix = (
        state_name
        if (input_dir / f"{state_name}_within_indices.txt").is_file()
        else state_name.replace("_", " ")
    )

    if hist_year <= 2010:
        hist_rural = input_dir / f"{prefix}_rural_{hist_year}_1km.tif"
        hist_urban = input_dir / f"{prefix}_urban_{hist_year}_1km.tif"
    else:
        hist_rural = input_dir / f"{prefix}_{scenario.upper()}_rural_{hist_year}_1km.tif"
        hist_urban = input_dir / f"{prefix}_{scenario.upper()}_urban_{hist_year}_1km.tif"

    run = Model(
        grid_coordinates_file=str(input_dir / f"{prefix}_coordinates.csv"),
        base_rural_pop_raster=str(hist_rural),
        base_urban_pop_raster=str(hist_urban),
        historical_suitability_raster=str(input_dir / f"{prefix}_mask_short_term.tif"),
        projected_population_file=str(input_dir / f"{prefix}_{scenario.upper()}_popproj.csv"),
        urban_pop_proj_n=urban_pop_n,
        rural_pop_proj_n=rural_pop_n,
        one_dimension_indices_file=str(input_dir / f"{prefix}_within_indices.txt"),
        output_directory=output_dir,
        alpha_urban=alpha_urban,
        alpha_rural=alpha_rural,
        beta_urban=beta_urban,
        beta_rural=beta_rural,
        kernel_distance_meters=kernel_distance_meters,
        scenario=scenario,
        state_name=state_name,
        historic_base_year=hist_year,
        projection_year=projection_year,
        write_raster=True,
        write_array1d=False,
        write_array2d=False,
        write_csv=False,
        write_suitability=False,
        write_logfile=False,
        output_total=True,
        legacy_compat=legacy_compat,
    )
    run.downscale()


if __name__ == "__main__":
    data_root = os.environ.get(
        "POPGRAV_DATA_DIR",
        "/Users/d3y010/projects/population/zoraghein-oneill_population_gravity_inputs_outputs",
    )
    state = "vermont"
    ssp = "SSP3"
    params_df = pd.read_csv(
        Path(data_root) / state / "inputs" / f"{state}_{ssp}_params.csv"
    )
    row_2020 = params_df.loc[params_df["Year"] == 2020].iloc[0]

    run_state_step(
        root_dir=data_root,
        state_name=state,
        scenario=ssp,
        hist_year=2010,
        projection_year=2020,
        alpha_urban=float(row_2020["Alpha_Urban"]),
        alpha_rural=float(row_2020["Alpha_Rural"]),
        beta_urban=float(row_2020["Beta_Urban"]),
        beta_rural=float(row_2020["Beta_Rural"]),
        output_dir=os.path.join(os.getcwd(), "example_outputs"),
    )
