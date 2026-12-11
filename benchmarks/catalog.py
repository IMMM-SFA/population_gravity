"""Data catalog and path resolver for the Zoraghein & O'Neill (2020) Zenodo archive.

Handles:
- Local archive discovery via explicit path or ``POPGRAV_DATA_DIR`` env var.
- Space vs. underscore filename conventions for the 11 multi-word US regions.
- Target-year SSP parameter and state-level population projection lookups.
- 100 km neighbor lookup with safe handling for isolated states (Alaska, Hawaii).
- Named benchmark tiers (tier0, tier1, new_england, tier2/all).
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd

DEFAULT_DATA_DIR = Path(
    "/Users/d3y010/projects/population/zoraghein-oneill_population_gravity_inputs_outputs"
)
REPO_ROOT = Path(__file__).resolve().parent.parent
NEIGHBORS_100KM_CSV = (
    REPO_ROOT / "population_gravity" / "data" / "neighboring_states_100km.csv"
)
NEIGHBORS_150KM_CSV = (
    REPO_ROOT / "population_gravity" / "data" / "neighboring_states_150km.csv"
)

DECADES: Tuple[int, ...] = (2020, 2030, 2040, 2050, 2060, 2070, 2080, 2090, 2100)
SETTINGS: Tuple[str, ...] = ("urban", "rural", "total")

# Stratified benchmark tiers
TIER0_STATES: Tuple[str, ...] = ("district_of_columbia", "rhode_island")

TIER1_CORE_STATES: Tuple[str, ...] = (
    "district_of_columbia",  # 161 cells, RuralPop==0 all decades, space-named, dense border
    "rhode_island",          # 2,824 cells, space-named, growth->decline
    "delaware",              # 5,119 cells, extended urban growth then decline
    "hawaii",                # 16,651 cells, ESRI:102007, isolated standalone 2010->2100
    "vermont",               # 24,905 cells, canonical test state, severe decline collapse
    "west_virginia",         # 62,750 cells, pure 9/9 decline in both urban & rural, space-named
)

TIER1_SCALE_STATES: Tuple[str, ...] = (
    "california",            # 409,383 cells, large CONUS scaling/memory profile (2020 step)
)

NEW_ENGLAND_CLUSTER: Tuple[str, ...] = (
    "connecticut",           # 12,860 cells
    "maine",                 # 84,115 cells (100% of 100km neighbors inside New England!)
    "massachusetts",         # 20,977 cells
    "new_hampshire",         # 23,991 cells
    "rhode_island",          # 2,824 cells
    "vermont",               # 24,905 cells
)

CALIBRATION_BENCHMARK_STATES: Tuple[str, ...] = (
    "district_of_columbia",
    "rhode_island",
    "delaware",
    "vermont",
)


@dataclass(frozen=True)
class StatePaths:
    """Resolved input and reference output paths for a single US region."""

    state: str
    file_prefix: str
    state_dir: Path
    inputs_dir: Path
    model_outputs_dir: Path

    coordinates_csv: Path
    mask_raster: Path
    within_indices_txt: Path
    urban_2000_raster: Path
    rural_2000_raster: Path
    urban_2010_raster: Path
    rural_2010_raster: Path
    ssp2_params_csv: Path
    ssp3_params_csv: Path
    ssp3_popproj_csv: Path

    def reference_raster(self, scenario: str, setting: str, year: int) -> Path:
        """Path to the published Zoraghein & O'Neill (2020) output raster."""
        scen_upper = scenario.upper()
        return (
            self.model_outputs_dir
            / scen_upper
            / f"{self.file_prefix}_1km_{scen_upper}_{setting.lower()}_{year}.tif"
        )

    def params_csv(self, scenario: str) -> Path:
        scen_upper = scenario.upper()
        return self.inputs_dir / f"{self.file_prefix}_{scen_upper}_params.csv"

    def popproj_csv(self, scenario: str) -> Path:
        scen_upper = scenario.upper()
        return self.inputs_dir / f"{self.file_prefix}_{scen_upper}_popproj.csv"


@dataclass(frozen=True)
class GravityParams:
    """Gravity model parameters for a single (state, scenario, year)."""

    alpha_urban: float
    beta_urban: float
    alpha_rural: float
    beta_rural: float


@dataclass(frozen=True)
class PopTargets:
    """State-level population targets for a single (state, scenario, year)."""

    urban: float
    rural: float
    total: float


@dataclass(frozen=True)
class PublishedCalibration:
    """Published 2000->2010 calibration parameters and L1 objective values."""

    alpha_rural: float
    beta_rural: float
    alpha_urban: float
    beta_urban: float
    rural_value: float
    urban_value: float


class ZenodoCatalog:
    """Resolver for all 51 regions in the Zoraghein & O'Neill (2020) archive."""

    def __init__(self, data_dir: Optional[str | Path] = None) -> None:
        if data_dir is not None:
            self.data_dir = Path(data_dir)
        elif os.environ.get("POPGRAV_DATA_DIR"):
            self.data_dir = Path(os.environ["POPGRAV_DATA_DIR"])
        else:
            self.data_dir = DEFAULT_DATA_DIR

        if not self.data_dir.is_dir():
            raise FileNotFoundError(
                f"Zenodo data directory not found: {self.data_dir}\n"
                "Set POPGRAV_DATA_DIR or pass --data-dir pointing to the unpacked "
                "zoraghein-oneill_population_gravity_inputs_outputs archive "
                "(DOI: 10.5281/zenodo.3756179)."
            )

        self._neighbors_100km = self._load_neighbors(NEIGHBORS_100KM_CSV)
        self._neighbors_150km = self._load_neighbors(NEIGHBORS_150KM_CSV)
        self._state_cache: Dict[str, StatePaths] = {}

    @staticmethod
    def _load_neighbors(csv_path: Path) -> Dict[str, List[str]]:
        df = pd.read_csv(csv_path)
        mapping: Dict[str, List[str]] = {}
        for target, grp in df.groupby("target_state"):
            target_l = str(target).strip().lower()
            near = [str(n).strip().lower() for n in grp["near_state"].tolist()]
            # Target state first; other neighbors in reverse-alphabetical order so
            # rasterio.merge(method="first") reproduces standard alphabetical
            # last-writer-wins mosaicking (e.g. ArcGIS MosaicToNewRaster / gdal_merge)
            # where overlapping border mask-leakage pixels would otherwise differ.
            others = sorted({n for n in near if n != target_l}, reverse=True)
            mapping[target_l] = [target_l] + others
        return mapping

    def list_states(self) -> List[str]:
        """Return sorted directory names for all regions in the archive."""
        return sorted(
            d.name
            for d in self.data_dir.iterdir()
            if d.is_dir() and not d.name.startswith(".")
        )

    def get_neighbors(self, state: str, kernel_km: int = 100) -> List[str]:
        """Return ordered neighbor states (target state first).

        Isolated states not in the CONUS neighbor table (alaska, hawaii) return ``[state]``.
        """
        st = state.strip().lower()
        table = self._neighbors_100km if kernel_km <= 100 else self._neighbors_150km
        return list(table.get(st, [st]))

    def resolve_state(self, state: str) -> StatePaths:
        """Resolve all input and reference output paths for a region."""
        st = state.strip().lower()
        if st in self._state_cache:
            return self._state_cache[st]

        state_dir = self.data_dir / st
        inputs_dir = state_dir / "inputs"
        model_outputs_dir = state_dir / "outputs" / "model"

        if not inputs_dir.is_dir():
            raise FileNotFoundError(f"Missing inputs directory for '{st}': {inputs_dir}")

        # Handle space-named files for the 11 multi-word regions
        if (inputs_dir / f"{st}_within_indices.txt").is_file():
            prefix = st
        elif (inputs_dir / f"{st.replace('_', ' ')}_within_indices.txt").is_file():
            prefix = st.replace("_", " ")
        else:
            raise FileNotFoundError(
                f"Could not locate '*_within_indices.txt' for '{st}' in {inputs_dir}"
            )

        sp = StatePaths(
            state=st,
            file_prefix=prefix,
            state_dir=state_dir,
            inputs_dir=inputs_dir,
            model_outputs_dir=model_outputs_dir,
            coordinates_csv=inputs_dir / f"{prefix}_coordinates.csv",
            mask_raster=inputs_dir / f"{prefix}_mask_short_term.tif",
            within_indices_txt=inputs_dir / f"{prefix}_within_indices.txt",
            urban_2000_raster=inputs_dir / f"{prefix}_urban_2000_1km.tif",
            rural_2000_raster=inputs_dir / f"{prefix}_rural_2000_1km.tif",
            urban_2010_raster=inputs_dir / f"{prefix}_urban_2010_1km.tif",
            rural_2010_raster=inputs_dir / f"{prefix}_rural_2010_1km.tif",
            ssp2_params_csv=inputs_dir / f"{prefix}_SSP2_params.csv",
            ssp3_params_csv=inputs_dir / f"{prefix}_SSP3_params.csv",
            ssp3_popproj_csv=inputs_dir / f"{prefix}_SSP3_popproj.csv",
        )
        self._state_cache[st] = sp
        return sp

    def get_within_indices(self, state: str) -> List[int]:
        sp = self.resolve_state(state)
        with open(sp.within_indices_txt, "r", encoding="utf-8") as fh:
            return json.load(fh)

    def get_params(self, state: str, year: int, scenario: str = "SSP3") -> GravityParams:
        """Read target-year parameters for transition ``year-10 -> year``."""
        sp = self.resolve_state(state)
        df = pd.read_csv(sp.params_csv(scenario))
        if "Year" in df.columns:
            sub = df.loc[df["Year"] == year]
        else:
            sub = df
        if sub.empty:
            raise KeyError(
                f"No parameter row found for state={state}, scenario={scenario}, year={year}"
            )
        row = sub.iloc[0]
        return GravityParams(
            alpha_urban=float(row["Alpha_Urban"]),
            beta_urban=float(row["Beta_Urban"]),
            alpha_rural=float(row["Alpha_Rural"]),
            beta_rural=float(row["Beta_Rural"]),
        )

    def get_pop_targets(self, state: str, year: int, scenario: str = "SSP3") -> PopTargets:
        sp = self.resolve_state(state)
        df = pd.read_csv(sp.popproj_csv(scenario))
        sub = df.loc[
            (df["Year"] == year) & (df["Scenario"].str.lower() == scenario.lower())
        ]
        if sub.empty:
            raise KeyError(
                f"No population target for state={state}, scenario={scenario}, year={year}"
            )
        row = sub.iloc[0]
        return PopTargets(
            urban=float(row["UrbanPop"]),
            rural=float(row["RuralPop"]),
            total=float(row["TotalPop"]),
        )

    def get_published_calibration(self, state: str) -> PublishedCalibration:
        """Read published 2000->2010 calibration parameters and objective values from SSP2_params.csv."""
        sp = self.resolve_state(state)
        df = pd.read_csv(sp.ssp2_params_csv)
        row = df.iloc[0]
        return PublishedCalibration(
            alpha_rural=float(row["Alpha_Rural"]),
            beta_rural=float(row["Beta_Rural"]),
            alpha_urban=float(row["Alpha_Urban"]),
            beta_urban=float(row["Beta_Urban"]),
            rural_value=float(row["Rural_Value"]),
            urban_value=float(row["Urban_Value"]),
        )
