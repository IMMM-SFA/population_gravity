"""
Configuration reader for the population_gravity model.

@author   Chris R. Vernon
@email:   chris.vernon@pnnl.gov

License:  BSD 2-Clause, see LICENSE and DISCLAIMER files
"""

from __future__ import annotations

import datetime
import json
import os
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import rasterio
import yaml

import population_gravity.downscale_utilities as utils


class ReadConfig:
    """Read configuration data either from a YAML file or keyword arguments.

    Keyword arguments take precedence over YAML values when both are supplied.
    Heavy disk resources (template raster, suitability mask, within-state indices,
    and optional coordinate CSV) are lazily cached to avoid redundant I/O.
    """

    DATETIME_FORMAT = "%Y-%m-%d_%Hh%Mm%Ss"

    # Key names supported in YAML config files
    OUT_DIR_KEY = "output_directory"
    START_STEP_KEY = "start_step"
    THROUGH_STEP_KEY = "through_step"
    ALPHA_KEY = "alpha_param"
    BETA_KEY = "beta_param"

    # Acceptable parameter range bounds
    MAX_PARAM_VALUE = 10.0
    MIN_PARAM_VALUE = -10.0

    # Default microscopic population floor in v2 mode (legacy_compat=False)
    DEFAULT_V2_POP_MIN_THRESHOLD = 1e-2

    def __init__(
        self,
        config_file: Optional[str] = None,
        grid_coordinates_file: Optional[str] = None,
        historical_suitability_raster: Optional[str] = None,
        base_rural_pop_raster: Optional[str] = None,
        base_urban_pop_raster: Optional[str] = None,
        projected_population_file: Optional[str] = None,
        one_dimension_indices_file: Optional[str] = None,
        output_directory: Optional[str] = None,
        alpha_urban: Optional[float] = None,
        beta_urban: Optional[float] = None,
        alpha_rural: Optional[float] = None,
        beta_rural: Optional[float] = None,
        scenario: Optional[str] = None,
        state_name: Optional[str] = None,
        historic_base_year: Optional[int] = None,
        projection_year: Optional[int] = None,
        rural_pop_proj_n: Optional[float] = None,
        urban_pop_proj_n: Optional[float] = None,
        calibration_urban_year_one_raster: Optional[str] = None,
        calibration_urban_year_two_raster: Optional[str] = None,
        calibration_rural_year_one_raster: Optional[str] = None,
        calibration_rural_year_two_raster: Optional[str] = None,
        kernel_distance_meters: Optional[float] = 100000.0,
        write_raster: bool = True,
        write_csv: bool = False,
        write_array1d: bool = False,
        write_array2d: bool = False,
        run_number: Any = "",
        write_logfile: bool = True,
        compress_csv: bool = True,
        output_total: bool = True,
        write_suitability: bool = False,
        pass_one_alpha_upper: float = 1.0,
        pass_one_alpha_lower: float = -1.0,
        pass_one_beta_upper: float = 1.0,
        pass_one_beta_lower: float = 0.0,
        pass_two_alpha_upper: float = 2.0,
        pass_two_alpha_lower: float = -2.0,
        pass_two_beta_upper: float = 2.0,
        pass_two_beta_lower: float = -0.5,
        brute_n_alphas: int = 10,
        brute_n_betas: int = 5,
        legacy_compat: bool = True,
        pop_min_threshold: Optional[float] = None,
        optimizer_method: str = "SLSQP",
    ) -> None:
        self._config_file = config_file
        self._config_cache: Optional[Dict[str, Any]] = None
        if self._config_file is not None:
            self.validate_file(self._config_file)
            self._config_cache = self.get_yaml(self._config_file)

        def _resolve(arg_val: Any, key: str, default: Any = None) -> Any:
            if arg_val is not None:
                return arg_val
            if self._config_cache is not None and key in self._config_cache:
                return self._config_cache[key]
            return default

        self._alpha_urban = _resolve(alpha_urban, "alpha_urban")
        self._alpha_rural = _resolve(alpha_rural, "alpha_rural")
        self._beta_urban = _resolve(beta_urban, "beta_urban")
        self._beta_rural = _resolve(beta_rural, "beta_rural")
        self._kernel_distance_meters = _resolve(
            kernel_distance_meters, "kernel_distance_meters", 100000.0
        )
        self._output_directory = _resolve(output_directory, self.OUT_DIR_KEY)

        self.grid_coordinates_file = self.validate_file(
            _resolve(grid_coordinates_file, "grid_coordinates_file")
        )
        self._grid_coordinates_array: Optional[np.ndarray] = None

        self.historical_suitability_raster = self.validate_file(
            _resolve(historical_suitability_raster, "historical_suitability_raster")
        )
        if self.historical_suitability_raster is None:
            raise ValueError("`historical_suitability_raster` must be provided.")

        self.base_rural_pop_raster = self.validate_file(
            _resolve(base_rural_pop_raster, "base_rural_pop_raster")
        )
        self.base_urban_pop_raster = self.validate_file(
            _resolve(base_urban_pop_raster, "base_urban_pop_raster")
        )

        self._projected_population_file = _resolve(
            projected_population_file, "projected_population_file"
        )
        self._one_dimension_indices_file = _resolve(
            one_dimension_indices_file, "one_dimension_indices_file"
        )

        raw_scenario = _resolve(scenario, "scenario")
        if not isinstance(raw_scenario, str) or not raw_scenario.strip():
            raise ValueError("`scenario` must be a non-empty string.")
        self.scenario = raw_scenario.strip().lower()

        raw_state = _resolve(state_name, "state_name")
        if not isinstance(raw_state, str) or not raw_state.strip():
            raise ValueError("`state_name` must be a non-empty string.")
        self.state_name = raw_state.strip().lower()

        self.historic_base_year = self.validate_step(
            _resolve(historic_base_year, "historic_base_year"), "historic_base_year"
        )
        self.projection_year = self.validate_step(
            _resolve(projection_year, "projection_year"), "projection_year"
        )

        self._rural_pop_proj_n = _resolve(rural_pop_proj_n, "rural_pop_proj_n")
        self._urban_pop_proj_n = _resolve(urban_pop_proj_n, "urban_pop_proj_n")

        self.write_raster = bool(_resolve(write_raster, "write_raster", True))
        self.write_csv = bool(_resolve(write_csv, "write_csv", False))
        self.write_array1d = bool(_resolve(write_array1d, "write_array1d", False))
        self.write_array2d = bool(_resolve(write_array2d, "write_array2d", False))
        self.run_number = _resolve(run_number, "run_number", "")
        self.write_logfile = bool(_resolve(write_logfile, "write_logfile", True))
        self.compress_csv = bool(_resolve(compress_csv, "compress_csv", True))
        self.output_total = bool(_resolve(output_total, "output_total", True))
        self.write_suitability = bool(
            _resolve(write_suitability, "write_suitability", False)
        )

        # Compatibility & scientific-mode configuration
        self.legacy_compat = bool(_resolve(legacy_compat, "legacy_compat", True))
        raw_thresh = _resolve(pop_min_threshold, "pop_min_threshold")
        if raw_thresh is not None:
            self.pop_min_threshold = float(raw_thresh)
        else:
            self.pop_min_threshold = (
                0.0 if self.legacy_compat else self.DEFAULT_V2_POP_MIN_THRESHOLD
            )
        self.optimizer_method = str(
            _resolve(optimizer_method, "optimizer_method", "SLSQP")
        )

        # Calibration specific entries
        self.calibration_urban_year_one_raster = self.validate_file(
            _resolve(
                calibration_urban_year_one_raster, "calibration_urban_year_one_raster"
            )
        )
        self.calibration_urban_year_two_raster = self.validate_file(
            _resolve(
                calibration_urban_year_two_raster, "calibration_urban_year_two_raster"
            )
        )
        self.calibration_rural_year_one_raster = self.validate_file(
            _resolve(
                calibration_rural_year_one_raster, "calibration_rural_year_one_raster"
            )
        )
        self.calibration_rural_year_two_raster = self.validate_file(
            _resolve(
                calibration_rural_year_two_raster, "calibration_rural_year_two_raster"
            )
        )
        self.pass_one_alpha_upper = float(
            _resolve(pass_one_alpha_upper, "pass_one_alpha_upper", 1.0)
        )
        self.pass_one_alpha_lower = float(
            _resolve(pass_one_alpha_lower, "pass_one_alpha_lower", -1.0)
        )
        self.pass_one_beta_upper = float(
            _resolve(pass_one_beta_upper, "pass_one_beta_upper", 1.0)
        )
        self.pass_one_beta_lower = float(
            _resolve(pass_one_beta_lower, "pass_one_beta_lower", 0.0)
        )
        self.pass_two_alpha_upper = float(
            _resolve(pass_two_alpha_upper, "pass_two_alpha_upper", 2.0)
        )
        self.pass_two_alpha_lower = float(
            _resolve(pass_two_alpha_lower, "pass_two_alpha_lower", -2.0)
        )
        self.pass_two_beta_upper = float(
            _resolve(pass_two_beta_upper, "pass_two_beta_upper", 2.0)
        )
        self.pass_two_beta_lower = float(
            _resolve(pass_two_beta_lower, "pass_two_beta_lower", -0.5)
        )
        self.brute_n_alphas = int(_resolve(brute_n_alphas, "brute_n_alphas", 10))
        self.brute_n_betas = int(_resolve(brute_n_betas, "brute_n_betas", 5))

        # Caches for heavy raster/index properties
        self._template_raster_cache: Optional[
            Tuple[np.ndarray, np.ndarray, int, int, Dict[str, Any]]
        ] = None
        self._one_dimension_indices_cache: Optional[List[int]] = None
        self._df_indices_cache: Optional[pd.DataFrame] = None

        # Read metadata and bounding box from template suitability raster, then close cleanly
        with rasterio.open(self.historical_suitability_raster) as src:
            self.metadata = src.meta.copy()
            self.bbox = utils.create_bbox(src)
            self.raster_transform = src.transform
            self.raster_res = src.res
            self.raster_shape = (src.height, src.width)
            self.template_raster_object = src  # kept closed; zero leaked file descriptors

        # Import population projection CSV only when provided & manual totals not supplied
        self.df_projected = self.process_df_projected()

        self.date_time_string = datetime.datetime.now().strftime(self.DATETIME_FORMAT)
        self.datetime_format = self.DATETIME_FORMAT

        # Validate output directory (must be specified; created in Model.initialize if missing)
        self.output_directory = self.set_output_directory()
        if self.output_directory is not None:
            self.logfile = os.path.join(
                self.output_directory,
                f"logfile_{self.scenario}_{self.state_name}_{self.date_time_string}.log",
            )
        else:
            self.logfile = None

    @property
    def alpha_urban(self) -> Optional[float]:
        """Alpha urban parameter for model."""
        return self.validate_parameter(self._alpha_urban, "alpha_urban")

    @alpha_urban.setter
    def alpha_urban(self, value: Optional[float]) -> None:
        self._alpha_urban = self.validate_parameter(value, "alpha_urban")

    @property
    def alpha_rural(self) -> Optional[float]:
        """Alpha rural parameter for model."""
        return self.validate_parameter(self._alpha_rural, "alpha_rural")

    @alpha_rural.setter
    def alpha_rural(self, value: Optional[float]) -> None:
        self._alpha_rural = self.validate_parameter(value, "alpha_rural")

    @property
    def beta_urban(self) -> Optional[float]:
        """Beta urban parameter for model."""
        return self.validate_parameter(self._beta_urban, "beta_urban")

    @beta_urban.setter
    def beta_urban(self, value: Optional[float]) -> None:
        self._beta_urban = self.validate_parameter(value, "beta_urban")

    @property
    def beta_rural(self) -> Optional[float]:
        """Beta rural parameter for model."""
        return self.validate_parameter(self._beta_rural, "beta_rural")

    @beta_rural.setter
    def beta_rural(self, value: Optional[float]) -> None:
        self._beta_rural = self.validate_parameter(value, "beta_rural")

    @property
    def kernel_distance_meters(self) -> Optional[float]:
        """Distance kernel in meters; default 100,000 meters."""
        return self.validate_float(self._kernel_distance_meters)

    @kernel_distance_meters.setter
    def kernel_distance_meters(self, value: Optional[float]) -> None:
        self._kernel_distance_meters = self.validate_float(value)

    @property
    def grid_coordinates_array(self) -> Optional[np.ndarray]:
        """Lazily load and cache grid coordinates array from CSV (or infer from raster)."""
        if self._grid_coordinates_array is None:
            if self.grid_coordinates_file is not None:
                self._grid_coordinates_array = self.get_grid_coordinates_array()
            else:
                self._grid_coordinates_array = self._infer_grid_coordinates_from_raster()
        return self._grid_coordinates_array

    def _infer_grid_coordinates_from_raster(self) -> np.ndarray:
        """Compute cell-center ``(XCoord, YCoord, FID)`` directly from the raster affine transform."""
        rows, cols = self.raster_shape
        t = self.raster_transform
        r_idx = np.arange(rows, dtype=np.float64)
        c_idx = np.arange(cols, dtype=np.float64)
        cc, rr = np.meshgrid(c_idx, r_idx)
        # Pixel center coordinates: transform * (col + 0.5, row + 0.5)
        x = t.c + (cc + 0.5) * t.a + (rr + 0.5) * t.b
        y = t.f + (cc + 0.5) * t.d + (rr + 0.5) * t.e
        fids = np.arange(rows * cols, dtype=np.float64)
        return np.column_stack([x.ravel(), y.ravel(), fids])

    def process_df_projected(self) -> Optional[pd.DataFrame]:
        """Load population projection CSV when provided and manual overrides are not set."""
        if (
            self._urban_pop_proj_n is None
            and self._rural_pop_proj_n is None
            and self._projected_population_file is not None
        ):
            df = pd.read_csv(self.projected_population_file)
            df.columns = [i.lower() for i in df.columns]
            if "scenario" in df.columns:
                df["scenario"] = df["scenario"].astype(str).str.lower()
            return df
        return None

    def set_output_directory(self) -> Optional[str]:
        """Resolve output directory path; raise NotADirectoryError if path points to a file."""
        directory = self._output_directory
        if directory is None:
            return None
        if os.path.isfile(directory):
            raise NotADirectoryError(
                f"Output directory path points to an existing file: {directory}"
            )
        return directory

    @property
    def historical_suitability_2darray(self) -> np.ndarray:
        """Cached 2D historical suitability mask array."""
        return self.template_raster[0]

    @property
    def historical_suitability_array(self) -> np.ndarray:
        """Cached flattened 1D historical suitability mask array."""
        return self.template_raster[1]

    @property
    def df_indices(self) -> pd.DataFrame:
        """Cached DataFrame mapping linear raster indices to (row, column)."""
        if self._df_indices_cache is None:
            self._df_indices_cache = utils.all_index_retriever(
                self.historical_suitability_2darray, ["row", "column"]
            )
        return self._df_indices_cache

    @property
    def df_indicies(self) -> pd.DataFrame:
        """Backwards-compatible alias for ``df_indices``."""
        return self.df_indices

    @property
    def one_dimension_indices_file(self) -> Optional[str]:
        """File describing flattened 1D grid indices within the target state boundary."""
        return self.validate_file(self._one_dimension_indices_file)

    @property
    def one_dimension_indices(self) -> List[int]:
        """Cached list of flattened 1D grid indices for the target state."""
        if self._one_dimension_indices_cache is None:
            idx_file = self.one_dimension_indices_file
            if idx_file is None:
                raise ValueError("`one_dimension_indices_file` must be provided.")
            with open(idx_file, "r", encoding="utf-8") as fh:
                self._one_dimension_indices_cache = json.load(fh)
        return self._one_dimension_indices_cache

    def get_grid_coordinates_array(self) -> np.ndarray:
        """Load grid coordinates CSV sorted by FID into an ``(N, 3)`` NumPy array."""
        df = pd.read_csv(self.grid_coordinates_file)
        df = df.sort_values("FID").set_index("FID", drop=False)
        df.index.name = None
        df = df[["XCoord", "YCoord", "FID"]].copy()
        return df.values

    @property
    def urban_pop_proj_n(self) -> Optional[float]:
        """Urban population projection count for the target projection year."""
        return self.validate_float(self._urban_pop_proj_n)

    @urban_pop_proj_n.setter
    def urban_pop_proj_n(self, value: Optional[float]) -> None:
        self._urban_pop_proj_n = self.validate_float(value)

    @property
    def rural_pop_proj_n(self) -> Optional[float]:
        """Rural population projection count for the target projection year."""
        return self.validate_float(self._rural_pop_proj_n)

    @rural_pop_proj_n.setter
    def rural_pop_proj_n(self, value: Optional[float]) -> None:
        self._rural_pop_proj_n = self.validate_float(value)

    @property
    def projected_population_file(self) -> Optional[str]:
        """Full path to projected population CSV file."""
        return self.validate_file(self._projected_population_file)

    @property
    def config(self) -> Optional[Dict[str, Any]]:
        """Cached YAML configuration dict (or None if no config file was given)."""
        return self._config_cache

    @property
    def template_raster(
        self,
    ) -> Tuple[np.ndarray, np.ndarray, int, int, Dict[str, Any]]:
        """Cached template raster tuple: ``(array2d, array1d, rows, cols, profile)``."""
        if self._template_raster_cache is None:
            with rasterio.open(self.historical_suitability_raster) as src_raster:
                profile = src_raster.profile.copy()
                if not profile.get("tiled", False):
                    profile.pop("blockxsize", None)
                array2d = src_raster.read(1)
                row_count, col_count = array2d.shape
                array1d = array2d.flatten()
            self._template_raster_cache = (
                array2d,
                array1d,
                row_count,
                col_count,
                profile,
            )
        return self._template_raster_cache

    def validate_parameter(self, param: Any, key: str) -> Optional[float]:
        """Validate parameter type and range; returns None if unset (e.g. calibration)."""
        val = param
        if val is None and self.config is not None:
            val = self.validate_key(self.config, key)
        if val is None:
            return None
        is_float = self.validate_float(val)
        return self.validate_range(is_float)

    def validate_range(self, value: Optional[float]) -> Optional[float]:
        """Ensure a non-None float falls within ``[MIN_PARAM_VALUE, MAX_PARAM_VALUE]``."""
        if value is None:
            return None
        if self.MIN_PARAM_VALUE <= value <= self.MAX_PARAM_VALUE:
            return value
        raise ValueError(
            f"Parameter value '{value}' is not within the valid range of "
            f"{self.MIN_PARAM_VALUE} - {self.MAX_PARAM_VALUE}."
        )

    @staticmethod
    def validate_float(val: Any) -> Optional[float]:
        """Ensure parameter value can be converted to float."""
        if val is None:
            return None
        try:
            return float(val)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Parameter value '{val}' is not a valid float.") from exc

    @staticmethod
    def validate_directory(directory: Optional[str]) -> Optional[str]:
        """Validate that a non-None directory path exists on disk."""
        if directory is None:
            return None
        if os.path.isdir(directory):
            return directory
        raise NotADirectoryError(f"Directory: {directory} does not exist.")

    @staticmethod
    def validate_file(file: Optional[str]) -> Optional[str]:
        """Validate that a non-None file path exists on disk."""
        if file is None:
            return None
        if os.path.isfile(file):
            return file
        raise FileNotFoundError(f"File: {file} does not exist.")

    def validate_step(self, step: Any, key: str) -> Optional[int]:
        """Validate step year existence and integer value."""
        val = step
        if val is None and self.config is not None:
            val = self.validate_key(self.config, key)
        return self.validate_int(val)

    @staticmethod
    def validate_int(n: Any) -> Optional[int]:
        """Ensure time step can be converted to int."""
        if n is None:
            return None
        try:
            return int(n)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Value '{n}' is not a valid integer.") from exc

    @staticmethod
    def validate_key(yaml_object: Dict[str, Any], key: str) -> Any:
        """Return value for ``key`` in YAML dict, or None if missing."""
        return yaml_object.get(key)

    @staticmethod
    def get_yaml(config_file: str) -> Dict[str, Any]:
        """Safely read a YAML configuration file using ``yaml.safe_load``."""
        with open(config_file, "r", encoding="utf-8") as yml:
            data = yaml.safe_load(yml)
        return data if isinstance(data, dict) else {}
