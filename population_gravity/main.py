"""
Model interface for the population_gravity model.

@author   Chris R. Vernon
@email:   chris.vernon@pnnl.gov

License:  BSD 2-Clause, see LICENSE and DISCLAIMER files
"""

from __future__ import annotations

import os
import time
from typing import Any, Optional, Tuple

import population_gravity.downscale_calibrate as calib
from population_gravity.logger import Logger
from population_gravity.process_step import ProcessStep


class Model(Logger):
    """Run the spatial population gravity calibration or downscaling model.

    Supports both legacy v1.x exact reproduction (``legacy_compat=True``, default)
    and improved v2 scientific mode (``legacy_compat=False``, eliminating mask
    leakage outside ``within_indices``, negative-alpha microscopic population
    blowups, and empty-cell weighting at ``alpha == 0``).
    """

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
        super().__init__(
            config_file=config_file,
            grid_coordinates_file=grid_coordinates_file,
            historical_suitability_raster=historical_suitability_raster,
            base_rural_pop_raster=base_rural_pop_raster,
            base_urban_pop_raster=base_urban_pop_raster,
            projected_population_file=projected_population_file,
            one_dimension_indices_file=one_dimension_indices_file,
            output_directory=output_directory,
            alpha_urban=alpha_urban,
            beta_urban=beta_urban,
            alpha_rural=alpha_rural,
            beta_rural=beta_rural,
            scenario=scenario,
            state_name=state_name,
            historic_base_year=historic_base_year,
            projection_year=projection_year,
            rural_pop_proj_n=rural_pop_proj_n,
            urban_pop_proj_n=urban_pop_proj_n,
            calibration_urban_year_one_raster=calibration_urban_year_one_raster,
            calibration_urban_year_two_raster=calibration_urban_year_two_raster,
            calibration_rural_year_one_raster=calibration_rural_year_one_raster,
            calibration_rural_year_two_raster=calibration_rural_year_two_raster,
            kernel_distance_meters=kernel_distance_meters,
            write_raster=write_raster,
            write_csv=write_csv,
            write_array1d=write_array1d,
            write_array2d=write_array2d,
            run_number=run_number,
            write_logfile=write_logfile,
            compress_csv=compress_csv,
            output_total=output_total,
            write_suitability=write_suitability,
            pass_one_alpha_upper=pass_one_alpha_upper,
            pass_one_alpha_lower=pass_one_alpha_lower,
            pass_one_beta_upper=pass_one_beta_upper,
            pass_one_beta_lower=pass_one_beta_lower,
            pass_two_alpha_upper=pass_two_alpha_upper,
            pass_two_alpha_lower=pass_two_alpha_lower,
            pass_two_beta_upper=pass_two_beta_upper,
            pass_two_beta_lower=pass_two_beta_lower,
            brute_n_alphas=brute_n_alphas,
            brute_n_betas=brute_n_betas,
            legacy_compat=legacy_compat,
            pop_min_threshold=pop_min_threshold,
            optimizer_method=optimizer_method,
        )

    def __enter__(self) -> "Model":
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> None:
        self.close_logger()

    @staticmethod
    def make_dir(pth: Optional[str]) -> None:
        """Create directory if it does not already exist."""
        if pth is not None and not os.path.exists(pth):
            os.makedirs(pth, exist_ok=True)

    def initialize(self) -> None:
        """Set up output directory, logger, and log active run parameters."""
        if self.output_directory is None:
            raise ValueError("`output_directory` must be provided.")

        self.make_dir(self.output_directory)
        self.initialize_logger()

        log = self.logger
        log.info("Start time:  %s", time.strftime(self.datetime_format))
        log.info("Input parameters:")
        log.info("\tone_dimension_indices_file = %s", self.one_dimension_indices_file)
        log.info("\tgrid_coordinates_file = %s", self.grid_coordinates_file)
        log.info("\thistorical_suitability_raster = %s", self.historical_suitability_raster)
        log.info("\tstate_name = %s", self.state_name)
        log.info("\tscenario = %s", self.scenario)
        log.info("\toutput_directory = %s", self.output_directory)
        log.info("\tkernel_distance_meters = %s", self.kernel_distance_meters)
        log.info("\tlegacy_compat = %s", self.legacy_compat)
        log.info("\tpop_min_threshold = %s", self.pop_min_threshold)

        if self.base_urban_pop_raster is not None:
            log.info("\tbase_urban_pop_raster = %s", self.base_urban_pop_raster)
        if self.base_rural_pop_raster is not None:
            log.info("\tbase_rural_pop_raster = %s", self.base_rural_pop_raster)
        if self.projection_year is not None:
            log.info("\tprojection_year = %s", self.projection_year)
        if self.alpha_urban is not None:
            log.info("\talpha_urban = %s", self.alpha_urban)
        if self.alpha_rural is not None:
            log.info("\talpha_rural = %s", self.alpha_rural)
        if self.beta_urban is not None:
            log.info("\tbeta_urban = %s", self.beta_urban)
        if self.beta_rural is not None:
            log.info("\tbeta_rural = %s", self.beta_rural)
        if self.projected_population_file is not None:
            log.info("\tprojected_population_file = %s", self.projected_population_file)
        if self.urban_pop_proj_n is not None:
            log.info("\turban_pop_proj_n = %s", self.urban_pop_proj_n)
        if self.rural_pop_proj_n is not None:
            log.info("\trural_pop_proj_n = %s", self.rural_pop_proj_n)
        if self.run_number != "":
            log.info("\trun_number = %s", self.run_number)

    def _validate_calibration_inputs(self) -> None:
        required = {
            "calibration_urban_year_one_raster": self.calibration_urban_year_one_raster,
            "calibration_urban_year_two_raster": self.calibration_urban_year_two_raster,
            "calibration_rural_year_one_raster": self.calibration_rural_year_one_raster,
            "calibration_rural_year_two_raster": self.calibration_rural_year_two_raster,
            "one_dimension_indices_file": self._one_dimension_indices_file,
        }
        missing = [k for k, v in required.items() if v is None]
        if missing:
            raise ValueError(
                f"Calibration requires the following arguments: {', '.join(missing)}"
            )

    def _validate_downscale_inputs(self) -> None:
        required = {
            "base_urban_pop_raster": self.base_urban_pop_raster,
            "base_rural_pop_raster": self.base_rural_pop_raster,
            "one_dimension_indices_file": self._one_dimension_indices_file,
            "projection_year": self.projection_year,
            "alpha_urban": self.alpha_urban,
            "beta_urban": self.beta_urban,
            "alpha_rural": self.alpha_rural,
            "beta_rural": self.beta_rural,
        }
        missing = [k for k, v in required.items() if v is None]
        if missing:
            raise ValueError(
                f"Downscaling requires the following arguments: {', '.join(missing)}"
            )
        if self.df_projected is None and (
            self.urban_pop_proj_n is None or self.rural_pop_proj_n is None
        ):
            raise ValueError(
                "Provide either `projected_population_file` or both "
                "`urban_pop_proj_n` and `rural_pop_proj_n`."
            )

    def calibrate(self) -> Tuple[float, float, float, float]:
        """Calibrate urban/rural alpha and beta parameters and return them.

        Returns
        -------
        (alpha_urban, alpha_rural, beta_urban, beta_rural)
        """
        self._validate_calibration_inputs()
        self.initialize()
        tc = time.time()
        try:
            self.logger.info("Starting calibration.")
            result = calib.calibration(self)
            self.logger.info(
                "Calibration completed in %.4f minutes.", (time.time() - tc) / 60.0
            )
            return result
        finally:
            self.close()

    def downscale(self) -> None:
        """Downscale urban and rural population projections for the target year."""
        self._validate_downscale_inputs()
        self.initialize()
        td = time.time()
        try:
            self.logger.info("Starting downscaling.")
            ProcessStep(self)
            self.logger.info(
                "Downscaling completed in %.4f minutes.", (time.time() - td) / 60.0
            )
        finally:
            self.close()

    def close(self) -> None:
        """End model run and detach/close owned log handlers."""
        self.logger.info("End time:  %s", time.strftime("%Y-%m-%d %H:%M:%S"))
        self.close_logger()
