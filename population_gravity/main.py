"""Model interface: configure, calibrate and downscale.

Author: Chris R. Vernon. License: BSD 2-Clause, see LICENSE and DISCLAIMER.
"""

from __future__ import annotations

import os
import time
from types import TracebackType
from typing import Any, Optional, Tuple, Type, Union

import population_gravity.downscale_calibrate as calib
from population_gravity.logger import Logger
from population_gravity.process_step import ProcessStep


class Model(Logger):
    """Configure and run gravity-model calibration or downscaling for one state.

    One ``Model`` instance describes one state, one scenario and (for downscaling) one
    time step. Call ``downscale()`` to allocate a projected state population to the grid,
    or ``calibrate()`` to estimate the gravity parameters from two historical grids.

    The default ``legacy_compat=True`` reproduces the published Zoraghein and O'Neill
    (2020) outputs. ``legacy_compat=False`` selects v2 mode, which writes ``nodata``
    outside the target state, ignores populations too small to be meaningful when
    ``alpha`` is negative, and gives empty cells no weight when ``alpha`` is zero.

    Parameters
    ----------
    config_file
        Path to a YAML file holding any of the arguments below. Keyword arguments take
        precedence over the file, and the file over the defaults described here.
    grid_coordinates_file
        Path to a CSV with ``XCoord``, ``YCoord`` and ``FID`` columns, one row per raster
        cell. Optional: coordinates are otherwise derived from the suitability raster.
    historical_suitability_raster
        Path to the suitability raster (0.0 to 1.0). Always required. It is also the
        template that sets the shape, transform, CRS, data type and nodata value of every
        output.
    base_rural_pop_raster
        Path to the rural population raster for the starting year (people per cell).
        Required by ``downscale()``.
    base_urban_pop_raster
        Path to the urban population raster for the starting year (people per cell).
        Required by ``downscale()``.
    projected_population_file
        Path to a CSV with ``Year``, ``UrbanPop``, ``RuralPop`` and ``Scenario`` columns.
        Required by ``downscale()`` unless both ``urban_pop_proj_n`` and
        ``rural_pop_proj_n`` are given.
    one_dimension_indices_file
        Path to a text file holding a JSON list of the flattened (row-major) indices of
        the cells inside the target state. Required by both run types.
    output_directory
        Directory for outputs and the log file. Created if it does not exist.
    alpha_urban
        Urban returns-to-scale exponent applied to surrounding population. Accepted range
        -10 to 10; calibrated and published values fall within -2 to 2.
    beta_urban
        Urban distance-decay rate per kilometre. Same accepted range as ``alpha_urban``.
    alpha_rural
        Rural returns-to-scale exponent. Same accepted range as ``alpha_urban``.
    beta_rural
        Rural distance-decay rate per kilometre. Same accepted range as ``alpha_urban``.
    scenario
        Scenario name, matched without regard to case against the ``Scenario`` column and
        lowercased in output file names. Always required.
    state_name
        Target state name, lowercased in output file names. Always required.
    historic_base_year
        Year of the base population rasters. Recorded only; it does not affect results.
    projection_year
        Year to downscale to. Selects the row of ``projected_population_file`` and appears
        in output file names. Required by ``downscale()``.
    rural_pop_proj_n
        Projected state rural population. Overrides ``projected_population_file`` when
        given together with ``urban_pop_proj_n``.
    urban_pop_proj_n
        Projected state urban population. Overrides ``projected_population_file`` when
        given together with ``rural_pop_proj_n``.
    calibration_urban_year_one_raster
        Path to the observed urban population raster for the first calibration year.
        Required by ``calibrate()``, as are the next three rasters.
    calibration_urban_year_two_raster
        Path to the observed urban population raster for the second calibration year.
    calibration_rural_year_one_raster
        Path to the observed rural population raster for the first calibration year.
    calibration_rural_year_two_raster
        Path to the observed rural population raster for the second calibration year.
    kernel_distance_meters
        Radius of the neighborhood that contributes to a cell's suitability, in metres.
        Defaults to 100,000.
    write_raster
        Write each output as a GeoTIFF. Defaults to ``True``.
    write_csv
        Write each output as a CSV with one ``value`` column, one row per state cell.
        Defaults to ``False``.
    write_array1d
        Write each output as a 1D NumPy array holding only the state's cells.
        Defaults to ``False``.
    write_array2d
        Write each output as a 2D NumPy array with the shape of the template raster.
        Defaults to ``False``.
    run_number
        Identifier appended to output file names. An ``int`` is preceded by an underscore;
        a string is appended as is. Nothing is appended by default.
    write_logfile
        Write a log file to ``output_directory`` as well as logging to stdout.
        Defaults to ``True``.
    compress_csv
        Gzip CSV outputs, adding ``.gz`` to their names. Defaults to ``True``.
    output_total
        Also write the total (urban plus rural) population. Defaults to ``True``.
    write_suitability
        Write the effective urban and rural suitability used for allocation as 1D arrays.
        Defaults to ``False``.
    pass_one_alpha_upper
        Upper ``alpha`` bound of the calibration grid search (pass one). Defaults to 1.
    pass_one_alpha_lower
        Lower ``alpha`` bound of the calibration grid search. Defaults to -1.
    pass_one_beta_upper
        Upper ``beta`` bound of the calibration grid search. Defaults to 1.
    pass_one_beta_lower
        Lower ``beta`` bound of the calibration grid search. Defaults to 0.
    pass_two_alpha_upper
        Upper ``alpha`` bound of the calibration optimizer (pass two). Defaults to 2.
    pass_two_alpha_lower
        Lower ``alpha`` bound of the calibration optimizer. Defaults to -2.
    pass_two_beta_upper
        Upper ``beta`` bound of the calibration optimizer. Defaults to 2.
    pass_two_beta_lower
        Lower ``beta`` bound of the calibration optimizer. Defaults to -0.5.
    brute_n_alphas
        Number of evenly spaced ``alpha`` values in the grid search. Defaults to 10.
    brute_n_betas
        Number of evenly spaced ``beta`` values in the grid search. Defaults to 5.
    legacy_compat
        Reproduce the published 2020 behavior (``True``, the default) or use v2 mode
        (``False``).
    pop_min_threshold
        In v2 mode, cells holding fewer people than this are ignored when ``alpha`` is
        negative and are set to zero after a decline step. Defaults to 0.01 in v2 mode.
        Has no effect when ``legacy_compat=True``.
    optimizer_method
        ``scipy.optimize.minimize`` method for calibration pass two, such as ``"SLSQP"``,
        ``"Powell"`` or ``"Nelder-Mead"``. It must support bounds. Defaults to
        ``"SLSQP"``.

    Raises
    ------
    ValueError
        If ``historical_suitability_raster``, ``scenario`` or ``state_name`` is missing, or
        a value cannot be converted or is out of range.
    FileNotFoundError
        If an input path does not exist.
    NotADirectoryError
        If ``output_directory`` is an existing file.

    Examples
    --------
    >>> from population_gravity import Model
    >>> with Model(
    ...     historical_suitability_raster="vermont_mask_short_term.tif",
    ...     base_urban_pop_raster="vermont_urban_2010_1km.tif",
    ...     base_rural_pop_raster="vermont_rural_2010_1km.tif",
    ...     projected_population_file="vermont_SSP2_popproj.csv",
    ...     one_dimension_indices_file="vermont_within_indices.txt",
    ...     output_directory="outputs",
    ...     alpha_urban=2.0, beta_urban=1.78, alpha_rural=0.08, beta_rural=1.42,
    ...     scenario="SSP2", state_name="vermont", projection_year=2020,
    ... ) as model:
    ...     model.downscale()  # doctest: +SKIP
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
        kernel_distance_meters: Optional[float] = None,
        write_raster: Optional[bool] = None,
        write_csv: Optional[bool] = None,
        write_array1d: Optional[bool] = None,
        write_array2d: Optional[bool] = None,
        run_number: Optional[Union[int, str]] = None,
        write_logfile: Optional[bool] = None,
        compress_csv: Optional[bool] = None,
        output_total: Optional[bool] = None,
        write_suitability: Optional[bool] = None,
        pass_one_alpha_upper: Optional[float] = None,
        pass_one_alpha_lower: Optional[float] = None,
        pass_one_beta_upper: Optional[float] = None,
        pass_one_beta_lower: Optional[float] = None,
        pass_two_alpha_upper: Optional[float] = None,
        pass_two_alpha_lower: Optional[float] = None,
        pass_two_beta_upper: Optional[float] = None,
        pass_two_beta_lower: Optional[float] = None,
        brute_n_alphas: Optional[int] = None,
        brute_n_betas: Optional[int] = None,
        legacy_compat: Optional[bool] = None,
        pop_min_threshold: Optional[float] = None,
        optimizer_method: Optional[str] = None,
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

    def __exit__(
        self,
        exc_type: Optional[Type[BaseException]],
        exc_val: Optional[BaseException],
        exc_tb: Optional[TracebackType],
    ) -> None:
        self.close_logger()

    @staticmethod
    def make_dir(pth: Optional[str]) -> None:
        """Create a directory, including parents, if it does not already exist.

        Parameters
        ----------
        pth
            Directory to create. ``None`` is ignored.
        """
        if pth is not None and not os.path.exists(pth):
            os.makedirs(pth, exist_ok=True)

    def initialize(self) -> None:
        """Create the output directory, start logging and record the run parameters.

        Called by ``calibrate()`` and ``downscale()``; there is no need to call it directly.

        Raises
        ------
        ValueError
            If ``output_directory`` was not provided.
        """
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
        """Estimate urban and rural ``alpha`` and ``beta`` from two historical grids.

        Writes ``<state>_<scenario>_calibration_parameters.csv`` to ``output_directory``.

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

        Raises
        ------
        ValueError
            If a calibration raster, the state indices or the output directory is missing.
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
        """Allocate the projected urban and rural population for ``projection_year`` to the grid.

        Results are written to ``output_directory`` in the formats selected by the
        ``write_*`` arguments. Nothing is returned.

        Raises
        ------
        ValueError
            If a required argument is missing, or total suitability is zero while the
            population still has to change.
        KeyError
            If the projection file has no row for the requested year and scenario.
        """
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
        """Log the end time and close the log handlers owned by this instance."""
        self.logger.info("End time:  %s", time.strftime("%Y-%m-%d %H:%M:%S"))
        self.close_logger()
