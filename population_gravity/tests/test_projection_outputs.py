"""test_projection_outputs.py

Tests to ensure high-level functionality and outputs remain consistent.

@author Chris R. Vernon (chris.vernon@pnnl.gov)
@license BSD 2-Clause
"""

from importlib import resources
import os
import tempfile
import unittest

import numpy as np

from population_gravity import Model
import population_gravity.downscale_utilities as utils


def _test_resource(rel_path: str) -> str:
    return str(resources.files("population_gravity").joinpath(rel_path))


class TestProjectedOutputs(unittest.TestCase):
    """Test configuration integrity and exact output format equivalence."""

    STATE_NAME = "vermont"
    SCENARIO = "ssp2"

    COMP_RURAL_2020 = utils.raster_to_array(
        _test_resource(f"tests/data/comp_data/{STATE_NAME}_1km_{SCENARIO}_rural_2020.tif")
    )
    COMP_URBAN_2020 = utils.raster_to_array(
        _test_resource(f"tests/data/comp_data/{STATE_NAME}_1km_{SCENARIO}_urban_2020.tif")
    )
    COMP_TOTAL_2020 = utils.raster_to_array(
        _test_resource(f"tests/data/comp_data/{STATE_NAME}_1km_{SCENARIO}_total_2020.tif")
    )

    GRID_COORD_FILE = _test_resource(f"tests/data/inputs/{STATE_NAME}_coordinates.csv")
    HIST_RURAL_RASTER = _test_resource(f"tests/data/inputs/{STATE_NAME}_rural_2010_1km.tif")
    HIST_URBAN_RASTER = _test_resource(f"tests/data/inputs/{STATE_NAME}_urban_2010_1km.tif")
    PROJ_POP_FILE = _test_resource(f"tests/data/inputs/{STATE_NAME}_SSP2_popproj.csv")
    ONE_D_IND_FILE = _test_resource(f"tests/data/inputs/{STATE_NAME}_within_indices.txt")
    HIST_SUITABILITY = _test_resource(f"tests/data/inputs/{STATE_NAME}_mask_short_term.tif")

    @classmethod
    def setUpClass(cls):
        cls._temp_dir = tempfile.TemporaryDirectory()
        cls.OUTPUT_DIRECTORY = cls._temp_dir.name
        st, sc, out = cls.STATE_NAME, cls.SCENARIO, cls.OUTPUT_DIRECTORY

        cls.RUN_RURAL_2020 = os.path.join(out, f"{st}_1km_{sc}_rural_2020.tif")
        cls.RUN_URBAN_2020 = os.path.join(out, f"{st}_1km_{sc}_urban_2020.tif")
        cls.RUN_TOTAL_2020 = os.path.join(out, f"{st}_1km_{sc}_total_2020.tif")

        cls.RUN_RURAL_2020_2NPY = os.path.join(out, f"{st}_1km_{sc}_rural_2020_2d.npy")
        cls.RUN_URBAN_2020_2NPY = os.path.join(out, f"{st}_1km_{sc}_urban_2020_2d.npy")
        cls.RUN_TOTAL_2020_2NPY = os.path.join(out, f"{st}_1km_{sc}_total_2020_2d.npy")

        cls.RUN_RURAL_2020_1NPY = os.path.join(out, f"{st}_1km_{sc}_rural_2020_1d.npy")
        cls.RUN_URBAN_2020_1NPY = os.path.join(out, f"{st}_1km_{sc}_urban_2020_1d.npy")
        cls.RUN_TOTAL_2020_1NPY = os.path.join(out, f"{st}_1km_{sc}_total_2020_1d.npy")

        cls.RUN_RURAL_2020_CSV = os.path.join(out, f"{st}_1km_{sc}_rural_2020.csv.gz")
        cls.RUN_URBAN_2020_CSV = os.path.join(out, f"{st}_1km_{sc}_urban_2020.csv.gz")
        cls.RUN_TOTAL_2020_CSV = os.path.join(out, f"{st}_1km_{sc}_total_2020.csv.gz")

    @classmethod
    def tearDownClass(cls):
        cls._temp_dir.cleanup()

    def test_raster_outputs(self):
        """Test for raster outputs."""
        run = Model(
            grid_coordinates_file=self.GRID_COORD_FILE,
            base_rural_pop_raster=self.HIST_RURAL_RASTER,
            base_urban_pop_raster=self.HIST_URBAN_RASTER,
            historical_suitability_raster=self.HIST_SUITABILITY,
            projected_population_file=self.PROJ_POP_FILE,
            one_dimension_indices_file=self.ONE_D_IND_FILE,
            output_directory=self.OUTPUT_DIRECTORY,
            alpha_urban=1.99999999995073,
            alpha_rural=0.0750326293181678,
            beta_urban=1.77529986067379,
            beta_rural=1.42410799449511,
            kernel_distance_meters=100000,
            scenario=self.SCENARIO,
            state_name=self.STATE_NAME,
            historic_base_year=2010,
            projection_year=2020,
            write_raster=True,
            write_array1d=False,
            write_array2d=False,
            write_csv=False,
            write_logfile=False,
            write_suitability=False,
        )
        run.downscale()
        self.equality(file_type="tif")

    def test_array1d_outputs(self):
        """Test for 1D array outputs."""
        run = Model(
            grid_coordinates_file=self.GRID_COORD_FILE,
            base_rural_pop_raster=self.HIST_RURAL_RASTER,
            base_urban_pop_raster=self.HIST_URBAN_RASTER,
            historical_suitability_raster=self.HIST_SUITABILITY,
            projected_population_file=self.PROJ_POP_FILE,
            one_dimension_indices_file=self.ONE_D_IND_FILE,
            output_directory=self.OUTPUT_DIRECTORY,
            alpha_urban=1.9999999999507383,
            alpha_rural=0.07503262931816788,
            beta_urban=1.7752998606737922,
            beta_rural=1.4241079944951196,
            kernel_distance_meters=100000,
            scenario=self.SCENARIO,
            state_name=self.STATE_NAME,
            historic_base_year=2010,
            projection_year=2020,
            write_raster=False,
            write_array1d=True,
            write_array2d=False,
            write_csv=False,
            write_suitability=False,
            write_logfile=False,
        )
        run.downscale()
        self.equality(file_type="1d.npy", run_object=run)

    def test_array2d_outputs(self):
        """Test for 2D array outputs."""
        run = Model(
            grid_coordinates_file=self.GRID_COORD_FILE,
            base_rural_pop_raster=self.HIST_RURAL_RASTER,
            base_urban_pop_raster=self.HIST_URBAN_RASTER,
            historical_suitability_raster=self.HIST_SUITABILITY,
            projected_population_file=self.PROJ_POP_FILE,
            one_dimension_indices_file=self.ONE_D_IND_FILE,
            output_directory=self.OUTPUT_DIRECTORY,
            alpha_urban=1.99999999995073,
            alpha_rural=0.0750326293181678,
            beta_urban=1.77529986067379,
            beta_rural=1.42410799449511,
            kernel_distance_meters=100000,
            scenario=self.SCENARIO,
            state_name=self.STATE_NAME,
            historic_base_year=2010,
            projection_year=2020,
            write_raster=False,
            write_array1d=False,
            write_array2d=True,
            write_csv=False,
            write_logfile=False,
        )
        run.downscale()
        self.equality(file_type="2d.npy")

    def test_csv_outputs(self):
        """Test for CSV outputs."""
        run = Model(
            grid_coordinates_file=self.GRID_COORD_FILE,
            base_rural_pop_raster=self.HIST_RURAL_RASTER,
            base_urban_pop_raster=self.HIST_URBAN_RASTER,
            historical_suitability_raster=self.HIST_SUITABILITY,
            projected_population_file=self.PROJ_POP_FILE,
            one_dimension_indices_file=self.ONE_D_IND_FILE,
            output_directory=self.OUTPUT_DIRECTORY,
            alpha_urban=1.99999999995073,
            alpha_rural=0.0750326293181678,
            beta_urban=1.77529986067379,
            beta_rural=1.42410799449511,
            kernel_distance_meters=100000,
            scenario=self.SCENARIO,
            state_name=self.STATE_NAME,
            historic_base_year=2010,
            projection_year=2020,
            write_raster=False,
            write_array1d=False,
            write_array2d=False,
            write_csv=True,
            write_logfile=False,
        )
        run.downscale()
        self.equality(file_type="csv.gz", run_object=run)

    def equality(self, file_type, run_object=None):
        """Generate equality tests."""
        if file_type == "tif":
            run_urban_2020 = utils.raster_to_array(self.RUN_URBAN_2020)
            run_rural_2020 = utils.raster_to_array(self.RUN_RURAL_2020)
            run_total_2020 = utils.raster_to_array(self.RUN_TOTAL_2020)

        elif file_type == "1d.npy":
            with utils.array_to_raster_memory(
                run_object.template_raster,
                np.load(self.RUN_URBAN_2020_1NPY),
                run_object.one_dimension_indices,
            ) as ds_u, utils.array_to_raster_memory(
                run_object.template_raster,
                np.load(self.RUN_RURAL_2020_1NPY),
                run_object.one_dimension_indices,
            ) as ds_r, utils.array_to_raster_memory(
                run_object.template_raster,
                np.load(self.RUN_TOTAL_2020_1NPY),
                run_object.one_dimension_indices,
            ) as ds_t:
                run_urban_2020 = ds_u.read(1)
                run_rural_2020 = ds_r.read(1)
                run_total_2020 = ds_t.read(1)

        elif file_type == "2d.npy":
            run_urban_2020 = np.load(self.RUN_URBAN_2020_2NPY)
            run_rural_2020 = np.load(self.RUN_RURAL_2020_2NPY)
            run_total_2020 = np.load(self.RUN_TOTAL_2020_2NPY)

        else:
            arr_urban_2020 = utils.gzip_csv_to_array(self.RUN_URBAN_2020_CSV, header_rows_to_skip=1)
            arr_rural_2020 = utils.gzip_csv_to_array(self.RUN_RURAL_2020_CSV, header_rows_to_skip=1)
            arr_total_2020 = utils.gzip_csv_to_array(self.RUN_TOTAL_2020_CSV, header_rows_to_skip=1)

            with utils.array_to_raster_memory(
                run_object.template_raster, arr_urban_2020, run_object.one_dimension_indices
            ) as ds_u, utils.array_to_raster_memory(
                run_object.template_raster, arr_rural_2020, run_object.one_dimension_indices
            ) as ds_r, utils.array_to_raster_memory(
                run_object.template_raster, arr_total_2020, run_object.one_dimension_indices
            ) as ds_t:
                run_urban_2020 = ds_u.read(1)
                run_rural_2020 = ds_r.read(1)
                run_total_2020 = ds_t.read(1)

        # Float32 rasters have ~1.19e-7 machine epsilon (~4.88e-4 ULP at pop=5,317);
        # rtol=1e-6 with atol=1e-4 checks 6 significant digits across NumPy 1.x/2.x & CPUs.
        np.testing.assert_allclose(run_urban_2020, self.COMP_URBAN_2020, rtol=1e-6, atol=1e-4)
        np.testing.assert_allclose(run_rural_2020, self.COMP_RURAL_2020, rtol=1e-6, atol=1e-4)
        np.testing.assert_allclose(run_total_2020, self.COMP_TOTAL_2020, rtol=1e-6, atol=1e-4)


if __name__ == "__main__":
    unittest.main()
