"""Comprehensive regression tests covering P0, P1 (legacy_compat vs v2), and P2 fixes."""

from __future__ import annotations

import io
import json
import logging
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd
import rasterio
import yaml
from rasterio.transform import from_origin

from population_gravity import Model, ReadConfig
import population_gravity.data_prep as data_prep
import population_gravity.downscale_utilities as utils


def _write_synthetic_tif(path: Path, array: np.ndarray, nodata: float = -9999.0, origin=(0.0, 10000.0)):
    h, w = array.shape
    profile = {
        "driver": "GTiff",
        "height": h,
        "width": w,
        "count": 1,
        "dtype": "float32",
        "crs": "EPSG:3857",
        "transform": from_origin(origin[0], origin[1], 1000.0, 1000.0),
        "nodata": nodata,
    }
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(array.astype(np.float32), 1)
    return profile


def _make_synthetic_case(td: Path, nodata: float = -9999.0):
    """Create a self-contained 12x12 synthetic state fixture for fast unit tests."""
    h, w = 12, 12
    # Interior 6x6 within_indices (rows 3..8, cols 3..8), plus 4 extra mask cells outside
    mask = np.full((h, w), nodata, dtype=np.float32)
    mask[3:9, 3:9] = 0.8
    mask[4, 4] = 0.0  # zero-mask populated cell
    # Extra valid mask pixels outside within_indices to test leakage handling
    mask[2, 3:7] = 0.75

    within_indices = [r * w + c for r in range(3, 9) for c in range(3, 9)]
    idx_path = td / "within.txt"
    idx_path.write_text(json.dumps(within_indices), encoding="utf-8")

    urb_2000 = np.zeros((h, w), dtype=np.float32)
    urb_2000[4:7, 4:7] = 100.0
    urb_2000[5, 5] = 500.0
    urb_2000[0, 0] = nodata  # negative nodata cell to verify calibration sanitization

    rur_2000 = np.zeros((h, w), dtype=np.float32)
    rur_2000[3:9, 3:9] = 20.0
    rur_2000[0, 0] = nodata

    urb_2010 = urb_2000.copy()
    urb_2010[urb_2010 > 0] *= 1.15
    urb_2010[3:9, 3:9] += 5.0

    rur_2010 = rur_2000.copy()
    rur_2010[rur_2010 > 0] *= 0.90

    mask_path = td / "mask.tif"
    u00_path = td / "urb_2000.tif"
    r00_path = td / "rur_2000.tif"
    u10_path = td / "urb_2010.tif"
    r10_path = td / "rur_2010.tif"
    _write_synthetic_tif(mask_path, mask, nodata=nodata)
    _write_synthetic_tif(u00_path, urb_2000, nodata=nodata)
    _write_synthetic_tif(r00_path, rur_2000, nodata=nodata)
    _write_synthetic_tif(u10_path, urb_2010, nodata=nodata)
    _write_synthetic_tif(r10_path, rur_2010, nodata=nodata)

    pop_csv = td / "popproj.csv"
    u10_sum = float(urb_2010.ravel()[within_indices].sum())
    r10_sum = float(rur_2010.ravel()[within_indices].sum())
    pd.DataFrame(
        [
            {"Year": 2010, "UrbanPop": u10_sum, "RuralPop": r10_sum, "Scenario": "SSP3"},
            {"Year": 2020, "UrbanPop": u10_sum * 1.1, "RuralPop": r10_sum * 0.8, "Scenario": "SSP3"},
        ]
    ).to_csv(pop_csv, index=False)

    return {
        "mask": str(mask_path),
        "within": str(idx_path),
        "within_list": within_indices,
        "u00": str(u00_path),
        "r00": str(r00_path),
        "u10": str(u10_path),
        "r10": str(r10_path),
        "popproj": str(pop_csv),
        "nodata": nodata,
    }


class TestP0ConfigAndLoggerFixes(unittest.TestCase):
    def test_yaml_safe_load_and_config_resolution(self):
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            fx = _make_synthetic_case(td_p)
            out_dir = td_p / "out_from_yaml"
            yml = td_p / "config.yml"
            yml.write_text(
                f"historical_suitability_raster: {fx['mask']}\n"
                f"base_urban_pop_raster: {fx['u10']}\n"
                f"base_rural_pop_raster: {fx['r10']}\n"
                f"projected_population_file: {fx['popproj']}\n"
                f"one_dimension_indices_file: {fx['within']}\n"
                f"output_directory: {out_dir}\n"
                f"scenario: SSP3\n"
                f"state_name: test_state\n"
                f"historic_base_year: 2010\n"
                f"projection_year: 2020\n"
                f"alpha_urban: 1.0\n"
                f"beta_urban: 0.5\n"
                f"alpha_rural: 0.5\n"
                f"beta_rural: 0.5\n"
                f"kernel_distance_meters: 3000\n"
                f"write_logfile: false\n",
                encoding="utf-8",
            )
            m = Model(config_file=str(yml))
            self.assertEqual(m.scenario, "ssp3")
            self.assertEqual(m.state_name, "test_state")
            self.assertEqual(m.alpha_urban, 1.0)
            self.assertTrue(m.template_raster_object.closed)
            # Cached properties return identical object
            self.assertIs(m.one_dimension_indices, m.one_dimension_indices)
            self.assertIs(m.template_raster, m.template_raster)
            m.downscale()
            self.assertTrue((out_dir / "test_state_1km_ssp3_urban_2020.tif").is_file())

    def test_yaml_values_override_defaults_and_keywords_override_yaml(self):
        settings = {
            "kernel_distance_meters": 3000.0,
            "legacy_compat": False,
            "pop_min_threshold": 0.5,
            "optimizer_method": "Powell",
            "run_number": 7,
            "write_raster": False,
            "write_csv": True,
            "write_array1d": True,
            "write_array2d": True,
            "write_logfile": False,
            "write_suitability": True,
            "compress_csv": False,
            "output_total": False,
            "pass_one_alpha_upper": 1.5,
            "pass_one_alpha_lower": -1.5,
            "pass_one_beta_upper": 1.75,
            "pass_one_beta_lower": 0.25,
            "pass_two_alpha_upper": 1.25,
            "pass_two_alpha_lower": -1.25,
            "pass_two_beta_upper": 1.0,
            "pass_two_beta_lower": 0.0,
            "brute_n_alphas": 3,
            "brute_n_betas": 4,
        }
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            required = {
                "historical_suitability_raster": str(_make_synthetic_case(td_p)["mask"]),
                "scenario": "SSP3",
                "state_name": "test_state",
            }
            yml = td_p / "config.yml"
            yml.write_text(yaml.safe_dump({**required, **settings}), encoding="utf-8")
            default = Model(**required)
            from_yaml = Model(config_file=str(yml))
            for name, value in settings.items():
                with self.subTest(name):
                    self.assertEqual(getattr(from_yaml, name), value)
                    self.assertNotEqual(getattr(default, name), value)
                    # A keyword equal to the built-in default still beats the file.
                    keyword = Model(config_file=str(yml), **{name: getattr(default, name)})
                    self.assertEqual(getattr(keyword, name), getattr(default, name))

    def test_validators(self):
        with self.assertRaises(NotADirectoryError):
            ReadConfig.validate_directory("/tmp/popgrav_nonexistent_dir_xyz_999")
        with self.assertRaises(ValueError):
            ReadConfig.validate_float("not_a_float")
        with self.assertRaises(ValueError):
            ReadConfig.validate_int("not_an_int")
        with tempfile.TemporaryDirectory() as td:
            fx = _make_synthetic_case(Path(td))
            with self.assertRaises(ValueError):
                Model(
                    historical_suitability_raster=fx["mask"],
                    one_dimension_indices_file=fx["within"],
                    output_directory=td,
                    scenario=None,
                    state_name="vermont",
                )

    def test_logger_does_not_clobber_root_logger(self):
        buf = io.StringIO()
        root = logging.getLogger()
        handler = logging.StreamHandler(buf)
        root.addHandler(handler)
        orig_level = root.level
        root.setLevel(logging.INFO)
        try:
            with tempfile.TemporaryDirectory() as td:
                fx = _make_synthetic_case(Path(td))
                m = Model(
                    historical_suitability_raster=fx["mask"],
                    base_urban_pop_raster=fx["u10"],
                    base_rural_pop_raster=fx["r10"],
                    projected_population_file=fx["popproj"],
                    one_dimension_indices_file=fx["within"],
                    output_directory=td,
                    alpha_urban=1.0,
                    beta_urban=0.5,
                    alpha_rural=0.5,
                    beta_rural=0.5,
                    kernel_distance_meters=3000,
                    scenario="SSP3",
                    state_name="synthetic",
                    historic_base_year=2010,
                    projection_year=2020,
                    write_logfile=False,
                )
                m.downscale()
            # Caller handler on root logger MUST still be attached & working
            self.assertIn(handler, root.handlers)
            root.info("caller_still_alive")
            self.assertIn("caller_still_alive", buf.getvalue())
        finally:
            root.removeHandler(handler)
            handler.close()
            root.setLevel(orig_level)


class TestP0CalibrationAndDataPrepFixes(unittest.TestCase):
    def test_model_calibrate_readme_example_workflow(self):
        with tempfile.TemporaryDirectory() as td:
            fx = _make_synthetic_case(Path(td))
            out_dir = Path(td) / "cal_out"
            m = Model(
                historical_suitability_raster=fx["mask"],
                one_dimension_indices_file=fx["within"],
                output_directory=str(out_dir),
                kernel_distance_meters=3000.0,
                state_name="synthetic",
                scenario="SSP2",
                calibration_urban_year_one_raster=fx["u00"],
                calibration_urban_year_two_raster=fx["u10"],
                calibration_rural_year_one_raster=fx["r00"],
                calibration_rural_year_two_raster=fx["r10"],
                brute_n_alphas=3,
                brute_n_betas=3,
                write_logfile=False,
            )
            au, ar, bu, br = m.calibrate()
            for val in (au, ar, bu, br):
                self.assertTrue(np.isfinite(val))
            # Spelling fixed: calibration_parameters.csv (not cablibration)
            cal_csv = out_dir / "synthetic_ssp2_calibration_parameters.csv"
            self.assertTrue(cal_csv.is_file())

    def test_data_prep_neighbors_and_mosaic(self):
        # Isolated states must not crash
        self.assertEqual(data_prep.get_state_neighbors("hawaii"), ["hawaii"])
        self.assertEqual(data_prep.get_state_neighbors("alaska"), ["alaska"])
        dc_150 = data_prep.get_state_neighbors("district_of_columbia", 150000.0)
        self.assertEqual(dc_150[0], "district_of_columbia")
        self.assertIn("delaware", dc_150)

        # End-to-end mosaic_neighbors on isolated state (Hawaii) in temp dir
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            arr_u = np.full((6, 6), 10.0, dtype=np.float32)
            arr_r = np.full((6, 6), 5.0, dtype=np.float32)
            prof = _write_synthetic_tif(td_p / "hawaii_1km_ssp3_urban_2020.tif", arr_u)
            _write_synthetic_tif(td_p / "hawaii_1km_ssp3_rural_2020.tif", arr_r)
            with rasterio.open(td_p / "hawaii_1km_ssp3_urban_2020.tif") as src:
                bbox = utils.create_bbox(src)
                meta = src.meta.copy()
            u_ds, r_ds = data_prep.mosaic_neighbors(
                yr=2020,
                metadata=meta,
                bbox=bbox,
                state_name="hawaii",
                scenario="ssp3",
                output_directory=str(td_p),
            )
            try:
                self.assertFalse(u_ds.closed)
                np.testing.assert_array_equal(u_ds.read(1), arr_u)
                np.testing.assert_array_equal(r_ds.read(1), arr_r)
            finally:
                u_ds.close()
                r_ds.close()

    def test_mosaic_with_float32_lowest_nodata(self):
        """The archive's nodata value must not turn mosaics into zeros."""
        nodata = float(np.finfo(np.float32).min)
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            # Each state covers half of the grid; the target's half must win where it has data.
            half = {"delaware": np.s_[:, :5], "maryland": np.s_[:, 3:]}
            for state in data_prep.get_state_neighbors("delaware"):
                for setting in ("urban", "rural"):
                    arr = np.full((6, 8), nodata, dtype=np.float32)
                    if state in half:
                        arr[half[state]] = 10.0 if state == "delaware" else 20.0
                    _write_synthetic_tif(td_p / f"{state}_1km_ssp3_{setting}_2020.tif", arr, nodata)
            target = td_p / "delaware_1km_ssp3_urban_2020.tif"
            expected = np.full((6, 8), 20.0)
            expected[:, :5] = 10.0
            with rasterio.open(target) as src:
                meta, bbox = src.meta.copy(), utils.create_bbox(src)
            for ds in data_prep.mosaic_neighbors(2020, meta, bbox, "delaware", "ssp3", str(td_p)):
                with ds:
                    np.testing.assert_array_equal(ds.read(1), expected)
            paths = [str(target), str(td_p / "maryland_1km_ssp3_urban_2020.tif")]
            with utils.mosaic(paths, str(td_p / "mosaic.tif"), meta) as ds:
                np.testing.assert_array_equal(ds.read(1), expected)


class TestP1AndP2NumericsAndUtilities(unittest.TestCase):
    def test_no_1d_wraparound_in_suitability_estimator_and_2d_engine(self):
        grid = np.zeros((10, 10), dtype=np.float64)
        grid[9, 9] = 1000.0  # far bottom-right
        grid[0, 9] = 500.0   # far right edge of row 0
        flat = grid.ravel()

        # 1D negative index must not wrap to index 99
        val_neg = utils.suitability_estimator(
            (0, np.array([-1, -10]), flat, 1.0, np.array([1.0, 1.0]))
        )
        self.assertEqual(val_neg, 0.0)

        # 2D bounds args prevent horizontal row wrap
        val_horiz = utils.suitability_estimator(
            (10, np.array([-1, -10]), flat, 1.0, np.array([1.0, 1.0]), 10, 10, np.array([0, -1]), np.array([-1, 0]))
        )
        self.assertEqual(val_horiz, 0.0)

        # 2D FFT engine is strictly 2D-bounded at corners
        dist_km, valid_mask, ry, rx = utils.build_regular_grid_kernel((1000.0, 1000.0), 1500.0)
        s2d = utils.compute_suitability_2d(grid, 1.0, 0.0, dist_km, valid_mask, ry, rx)
        self.assertEqual(s2d[0, 0], 0.0)
        self.assertEqual(s2d[1, 0], 0.0)

    def test_legacy_compat_vs_v2_mask_leakage_alpha_zero_and_neg_alpha_floor(self):
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            fx = _make_synthetic_case(td_p)

            # Compare mask leakage outside within_indices
            for compat, expect_leaked in [(True, 4), (False, 0)]:
                out_dir = td_p / f"out_compat_{compat}"
                m = Model(
                    historical_suitability_raster=fx["mask"],
                    base_urban_pop_raster=fx["u10"],
                    base_rural_pop_raster=fx["r10"],
                    projected_population_file=fx["popproj"],
                    one_dimension_indices_file=fx["within"],
                    output_directory=str(out_dir),
                    alpha_urban=0.0,
                    beta_urban=0.5,
                    alpha_rural=-2.0,
                    beta_rural=0.5,
                    kernel_distance_meters=3000.0,
                    scenario="SSP3",
                    state_name="syn",
                    historic_base_year=2010,
                    projection_year=2020,
                    write_logfile=False,
                    legacy_compat=compat,
                )
                m.downscale()
                with rasterio.open(out_dir / "syn_1km_ssp3_urban_2020.tif") as src:
                    arr = src.read(1).ravel()
                    nd = src.nodata
                out_mask = np.ones(arr.size, dtype=bool)
                out_mask[fx["within_list"]] = False
                n_leaked = int((arr[out_mask] != nd).sum())
                self.assertEqual(n_leaked, expect_leaked)

        # Negative alpha microscopic dust blowup prevention in v2 mode
        grid = np.zeros((9, 9), dtype=np.float64)
        grid[4, 4] = 100.0
        grid[4, 5] = 1e-12  # sub-human dust
        dist_km, valid_mask, ry, rx = utils.build_regular_grid_kernel((1000.0, 1000.0), 2000.0)
        s_legacy = utils.compute_suitability_2d(
            grid, -2.0, 0.5, dist_km, valid_mask, ry, rx, legacy_compat=True
        )
        s_v2 = utils.compute_suitability_2d(
            grid, -2.0, 0.5, dist_km, valid_mask, ry, rx, legacy_compat=False, pop_min_threshold=1e-2
        )
        self.assertGreater(s_legacy[4, 4], 1e20)  # legacy blows up
        self.assertEqual(s_v2[4, 4], 0.0)        # v2 ignores 1e-12 dust

        # alpha == 0.0 empty cell weighting
        s0_legacy = utils.compute_suitability_2d(
            grid, 0.0, 0.5, dist_km, valid_mask, ry, rx, legacy_compat=True
        )
        s0_v2 = utils.compute_suitability_2d(
            grid, 0.0, 0.5, dist_km, valid_mask, ry, rx, legacy_compat=False
        )
        self.assertGreater(s0_legacy[0, 0], 0.0)   # empty corner gets weight in legacy
        self.assertEqual(s0_v2[0, 0], 0.0)       # empty corner gets 0 in v2

    def test_allocation_edge_cases_no_nan_or_infinite_loop(self):
        # 1. Zero change returns exact input
        p1 = np.array([10.0, 20.0, 0.0])
        est, _ = utils.allocate_population(p1, np.array([1.0, 1.0, 1.0]), np.ones(3), pop_t2=30.0)
        np.testing.assert_array_equal(est, p1)

        # 2. Total depopulation (pop_t2 == 0) returns zeros
        est, _ = utils.allocate_population(p1, np.array([1.0, 0.0, 0.0]), np.ones(3), pop_t2=0.0)
        np.testing.assert_array_equal(est, np.zeros(3))

        # 3. Remaining positive cells have zero suitability during decline -> no NaN, mass conserved!
        p1_edge = np.array([10.0, 50.0, 50.0])
        suit_edge = np.array([1.0, 0.0, 0.0])
        est, _ = utils.allocate_population(p1_edge, suit_edge, np.ones(3), pop_t2=50.0)
        self.assertFalse(np.isnan(est).any())
        self.assertTrue(np.all(est >= 0.0))
        self.assertAlmostEqual(float(est.sum()), 50.0, places=6)

        # 4. Zero total suitability with nonzero change raises clear ValueError (not silent NaN)
        with self.assertRaises(ValueError):
            utils.allocate_population(p1, np.zeros(3), np.zeros(3), pop_t2=100.0)

    def test_raster_to_csv_with_coords_and_within_indices(self):
        with tempfile.TemporaryDirectory() as td:
            coords = np.column_stack([np.arange(100, dtype=float), np.arange(100, dtype=float), np.arange(100)])
            vals = np.array([1.5, 2.5, 3.5])
            widx = [10, 20, 30]
            out_csv = Path(td) / "with_coords.csv"
            utils.raster_to_csv(vals, coords, str(out_csv), compress=False, export_value_only=False, within_indices=widx)
            df = pd.read_csv(out_csv)
            self.assertEqual(list(df.columns), ["x_coord", "y_coord", "value"])
            self.assertEqual(len(df), 3)
            np.testing.assert_array_equal(df["x_coord"].values, [10.0, 20.0, 30.0])

    def test_join_coords_to_value_accepts_both_valid_and_legacy_kwarg(self):
        with tempfile.TemporaryDirectory() as td:
            c_csv = Path(td) / "coords.csv"
            v_csv = Path(td) / "vals.csv"
            pd.DataFrame({"x_coord": [1, 2], "y_coord": [3, 4]}).to_csv(c_csv, index=False)
            pd.DataFrame({"value": [10, 20]}).to_csv(v_csv, index=False)
            df1 = utils.join_coords_to_value(valid_coordinates_csv=str(c_csv), valid_raster_values_csv=str(v_csv))
            df2 = utils.join_coords_to_value(vaild_coordinates_csv=str(c_csv), valid_raster_values_csv=str(v_csv))
            pd.testing.assert_frame_equal(df1, df2)


if __name__ == "__main__":
    unittest.main()
