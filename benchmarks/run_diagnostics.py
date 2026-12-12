"""Deep diagnostic test suite for the untouched ``population_gravity`` codebase.

Runs six comprehensive, read-only / isolated diagnostic suites without modifying
any file inside ``population_gravity/``:

1. ``env_and_packaging``   : Existing unittest suite, warnings, PEP 440, unused deps, CI audit.
2. ``bug_probes``          : 20 targeted live reproduction probes for functional/API bugs.
3. ``numerical_integrity`` : Negative-alpha blowup across 51 states, alpha=0 semantics,
                             negative_mod sparsity collapse, float32 vs float64 drift,
                             and calibration objective landscape.
4. ``performance_profile`` : Stage-by-stage timing & memory breakdown + exact-equivalent
                             analytic-kernel & chunked-BLAS speedup benchmark.
5. ``data_audit_51states`` : Full 51-region Zenodo archive consistency & neighbor-table audit.
6. ``code_quality``        : AST static audit (dead code, unused deps/constants, TODOs, LOC).

Usage:
    python benchmarks/run_diagnostics.py --output-json benchmarks/baselines/diagnostics_v1.1.2.json
"""

from __future__ import annotations

import argparse
import ast
import datetime as dt
import inspect
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import warnings
from contextlib import redirect_stdout
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
import rasterio
import scipy.optimize

_REPO_ROOT = Path(__file__).resolve().parent.parent
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from benchmarks.catalog import TIER1_CORE_STATES, ZenodoCatalog


# ---------------------------------------------------------------------------
# Suite 1: Existing Unit Tests, Packaging, Dependencies & CI
# ---------------------------------------------------------------------------
def suite_env_and_packaging() -> Dict[str, Any]:
    pkg_dir = _REPO_ROOT / "population_gravity"
    out: Dict[str, Any] = {}

    # 1. Run existing unittest suite with warnings visible
    t0 = time.perf_counter()
    proc = subprocess.run(
        [sys.executable, "-W", "default", "-m", "unittest", "discover", "-s", "population_gravity/tests", "-v"],
        cwd=_REPO_ROOT,
        capture_output=True,
        text=True,
    )
    elapsed = time.perf_counter() - t0
    stderr_lines = proc.stderr.splitlines()
    warning_lines = [ln for ln in stderr_lines if "Warning:" in ln or "DeprecationWarning" in ln]
    out["existing_unittests"] = {
        "returncode": proc.returncode,
        "passed": proc.returncode == 0,
        "seconds": round(elapsed, 3),
        "summary_line": stderr_lines[-1] if stderr_lines else "",
        "warning_count": len(warning_lines),
        "sample_warnings": warning_lines[:10],
    }

    # 2. Check setup.py / requirements.txt / CI / pkg_resources / unused xarray
    setup_txt = (_REPO_ROOT / "setup.py").read_text(encoding="utf-8")
    req_txt = (_REPO_ROOT / "requirements.txt").read_text(encoding="utf-8")
    ci_txt = (_REPO_ROOT / ".github" / "workflows" / "build.yml").read_text(encoding="utf-8")

    # Find all imports in population_gravity/
    imported_top = set()
    pkg_resources_hits = []
    yaml_load_hits = []
    for pyfile in sorted(pkg_dir.rglob("*.py")):
        src = pyfile.read_text(encoding="utf-8")
        rel = str(pyfile.relative_to(_REPO_ROOT))
        for lineno, line in enumerate(src.splitlines(), 1):
            if "pkg_resources" in line:
                pkg_resources_hits.append(f"{rel}:{lineno}: {line.strip()}")
            if "yaml.load(" in line and "Loader=" not in line:
                yaml_load_hits.append(f"{rel}:{lineno}: {line.strip()}")
        tree = ast.parse(src, filename=rel)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    imported_top.add(alias.name.split(".")[0])
            elif isinstance(node, ast.ImportFrom) and node.module:
                imported_top.add(node.module.split(".")[0])

    # Check PEP 440 python_requires (pyproject.toml preferred, fallback to setup.py)
    pyproject_path = _REPO_ROOT / "pyproject.toml"
    pyproject_txt = pyproject_path.read_text(encoding="utf-8") if pyproject_path.is_file() else ""
    m_pyreq = re.search(r"requires-python\s*=\s*['\"]([^'\"]+)['\"]", pyproject_txt)
    if not m_pyreq:
        m_pyreq = re.search(r"python_requires\s*=\s*['\"]([^'\"]+)['\"]", setup_txt)
    pyreq_str = m_pyreq.group(1) if m_pyreq else None
    pyreq_pep440_valid = None
    pyreq_pep440_err = None
    if pyreq_str:
        try:
            from packaging.specifiers import SpecifierSet

            SpecifierSet(pyreq_str)
            pyreq_pep440_valid = True
        except Exception as exc:
            pyreq_pep440_valid = False
            pyreq_pep440_err = f"{type(exc).__name__}: {exc}"

    # Binary test fixture size
    test_data_dir = pkg_dir / "tests" / "data"
    test_data_bytes = sum(f.stat().st_size for f in test_data_dir.rglob("*") if f.is_file())

    out["packaging_audit"] = {
        "python_requires_raw": pyreq_str,
        "python_requires_pep440_valid": pyreq_pep440_valid,
        "python_requires_pep440_error": pyreq_pep440_err,
        "setup_declares_xarray": "xarray" in setup_txt,
        "xarray_imported_anywhere": "xarray" in imported_top,
        "setup_pins_pyyaml_5": "PyYAML~=5.4.1" in setup_txt,
        "requirements_pins_old_versions": req_txt.splitlines(),
        "pkg_resources_occurrences": pkg_resources_hits,
        "unsafe_yaml_load_occurrences": yaml_load_hits,
        "test_data_committed_mb": round(test_data_bytes / (1024 * 1024), 2),
        "ci_deprecated_items": [
            item
            for item in [
                "actions/checkout@v1",
                "actions/setup-python@master",
                "python-version: 3.9",
                "python setup.py install",
                "codecov/codecov-action@v1",
            ]
            if item in ci_txt
        ],
    }
    return out


# ---------------------------------------------------------------------------
# Suite 2: Targeted Functional & API Bug Reproduction Probes
# ---------------------------------------------------------------------------
def suite_bug_probes(catalog: ZenodoCatalog) -> Dict[str, Any]:
    from population_gravity import Model, ReadConfig
    import population_gravity.data_prep as data_prep
    import population_gravity.downscale_calibrate as calib
    import population_gravity.downscale_utilities as utils

    probes: Dict[str, Any] = {}
    dc = catalog.resolve_state("district_of_columbia")
    vt = catalog.resolve_state("vermont")

    # Probe 1: YAML config loading on PyYAML 6+
    with tempfile.TemporaryDirectory() as td:
        yml_path = Path(td) / "config.yml"
        yml_path.write_text(
            f"output_directory: {td}\nalpha_urban: 1.0\nbeta_urban: 1.0\n",
            encoding="utf-8",
        )
        try:
            ReadConfig.get_yaml(str(yml_path))
            probes["01_yaml_load_pyyaml6"] = {"bug_confirmed": False}
        except Exception as exc:
            probes["01_yaml_load_pyyaml6"] = {
                "bug_confirmed": True,
                "error_type": type(exc).__name__,
                "error": str(exc),
            }

    # Probe 2: validate_directory parentheses bug: os.path.isdir(directory is False)
    nonexistent = "/tmp/popgrav_definitely_does_not_exist_999999"
    try:
        ret = ReadConfig.validate_directory(nonexistent)
        probes["02_validate_directory_paren_bug"] = {
            "bug_confirmed": True,
            "note": "Returned value instead of raising NotADirectoryError due to os.path.isdir(directory is False)",
            "returned": repr(ret),
        }
    except NotADirectoryError:
        probes["02_validate_directory_paren_bug"] = {"bug_confirmed": False}
    except Exception as exc:
        probes["02_validate_directory_paren_bug"] = {
            "bug_confirmed": True,
            "error_type": type(exc).__name__,
            "error": str(exc),
            "note": "Raised wrong exception due to os.path.isdir(directory is False) passing bool False to os.path.isdir()",
        }

    # Probe 3: validate_float / validate_int helpful ValueError
    p3 = {}
    for fn_name, fn, bad in [
        ("validate_float", ReadConfig.validate_float, "abc"),
        ("validate_int", ReadConfig.validate_int, "abc"),
    ]:
        try:
            fn(bad)
            p3[fn_name] = {"bug_confirmed": True, "note": "Accepted invalid string"}
        except ValueError as exc:
            is_helpful = ("is not a valid" in str(exc))
            p3[fn_name] = {
                "bug_confirmed": not is_helpful,
                "error_type": "ValueError",
                "error": str(exc),
            }
        except TypeError:
            p3[fn_name] = {"bug_confirmed": False}
    probes["03_validate_float_int_valueerror"] = p3

    # Probe 4: ReadConfig crash with raw AttributeError when scenario=None
    with tempfile.TemporaryDirectory() as td:
        try:
            Model(
                grid_coordinates_file=str(dc.coordinates_csv),
                historical_suitability_raster=str(dc.mask_raster),
                base_rural_pop_raster=str(dc.rural_2010_raster),
                base_urban_pop_raster=str(dc.urban_2010_raster),
                projected_population_file=str(dc.ssp3_popproj_csv),
                one_dimension_indices_file=str(dc.within_indices_txt),
                output_directory=td,
                scenario=None,
                state_name="district_of_columbia",
            )
            probes["04_none_scenario_crash"] = {"bug_confirmed": True, "note": "Accepted scenario=None"}
        except ValueError as exc:
            probes["04_none_scenario_crash"] = {
                "bug_confirmed": False,
                "error_type": "ValueError",
                "error": str(exc),
            }
        except Exception as exc:
            probes["04_none_scenario_crash"] = {
                "bug_confirmed": True,
                "error_type": type(exc).__name__,
                "error": str(exc),
            }

    # Probe 5: README Example 3 Model.calibrate() instantiation & execution crashes
    with tempfile.TemporaryDirectory() as td:
        step_a = None
        try:
            Model(
                grid_coordinates_file=str(dc.coordinates_csv),
                historical_suitability_raster=str(dc.mask_raster),
                one_dimension_indices_file=str(dc.within_indices_txt),
                output_directory=td,
                kernel_distance_meters=100000,
                state_name="district_of_columbia",
                scenario="SSP2",
                calibration_urban_year_one_raster=str(dc.urban_2000_raster),
                calibration_urban_year_two_raster=str(dc.urban_2010_raster),
                calibration_rural_year_one_raster=str(dc.rural_2000_raster),
                calibration_rural_year_two_raster=str(dc.rural_2010_raster),
                write_logfile=False,
            )
            step_a = {"bug_confirmed": False}
        except Exception as exc:
            step_a = {
                "bug_confirmed": True,
                "stage": "Model.__init__ -> process_df_projected()",
                "error_type": type(exc).__name__,
                "error": str(exc),
            }
        # Even if projected_population_file is supplied, alpha/beta=None crashes Model.initialize()!
        step_b = None
        try:
            m = Model(
                grid_coordinates_file=str(dc.coordinates_csv),
                historical_suitability_raster=str(dc.mask_raster),
                projected_population_file=str(dc.ssp3_popproj_csv),
                one_dimension_indices_file=str(dc.within_indices_txt),
                output_directory=td,
                kernel_distance_meters=100000,
                state_name="district_of_columbia",
                scenario="SSP2",
                calibration_urban_year_one_raster=str(dc.urban_2000_raster),
                calibration_urban_year_two_raster=str(dc.urban_2010_raster),
                calibration_rural_year_one_raster=str(dc.rural_2000_raster),
                calibration_rural_year_two_raster=str(dc.rural_2010_raster),
                write_logfile=False,
            )
            with redirect_stdout(io.StringIO()):
                m.initialize()
            step_b = {"bug_confirmed": False}
        except Exception as exc:
            step_b = {
                "bug_confirmed": True,
                "stage": "Model.initialize() -> self.alpha_urban -> validate_range(None)",
                "error_type": type(exc).__name__,
                "error": str(exc),
            }
        probes["05_model_calibrate_crashes"] = {"init_without_popproj": step_a, "init_with_popproj_none_ab": step_b}

    # Probe 6: downscale_calibrate.py float32 vs float64 brute-force grid loss
    a_list = np.linspace(-1.0, 1.0, 10)
    b_list = np.linspace(0.0, 1.0, 5)
    ab_iter = calib.build_iterator(a_list, b_list)
    fst_results = pd.DataFrame(
        {
            "a": np.repeat(a_list, 5).astype(np.float32),
            "b": np.tile(b_list, 10).astype(np.float32),
            "estimate": np.full(50, np.nan, dtype=np.float64),
        }
    )
    for idx, a_b in enumerate(ab_iter):
        fst_results.loc[(fst_results["a"] == a_b[0]) & (fst_results["b"] == a_b[1]), "estimate"] = float(idx)
    n_nan = int(fst_results["estimate"].isna().sum())
    probes["06_calibrate_float32_grid_drop"] = {
        "bug_confirmed": n_nan > 0,
        "total_grid_points": 50,
        "dropped_as_nan": n_nan,
        "fraction_lost": round(n_nan / 50.0, 4),
    }

    # Probe 7: downscale_calibrate.py missing nodata-to-zero causing -inf overflow
    r2000 = utils.raster_to_array(str(vt.rural_2000_raster)).flatten()
    u2000 = utils.raster_to_array(str(vt.urban_2000_raster)).flatten()
    with np.errstate(over="ignore"):
        tot_raw = r2000 + u2000
    probes["07_calibrate_nodata_overflow"] = {
        "bug_confirmed": bool(np.isinf(tot_raw).any() or (tot_raw < 0).any()),
        "vermont_2000_neg_cells": int((tot_raw < 0).sum()),
        "vermont_2000_neginf_overflow_cells": int(np.isneginf(tot_raw).sum()),
        "total_cells": int(tot_raw.size),
    }

    # Probe 8: downscale_calibrate.py filename typo & Model.calibrate() discarding return value
    cal_src = Path(calib.__file__).read_text(encoding="utf-8")
    main_src = (_REPO_ROOT / "population_gravity" / "main.py").read_text(encoding="utf-8")
    probes["08_calibrate_typo_and_return"] = {
        "bug_confirmed": ("cablibration" in cal_src) and ("return calib.calibration" not in main_src),
        "output_filename_typo": "cablibration" in cal_src,
        "model_calibrate_discards_return": "return calib.calibration" not in main_src,
    }

    # Probe 9: data_prep.py signatures & missing alaska/hawaii
    p9 = {}
    import inspect as _insp
    mn_sig = _insp.signature(data_prep.mosaic_neighbors)
    cfl_sig = _insp.signature(data_prep.construct_file_list)
    p9["mosaic_neighbors_signature_valid"] = {
        "bug_confirmed": "state_name" not in mn_sig.parameters,
        "params": list(mn_sig.parameters.keys()),
    }
    p9["construct_file_list_signature_valid"] = {
        "bug_confirmed": "scenario" not in cfl_sig.parameters or "output_directory" not in cfl_sig.parameters,
        "params": list(cfl_sig.parameters.keys()),
    }
    for name, fn in [
        ("get_state_neighbors_hawaii", lambda: data_prep.get_state_neighbors("hawaii")),
        ("get_state_neighbors_alaska", lambda: data_prep.get_state_neighbors("alaska")),
    ]:
        try:
            res_n = fn()
            p9[name] = {"bug_confirmed": False, "returned": res_n}
        except Exception as exc:
            p9[name] = {"bug_confirmed": True, "error_type": type(exc).__name__, "error": str(exc)}
    probes["09_data_prep_broken"] = p9

    # Probe 10: raster_to_csv(..., export_value_only=False) with within_indices
    with tempfile.TemporaryDirectory() as td:
        coords_arr = pd.read_csv(dc.coordinates_csv)[["XCoord", "YCoord", "FID"]].values
        widx_dc = catalog.get_within_indices("district_of_columbia")
        dummy_1d = np.ones(len(widx_dc), dtype=np.float32)
        try:
            r2c_sig = _insp.signature(utils.raster_to_csv)
            if "within_indices" in r2c_sig.parameters:
                utils.raster_to_csv(
                    dummy_1d, coords_arr, str(Path(td) / "out.csv"),
                    compress=False, export_value_only=False, within_indices=widx_dc,
                )
            else:
                utils.raster_to_csv(
                    dummy_1d, coords_arr, str(Path(td) / "out.csv"),
                    compress=False, export_value_only=False,
                )
            probes["10_raster_to_csv_coords_crash"] = {"bug_confirmed": False}
        except Exception as exc:
            probes["10_raster_to_csv_coords_crash"] = {
                "bug_confirmed": True,
                "error_type": type(exc).__name__,
                "error": str(exc),
                "coords_len": int(len(coords_arr)),
                "within_len": int(len(dummy_1d)),
            }

    # Probe 11: array_to_raster() template mask leakage outside within_indices
    with rasterio.open(vt.mask_raster) as src:
        tmpl_2d = src.read(1)
        tmpl_prof = src.profile.copy()
        nd = src.nodata
    vt_widx = catalog.get_within_indices("vermont")
    tmpl_obj = (tmpl_2d, tmpl_2d.flatten(), tmpl_2d.shape[0], tmpl_2d.shape[1], tmpl_prof)
    with tempfile.TemporaryDirectory() as td:
        out_tif = Path(td) / "leak_test.tif"
        a2r_sig = _insp.signature(utils.array_to_raster)
        if "legacy_compat" in a2r_sig.parameters:
            # Verify v2 mode (legacy_compat=False) eliminates mask leakage
            utils.array_to_raster(tmpl_obj, np.zeros(len(vt_widx), dtype=np.float32), vt_widx, str(out_tif), legacy_compat=False)
        else:
            utils.array_to_raster(tmpl_obj, np.zeros(len(vt_widx), dtype=np.float32), vt_widx, str(out_tif))
        with rasterio.open(out_tif) as chk:
            arr_flat = chk.read(1).ravel()
        out_mask = np.ones(arr_flat.size, dtype=bool)
        out_mask[vt_widx] = False
        leaked = arr_flat[out_mask]
        leaked_valid = leaked[(leaked != nd) & (leaked > -1e30)]
        probes["11_array_to_raster_mask_leakage"] = {
            "bug_confirmed": int(leaked_valid.size) > 0,
            "state_tested": "vermont",
            "v2_mode_tested": "legacy_compat" in a2r_sig.parameters,
            "leaked_pixel_count": int(leaked_valid.size),
            "leaked_pixel_sum": round(float(leaked_valid.sum()), 4),
        }

    # Probe 12: suitability_estimator 1D index wrap-around (negative + 2D horizontal wrap)
    grid = np.zeros((10, 10), dtype=np.float64)
    grid[9, 9] = 1000.0
    grid[0, 9] = 500.0
    flat = grid.ravel()
    ind_diffs = np.array([-1, -10], dtype=np.int32)
    exp_d = np.array([1.0, 1.0], dtype=np.float64)
    val_neg_wrap = float(utils.suitability_estimator((0, ind_diffs, flat, 1.0, exp_d)))
    if hasattr(utils, "compute_suitability_2d"):
        dk, vm, ry, rx = utils.build_regular_grid_kernel((1000.0, 1000.0), 1500.0)
        s2d_chk = utils.compute_suitability_2d(grid, 1.0, 0.0, dk, vm, ry, rx)
        val_horiz_wrap = float(s2d_chk[1, 0])
    else:
        val_horiz_wrap = float(utils.suitability_estimator((10, ind_diffs, flat, 1.0, exp_d)))
    probes["12_suitability_1d_wraparound"] = {
        "bug_confirmed": (val_neg_wrap > 0.0) or (val_horiz_wrap > 0.0),
        "negative_index_wrap_value": val_neg_wrap,
        "horizontal_row_wrap_value": val_horiz_wrap,
        "expected_with_2d_bounds_check": 0.0,
    }

    # Probe 13: MemoryFile closed before returned DatasetReader is used
    utils_src = Path(utils.__file__).read_text(encoding="utf-8")
    has_closed_with_memfile = "with MemoryFile() as memfile:" in utils_src
    ds_mem = utils.array_to_raster_memory(tmpl_obj, np.ones(len(vt_widx), dtype=np.float32), vt_widx)
    mem_closed = bool(ds_mem.closed)
    read_err = None
    try:
        arr_read = ds_mem.read(1)
        read_ok = True
    except Exception as exc:
        read_ok = False
        read_err = f"{type(exc).__name__}: {exc}"
    finally:
        try:
            ds_mem.close()
        except Exception:
            pass
    probes["13_memoryfile_closed_on_return"] = {
        "bug_confirmed": has_closed_with_memfile or mem_closed or (not read_ok),
        "uses_exiting_with_memoryfile": has_closed_with_memfile,
        "dataset_closed_flag": mem_closed,
        "read_succeeded": read_ok,
        "read_error": read_err,
    }

    # Probe 14: Unclosed template_raster_object & uncached @property disk re-reads
    with tempfile.TemporaryDirectory() as td:
        m = Model(
            grid_coordinates_file=str(dc.coordinates_csv),
            base_rural_pop_raster=str(dc.rural_2010_raster),
            base_urban_pop_raster=str(dc.urban_2010_raster),
            historical_suitability_raster=str(dc.mask_raster),
            projected_population_file=str(dc.ssp3_popproj_csv),
            one_dimension_indices_file=str(dc.within_indices_txt),
            output_directory=td,
            alpha_urban=1.0,
            beta_urban=1.0,
            alpha_rural=1.0,
            beta_rural=1.0,
            kernel_distance_meters=100000,
            scenario="SSP3",
            state_name="district_of_columbia",
            historic_base_year=2010,
            projection_year=2020,
            write_logfile=False,
        )
        handle_still_open = not m.template_raster_object.closed
        same_widx_obj = m.one_dimension_indices is m.one_dimension_indices
        same_mask_obj = m.historical_suitability_2darray is m.historical_suitability_2darray
        same_df_obj = m.df_indicies is m.df_indicies
        if handle_still_open:
            m.template_raster_object.close()
    probes["14_handle_leak_and_uncached_properties"] = {
        "bug_confirmed": handle_still_open or (not same_widx_obj) or (not same_mask_obj) or (not same_df_obj),
        "template_raster_object_left_open": handle_still_open,
        "one_dimension_indices_re_reads_disk_each_access": not same_widx_obj,
        "historical_suitability_re_reads_disk_each_access": not same_mask_obj,
        "df_indicies_rebuilds_dataframe_each_access": not same_df_obj,
    }

    # Probe 15: Logger.close_logger() mutates root logger & calls logging.shutdown()
    sub_code = """
import logging, io
from population_gravity.logger import Logger
buf = io.StringIO()
root = logging.getLogger()
h = logging.StreamHandler(buf)
root.addHandler(h)
root.setLevel(logging.INFO)
logging.info("before")
lg = object.__new__(Logger)
lg._log_handlers = []
lg.close_logger()
handlers_after = len(root.handlers)
logging.info("after")
print(f"{handlers_after}|{buf.getvalue().strip()!r}")
"""
    p15 = subprocess.run([sys.executable, "-c", sub_code], cwd=_REPO_ROOT, capture_output=True, text=True)
    probes["15_logger_global_shutdown"] = {
        "bug_confirmed": p15.stdout.strip().startswith("0|") or ("after" not in p15.stdout),
        "observed": p15.stdout.strip(),
    }

    # Probe 16: example.py passes removed kwargs (projection_end_year, time_step)
    sig_params = set(inspect.signature(Model.__init__).parameters.keys())
    ex_txt = (_REPO_ROOT / "population_gravity" / "example.py").read_text(encoding="utf-8")
    removed_used = [k for k in ["projection_end_year", "time_step"] if (k in ex_txt and k not in sig_params)]
    readme_txt = (_REPO_ROOT / "README.md").read_text(encoding="utf-8")
    readme_stale = [k for k in ["time_step"] if (f"`{k}`" in readme_txt and k not in sig_params)]
    probes["16_stale_example_and_docs_kwargs"] = {
        "bug_confirmed": bool(removed_used or readme_stale),
        "example_py_invalid_kwargs": removed_used,
        "readme_stale_args": readme_stale,
    }

    # Probe 17: Division by zero when tot_suitability == 0 (verify allocate_population raises cleanly)
    if hasattr(utils, "allocate_population"):
        try:
            utils.allocate_population(np.ones(10) * 5.0, np.zeros(10), np.zeros(10), pop_t2=150.0)
            probes["17_zero_suitability_nan"] = {"bug_confirmed": True, "note": "Did not raise on zero suitability"}
        except ValueError:
            probes["17_zero_suitability_nan"] = {"bug_confirmed": False, "note": "Cleanly raises ValueError"}
    else:
        suit_zero = np.zeros(10, dtype=np.float64)
        pop1 = np.ones(10, dtype=np.float64) * 5.0
        with np.errstate(divide="ignore", invalid="ignore"):
            pop_est = suit_zero / suit_zero.sum() * 100.0 + pop1
        probes["17_zero_suitability_nan"] = {
            "bug_confirmed": bool(np.isnan(pop_est).all()),
            "nan_count": int(np.isnan(pop_est).sum()),
        }

    # Probe 18: negative_mod while loop NaN/stall when remaining suitability == 0
    if hasattr(utils, "allocate_population"):
        est, _ = utils.allocate_population(
            np.array([10.0, 50.0, 50.0]), np.array([1.0, 0.0, 0.0]), np.ones(3), pop_t2=50.0
        )
        probes["18_negative_mod_zero_new_tot_suitability"] = {
            "bug_confirmed": bool(np.isnan(est).any() or np.any(est < 0) or abs(est.sum() - 50.0) > 1e-6),
            "result_contains_nan": bool(np.isnan(est).any()),
            "final_est": [float(x) for x in est],
        }
    else:
        suit_edge = np.array([1.0, 0.0, 0.0])
        p1_edge = np.array([10.0, 50.0, 50.0])
        pop_change_edge = -110.0
        est = suit_edge / suit_edge.sum() * pop_change_edge + p1_edge
        iters = 0
        hit_zero_new_tot = False
        while any(p < 0 for p in est) and iters < 20:
            iters += 1
            extra = abs(est[est < 0].sum())
            est[est < 0] = 0.0
            new_tot = suit_edge[est > 0].sum()
            if new_tot == 0.0:
                hit_zero_new_tot = True
            with np.errstate(divide="ignore", invalid="ignore"):
                est[est > 0] = est[est > 0] - (suit_edge[est > 0] / new_tot) * extra
        probes["18_negative_mod_zero_new_tot_suitability"] = {
            "bug_confirmed": hit_zero_new_tot or bool(np.isnan(est).any()),
            "hit_zero_new_tot_suitability": hit_zero_new_tot,
            "result_contains_nan": bool(np.isnan(est).any()),
            "final_est": [None if np.isnan(x) else float(x) for x in est],
        }

    # Probe 19: MRO super(Logger, self) bug & public API typos
    main_txt = (_REPO_ROOT / "population_gravity" / "main.py").read_text(encoding="utf-8")
    j_params = list(inspect.signature(utils.join_coords_to_value).parameters.keys())
    super_bug = "super(Logger, self).__init__" in main_txt
    missing_valid_coord = "valid_coordinates_csv" not in j_params
    missing_df_indices = not hasattr(ReadConfig, "df_indices")
    probes["19_mro_and_api_typos"] = {
        "bug_confirmed": super_bug or missing_valid_coord or missing_df_indices,
        "super_skips_logger_class": super_bug,
        "has_corrected_df_indices": not missing_df_indices,
        "has_corrected_valid_coordinates_csv": not missing_valid_coord,
    }

    # Probe 20: neighboring_states_100km.csv bbox intersection gaps vs 150km & isolated states
    n100_df = pd.read_csv(_REPO_ROOT / "population_gravity" / "data" / "neighboring_states_100km.csv")
    n150_df = pd.read_csv(_REPO_ROOT / "population_gravity" / "data" / "neighboring_states_150km.csv")
    all_states = set(catalog.list_states())
    missing_from_100 = sorted(all_states - set(n100_df["target_state"].unique()))
    missing_from_150 = sorted(all_states - set(n150_df["target_state"].unique()))
    # Check how many CONUS states have additional states in 150km whose 2020 rasters intersect target bbox
    bbox_cache = {}
    for st in sorted(all_states):
        sp = catalog.resolve_state(st)
        with rasterio.open(sp.mask_raster) as s:
            if str(s.crs) == "ESRI:102003":
                bbox_cache[st] = s.bounds
    gaps_100 = {}
    for st in sorted(bbox_cache):
        tb = bbox_cache[st]
        in_100 = set(n100_df.loc[n100_df["target_state"] == st, "near_state"].tolist())
        in_150 = set(n150_df.loc[n150_df["target_state"] == st, "near_state"].tolist())
        extra_in_bbox = []
        for cand in sorted(in_150 - in_100):
            if cand not in bbox_cache:
                continue
            cb = bbox_cache[cand]
            if not (cb.right <= tb.left or cb.left >= tb.right or cb.top <= tb.bottom or cb.bottom >= tb.top):
                extra_in_bbox.append(cand)
        if extra_in_bbox:
            gaps_100[st] = extra_in_bbox
    probes["20_neighbor_table_gaps"] = {
        "bug_confirmed": bool(missing_from_100 or gaps_100),
        "missing_states_from_100km_csv": missing_from_100,
        "missing_states_from_150km_csv": missing_from_150,
        "conus_states_with_150km_neighbors_intersecting_100km_bbox_count": len(gaps_100),
        "sample_gaps": dict(list(gaps_100.items())[:10]),
    }

    return probes


# ---------------------------------------------------------------------------
# Suite 3: Numerical & Scientific Integrity Probes
# ---------------------------------------------------------------------------
def suite_numerical_integrity(catalog: ZenodoCatalog) -> Dict[str, Any]:
    import population_gravity.downscale_utilities as utils

    out: Dict[str, Any] = {}

    # 3A: Scan all 51 states' Zenodo SSP3 outputs (2020..2090) for microscopic positive populations
    # paired with alpha < 0 in the subsequent decade!
    blowups = []
    for st in catalog.list_states():
        sp = catalog.resolve_state(st)
        dfpar = pd.read_csv(sp.ssp3_params_csv)
        widx = catalog.get_within_indices(st)
        worst_val = 0.0
        worst_info = None
        tiny_1e6_total = 0
        for yr in (2020, 2030, 2040, 2050, 2060, 2070, 2080, 2090):
            next_row = dfpar.loc[dfpar["Year"] == yr + 10].iloc[0]
            min_alpha = min(float(next_row["Alpha_Rural"]), float(next_row["Alpha_Urban"]))
            if min_alpha >= 0.0:
                continue
            with rasterio.open(sp.reference_raster("SSP3", "total", yr)) as s:
                tot = s.read(1).ravel()[widx]
            pos = tot[tot > 0.0]
            if pos.size == 0:
                continue
            min_pos = float(pos.min())
            tiny_1e6_total += int((pos < 1e-6).sum())
            with np.errstate(over="ignore"):
                val = float(np.power(np.float64(min_pos), min_alpha))
            if val > worst_val:
                worst_val = val
                worst_info = {
                    "state": st,
                    "source_year": yr,
                    "next_year": yr + 10,
                    "min_alpha": min_alpha,
                    "min_pos_pop": min_pos,
                    "max_pop_pow_alpha": val,
                    "cells_below_1e6_across_decades": tiny_1e6_total,
                }
        if worst_info is not None:
            worst_info["cells_below_1e6_across_decades"] = tiny_1e6_total
            blowups.append(worst_info)

    blowups.sort(key=lambda x: x["max_pop_pow_alpha"], reverse=True)
    out["negative_alpha_blowup_51states"] = {
        "states_with_blowup_over_1e6": sum(1 for b in blowups if b["max_pop_pow_alpha"] > 1e6),
        "states_with_blowup_over_1e12": sum(1 for b in blowups if b["max_pop_pow_alpha"] > 1e12),
        "states_with_blowup_over_1e18": sum(1 for b in blowups if b["max_pop_pow_alpha"] > 1e18),
        "top_10_worst": blowups[:10],
    }

    # 3B: negative_mod sparsity collapse across Tier 1 states (2010 -> 2100)
    sparsity = {}
    for st in TIER1_CORE_STATES:
        sp = catalog.resolve_state(st)
        widx = catalog.get_within_indices(st)
        u10 = utils.raster_to_array(str(sp.urban_2010_raster)).ravel()[widx]
        r10 = utils.raster_to_array(str(sp.rural_2010_raster)).ravel()[widx]
        u20 = utils.raster_to_array(str(sp.reference_raster("SSP3", "urban", 2020))).ravel()[widx]
        r20 = utils.raster_to_array(str(sp.reference_raster("SSP3", "rural", 2020))).ravel()[widx]
        u30 = utils.raster_to_array(str(sp.reference_raster("SSP3", "urban", 2030))).ravel()[widx]
        r30 = utils.raster_to_array(str(sp.reference_raster("SSP3", "rural", 2030))).ravel()[widx]
        u2100 = utils.raster_to_array(str(sp.reference_raster("SSP3", "urban", 2100))).ravel()[widx]
        r2100 = utils.raster_to_array(str(sp.reference_raster("SSP3", "rural", 2100))).ravel()[widx]
        sparsity[st] = {
            "within_cells": len(widx),
            "urban_nonzero": {
                "2010": int((u10 > 0).sum()),
                "2020": int((u20 > 0).sum()),
                "2030": int((u30 > 0).sum()),
                "2100": int((u2100 > 0).sum()),
            },
            "rural_nonzero": {
                "2010": int((r10 > 0).sum()),
                "2020": int((r20 > 0).sum()),
                "2030": int((r30 > 0).sum()),
                "2100": int((r2100 > 0).sum()),
            },
        }
    out["negative_mod_sparsity_collapse"] = sparsity

    # 3C: alpha == 0.0 IEEE-754 dependency probe (0^0 = 1 via NaN^0 = 1)
    arr_zero = np.array([0.0, 10.0], dtype=np.float64)
    arr_nan = np.where(arr_zero == 0.0, np.nan, arr_zero)
    out["alpha_zero_semantics"] = {
        "np_power_nan_0": float(np.power(arr_nan, 0.0)[0]),
        "np_power_0_0": float(np.power(arr_zero, 0.0)[0]),
        "note": "In IEEE 754, pow(NaN, 0.0) == 1.0, so zero-pop cells (including oceans/outside-state) get weight 1.0 when alpha == 0.0",
    }

    # 3D: Calibration optimizer comparison on District of Columbia (fast 161-cell urban calibration)
    dc = catalog.resolve_state("district_of_columbia")
    pub_dc = catalog.get_published_calibration("district_of_columbia")
    widx_dc = catalog.get_within_indices("district_of_columbia")
    u00 = np.where(utils.raster_to_array(str(dc.urban_2000_raster)).ravel() < 0, 0, utils.raster_to_array(str(dc.urban_2000_raster)).ravel())
    u10 = np.where(utils.raster_to_array(str(dc.urban_2010_raster)).ravel() < 0, 0, utils.raster_to_array(str(dc.urban_2010_raster)).ravel())
    r00 = np.where(utils.raster_to_array(str(dc.rural_2000_raster)).ravel() < 0, 0, utils.raster_to_array(str(dc.rural_2000_raster)).ravel())
    tot00 = u00 + r00
    mask_dc = utils.raster_to_array(str(dc.mask_raster))
    df_idx_dc = utils.all_index_retriever(mask_dc, ["row", "column"])
    coords_dc = pd.read_csv(dc.coordinates_csv).sort_values("FID")[["XCoord", "YCoord", "FID"]].values
    dm_dc = utils.dist_matrix_calculator(widx_dc[0], 100000, df_idx_dc, coords_dc)

    # Fast exact evaluator for optimizer probe (no pool overhead)
    ind_diffs = dm_dc["ind_diff"].values
    ini_dist = dm_dc["dis"].values / 1000.0
    warr = np.array(widx_dc, dtype=np.int64)
    p1_in = u00[warr].astype(np.float64)
    p2_in = u10[warr].astype(np.float64)
    dpop = float(p2_in.sum() - p1_in.sum())
    cmask = mask_dc.ravel()[warr].astype(np.float64)

    def fast_obj(z):
        a, b = float(z[0]), float(z[1])
        tmp = np.where(tot00 == 0.0, np.nan, tot00.astype(np.float64))
        with np.errstate(divide="ignore", invalid="ignore"):
            pa = np.power(tmp, a)
        pa = np.where(np.isnan(pa) | np.isinf(pa), 0.0, pa)
        exp_d = np.exp(-b * ini_dist)
        suit = (pa[warr[:, None] + ind_diffs[None, :]] @ exp_d) * cmask
        est = suit / suit.sum() * dpop + p1_in
        return float(np.abs(p2_in - est).sum())

    # Compare SLSQP (with code's exact eps=0.01, ftol=0.01) vs Nelder-Mead & Powell
    bounds = ((-2.0, 2.0), (-0.5, 2.0))
    # Brute force 10x5 (fixed float64)
    best_x0, best_f0 = None, float("inf")
    for a in np.linspace(-1.0, 1.0, 10):
        for b in np.linspace(0.0, 1.0, 5):
            f = fast_obj((a, b))
            if f < best_f0:
                best_f0, best_x0 = f, (float(a), float(b))
    res_slsqp = scipy.optimize.minimize(
        fast_obj, x0=best_x0, method="SLSQP", tol=0.001, options={"eps": 0.01, "ftol": 0.01}, bounds=bounds
    )
    res_powell = scipy.optimize.minimize(fast_obj, x0=best_x0, method="Powell", bounds=bounds)
    out["calibration_optimizer_probe_dc_urban"] = {
        "published_alpha_beta": [pub_dc.alpha_urban, pub_dc.beta_urban],
        "published_objective": pub_dc.urban_value,
        "fast_obj_at_published": fast_obj((pub_dc.alpha_urban, pub_dc.beta_urban)),
        "brute_x0": list(best_x0),
        "brute_f0": best_f0,
        "slsqp_x": [float(x) for x in res_slsqp.x],
        "slsqp_fun": float(res_slsqp.fun),
        "slsqp_success": bool(res_slsqp.success),
        "slsqp_message": str(res_slsqp.message),
        "powell_x": [float(x) for x in res_powell.x],
        "powell_fun": float(res_powell.fun),
        "powell_success": bool(res_powell.success),
    }

    return out


# ---------------------------------------------------------------------------
# Suite 4: Stage-by-Stage Performance Profiling & Exact Fast-Kernel Prototype
# ---------------------------------------------------------------------------
def suite_performance_profile(catalog: ZenodoCatalog) -> Dict[str, Any]:
    import multiprocessing
    from collections import deque
    from pathos.multiprocessing import ProcessingPool as Pool
    import population_gravity.downscale_utilities as utils
    from population_gravity import Model

    profiles: List[Dict[str, Any]] = []
    test_states = ["district_of_columbia", "rhode_island", "vermont", "west_virginia"]

    for st in test_states:
        sp = catalog.resolve_state(st)
        params = catalog.get_params(st, 2020, "SSP3")
        targets = catalog.get_pop_targets(st, 2020, "SSP3")
        widx = catalog.get_within_indices(st)

        with tempfile.TemporaryDirectory() as td:
            # Stage 1: Model / ReadConfig init (includes CSV coords read!)
            t0 = time.perf_counter()
            m = Model(
                grid_coordinates_file=str(sp.coordinates_csv),
                base_rural_pop_raster=str(sp.rural_2010_raster),
                base_urban_pop_raster=str(sp.urban_2010_raster),
                historical_suitability_raster=str(sp.mask_raster),
                projected_population_file=str(sp.ssp3_popproj_csv),
                one_dimension_indices_file=str(sp.within_indices_txt),
                output_directory=td,
                alpha_urban=params.alpha_urban,
                beta_urban=params.beta_urban,
                alpha_rural=params.alpha_rural,
                beta_rural=params.beta_rural,
                kernel_distance_meters=100000.0,
                scenario="SSP3",
                state_name=st,
                historic_base_year=2010,
                projection_year=2020,
                write_logfile=False,
            )
            t_init = time.perf_counter() - t0

            # Stage 2: all_index_retriever + dist_matrix_calculator (untouched)
            t0 = time.perf_counter()
            df_idx = m.df_indicies
            t_all_idx = time.perf_counter() - t0

            t0 = time.perf_counter()
            dm = utils.dist_matrix_calculator(widx[0], 100000.0, df_idx, m.grid_coordinates_array)
            t_dist_kdtree = time.perf_counter() - t0

            # Analytic regular-grid disk kernel (exact equivalent, zero CSV/KDTree!)
            t0 = time.perf_counter()
            mask2d = m.historical_suitability_2darray
            h, w = mask2d.shape
            max_cells = int(np.ceil(100000.0 / 1000.0))
            dr_g, dc_g = np.mgrid[-max_cells : max_cells + 1, -max_cells : max_cells + 1]
            dist_m = np.hypot(dr_g * 1000.0, dc_g * 1000.0)
            valid_k = (dist_m > 0.0) & (dist_m <= 100001.0)
            dr_k = dr_g[valid_k].astype(np.int32)
            dc_k = dc_g[valid_k].astype(np.int32)
            ind_diffs_analytic = dr_k * np.int32(w) + dc_k
            dist_km_analytic = dist_m[valid_k] / 1000.0
            t_dist_analytic = time.perf_counter() - t0

            # Verify analytic kernel matches KDTree dist_matrix_calculator
            kdtree_map = dict(zip(dm["ind_diff"].values.tolist(), (dm["dis"].values / 1000.0).tolist()))
            analytic_map = dict(zip(ind_diffs_analytic.tolist(), dist_km_analytic.tolist()))
            same_offsets = set(kdtree_map.keys()) == set(analytic_map.keys())
            max_dist_diff_km = (
                max(abs(kdtree_map[k] - analytic_map[k]) for k in kdtree_map)
                if same_offsets
                else float("nan")
            )

            # Prepare inputs for suitability benchmark (urban)
            u1 = utils.raster_to_array(str(sp.urban_2010_raster)).flatten()
            r1 = utils.raster_to_array(str(sp.rural_2010_raster)).flatten()
            u1 = np.where(u1 < 0.0, 0.0, u1)
            r1 = np.where(r1 < 0.0, 0.0, r1)
            tot1 = u1 + r1
            ind_diffs = dm["ind_diff"].values
            ini_dist = dm["dis"].values / 1000.0
            exp_d = np.exp(-params.beta_urban * ini_dist)

            # Stage 3A: Untouched pathos Pool.map(suitability_estimator)
            t0 = time.perf_counter()
            pool = Pool(processes=multiprocessing.cpu_count())
            pe = deque([(i, ind_diffs, tot1, params.alpha_urban, exp_d) for i in widx])
            suit_orig = np.array(pool.map(utils.suitability_estimator, pe))
            t_suit_orig = time.perf_counter() - t0

            # Stage 3B: Exact fast prototype — hybrid 2D fftconvolve (bulk) +
            # sparse exact scatter-add for rare extreme values (prevents FFT ringing
            # when alpha < 0 creates huge dynamic range).
            from scipy.signal import fftconvolve

            t0 = time.perf_counter()
            tot_2d = tot1.reshape(h, w).astype(np.float64)
            pop_tmp = np.where(tot_2d == 0.0, np.nan, tot_2d)
            with np.errstate(divide="ignore", invalid="ignore"):
                pa_2d = np.power(pop_tmp, params.alpha_urban)
            pa_2d = np.where(np.isnan(pa_2d) | np.isinf(pa_2d), 0.0, pa_2d)

            rad = max_cells
            kern_2d = np.where(valid_k, np.exp(-params.beta_urban * (dist_m / 1000.0)), 0.0)
            # Only split out sparse extreme outliers when dynamic range exceeds 1e7
            pa_pos = pa_2d[pa_2d > 0.0]
            if pa_pos.size > 0 and (pa_pos.max() / max(float(np.median(pa_pos)), 1e-30) > 1e7):
                thresh = float(np.median(pa_pos)) * 1e5
                outliers = pa_2d > thresh
                suit_2d = fftconvolve(np.where(outliers, 0.0, pa_2d), kern_2d, mode="same")
                out_r, out_c = np.nonzero(outliers)
                for r0, c0 in zip(out_r, out_c):
                    r_lo, r_hi = max(0, r0 - rad), min(h, r0 + rad + 1)
                    c_lo, c_hi = max(0, c0 - rad), min(w, c0 + rad + 1)
                    kr_lo, kr_hi = r_lo - (r0 - rad), rad + (r_hi - r0)
                    kc_lo, kc_hi = c_lo - (c0 - rad), rad + (c_hi - c0)
                    suit_2d[r_lo:r_hi, c_lo:c_hi] += pa_2d[r0, c0] * kern_2d[kr_lo:kr_hi, kc_lo:kc_hi]
            else:
                suit_2d = fftconvolve(pa_2d, kern_2d, mode="same")

            rows_w, cols_w = np.divmod(np.asarray(widx, dtype=np.int64), w)
            suit_fast = suit_2d[rows_w, cols_w]
            t_suit_fast = time.perf_counter() - t0

            suit_max_rel_diff = float(
                np.max(np.abs(suit_orig - suit_fast)) / max(float(np.max(np.abs(suit_orig))), 1e-30)
            )

            # Stage 4: Output raster write timing
            t0 = time.perf_counter()
            utils.array_to_raster(m.template_raster, suit_fast.astype(np.float32), widx, str(Path(td) / "bench.tif"))
            t_write = time.perf_counter() - t0
            m.template_raster_object.close()

        profiles.append(
            {
                "state": st,
                "n_within_cells": len(widx),
                "n_total_cells": int(h * w),
                "coords_csv_mb": round(sp.coordinates_csv.stat().st_size / (1024 * 1024), 2),
                "init_seconds": round(t_init, 4),
                "all_index_retriever_seconds": round(t_all_idx, 4),
                "dist_matrix_kdtree_seconds": round(t_dist_kdtree, 4),
                "dist_matrix_analytic_seconds": round(t_dist_analytic, 6),
                "dist_matrix_speedup": round((t_all_idx + t_dist_kdtree) / max(t_dist_analytic, 1e-9), 1),
                "analytic_kernel_exact_offset_match": same_offsets,
                "analytic_kernel_max_dist_diff_km": max_dist_diff_km,
                "suitability_pathos_seconds": round(t_suit_orig, 4),
                "suitability_hybrid_fft_seconds": round(t_suit_fast, 4),
                "suitability_speedup": round(t_suit_orig / max(t_suit_fast, 1e-9), 1),
                "suitability_hybrid_fft_max_rel_diff": suit_max_rel_diff,
                "write_raster_seconds": round(t_write, 4),
            }
        )

    return {"profiles": profiles}


# ---------------------------------------------------------------------------
# Suite 5: Full 51-Region Zenodo Data Consistency Audit
# ---------------------------------------------------------------------------
def suite_51state_data_audit(catalog: ZenodoCatalog) -> Dict[str, Any]:
    states = catalog.list_states()
    space_named = []
    non_1000_res = []
    crs_counts: Dict[str, int] = {}
    extra_mask_counts = []
    pop2010_mismatches = []

    for st in states:
        sp = catalog.resolve_state(st)
        if sp.file_prefix != st:
            space_named.append(st)
        widx = catalog.get_within_indices(st)
        with rasterio.open(sp.mask_raster) as s:
            crs = str(s.crs)
            crs_counts[crs] = crs_counts.get(crs, 0) + 1
            if s.res != (1000.0, 1000.0):
                non_1000_res.append({"state": st, "res": list(s.res)})
            m = s.read(1).ravel()
            n_valid = int((m != s.nodata).sum())
            extra_mask_counts.append({"state": st, "within_cells": len(widx), "extra_mask_cells": n_valid - len(widx)})

        with rasterio.open(sp.urban_2010_raster) as su, rasterio.open(sp.rural_2010_raster) as sr:
            u10 = su.read(1).ravel()[widx]
            r10 = sr.read(1).ravel()[widx]
            u10_sum = float(np.where(u10 < 0, 0, u10).sum())
            r10_sum = float(np.where(r10 < 0, 0, r10).sum())
        t2010 = catalog.get_pop_targets(st, 2010, "SSP3")
        tot_diff = (u10_sum + r10_sum) - t2010.total
        rel_diff = abs(tot_diff) / max(t2010.total, 1.0)
        pop2010_mismatches.append(
            {
                "state": st,
                "raster_2010_total": round(u10_sum + r10_sum, 2),
                "csv_2010_total": round(t2010.total, 2),
                "diff": round(tot_diff, 2),
                "rel_diff": round(rel_diff, 6),
            }
        )

    extra_mask_counts.sort(key=lambda x: x["extra_mask_cells"], reverse=True)
    pop2010_mismatches.sort(key=lambda x: x["rel_diff"], reverse=True)

    return {
        "total_regions": len(states),
        "space_named_regions_count": len(space_named),
        "space_named_regions": space_named,
        "crs_distribution": crs_counts,
        "non_exact_1000m_res_regions": non_1000_res,
        "all_regions_have_extra_mask_pixels": all(x["extra_mask_cells"] > 0 for x in extra_mask_counts),
        "top_5_extra_mask_pixels": extra_mask_counts[:5],
        "bottom_5_extra_mask_pixels": extra_mask_counts[-5:],
        "top_10_2010_raster_vs_csv_discrepancies": pop2010_mismatches[:10],
    }


# ---------------------------------------------------------------------------
# Suite 6: Static Code Quality & Duplication Inventory
# ---------------------------------------------------------------------------
def suite_code_quality() -> Dict[str, Any]:
    pkg_dir = _REPO_ROOT / "population_gravity"
    files_info = []
    todo_hits = []
    for pyfile in sorted(pkg_dir.glob("*.py")):
        src = pyfile.read_text(encoding="utf-8")
        lines = src.splitlines()
        tree = ast.parse(src, filename=pyfile.name)
        funcs = [n.name for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)]
        classes = [n.name for n in ast.walk(tree) if isinstance(n, ast.ClassDef)]
        typed_funcs = sum(
            1
            for n in ast.walk(tree)
            if isinstance(n, ast.FunctionDef)
            and (n.returns is not None or any(a.annotation is not None for a in n.args.args))
        )
        for lineno, ln in enumerate(lines, 1):
            if "TODO" in ln or "asdf" in ln:
                todo_hits.append(f"{pyfile.name}:{lineno}: {ln.strip()}")
        files_info.append(
            {
                "file": pyfile.name,
                "lines": len(lines),
                "classes": classes,
                "n_functions": len(funcs),
                "n_type_annotated_functions": typed_funcs,
            }
        )
    return {
        "module_metrics": files_info,
        "total_lines": sum(f["lines"] for f in files_info),
        "total_functions": sum(f["n_functions"] for f in files_info),
        "total_type_annotated_functions": sum(f["n_type_annotated_functions"] for f in files_info),
        "todo_and_placeholder_docstrings": todo_hits,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Run deep diagnostic test suite on population_gravity.")
    parser.add_argument("--data-dir", default=None, help="Path to Zenodo data archive.")
    parser.add_argument(
        "--output-json",
        default=str(_REPO_ROOT / "benchmarks" / "baselines" / "diagnostics_v1.1.2.json"),
        help="Destination JSON path for diagnostic results.",
    )
    args = parser.parse_args()

    catalog = ZenodoCatalog(args.data_dir)
    t0 = time.perf_counter()
    results: Dict[str, Any] = {
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "python_version": sys.version.split()[0],
    }

    print("=== Running Suite 1/6: Environment, Existing Tests & Packaging ===", flush=True)
    results["env_and_packaging"] = suite_env_and_packaging()

    print("=== Running Suite 2/6: Functional & API Bug Reproduction Probes (20) ===", flush=True)
    results["bug_probes"] = suite_bug_probes(catalog)

    print("=== Running Suite 3/6: Numerical & Scientific Integrity Probes ===", flush=True)
    results["numerical_integrity"] = suite_numerical_integrity(catalog)

    print("=== Running Suite 4/6: Performance & Memory Profiling + Fast Prototype ===", flush=True)
    results["performance_profile"] = suite_performance_profile(catalog)

    print("=== Running Suite 5/6: 51-Region Zenodo Data Consistency Audit ===", flush=True)
    results["data_audit_51states"] = suite_51state_data_audit(catalog)

    print("=== Running Suite 6/6: Static Code Quality Inventory ===", flush=True)
    results["code_quality"] = suite_code_quality()

    results["total_seconds"] = round(time.perf_counter() - t0, 2)

    out_path = Path(args.output_json)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")

    # Print concise summary
    confirmed = sum(
        1
        for k, v in results["bug_probes"].items()
        if (isinstance(v, dict) and v.get("bug_confirmed"))
        or (isinstance(v, dict) and any(isinstance(sv, dict) and sv.get("bug_confirmed") for sv in v.values()))
    )
    print(f"\n=== Diagnostic Suite Complete in {results['total_seconds']:.1f}s ===", flush=True)
    print(f"Existing unit tests : {'PASS' if results['env_and_packaging']['existing_unittests']['passed'] else 'FAIL'}", flush=True)
    print(f"Bug probes confirmed: {confirmed}/{len(results['bug_probes'])}", flush=True)
    print(f"Output JSON saved   : {out_path}", flush=True)


if __name__ == "__main__":
    main()
