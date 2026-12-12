# Changelog

All notable changes to `population_gravity` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [1.2.0] - 2026-12-12

### Added
- **SSP3 Reproducibility Benchmark & Diagnostic Suite (`benchmarks/`):**
  - Added full benchmark harness (`catalog.py`, `mosaic_helper.py`, `metrics.py`, `_worker.py`, `run_ssp3_benchmark.py`, `compare_benchmarks.py`, `run_diagnostics.py`) against the Zoraghein & O'Neill (2020) Zenodo archive (DOI: `10.5281/zenodo.3756179`).
  - Recorded version-controlled baselines: untouched `v1.1.2` Tier 1 ledger (`ssp3_baseline_v1.1.2.{json,csv}`), `v1.1.2` vs `v1.2.0` diagnostic telemetry (`diagnostics_v1.1.2.json`, `diagnostics_v1.2.0.json`), and full 51-region national `v1.2.0` SSP3 sweep (`ssp3_all51_v1.2.0.{json,csv}`, 459 steps / 1,377 rasters).
  - Added forensic report and remediation summary in [`docs/DIAGNOSTIC_REPORT.md`](docs/DIAGNOSTIC_REPORT.md).
- **Fast Exact Hybrid-FFT Gravity Engine (`downscale_utilities.py`):**
  - Added `build_regular_grid_kernel()` for analytic regular-grid Euclidean disk kernels (eliminating coordinate CSV loading, multi-million-row MultiIndex tables, and `cKDTree` construction).
  - Added `compute_suitability_2d()` combining 2D `scipy.signal.fftconvolve` with sparse exact outlier scatter-add, binary neighbor-support masking, and focal noise-floor exact recomputation (**4.6×–9.5× faster end-to-end**, **-21 to -370 MB RSS**, zero regressions across 354/354 Tier 1 rows).
  - Added shared `allocate_population()` deduplicating projection and calibration allocation with a vectorized decline loop and explicit zero-change, total-depopulation, and zero-suitability guards.
- **Opt-In v2 Scientific Mode (`legacy_compat` switch):**
  - Added `legacy_compat: bool = True` (default preserves exact v1.x / 2020 publication reproduction), `pop_min_threshold`, and `optimizer_method` options on `ReadConfig` / `Model`.
  - When `legacy_compat=False`, outputs write `nodata` cleanly outside `within_indices` (eliminating mask-value leakage onto neighbor borders), enforce `pop_min_threshold` (default `1e-2`) to prevent `alpha < 0` microscopic dust blowups, and evaluate `alpha == 0` strictly on populated cells.
- **Packaging, Metadata & Test Coverage:**
  - Added PEP 621 `pyproject.toml` with SPDX license `"BSD-2-Clause"`, exposed `population_gravity.__version__`, and added context-manager support (`with Model(...) as m:`).
  - Added 10 comprehensive regression tests in `population_gravity/tests/test_diagnostics_and_fixes.py` (14 total tests passing with zero package warnings).

### Changed
- Made `grid_coordinates_file` optional in `ReadConfig` / `Model` (coordinates are inferred from the template raster's affine transform when omitted) and lazily cached heavy template/index properties.
- Replaced `setup.py` dependency definitions with a minimal PEP 621 shim backed by `pyproject.toml`; updated `requires-python` to PEP 440-compliant `>=3.10`; removed unused `xarray` and legacy `PyYAML~=5.4.1` / `pathos` dependencies.
- Upgraded `.github/workflows/build.yml` to `actions/checkout@v4`, `actions/setup-python@v5`, Ubuntu-only Python `3.11` & `3.12` matrix, `pip install -e ".[dev]"`, and `pytest --cov`.
- Updated `test_projection_outputs.py` to use `importlib.resources`, clean up temporary directories, and compare float32 outputs with `np.testing.assert_allclose(..., rtol=1e-6, atol=1e-4)` for cross-NumPy 1.x/2.x ULP consistency.
- Updated `README.md` and `population_gravity/example.py` to reflect current APIs and remove stale kwargs / hardcoded paths.

### Fixed
- **Logger (`logger.py`):** Scoped logging to `logging.getLogger("population_gravity")` with instance-owned handler cleanup; stopped mutating the root logger and calling global `logging.shutdown()`.
- **Config & YAML (`read_config.py`, `main.py`):** Switched to `yaml.safe_load()` with one-time parsing and full key resolution; fixed `validate_directory` boolean precedence bug; caught `(TypeError, ValueError)` in `validate_float` / `validate_int`; guarded `None` parameters; fixed `Model`/`Logger` `super().__init__()` MRO; closed raster handles cleanly on init.
- **Calibration (`downscale_calibrate.py`, `main.py`):** Unblocked end-to-end `Model.calibrate()` and returned `(alpha_urban, alpha_rural, beta_urban, beta_rural)`; sanitized nodata `< 0 → 0`; fixed float32/float64 lookup mismatch and `cablibration` filename typo; removed conflicting `tol`/`ftol` in SLSQP; handled zero-population settings (e.g., DC rural).
- **Mosaicking & Utilities (`data_prep.py`, `downscale_utilities.py`):** Repaired broken `construct_file_list`, `mosaic_neighbors`, and `mask_raster_memory` signatures; replaced deprecated `pkg_resources` with `importlib.resources`; added `alaska`/`hawaii` safe handling and `ExitStack` handle closing; fixed `MemoryFile` lifetime via `weakref.finalize`; stripped untiled `blockxsize` for GDAL/`rasterio>=1.5`; fixed `raster_to_csv(..., export_value_only=False)` alignment; fixed `vaild_coordinates_csv` and `df_indicies` typos with backwards-compatible aliases; removed deprecated pandas `inplace=True` calls.
- **Cross-NumPy Determinism (`downscale_utilities.py`):** Evaluated legacy `power()` in float64 prior to float32 cast so float32 overflow behavior is deterministic across NumPy 1.x and 2.x.

## [1.1.1] - 2021-06-14

### Changed
- Dependency version adjustments to enable use on the CUBE (and subsequent lower-bound dependency updates on `main` ahead of `v1.2.0`).

## [1.1.0] - 2021-06-14

### Changed
- Simplified options for sensitivity analysis.
- Increased acceptable limits for key parameter envelopes.
- Updated to run a larger kernel density window.
- Processed one time step per state at a time so neighbor mosaics can be created between steps.
- Migrated CI from Travis-CI to GitHub Actions.

## [1.0.4] - 2020-10-20

### Added
- Exposed additional first- and second-pass optimization options to users.

### Fixed
- Fixed bug in calibration module for urban calculation.

## [1.0.3] - 2020-10-15

### Changed
- Updated default beta upper bound for calibration.

## [1.0.2] - 2020-08-29

### Fixed
- Corrected package version in distribution metadata.

## [1.0.1] - 2020-08-28

### Fixed
- Installation bug fixes in `setup.py`.

[Unreleased]: https://github.com/IMMM-SFA/population_gravity/compare/v1.2.0...HEAD
[1.2.0]: https://github.com/IMMM-SFA/population_gravity/compare/v1.1.1...v1.2.0
[1.1.1]: https://github.com/IMMM-SFA/population_gravity/compare/v1.1.0...v1.1.1
[1.1.0]: https://github.com/IMMM-SFA/population_gravity/compare/v1.0.4...v1.1.0
[1.0.4]: https://github.com/IMMM-SFA/population_gravity/compare/v1.0.3...v1.0.4
[1.0.3]: https://github.com/IMMM-SFA/population_gravity/compare/v1.0.2...v1.0.3
[1.0.2]: https://github.com/IMMM-SFA/population_gravity/compare/v1.0.1...v1.0.2
[1.0.1]: https://github.com/IMMM-SFA/population_gravity/releases/tag/v1.0.1
