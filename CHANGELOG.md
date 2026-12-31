# Changelog

All notable changes to `population_gravity` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [1.4.0] - 2026-12-31

### Added
- Documentation site at <https://immm-sfa.github.io/population_gravity/>, built with Zensical and deployed by GitHub Actions (`.github/workflows/docs.yml`). It covers inputs, parameters, outputs, calibration, multi-decade runs, benchmark results, the sensitivity analysis and a generated API reference.
- `[docs]` optional dependency extra.
- Accuracy results for all 51 regions with v1.4.0 on current libraries (`benchmarks/baselines/ssp3_all51_v1.4.0.csv`). The recorded v1.1.2 and v1.2.0 baselines come from older libraries and are too strict to compare against on a newer setup.
- `scripts/build_docs_data.py`, which rebuilds the data behind the site's map and charts.
- `population_gravity/tests/test_docs.py`, which checks that public functions have docstrings and type hints, and that documented parameters match their signatures.

### Changed
- **YAML settings that were ignored now take effect.** If your YAML files set any of the options listed under Fixed, check their values before you upgrade.
- `Model` and `ReadConfig` arguments that had built-in defaults now default to `None` in the signature. The effective defaults are the same and are listed in the `Model` docstring.
- Rewrote public docstrings in NumPy style with every parameter, return value and exception described, and made public type hints more specific.
- Shortened `README.md`, which now links to the documentation site for details, and corrected the coverage badge to use the `main` branch.
- `benchmarks/run_diagnostics.py` writes to `benchmarks/runs/diagnostics.json` by default, so it no longer overwrites the recorded v1.1.2 baseline.

### Fixed
- **Neighbor mosaics:** `data_prep.mosaic_neighbors`, `downscale_utilities.mosaic` and `downscale_utilities.mosaic_memory` returned grids of zeros with `rasterio` 1.3.11 and later when nodata was float32's lowest value, as in the published archive. This broke multi-decade runs for every state that has neighbors. The benchmark scripts and the pipeline notebook had the same problem.
- **YAML configuration:** values were ignored for arguments with a built-in default: `kernel_distance_meters`, `legacy_compat`, `optimizer_method`, `run_number`, `output_total`, `compress_csv`, and every `write_*`, `brute_*` and `pass_*` option. The order is now keyword argument, then YAML file, then built-in default.
- **Sensitivity analysis notebook:** corrected statements that did not match the saved results, including 2010 baseline values, the direction of the effect of `beta_urban` on clustering, and how factor importance changes over the century. No results, tables or figures changed.
- Links in `docs/DIAGNOSTIC_REPORT.md` that pointed to local files.

## [1.3.0] - 2026-12-16

### Added
- **Global Sensitivity Analysis Subpackage (`population_gravity.sa`):**
  - Added reusable parallel GSA package (`__init__.py`, `__main__.py`, `problem.py`, `engine.py`, `metrics.py`, `runner.py`, `plotting.py`) supporting CLI execution (`python -m population_gravity.sa ...`) and Python APIs (`run_state_gsa`, `run_multi_state_gsa`, `load_state_results`).
  - Implemented 9-factor Saltelli/Sobol (`S1`, `S2`, `ST`, `H3+`, bootstrap 95% CIs, sub-sample convergence), Morris elementary effects, SALib 1.5/1.6-compatible Borgonovo delta, 10 spatial distribution metric families (23 scalar metrics per decade), streaming 1 km spatial ensemble uncertainty maps & Lorenz/Zipf envelopes, 5/10 km tile-level vectorized Jansen Sobol maps, and Spatial PCA (EOF1–EOF5) generalized multivariate Sobol indices.
  - Added mathematically exact v2 GSA accelerator (`population_gravity/sa/engine.py`) with dynamic active-population bounding-box cropping, cached 100 km kernels with exact `beta > 0` truncation, and Parseval-bounded `rfft2` (`5.2×–11.85×` speedup across 8 target U.S. states).
- **Interactive Notebooks & GSA Documentation:**
  - Added end-to-end pipeline notebook [`notebooks/full_population_pipeline.ipynb`](https://github.com/IMMM-SFA/population_gravity/blob/main/notebooks/full_population_pipeline.ipynb) covering historical calibration (`2000 → 2010`), single-step suitability inspection (`2010 → 2020`), and multi-decade projections (`2020 → 2100`) with neighbor mosaicking.
  - Added multi-state Global Sensitivity Analysis walkthrough notebook [`notebooks/global_sensitivity_analysis.ipynb`](https://github.com/IMMM-SFA/population_gravity/blob/main/notebooks/global_sensitivity_analysis.ipynb), technical walkthrough [`docs/GLOBAL_SENSITIVITY_ANALYSIS_WALKTHROUGH.md`](https://github.com/IMMM-SFA/population_gravity/blob/main/docs/GLOBAL_SENSITIVITY_ANALYSIS_WALKTHROUGH.md), and showcase figures under `docs/figures/`.
- **Test Coverage:**
  - Added 6 GSA unit and integration tests in `population_gravity/tests/test_sensitivity.py` (20 total tests passing).

### Changed
- Added `[sa]` optional dependency extra in `pyproject.toml` (`SALib`, `matplotlib`, `seaborn`, `pyarrow`, `tqdm`, `ipykernel`, `jupyter`, `nbconvert`).
- Expanded `.github/workflows/build.yml` CI matrix to Python `3.11`, `3.12`, and `3.13` with `pip install -e ".[dev,sa]"`.
- Updated `.gitignore` to ignore generated notebook outputs (`notebooks/pipeline_outputs/`, `notebooks/sa_outputs/`) and `.plans/`.
- Updated `README.md` with `[sa]` installation instructions, `population_gravity.sa` usage, and notebook links.

## [1.2.0] - 2026-12-12

### Added
- **SSP3 Reproducibility Benchmark & Diagnostic Suite (`benchmarks/`):**
  - Added full benchmark harness (`catalog.py`, `mosaic_helper.py`, `metrics.py`, `_worker.py`, `run_ssp3_benchmark.py`, `compare_benchmarks.py`, `run_diagnostics.py`) against the Zoraghein & O'Neill (2020) Zenodo archive (DOI: `10.5281/zenodo.3756179`).
  - Recorded version-controlled baselines: untouched `v1.1.2` Tier 1 ledger (`ssp3_baseline_v1.1.2.{json,csv}`), `v1.1.2` vs `v1.2.0` diagnostic telemetry (`diagnostics_v1.1.2.json`, `diagnostics_v1.2.0.json`), and full 51-region national `v1.2.0` SSP3 sweep (`ssp3_all51_v1.2.0.{json,csv}`, 459 steps / 1,377 rasters).
  - Added forensic report and remediation summary in [`docs/DIAGNOSTIC_REPORT.md`](https://github.com/IMMM-SFA/population_gravity/blob/main/docs/DIAGNOSTIC_REPORT.md).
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

[Unreleased]: https://github.com/IMMM-SFA/population_gravity/compare/v1.4.0...HEAD
[1.4.0]: https://github.com/IMMM-SFA/population_gravity/compare/v1.3.0...v1.4.0
[1.3.0]: https://github.com/IMMM-SFA/population_gravity/compare/v1.2.0...v1.3.0
[1.2.0]: https://github.com/IMMM-SFA/population_gravity/compare/v1.1.1...v1.2.0
[1.1.1]: https://github.com/IMMM-SFA/population_gravity/compare/v1.1.0...v1.1.1
[1.1.0]: https://github.com/IMMM-SFA/population_gravity/compare/v1.0.4...v1.1.0
[1.0.4]: https://github.com/IMMM-SFA/population_gravity/compare/v1.0.3...v1.0.4
[1.0.3]: https://github.com/IMMM-SFA/population_gravity/compare/v1.0.2...v1.0.3
[1.0.2]: https://github.com/IMMM-SFA/population_gravity/compare/v1.0.1...v1.0.2
[1.0.1]: https://github.com/IMMM-SFA/population_gravity/releases/tag/v1.0.1
