# `population_gravity` — SSP3 Reproducibility Benchmark & Deep Diagnostic Report

!!! note

    This is the original audit, kept as a record. [Benchmark results](validation/benchmarks.md) has a shorter summary.

**Baseline Version:** `population_gravity` v1.1.2 (`HEAD` commit `ddbe7dc`, untouched)  
**Environment:** Python 3.11.7 (`py3.11.7_pop`) | `rasterio 1.3.9` | `numpy 1.26.4` | `pandas 2.2.0` | `scipy 1.12.0` | `pathos 0.3.2` | `PyYAML 6.0.1`  
**Reference Archive:** Zoraghein & O'Neill (2020), Zenodo DOI `10.5281/zenodo.3756179` (all 51 regions: 50 US states + DC)  
**Machine-Readable Ledgers:**
- SSP3 Baseline Ledger: [ssp3_baseline_v1.1.2.json](https://github.com/IMMM-SFA/population_gravity/blob/main/benchmarks/baselines/ssp3_baseline_v1.1.2.json) | [ssp3_baseline_v1.1.2.csv](https://github.com/IMMM-SFA/population_gravity/blob/main/benchmarks/baselines/ssp3_baseline_v1.1.2.csv)
- Deep Diagnostic Telemetry: [diagnostics_v1.1.2.json](https://github.com/IMMM-SFA/population_gravity/blob/main/benchmarks/baselines/diagnostics_v1.1.2.json)

---

## Executive Summary

### 1. Can the current untouched model reproduce Zoraghein & O'Neill (2020) SSP3 outputs?
**Yes — down to `float32` precision (and often bit-for-bit `0.00e+00`)**, provided three exact conventions of the original published workflow are followed:
1. **Target-year parameters:** Each decade transition $t{-}10 \to t$ must use the **`Year == t`** row from `*_SSP3_params.csv` (not `Year == t-10` as written in `quickstarter.ipynb`).
2. **Neighbor mosaicking for `2030..2100`:** While 2010 input GeoTIFFs bake in a 100 km buffer of neighboring states' populations, 2020–2100 outputs cover only the target state. Reproducing 2030–2100 requires mosaicking target + surrounding states' `t-10` rasters (with target state on top and remaining neighbors in alphabetical last-writer-wins order) and clipping to the target state's bounding box.
3. **Archive filename conventions:** The 11 multi-word regions (e.g., `district_of_columbia`, `new_york`, `west_virginia`) use **spaces** in filenames (`new york_coordinates.csv`) inside underscore-named directories (`new_york/`).

Under those conventions, the untouched v1.1.2 `Model.downscale()` achieved:
- **Single-step 2010→2020 across all Tier 1 states (including California's 409,383 cells / 37.2M people):** `max_abs_err <= 2.44e-04`, `MAE <= 1.52e-06`, `R² = 1.000000`.
- **Teacher-forced 2020→2100 (6 Tier 1 states, 54 steps):** `max_abs_err <= 2.44e-04` on DC, RI, DE, and HI across all 9 decades; `<= 0.34` (`MAE <= 1.66e-04`) on VT and WV due purely to overlapping border mask-leakage merge ordering.
- **Standalone 90-year closed-loop (`hawaii`, 2010→2100):** `max_abs_err <= 1.22e-04`, `MAE <= 1.07e-08` through 2100.
- **CONUS 6-state closed-loop border cluster (`new_england`, 2010→2100):** All 6 states' Urban projections remained within `max_abs_err <= 9.77e-04` in 2100 (`0.00e+00` on RI; `1.53e-05` on Maine with 100% model-generated neighbors). However, **Rural projections exhibited exponential multi-decade chaotic error amplification** (up to `max_abs_err = 62.6` in Vermont 2100, `28.7` in Connecticut, `2.67` in Maine) caused by `Alpha_Rural = -2.0` amplifying `1e-6` perturbations on near-zero cells.
- **Historical 2000→2010 Calibration Objective:** While `Model.calibrate()` itself crashes on initialization, calling `utils.pop_min_function()` directly at the published `(Alpha, Beta)` reproduces the published `Rural_Value` and `Urban_Value` L1 objectives to **`1e-13 – 5e-11` relative error** across DC, RI, DE, and VT.

### 2. Deep Diagnostic Verdict
Across **20 targeted bug probes**, **18 confirmed live defects** in the untouched v1.1.2 codebase, alongside severe numerical pathologies across 48/51 states and 12×–450× performance headroom:

| Priority | Category | Headline Issues |
|---|---|---|
| **P0** | Critical Bugs & Broken Features | `Model.calibrate()` crashes before running; `data_prep.py` completely broken (`TypeError`/`IndexError`); YAML config crashes on PyYAML 6+; `validate_directory()` parentheses bug; `raster_to_csv(export_value_only=False)` crashes; `Logger.close_logger()` kills global logging; `MemoryFile` closed before return; 1D index wrap-around bug; `tot_suitability == 0` / `new_tot_suitability == 0` NaN traps. |
| **P1** | Scientific & Numerical Integrity | **48/51 states** hit `pop ** alpha > 1e6` under `alpha < 0` (**21/51 exceed `1e18`**, peaking at `1.04e+71` in California 2030!); `array_to_raster()` leaks 45–32,691 raw suitability mask pixels (`0..1`) outside `within_indices` in every GeoTIFF; `negative_mod` collapses urban support (VT `22,205 → 931` cells on a 1.3% drop); `alpha == 0` weights empty/ocean cells as `1.0` via IEEE-754 `NaN**0 = 1`. |
| **P2** | Performance & Memory Scaling | Replacing `coordinates.csv` + `all_index_retriever` + `cKDTree` with an analytic regular-grid kernel cuts setup by **8×–13×** and eliminates ~1 GB RAM on Hawaii. Replacing `pathos.multiprocessing` with a verified **hybrid 2D `fftconvolve` + sparse exact outlier scatter-add** speeds up suitability by **12×–71×** (and **~450× on California**: `16.9s → 0.038s`) with `<= 4.9e-8` relative error and zero pool leaks. |
| **P3** | Architecture, Packaging & CI | Invalid PEP 440 `python_requires='>=3.6.*'`; unused `xarray` dependency; `PyYAML~=5.4.1` pin; deprecated `pkg_resources` in 2 modules; 71 MB of uncommitted-compression binary test fixtures; 0/77 type-annotated functions; duplicated core math; stale GitHub Actions (`checkout@v1`, Python 3.9, `setup.py install`). |

---

## 1. SSP3 Benchmark Results (Untouched v1.1.2 Baseline)

### 1.1 Suite-Level Summary (118 Steps, 354 Evaluated Rasters)

| Suite | States | Steps | Worst `max_abs_err` | Worst `MAE` | Worst Mass Err | Step Compute (s) | Peak RSS (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `teacher_forced` (2020–2100) | 6 | 54 | `3.396e-01` | `1.663e-04` | `0.130` | `69.4` | `996` |
| `closed_loop_hawaii` (2010–2100) | 1 | 9 | `1.221e-04` | `1.067e-08` | `0.130` | `26.7` | `1002` |
| `closed_loop_new_england` (2010–2100) | 6 | 54 | `6.256e+01` | `9.614e-02` | `0.384` | `69.0` | `248` |
| `scale_2020` (`california` 2010→2020) | 1 | 1 | `2.441e-04` | `2.908e-09` | `1.826` | `16.9` | `469` |

### 1.2 Per-State Breakdown (`teacher_forced`, `closed_loop_hawaii`, `scale_2020`)

| Suite | State | Setting | Decades | Worst `max_abs` | Worst `MAE` | Worst `rel_L1` | Min `R²` | Leaked Mask Cells (Sum) | Avg s/Step | Peak RSS (MB) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `teacher_forced` | `district_of_columbia` | urban | 9 | `2.44e-04` | `1.52e-06` | `3.77e-10` | `1.000000` | `45 (40.3)` | `0.23` | `141` |
| `teacher_forced` | `district_of_columbia` | rural | 9 | `0.00e+00` | `0.00e+00` | `0.00e+00` | `1.000000` | `45 (40.3)` | `0.23` | `141` |
| `teacher_forced` | `rhode_island` | urban | 9 | `1.91e-06` | `2.87e-09` | `8.31e-12` | `1.000000` | `377 (361.0)` | `0.33` | `153` |
| `teacher_forced` | `rhode_island` | rural | 9 | `1.91e-06` | `7.07e-10` | `2.05e-11` | `1.000000` | `377 (361.0)` | `0.33` | `153` |
| `teacher_forced` | `delaware` | urban | 9 | `2.44e-04` | `4.99e-08` | `2.83e-10` | `1.000000` | `341 (307.5)` | `0.42` | `167` |
| `teacher_forced` | `delaware` | rural | 9 | `7.63e-06` | `3.10e-09` | `1.05e-10` | `1.000000` | `341 (307.5)` | `0.42` | `167` |
| `teacher_forced` | `hawaii` | urban | 9 | `6.10e-05` | `6.54e-09` | `8.13e-11` | `1.000000` | `1,092 (1,025.3)` | `2.95` | `996` |
| `teacher_forced` | `hawaii` | rural | 9 | `3.81e-06` | `2.88e-10` | `3.15e-11` | `1.000000` | `1,092 (1,025.3)` | `2.95` | `996` |
| `teacher_forced` | `vermont` | urban | 9 | `1.83e-04` | `1.85e-08` | `1.88e-09` | `1.000000` | `536 (487.8)` | `1.11` | `187` |
| `teacher_forced` | `vermont` | rural | 9 | `3.40e-01` | `1.66e-04` | `1.39e-05` | `1.000000` | `536 (487.8)` | `1.11` | `187` |
| `teacher_forced` | `west_virginia` | urban | 9 | `8.71e-02` | `3.86e-06` | `2.83e-07` | `1.000000` | `1,235 (1,083.6)` | `2.67` | `238` |
| `teacher_forced` | `west_virginia` | rural | 9 | `1.63e-01` | `1.31e-05` | `1.70e-06` | `1.000000` | `1,235 (1,083.6)` | `2.67` | `238` |
| `closed_loop_hawaii` | `hawaii` | urban | 9 | `6.10e-05` | `6.55e-09` | `8.13e-11` | `1.000000` | `1,092 (1,025.3)` | `2.96` | `1002` |
| `closed_loop_hawaii` | `hawaii` | rural | 9 | `7.63e-06` | `4.25e-09` | `5.00e-10` | `1.000000` | `1,092 (1,025.3)` | `2.96` | `1002` |
| `scale_2020` | `california` | urban | 1 | `2.44e-04` | `2.74e-09` | `3.03e-11` | `1.000000` | `3,187 (2,661.0)` | `16.86` | `469` |
| `scale_2020` | `california` | rural | 1 | `9.09e-13` | `8.58e-18` | `1.47e-18` | `1.000000` | `3,187 (2,661.0)` | `16.86` | `469` |

### 1.3 CONUS Border Cluster Closed-Loop (`closed_loop_new_england`, 2010→2100)

All 6 New England states (`CT`, `ME`, `MA`, `NH`, `RI`, `VT`) were chained closed-loop across 9 decades (with `NY`/`NJ`/`PA` as fixed Zenodo western boundary states; **`maine` has zero external neighbors within 100 km**):

| State | External 100 km Ref Neighbors | Urban Worst `max_abs` (2020–2100) | Urban 2100 `max_abs` | Rural Worst `max_abs` (2020–2100) | Rural 2100 `MAE` | Rural Min `R²` |
|---|---:|---:|---:|---:|---:|---:|
| `connecticut` | 3 (`NJ`, `NY`, `PA`) | `2.19e-04` | `1.22e-04` | `28.65` | `9.61e-02` | `0.999273` |
| `maine` | **0 (100% closed-loop)** | `1.53e-05` | `1.53e-05` | `2.67` | `8.15e-04` | `0.999999` |
| `massachusetts` | 1 (`NY`) | `2.65e-02` | `9.77e-04` | `0.83` | `2.46e-04` | `1.000000` |
| `new_hampshire` | 1 (`NY`) | `1.02e-01` | `4.88e-04` | `2.30` | `3.97e-03` | `0.999998` |
| `rhode_island` | 1 (`NY`) | `3.81e-06` | `0.00e+00` | `1.20` | `9.77e-03` | `0.999999` |
| `vermont` | 1 (`NY`) | `2.59e-04` | `2.59e-04` | `62.56` | `6.38e-02` | `0.998351` |

> **Key Scientific Finding:** Even in 100%-closed-loop `maine`, Rural `max_abs_err` started at a single float32 ULP (`3.81e-06` in 2020 and 2030) and grew exponentially after `Alpha_Rural` reached `-2.0` (`7.6e-6 → 2.0e-4 → 7.2e-4 → 3.1e-3 → 6.1e-2 → 2.67` in 2100) — a **~700,000× Lyapunov amplification** of float32 rounding noise caused by $p^{-2}$ singularity near $p \to 0^+$ (see P1.1 below).

### 1.4 Historical Calibration Objective Verification (2000→2010)

| State | `Model.calibrate()` (README Ex. 3) | Published `Rural_Value` | `pop_min_function` Rel. Diff (Rural) | Published `Urban_Value` | `pop_min_function` Rel. Diff (Urban) |
|---|---|---:|---:|---:|---:|
| `district_of_columbia` | **CRASH (`ValueError` / `TypeError`)** | `0.00` | `0.0` (exact) | `48,863.05` | `1.26e-11` |
| `rhode_island` | *(same crash)* | `33,571.74` | `2.27e-13` | `104,690.23` | `4.53e-13` |
| `delaware` | *(same crash)* | `75,749.11` | `7.87e-12` | `233,876.36` | `5.00e-11` |
| `vermont` | *(same crash)* | `99,192.43` | `8.24e-13` | `56,050.78` | `4.71e-12` |

---

## 2. Prioritized Remediation Roadmap

### P0 — Critical Bugs & Broken Functionality (Fix Immediately)

All 10 items below were live-reproduced by [run_diagnostics.py](https://github.com/IMMM-SFA/population_gravity/blob/main/benchmarks/run_diagnostics.py) (18/20 probes confirmed).

1. **`Model.calibrate()` cannot be instantiated or executed** ([read_config.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/read_config.py#L263-L355), [main.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/main.py#L208-L242), [downscale_calibrate.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/downscale_calibrate.py#L64))
   - Calling `Model(...)` as documented in [README.md](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/README.md#L155-L190) Example 3 crashes immediately in `ReadConfig.process_df_projected()` (`ValueError: Invalid file path or buffer object type: <class 'NoneType'>`) because `projected_population_file` is `None`.
   - Even if a dummy `projected_population_file` is provided, `Model.initialize()` crashes logging `self.alpha_urban` (`TypeError: '>=' not supported between instances of 'NoneType' and 'float'`).
   - Additionally, `Model.calibrate()` discards the `(alpha_urban, alpha_rural, beta_urban, beta_rural)` tuple returned by `calib.calibration(self)`, and `downscale_calibrate.py:64` misspells the output file `'{}_{}_cablibration_parameters.csv'`.
   - **Fix:** Gate projection-only validations/logging behind `downscale()` vs. `calibrate()`, return the calibrated parameters from `Model.calibrate()`, sanitize nodata `< 0 → 0` in `calibration()` for consistency with `pop_projection()`, fix the filename typo (or support an explicit `output_file`), and replace the fragile `float32 == float64` DataFrame lookup at line 129 with direct index assignment.

2. **`data_prep.py` is completely non-functional dead code** ([data_prep.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/data_prep.py#L96-L191))
   - `mosaic_neighbors()` calls `construct_file_list(yr, 'urban')` missing 3 required arguments (`TypeError`) and `mask_raster_memory(urban_mosaic, target_window)` missing `metadata` (`TypeError`).
   - `construct_file_list()` calls `construct_file_name(i, prev_step, setting, extension=...)` missing `scenario` and `output_directory` (`TypeError`), and erroneously uses the *target* state's `template_raster` and `one_dimension_indices` to reconstruct *neighboring* states' 1D/2D arrays.
   - `get_state_neighbors('hawaii')` and `get_state_neighbors('alaska')` crash with `IndexError` because neither state exists in `neighboring_states_150km.csv`.
   - **Fix:** Rebuild multi-decade neighbor mosaicking cleanly (modeling on [mosaic_helper.py](https://github.com/IMMM-SFA/population_gravity/blob/main/benchmarks/mosaic_helper.py) with proper `ExitStack` handle closing and Alaska/Hawaii support).

3. **YAML configuration loading is broken on PyYAML >= 6.0 and incomplete** ([read_config.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/read_config.py#L436-L446), [read_config.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/read_config.py#L592-L601))
   - Bare `yaml.load(yml)` raises `TypeError: load() missing 1 required positional argument: 'Loader'` under PyYAML 6.0.1 (and was a security hazard under PyYAML 5).
   - `self.config` re-reads and re-parses the YAML file on every property access, and only reads 5 fields (`output_directory`, `alpha_*`, `beta_*`, `historic_base_year`, `projection_year`) while ignoring file paths, `scenario`, `state_name`, etc.
   - **Fix:** Parse once in `__init__` with `yaml.safe_load()` and unify YAML and keyword-argument loading cleanly.

4. **`ReadConfig.validate_directory()` parentheses bug & brittle validators** ([read_config.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/read_config.py#L509-L573))
   - Line 521 writes `os.path.isdir(directory is False)` instead of `os.path.isdir(directory) is False`, silently returning `None` for nonexistent directories instead of raising `NotADirectoryError` (and causing a downstream `TypeError` in `os.path.join(None, ...)` before `Model.initialize()` can call `make_dir()`).
   - `validate_float()` / `validate_int()` only catch `TypeError`, letting raw `ValueError` escape on bad strings; `scenario=None` / `state_name=None` crash on `.lower()`.
   - **Fix:** Fix the condition, catch `(TypeError, ValueError)`, and auto-create or explicitly validate `output_directory` consistently.

5. **`suitability_estimator()` 1D index wrap-around bug** ([downscale_utilities.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/downscale_utilities.py#L366-L382))
   - Adding 1D `ind_diffs` to `element` without 2D `(row, col)` bounds checking silently wraps negative indices to the bottom of the raster (confirmed: returned `1000.0` instead of `0.0`) and wraps column underflow/overflow into adjacent rows (confirmed: returned `500.0` instead of `0.0`).
   - Safe on Zenodo 100 km inputs only because all 51 states happen to have >= 100-pixel margins, but silently corrupts outputs whenever `kernel_distance_meters` exceeds the raster padding (e.g., 150 km sensitivity runs!).
   - **Fix:** Perform 2D bounded convolution (or explicit `(0 <= r < H) & (0 <= c < W)` masking).

6. **`raster_to_csv(..., export_value_only=False)` crashes with length mismatch** ([downscale_utilities.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/downscale_utilities.py#L298-L306))
   - `grid_coordinates_array` contains all full-raster cells (e.g., 48,399 for DC) while `input_array` contains only `within_indices` (161), raising `ValueError: All arrays must be of the same length`.
   - **Fix:** Slice `grid_coordinates_array[within_indices, :2]` before constructing the DataFrame.

7. **Dangling `MemoryFile` handles and unclosed file descriptors** ([downscale_utilities.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/downscale_utilities.py#L53-L92), [downscale_utilities.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/downscale_utilities.py#L199-L222), [read_config.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/read_config.py#L260))
   - `array_to_raster_memory`, `array2d_to_raster_memory`, `mosaic_memory`, and `mask_raster_memory` exit `with MemoryFile() as memfile:` before returning the opened `DatasetReader` (leaving a dangling handle to an unlinked `/vsimem/` buffer).
   - `mosaic()` leaks every opened input dataset; `ReadConfig.__init__` opens `self.template_raster_object` and never closes it; `ProcessStep` discards the two in-memory rasters returned by `pop_projection()`; `downscale_projection.py` & `pop_min_function` leak `pathos` `ProcessingPool` workers (emitting `ResourceWarning: unclosed running multiprocessing pool` even in the 4-test unit suite!).
   - **Fix:** Use context managers everywhere, return NumPy arrays + raster profiles internally rather than `MemoryFile` datasets, and eliminate `pathos` pools altogether (see P2).

8. **Global root logger hijacking & `logging.shutdown()`** ([logger.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/logger.py#L30-L75))
   - `Logger` attaches handlers to the global root logger and `close_logger()` deletes **all** root handlers (including caller/pytest/notebook handlers) and invokes `logging.shutdown()`.
   - **Fix:** Use a package-scoped logger `logging.getLogger("population_gravity")`, remove only handlers created by that `Model` instance, and never call `logging.shutdown()`.

9. **Division-by-zero & infinite-loop/NaN hazards in allocation & decline loop** ([downscale_projection.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/downscale_projection.py#L156-L177), [downscale_utilities.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/downscale_utilities.py#L530-L547))
   - `tot_suitability == 0` yields all-`NaN` population estimates; `new_tot_suitability == 0` inside the `negative_mod` `while` loop produces `NaN`s (or stalls if `pop_t2 <= 0`).
   - **Fix:** Guard `pop_change == 0` (early return `pop_first_year.copy()`), handle `pop_t2 <= 0` (set all cells to 0), validate `tot_suitability > 0` and `new_tot_suitability > 0` with an explicit fallback and iteration cap.

10. **Broken `example.py` and out-of-sync `README.md`** ([example.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/example.py#L62-L63), [README.md](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/README.md#L73))
    - `example.py` passes removed kwargs `projection_end_year` and `time_step` to `Model.__init__`, and hardcodes author-specific paths (`/Users/d3y010/...`).

---

### P1 — Scientific & Numerical Integrity (Requires `legacy_compat` Design Decision)

> **Crucial Architectural Recommendation:** Several of the issues below are **baked into the published Zoraghein & O'Neill (2020) outputs**. Fixing them will intentionally change model outputs relative to the 2020 Zenodo archive. We recommend introducing an explicit mode switch (e.g., `legacy_compat: bool = False` or versioned model profiles `v1_legacy` vs `v2`) so the package can both **reproduce the 2020 publication on demand** and **fix these numerical defects for modern research**.

1. **Catastrophic negative-`alpha` blowup on microscopic positive populations (`48/51` states affected)**
   - Under `negative_mod`, cells can retain sub-human float32 residuals ($10^{-45}$ to $10^{-11}$ people). When the next decade uses $\alpha < 0$ (all 51 states reach $\alpha_{\text{rural}} = -2.0$ in SSP3), computing $p^\alpha$ produces astronomical weights while $p = 0$ produces `0.0` — a discontinuous jump from $0$ to $10^{71}$!
   - **51-state SSP3 scan results:** **48/51 states** exceed $10^6$, **39/51** exceed $10^{12}$, and **21/51** exceed $10^{18}$:
     - `california` (2020→2030, $\alpha = -1.894$): $p_{\min} = 3.27 \times 10^{-38} \implies p^\alpha = \mathbf{1.04 \times 10^{71}}$ (overflows `float32` to `inf → 0`, remains finite in `float64`!)
     - `michigan` (2020→2030, $\alpha = -2.0$): $p_{\min} = 1.09 \times 10^{-27} \implies p^\alpha = \mathbf{8.40 \times 10^{53}}$
     - `arizona` (2020→2030, $\alpha = -0.873$): $p_{\min} = 1.40 \times 10^{-45} \implies p^\alpha = \mathbf{1.47 \times 10^{39}}$
     - `florida` (2040→2050, $\alpha = -2.0$): $p_{\min} = 5.67 \times 10^{-19} \implies p^\alpha = \mathbf{3.11 \times 10^{36}}$
     - `nevada` (2050→2060, $\alpha = -2.0$): $p_{\min} = 1.77 \times 10^{-18} \implies p^\alpha = \mathbf{3.19 \times 10^{35}}$ (`555,508` cell-decades $< 10^{-6}$)
   - This single pathology directly causes the **62.6-person closed-loop divergence in Vermont 2100 Rural** (Section 1.3) and breaks naive FFT acceleration.
   - **Recommended v2 fix:** Apply a physically meaningful population floor/threshold (e.g., `pop < pop_min_threshold` such as `1.0` or `1e-2` person treated as uninhabited, or smooth $(p + \epsilon)^\alpha$ with $\epsilon = 1.0$) and zero sub-threshold residuals after decline iterations.

2. **`array_to_raster()` template mask-value leakage outside `within_indices` (all 51 states)** ([downscale_utilities.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/downscale_utilities.py#L135-L144))
   - `array_to_raster()` copies `historical_suitability_raster` and overwrites only `within_indices`. Because every state's mask raster has `45` (DC) to `32,691` (Alaska) valid non-nodata pixels *outside* `within_indices`, **every output population GeoTIFF contains raw suitability mask fractions (`0.0–1.0`) masquerading as population counts** (e.g., `487.8` phantom people in Vermont, `2,661` in California, `3,040` in Maine).
   - When neighboring states are mosaicked for `2030..2100`, overlapping leaked border pixels make results depend on the arbitrary alphabetical merge order (demonstrated on DC 2030: swapping Maryland/Virginia order changed DC Urban error from `0.868` to `0.000`!).
   - **Recommended v2 fix:** Initialize output arrays with `np.full(..., nodata, dtype=np.float32)` instead of copying the mask raster!

3. **Severe sparsity collapse & comment/code mismatch in `negative_mod`** ([downscale_projection.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/downscale_projection.py#L129-L177))
   - On any urban growth followed by mild decline, reciprocating suitability (`1 / suitability`) concentrates decline onto low-suitability fringe cells and zeroes out >95% of urban cells in one decade (e.g., Vermont urban active cells jump `944 → 22,205` in 2020, then collapse to `931` in 2030 on just a `-1.3%` urban decline; Hawaii collapses `14,251 → 813` by 2100).
   - Line 138 comments *"change the mask value of the above cells to 1"* while line 139 actually assigns `cur_points_mask.mean()`.
   - **Recommended v2 review:** Document explicitly; consider whether population decline should instead scale proportionally or use damped inverse suitability.

4. **Implicit `alpha == 0.0` weighting of uninhabited/ocean cells via `pow(NaN, 0.0) == 1.0`** ([downscale_utilities.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/downscale_utilities.py#L384-L391))
   - Replacing `0.0` with `np.nan` before `np.power(pop, alpha)` relies on IEEE-754 `pow(NaN, 0.0) == 1.0`, giving every empty land, ocean, and Canadian border cell within 100 km full distance weight `1.0` whenever `alpha == 0.0` (which occurs in all 51 states in SSP3 2050–2100). Setting `0^0 = 0` changes Vermont 2050 Urban by `max_abs = 48.66` (`MAE = 0.030`).
   - **Recommended fix:** Make `alpha == 0` behavior explicit rather than an accidental IEEE-754 side effect.

5. **Calibration optimizer improvements** ([downscale_calibrate.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/downscale_calibrate.py#L39-L42))
   - `scipy.optimize.minimize(..., method="SLSQP", tol=0.001, options={'eps': 0.01, 'ftol': 0.01})` passes conflicting `tol` and `ftol`, uses coarse finite differences (`eps=0.01`) on a non-smooth L1 objective, and drops precision by storing pass-one grid points in `float32`.
   - On DC Urban calibration, derivative-free `Powell` achieved a lower objective (`48,862.90`) than both `SLSQP` (`48,863.05`) and the published optimum (`48,863.05`).

---

### P2 — Performance & Memory Scaling (12×–450× Verified Speedup Opportunity)

Stage-by-stage profiling from Suite 4 of [diagnostics_v1.1.2.json](https://github.com/IMMM-SFA/population_gravity/blob/main/benchmarks/baselines/diagnostics_v1.1.2.json) (plus California 2020 scale profiling):

| State | Within Cells | Total Raster Cells | Coords CSV (MB) | Untouched `all_index` + `cKDTree` (s) | Analytic Kernel (s) | Kernel Speedup | Untouched `pathos` Suitability (s) | Hybrid FFT Suitability (s) | Suitability Speedup | Max Rel. Diff |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `district_of_columbia` | 161 | 48,399 | `1.84` | `0.041` | `0.0051` | **8.1×** | `0.063` | `0.0051` | **12.4×** | `1.89e-08` |
| `rhode_island` | 2,824 | 81,000 | `3.08` | `0.061` | `0.0060` | **10.2×** | `0.070` | `0.0056` | **12.3×** | `9.40e-09` |
| `vermont` | 24,905 | 169,312 | `6.58` | `0.075` | `0.0066` | **11.2×** | `0.465` | `0.0090` | **51.6×** | `1.85e-08` |
| `west_virginia` | 62,750 | 357,006 | `13.78` | `0.096` | `0.0073` | **13.1×** | `1.191` | `0.0167` | **71.3×** | `4.91e-08` |
| `california` *(2020)* | 409,383 | 1,284,010 | `~50` | *(included in 16.9s)* | *(included)* | — | *~16.9s total step* | **`0.0375`** *(kernel+FFT)* | **~450×** | `float32 exact` |

**Five concrete optimizations that preserve exact numerical equivalence:**
1. **Replace `coordinates.csv` + `all_index_retriever()` + `cKDTree` with an analytic regular-grid disk kernel** (verified exact `0.0` to `8.5e-14 km` distance match on all profiled states!). Eliminates loading 1.8–45+ MB CSVs and allocating multi-million-row Pandas MultiIndex DataFrames (which caused `hawaii` with only 16,651 active cells to burn **1,002 MB RSS**!). Make `grid_coordinates_file` optional (infer regular grid from raster `transform.a, transform.e`).
2. **Replace `pathos.multiprocessing.ProcessingPool` + `deque` tuple pickling with hybrid 2D `scipy.signal.fftconvolve` + sparse exact scatter-add for rare large `pa` outliers.** Precomputing `pop**alpha` once (instead of 31,415× per pixel!) and using 2D FFT convolution for the bulk + sparse exact additions when `max(pa)/median(pa) > 1e7` avoids both FFT cancellation noise (verified on Vermont 2050 Rural `pa_max = 6.24e20`: `0.054s`, exact match!) and `pathos` IPC pickling/pool leaks. This also makes **51-state × 9-decade national runs and full calibration feasible in seconds to a couple of minutes on a single laptop**.
3. **Cache `ReadConfig` properties** (`template_raster`, `one_dimension_indices`, `historical_suitability_2darray`, `config`) instead of re-reading files from disk 5–10 times per run.
4. **Vectorize the `negative_mod` loop condition:** Replace `while any(pop < 0 for pop in pop_estimates):` (pure-Python generator scanning every cell) with `while np.any(pop_estimates < 0):`.
5. **Skip unnecessary in-memory raster serialization** at the end of `pop_projection()` when callers do not request rasterio objects.

---

### P3 — Architecture, Packaging, Testing & CI Modernization

1. **Packaging & Dependencies** ([setup.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/setup.py), [requirements.txt](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/requirements.txt))
   - `python_requires='>=3.6.*'` is an **invalid PEP 440 specifier** (`InvalidSpecifier` under `packaging` / modern `pip` and `setuptools`); change to `>=3.10`.
   - Remove unused `xarray` dependency (declared in `setup.py` & `requirements.txt`, imported in **0 files**).
   - Remove legacy `PyYAML~=5.4.1` pin (incompatible with modern Python/Cython) and drop `pathos` once P2 replaces `ProcessingPool`.
   - Replace all 12 deprecated `pkg_resources` calls ([data_prep.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/data_prep.py#L3), [test_projection_outputs.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/tests/test_projection_outputs.py#L11)) with stdlib `importlib.resources`.
   - Migrate `setup.py` + `MANIFEST.in` + `requirements.txt` to a single `pyproject.toml`.

2. **Architecture & Code Quality** (2,355 LOC across 9 files; **0/77 functions type-annotated**)
   - Replace fragile `Model(Logger) -> Logger(ReadConfig)` inheritance and `super(Logger, self).__init__` MRO bug with composition (`ModelConfig` dataclass + standalone `downscale_step()` / `downscale_multi_step()` / `calibrate()` functions).
   - Deduplicate ~80 lines of suitability/allocation/`negative_mod` logic currently copy-pasted between `downscale_projection.py` and `downscale_utilities.pop_min_function`.
   - Fix public API typos (`df_indicies`, `vaild_coordinates_csv`, `cablibration`) with deprecation shims if backwards compatibility is needed.
   - Clean up placeholder docstrings (`data_prep.py:170 """asdf"""`, unresolved `TODO`s in `downscale_calibrate.py` and `downscale_utilities.py`).

3. **Testing & CI Modernization** ([test_projection_outputs.py](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/population_gravity/tests/test_projection_outputs.py), [build.yml](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/.github/workflows/build.yml))
   - Currently only 4 unit tests exist (all testing a single Vermont SSP2 2020 step), backed by **71.06 MB** of uncompressed committed GeoTIFFs and CSVs! Compressing fixtures (or synthesizing small unit-test grids + running SSP3 Zenodo benchmarks locally/in integration CI) will cut repo bloat dramatically.
   - Add unit tests covering: calibration, YAML config, `negative_mod` edge cases, `alpha == 0`, `alpha < 0`, `RuralPop == 0`, 2D boundary clipping, multi-decade chaining, neighbor mosaicking (including Alaska/Hawaii), and `raster_to_csv`.
   - Upgrade [.github/workflows/build.yml](https://github.com/IMMM-SFA/population_gravity/blob/ddbe7dcf268aa174d248f94bedd3e9b67fd6141b/.github/workflows/build.yml) from obsolete `actions/checkout@v1`, `actions/setup-python@master`, Python 3.9, `python setup.py install`, and `codecov-action@v1` to current Actions (`v4`/`v5`), Python 3.11–3.13 matrix, `pip install -e .`, and `pytest`.

---

## 3. All-51-Region Zenodo Data Consistency Audit

From Suite 5 of [diagnostics_v1.1.2.json](https://github.com/IMMM-SFA/population_gravity/blob/main/benchmarks/baselines/diagnostics_v1.1.2.json):
- **Archive completeness:** All **51/51 regions** have complete 2000/2010 inputs, `SSP2`/`SSP3`/`SSP5` parameters and projections, and all 27 SSP3 reference GeoTIFFs (`2020–2100`).
- **Space vs. underscore filenames:** **11/51 regions** (`district_of_columbia`, `new_hampshire`, `new_jersey`, `new_mexico`, `new_york`, `north_carolina`, `north_dakota`, `rhode_island`, `south_carolina`, `south_dakota`, `west_virginia`) use spaces in filenames inside underscore-named directories.
- **CRS diversity:** 49 CONUS regions use `ESRI:102003`; `alaska` uses `EPSG:3338`; `hawaii` uses `ESRI:102007`.
- **Pixel resolution float drift:** 4 states (`florida`, `georgia`, `ohio`, `tennessee`) have x-resolution `1000.0000000000001`–`1000.0000000000002` m instead of exact `1000.0` m (important when checking raster alignment or passing `res=` to `rasterio.merge`).
- **Neighbor table gaps:** Both `neighboring_states_100km.csv` and `neighboring_states_150km.csv` omit `alaska` and `hawaii`. Furthermore, **24/49 CONUS states** have additional states from `neighboring_states_150km.csv` whose rasters intersect the target's 100 km square bounding box (e.g., Delaware & NJ intersect DC's bounding box).
- **2010 raster vs. `popproj.csv` mismatch:** Because coastal/border cells fall outside `within_indices`, 2010 raster totals inside `within_indices` are consistently `0.2% – 3.2%` below the `2010` row in `*_SSP3_popproj.csv` (largest relative gaps: Hawaii `-3.20%` / `-43,486`, Alaska `-2.70%` / `-19,142`, Rhode Island `-2.69%` / `-28,306`; largest absolute gap: Florida `-367,465`). This discrepancy gets absorbed into `pop_change` during the `2010 → 2020` step.

---

## 4. Using the Benchmark & Diagnostic Harness Moving Forward

Every refactor, bug fix, or optimization PR can now be regression-checked against our recorded v1.1.2 baseline:

```bash
# 1. Fast Tier 0 smoke check (~6s: DC + RI, 2020 & 2030)
python benchmarks/run_ssp3_benchmark.py --tier tier0 --mode teacher_forced

# 2. Full Tier 1 SSP3 comp set (6 core states teacher-forced + Hawaii & New England closed-loop + CA 2020 + calibration)
python benchmarks/run_ssp3_benchmark.py --tier tier1 --mode all \
  --save-baseline benchmarks/runs/candidate_run

# 3. Compare candidate run against untouched v1.1.2 baseline (non-zero exit on regression)
python benchmarks/compare_benchmarks.py \
  --baseline benchmarks/baselines/ssp3_baseline_v1.1.2.json \
  --candidate benchmarks/runs/candidate_run.json

# 4. Full 51-region national SSP3 sweep (2020-2100, ~13.5 min in-process on v1.2.0)
python benchmarks/run_ssp3_benchmark.py --tier all --mode teacher_forced --in-process \
  --save-baseline benchmarks/baselines/ssp3_all51_v1.2.0

# 5. Re-run the 6-suite deep diagnostic battery
python benchmarks/run_diagnostics.py --output-json benchmarks/runs/diagnostics_candidate.json
```

*(Override the local archive path on other machines with `POPGRAV_DATA_DIR=/path/to/zoraghein-oneill_population_gravity_inputs_outputs` or `--data-dir`.)*


---

## 5. Remediation Results (v1.1.2 → v1.2.0 Verification)

All **P0**, **P2**, **P1 (`legacy_compat`)**, and **P3** items from Section 2 have been implemented and verified against the recorded v1.1.2 baseline:

### 5.1 SSP3 Benchmark Regression Gate (`compare_benchmarks.py`: **PASS — 354/354 rows, 0 failures**)

| Suite | Rows | Fail | v1.1.2 `max_abs` | v1.2.0 `max_abs` | v1.1.2 Time (s) | v1.2.0 Time (s) | Speedup | RSS Delta (MB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `teacher_forced` | 162 | **0** | `3.396e-01` | `3.396e-01` | `69.4` | `13.8` | **5.04×** | **-350.4** |
| `closed_loop_hawaii` | 27 | **0** | `1.221e-04` | `1.221e-04` | `26.7` | `4.9` | **5.40×** | **-370.4** |
| `closed_loop_new_england` | 162 | **0** | `6.256e+01` | `6.256e+01` | `69.0` | `15.0` | **4.59×** | **-20.5** |
| `scale_2020` (`california`) | 3 | **0** | `2.441e-04` | `2.441e-04` | `16.9` | `1.8` | **9.51×** | **-90.5** |

### 5.2 Calibration, v2 Mode & Diagnostic Scorecard
- **End-to-end `Model.calibrate()`** (previously crashed in `__init__` and `initialize()`): now runs in **1.5s** per state without requiring `grid_coordinates_file`, recovering published parameters on DC (`AU=2.000, BU=1.501` vs `2.000, 1.500`) and Rhode Island (`AU=2.000, BU=0.462, AR=-0.342, BR=0.996` vs `2.000, 0.461, -0.342, 0.996`).
- **v2 Scientific Mode (`legacy_compat=False`)**: verified on Vermont 2050 Rural — conserves exact mass (`340,611.09`), eliminates all `536` leaked mask pixels (`0` non-nodata outside `within_indices`), and enforces `pop_min_threshold = 1e-2` (`min_pos = 1.001e-2`), preventing `alpha < 0` microscopic dust blowups.
- **Unit Test Suite**: expanded from 4 tests (8.75s with pool leak warnings) to **14 tests passing in 1.70s with zero package warnings**.
- **Diagnostic Telemetry**: [diagnostics_v1.2.0.json](https://github.com/IMMM-SFA/population_gravity/blob/main/benchmarks/baselines/diagnostics_v1.2.0.json) — all 19/19 codebase bug probes fixed (`0` packaging/CI/`pkg_resources`/`yaml.load` findings remaining; only static Zenodo CSV archival note #20 remains, handled safely in `data_prep.get_state_neighbors()`).

### 5.3 Full 51-Region National SSP3 Sweep (`2020–2100`)

Recorded in [ssp3_all51_v1.2.0.json](https://github.com/IMMM-SFA/population_gravity/blob/main/benchmarks/baselines/ssp3_all51_v1.2.0.json) & [ssp3_all51_v1.2.0.csv](https://github.com/IMMM-SFA/population_gravity/blob/main/benchmarks/baselines/ssp3_all51_v1.2.0.csv) across all **51 regions × 9 decades = 459 steps / 1,377 evaluated rasters** (`teacher_forced`, single-process `--in-process`, default `legacy_compat=True`):

- **Runtime & Stability:** **13.48 minutes (809.0 s)** total wall time (**median 0.404 s/step**; excluding Alaska's 8.36M-pixel / 1.51M-cell grid at 304.3 s, all 50 remaining regions completed in **8.41 minutes**). **Zero NaNs, zero Inf, zero negative cells** across all 1,377 rasters.

| Scope | Rasters | Median `max_abs` | p90 `max_abs` | Max `max_abs` | Median `MAE` | Max `rel_L1` | Min `R²` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **All 51 states (2020–2100)** | 1,377 | `3.05e-05` | `2.87e-01` | `3.21e+02` | `1.17e-09` | `8.45e-04` | `0.999576` |
| **49 exact-mask states (2020 only)** | 147 | `7.63e-06` | `1.22e-04` | `2.44e-04` | `3.37e-10` | `5.27e-10` | `1.000000` |
| **49 exact-mask states (2020–2100)** | 1,323 | `1.53e-05` | `1.32e-01` | `1.59e+02` | `8.45e-10` | `7.13e-04` | `0.999576` |
| **Alaska (1.51M cells, 2020–2100)** | 27 | `9.54e-07` | `7.63e-06` | `7.63e-06` | `1.37e-12` | `8.15e-11` | `1.000000` |
| **Texas (694k cells, 2020–2100)** | 27 | `1.68e-04` | `5.25e-03` | `1.03e-02` | `2.38e-09` | `7.55e-09` | `1.000000` |
| **California (409k cells, 2020–2100)** | 27 | `7.45e-09` | `2.44e-04` | `8.36e-02` | `2.09e-14` | `6.27e-09` | `1.000000` |

**Per-state accuracy & forensic verification of the 9 states with `max_abs > 1.0`:**
- **42 / 51 states** achieve `max_abs <= 1.0` across all 27 rasters (`2020–2100`), and **48 / 51** achieve `<= 10.0`.
- **Colorado (`320.6` in 2100; `35.5` in 2020) & Pennsylvania (`43.0` in 2070; `6.36` in 2020) — Zenodo archival mask-version mismatch:** Auditing all 51 states outside `within_indices` (where legacy outputs embed the template mask verbatim) revealed that *only* `colorado` (7 border pixels, max diff `0.407`) and `pennsylvania` (18 border pixels, max diff `0.316`) have published 2020 outputs whose embedded template mask differs from the `mask_short_term.tif` packaged in Zenodo's `inputs/`. On all `mask == 1.0` cells, our hybrid-FFT suitability matches exact coordinate suitability to `3.66e-16` and published gains to 6 significant digits, while 100% of differing interior cells (`2,185/2,185` in CO; `1,293/1,293` in PA) satisfy `implied_mask > mask_short_term.tif` (`0` below), proving the original authors generated those two states with a slightly less restrictive mask than the one later archived. Across all **49 remaining states**, 100% of 2020 rasters (`147/147`) reproduce published outputs to `<= 2.44e-4` (float32 ULP exact).
- **Oregon 2030 Rural (`159.4`) & remaining border-amplified residuals (`missouri 8.48`, `tennessee 5.67`, `alabama 2.26`, `kentucky 1.80`, `wisconsin 1.42`, `nebraska 1.26`) — Legacy neighbor mask-leakage merge order:** Verified exact against direct 2D convolution (`rel_err = 5.7e-18` on Oregon 2030 Rural). Every case arises from overlapping neighbor rasters carrying leaked mask pixels (`0..1` outside `within_indices`) overwriting microscopic `~1e-32` neighbor population cells under `alpha < 0` (e.g., on Oregon 2030 Rural, switching neighbor merge order so Idaho precedes Nevada drops `max_abs` from `159.42` to `9.8e-5`; similarly Alabama 2100 drops `2.26 → 7.9e-4`, Missouri 2080 `8.48 → 0.20`, Tennessee 2090 `5.67 → 0.16`, Kentucky 2100 `1.80 → 0.049`). In v2 mode (`legacy_compat=False`), writing `nodata` outside `within_indices` eliminates border mask leakage permanently.
