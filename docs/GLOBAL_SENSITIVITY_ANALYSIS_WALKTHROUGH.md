# `population_gravity` — Multi-State Global Sensitivity Analysis Walkthrough

!!! note

    This is the original development write-up, kept as a record. Start with [Approach](sensitivity/approach.md) and [Results](sensitivity/results.md).

## Overview of What Was Built

We upgraded the development environment to **Python 3.13.3** (`py3.13.3_pop`), implemented a tested, reusable parallel **Global Sensitivity Analysis (GSA)** subpackage (`population_gravity/sa/`), executed a full **`N = 512` (`85,120` 9-decade simulations = `766,080` decade steps)** sensitivity analysis across **8 diverse U.S. states** in **v2 scientific mode** (`legacy_compat=False`, `pop_min_threshold=1e-2`), and authored and executed a complete narrative walkthrough notebook ([`notebooks/global_sensitivity_analysis.ipynb`](https://github.com/IMMM-SFA/population_gravity/blob/main/notebooks/global_sensitivity_analysis.ipynb)).

---

## Summary of Changes

### 1. Python 3.13.3 Environment, Packaging & CI
- Created dedicated pyenv virtualenv **`py3.13.3_pop`** (Python `3.13.3`, `SALib 1.6.0`, `rasterio 1.5.2`, `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.2`, `matplotlib 3.11.2`, `pyarrow 26.0.1`) and registered Jupyter kernel `py3.13.3_pop`.
- [`pyproject.toml`](https://github.com/IMMM-SFA/population_gravity/blob/main/pyproject.toml): Added optional `[sa]` dependency extra.
- [`.github/workflows/build.yml`](https://github.com/IMMM-SFA/population_gravity/blob/main/.github/workflows/build.yml): Expanded CI matrix to Python `3.11`, `3.12`, and `3.13` with `pip install -e ".[dev,sa]"`.
- [`.gitignore`](https://github.com/IMMM-SFA/population_gravity/blob/main/.gitignore): Added `.plans/` and `notebooks/sa_outputs/` (keeping `.plans/` readable locally while ignored by Git).

### 2. Reusable GSA Subpackage (`population_gravity/sa/`)
- [`__init__.py`](https://github.com/IMMM-SFA/population_gravity/blob/main/population_gravity/sa/__init__.py) & [`__main__.py`](https://github.com/IMMM-SFA/population_gravity/blob/main/population_gravity/sa/__main__.py): Lazy-loading public exports and warning-free CLI (`python -m population_gravity.sa ...`).
- [`problem.py`](https://github.com/IMMM-SFA/population_gravity/blob/main/population_gravity/sa/problem.py): 9-factor SALib problem schema (`alpha_urban`, `beta_urban`, `alpha_rural`, `beta_rural`, `kernel_distance_km` `[10–100 km]`, `urban_decadal_rate`, `rural_decadal_rate`, `mask_strength`, `buffer_pop_mult`), colorblind-safe semantic palette, and Saltelli/Morris samplers.
- [`engine.py`](https://github.com/IMMM-SFA/population_gravity/blob/main/population_gravity/sa/engine.py): Non-invasive mathematically exact v2 accelerator implementing dynamic active-population bounding-box cropping (vital for Hawaii's 3.44M-pixel ocean raster), cached 100 km kernels with exact `beta > 0` FFT truncation, Parseval-bounded `rfft2` with allocation-aware exact tail refinement (`5.2×–11.85×` speedup across all 8 states; `growth_L1 ≤ 2.12e-15`, `decline_L1 ≤ 7.21e-11`, `mass_err ≤ 6.35e-16`), and the 9-decade closed-loop simulator.
- [`metrics.py`](https://github.com/IMMM-SFA/population_gravity/blob/main/population_gravity/sa/metrics.py): 10 spatial distribution metric families (23 scalar metrics per decade: Spatial Gini, Normalized Shannon Entropy, Active Footprint, Top-1% Share & P99, exact 2D-slice Queen-contiguity Global Moran's $I$, Centroid Shift, Dispersion Radius, Duncan Spatial Redistribution $D$, Urban Share, Urban–Rural Correlation), 5/10 km tile aggregation, SALib-exact vectorized Jansen spatial Sobol estimator, and Spatial PCA (EOF1–EOF5) with generalized multivariate Sobol indices.
- [`runner.py`](https://github.com/IMMM-SFA/population_gravity/blob/main/population_gravity/sa/runner.py): macOS `spawn`-safe `ProcessPoolExecutor` runner with once-per-worker state initialization, streaming native 1 km ensemble statistics (`mean, std, CV, IQR, Q05–Q95, P(growth)`, Lorenz & Zipf envelopes), SALib Sobol (`S1, S2, ST, H3+`, 500-resample 95% CIs, sub-sample convergence), Morris (`mu*, mu, sigma`), SALib 1.5/1.6-compatible Borgonovo $\delta$ with KDE-tie fallback, and per-state Parquet/NPZ/JSON checkpointing & resume.
- [`plotting.py`](https://github.com/IMMM-SFA/population_gravity/blob/main/population_gravity/sa/plotting.py): Publication-grade plotting helpers for all 16 figure families (including smart archipelago cropping for Hawaii).

### 3. Walkthrough Notebook & Unit Tests
- [`notebooks/global_sensitivity_analysis.ipynb`](https://github.com/IMMM-SFA/population_gravity/blob/main/notebooks/global_sensitivity_analysis.ipynb): 10-section, 35-cell walkthrough notebook with `What / Why / How / Interpreting the Outcomes` markdown blocks and **22 embedded figures**, executed cleanly under `py3.13.3_pop` (`12s` cached re-execution, `0` stderr warnings).
- [`population_gravity/tests/test_sensitivity.py`](https://github.com/IMMM-SFA/population_gravity/blob/main/population_gravity/tests/test_sensitivity.py): 6 unit/integration tests covering fast v2 engine equivalence, analytic metric ground truth, vectorized Jansen Sobol vs. SALib on the Ishigami benchmark (`atol=1e-10`), SALib 1.6 Borgonovo $\delta$ compatibility, and synthetic end-to-end checkpointing/resume.

---

## Key Empirical Results (`N = 512`, All 8 States)

### Execution & Accuracy Scorecard (`85,120` 9-Decade Runs | `766,080` Steps | `268 MB` Cached)

| State | Within Cells | Tiles | Sobol Sim (12w) | Total Wall Time | Wall ms/Run | Max Rel. Mass Err | NaNs |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Delaware** | `5,119` | `251 (5 km)` | `1.59 m` | `6.16 m` | `9.3 ms` | `5.49e-16` | `0` |
| **Vermont** | `24,905` | `1,075 (5 km)` | `2.89 m` | `7.55 m` | `16.9 ms` | `5.16e-16` | `0` |
| **West Virginia** | `62,750` | `2,682 (5 km)` | `6.78 m` | `11.96 m` | `39.7 ms` | `5.24e-16` | `0` |
| **Hawaii** | `16,651` | `819 (5 km)` | `8.96 m` | `13.89 m` | `52.5 ms` | `6.35e-16` | `0` |
| **Virginia** | `103,598` | `1,195 (10 km)` | `9.60 m` | `15.01 m` | `56.3 ms` | `5.58e-16` | `0` |
| **Washington** | `174,870` | `1,910 (10 km)` | `9.67 m` | `15.21 m` | `56.7 ms` | `5.69e-16` | `0` |
| **Florida** | `146,655` | `1,709 (10 km)` | `12.74 m` | `18.51 m` | `74.7 ms` | `5.58e-16` | `0` |
| **California** | `409,383` | `4,331 (10 km)` | `26.23 m` | `33.28 m` | `153.7 ms` | `5.39e-16` | `0` |
| **Total (8 States)** | **`943,931`** | **`13,972`** | **`78.5 m`** | **`121.6 m`** | — | **`≤ 6.35e-16`** | **`0`** |

### Headline Scientific Findings
1. **Substantial Higher-Order Variance (`10%–50%` non-additive):** Across `2100` outcomes, non-additive variance (`1 − ΣS₁`) averages `10%` on `footprint_urban`, `22%–26%` on `gini_total`, `entropy_total`, `top1pct_share_total`, and `redistribution_total`, `38%` on `centroid_shift_km_total`, **`40%` on `morans_i_total` (including `11%` genuine 3rd+ order interactions $H_{3+}$)**, and **`50%` on `urb_rur_corr`**.
2. **Dominant Pairwise Coupling ($\alpha_u \times g_u$ & $g_u \times g_r$):** Crossing the `g = 0` growth/decline (`negative_mod`) switch generates the #1 pairwise interaction everywhere: $S_2(\alpha_u, g_u) = 0.09\text{–}0.22$ on Spatial Gini (`0.219 ± 0.173` in CA, `0.193 ± 0.153` in WA, `0.179 ± 0.134` in VA/HI). In rural-majority states (`WV`, `VT`), $S_2(g_u, g_r)$ reaches `0.204 ± 0.139` and `0.158 ± 0.130` on Duncan Spatial Redistribution.
3. **Pure-Interaction Factors:** `beta_urban` (`S₁ ≤ 0.06`, `ST = 0.28–0.31` on Urban Moran's $I$ / Centroid Shift), `beta_rural` (`S₁ ≈ 0`, `ST = 0.16–0.29` on `urb_rur_corr`), and `kernel_distance_km` (`ST = 0.167` on VT Centroid Shift; `p95 tile ST = 0.69` across Hawaii's inter-island ocean channels) act almost entirely through nonlinear interactions.
4. **Dynamic Century-Scale Emergence:** Cross-sector sensitivity is identically `0.0000` in single-step `2020` and emerges dynamically by `2100`, while non-additive Gini variance doubles to triples over the century (`VT: 0.07 → 0.25`, `WV: 0.08 → 0.24`, `DE: 0.12 → 0.28`).
5. **Spatial Distribution & EOF Discovery:** While unweighted tile area is led by demographic rates (`g_u`, `g_r`), **population-weighted full-map variance (Spatial PCA EOF1–EOF5, `87%–95%` of total spatial variance) is dominated by `alpha_urban` in all 8/8 states (`gen_ST = 0.67–1.13`)** — and in California, unsupervised `EOF3` (`8.2%` variance) automatically isolates the eastern NV/AZ border spillover corridor (`buffer_pop_mult ST = 0.36`).

---

## Showcase Visualizations

### Variance Budgets & Moment-Independent Borgonovo $\delta$ Agreement
![Variance Budgets and Borgonovo Delta Agreement](figures/gsa_variance_budgets_and_delta.png)

### Second-Order ($S_{ij}$) Interaction Heatmaps & Network Graphs
![Second-Order S_ij Heatmaps and Interaction Networks](figures/gsa_second_order_interactions.png)

### Eight-State Spatially-Explicit Dominant-Driver Geography
![Eight-State Spatially-Explicit Dominant-Driver Geography](figures/gsa_dominant_driver_maps.png)

### Eight-State Spatial Higher-Order Interaction Hotspots
![Eight-State Spatial Higher-Order Interaction Hotspots](figures/gsa_spatial_interaction_hotspots.png)

### California Spatial PCA (EOF1–EOF3) & Generalized Multivariate Sobol
![California Spatial PCA EOF1-EOF3 and Generalized Multivariate Sobol](figures/gsa_california_eof_sobol.png)

### Eight-State Comparative Synthesis & Archetype Scaling Law
![Eight-State Comparative Synthesis and Archetype Scaling Law](figures/gsa_cross_state_synthesis.png)

---

## Verification Results

- **Unit & Integration Test Suite (`pytest -v --cov=population_gravity` on Python 3.13.3):** **20 / 20 passed** in `22.6s` (14 core tests + 6 new SA tests; `metrics.py 94%`, `problem.py 96%`, `runner.py 86%` coverage).
- **Real-State Fast v2 Engine Equivalence (`verify_engine_equivalence()` across all 8 states):** **PASS** (`5.23×–11.85×` speedup, `growth_L1 ≤ 2.12e-15`, `decline_L1 ≤ 7.21e-11`, `mass_err ≤ 4.06e-16` on extreme 9D corners).
- **Headless End-to-End Notebook Execution (`jupyter nbconvert --execute` under `py3.13.3_pop`):** **PASS** (`35/35` cells executed in `12s`, `22` embedded figures rendered, `0` stderr warnings, visually inspected for layout polish).
- **Git Hygiene (`git status --ignored -s`):** `.plans/`, `.python-version`, and `notebooks/sa_outputs/` are cleanly ignored by Git while remaining accessible locally.
