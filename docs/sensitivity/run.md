# Run the sensitivity analysis

You need the `sa` extra and the [Zenodo archive](../getting-started/installation.md#get-the-full-dataset).

```bash
python -m pip install -e ".[sa]"
export POPGRAV_DATA_DIR=/path/to/zoraghein-oneill_population_gravity_inputs_outputs
```

Try one small state with a small sample first:

```bash
python -m population_gravity.sa --states delaware --N 32 --morris-r 10 --workers 4 --output-dir sa_test
```

Then run the full analysis:

```bash
python -m population_gravity.sa --states all --N 512 --workers 12
```

The full analysis took two hours with 12 workers on a 16-core Apple silicon Mac, from 6 minutes for Delaware to 33 for California. It writes about 270 MB.

## Options

| Option | Default | Description |
|---|---|---|
| `--states` | `all` | State names, or `all` for the eight in the published analysis. Any state in the archive works |
| `--N` | `512` | Sobol sample size, a power of two. Each state needs 20 × N simulations |
| `--morris-r` | `40` | Morris starting points. Each adds 10 simulations |
| `--workers` | `12` | Worker processes. Each holds its own copy of the state's grids |
| `--seed` | `2026` | Random seed |
| `--resamples` | `500` | Bootstrap resamples for confidence intervals |
| `--output-dir` | `notebooks/sa_outputs` | Where results go |
| `--data-dir` | `POPGRAV_DATA_DIR` | Location of the archive |
| `--no-resume` | off | Rerun states that already have results |

Each state is saved when it finishes, so an interrupted run picks up where it stopped.

!!! warning "Resuming checks only some settings"

    A saved state is reused if `N`, `--morris-r` and `--seed` match. Changes to anything else, such as `--resamples`, are not noticed. Use `--no-resume` or a new `--output-dir` after changing them.

## From Python

```python
from population_gravity.sa import load_state_results, run_state_gsa

run_state_gsa("delaware", "sa_test", N=32, morris_r=10, n_workers=1)
results = load_state_results("delaware", "sa_test")

indices = results["sobol_indices"]
gini = indices.query("metric == 'gini_total' and decade == 2100")
print(gini.sort_values("ST", ascending=False)[["factor", "S1", "ST", "ST_conf"]])
```

With more than one worker, put the call under `if __name__ == "__main__":` in a script. Worker processes import the script again when they start.

[`run_state_gsa`](../api/sa_runner.md#population_gravity.sa.runner.run_state_gsa) has more options than the command line, including tile size and the population threshold. [Plotting functions](../api/sa_plotting.md) take a dictionary of results by state.

## Output files

Each state gets a folder. `multi_state_manifest.json`, next to them, combines the manifests.

| File | Contents |
|---|---|
| `run_manifest.json` | Settings, state statistics, 2010 values, timings, versions and largest error in the totals |
| `sobol_samples.npy`, `morris_samples.npy` | Factor values, one row per simulation, in the order of `FACTOR_SPECS` |
| `sobol_metrics.parquet` | Every outcome for each simulation and decade |
| `sobol_indices.parquet` | First-order and total-order indices |
| `sobol_s2.parquet` | Second-order indices for each pair |
| `variance_budgets.parquet` | Direct and interaction shares, and the distribution of each outcome |
| `morris_indices.parquet` | Morris measures |
| `delta_indices.parquet` | Borgonovo delta for 2020, 2050 and 2100 |
| `convergence.parquet` | Indices at smaller sample sizes, for eight main outcomes |
| `spatial_ensemble_1km.npz` | Statistics for each cell |
| `spatial_sobol_tiles.npz` | Sobol indices and spatial modes for tiles |

### Tables

Most tables have `state`, `decade`, `metric` and `factor` columns, plus these:

| Table | Columns |
|---|---|
| `sobol_indices` | `S1`, `ST` and their 95% half-widths `S1_conf`, `ST_conf`; `interaction`, which is `ST - S1` |
| `sobol_s2` | `factor_i`, `factor_j`, `S2`, `S2_conf` |
| `variance_budgets` | `sum_S1`, `sum_S2_pos`, `non_additive`, `H3_plus`; `mean`, `std` and quantiles `q05` to `q95`. The `_raw` columns include negative estimates. There is no `factor` column |
| `morris_indices` | `mu_star` (importance), `mu` (direction), `sigma` (nonlinearity or interaction), `mu_star_conf`, `sigma_over_mu_star` |
| `delta_indices` | `delta`, `delta_conf`; `S1_delta`, `S1_delta_conf` |
| `convergence` | `N_sub`, `n_evals`, `S1`, `ST` and half-widths |

### Arrays

`spatial_ensemble_1km.npz` holds the position of each state cell (`rows_w`, `cols_w`), 2010 population, and statistics named `{setting}_{year}_{statistic}`. Settings and years are `total` for 2020, 2050 and 2100, and `urban` for 2100.

| Statistic | Meaning |
|---|---|
| `mean`, `std`, `cv` | Mean, standard deviation, and standard deviation divided by mean plus one |
| `q05`, `q25`, `q50`, `q75`, `q95` | Quantiles |
| `iqr`, `pi90` | Widths of the middle 50% and 90% |
| `p_growth`, `p_ge10` | Share of runs above the 2010 population, and with at least 10 people |
| `lorenz_*`, `zipf_*` | Lorenz and density curves for the ensemble and for 2010 |

`spatial_sobol_tiles.npz` holds tile positions and arrays named `{setting}_{year}_{name}` for `total` and `urban`, in all three years.

| Name | Meaning |
|---|---|
| `S1`, `ST` | Indices, factors by tiles |
| `mean`, `std` | Population of each tile across runs |
| `dominant` | Position of the factor with the largest total effect, or -1 if the tile never varies |
| `interaction` | Share of variance from interactions |
| `eof_*` | Spatial modes, the variance each explains and what drives them. `total` only |
