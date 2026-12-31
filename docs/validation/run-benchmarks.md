# Run the benchmarks

Use these scripts to check that a change to the code has not changed its results. You need a clone of the repository and the [Zenodo archive](../getting-started/installation.md#get-the-full-dataset).

```bash
export POPGRAV_DATA_DIR=/path/to/zoraghein-oneill_population_gravity_inputs_outputs
```

## Check a change

Start with the smallest set. It covers the District of Columbia and Rhode Island for 2020 and 2030.

```bash
python benchmarks/run_ssp3_benchmark.py --tier tier0 --mode teacher_forced
```

Then compare your change with the current release **on the same computer, with the same packages**. Record a baseline from `main` first:

```bash
git switch main
python benchmarks/run_ssp3_benchmark.py --tier tier1 --mode all \
  --save-baseline benchmarks/runs/baseline

git switch my-branch
python benchmarks/run_ssp3_benchmark.py --tier tier1 --mode all \
  --save-baseline benchmarks/runs/candidate

python benchmarks/compare_benchmarks.py \
  --baseline benchmarks/runs/baseline.json \
  --candidate benchmarks/runs/candidate.json
```

The comparison prints a summary and exits with an error if any grid contains invalid values, exceeds its tolerance or is noticeably worse than the baseline.

!!! warning "Do not compare with the recorded baselines on a different setup"

    The files in `benchmarks/baselines` were recorded in December 2026 with NumPy 1.26 and rasterio 1.3.9. Rounding differs slightly between library versions and operating systems, and the tolerances are strict enough to notice. With current packages the comparison reports failures for every version of the model, including the one that made the recording. The [accuracy page](benchmarks.md#other-setups) shows how large the differences are.

To rerun every region:

```bash
python benchmarks/run_ssp3_benchmark.py --tier all --mode teacher_forced --in-process \
  --save-baseline benchmarks/runs/all51
```

## Options

### `run_ssp3_benchmark.py`

| Option | Default | Description |
|---|---|---|
| `--tier` | `tier1` | States to run: `tier0` (2 states), `tier1` (6 states), `new_england` (6 states) or `all` (51 regions) |
| `--mode` | `all` | What to run. See the next table |
| `--states` | | Specific states, overriding `--tier` |
| `--years` | | Specific years |
| `--data-dir` | `POPGRAV_DATA_DIR` | Location of the archive |
| `--run-dir` | temporary folder | Where grids are written. They are deleted afterwards unless you set this or `--keep-rasters` |
| `--keep-rasters` | off | Keep the grids, in `benchmarks/runs/` |
| `--save-baseline` | `benchmarks/runs/<run>/results` | Save results to this path as `.json` and `.csv` |
| `--in-process` | off | Run in one process. Faster for many states, but peak memory then covers the whole process |

| Mode | What it does |
|---|---|
| `step2020` | Projects 2010 to 2020 only |
| `teacher_forced` | Starts each decade from the published result for the one before |
| `closed_loop` | Starts each decade from the model's own results for the selected states, and published results for their other neighbors |
| `calibration` | Checks calibration against published parameters |
| `all` | Runs `teacher_forced` for the selected states, then linked decades for Hawaii and New England, California for 2020, and calibration |

### `run_diagnostics.py`

Runs targeted checks for known defects, numerical problems, performance and archive consistency.

```bash
python benchmarks/run_diagnostics.py --output-json benchmarks/runs/diagnostics.json
```

Without `--output-json`, results go to `benchmarks/runs/diagnostics.json`.

## What is recorded

Each row in the `.csv` and `.json` files compares one grid with its published counterpart.

| Columns | Description |
|---|---|
| `suite`, `scenario`, `state`, `year`, `setting` | Which grid |
| `max_abs_err`, `p99_abs_err`, `mae`, `rmse` | Largest, 99th percentile, mean and root mean square difference, in people per cell |
| `l1_total_err`, `rel_l1_err` | Total difference in people, and as a share of the population |
| `r_squared`, `pearson_r` | Agreement across cells |
| `pred_mass_err` | Difference from the projected state total, in people |
| `support_jaccard` | Overlap between the populated cells of both grids. 1 is identical |
| `pred_neg_n`, `pred_nan_n` | Number of negative and missing cells |
| `pred_outside_non_nodata_n`, `pred_outside_non_nodata_sum` | Number and sum of cells with a value outside the state |
| `total_seconds`, `peak_rss_self_mb` | Run time and peak memory |
