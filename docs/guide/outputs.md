# Outputs

`downscale()` writes population grids. `calibrate()` writes a parameter file. Everything goes to `output_directory`, and existing files with the same name are overwritten.

## Population grids

Each run writes urban, rural and, unless `output_total=False`, total population. Values are people per cell, which on a 1 km grid is also people per square kilometer. They are fractional, not whole people.

### File names

```text
{state}_1km_{scenario}_{setting}_{year}{_run}{ending}
```

| Part | Value |
|---|---|
| `state`, `scenario` | `state_name` and `scenario` in lowercase |
| `setting` | `urban`, `rural` or `total` |
| `year` | `projection_year` |
| `_run` | `run_number`. An integer gets an underscore (`_2020_3.tif`), text is added as is (`_2020b.tif`) |
| `ending` | From the table below |

`1km` is a fixed label and does not change with the cell size of your raster.

### Formats

| Option | Ending | Shape | Type | Contents |
|---|---|---|---|---|
| `write_raster` | `.tif` | Same as the suitability raster | Same as the suitability raster, normally float32 | GeoTIFF with the same grid, coordinate system and nodata value |
| `write_array2d` | `_2d.npy` | Same as the suitability raster | Same as the suitability raster | The same values as the GeoTIFF |
| `write_array1d` | `_1d.npy` | One value per state cell | float64 | State cells only |
| `write_csv` | `.csv.gz`, or `.csv` with `compress_csv=False` | One row per state cell | text | A single column named `value` |

**1D arrays and CSV files follow the order of the [index file](inputs.md#state-cell-indices).** To put them back on the grid:

```python
import numpy as np

values = np.load("outputs/vermont_1km_ssp2_total_2020_1d.npy")
grid = np.full(model.raster_shape, np.nan)
grid.ravel()[model.one_dimension_indices] = values
```

### Cells outside the state

| Mode | GeoTIFF and 2D array values outside the state |
|---|---|
| `legacy_compat=True` | Copied from the suitability raster, so values from 0 to 1 appear just past the border. They are not people |
| `legacy_compat=False` | Nodata |

In Vermont's published grid, 536 cells outside the state hold about 488 "people" that do not exist. Select state cells with `one_dimension_indices` before you add up or map legacy results.

## Suitability

With `write_suitability=True`, two more files are written:

```text
{state}_1km_{scenario}_{urban|rural}_{year}_{run_}suitability.npy
```

Each is a 1D float64 array in index-file order, holding the weights used to share out the change. If the population grew, that is suitability times the mask. If it shrank, it is the inverse, so **a high value means a large loss**. Weights are relative: divide by their sum to get each cell's share.

## Calibration file

`calibrate()` returns `(alpha_urban, alpha_rural, beta_urban, beta_rural)` and writes the same numbers to `{state}_{scenario}_calibration_parameters.csv`. Note that the order differs between the two.

| Column | Description |
|---|---|
| `Region` | State name |
| `SSP` | Scenario name |
| `Alpha_Rural`, `Beta_Rural` | Rural parameters |
| `Alpha_Urban`, `Beta_Urban` | Urban parameters |

## Log file

With `write_logfile=True`, `logfile_{scenario}_{state}_{timestamp}.log` records the inputs, the parameters, each file written and the run time.

## What to check

- **State totals match.** The sum over state cells equals the projection. GeoTIFFs are rounded to float32, so expect differences of up to a few people in the largest states.
- **No negative values inside the state.** Cells never drop below zero.
- **Empty cells stay empty in decline.** When a population shrinks, the model only removes people.
