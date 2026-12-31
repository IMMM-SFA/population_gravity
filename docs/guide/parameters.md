# Parameters

Every setting is an argument to [`Model`](../api/model.md). You can also set them in a [YAML file](inputs.md#yaml-configuration).

## Required for every run

| Argument | Type | Description |
|---|---|---|
| `historical_suitability_raster` | path | [Suitability raster](inputs.md#suitability-raster), 0.0 to 1.0. Also the template for outputs |
| `one_dimension_indices_file` | path | [State cell indices](inputs.md#state-cell-indices) |
| `scenario` | text | Scenario name. Matched against the projection file and used in file names |
| `state_name` | text | State name. Used in file names, in lowercase |
| `output_directory` | path | Where results go. Created if needed |

## Required to downscale

| Argument | Type | Description |
|---|---|---|
| `base_urban_pop_raster` | path | Urban population in the starting year |
| `base_rural_pop_raster` | path | Rural population in the starting year |
| `projection_year` | integer | Year to project to |
| `alpha_urban`, `alpha_rural` | float | [Attraction](#choose-alpha-and-beta) of nearby population |
| `beta_urban`, `beta_rural` | float | [Distance decay](#choose-alpha-and-beta), per kilometer |
| `projected_population_file` | path | [Population projections](inputs.md#population-projections). Not needed if you give both totals below |
| `urban_pop_proj_n`, `rural_pop_proj_n` | float | Projected state totals. Give both to use them in place of the file |

### Choose alpha and beta

The model accepts values from -10 to 10, but stay between -2 and 2 for alpha and between -0.5 and 2 for beta unless you have a reason not to. Calibration searches those ranges by default, and the published parameters fall within them.

Good starting points are the published values for your state in `*_params.csv` from the Zenodo archive, or your own [calibration](calibration.md). The sensitivity analysis shows that [`alpha_urban` matters most](../sensitivity/results.md) and that alpha and beta should be varied together.

## Model behavior

| Argument | Type | Default | Description |
|---|---|---|---|
| `kernel_distance_meters` | float | `100000.0` | Neighborhood radius in meters. Population farther away has no effect. The input rasters should extend at least this far past the state |
| `legacy_compat` | boolean | `True` | Reproduce the 2020 publication, or use [v2 mode](how-it-works.md#choose-a-mode) |
| `pop_min_threshold` | float | `0.01` in v2 mode | Smallest population that counts when alpha is negative. After a decline, cells below it are set to zero. No effect when `legacy_compat=True` |
| `historic_base_year` | integer | `None` | Starting year, for your records. It does not change results |

## Output options

| Argument | Type | Default | Writes |
|---|---|---|---|
| `write_raster` | boolean | `True` | GeoTIFF |
| `write_csv` | boolean | `False` | CSV with one value per state cell |
| `compress_csv` | boolean | `True` | Gzips the CSV |
| `write_array1d` | boolean | `False` | NumPy array of state cells |
| `write_array2d` | boolean | `False` | NumPy array of the whole grid |
| `write_suitability` | boolean | `False` | NumPy array of the weights used to allocate people |
| `output_total` | boolean | `True` | Total population as well as urban and rural |
| `write_logfile` | boolean | `True` | Log file. Messages always go to the screen |
| `run_number` | integer or text | `""` | Adds an identifier to file names |

[Outputs](outputs.md) describes the files.

## Calibration

These apply to `calibrate()` only. [Calibrate parameters](calibration.md) explains the two passes.

| Argument | Type | Default | Description |
|---|---|---|---|
| `calibration_urban_year_one_raster` | path | Required | Observed urban population, first year |
| `calibration_urban_year_two_raster` | path | Required | Observed urban population, second year |
| `calibration_rural_year_one_raster` | path | Required | Observed rural population, first year |
| `calibration_rural_year_two_raster` | path | Required | Observed rural population, second year |
| `brute_n_alphas` | integer | `10` | Alpha values to try in pass one |
| `brute_n_betas` | integer | `5` | Beta values to try in pass one |
| `pass_one_alpha_lower`, `pass_one_alpha_upper` | float | `-1.0`, `1.0` | Alpha range for pass one |
| `pass_one_beta_lower`, `pass_one_beta_upper` | float | `0.0`, `1.0` | Beta range for pass one |
| `pass_two_alpha_lower`, `pass_two_alpha_upper` | float | `-2.0`, `2.0` | Alpha limits for pass two |
| `pass_two_beta_lower`, `pass_two_beta_upper` | float | `-0.5`, `2.0` | Beta limits for pass two |
| `optimizer_method` | text | `"SLSQP"` | SciPy method for pass two. `"Powell"` and `"Nelder-Mead"` need no gradient |

## Optional inputs

| Argument | Type | Description |
|---|---|---|
| `config_file` | path | [YAML configuration](inputs.md#yaml-configuration) |
| `grid_coordinates_file` | path | [Grid coordinates](inputs.md#grid-coordinates). Rarely needed |

## Change settings between runs

After you create a model you can assign new values to `alpha_urban`, `beta_urban`, `alpha_rural`, `beta_rural`, `urban_pop_proj_n`, `rural_pop_proj_n` and `kernel_distance_meters`. The rasters stay cached, which makes repeated runs faster. Change `run_number` as well so that results are not overwritten.

```python
model = Model(..., write_logfile=False)
for run, alpha in enumerate([0.5, 1.0, 1.5]):
    model.alpha_urban = alpha
    model.run_number = run
    model.downscale()
```

If the model was created with a `projected_population_file`, the file still sets the totals. To vary `urban_pop_proj_n` and `rural_pop_proj_n`, create the model with both of them instead.
