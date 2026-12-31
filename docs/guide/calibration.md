# Calibrate parameters

Calibration finds the alpha and beta that best explain how a state's population moved between two observed years. Do this when you have no published parameters for your region, or want to use different historical data.

```python
from population_gravity import Model

with Model(
    historical_suitability_raster="inputs/vermont_mask_short_term.tif",
    one_dimension_indices_file="inputs/vermont_within_indices.txt",
    calibration_urban_year_one_raster="inputs/vermont_urban_2000_1km.tif",
    calibration_urban_year_two_raster="inputs/vermont_urban_2010_1km.tif",
    calibration_rural_year_one_raster="inputs/vermont_rural_2000_1km.tif",
    calibration_rural_year_two_raster="inputs/vermont_rural_2010_1km.tif",
    state_name="vermont",
    scenario="historical",
    output_directory="outputs",
) as model:
    alpha_urban, alpha_rural, beta_urban, beta_rural = model.calibrate()
```

`scenario` is only a label here. It appears in the [output file](outputs.md#calibration-file).

## What it does

For each pair of values, the model projects the first year forward to the second and adds up the absolute difference from what was observed:

$$
L(\alpha, \beta) = \sum_{i} \left| P_i^{\text{observed}} - P_i^{\text{modeled}}(\alpha, \beta) \right|
$$

It looks for the smallest $L$ in two passes, separately for urban and rural:

1. **Grid search.** Tries every combination of 10 alpha and 5 beta values, evenly spaced over the `pass_one_*` ranges.
2. **Refinement.** Starts from the best pair and improves it with a SciPy optimizer, staying inside the `pass_two_*` limits.

If a state has no urban or no rural population in either year, such as rural population in the District of Columbia, that pair is set to 0.

## Get a better fit

- **Widen or refine the grid.** Raise `brute_n_alphas` and `brute_n_betas`, or widen the `pass_one_*` ranges to match pass two. A finer grid lowers the risk of settling on a local minimum.
- **Try another optimizer.** The objective has kinks that can stall the default, SLSQP. `optimizer_method="Powell"` does not use gradients.
- **Check for values at a limit.** An alpha of exactly 2.0, as in several published states, means the best value may lie beyond the range.

## How closely it matches the publication

For Rhode Island, the defaults return the published parameters to about three decimal places in 1.4 seconds.

| | `alpha_urban` | `beta_urban` | `alpha_rural` | `beta_rural` |
|---|---|---|---|---|
| Published | 2.0000 | 0.4613 | -0.3419 | 0.9964 |
| SLSQP (default) | 2.0000 | 0.4617 | -0.3419 | 0.9964 |
| Powell | 2.0000 | 0.4612 | -0.3386 | 0.9799 |

## Use calibrated values in scenarios

Calibrated parameters describe the past. In the published scenarios they are the starting point, and they shift over the century to match each storyline. Vermont's urban alpha under SSP3, for example, starts at 2.0 and falls to 1.0 by 2030. See [Zoraghein and O'Neill (2020)](../about/cite.md) for the reasoning.
