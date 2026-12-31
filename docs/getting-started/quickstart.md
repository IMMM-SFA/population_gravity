# Quickstart

This example downscales Vermont's projected 2020 population under SSP2, starting from the 2010 grids. The inputs ship with the package, so you can paste it as is.

```python
from importlib import resources

from population_gravity import Model

data = resources.files("population_gravity") / "tests" / "data" / "inputs"

with Model(
    # where people can live, and which cells belong to Vermont
    historical_suitability_raster=str(data / "vermont_mask_short_term.tif"),
    one_dimension_indices_file=str(data / "vermont_within_indices.txt"),
    # where people lived in 2010
    base_urban_pop_raster=str(data / "vermont_urban_2010_1km.tif"),
    base_rural_pop_raster=str(data / "vermont_rural_2010_1km.tif"),
    # how many people to place
    projected_population_file=str(data / "vermont_SSP2_popproj.csv"),
    scenario="SSP2",
    state_name="vermont",
    projection_year=2020,
    # calibrated gravity parameters for Vermont
    alpha_urban=2.0,
    beta_urban=1.7753,
    alpha_rural=0.0750,
    beta_rural=1.4241,
    output_directory="outputs",
) as model:
    model.downscale()
```

It takes a few seconds and writes four files to `outputs/`:

```text
logfile_ssp2_vermont_<timestamp>.log
vermont_1km_ssp2_rural_2020.tif
vermont_1km_ssp2_total_2020.tif
vermont_1km_ssp2_urban_2020.tif
```

## Check the result

The cells inside Vermont should add up to the projected total of 636,875 people.

```python
import numpy as np
import rasterio

with rasterio.open("outputs/vermont_1km_ssp2_total_2020.tif") as src:
    total = src.read(1)

inside = np.array(model.one_dimension_indices)
print(round(float(total.ravel()[inside].sum(dtype=float))))  # 636875
```

!!! warning "Select the state's cells before you add anything up"

    By default the model reproduces the published files exactly, including one quirk: cells outside the state hold suitability values instead of nodata. Select cells with `one_dimension_indices` as above, or set `legacy_compat=False` to write nodata there. [Choosing a mode](../guide/how-it-works.md#choose-a-mode) explains the difference.

## Next steps

- [How the model works](../guide/how-it-works.md) explains alpha, beta and what happens when a population shrinks.
- [Inputs](../guide/inputs.md) lists what your own data needs to look like.
- [Run several decades](../guide/multi-decade.md) covers projections past the first step.
- The [pipeline notebook](https://github.com/IMMM-SFA/population_gravity/blob/main/notebooks/full_population_pipeline.ipynb) calibrates, projects and maps Vermont through 2100.
