# Run several decades

One run covers one time step. To project further, use each result as the next starting grid, with one extra step in between: adding the neighbors back.

## Why neighbors need adding back

A run updates only the cells inside its own state. The published 2010 grids include the population of neighboring states, but a 2020 output does not. If you start 2030 from the 2020 output alone, border cities lose the pull of everything across the state line.

So for each decade:

1. Downscale the state **and every neighbor** to that year.
2. Merge the results onto the target state's grid.
3. Use the merged urban and rural grids to start the next decade.

Alaska and Hawaii have no neighbors, so you can pass their outputs straight into the next step.

## Example

This runs Rhode Island and its neighbors to 2020, then Rhode Island to 2030, from the [Zenodo archive](inputs.md#use-the-zenodo-archive).

```python
from pathlib import Path

import pandas as pd
import rasterio

from population_gravity import Model
from population_gravity.data_prep import get_state_neighbors, mosaic_neighbors

archive = Path("/path/to/zoraghein-oneill_population_gravity_inputs_outputs")
output = Path("outputs")
scenario = "SSP3"


def state_inputs(state):
    """Return a state's input folder and file prefix, which may contain spaces."""
    folder = archive / state / "inputs"
    indices = next(folder.glob("*_within_indices.txt"))
    return folder, indices.name.removesuffix("_within_indices.txt")


def downscale(state, year, urban, rural):
    folder, prefix = state_inputs(state)
    table = pd.read_csv(folder / f"{prefix}_{scenario}_params.csv")
    params = table.set_index("Year").loc[year]  # the year you are projecting to
    with Model(
        historical_suitability_raster=str(folder / f"{prefix}_mask_short_term.tif"),
        one_dimension_indices_file=str(folder / f"{prefix}_within_indices.txt"),
        projected_population_file=str(folder / f"{prefix}_{scenario}_popproj.csv"),
        base_urban_pop_raster=str(urban),
        base_rural_pop_raster=str(rural),
        alpha_urban=params["Alpha_Urban"],
        beta_urban=params["Beta_Urban"],
        alpha_rural=params["Alpha_Rural"],
        beta_rural=params["Beta_Rural"],
        scenario=scenario,
        state_name=state,
        projection_year=year,
        output_directory=str(output),
        write_logfile=False,
    ) as model:
        model.downscale()
    return model


def add_neighbors(model, year):
    """Save urban and rural grids that combine a state with its neighbors."""
    mosaics = mosaic_neighbors(
        year, model.metadata, model.bbox, model.state_name, model.scenario, str(output)
    )
    paths = []
    for setting, mosaic in zip(("urban", "rural"), mosaics):
        path = output / f"{model.state_name}_{setting}_{year}_mosaic.tif"
        with mosaic, rasterio.open(path, "w", **mosaic.profile) as dst:
            dst.write(mosaic.read(1), 1)
        paths.append(path)
    return paths


target = "rhode_island"
states = get_state_neighbors(target)  # includes the target

models = {}
for state in states:
    folder, prefix = state_inputs(state)
    models[state] = downscale(
        state,
        2020,
        folder / f"{prefix}_urban_2010_1km.tif",
        folder / f"{prefix}_rural_2010_1km.tif",
    )

urban, rural = add_neighbors(models[target], 2020)
downscale(target, 2030, urban, rural)
```

The 2030 result matches the published grid to within 0.00002 people in every cell.

To go further, downscale and mosaic every state in each decade, not just the target. For the whole country, run all states to a year before starting any of them on the next.

[`mosaic_neighbors`](../api/data_prep.md#population_gravity.data_prep.mosaic_neighbors) finds the neighbors, merges their results and crops them to the target state's grid. It needs a result for every neighbor in the output folder.

!!! warning "Use version 1.4.0 or later"

    In earlier versions, `mosaic_neighbors` returns a grid of zeros with `rasterio` 1.3.11 or later. If you call `rasterio.merge` yourself, pass the nodata value as `np.float32(...)`. As a regular Python number, the archive's nodata value causes the same problem.

## Things that affect long runs

**Merge order matters in legacy mode.** Legacy outputs hold small mask values just outside each state, and where states overlap the first file in the list wins. `get_state_neighbors` returns the order that reproduces the published grids. In v2 mode those cells are nodata, so the order makes no difference there.

**Small differences can grow.** Under SSP3, rural alpha reaches -2 in every state. In legacy mode this magnifies rounding error in nearly empty cells from one decade to the next. After nine linked decades in New England, one Maine cell differs from the published value by 79 people. [Benchmark results](../validation/benchmarks.md#linked-decades) has more. v2 mode ignores nearly empty cells to prevent this.
