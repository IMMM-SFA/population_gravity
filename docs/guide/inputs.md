# Inputs

Which inputs you need depends on what you are running.

| Input | `downscale()` | `calibrate()` |
|---|---|---|
| [Suitability raster](#suitability-raster) | Required | Required |
| [State cell indices](#state-cell-indices) | Required | Required |
| [Starting population rasters](#population-rasters) | Required | |
| [Population projections](#population-projections) | Required | |
| [Calibration rasters](#population-rasters) | | Required |
| [Grid coordinates](#grid-coordinates) | Optional | Optional |
| [YAML configuration](#yaml-configuration) | Optional | Optional |

You also need the [parameters](parameters.md) marked as required, such as `scenario` and `state_name`.

## Rules for every raster

All rasters in a run must share the same grid. The model does not check this for you, and a mismatch can place people in the wrong cells without an error.

- **Same shape, transform and coordinate system** as the suitability raster.
- **Projected coordinates in meters.** Distances come from the cell size, so a raster in degrees gives meaningless results.
- **North up, single band.** Only the first band is read.
- **Negative values count as zero.** The published files use float32's lowest value, about -3.4e38, for nodata.

The published grids use 1 km cells. The lower 48 states and the District of Columbia use `ESRI:102003`, Alaska uses `EPSG:3338` and Hawaii uses `ESRI:102007`.

## Suitability raster

`historical_suitability_raster`

:   A GeoTIFF with a value from 0.0 (nobody can live here) to 1.0 (no restriction) for each cell, based on terrain, water, protected land and land cover.

This raster is also the template. Its shape, transform, coordinate system, data type and nodata value are used for every output. Make sure it has a nodata value if you plan to use v2 mode, because without one, cells outside the state are written as NaN.

## Population rasters

Each raster holds the number of people in each cell. Urban and rural are separate files and are added together to get total population.

| Argument | Contents |
|---|---|
| `base_urban_pop_raster`, `base_rural_pop_raster` | Population in the starting year, for `downscale()` |
| `calibration_urban_year_one_raster`, `calibration_rural_year_one_raster` | Observed population in the first calibration year, for example 2000 |
| `calibration_urban_year_two_raster`, `calibration_rural_year_two_raster` | Observed population in the second calibration year, for example 2010 |

**Include people outside the state.** Cells beyond the state line still attract population, so the raster should extend at least `kernel_distance_meters` past the border and hold neighboring states' population there. The published 2010 grids already do. Model outputs do not, so you need to add neighbors before using an output as the next starting grid. [Run several decades](multi-decade.md) shows how.

## State cell indices

`one_dimension_indices_file`

:   A text file with one JSON list of integers. Each is the position of a state cell in the raster when it is flattened row by row, starting from 0 at the upper left: `row * number_of_columns + column`.

```text
[502287, 501151, 501152, 500017, ...]
```

The list does not have to be sorted, and the published ones are not. **Its order sets the order of values in 1D array and CSV outputs**, so keep the file with your results.

To build one from a boolean mask of the state:

```python
import json
import numpy as np

indices = np.flatnonzero(state_mask)  # state_mask has the raster's shape
with open("mystate_within_indices.txt", "w") as f:
    json.dump(indices.tolist(), f)
```

## Population projections

`projected_population_file`

:   A CSV with the state's urban and rural population for each scenario and year.

| Column | Type | Description |
|---|---|---|
| `Year` | integer | Four-digit year. Must include `projection_year` |
| `UrbanPop` | float | Projected urban population of the state |
| `RuralPop` | float | Projected rural population of the state |
| `Scenario` | text | Must match `scenario`, ignoring case |

Column names ignore case, and extra columns such as `TotalPop` are allowed.

```text
Year,TotalPop,UrbanPop,RuralPop,Scenario
2010,625741.0,243385.0,382356.0,SSP2
2020,636874.857,285823.067,351051.790,SSP2
```

You can skip the file and pass the totals directly with `urban_pop_proj_n` and `rural_pop_proj_n`. Give both: if either is set, the file is ignored, and the run stops if the other is missing.

## Grid coordinates

`grid_coordinates_file`

:   A CSV with `XCoord`, `YCoord` and `FID`, one row for every raster cell, where `FID` is the flattened position. You can leave this out. Coordinates are worked out from the suitability raster, and no standard output needs the file.

## YAML configuration

`config_file`

:   A YAML file with any of the model's arguments. Values passed in Python take precedence.

```yaml
historical_suitability_raster: inputs/vermont_mask_short_term.tif
one_dimension_indices_file: inputs/vermont_within_indices.txt
base_urban_pop_raster: inputs/vermont_urban_2010_1km.tif
base_rural_pop_raster: inputs/vermont_rural_2010_1km.tif
projected_population_file: inputs/vermont_SSP2_popproj.csv
output_directory: outputs
state_name: vermont
scenario: SSP2
projection_year: 2020
alpha_urban: 2.0
beta_urban: 1.7753
alpha_rural: 0.0750
beta_rural: 1.4241
```

```python
with Model(config_file="config.yml") as model:
    model.downscale()
```

The order is always the same: a value passed in Python wins, then the YAML file, then the built-in default.

!!! note "Changed in version 1.4.0"

    Earlier versions ignored YAML values for any argument with a built-in default, including `legacy_compat`, `kernel_distance_meters` and every `write_*` option. If you have older YAML files, check those settings, because they now take effect.

## Use the Zenodo archive

The [archive](https://doi.org/10.5281/zenodo.3756179) has one folder per state, named in lowercase with underscores.

```text
vermont/
├── inputs/
│   ├── vermont_mask_short_term.tif       suitability raster
│   ├── vermont_within_indices.txt        state cell indices
│   ├── vermont_coordinates.csv           grid coordinates
│   ├── vermont_{urban,rural}_2000_1km.tif
│   ├── vermont_{urban,rural}_2010_1km.tif
│   ├── vermont_SSP{2,3,5}_popproj.csv    population projections
│   └── vermont_SSP{2,3,5}_params.csv     alpha and beta
└── outputs/model/SSP{2,3,5}/
    └── vermont_1km_SSP3_{urban,rural,total}_{2020..2100}.tif
```

Three things to know before you use it:

- **Eleven regions use spaces in file names.** The folder is `rhode_island`, but its files start with `rhode island_`. The same applies to the District of Columbia, New Hampshire, New Jersey, New Mexico, New York, North Carolina, North Dakota, South Carolina, South Dakota and West Virginia.
- **Use the parameters for the year you are projecting to.** To go from 2020 to 2030, use the `Year` 2030 row of `*_params.csv`. The SSP2 files have a single row for all years.
- **2010 grids and tables differ slightly.** Cells inside the state add up to between 0.2% and 3.2% less than the 2010 row of `*_popproj.csv`, because some coastal and border cells fall outside the state indices. The first projection step absorbs the difference.
