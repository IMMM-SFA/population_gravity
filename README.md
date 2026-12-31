[![build](https://github.com/IMMM-SFA/population_gravity/actions/workflows/build.yml/badge.svg)](https://github.com/IMMM-SFA/population_gravity/actions/workflows/build.yml)
[![docs](https://github.com/IMMM-SFA/population_gravity/actions/workflows/docs.yml/badge.svg)](https://immm-sfa.github.io/population_gravity/)
[![codecov](https://codecov.io/gh/IMMM-SFA/population_gravity/branch/main/graph/badge.svg)](https://codecov.io/gh/IMMM-SFA/population_gravity)
[![release](https://img.shields.io/github/v/release/IMMM-SFA/population_gravity)](https://github.com/IMMM-SFA/population_gravity/releases)
[![python](https://img.shields.io/badge/python-3.10%2B-blue)](https://immm-sfa.github.io/population_gravity/getting-started/installation/)
[![license](https://img.shields.io/badge/license-BSD--2--Clause-blue)](LICENSE)
[![DOI](https://zenodo.org/badge/191455756.svg)](https://zenodo.org/badge/latestdoi/191455756)

# population_gravity

**Downscale state-level urban and rural population projections to a 1 km grid.**

`population_gravity` takes a state's projected urban and rural population and allocates it to 1 km grid cells. Each cell is scored by the population around it, how far away that population is, and whether the land can be lived on. Two parameters control the scoring: alpha, how strongly nearby population attracts people, and beta, how quickly that attraction fades with distance. Both can be calibrated from historical grids and adjusted to represent different scenarios.

### [Read the documentation](https://immm-sfa.github.io/population_gravity/)

| | |
|---|---|
| [Quickstart](https://immm-sfa.github.io/population_gravity/getting-started/quickstart/) | Run the model on data that ships with the package |
| [How the model works](https://immm-sfa.github.io/population_gravity/guide/how-it-works/) | The method, and how to choose between legacy and v2 mode |
| [Inputs](https://immm-sfa.github.io/population_gravity/guide/inputs/), [parameters](https://immm-sfa.github.io/population_gravity/guide/parameters/), [outputs](https://immm-sfa.github.io/population_gravity/guide/outputs/) | Every file and setting in detail |
| [Calibration](https://immm-sfa.github.io/population_gravity/guide/calibration/), [multi-decade runs](https://immm-sfa.github.io/population_gravity/guide/multi-decade/) | Step-by-step guides |
| [Benchmark results](https://immm-sfa.github.io/population_gravity/validation/benchmarks/) | How closely the model reproduces the published projections |
| [Sensitivity analysis](https://immm-sfa.github.io/population_gravity/sensitivity/results/) | Which parameters matter most, and where |
| [API reference](https://immm-sfa.github.io/population_gravity/api/) | Every public class and function |

## Install

Requires Python 3.10 or later.

```bash
python -m pip install "git+https://github.com/IMMM-SFA/population_gravity.git@main"
```

From a clone, you can add optional extras: `sa` for the sensitivity analysis and notebooks, `dev` for tests, and `docs` for the documentation site.

```bash
python -m pip install -e ".[dev,sa]"
```

## Use

```python
from population_gravity import Model

with Model(
    historical_suitability_raster="inputs/vermont_mask_short_term.tif",
    one_dimension_indices_file="inputs/vermont_within_indices.txt",
    base_urban_pop_raster="inputs/vermont_urban_2010_1km.tif",
    base_rural_pop_raster="inputs/vermont_rural_2010_1km.tif",
    projected_population_file="inputs/vermont_SSP2_popproj.csv",
    scenario="SSP2",
    state_name="vermont",
    projection_year=2020,
    alpha_urban=2.0,
    beta_urban=1.7753,
    alpha_rural=0.0750,
    beta_rural=1.4241,
    output_directory="outputs",
) as model:
    model.downscale()
```

This writes urban, rural and total population for 2020 as GeoTIFFs. The [quickstart](https://immm-sfa.github.io/population_gravity/getting-started/quickstart/) has a version that runs without downloading anything. Inputs for every state are [archived on Zenodo](https://doi.org/10.5281/zenodo.3756179).

## Results at a glance

- **Reproduces the published projections.** Across all 50 states and the District of Columbia, 94% of 1,377 SSP3 grids match the published ones to within one person in every cell. [Benchmark results](https://immm-sfa.github.io/population_gravity/validation/benchmarks/)
- **Fast.** The median state takes 0.4 seconds per decade. A national run to 2100 takes about 13 minutes on one machine.
- **Sensitivity is understood.** In 85,120 century-long simulations of eight states, urban growth and urban alpha have the largest effects and interact strongly. [Sensitivity results](https://immm-sfa.github.io/population_gravity/sensitivity/results/)

## Notebooks

- [Full population pipeline](notebooks/full_population_pipeline.ipynb): calibrate, project and map Vermont from 2000 to 2100.
- [Global sensitivity analysis](notebooks/global_sensitivity_analysis.ipynb): the eight-state analysis, step by step.

## Cite

> Zoraghein, H., & O'Neill, B. C. (2020). US state-level projections of the spatial distribution of population consistent with Shared Socioeconomic Pathways. *Sustainability*, 12(8), 3374. https://doi.org/10.3390/su12083374

[Related data, papers and software](https://immm-sfa.github.io/population_gravity/about/cite/)

## Contribute

Report problems and suggest changes in [issues](https://github.com/IMMM-SFA/population_gravity/issues). Run `pytest` before you open a pull request. [Contribute to the docs](https://immm-sfa.github.io/population_gravity/about/contributing/) explains how to preview the site.

Released under the [BSD 2-Clause license](LICENSE). See also the [disclaimer](DISCLAIMER).
