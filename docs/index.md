---
template: home.html
title: population_gravity
hide:
  - navigation
  - toc
---

## What goes in and what comes out

You give the model a state's projected urban and rural population, a starting population grid, and a map of where people can live. It returns an urban, a rural and a total population grid for the target year, and each one adds up to the state total you supplied.

| You need | You get |
|---|---|
| Urban and rural population grids for the starting year | Urban, rural and total population per 1 km cell |
| A suitability mask from 0 to 1 | GeoTIFF, NumPy or CSV files |
| Projected state urban and rural totals | Optional suitability grids that show why cells changed |
| Four gravity parameters, or two historical grids to calibrate them | A calibration file, if you calibrate |

[Inputs](guide/inputs.md), [parameters](guide/parameters.md) and [outputs](guide/outputs.md) describe each one in full.

## Find your way

<div class="pg-ways" markdown>

[Install the package](getting-started/installation.md)
:   Python 3.10 or later, from GitHub.

[Run the quickstart](getting-started/quickstart.md)
:   Downscale Vermont to 2020 with data that ships in the package. No downloads.

[Run several decades](guide/multi-decade.md)
:   Pass each decade's result, with its neighbors, into the next.

[Read the API reference](api/index.md)
:   Every public class and function, with types and defaults.

</div>

## How well it has been tested

**It reproduces the published results.** We reran the SSP3 scenario for all 50 states and the District of Columbia through 2100 and compared each grid with the published one. In 94% of the 1,377 grids, every cell is within one person. [See the benchmark results](validation/benchmarks.md).

**We know what drives it.** Across 85,120 century-long simulations in eight states, the urban growth rate and the urban attraction parameter, alpha, explain most of the variation in where people end up, and they act strongly together. [See the sensitivity results](sensitivity/results.md).
