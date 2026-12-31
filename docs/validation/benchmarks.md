# Benchmark results

We reran the published SSP3 scenario and compared every grid, cell by cell, with the one Zoraghein and O'Neill released in 2020. The comparison covers all 50 states and the District of Columbia for nine decades, 2020 to 2100: 459 runs and 1,377 grids.

## Accuracy

- **94% of grids match within one person in every cell.** In the median grid, the largest difference in any cell is 0.001 people.
- **42 of 51 regions stay within one person** in every cell of every grid through 2100, and 48 stay within ten.
- **For 2020, 44 of 51 regions match within 0.01 people.** All but Colorado and Pennsylvania match within 0.21.
- **The lowest R² of any grid is 0.9996.**
- **No grid contains a negative or missing value** inside a state.

Each decade in this comparison starts from the published result for the decade before, so errors do not build up. [Linked decades](#linked-decades) covers what happens when they can.

<figure class="pg-chart" data-pg-chart="error-map"></figure>

### Where it differs, and why

Nine regions have at least one cell that differs by more than one person. The [diagnostic report](../DIAGNOSTIC_REPORT.md) traces the differences to the archived data rather than to the model code.

| Region | Largest difference | Cause |
|---|---|---|
| Colorado | 321 people | The published grids were made with a slightly different suitability mask from the one in the archive |
| Pennsylvania | 43 people | Same as Colorado |
| Oregon | 159 people | Merge order at the state border, 2030 rural |
| Missouri, Tennessee, Alabama, Kentucky, Wisconsin, Nebraska | 1.3 to 8.5 people | Merge order at the state border |

Merge order matters because published grids hold mask values just outside each state. Where neighbors overlap, those values can replace tiny populations, and a negative alpha magnifies the change. Swapping the order of two of Oregon's neighbors reduces its difference from 159 people to 0.0001. [v2 mode](../guide/how-it-works.md#choose-a-mode) writes nodata there instead, which removes the problem.

### Linked decades

When each decade starts from the model's own previous result, small differences can grow.

| Test | Urban, largest difference | Rural, largest difference |
|---|---:|---:|
| Hawaii alone, 2010 to 2100 | 0.03 people | 0.02 people |
| Six New England states together, 2010 to 2100 | 0.10 people | 79 people |

Hawaii stays accurate for all nine decades. In New England, urban grids do too, but rural differences grow late in the century, reaching 79 people in one Maine cell in 2100. The lowest rural R² is still 0.997.

The cause is SSP3's rural alpha of -2. It turns a cell with almost nobody into one with an enormous weight, which magnifies rounding error each decade. v2 mode ignores cells with fewer than 0.01 people to prevent this.

### Other setups

The published grids are matched most closely by the software of their time. With NumPy 1.26 and rasterio 1.3.9, in December 2026, the median largest difference was 0.00003 people and 49 of 51 regions matched 2020 within 0.00025. Newer libraries round slightly differently. The counts of regions within one and ten people, and the nine exceptions, are the same either way.

Versions 1.3.0 and 1.4.0 give identical results on the same setup.

## Speed

Version 1.2.0 replaced the original neighbor-by-neighbor calculation with a fast Fourier transform. It runs 4.6 to 9.5 times faster, with no loss of accuracy in any of 354 comparisons, and needs up to 370 MB less memory.

<figure class="pg-chart" data-pg-chart="speed" data-rows='[["Six states, separate decades",69.4,13.8],["New England, linked decades",69.0,15.0],["Hawaii, linked decades",26.7,4.9],["California, 2020 only",16.9,1.8]]'></figure>

| Suite | Runs | v1.1.2 | v1.2.0 | Speedup | Peak memory |
|---|---:|---:|---:|---:|---:|
| Six states, separate decades | 54 | 69.4 s | 13.8 s | 5.0× | 350 MB less |
| New England, linked decades | 54 | 69.0 s | 15.0 s | 4.6× | 21 MB less |
| Hawaii, linked decades | 9 | 26.7 s | 4.9 s | 5.4× | 370 MB less |
| California, 2020 only | 1 | 16.9 s | 1.8 s | 9.5× | 91 MB less |

The full national run, nine decades for all 51 regions, takes 13 minutes in one process. Alaska accounts for about five of them, because its grid has 1.5 million state cells. The median decade takes 0.4 seconds.

<figure class="pg-chart" data-pg-chart="runtime"></figure>

Size is not the whole story. The number of cells that need exact recalculation depends on the population pattern, so Utah takes about five times as long as Texas with a third of the cells.

## Calibration

`calibrate()` failed to run in v1.1.2. Since v1.2.0 it takes about 1.5 seconds per small state and recovers the published parameters.

| Region | Parameter | Published | Calibrated |
|---|---|---:|---:|
| District of Columbia | Urban alpha, beta | 2.000, 1.500 | 2.000, 1.501 |
| Rhode Island | Urban alpha, beta | 2.000, 0.461 | 2.000, 0.462 |
| Rhode Island | Rural alpha, beta | -0.342, 0.996 | -0.342, 0.996 |

## How this was measured

| | |
|---|---|
| Version | v1.4.0 for accuracy and run time by state. v1.1.2 and v1.2.0 for the speed comparison |
| Mode | `legacy_compat=True` |
| Computer | 16-core Apple silicon Mac, one process for the national run |
| Software | Python 3.13.3, NumPy 2.6.0, SciPy 1.18.1, rasterio 1.5.2. The speed comparison used Python 3.11.7, NumPy 1.26.4, SciPy 1.12.0 and rasterio 1.3.9 |
| Reference | Zenodo archive, [doi:10.5281/zenodo.3756179](https://doi.org/10.5281/zenodo.3756179) |

The recorded results are in [`benchmarks/baselines`](https://github.com/IMMM-SFA/population_gravity/tree/main/benchmarks/baselines). The [full diagnostic report](../DIAGNOSTIC_REPORT.md) documents the original audit, the defects found in v1.1.2 and how each was fixed.
