# How the model works

Each run moves one state forward by one time step, usually ten years. Urban and rural population are handled separately, in three stages: score every cell, apply the mask, and allocate the change.

## 1. Score each cell

A cell's suitability depends on how many people live nearby and how far away they are. For cell $i$:

$$
S_i = \sum_{j \,:\, 0 < d_{ij} \le R} P_j^{\,\alpha} \, e^{-\beta d_{ij}}
$$

- $P_j$ is the total population, urban plus rural, of neighboring cell $j$ in the starting year.
- $d_{ij}$ is the distance between the cells in kilometers.
- $R$ is the neighborhood radius, 100 km by default. The cell itself is not counted.

Two parameters shape the result, and urban and rural each have their own pair.

| Parameter | Meaning | Low values | High values |
|---|---|---|---|
| Alpha, $\alpha$ | How strongly nearby population attracts people | Negative: sparse surroundings score higher, so growth spreads out | Positive: dense surroundings score higher, so growth concentrates |
| Beta, $\beta$ | How quickly influence fades with distance | Near zero: the whole neighborhood counts. Negative: distant cells count more | Only the nearest cells count |

When beta is 0, distance has no effect inside the neighborhood, and growth spreads evenly right up to its edge. The published SSP5 scenario does this for urban areas from 2050, which is why its maps show 100 km discs around cities.

Neighboring states matter. The starting grids include a buffer of about 100 km beyond the state line, so Albany can pull on western Vermont.

## 2. Apply the mask

Suitability is multiplied by the mask $M_i$, a value from 0 to 1 that reflects terrain, water, protected land and land cover. Cells with a mask of 0 receive no growth.

## 3. Allocate the change

The model compares the projected state total with the starting total and distributes only the difference, $\Delta P$. Growth and decline follow different rules.

Growth
:   Shared in proportion to suitability, so better cells gain more:

    $$P_i^{\text{new}} = P_i + \Delta P \, \frac{M_i S_i}{\sum_k M_k S_k}$$

Decline
:   Shared in proportion to the *inverse* of suitability, so the least suitable cells lose the most. Cells that would drop below zero are set to zero, and the remainder is taken from the others until none is negative.

The state total always matches the projection you supplied.

!!! note "Decline empties the fringe quickly"

    Because decline uses the inverse, even a small loss can clear most low-density cells. In the published SSP3 run, Vermont's urban population falls 1.3% between 2020 and 2030, while the number of cells with urban residents falls from 22,205 to 931. The switch between growth and decline is also the largest source of interaction in the [sensitivity analysis](../sensitivity/results.md).

## Choose a mode

`legacy_compat` selects between reproducing the 2020 publication and correcting known numerical problems in it.

| | `legacy_compat=True` (default) | `legacy_compat=False` (v2 mode) |
|---|---|---|
| Use it to | Reproduce or extend the published results | Start new work |
| Cells outside the state | Keep the mask's values, 0 to 1 | Nodata |
| Tiny populations when alpha is negative | Used as they are, so a cell with a trillionth of a person can dominate | Ignored below `pop_min_threshold`, 0.01 people by default |
| Empty cells when alpha is 0 | Weigh the same as populated cells | Weigh nothing |
| Precision | Powers rounded to float32 | float64 throughout |
| Populated cells with a mask of 0, during decline | Use the state's mean mask value | Use 1 |

The choice changes results, not only file contents. For Rhode Island under SSP3, switching to v2 mode for 2020 and 2030 leaves the 2030 urban grid nearly unchanged but shifts one rural cell by almost 900 people.

Use one mode for a whole sequence of decades.

## How it is computed

A direct sum would visit about 31,000 neighbors for every cell. Instead, the model evaluates the sum as a two-dimensional convolution with a fast Fourier transform. Extreme values, which negative alpha can produce, are added exactly so that rounding error cannot spread to ordinary cells. A decade takes less than half a second for a typical state. [`compute_suitability_2d`](../api/utilities.md#population_gravity.downscale_utilities.compute_suitability_2d) has the details.
