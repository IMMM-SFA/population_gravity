# Sensitivity analysis approach

The model's parameters are uncertain, and they interact. This analysis asks which of them matter most to where people end up, whether they act alone or together, and whether the answer changes from place to place or over time.

We varied nine factors at once across their plausible ranges, ran the model from 2010 to 2100 for each combination, and measured how the resulting population patterns differed.

## At a glance

| | |
|---|---|
| Factors | 9, varied together |
| States | 8 |
| Period | 2010 to 2100, nine linked decades |
| Simulations | 10,640 per state, 85,120 in total |
| Outcomes | 23 measures of population pattern each decade, plus maps for 2020, 2050 and 2100 |
| Methods | Sobol, Morris and Borgonovo indices, spatial modes |
| Model mode | v2 mode: `legacy_compat=False`, `pop_min_threshold=0.01` |

## Factors

Each factor is drawn uniformly and independently from its range. The first four ranges match the calibration limits.

| Factor | Symbol | Range | What it represents |
|---|---|---|---|
| `alpha_urban` | $\alpha_u$ | -2 to 2 | How strongly nearby population attracts urban residents |
| `beta_urban` | $\beta_u$ | -0.5 to 2 per km | How quickly that attraction fades with distance |
| `alpha_rural` | $\alpha_r$ | -2 to 2 | The same as urban alpha, for rural residents |
| `beta_rural` | $\beta_r$ | -0.5 to 2 per km | The same as urban beta, for rural residents |
| `kernel_distance_km` | $R_k$ | 10 to 100 km | Neighborhood radius |
| `urban_decadal_rate` | $g_u$ | -8% to 16% per decade | Growth of the state's urban population |
| `rural_decadal_rate` | $g_r$ | -25% to 8% per decade | Growth of the state's rural population |
| `mask_strength` | $\gamma_m$ | 0 to 2 | Exponent on the suitability mask. 0 ignores it except where nobody can live, 1 is standard, 2 exaggerates it |
| `buffer_pop_mult` | $\lambda_b$ | 0.5 to 1.5 | Multiplier on the population of neighboring states |

Both growth ranges include zero on purpose, because the model [handles growth and decline differently](../guide/how-it-works.md#3-allocate-the-change).

## States

The eight states cover rural and urban populations, small and large areas, and strong and weak ties to their neighbors.

| State | Cells | Urban share, 2010 | Neighboring population relative to the state's | Tile size |
|---|---:|---:|---:|---:|
| Vermont | 24,905 | 39% | 14.9× | 5 km |
| Delaware | 5,119 | 83% | 19.3× | 5 km |
| West Virginia | 62,750 | 49% | 14.4× | 5 km |
| Hawaii | 16,651 | 92% | 0.03× | 5 km |
| Virginia | 103,598 | 75% | 3.6× | 10 km |
| Florida | 146,655 | 91% | 0.1× | 10 km |
| California | 409,383 | 95% | 0.1× | 10 km |
| Washington | 174,870 | 84% | 0.5× | 10 km |

## Outcomes

We track 23 measures in ten groups for each decade, computed over the cells of the state. Most have separate versions for total, urban and rural population.

| Measure | Versions | What it tells you |
|---|---|---|
| Gini coefficient | Total, urban, rural | How unequally people are spread. 1 means everyone is in one cell |
| Entropy | Total, urban, rural | How evenly people are spread. 1 means perfectly even |
| Footprint | Total, urban, rural | Share of cells with at least one person |
| Top 1% share | Total, urban | Share of people in the most populated 1% of cells |
| 99th percentile density | Total, urban | Density of a very populated cell |
| Moran's I | Total, urban | How strongly similar cells cluster together |
| Centroid shift | Total, urban | Distance the center of population has moved since 2010, in km |
| Dispersion radius | Total | Typical distance from the center of population, in km |
| Redistribution | Total, urban, rural | Share of people who would have to move to restore the 2010 pattern |
| Urban share and urban-rural correlation | One each | Share of people who are urban, and how much urban and rural cells coincide |

For 2020, 2050 and 2100 we also keep the population of every 1 km cell from 1,024 independent runs, and of every 5 or 10 km tile from all Sobol runs.

## Methods

Sobol indices
:   Split the variance of an outcome among the factors. The **first-order index**, $S_1$, is the share a factor explains by itself. The **total-order index**, $S_T$, adds every interaction it takes part in. A large gap between them means the factor matters mainly in combination. **Second-order indices**, $S_2$, identify the pairs responsible.

    These need $N(2D+2)$ runs. With $N = 512$ and $D = 9$ factors, that is 10,240 per state. Confidence intervals come from 500 bootstrap resamples.

Morris screening
:   Changes one factor at a time from 40 random starting points, for 400 more runs per state. It gives a separate check on the ranking and shows whether raising a factor raises or lowers an outcome.

Borgonovo delta
:   Compares whole distributions, not only variance, so it is reliable when outcomes are skewed. It reuses the Sobol runs.

Spatial analysis
:   Computes Sobol indices for each tile to map what drives population in each place. Principal components then find the main ways in which whole maps vary, and Sobol indices for those components are averaged, weighted by the variance each explains.

## Checks

- **Enough samples.** Between $N = 64$ and $N = 512$, confidence intervals for total-order indices shrank by a factor of 2.9 to 3.1, about what theory predicts.
- **Nobody lost.** State totals matched their targets to within $6.4 \times 10^{-16}$, relative, in every run.
- **Faster engine, same answer.** The analysis uses its own [engine](../api/sa_engine.md), 5 to 12 times faster than the standard one. Allocated populations agree with it to within $7.2 \times 10^{-11}$, relative.
- **A known zero.** In 2020, one step in, rural factors cannot yet affect urban patterns. Their estimated effect is exactly 0.

## Limits

- **Results depend on the ranges.** A wider range makes a factor look more important. Growth rates in particular are treated as unknown across a broad range, while a given scenario would fix them.
- **Factors are independent here.** Real scenarios move them together.
- **Neighbors are frozen.** Population outside the state stays at its 2010 level, times the multiplier, for the whole century.
- **Second-order intervals are wide.** Treat individual $S_2$ values as approximate. Three-way and higher interactions cannot be separated reliably at this sample size.
- **It describes v2 mode.** Legacy mode responds differently when alpha is negative or zero.

The runs were made with version 1.2.0. The gravity calculations have not changed since.
