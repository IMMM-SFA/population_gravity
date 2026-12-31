# Sensitivity analysis results

**Two factors do most of the work: how fast the urban population grows, and how strongly urban areas attract people (`alpha_urban`).** They also depend on each other, so neither can be studied alone. Rural growth takes over in rural states. The mask and neighboring population matter little for statewide patterns.

These results are for 2100 unless stated otherwise. [Approach](approach.md) explains the factors, outcomes and indices.

## Explore the results

<figure class="pg-chart" data-pg-chart="explorer"></figure>

To see interactions, switch between the total and direct indices. If a factor's value drops sharply, it works mainly in combination with others. Values can fall slightly outside 0 to 1 because they are estimates.

## What we found

### Urban growth rate drives how much land is settled

Whether the urban population grows or shrinks accounts for 82% to 97% of the variance in urban footprint in every state. In decline, the model empties low-density cells first, so crossing zero growth changes the settled area abruptly.

### Urban alpha drives clustering

`alpha_urban` has the largest total effect on clustering (Moran's I) in seven of the eight states, with $S_T$ from 0.70 to 0.83. In the eighth, Vermont, urban growth edges ahead, 0.51 to 0.49. It also leads when whole maps are compared: it ranks first in all eight states for the main spatial modes, which cover 87% to 95% of the variation between maps.

### Factors act together

Interactions account for 10% of the variance in urban footprint, about a quarter for the Gini coefficient, and half for the urban-rural correlation.

<figure class="pg-chart" data-pg-chart="additive"></figure>

Urban alpha paired with urban growth is the strongest pair for the Gini coefficient in every state, with $S_2$ from 0.09 to 0.22. The reason is the switch between growth and decline. In growth, a high alpha concentrates people in cities. In decline, the same alpha decides which places empty first. The 95% interval excludes zero in every state but West Virginia.

<figure class="pg-figure" markdown>
[![Heatmaps and network diagrams of pairwise interactions for the Gini coefficient in Vermont, Delaware, California and Hawaii. The pair of urban alpha and urban growth rate stands out in all four.](../figures/gsa_second_order_interactions.png)](../figures/gsa_second_order_interactions.png)
<figcaption>Second-order indices for the Gini coefficient in 2100. An asterisk marks pairs whose 95% interval excludes zero. Select the figure to enlarge it.</figcaption>
</figure>

### Some factors matter only in combination

Judged by direct effect, urban beta looks unimportant: it explains at most 6% of the variance in urban clustering. Its total effect reaches 31%, in Florida. Rural beta behaves the same way for the urban-rural correlation, with almost no direct effect and a total effect of 16% to 29%. Changing one factor at a time would miss both.

### Rural states are different

In Vermont and West Virginia, where at least half of residents are rural, the rural growth rate has the largest effect on how far the population pattern shifts from 2010, with $S_T$ of 0.74 and 0.62. In the other six states it is at most 0.13, and urban growth leads with 0.86 to 0.92.

### Interactions build up over the century

A single decade understates how much factors interact. The share of Gini variance that comes from interactions rises between 2020 and 2100 in every state, most of all in rural ones.

| State | 2020 | 2050 | 2100 |
|---|---:|---:|---:|
| Vermont | 7% | 12% | 25% |
| West Virginia | 8% | 13% | 24% |
| Delaware | 12% | 18% | 28% |
| Virginia | 14% | 18% | 25% |
| Florida | 17% | 18% | 23% |
| Hawaii | 19% | 22% | 27% |
| California | 19% | 21% | 24% |
| Washington | 19% | 19% | 21% |

### Statewide, the mask, radius and neighbors matter little

For the Gini coefficient, mask strength, neighborhood radius and neighboring population each have a total effect of 0.04 or less in every state. There are exceptions elsewhere: the radius reaches 0.17 for Vermont's centroid shift, and mask strength reaches 0.16 for West Virginia's.

## Where each factor matters

The factor with the largest effect differs by place. Urban growth leads in 54% to 86% of tiles, depending on the state. Urban alpha leads in only 5% to 16% of tiles, but those hold 12% to 29% of the people. Rural growth leads in 37% of Vermont's tiles and 20% of West Virginia's.

<figure class="pg-figure" markdown>
[![Maps of eight states colored by the factor with the largest total effect in each tile. Urban growth rate covers most of each state.](../figures/gsa_dominant_driver_maps.png)](../figures/gsa_dominant_driver_maps.png)
<figcaption>The factor with the largest total effect on each tile's population in 2100. Select the figure to enlarge it.</figcaption>
</figure>

Interactions are not evenly spread either. The next maps show the share of each tile's variance that comes from factors acting together.

<figure class="pg-figure" markdown>
[![Maps of eight states showing the share of variance from interactions in each tile.](../figures/gsa_spatial_interaction_hotspots.png)](../figures/gsa_spatial_interaction_hotspots.png)
<figcaption>Share of variance from interactions in each tile, 2100. Select the figure to enlarge it.</figcaption>
</figure>

Principal components summarize how whole maps vary. In California, the first component, 68% of the variation, follows the Bay Area and Los Angeles and responds mainly to urban alpha. The third, 8%, picks out the eastern border. It is the only one of the first three that responds clearly to the population of neighboring states.

<figure class="pg-figure" markdown>
[![Maps of California's first three spatial modes, with bar charts of the factors that drive each one.](../figures/gsa_california_eof_sobol.png)](../figures/gsa_california_eof_sobol.png)
<figcaption>The first three spatial modes for California in 2100, with the direct (solid) and total (hatched) effect of each factor. Select the figure to enlarge it.</figcaption>
</figure>

## What to do with this

- **Calibrate alpha and beta together,** and put the most effort into the urban pair.
- **Treat the growth rate as part of the uncertainty.** Small errors around zero growth can change the settled area more than any gravity parameter.
- **Do not vary one factor at a time.** It hides the effect of beta and of the neighborhood radius.
- **Match the effort to the state.** In mostly rural states, uncertainty in rural growth deserves as much attention as urban.
- **Test across the whole century.** One decade shows less interaction than nine.

The [original walkthrough](../GLOBAL_SENSITIVITY_ANALYSIS_WALKTHROUGH.md) has more figures, and the [notebook](https://github.com/IMMM-SFA/population_gravity/blob/main/notebooks/global_sensitivity_analysis.ipynb) has the full analysis.
