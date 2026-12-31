# API reference

This reference is built from the docstrings and type hints in the source code. Names that begin with an underscore are internal and are not listed.

Most people need only [`Model`](model.md):

```python
from population_gravity import Model
```

## Core

| Page | What it covers |
|---|---|
| [`Model`](model.md) | Configure, downscale and calibrate |
| [`ReadConfig`](read_config.md) | Settings, checks and cached inputs |
| [Projection](projection.md) | `ProcessStep`, `pop_projection` and output files |
| [Calibration](calibration.md) | Grid search and optimizer |
| [Suitability and rasters](utilities.md) | `compute_suitability_2d`, `allocate_population` and raster helpers |
| [Neighbor mosaics](data_prep.md) | Neighboring states and merging |
| [Logging](logger.md) | Screen and file logging |

`Model`, `ReadConfig`, `ProcessStep`, `join_coords_to_value` and `__version__` can be imported directly from `population_gravity`.

## Sensitivity analysis

These need the `sa` [extra](../getting-started/installation.md#optional-extras).

| Page | What it covers |
|---|---|
| [Factors and samples](sa_problem.md) | The nine factors and how they are sampled |
| [Runner](sa_runner.md) | `run_state_gsa`, `run_multi_state_gsa`, `load_state_results` |
| [Engine](sa_engine.md) | Nine-decade simulator |
| [Metrics](sa_metrics.md) | Population pattern measures and spatial indices |
| [Plotting](sa_plotting.md) | Figures |
