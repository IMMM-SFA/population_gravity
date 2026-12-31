# Install

`population_gravity` needs Python 3.10 or later. It is tested on Python 3.11, 3.12 and 3.13, and it is installed from GitHub rather than PyPI.

```bash
python -m pip install "git+https://github.com/IMMM-SFA/population_gravity.git@main"
```

To pin a release, replace `main` with a tag such as `v1.4.0`.

Check that it worked:

```bash
python -c "import population_gravity; print(population_gravity.__version__)"
```

## Optional extras

| Extra | Adds | Install when you want to |
|---|---|---|
| `sa` | SALib, Matplotlib, seaborn, PyArrow, tqdm, Jupyter | Run the [sensitivity analysis](../sensitivity/run.md) or the notebooks |
| `dev` | pytest, pytest-cov | Run the tests |
| `docs` | Zensical, mkdocstrings | [Build this site](../about/contributing.md) |

Extras need a copy of the repository or the `package[extra]` form:

=== "From a clone"

    ```bash
    git clone https://github.com/IMMM-SFA/population_gravity.git
    cd population_gravity
    python -m pip install -e ".[dev,sa]"
    ```

=== "Directly from GitHub"

    ```bash
    python -m pip install "population_gravity[sa] @ git+https://github.com/IMMM-SFA/population_gravity.git@main"
    ```

## Get the full dataset

The package includes inputs for Vermont only. Inputs and published outputs for all 50 states and the District of Columbia, for scenarios SSP2, SSP3 and SSP5, are archived on Zenodo:

[Download the archive (doi:10.5281/zenodo.3756179)](https://doi.org/10.5281/zenodo.3756179){ .md-button }

The benchmarks and the sensitivity analysis look for the unpacked archive in the `POPGRAV_DATA_DIR` environment variable:

```bash
export POPGRAV_DATA_DIR=/path/to/zoraghein-oneill_population_gravity_inputs_outputs
```
