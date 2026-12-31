# Contribute to the docs

The site is built with [Zensical](https://zensical.org/). Pages are Markdown files in `docs/`, and the menu is in `mkdocs.yml`.

## Preview your changes

```bash
python -m pip install -e ".[docs]"
zensical serve
```

Open the address it prints. The page reloads when you save.

Before you open a pull request, run the same check that GitHub runs. It fails on broken links and on docstring problems:

```bash
zensical build --strict
```

Changes go live a few minutes after they are merged to `main`.

## Document code

The API reference comes from the source, so document functions there. Use NumPy style, and leave types to the annotations:

```python
def spatial_gini(values: np.ndarray) -> float:
    """
    Compute the Gini coefficient of population across cells.

    Parameters
    ----------
    values
        Population of each state cell.

    Returns
    -------
    float
        0 when every cell holds the same population, approaching 1 when one cell holds all.
    """
```

`population_gravity/tests/test_docs.py` fails if anything public lacks a docstring or type hints, or if documented parameters do not match the signature.

## Update the charts and the map

Their data is stored in `docs/assets/data`. After new benchmarks or a new sensitivity analysis, rebuild it:

```bash
python scripts/build_docs_data.py benchmarks
python scripts/build_docs_data.py gsa --results notebooks/sa_outputs
python scripts/build_docs_data.py map --archive "$POPGRAV_DATA_DIR"
```

The text on the results pages is written by hand, so check its numbers too.
