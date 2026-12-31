"""Rebuild the data files behind the documentation site's map and charts.

The results are committed under ``docs/assets/data`` so that the site builds without the
source data. Rerun this only when the benchmarks, the sensitivity analysis or the map
change::

    python scripts/build_docs_data.py benchmarks
    python scripts/build_docs_data.py gsa --results notebooks/sa_outputs
    python scripts/build_docs_data.py map --archive /path/to/zenodo_archive

``map`` needs the Zoraghein and O'Neill (2020) archive (doi:10.5281/zenodo.3756179), and
``gsa`` needs the output of ``python -m population_gravity.sa``. Both need the ``sa``
extra installed.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "assets" / "data"
BASELINES = ROOT / "benchmarks" / "baselines"

SCENARIOS = ("SSP2", "SSP3", "SSP5")
DECADES = tuple(range(2020, 2101, 10))
MAP_CELL_KM = 4
MAP_MAX_DENSITY = 5000.0


STATE_ABBR = dict(
    pair.split(":")
    for pair in (
        "alabama:AL alaska:AK arizona:AZ arkansas:AR california:CA colorado:CO connecticut:CT "
        "delaware:DE district_of_columbia:DC florida:FL georgia:GA hawaii:HI idaho:ID illinois:IL "
        "indiana:IN iowa:IA kansas:KS kentucky:KY louisiana:LA maine:ME maryland:MD "
        "massachusetts:MA michigan:MI minnesota:MN mississippi:MS missouri:MO montana:MT "
        "nebraska:NE nevada:NV new_hampshire:NH new_jersey:NJ new_mexico:NM new_york:NY "
        "north_carolina:NC north_dakota:ND ohio:OH oklahoma:OK oregon:OR pennsylvania:PA "
        "rhode_island:RI south_carolina:SC south_dakota:SD tennessee:TN texas:TX utah:UT "
        "vermont:VT virginia:VA washington:WA west_virginia:WV wisconsin:WI wyoming:WY"
    ).split()
)


def _write(name: str, payload: dict) -> None:
    path = OUT / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, separators=(",", ":")) + "\n", encoding="utf-8")
    print(f"{path.relative_to(ROOT)}: {path.stat().st_size / 1024:.0f} KB")


def _title(state: str) -> str:
    return state.replace("_", " ").title().replace(" Of ", " of ")


def build_benchmarks() -> None:
    """Summarize the recorded benchmark ledgers."""
    sweep = pd.read_csv(BASELINES / "ssp3_all51_v1.4.0.csv")
    steps = sweep.drop_duplicates(["state", "year"])
    worst = sweep.groupby(["state", "year"])["max_abs_err"].max().unstack()
    by_state = sweep.groupby("state")
    order = by_state["max_abs_err"].max().sort_values(ascending=False).index

    states = [
        {
            "name": _title(s),
            "abbr": STATE_ABBR[s],
            "cells": int(by_state["n_within_cells"].first()[s]),
            "seconds": round(float(steps.loc[steps["state"] == s, "total_seconds"].median()), 3),
            "worst": float(f"{by_state['max_abs_err'].max()[s]:.3g}"),
            "min_r2": round(float(by_state["r_squared"].min()[s]), 6),
            "by_year": [float(f"{v:.3g}") for v in worst.loc[s, list(DECADES)]],
        }
        for s in order
    ]
    err = sweep["max_abs_err"]
    _write(
        "benchmarks.json",
        {
            "years": list(DECADES),
            "states": states,
            "summary": {
                "rasters": int(len(sweep)),
                "steps": int(len(steps)),
                "share_within_1_person": round(float((err <= 1.0).mean()), 4),
                "median_max_abs": float(err.median()),
                "min_r2": float(sweep["r_squared"].min()),
            },
        },
    )


def build_gsa(results: Path) -> None:
    """Pack Sobol indices for every state, metric, decade and factor."""
    from population_gravity.sa.metrics import METRIC_LABELS, METRIC_NAMES
    from population_gravity.sa.problem import FACTOR_SPECS, STATE_ARCHETYPES, STATE_DISPLAY_ORDER

    factors = [f.name for f in FACTOR_SPECS]
    index = pd.MultiIndex.from_product(
        [STATE_DISPLAY_ORDER, METRIC_NAMES, DECADES, factors],
        names=["state", "metric", "decade", "factor"],
    )
    sobol = pd.concat(
        [pd.read_parquet(results / s / "sobol_indices.parquet") for s in STATE_DISPLAY_ORDER]
    ).set_index(index.names).loc[index]
    budgets = pd.concat(
        [pd.read_parquet(results / s / "variance_budgets.parquet") for s in STATE_DISPLAY_ORDER]
    ).set_index(index.names[:3])

    # Values are stored as integers in thousandths, flattened in the order of `index`.
    packed = {c: [int(v) for v in np.rint(sobol[c] * 1000)] for c in ("S1", "S1_conf", "ST", "ST_conf")}
    additive = {
        m: round(float(np.mean([budgets.loc[(s, m, 2100), "sum_S1"] for s in STATE_DISPLAY_ORDER])), 3)
        for m in METRIC_NAMES
    }
    _write(
        "gsa.json",
        {
            "states": [STATE_ARCHETYPES[s]["display_name"] for s in STATE_DISPLAY_ORDER],
            "metrics": [{"id": m, "label": METRIC_LABELS[m]} for m in METRIC_NAMES],
            "decades": list(DECADES),
            "factors": [{"id": f.name, "label": f.label} for f in FACTOR_SPECS],
            "scale": 1000,
            "additive_2100": additive,
            **packed,
        },
    )


def build_map(archive: Path) -> None:
    """Aggregate the archive's state rasters into national urban and rural images.

    Each image holds urban population on its left half and rural population on its right
    half, as log-scaled density in 256 gray levels.
    """
    from PIL import Image
    import rasterio

    lower48 = []
    for folder in sorted(p for p in archive.iterdir() if (p / "inputs").is_dir()):
        if folder.name in ("alaska", "hawaii"):
            continue
        indices = next((folder / "inputs").glob("*_within_indices.txt"))
        prefix = indices.name.removesuffix("_within_indices.txt")
        with rasterio.open(folder / "inputs" / f"{prefix}_mask_short_term.tif") as src:
            rows, cols = np.divmod(np.asarray(json.loads(indices.read_text())), src.width)
            row0 = round((src.bounds.top) / 1000)
            col0 = round(src.bounds.left / 1000)
        lower48.append((folder, prefix, rows, cols, rows - row0, cols + col0))

    top = min(int(s[4].min()) for s in lower48)
    left = min(int(s[5].min()) for s in lower48)
    height = (max(int(s[4].max()) for s in lower48) - top) // MAP_CELL_KM + 1
    width = (max(int(s[5].max()) for s in lower48) - left) // MAP_CELL_KM + 1

    def national(setting: str, year: int, scenario: str) -> np.ndarray:
        grid = np.zeros((height, width))
        for folder, prefix, rows, cols, y, x in lower48:
            path = (
                folder / "inputs" / f"{prefix}_{setting}_2010_1km.tif"
                if year == 2010
                else folder / "outputs" / "model" / scenario / f"{prefix}_1km_{scenario}_{setting}_{year}.tif"
            )
            with rasterio.open(path) as src:
                values = np.clip(src.read(1)[rows, cols], 0, None)
            np.add.at(grid, ((y - top) // MAP_CELL_KM, (x - left) // MAP_CELL_KM), values)
        return grid

    frames = {}
    jobs = [("base", 2010)] + [(s, y) for s in SCENARIOS for y in DECADES]
    for scenario, year in jobs:
        grids = [national(k, year, scenario) for k in ("urban", "rural")]
        gray = [np.log1p(g / MAP_CELL_KM**2) / np.log1p(MAP_MAX_DENSITY) for g in grids]
        image = np.rint(np.clip(np.hstack(gray), 0, 1) * 255).astype(np.uint8)
        name = f"{scenario.lower()}_{year}.webp"
        (OUT / "map").mkdir(parents=True, exist_ok=True)
        Image.fromarray(image).save(OUT / "map" / name, quality=72, method=6)
        frames[f"{scenario}_{year}"] = {"file": name, "urban": round(grids[0].sum()), "rural": round(grids[1].sum())}
        print(name, (OUT / "map" / name).stat().st_size // 1024, "KB")
    _write("map/map.json", {"width": width, "height": height, "scenarios": list(SCENARIOS), "frames": frames})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="target", required=True)
    sub.add_parser("benchmarks")
    sub.add_parser("gsa").add_argument("--results", type=Path, default=ROOT / "notebooks" / "sa_outputs")
    sub.add_parser("map").add_argument("--archive", type=Path, required=True)
    args = parser.parse_args()
    if args.target == "benchmarks":
        build_benchmarks()
    elif args.target == "gsa":
        build_gsa(args.results)
    else:
        build_map(args.archive)


if __name__ == "__main__":
    main()
