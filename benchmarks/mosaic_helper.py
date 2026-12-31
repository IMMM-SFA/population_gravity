"""Non-invasive neighbor mosaicking helper for multi-decade benchmarking.

Because ``population_gravity/data_prep.py`` is currently non-functional and we
keep ``population_gravity/`` strictly untouched during baseline benchmarking,
this module builds properly clipped 100 km neighbor mosaic rasters for
``2030..2100`` projections without modifying package code.
"""

from __future__ import annotations

from contextlib import ExitStack
from pathlib import Path
from typing import Dict, Iterable, Tuple

import numpy as np
import rasterio
from rasterio.merge import merge

from benchmarks.catalog import ZenodoCatalog


def build_neighbor_mosaic(
    catalog: ZenodoCatalog,
    target_state: str,
    prev_year: int,
    setting: str,
    out_path: Path,
    override_rasters: Dict[str, Path] | None = None,
    scenario: str = "SSP3",
    kernel_km: int = 150,
) -> Tuple[Path, Dict[str, str]]:
    """Mosaic ``target_state`` + its neighbors from ``prev_year`` and clip to target extent.

    Parameters
    ----------
    catalog:
        Zenodo archive catalog.
    target_state:
        Target region name (underscore lowercase).
    prev_year:
        Previous decade (e.g. ``2020`` when preparing inputs for ``2030``).
    setting:
        Either ``"urban"`` or ``"rural"``.
    out_path:
        Destination GeoTIFF path for the clipped mosaic.
    override_rasters:
        Optional mapping ``{state_name: path_to_prev_year_tif}`` used for
        closed-loop runs. Any neighbor not present in ``override_rasters``
        falls back to the Zenodo reference raster for ``prev_year`` (acting as
        an external boundary condition for regional clusters).
    scenario:
        Scenario name (default ``"SSP3"``).
    kernel_km:
        Neighbor lookup radius in km (default ``100``).

    Returns
    -------
    (out_path, source_provenance)
        ``source_provenance`` maps each mosaicked neighbor state to ``"model"``
        (from ``override_rasters``) or ``"zenodo_ref"``.
    """
    override_rasters = override_rasters or {}
    target_paths = catalog.resolve_state(target_state)
    neighbors = catalog.get_neighbors(target_state, kernel_km=kernel_km)

    with rasterio.open(target_paths.mask_raster) as tmpl:
        target_meta = tmpl.meta.copy()
        target_bounds = tmpl.bounds
        target_h = tmpl.height
        target_w = tmpl.width
        target_res = tmpl.res
        target_nodata = tmpl.nodata

    provenance: Dict[str, str] = {}
    raster_paths: list[Path] = []
    for n in neighbors:
        if n in override_rasters:
            raster_paths.append(Path(override_rasters[n]))
            provenance[n] = "model"
        else:
            npth = catalog.resolve_state(n).reference_raster(scenario, setting, prev_year)
            raster_paths.append(npth)
            provenance[n] = "zenodo_ref"

    with ExitStack() as stack:
        datasets = [stack.enter_context(rasterio.open(p)) for p in raster_paths]
        if len(datasets) == 1:
            # Isolated states (alaska, hawaii): read directly to avoid unnecessary regrid
            arr = datasets[0].read(1)
            out_transform = datasets[0].transform
        else:
            merged, out_transform = merge(
                datasets,
                bounds=target_bounds,
                res=target_res,
                # A float32 scalar: rasterio >= 1.3.11 rejects this value as a Python float
                nodata=None if target_nodata is None else np.float32(target_nodata),
            )
            arr = merged[0]

    if arr.shape != (target_h, target_w):
        raise ValueError(
            f"Mosaic shape mismatch for {target_state} {prev_year} {setting}: "
            f"got {arr.shape}, expected {(target_h, target_w)}"
        )

    out_meta = target_meta.copy()
    out_meta.update(
        {
            "driver": "GTiff",
            "count": 1,
            "height": target_h,
            "width": target_w,
            "transform": out_transform,
            "dtype": "float32",
            "nodata": target_nodata,
            "compress": "lzw",
        }
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(out_path, "w", **out_meta) as dst:
        dst.write(arr.astype(np.float32), 1)

    return out_path, provenance
