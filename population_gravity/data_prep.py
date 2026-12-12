"""
Neighbor lookup and multi-state raster mosaicking utilities for multi-decade runs.

@author   Chris R. Vernon
@email:   chris.vernon@pnnl.gov

License:  BSD 2-Clause, see LICENSE and DISCLAIMER files
"""

from __future__ import annotations

from contextlib import ExitStack
from importlib import resources
import logging
import os
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import rasterio

import population_gravity.downscale_utilities as utils

_LOGGER = logging.getLogger("population_gravity")


def mask_raster(
    metadata: Dict[str, Any],
    file_name: str,
    raster_object: rasterio.DatasetReader,
    source_window: rasterio.windows.Window,
) -> np.ndarray:
    """Subset a mosaic using ``source_window`` and write to ``file_name``."""
    masked = raster_object.read(1, window=source_window)
    meta = metadata.copy()
    meta.update(
        {
            "height": masked.shape[0],
            "width": masked.shape[1],
            "transform": raster_object.window_transform(source_window),
        }
    )
    with rasterio.open(file_name, "w", **meta) as dest:
        dest.write(masked, indexes=1)
    return masked


def mask_raster_memory(
    metadata: Dict[str, Any],
    raster_object: rasterio.DatasetReader,
    source_window: rasterio.windows.Window,
) -> rasterio.io.DatasetWriter:
    """Subset a mosaic using ``source_window`` and return a managed in-memory dataset."""
    masked = raster_object.read(1, window=source_window)
    meta = metadata.copy()
    meta.update(
        {
            "height": masked.shape[0],
            "width": masked.shape[1],
            "transform": raster_object.window_transform(source_window),
        }
    )
    return utils.array2d_to_raster_memory(masked, meta)


def construct_file_name(
    state_name: str,
    prev_step: Any,
    designation: str,
    scenario: str,
    output_directory: str,
    run_number: Any = "",
    suffix: str = "",
    extension: str = ".tif",
) -> str:
    """Construct full file path for a state's output spatial file."""
    if len(suffix) > 0:
        fle = f"{state_name}_1km_{scenario}_{designation}_{prev_step}{suffix}{extension}"
    else:
        delim = "_" if isinstance(run_number, int) else ""
        fle = f"{state_name}_1km_{scenario}_{designation}_{prev_step}{delim}{run_number}{extension}"
    return os.path.join(output_directory, fle)


def get_state_neighbors(
    state_name: str, kernel_distance_meters: float = 150000.0
) -> List[str]:
    """Return target state and neighboring states from bundled lookup tables.

    Uses ``neighboring_states_150km.csv`` by default so square bounding-box corners
    of a 100 km buffer are fully covered. Isolated states not present in the CONUS
    table (e.g., ``alaska``, ``hawaii``) return ``[state_name.lower()]``.
    The target state is always placed first; remaining neighbors are ordered in
    reverse-alphabetical order so ``rasterio.merge(method="first")`` matches
    alphabetical last-writer-wins mosaicking.
    """
    target = state_name.strip().lower()
    csv_name = (
        "neighboring_states_100km.csv"
        if kernel_distance_meters <= 100000.0
        else "neighboring_states_150km.csv"
    )
    csv_resource = resources.files("population_gravity").joinpath("data", csv_name)
    with resources.as_file(csv_resource) as csv_path:
        df = pd.read_csv(csv_path)

    sub = df.loc[df["target_state"].str.lower() == target, "near_state"]
    if sub.empty:
        return [target]

    others = sorted({str(s).strip().lower() for s in sub.tolist() if str(s).strip().lower() != target}, reverse=True)
    return [target] + others


def construct_file_list(
    prev_step: Any,
    setting: str,
    state_name: str,
    scenario: str,
    output_directory: str,
    run_number: Any = "",
    suffix: str = "",
    kernel_distance_meters: float = 150000.0,
    template_rasters: Optional[Dict[str, Tuple[Any, ...]]] = None,
    within_indices_map: Optional[Dict[str, Sequence[int]]] = None,
    legacy_compat: bool = True,
) -> List[rasterio.DatasetReader]:
    """Open spatial files from ``prev_step`` for ``state_name`` and its neighbors.

    Prefers ``.tif`` GeoTIFF files. For ``_1d.npy``, ``_2d.npy``, or ``.csv.gz``
    files, supply per-state ``template_rasters`` (and ``within_indices_map`` for
    1D/CSV formats) keyed by lowercase state name.
    """
    out_list: List[rasterio.DatasetReader] = []
    neighbors = get_state_neighbors(
        state_name, kernel_distance_meters=kernel_distance_meters
    )
    scen_l = scenario.strip().lower()

    try:
        for nbr in neighbors:
            tif = construct_file_name(
                nbr, prev_step, setting, scen_l, output_directory, run_number, suffix, ".tif"
            )
            npy1d = construct_file_name(
                nbr, prev_step, setting, scen_l, output_directory, run_number, suffix, "_1d.npy"
            )
            npy2d = construct_file_name(
                nbr, prev_step, setting, scen_l, output_directory, run_number, suffix, "_2d.npy"
            )
            csv_gz = construct_file_name(
                nbr, prev_step, setting, scen_l, output_directory, run_number, suffix, ".csv.gz"
            )

            if os.path.isfile(tif):
                _LOGGER.info("Using '%s' for previous time step mosaic.", tif)
                out_list.append(rasterio.open(tif))
            elif os.path.isfile(npy1d):
                if not template_rasters or nbr not in template_rasters or not within_indices_map or nbr not in within_indices_map:
                    raise ValueError(
                        f"Reconstructing '{npy1d}' requires per-state template_rasters and within_indices_map for '{nbr}'."
                    )
                _LOGGER.info("Using '%s' for previous time step mosaic.", npy1d)
                array1d = np.load(npy1d)
                out_list.append(
                    utils.array_to_raster_memory(
                        template_rasters[nbr],
                        array1d,
                        within_indices_map[nbr],
                        legacy_compat=legacy_compat,
                    )
                )
            elif os.path.isfile(npy2d):
                if not template_rasters or nbr not in template_rasters:
                    raise ValueError(
                        f"Reconstructing '{npy2d}' requires template_rasters for '{nbr}'."
                    )
                _LOGGER.info("Using '%s' for previous time step mosaic.", npy2d)
                array2d = np.load(npy2d)
                out_list.append(
                    utils.array2d_to_raster_memory(
                        array2d, raster_profile=template_rasters[nbr][4]
                    )
                )
            elif os.path.isfile(csv_gz):
                if not template_rasters or nbr not in template_rasters or not within_indices_map or nbr not in within_indices_map:
                    raise ValueError(
                        f"Reconstructing '{csv_gz}' requires per-state template_rasters and within_indices_map for '{nbr}'."
                    )
                _LOGGER.info("Using '%s' for previous time step mosaic.", csv_gz)
                array1d = pd.read_csv(csv_gz, compression="gzip", sep=",")["value"].values
                out_list.append(
                    utils.array_to_raster_memory(
                        template_rasters[nbr],
                        array1d,
                        within_indices_map[nbr],
                        legacy_compat=legacy_compat,
                    )
                )
            else:
                raise FileNotFoundError(
                    f"No spatial file found for '{nbr}' (setting='{setting}', year='{prev_step}') in '{output_directory}'."
                )
    except Exception:
        for ds in out_list:
            try:
                ds.close()
            except Exception:
                pass
        raise

    return out_list


def mosaic_neighbors(
    yr: Any,
    metadata: Dict[str, Any],
    bbox: Sequence[float],
    state_name: str,
    scenario: str,
    output_directory: str,
    run_number: Any = "",
    suffix: str = "",
    res: Optional[Tuple[float, float]] = None,
    kernel_distance_meters: float = 150000.0,
    template_rasters: Optional[Dict[str, Tuple[Any, ...]]] = None,
    within_indices_map: Optional[Dict[str, Sequence[int]]] = None,
    legacy_compat: bool = True,
) -> Tuple[rasterio.io.DatasetWriter, rasterio.io.DatasetWriter]:
    """Build clipped in-memory urban and rural neighbor mosaics for ``state_name`` at year ``yr``."""
    bounds = tuple(float(x) for x in bbox)
    nodata = metadata.get("nodata", None)

    def _build_setting(setting: str) -> rasterio.io.DatasetWriter:
        datasets = construct_file_list(
            prev_step=yr,
            setting=setting,
            state_name=state_name,
            scenario=scenario,
            output_directory=output_directory,
            run_number=run_number,
            suffix=suffix,
            kernel_distance_meters=kernel_distance_meters,
            template_rasters=template_rasters,
            within_indices_map=within_indices_map,
            legacy_compat=legacy_compat,
        )
        with ExitStack() as stack:
            for ds in datasets:
                stack.enter_context(ds)
            if len(datasets) == 1:
                arr = datasets[0].read(1)
                meta = metadata.copy()
                meta.update(
                    {
                        "height": arr.shape[0],
                        "width": arr.shape[1],
                        "transform": datasets[0].transform,
                    }
                )
                return utils.array2d_to_raster_memory(arr, meta)
            return utils.mosaic_memory(
                datasets,
                metadata.copy(),
                bounds=bounds,
                res=res,
                nodata=nodata,
                method="first",
            )

    urban_mask_file = _build_setting("urban")
    rural_mask_file = _build_setting("rural")
    return urban_mask_file, rural_mask_file
