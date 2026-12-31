"""Find neighboring states and mosaic their outputs between time steps.

Author: Chris R. Vernon. License: BSD 2-Clause, see LICENSE and DISCLAIMER.
"""

from __future__ import annotations

from contextlib import ExitStack
from importlib import resources
import logging
import os
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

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
    """Write a window of an open raster to a new file.

    Parameters
    ----------
    metadata
        Rasterio metadata to base the output on. Size and transform are replaced.
    file_name
        Path of the raster to write.
    raster_object
        Open dataset to read from.
    source_window
        Window to extract.

    Returns
    -------
    numpy.ndarray
        The extracted 2D array.
    """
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
    """Copy a window of an open raster to an in-memory dataset.

    Parameters
    ----------
    metadata
        Rasterio metadata to base the output on. Size and transform are replaced.
    raster_object
        Open dataset to read from.
    source_window
        Window to extract.

    Returns
    -------
    rasterio.io.DatasetWriter
        Open in-memory dataset. Its buffer is released when the dataset is collected.
    """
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
    prev_step: Union[int, str],
    designation: str,
    scenario: str,
    output_directory: str,
    run_number: Union[int, str] = "",
    suffix: str = "",
    extension: str = ".tif",
) -> str:
    """Build the path of a state's output file.

    Parameters
    ----------
    state_name
        State name as it appears in the file name.
    prev_step
        Year in the file name.
    designation
        ``"urban"``, ``"rural"`` or ``"total"``.
    scenario
        Scenario as it appears in the file name.
    output_directory
        Directory that holds the outputs.
    run_number
        Run identifier in the file names.
    suffix
        Text that replaces ``run_number`` in the file names when given.
    extension
        File ending, for example ``".tif"`` or ``"_1d.npy"``.

    Returns
    -------
    str
        Full path of the file.
    """
    if len(suffix) > 0:
        fle = f"{state_name}_1km_{scenario}_{designation}_{prev_step}{suffix}{extension}"
    else:
        delim = "_" if isinstance(run_number, int) else ""
        fle = f"{state_name}_1km_{scenario}_{designation}_{prev_step}{delim}{run_number}{extension}"
    return os.path.join(output_directory, fle)


def get_state_neighbors(
    state_name: str, kernel_distance_meters: float = 150000.0
) -> List[str]:
    """List a state and its neighbors from the bundled lookup tables.

    Parameters
    ----------
    state_name
        Target state, lowercase with underscores.
    kernel_distance_meters
        Distance used to choose the lookup table: up to 100 km uses the 100 km table,
        anything larger the 150 km table.

    Returns
    -------
    list of str
        The target state, then its neighbors in reverse alphabetical order. That order
        makes ``rasterio.merge`` reproduce the published mosaics. States without an entry,
        such as Alaska and Hawaii, return only themselves.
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
    prev_step: Union[int, str],
    setting: str,
    state_name: str,
    scenario: str,
    output_directory: str,
    run_number: Union[int, str] = "",
    suffix: str = "",
    kernel_distance_meters: float = 150000.0,
    template_rasters: Optional[Dict[str, Tuple[Any, ...]]] = None,
    within_indices_map: Optional[Dict[str, Sequence[int]]] = None,
    legacy_compat: bool = True,
) -> List[rasterio.DatasetReader]:
    """Open the previous step's outputs for a state and its neighbors.

    For each state the first existing format is used, in the order ``.tif``, ``_1d.npy``,
    ``_2d.npy``, ``.csv.gz``.

    Parameters
    ----------
    prev_step
        Year of the outputs to open.
    setting
        ``"urban"``, ``"rural"`` or ``"total"``.
    state_name
        Target state.
    scenario
        Scenario name. Lowercased before matching file names.
    output_directory
        Directory that holds the outputs of every state.
    run_number
        Run identifier in the file names.
    suffix
        Text that replaces ``run_number`` in the file names when given.
    kernel_distance_meters
        Distance used to choose the lookup table: up to 100 km uses the 100 km table,
        anything larger the 150 km table.
    template_rasters
        Template tuple for each state, keyed by lowercase name. Needed for ``.npy`` and
        ``.csv.gz`` files.
    within_indices_map
        State indices for each state, keyed by lowercase name. Needed for ``_1d.npy`` and
        ``.csv.gz`` files.
    legacy_compat
        How cells outside a state are filled when a raster is rebuilt from an array.

    Returns
    -------
    list of rasterio.io.DatasetReader
        Open datasets, target state first. The caller must close them.

    Raises
    ------
    FileNotFoundError
        If any state has no output for ``prev_step``.
    ValueError
        If a non-GeoTIFF file is found without the information needed to rebuild it.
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
    yr: Union[int, str],
    metadata: Dict[str, Any],
    bbox: Sequence[float],
    state_name: str,
    scenario: str,
    output_directory: str,
    run_number: Union[int, str] = "",
    suffix: str = "",
    res: Optional[Tuple[float, float]] = None,
    kernel_distance_meters: float = 150000.0,
    template_rasters: Optional[Dict[str, Tuple[Any, ...]]] = None,
    within_indices_map: Optional[Dict[str, Sequence[int]]] = None,
    legacy_compat: bool = True,
) -> Tuple[rasterio.io.DatasetWriter, rasterio.io.DatasetWriter]:
    """Build urban and rural mosaics of a state and its neighbors for one year.

    Use the result as the base population for the target state's next time step.

    Parameters
    ----------
    yr
        Year of the outputs to mosaic.
    metadata
        Rasterio metadata of the target state's template (``ReadConfig.metadata``).
    bbox
        Bounds of the target state's template (``ReadConfig.bbox``).
    state_name
        Target state.
    scenario
        Scenario name.
    output_directory
        Directory that holds the outputs of every state.
    run_number
        Run identifier in the file names.
    suffix
        Text that replaces ``run_number`` in the file names when given.
    res
        Output cell size. Defaults to that of the first raster.
    kernel_distance_meters
        Distance used to choose the lookup table: up to 100 km uses the 100 km table,
        anything larger the 150 km table.
    template_rasters
        Template tuple for each state, keyed by lowercase name. Needed for ``.npy`` and
        ``.csv.gz`` files.
    within_indices_map
        State indices for each state, keyed by lowercase name. Needed for ``_1d.npy`` and
        ``.csv.gz`` files.
    legacy_compat
        How cells outside a state are filled when a raster is rebuilt from an array.

    Returns
    -------
    urban : rasterio.io.DatasetWriter
        In-memory urban mosaic clipped to ``bbox``.
    rural : rasterio.io.DatasetWriter
        In-memory rural mosaic clipped to ``bbox``.
    """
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
