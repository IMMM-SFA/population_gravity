"""Gravity suitability, population allocation, and raster input and output.

Authors: Hamidreza Zoraghein, Chris R. Vernon. License: BSD 2-Clause, see LICENSE and DISCLAIMER.
"""

from __future__ import annotations

from contextlib import ExitStack
import gzip
from typing import Any, Dict, Optional, Sequence, Tuple, Union
import weakref

import numpy as np
import pandas as pd
import rasterio
from rasterio.io import MemoryFile
from rasterio.merge import merge
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree


def get_raster_with_metadata(source_raster: str) -> Tuple[rasterio.DatasetReader, Dict[str, Any]]:
    """Open a raster and copy its metadata.

    The caller must close the returned dataset. Prefer ``rasterio.open`` as a context
    manager where possible.

    Parameters
    ----------
    source_raster
        Path to the raster.

    Returns
    -------
    dataset : rasterio.io.DatasetReader
        The open dataset.
    metadata : dict
        Copy of the dataset's metadata.
    """
    raster_obj = rasterio.open(source_raster)
    return raster_obj, raster_obj.meta.copy()


def _sanitize_gtiff_profile(profile: Dict[str, Any]) -> Dict[str, Any]:
    """Return a copy of a rasterio profile without invalid untiled GTiff options."""
    cleaned = profile.copy()
    if not cleaned.get("tiled", False):
        cleaned.pop("blockxsize", None)
    return cleaned


def _open_managed_memory_dataset(
    array: np.ndarray, profile: Dict[str, Any], band: int = 1
) -> rasterio.io.DatasetWriter:
    """Write ``array`` to a rasterio ``MemoryFile`` whose lifetime tracks the dataset."""
    memfile = MemoryFile()
    dataset = memfile.open(**_sanitize_gtiff_profile(profile))
    if array.ndim == 2:
        dataset.write_band(band, array)
    else:
        dataset.write(array)
    # Keep the backing MemoryFile alive until the dataset is garbage-collected
    weakref.finalize(dataset, memfile.close)
    return dataset


def _merge_nodata(
    raster_objects: Sequence[rasterio.DatasetReader], nodata: Optional[float] = None
) -> Optional[Any]:
    """Return the nodata value as a scalar of the rasters' own type.

    ``rasterio`` 1.3.11 and later reject float32's lowest value when it is passed, or
    stored on the dataset, as a Python float. ``merge`` then returns only zeros. A value
    of the raster's own type is accepted by every version.
    """
    value = nodata if nodata is not None else raster_objects[0].nodata
    if value is None:
        return None
    dtype = np.dtype(raster_objects[0].dtypes[0])
    with np.errstate(over="ignore"):
        typed = np.asarray(value, dtype=np.float64).astype(dtype)[()]
    # Leave values that the type cannot hold for rasterio to report.
    return typed if np.isclose(float(typed), float(value), equal_nan=True) else value


def mosaic(
    raster_list: Sequence[str], out_raster: str, source_metadata: Dict[str, Any]
) -> rasterio.DatasetReader:
    """Merge rasters into one file. Earlier rasters win where they overlap.

    Parameters
    ----------
    raster_list
        Paths of the rasters to merge, highest priority first.
    out_raster
        Path of the mosaic to write.
    source_metadata
        Rasterio metadata to base the mosaic on. Size and transform are replaced.

    Returns
    -------
    rasterio.io.DatasetReader
        The mosaic, open for reading. The caller must close it.
    """
    with ExitStack() as stack:
        raster_objects = [stack.enter_context(rasterio.open(i)) for i in raster_list]
        mosaic_arr, out_transform = merge(
            raster_objects, nodata=_merge_nodata(raster_objects)
        )

    meta = source_metadata.copy()
    meta.update(
        {
            "height": mosaic_arr.shape[1],
            "width": mosaic_arr.shape[2],
            "transform": out_transform,
        }
    )

    with rasterio.open(out_raster, "w", **meta) as dest:
        dest.write(mosaic_arr)

    return rasterio.open(out_raster)


def mosaic_memory(
    raster_objects: Sequence[rasterio.DatasetReader],
    source_metadata: Dict[str, Any],
    bounds: Optional[Tuple[float, float, float, float]] = None,
    res: Optional[Tuple[float, float]] = None,
    nodata: Optional[float] = None,
    method: str = "first",
) -> rasterio.io.DatasetWriter:
    """Merge open rasters into an in-memory dataset.

    Parameters
    ----------
    raster_objects
        Open datasets to merge, highest priority first when ``method="first"``.
    source_metadata
        Rasterio metadata to base the mosaic on. Size and transform are replaced.
    bounds
        Output bounds as ``(left, bottom, right, top)``. Defaults to the union of inputs.
    res
        Output cell size. Defaults to that of the first raster.
    nodata
        Nodata value. Defaults to that of the first raster.
    method
        Overlap rule passed to ``rasterio.merge.merge``.

    Returns
    -------
    rasterio.io.DatasetWriter
        Open in-memory dataset. Its buffer is released when the dataset is collected.
    """
    merge_kwargs: Dict[str, Any] = {"method": method}
    if bounds is not None:
        merge_kwargs["bounds"] = bounds
    if res is not None:
        merge_kwargs["res"] = res
    merge_kwargs["nodata"] = _merge_nodata(raster_objects, nodata)

    mosaic_arr, out_transform = merge(list(raster_objects), **merge_kwargs)

    meta = source_metadata.copy()
    meta.update(
        {
            "height": mosaic_arr.shape[1],
            "width": mosaic_arr.shape[2],
            "transform": out_transform,
        }
    )

    return _open_managed_memory_dataset(mosaic_arr, meta)


def create_bbox(raster_object: rasterio.DatasetReader) -> np.ndarray:
    """Get the bounds of a raster as an array.

    Parameters
    ----------
    raster_object
        Open rasterio dataset.

    Returns
    -------
    numpy.ndarray
        ``[left, bottom, right, top]``.
    """
    return np.array(
        [
            raster_object.bounds.left,
            raster_object.bounds.bottom,
            raster_object.bounds.right,
            raster_object.bounds.top,
        ]
    )


def raster_to_array(raster: str) -> np.ndarray:
    """Read the first band of a raster.

    Parameters
    ----------
    raster
        Path to the raster.

    Returns
    -------
    numpy.ndarray
        2D array of band values, with nodata cells left as stored.
    """
    with rasterio.open(raster) as src_raster:
        return src_raster.read(1)


def _populate_flat_output(
    template_raster_object: Tuple[np.ndarray, np.ndarray, int, int, Dict[str, Any]],
    input_array: np.ndarray,
    within_indices: Sequence[int],
    legacy_compat: bool = True,
) -> np.ndarray:
    """Build a 2D output array populated at ``within_indices``.

    In ``legacy_compat=True``, pixels outside ``within_indices`` retain the template
    suitability raster values (matching Zoraghein & O'Neill 2020 GeoTIFFs).
    In ``legacy_compat=False``, all pixels outside ``within_indices`` are filled
    cleanly with the raster's ``nodata`` value.
    """
    profile = template_raster_object[4]
    dtype = np.dtype(profile.get("dtype", "float32"))
    if legacy_compat:
        flat_array = template_raster_object[1].astype(dtype, copy=True)
    else:
        nodata = profile.get("nodata", None)
        fill_val = nodata if nodata is not None else np.nan
        flat_array = np.full(template_raster_object[1].shape, fill_val, dtype=dtype)

    flat_array[np.asarray(within_indices, dtype=np.int64)] = np.asarray(
        input_array, dtype=dtype
    )
    return flat_array.reshape(template_raster_object[2], template_raster_object[3])


def array_to_raster(
    template_raster_object: Tuple[np.ndarray, np.ndarray, int, int, Dict[str, Any]],
    input_array: np.ndarray,
    within_indices: Sequence[int],
    output_raster: str,
    legacy_compat: bool = True,
) -> None:
    """Write state-cell values to a GeoTIFF that matches the template.

    Parameters
    ----------
    template_raster_object
        Template as returned by ``ReadConfig.template_raster``.
    input_array
        Value of each state cell, in ``within_indices`` order.
    within_indices
        Flattened raster indices of the state cells.
    output_raster
        Path of the GeoTIFF to write.
    legacy_compat
        Keep the template's values outside the state (``True``) or fill them with nodata
        (``False``).
    """
    array = _populate_flat_output(
        template_raster_object, input_array, within_indices, legacy_compat=legacy_compat
    )
    with rasterio.open(
        output_raster, "w", **_sanitize_gtiff_profile(template_raster_object[4])
    ) as dst:
        dst.write(array, 1)


def reshape_array_to_raster(
    template_raster_object: Tuple[np.ndarray, np.ndarray, int, int, Dict[str, Any]],
    input_array: np.ndarray,
    within_indices: Sequence[int],
    output_array: str,
    legacy_compat: bool = True,
) -> None:
    """Write state-cell values as a 2D ``.npy`` array that matches the template.

    Parameters
    ----------
    template_raster_object
        Template as returned by ``ReadConfig.template_raster``.
    input_array
        Value of each state cell, in ``within_indices`` order.
    within_indices
        Flattened raster indices of the state cells.
    output_array
        Path of the ``.npy`` file to write.
    legacy_compat
        Keep the template's values outside the state (``True``) or fill them with nodata
        (``False``).
    """
    array = _populate_flat_output(
        template_raster_object, input_array, within_indices, legacy_compat=legacy_compat
    )
    np.save(output_array, array)


def array_to_raster_memory(
    template_raster_object: Tuple[np.ndarray, np.ndarray, int, int, Dict[str, Any]],
    input_array: np.ndarray,
    within_indices: Sequence[int],
    legacy_compat: bool = True,
) -> rasterio.io.DatasetWriter:
    """Write state-cell values to an in-memory raster that matches the template.

    Parameters
    ----------
    template_raster_object
        Template as returned by ``ReadConfig.template_raster``.
    input_array
        Value of each state cell, in ``within_indices`` order.
    within_indices
        Flattened raster indices of the state cells.
    legacy_compat
        Keep the template's values outside the state (``True``) or fill them with nodata
        (``False``).

    Returns
    -------
    rasterio.io.DatasetWriter
        Open in-memory dataset. Its buffer is released when the dataset is collected.
    """
    array = _populate_flat_output(
        template_raster_object, input_array, within_indices, legacy_compat=legacy_compat
    )
    return _open_managed_memory_dataset(array, template_raster_object[4], band=1)


def array2d_to_raster_memory(
    array: np.ndarray, raster_profile: Dict[str, Any]
) -> rasterio.io.DatasetWriter:
    """Write a 2D array to an in-memory raster.

    Parameters
    ----------
    array
        2D array to write.
    raster_profile
        Rasterio profile whose height and width match ``array``.

    Returns
    -------
    rasterio.io.DatasetWriter
        Open in-memory dataset. Its buffer is released when the dataset is collected.
    """
    return _open_managed_memory_dataset(array, raster_profile, band=1)


def join_coords_to_value(
    valid_coordinates_csv: Optional[str] = None,
    valid_raster_values_csv: Optional[str] = None,
    out_csv: Optional[str] = None,
    *,
    vaild_coordinates_csv: Optional[str] = None,
) -> pd.DataFrame:
    """Join a value CSV to cell coordinates, row by row.

    Rows are matched by position, so the coordinates file must list the same cells in the
    same order as the values.

    Parameters
    ----------
    valid_coordinates_csv
        Path to the coordinates CSV.
    valid_raster_values_csv
        Path to a CSV written with ``write_csv=True``. Gzipped files are accepted.
    out_csv
        Optional path for the joined table.
    vaild_coordinates_csv
        Misspelled alias of ``valid_coordinates_csv``, kept for backwards compatibility.

    Returns
    -------
    pandas.DataFrame
        Coordinate columns followed by the value column.

    Raises
    ------
    ValueError
        If either input path is missing.
    """
    coords_path = (
        valid_coordinates_csv
        if valid_coordinates_csv is not None
        else vaild_coordinates_csv
    )
    if coords_path is None or valid_raster_values_csv is None:
        raise ValueError(
            "Both `valid_coordinates_csv` and `valid_raster_values_csv` are required."
        )

    df_coords = pd.read_csv(coords_path)
    df_values = pd.read_csv(valid_raster_values_csv)

    df_coords["key"] = df_coords.index
    df_values["key"] = df_values.index

    df_join = pd.merge(left=df_coords, right=df_values, how="left", on="key")
    df_join = df_join.drop(columns=["key"])

    if out_csv is not None:
        df_join.to_csv(out_csv, index=False)

    return df_join


def raster_to_csv(
    input_array: np.ndarray,
    grid_coordinates_array: np.ndarray,
    out_csv: str,
    compress: bool = True,
    export_value_only: bool = True,
    within_indices: Optional[Sequence[int]] = None,
) -> None:
    """Write state-cell values to CSV, optionally with coordinates.

    Parameters
    ----------
    input_array
        Value of each state cell.
    grid_coordinates_array
        Array whose first two columns are x and y. Used when ``export_value_only=False``.
    out_csv
        Path to write. ``.gz`` is appended when ``compress=True``.
    compress
        Gzip the file.
    export_value_only
        Write only the ``value`` column rather than ``x_coord``, ``y_coord`` and ``value``.
    within_indices
        Flattened indices of the state cells. Needed to select coordinates when
        ``grid_coordinates_array`` covers the whole raster.

    Raises
    ------
    ValueError
        If coordinates and values differ in length and ``within_indices`` is not given.
    """
    if export_value_only:
        df = pd.DataFrame({"value": input_array})
    else:
        coordinate_array = grid_coordinates_array[:, :2]
        if len(coordinate_array) != len(input_array):
            if within_indices is not None:
                coordinate_array = coordinate_array[np.asarray(within_indices, dtype=np.int64)]
            else:
                raise ValueError(
                    f"Coordinate length ({len(coordinate_array)}) does not match "
                    f"input_array length ({len(input_array)}); pass `within_indices`."
                )
        df = pd.DataFrame(
            {
                "x_coord": coordinate_array[:, 0],
                "y_coord": coordinate_array[:, 1],
                "value": input_array,
            }
        )

    if compress:
        out_csv = f"{out_csv}.gz"

    df.to_csv(out_csv, index=False, compression="infer")


def gzip_csv_to_array(gzip_csv_file: str, header_rows_to_skip: int = 1) -> np.ndarray:
    """Read a gzipped numeric CSV into an array.

    Parameters
    ----------
    gzip_csv_file
        Path to the ``.csv.gz`` file.
    header_rows_to_skip
        Number of header rows to skip.

    Returns
    -------
    numpy.ndarray
        Parsed values.
    """
    with gzip.open(gzip_csv_file, mode="rt") as f:
        return np.genfromtxt(f, delimiter=",", skip_header=header_rows_to_skip)


def all_index_retriever(
    array: np.ndarray,
    columns: Sequence[str],
    row_col: str = "row",
    column_col: str = "column",
    all_index_col: str = "all_index",
) -> pd.DataFrame:
    """Map each flattened raster index to its row and column.

    Parameters
    ----------
    array
        2D array that supplies the shape.
    columns
        Names of the row and column index levels, normally ``["row", "column"]``.
    row_col
        Name of the row column in the result.
    column_col
        Name of the column column in the result.
    all_index_col
        Name of the flattened index column in the result.

    Returns
    -------
    pandas.DataFrame
        One row per raster cell, in row-major order.
    """
    shape = array.shape
    index = pd.MultiIndex.from_product([range(s) for s in shape], names=columns)
    df = pd.DataFrame({all_index_col: array.flatten()}, index=index).reset_index()
    df[all_index_col] = df.index
    return df.astype({row_col: np.int32, column_col: np.int32, all_index_col: np.int32})


def build_regular_grid_kernel(
    res: Tuple[float, float], cut_off_meters: float
) -> Tuple[np.ndarray, np.ndarray, int, int]:
    """Build the circular distance kernel for a regular grid.

    Cells within ``cut_off_meters + 1`` of the center are included and the center itself is
    excluded, matching ``dist_matrix_calculator()`` without needing coordinates.

    Parameters
    ----------
    res
        Cell size as ``(x, y)`` in metres.
    cut_off_meters
        Neighborhood radius in metres.

    Returns
    -------
    dist_km_2d : numpy.ndarray
        Distance of each kernel cell from the center, in kilometres.
    valid_mask : numpy.ndarray
        ``True`` for kernel cells inside the neighborhood.
    ry : int
        Kernel half-height in cells.
    rx : int
        Kernel half-width in cells.
    """
    dx = abs(float(res[0]))
    dy = abs(float(res[1]))
    cutoff_m = float(cut_off_meters) + 1.0
    rx = int(np.ceil(cutoff_m / dx))
    ry = int(np.ceil(cutoff_m / dy))
    dr, dc = np.mgrid[-ry : ry + 1, -rx : rx + 1]
    dist_m = np.hypot(dr * dy, dc * dx)
    valid_mask = (dist_m > 0.0) & (dist_m <= cutoff_m)
    return dist_m / 1000.0, valid_mask, ry, rx


def compute_suitability_2d(
    total_pop_2d: np.ndarray,
    alpha: float,
    beta: float,
    dist_km_2d: np.ndarray,
    valid_mask: np.ndarray,
    ry: int,
    rx: int,
    legacy_compat: bool = True,
    pop_min_threshold: float = 0.0,
    focal_rows: Optional[np.ndarray] = None,
    focal_cols: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Compute gravity suitability for every cell with a bounded 2D convolution.

    Suitability is the sum over neighbors of ``population ** alpha * exp(-beta * distance)``.
    One FFT convolution handles most cells. When a negative ``alpha`` produces extreme
    values, those source cells are added exactly instead, and results below the FFT noise
    floor are recomputed directly, so rounding error does not reach ordinary cells.

    Parameters
    ----------
    total_pop_2d
        Total population grid. Negative values are treated as zero.
    alpha
        Returns-to-scale exponent.
    beta
        Distance-decay rate per kilometre.
    dist_km_2d
        Kernel distances from ``build_regular_grid_kernel()``.
    valid_mask
        Kernel membership from ``build_regular_grid_kernel()``.
    ry
        Kernel half-height in cells.
    rx
        Kernel half-width in cells.
    legacy_compat
        When ``True``, powers are cast to float32 and empty cells weigh 1 if ``alpha`` is
        zero, as in the 2020 publication. When ``False``, float64 is kept and empty cells
        weigh nothing.
    pop_min_threshold
        In v2 mode, smallest population that contributes when ``alpha`` is negative.
    focal_rows
        Row of each cell whose value matters. Limits the exact recomputation.
    focal_cols
        Column of each cell whose value matters.

    Returns
    -------
    numpy.ndarray
        Suitability grid with the shape of ``total_pop_2d``. The suitability mask is not
        applied. If ``focal_rows`` and ``focal_cols`` are given, use only those cells.
    """
    h, w = total_pop_2d.shape
    tot_clean = np.where(total_pop_2d < 0.0, 0.0, total_pop_2d)

    if alpha == 0.0:
        if legacy_compat:
            # Explicit equivalent of legacy np.power(np.nan, 0.0) == 1.0
            pa_2d = np.ones((h, w), dtype=np.float64)
        else:
            # In v2 mode, only populated cells contribute when alpha == 0
            pa_2d = np.where(tot_clean > 0.0, 1.0, 0.0)
    else:
        if legacy_compat:
            # Evaluate power in float64 then cast to float32 to preserve exact legacy
            # float32 overflow-to-inf-to-zero behavior deterministically across NumPy 1.x/2.x
            tot_f32 = tot_clean.astype(np.float32, copy=False)
            active = tot_f32 > 0.0
            pa_2d = np.zeros((h, w), dtype=np.float64)
            if np.any(active):
                with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                    vals_f32 = np.power(
                        tot_f32[active].astype(np.float64), float(alpha)
                    ).astype(np.float32)
                vals_f32 = np.where(np.isfinite(vals_f32), vals_f32, np.float32(0.0))
                pa_2d[active] = vals_f32.astype(np.float64)
        else:
            tot_f64 = tot_clean.astype(np.float64, copy=False)
            if alpha < 0.0 and pop_min_threshold > 0.0:
                active = tot_f64 >= pop_min_threshold
            else:
                active = tot_f64 > 0.0
            pa_2d = np.zeros((h, w), dtype=np.float64)
            if np.any(active):
                with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                    vals = np.power(tot_f64[active], alpha)
                vals = np.where(np.isfinite(vals), vals, 0.0)
                pa_2d[active] = vals

    kern_2d = np.where(valid_mask, np.exp(-float(beta) * dist_km_2d), 0.0)
    pa_pos = pa_2d[pa_2d > 0.0]
    if pa_pos.size == 0:
        return np.zeros((h, w), dtype=np.float64)

    pa_max = float(pa_pos.max())
    pa_low = float(np.percentile(pa_pos, 5))
    pa_med = float(np.median(pa_pos))

    # Split sparse extreme outliers out of FFT whenever dynamic range could cause ringing
    if pa_max / max(pa_low, 1e-30) > 1e6:
        thresh = max(pa_med * 1e3, 1.0)
        outliers = pa_2d > thresh
        # Guard against pathological dense-outlier cases by capping sparse pass
        n_outliers = int(outliers.sum())
        if n_outliers > 15000:
            thresh = float(np.percentile(pa_pos, 99.0))
            outliers = pa_2d > thresh

        bulk = np.where(outliers, 0.0, pa_2d)
        bulk_max = float(bulk.max()) if bulk.size else 0.0
        suit_2d = fftconvolve(bulk, kern_2d, mode="same")
        out_r, out_c = np.nonzero(outliers)
        for r0, c0 in zip(out_r, out_c):
            r_lo = max(0, r0 - ry)
            r_hi = min(h, r0 + ry + 1)
            c_lo = max(0, c0 - rx)
            c_hi = min(w, c0 + rx + 1)
            kr_lo = r_lo - (r0 - ry)
            kr_hi = ry + (r_hi - r0)
            kc_lo = c_lo - (c0 - rx)
            kc_hi = rx + (c_hi - c0)
            suit_2d[r_lo:r_hi, c_lo:c_hi] += (
                pa_2d[r0, c0] * kern_2d[kr_lo:kr_hi, kc_lo:kc_hi]
            )
    else:
        bulk_max = pa_max
        suit_2d = fftconvolve(pa_2d, kern_2d, mode="same")

    # Eliminate FFT ringing on zero-neighbor cells and near-zero values:
    # 1. Exact integer neighbor-count support check (separates 0 from >=1 by 0.5)
    has_neighbor = (
        fftconvolve((pa_2d > 0.0).astype(np.float64), valid_mask.astype(np.float64), mode="same")
        >= 0.5
    )
    suit_2d[~has_neighbor] = 0.0

    # 2. Exact direct 2D slice recomputation for any focal cell within the FFT noise floor
    kern_max = float(kern_2d.max()) if kern_2d.size else 0.0
    fft_noise_floor = 1e-11 * bulk_max * kern_max
    if fft_noise_floor > 0.0:
        if focal_rows is not None and focal_cols is not None:
            cand_mask = has_neighbor[focal_rows, focal_cols] & (
                suit_2d[focal_rows, focal_cols] < fft_noise_floor
            )
            nr_idx = focal_rows[cand_mask]
            nc_idx = focal_cols[cand_mask]
        else:
            nr_idx, nc_idx = np.nonzero(has_neighbor & (suit_2d < fft_noise_floor))

        for r0, c0 in zip(nr_idx, nc_idx):
            r_lo = max(0, int(r0) - ry)
            r_hi = min(h, int(r0) + ry + 1)
            c_lo = max(0, int(c0) - rx)
            c_hi = min(w, int(c0) + rx + 1)
            kr_lo = r_lo - (int(r0) - ry)
            kr_hi = ry + (r_hi - int(r0))
            kc_lo = c_lo - (int(c0) - rx)
            kc_hi = rx + (c_hi - int(c0))
            suit_2d[r0, c0] = float(
                np.sum(
                    pa_2d[r_lo:r_hi, c_lo:c_hi] * kern_2d[kr_lo:kr_hi, kc_lo:kc_hi]
                )
            )

    # Clamp any residual negative numerical noise to 0.0
    np.maximum(suit_2d, 0.0, out=suit_2d)
    return suit_2d


def allocate_population(
    pop_first_year: np.ndarray,
    suitability_raw: np.ndarray,
    mask_within: np.ndarray,
    pop_t2: float,
    legacy_compat: bool = True,
    pop_min_threshold: float = 0.0,
    max_decline_iters: int = 10000,
) -> Tuple[np.ndarray, np.ndarray]:
    """Distribute a change in state population across the state's cells.

    Growth is shared in proportion to masked suitability. Decline is shared in proportion
    to its inverse, so the least suitable cells lose the most; cells that would go negative
    are set to zero and the remainder is taken from the other cells until none is negative.

    Parameters
    ----------
    pop_first_year
        Starting population of each state cell.
    suitability_raw
        Unmasked suitability of each state cell.
    mask_within
        Suitability mask value (0.0 to 1.0) of each state cell.
    pop_t2
        Target state population.
    legacy_compat
        During decline, populated cells with a zero mask get the state's mean mask value
        (``True``) or 1.0 (``False``).
    pop_min_threshold
        In v2 mode, cells left below this after a decline are set to zero and the rest are
        rescaled to preserve the total.
    max_decline_iters
        Maximum number of redistribution rounds.

    Returns
    -------
    pop_estimates : numpy.ndarray
        Population of each state cell, summing to ``pop_t2``.
    suitability_effective : numpy.ndarray
        Weights used for the allocation: masked suitability for growth, its inverse for
        decline.

    Raises
    ------
    ValueError
        If total suitability is zero or not finite while the population has to change.
    """
    if legacy_compat:
        p1_raw = np.asarray(pop_first_year)
        cur_mask = np.asarray(mask_within).copy()
        pop_t1 = float(p1_raw.sum())
        p1 = p1_raw.astype(np.float64)
    else:
        p1 = np.asarray(pop_first_year, dtype=np.float64)
        cur_mask = np.asarray(mask_within, dtype=np.float64).copy()
        pop_t1 = float(np.sum(p1))

    suit = np.asarray(suitability_raw, dtype=np.float64).copy()
    pop_change = float(pop_t2) - pop_t1
    negative_mod = pop_change < 0.0

    if negative_mod:
        mask_zero = np.where(cur_mask == 0.0)[0]
        pop_non_zero = np.where(p1 != 0.0)[0]
        pop_mask = np.intersect1d(mask_zero, pop_non_zero, assume_unique=True)
        if pop_mask.size > 0:
            cur_mask[pop_mask] = cur_mask.mean() if legacy_compat else 1.0

        suit = cur_mask * suit
        nz = suit != 0.0
        suit[nz] = 1.0 / suit[nz]
    else:
        suit = cur_mask * suit

    if pop_change == 0.0:
        return p1.copy(), suit

    if float(pop_t2) <= 0.0:
        return np.zeros_like(p1, dtype=np.float64), suit

    tot_suitability = float(suit.sum())
    if tot_suitability <= 0.0 or not np.isfinite(tot_suitability):
        raise ValueError(
            "Total suitability is zero or non-finite; cannot allocate non-zero "
            f"population change ({pop_change:.2f})."
        )

    pop_estimates = (suit / tot_suitability) * pop_change + p1

    if negative_mod:
        for _ in range(max_decline_iters):
            neg_mask = pop_estimates < 0.0
            if not np.any(neg_mask):
                break

            extra_pop_mod = float(np.abs(pop_estimates[neg_mask].sum()))
            pop_estimates[neg_mask] = 0.0

            pos_mask = pop_estimates > 0.0
            if not np.any(pos_mask):
                break

            new_tot_suitability = float(suit[pos_mask].sum())
            if new_tot_suitability <= 0.0 or not np.isfinite(new_tot_suitability):
                # Fallback: proportional reduction across remaining positive cells
                rem_pop = float(pop_estimates[pos_mask].sum())
                if rem_pop <= 0.0:
                    pop_estimates[pos_mask] = 0.0
                    break
                pop_estimates[pos_mask] -= (pop_estimates[pos_mask] / rem_pop) * extra_pop_mod
            else:
                pop_estimates[pos_mask] -= (
                    suit[pos_mask] / new_tot_suitability
                ) * extra_pop_mod

        np.maximum(pop_estimates, 0.0, out=pop_estimates)

        # In v2 mode, zero microscopic sub-threshold dust and conserve total mass
        if (not legacy_compat) and pop_min_threshold > 0.0:
            dust = (pop_estimates > 0.0) & (pop_estimates < pop_min_threshold)
            if np.any(dust):
                pop_estimates[dust] = 0.0
                rem = float(pop_estimates.sum())
                if rem > 0.0:
                    pop_estimates *= float(pop_t2) / rem

    return pop_estimates, suit


def suitability_estimator(pop_dist_params: Sequence[Any]) -> float:
    """Compute suitability for one cell from flattened neighbor offsets.

    This is the original per-cell method, kept for reference and testing. Model runs use
    ``compute_suitability_2d()``.

    Parameters
    ----------
    pop_dist_params
        ``(element, ind_diffs, total_population_1st, alpha, exp_neg_beta_dist)``, optionally
        followed by ``(n_rows, n_cols, row_diffs, col_diffs)`` so that neighbors cannot wrap
        from one raster row to the next.

    Returns
    -------
    float
        Suitability of the cell.
    """
    element = int(pop_dist_params[0])
    ind_diffs = np.asarray(pop_dist_params[1], dtype=np.int64)
    pop_1d = pop_dist_params[2]
    alpha = pop_dist_params[3]
    exp_dist = pop_dist_params[4]

    neigh_indices = element + ind_diffs
    n_total = len(pop_1d)

    if len(pop_dist_params) >= 9:
        n_rows = int(pop_dist_params[5])
        n_cols = int(pop_dist_params[6])
        row_diffs = np.asarray(pop_dist_params[7], dtype=np.int64)
        col_diffs = np.asarray(pop_dist_params[8], dtype=np.int64)
        r0, c0 = divmod(element, n_cols)
        nr = r0 + row_diffs
        nc = c0 + col_diffs
        in_bounds = (nr >= 0) & (nr < n_rows) & (nc >= 0) & (nc < n_cols)
    else:
        # Prevent silent Python negative-index wrap-around
        in_bounds = (neigh_indices >= 0) & (neigh_indices < n_total)

    pop = np.full(neigh_indices.shape, np.nan, dtype=np.float64)
    if np.any(in_bounds):
        valid_pop = pop_1d[neigh_indices[in_bounds]]
        pop[in_bounds] = valid_pop

    pop = np.where(pop == 0.0, np.nan, pop)

    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        pop_xx_alpha = np.power(pop, alpha)

    # Zero out-of-bounds entries even when alpha == 0.0 (where NaN**0 == 1.0)
    pop_xx_alpha = np.where(~in_bounds, 0.0, pop_xx_alpha)
    pop_xx_alpha = np.where(np.isnan(pop_xx_alpha) | np.isinf(pop_xx_alpha), 0.0, pop_xx_alpha)

    return float(np.sum(pop_xx_alpha * exp_dist))


def dist_matrix_calculator(
    first_index: int,
    cut_off_meters: float,
    all_indices: pd.DataFrame,
    coordinate_array: np.ndarray,
    row_col: str = "row",
    column_col: str = "column",
    all_index_col: str = "all_index",
    dis_col: str = "dis",
    ind_diff_col: str = "ind_diff",
    row_diff_col: str = "row_diff",
    col_diff_col: str = "col_diff",
) -> pd.DataFrame:
    """List neighbor offsets and distances around one cell using a KD-tree.

    This is the original method, kept for reference and testing. Model runs use
    ``build_regular_grid_kernel()``.

    Parameters
    ----------
    first_index
        Flattened index of the center cell.
    cut_off_meters
        Neighborhood radius in metres.
    all_indices
        Table from ``all_index_retriever()``.
    coordinate_array
        Array with x, y and FID columns, ordered by flattened index.
    row_col
        Name of the row column in ``all_indices``.
    column_col
        Name of the column column in ``all_indices``.
    all_index_col
        Name of the flattened index column in ``all_indices``.
    dis_col
        Name of the distance column in the result.
    ind_diff_col
        Name of the flattened index offset column in the result.
    row_diff_col
        Name of the row offset column in the result.
    col_diff_col
        Name of the column offset column in the result.

    Returns
    -------
    pandas.DataFrame
        One row per neighbor with its distance in metres and its index, row and column
        offsets.
    """
    cut_off_metres = cut_off_meters + 1
    tree_1 = cKDTree(coordinate_array[first_index : first_index + 1, [0, 1]])
    tree_2 = cKDTree(coordinate_array[:, [0, 1]])
    tree_dist = cKDTree.sparse_distance_matrix(
        tree_1, tree_2, cut_off_metres, output_type="dict", p=2
    )
    tree_dist = {k: tree_dist[k] for k in sorted(tree_dist)}

    dist_df = pd.DataFrame(columns=["near_id", dis_col])
    dist_df["near_id"] = coordinate_array[list(zip(*tree_dist))[1], 2].astype(np.int32)
    dist_df[dis_col] = list(tree_dist.values())
    dist_df = dist_df.loc[dist_df.loc[:, dis_col] != 0, :]

    dist_df = dist_df.join(all_indices, on="near_id")

    foc_indices = all_indices.loc[first_index, [row_col, column_col]].values
    dist_df[ind_diff_col] = dist_df["near_id"] - first_index
    dist_df[row_diff_col] = dist_df[row_col] - foc_indices[0]
    dist_df[col_diff_col] = dist_df[column_col] - foc_indices[1]

    dist_df = dist_df.drop([row_col, column_col, "near_id", all_index_col], axis=1)
    return dist_df.astype(
        {ind_diff_col: np.int32, row_diff_col: np.int32, col_diff_col: np.int32}
    )


def pop_min_function(
    z: Union[Sequence[float], np.ndarray],
    arr_pop_1st: np.ndarray,
    arr_pop_2nd: np.ndarray,
    arr_tot_pop_1st: np.ndarray,
    points_mask: np.ndarray,
    dist_matrix: Optional[pd.DataFrame],
    within_indices: Sequence[int],
    ind_diff_col: str = "ind_diff",
    dist_col: str = "dis",
    grid_shape: Optional[Tuple[int, int]] = None,
    regular_kernel: Optional[Tuple[np.ndarray, np.ndarray, int, int]] = None,
    legacy_compat: bool = True,
    pop_min_threshold: float = 0.0,
) -> float:
    """Calibration objective: total absolute error of the modeled year-two population.

    Parameters
    ----------
    z
        ``(alpha, beta)`` to evaluate.
    arr_pop_1st
        Flattened observed population of the setting in year one.
    arr_pop_2nd
        Flattened observed population of the setting in year two.
    arr_tot_pop_1st
        Flattened observed total population in year one.
    points_mask
        Flattened suitability mask.
    dist_matrix
        Table from ``dist_matrix_calculator()``. Used only when ``grid_shape`` or
        ``regular_kernel`` is missing; otherwise pass ``None``.
    within_indices
        Flattened raster indices of the state cells.
    ind_diff_col
        Name of the index offset column in ``dist_matrix``.
    dist_col
        Name of the distance column in ``dist_matrix``.
    grid_shape
        Raster shape as ``(rows, columns)``. Together with ``regular_kernel`` this selects
        the FFT engine.
    regular_kernel
        Kernel returned by ``build_regular_grid_kernel()``.
    legacy_compat
        Reproduce the published 2020 behavior.
    pop_min_threshold
        Smallest population that contributes when ``alpha`` is negative in v2 mode.

    Returns
    -------
    float
        Sum of absolute differences over the state cells, in people.
    """
    a, b = float(z[0]), float(z[1])
    widx = np.asarray(within_indices, dtype=np.int64)

    pop_first_year = np.where(arr_pop_1st[widx] < 0.0, 0.0, arr_pop_1st[widx]).astype(np.float64)
    pop_second_year = np.where(arr_pop_2nd[widx] < 0.0, 0.0, arr_pop_2nd[widx]).astype(np.float64)
    pop_t2 = float(np.sum(pop_second_year))
    pop_t1 = float(np.sum(pop_first_year))

    if pop_t2 == 0.0 and pop_t1 == 0.0:
        return 0.0

    if grid_shape is not None and regular_kernel is not None:
        dist_km_2d, valid_mask, ry, rx = regular_kernel
        h, w = grid_shape
        rows_w, cols_w = np.divmod(widx, w)
        suit_2d = compute_suitability_2d(
            total_pop_2d=arr_tot_pop_1st.reshape(h, w),
            alpha=a,
            beta=b,
            dist_km_2d=dist_km_2d,
            valid_mask=valid_mask,
            ry=ry,
            rx=rx,
            legacy_compat=legacy_compat,
            pop_min_threshold=pop_min_threshold,
            focal_rows=rows_w,
            focal_cols=cols_w,
        )
        suitability_raw = suit_2d[rows_w, cols_w]
    else:
        # Legacy DataFrame dist_matrix path (vectorized, no pathos pool leak!)
        ind_diffs = dist_matrix[ind_diff_col].values.astype(np.int64)
        ini_dist = dist_matrix[dist_col].values / 1000.0
        exp_d = np.exp(-b * ini_dist)

        tot_clean = np.where(arr_tot_pop_1st < 0.0, 0.0, arr_tot_pop_1st)
        if a == 0.0:
            pa_flat = (
                np.ones(tot_clean.shape, dtype=np.float64)
                if legacy_compat
                else np.where(tot_clean > 0.0, 1.0, 0.0)
            )
        else:
            if legacy_compat:
                tot_f32 = tot_clean.astype(np.float32, copy=False)
                tmp = np.where(tot_f32 == 0.0, np.nan, tot_f32)
                with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                    pa_f32 = np.power(tmp, a)
                pa_flat = np.where(np.isnan(pa_f32) | np.isinf(pa_f32), 0.0, pa_f32).astype(
                    np.float64
                )
            else:
                tot_f64 = tot_clean.astype(np.float64, copy=False)
                active = (
                    tot_f64 >= pop_min_threshold
                    if (a < 0.0 and pop_min_threshold > 0.0)
                    else tot_f64 > 0.0
                )
                pa_flat = np.zeros(tot_f64.shape, dtype=np.float64)
                with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                    vals = np.power(tot_f64[active], a)
                pa_flat[active] = np.where(np.isfinite(vals), vals, 0.0)

        n_tot = pa_flat.size
        suitability_raw = np.empty(widx.size, dtype=np.float64)
        chunk = 512
        for k in range(0, widx.size, chunk):
            sl = widx[k : k + chunk]
            nb = sl[:, None] + ind_diffs[None, :]
            in_b = (nb >= 0) & (nb < n_tot)
            safe_nb = np.where(in_b, nb, 0)
            vals = np.where(in_b, pa_flat[safe_nb], 0.0)
            suitability_raw[k : k + chunk] = vals @ exp_d

    pop_estimates, _ = allocate_population(
        pop_first_year=pop_first_year,
        suitability_raw=suitability_raw,
        mask_within=points_mask[widx],
        pop_t2=pop_t2,
        legacy_compat=legacy_compat,
        pop_min_threshold=pop_min_threshold,
    )

    return float(np.abs(pop_second_year - pop_estimates).sum())
