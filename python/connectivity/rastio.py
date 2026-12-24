from rasterio.features import geometry_window
from rasterio.mask import mask
from rasterio.features import geometry_mask
from rasterio.windows import Window
from affine import Affine
from shapely.geometry import box
from shapely.geometry import mapping
from shapely.geometry import MultiPolygon, Polygon
from shapely.ops import unary_union
import math
import numbers
import os
import warnings
import numpy as np
import pyproj
import rasterio
import geopandas as gpd
from rasterio.errors import CRSError
from rust_conn import ROUTING_REACH, pixel_coverage as _rust_pixel_coverage
from .utils import _affine_product, _check_correction, _check_radius, _check_scale, _normalise_levels

# Kilometres per degree of latitude on the engine's sphere, of radius 6371 km
_DEGREE_KM = 6371.0 * math.pi / 180.0


def _guess_geographic(src):
    """Guess CRS type from transform and bounds when CRS is missing."""
    transform = src.transform
    xres = abs(transform.a)
    yres = abs(transform.e)
    bounds = src.bounds

    # Heuristic 1: resolution
    if xres < 1 and yres < 1:
        return True  # likely geographic (degrees)
    if xres > 1 and yres > 1:
        return False  # likely projected (metres)

    # Heuristic 2: extent ranges
    if (-180 <= bounds.left <= 180 and
        -180 <= bounds.right <= 180 and
        -90 <= bounds.bottom <= 90 and
        -90 <= bounds.top <= 90):
        return True

    return False  # default to projected if unsure


def _match_crs(polygon, crs, name="polygon"):
    """Reproject `polygon` to the raster `crs`, requiring both or neither to have a CRS (as R)."""
    if (polygon.crs is not None) != bool(crs):
        raise ValueError(f"{name} and the raster must both have a CRS, or both omit one")
    if crs and polygon.crs != crs:
        polygon = polygon.to_crs(crs)
    return polygon


def _same_crs(a, b):
    """Whether two raster CRSs are equivalent, ignoring axis order; two missing CRSs match."""
    if not a or not b:
        return not a and not b
    if a == b:
        return True
    return pyproj.CRS.from_wkt(a.to_wkt()).equals(pyproj.CRS.from_wkt(b.to_wkt()), ignore_axis_order=True)


def _check_band(band) -> None:
    """Check `band`, the 1-based band of `condition_file` to use, or None."""
    if band is not None and (isinstance(band, bool) or not isinstance(band, numbers.Integral) or band < 1):
        raise ValueError("band must be a positive integer")


def _select_band(count: int, name: str, band: int | None) -> int:
    """The 1-based band to read from a raster with `count` bands, as R's `.select_layer()`.

    A multi-band raster needs `band` in range; a one-band raster is read as it is when `band`
    is None.
    """
    if count == 1 and band is None:
        return 1
    if band is None:
        raise ValueError(f"{name} must have exactly one layer; choose one with band")
    if band > count:
        raise ValueError(f"band must be between 1 and {count}, the number of layers in {name}")
    return int(band)


def _condition_band(file_path: str, band: int | None) -> int:
    """The band of `condition_file` to read; see `_select_band()`."""
    with rasterio.open(file_path) as src:
        return _select_band(src.count, "condition_file", band)


def _input_window(file_path: str, name: str, condition_file: str, window: Window, single: bool = True):
    """Window of `file_path` covering `window` of the condition grid, checked as R does.

    The raster must have the condition raster's CRS and resolution, lie on its grid and cover
    `window`. A `single` raster, such as `pa_file` or `resistance_file`, must have one band,
    whatever band of `condition_file` is used; the window is returned alone. Otherwise the
    window and the band count are returned.
    """
    with rasterio.open(condition_file) as ref, rasterio.open(file_path) as src:
        if single and src.count != 1:
            raise ValueError(
                f"{name} must have exactly one layer, but it has {src.count}; band selects a layer of "
                "condition_file only, so write the layer to use to a single-band raster first"
            )
        # The same tolerance as R: 1e-8 of a pixel
        tolerance = 1e-8 * max(abs(ref.transform.a), abs(ref.transform.e))
        if not _same_crs(src.crs, ref.crs) or any(
            abs(getattr(src.transform, k) - getattr(ref.transform, k)) > tolerance for k in "abde"
        ):
            raise ValueError(f"{name} must have the same CRS, resolution and grid alignment as condition_file")
        # The window's top-left corner in the raster's pixels must be a whole pixel inside it
        col, row = _affine_product(~src.transform, _affine_product(ref.transform, (window.col_off, window.row_off)))
        col0, row0 = round(col), round(row)
        if (
            max(abs(col - col0), abs(row - row0)) > 1e-8
            or col0 < 0
            or row0 < 0
            or col0 + window.width > src.width
            or row0 + window.height > src.height
        ):
            raise ValueError(f"{name} must cover the analysis window on the same grid as condition_file")
        found = Window(col0, row0, window.width, window.height)
        return found if single else (found, src.count)


def _read_window(file_path: str, window: Window, outside=None, scale: float | None = None, band: int | None = None):
    """Read `window` of `file_path` as float32 with NaN for nodata, as `read_raster()` does.

    `outside` (2D bool) marks cells outside a closed-border polygon, set to NaN in every band.
    Returns 1-based `band` as (rows, cols), or every band as (rows, cols, bands) even for one.
    """
    with rasterio.open(file_path) as src:
        data = src.read(None if band is None else [band], window=window, masked=True)
    data = data.astype(np.float32).filled(np.nan)
    if outside is not None:
        data[:, outside] = np.nan
    if scale not in (None, 0, 1):
        data = data / float(scale)
    return np.moveaxis(data, 0, -1) if band is None else data[0]


def _input_frame(polygon, closed_border, transforms, mask_array, tile_row0, tile_col0):
    """The window of the condition grid, as `read_raster()` read it, that other inputs are read on.

    For closed borders it also returns the cells that `polygon` does not touch, which are NaN in
    every input as in `read_raster()`; otherwise None.
    """
    window = Window(tile_col0, tile_row0, mask_array.shape[1], mask_array.shape[0])
    outside = None
    if closed_border and polygon is not None:
        outside = geometry_mask(
            geometries=[mapping(g) for g in polygon.geometry],
            out_shape=mask_array.shape,
            transform=Affine(*transforms[1][:6]),
            all_touched=True,
        )
    return window, outside


def _coordinate_info(file_path: str):
    """CRS of a raster, whether it is geographic, and metres per projected unit (as R).

    A missing CRS is guessed with `_guess_geographic()` and warned about; projected units
    are converted to metres for the engine, whose projected distances are in metres.
    """
    with rasterio.open(file_path) as src:
        crs = src.crs
        if not crs:
            is_geo = _guess_geographic(src)
            warnings.warn(
                "Raster CRS is missing; assuming "
                + ("longitude/latitude degrees" if is_geo else "projected metres"),
                UserWarning,
                stacklevel=3,
            )
            return None, is_geo, 1.0
    if crs.is_geographic:
        return crs, True, 1.0
    try:
        metres = float(crs.linear_units_factor[1])
    except CRSError:
        metres = math.nan
    if not math.isfinite(metres) or metres <= 0:
        raise ValueError("Cannot determine the projected CRS units in metres")
    return crs, False, metres


def _crossing_pad(file_path: str, width_km: float, is_geo: bool, metres: float, max_level: int) -> int:
    """Coarsest-level cells to add to an open-border read so that NoData gaps up to `width_km`
    wide near the edge of the analysed cells are judged as in the whole raster: the width in
    the raster's narrowest cells, plus one cell."""
    if width_km <= 0:
        return 0
    with rasterio.open(file_path) as src:
        # Cell width and height: lengths of a column and a row step, also on rotated grids
        t = src.transform
        a, e = math.hypot(t.a, t.d), math.hypot(t.b, t.e)
        if is_geo:
            # Cells are narrowest nearest a pole
            lat = min(max(abs(src.bounds.top), abs(src.bounds.bottom)), 89.0)
            cell = min(e, a * math.cos(math.radians(lat))) * _DEGREE_KM
        else:
            cell = min(a, e) * metres / 1000.0
    return math.ceil((math.ceil(width_km / cell) + 1) / max_level)


def _cell_km(src, is_geo: bool, metres: float, polygon=None):
    """Height, greatest width and least width in kilometres of the cells that `polygon` touches, or of
    all cells of a raster. Widths differ on geographic grids, with latitude."""
    t = src.transform
    # Lengths of a row and a column step
    unit = _DEGREE_KM if is_geo else metres / 1000.0
    height, width = math.hypot(t.b, t.e) * unit, math.hypot(t.a, t.d) * unit
    if not is_geo:
        return height, width, width
    south, north = sorted((src.bounds.bottom, src.bounds.top))
    if polygon is not None:
        # A cell that it touches may be centred up to half a cell beyond it
        _, low, _, high = polygon.total_bounds
        south, north = max(south, low - abs(t.e)), min(north, high + abs(t.e))
    nearest = 0.0 if south <= 0.0 <= north else min(abs(south), abs(north))
    # The engine corrects for latitude up to 85 degrees
    farthest = min(max(abs(south), abs(north)), 85.0)
    return height, width * math.cos(math.radians(nearest)), width * math.cos(math.radians(farthest))


# As the engine's message; it checks these settings too, but only once the rasters are read
_NEEDS_CORRECTION = (
    "radius_km needs lat_correction=True on geographic rasters, whose cells narrow towards the poles"
)


def _auto_levels(radius_km: float, window_size: int, cell: float, size: float = math.inf) -> list[int]:
    """The levels that a radius allows for cells of `cell` km: up to the first whose window reaches
    it, or reaches `size` cells, the most that a raster has between two of them.

    A radius must pass the window of the level before the coarsest by twice the margin that the
    engine asks for (`RADIUS_MARGIN` in connectivity-core), so that the engine accepts these levels.
    """
    reach = radius_km / (cell * (1.0 + 2.0e-6))  # in cells
    if reach <= 0.5:
        raise ValueError(
            f"radius_km = {radius_km:g} does not reach beyond the focal cell: use a radius above {cell / 2:.5g} km"
        )
    levels = [1]
    while levels[-1] * window_size < min(reach, size):
        levels.append(2 * levels[-1])
    return levels


def _band_cells(level: int, rows: float, cols: float, window_size: int, window_mode: str = "circular") -> float:
    """Area, in cells of the coarsest `level`, of its part of a window that reaches `rows` and
    `cols` of them: beyond the window of the level before it."""
    inner = 0.0 if level == 1 else window_size / 2
    return (math.pi if window_mode == "circular" else 4.0) * (rows * cols - inner**2)


def _outer_reach(
    file_path, polygon, levels, window_size, outer_window, radius_km, lat_correction, window_mode, is_geo, metres
):
    """The levels of a run, with "auto" resolved, whether it corrects for latitude, and how many
    cells of the coarsest level its window reaches along rows and columns, at most.

    Levels "auto" depend on the raster alone, so that every polygon of it uses the same ones: they are
    those for its widest cells, nearest the equator. Given levels are checked for the cells that
    `polygon` touches."""
    _check_correction(lat_correction)
    if lat_correction and not is_geo:
        print("Notice: 'lat_correction' is ignored because the raster has projected coordinates.")
    lat_correction = bool(lat_correction) and is_geo
    if radius_km is None and not lat_correction:
        return levels, False, (outer_window, outer_window)
    if is_geo and not lat_correction:
        raise ValueError(_NEEDS_CORRECTION)
    with rasterio.open(file_path) as src:
        size = src.height, src.width
        largest = max(_cell_km(src, is_geo, metres)[:2])
        height, widest, least = _cell_km(src, is_geo, metres, polygon)
    if radius_km is None:
        return levels, True, (outer_window, math.ceil(outer_window * max(1.0, height / least)))

    if levels == "auto":
        levels = _auto_levels(radius_km, window_size, largest, math.hypot(*size))
        print(f"Notice: levels='auto' uses levels up to {levels[-1]} for a radius of {radius_km:g} km.")
    cell, top = max(height, widest), max(levels)
    fits = _auto_levels(radius_km, window_size, cell)[-1]
    if top > fits:
        raise ValueError(
            f"radius_km = {radius_km:g} leaves level {top} without cells, since the window of level {top // 2} "
            f"already reaches {top // 2 * window_size * cell:.4g} km: use a larger radius, levels up to {fits}, "
            "or levels='auto'"
        )
    # Nothing lies farther away than the raster's other edge
    rows, cols = (min(radius_km / (top * km), n / top + 1) for km, n in ((height, size[0]), (least, size[1])))
    cells = _band_cells(top, rows, cols, window_size, window_mode)
    if cells > 1000 and top < (auto := _auto_levels(radius_km, window_size, largest, math.hypot(*size))[-1]):
        print(
            f"Notice: radius_km = {radius_km:g} adds about {cells:,.0f} cells of level {top} per focal cell, which "
            f"is slow; levels='auto' would use coarser cells far away, with levels up to {auto}."
        )
    return levels, lat_correction, (math.ceil(rows), math.ceil(cols))


def _routed_reach(reach, nodata_crossing):
    """Coarsest-level cells that routes reach along rows and columns, for a window's `reach`: farther than
    the window under "strict" crossing."""
    if nodata_crossing != "strict":
        return reach
    return tuple(math.ceil(ROUTING_REACH * cells) for cells in reach)


# Planning estimates for raster inputs and results (excluding climate), and for a worker's
# graph with one node per cell, which strict crossing searches twice. Neither predicts peak memory.
_MEMORY_GB = 8.0
_READ_BYTES, _GRAPH_BYTES, _STRICT_BYTES = 40, 520, 680
_BLOCK_SIDE = 8  # connectivity-core block::SIDE


def _graph_cells(read, levels, reach, window_size):
    """Cells reserved per worker, and a separate screen for extreme strict-mode fragmentation."""
    cells = pieces = 0
    for level in levels:
        # Context::block_box encloses the windows of all focal cells in one block.
        spread = math.ceil((_BLOCK_SIDE - 1) / level)
        box = reach if level == levels[-1] else (window_size, window_size)
        count = math.prod(min(2 * int(r) + 1 + spread, math.ceil(n / level)) for r, n in zip(box, read))
        cells += count
        # Under eight-way connectivity each 2 x 2 patch holds at most one separate
        # piece. Limit by the tile dimensions and strict::MAX_PIECES per coarse cell.
        per_cell = math.prod((min(level, n) + 1) // 2 for n in read)
        pieces += count * min(per_cell, 65534)
    return cells, pieces


def _memory_notice(file_path, polygon, levels, reach, pad, window_size, n_threads, nodata_crossing) -> None:
    """Warn before reading rasters when the ordinary estimate or strict-mode screen exceeds the threshold.

    `reach` and `pad` are cells of the coarsest level along rows and columns: those that routes
    reach, and those read around `polygon`.
    """
    top = levels[-1]
    threads = (os.cpu_count() or 1) if n_threads is None else max(1, int(n_threads))
    with rasterio.open(file_path) as src:
        size, resolution = (src.height, src.width), src.res
    read = list(size)
    if polygon is not None:
        west, south, east, north = polygon.total_bounds
        for k, span in enumerate((north - south, east - west)):
            # Include read_raster's buffer in map units and allow for snapping on both sides.
            buffer = ((pad[k] + 3) * top + 0.5) * max(resolution) if any(pad) else 0
            snap = 2 * (top - 1) if any(pad) else 0
            read[k] = min(size[k], math.ceil((span + 2 * buffer) / resolution[1 - k]) + 1 + snap)
    cells, pieces = _graph_cells(read, levels, reach, window_size)
    fragmented = nodata_crossing == "strict" and pieces > cells
    rasters = math.prod(read) * _READ_BYTES
    node = _STRICT_BYTES if nodata_crossing == "strict" else _GRAPH_BYTES
    worker = cells * node
    # The extreme case only triggers a warning. Actual fragmentation is unknown before the read.
    screen = pieces * node if fragmented else worker
    if rasters + threads * screen <= _MEMORY_GB * 1e9:
        return
    extra = (
        " In strict mode, highly fragmented land can add many nodes per coarse cell"
        " and greatly increase both per-thread and shared memory."
        if fragmented else ""
    )
    print(
        f"Estimated memory with one node per cell is {(rasters + threads * worker) / 1e9:,.3g} GB "
        f"({rasters / 1e9:,.3g} GB for rasters plus {worker / 1e6:,.3g} MB per thread for graphs "
        f"across {threads} threads). This excludes climate layers and caches. Peak use can be higher."
        f"{extra} Reduce n_threads for wide windows and use smaller tiles for large rasters."
    )


# reading full or masked raster
def read_raster(
    file_path: str,
    polygon: gpd.GeoDataFrame | None = None,
    levels: list[int] | None = None,
    scale: float | None = None,
    expand_px: int | tuple[int, int] = 0,
    *,
    band: int | None = None,
):
    """Reads data from a multi-band GeoTIFF (base resolution) and returns NaN-filled array + transforms + masks + offsets.

    Parameters:
        - file_path (str): Path to the GeoTIFF or raster file.
        - polygon (GeoPandas): Optional polygon to mask the raster.
        - levels (list of int): List of overview reduction factors (e.g., [1, 2, 4, 8]).
        - scale (float or None): Finite positive divisor. None, 0 and 1 leave the data unchanged.
        - expand_px (int or tuple): Number of pixels of the coarsest level to buffer the polygon for
          read-window context, or a pair for rows and columns. 0 means closed boundary (tight crop).
        - band (int or None, keyword-only): 1-based band to read, numbered as in GDAL, rasterio
          and terra, giving a single-band result. None (default) reads every band.

    Modes:
      - closed (expand_px == 0): crop to polygon extent AND mask outside polygon
      - non-closed (expand_px > 0): crop to bounding box of buffered polygon, DO NOT mask outside polygon
    In both modes only cells the polygon touches are valid in the mask (`all_touched`); the
    cells read around them in non-closed mode are context, valid only as inputs.

    Returns:
      - data_array: (rows, cols) for single-band or (rows, cols, bands) for multi-band, float32 with NaNs
      - mask_array: 2D bool, True where cells are invalid for analysis (outside valid mask or nodata/NaN)
      - tran_dict: dict[level] -> GDAL-style 6-tuple transform
      - is_geo: bool
      - tile_row0, tile_col0 -> mask/polygon offsets from raster origin for generating consistent overviews in Rust.
    """
        
    _check_scale(scale)
    if levels is None or len(levels) == 0:
        levels = [1]

    if any(l <= 0 for l in levels):
        raise ValueError(f"levels must be positive ints, got: {levels}")
    _check_band(band)

    # ensure levels contain 1
    levels = sorted({1, *levels})

    with rasterio.open(file_path) as src:
        try:
            is_geo = _guess_geographic(src) if src.crs is None else bool(src.crs.is_geographic)
        except Exception as e:
            raise RuntimeError(f"Error reading CRS info: {e}")

        base_transform = src.transform
        base_res_x, base_res_y = src.res
        # A list of one band keeps the (bands, rows, cols) shape of a full read
        indexes = None if band is None else [_select_band(src.count, "file_path", band)]

        if polygon is None:
            data_ma = src.read(indexes, masked=True).astype(np.float32)  # (bands, rows, cols)
            out_transform = base_transform
            core_geom_mask = None
            tile_row0, tile_col0 = 0, 0

        else:
            polygon = _match_crs(polygon, src.crs)

            closed = (expand_px == 0)

            if closed:
                extent_geoms = [geom for geom in polygon.geometry]
            else:
                # pad in map units: expand_px (in base pixels) * max_level scaling * max(res)
                max_level = max(levels)
                eps = 0.5 * float(max(base_res_x, base_res_y)) # add half-pixel to avoid missing rows/cols
                # add an offset to expand to ensure all required cells are taken.
                rows, cols = expand_px if isinstance(expand_px, tuple) else (expand_px, expand_px)
                pad_size = float(rows + 3) * float(max_level) * float(max(base_res_x, base_res_y)) + eps
                more = float(cols - rows) * float(max_level) * float(max(base_res_x, base_res_y))  # along columns
                extent_geoms = [
                    box(x0 - more, y0, x1 + more, y1)
                    for x0, y0, x1, y1 in (geom.buffer(pad_size).bounds for geom in polygon.geometry)
                ]

            # Compute exact dataset-pixel offsets for this crop
            win0 = geometry_window(
                src,
                [mapping(g) for g in extent_geoms],
                pad_x=0,
                pad_y=0,
            ).round_offsets().round_lengths()

            if closed:
                read_win = win0
            else:
                # Snap the non-closed read window to the coarsest overview grid so
                # per-level valid-cell counts are computed from full global blocks.
                # This keeps habitat-area weights tile-invariant while still reflecting
                # partial valid area (e.g., coastlines/nodata).
                snap = int(max(levels))
                r0 = int(win0.row_off)
                c0 = int(win0.col_off)
                r1 = int(win0.row_off + win0.height)
                c1 = int(win0.col_off + win0.width)

                r0 = (r0 // snap) * snap
                c0 = (c0 // snap) * snap
                r1 = ((r1 + snap - 1) // snap) * snap
                c1 = ((c1 + snap - 1) // snap) * snap

                r0 = max(0, r0)
                c0 = max(0, c0)
                r1 = min(src.height, r1)
                c1 = min(src.width, c1)

                read_win = Window(
                    col_off=c0,
                    row_off=r0,
                    width=max(0, c1 - c0),
                    height=max(0, r1 - r0),
                )

            tile_row0 = int(read_win.row_off)
            tile_col0 = int(read_win.col_off)

            if closed:
                # Closed mode: crop to polygon and mask outside geometry
                out_ma, out_transform = mask(
                    src,
                    [mapping(g) for g in extent_geoms],
                    crop=True,
                    filled=False,
                    all_touched=True,
                    indexes=indexes,
                )
            else:
                # Non-closed mode: read snapped window directly; keep all pixels for context
                out_ma = src.read(indexes, window=read_win, masked=True)
                out_transform = src.window_transform(read_win)

            data_ma = out_ma.astype(np.float32, copy=False)

            # Valid analysis cells: those the polygon touches, in both modes
            core_geom_mask = geometry_mask(
                geometries=[mapping(g) for g in polygon.geometry],
                out_shape=data_ma.shape[1:],
                transform=out_transform,
                invert=True,
                all_touched=True,
            )

        # Rasterio masks declared NoData. Untagged NaNs must also be excluded as focal
        # cells, including on whole-raster reads. Open polygons keep their context.
        data_array = data_ma.filled(np.nan).astype(np.float32, copy=False)
        mask_array = np.isnan(data_array).any(axis=0)
        if core_geom_mask is not None:
            mask_array |= ~core_geom_mask

        # Remove only the band axis for a single band, even for one-row tiles.
        data_array = data_array[0] if data_array.shape[0] == 1 else np.moveaxis(data_array, 0, -1)

        if scale not in (None, 0, 1):
            data_array = data_array / float(scale)

        # Transforms anchored to DATASET origin, shifted to this tile’s overview cell start
        tran_dict: dict[int, tuple[float, float, float, float, float, float]] = {}
        for level in levels:
            t_level = _affine_product(base_transform, Affine.scale(level))
            ov_row_start = tile_row0 // level
            ov_col_start = tile_col0 // level
            overview_transform = _affine_product(t_level, Affine.translation(ov_col_start, ov_row_start))
            tran_dict[int(level)] = tuple(overview_transform)[:6]

        return data_array, mask_array, tran_dict, is_geo, tile_row0, tile_col0


# fractional pixel coverage by polygons
def pixel_coverage(
    polygon: gpd.GeoDataFrame | str,
    raster_file: str,
    n_threads: int | None = None,
    filename: str = "",
):
    """Compute the proportion of each raster pixel covered by polygon(s).

    For every pixel of `raster_file`, returns the fraction (in [0, 1]) of that
    pixel's area covered by the union of all polygons in `polygon`. Implemented
    in Rust with Sutherland-Hodgman per-pixel clipping and Rayon parallelism.

    Parameters
    ----------
    polygon : GeoDataFrame or str
        A GeoPandas GeoDataFrame containing polygon geometries, or a path to a
        polygon file (Shapefile, GeoJSON, etc.) readable by `geopandas.read_file`.
        All geometries are unioned before coverage is computed.
    raster_file : str
        Path to the reference raster file. The output array matches the raster's
        shape and transform; the polygon is reprojected to the raster's CRS if needed.
        The polygon and the raster must both have a CRS, or both omit one.
    n_threads : int, optional
        Number of CPU threads for the Rust computation. Default is None (all cores).
    filename : str, optional
        If a path is given (length > 3), the coverage array is also written to disk
        as a GeoTIFF using `raster_file` as the metadata/CRS template, so the output
        shares `raster_file`'s grid exactly. This makes it directly usable as the
        `pa_file` argument to `connectedness()`. Default is "" (no file written).

    Returns
    -------
    np.ndarray
        2D float32 array of shape `(raster.height, raster.width)` with values in
        [0, 1] giving the fraction of each pixel covered by the polygon(s). When
        `filename` is set, the same array is also written to that path.
    """
    if isinstance(polygon, str):
        polygon = gpd.read_file(polygon)

    with rasterio.open(raster_file) as src:
        raster_transform = src.transform
        raster_shape = (src.height, src.width)
        raster_crs = src.crs

    polygon = _match_crs(polygon, raster_crs)

    geom = unary_union(list(polygon.geometry.values))
    rings = _polygon_to_rings(geom)
    if not rings:
        coverage = np.zeros(raster_shape, dtype=np.float32)
    else:
        coverage = _rust_pixel_coverage(
            rings,
            tuple(raster_transform)[:6],
            raster_shape,
            n_threads,
        )

    # Optionally persist to a GeoTIFF that inherits raster_file's grid/CRS, so the
    # result is directly usable as `pa_file` in connectedness(). Mirrors the
    # `filename` writing convention used by connectedness().
    if len(filename) > 3:
        write_raster(coverage, outfile=filename, template=raster_file)

    return coverage


def _polygon_to_rings(geom):
    """Flatten a (Multi)Polygon into a list of (exterior, [holes]) coord arrays."""
    if geom is None or geom.is_empty:
        return []
    if isinstance(geom, Polygon):
        polys = [geom]
    elif isinstance(geom, MultiPolygon):
        polys = list(geom.geoms)
    else:
        raise TypeError(
            f"Geometry must be Polygon or MultiPolygon, got {type(geom).__name__}"
        )

    rings = []
    for p in polys:
        if p.is_empty:
            continue
        ext = np.asarray(p.exterior.coords, dtype=np.float64)
        holes = [np.asarray(h.coords, dtype=np.float64) for h in p.interiors]
        rings.append((ext, holes))
    return rings


def write_raster(
        in_array: str, 
        outfile: str = "output.tif", 
        template: str = "somefile.tif", 
        transform: tuple | Affine = None
    ):
    """Write a numpy array to a GeoTIFF file using the geographic transformation
    from the transform argument and projection/other metadata from a template raster file.
    The output is a GeoTIFF whatever the template's format, e.g. a VRT or `vrt://` template.
    Args:
        - np.array: input array to write to disk
        - str: output path to the file
        - str: a file to be used as template for getting the meta data for writing
        - tuple: a tuple of transform information for croping the file when writing
    """
    array = np.asanyarray(in_array)
    if np.ma.isMaskedArray(in_array):
        if np.issubdtype(array.dtype, np.floating):
            array = np.ma.filled(in_array, np.nan).astype(array.dtype, copy=False)
        else:
            array = np.ma.filled(in_array)

    # Open the template raster to get metadata
    with rasterio.open(template) as src:
        # Get the metadata from the template
        meta = src.meta.copy()
        
        # Update metadata with new array dimensions and datatype
        meta.update(
            driver="GTiff",
            dtype=array.dtype,
            count=1 if array.ndim == 2 else array.shape[0],
            width=array.shape[-1],
            height=array.shape[-2]
        )

        if np.issubdtype(array.dtype, np.floating):
            meta["nodata"] = np.nan
        
        # Update transform if provided
        if transform is not None:
            if isinstance(transform, (tuple, list)):
                meta['transform'] = Affine(*transform[:6])
            else:
                meta['transform'] = transform
        
        # Write the new raster
        with rasterio.open(outfile, 'w', **meta) as dst:
            if array.ndim == 2:
                dst.write(array, 1)
            else:
                for i in range(array.shape[0]):
                    dst.write(array[i], i+1)


def _format_compact(value: float) -> str:
    if value >= 1_000_000_000:
        return f"{value / 1_000_000_000:.2f}B"
    if value >= 1_000_000:
        return f"{value / 1_000_000:.2f}M"
    if value >= 1_000:
        return f"{value / 1_000:.2f}K"
    if float(value).is_integer():
        return str(int(value))
    return f"{value:.4g}"


_METRE_UNITS = {"metre", "meter", "metres", "meters", "m"}
_KM_UNITS = {"kilometre", "kilometer", "kilometres", "kilometers", "km"}


def _format_resolution(x_res: float, y_res: float, unit: str) -> str:
    axes = [x_res] if np.isclose(x_res, y_res) else [x_res, y_res]
    if unit.lower() in _METRE_UNITS or unit.lower() in _KM_UNITS:
        metres = 1000 if unit.lower() in _KM_UNITS else 1
        scale, unit = (1000, "km") if max(axes) * metres >= 1000 else (1, "m")
        return " x ".join(f"{v * metres / scale:g}" for v in axes) + f" {unit}"
    return " x ".join(map(_format_compact, axes)) + f" {unit}"


def _raster_unit(crs) -> str:
    if crs is None:
        return "map units"
    if crs.is_geographic:
        return "degrees"
    return getattr(crs, "linear_units", None) or "map units"


def _linear_unit_km_factor(crs):
    if crs is None or crs.is_geographic:
        return None

    factor = getattr(crs, "linear_units_factor", None)
    if factor is not None:
        try:
            if isinstance(factor, tuple):
                return float(factor[-1]) / 1000.0
            return float(factor) / 1000.0
        except (TypeError, ValueError):
            pass

    unit = (_raster_unit(crs) or "").lower()
    if unit in _METRE_UNITS:
        return 0.001
    if unit in _KM_UNITS:
        return 1.0
    if unit in {"foot", "feet", "ft", "us survey foot", "us survey feet"}:
        return 0.0003048
    return None


def _resolution_km(x_res: float, y_res: float, crs, bounds):
    if crs is None:
        return None, None, None

    if crs.is_geographic:
        center_lat = (float(bounds.bottom) + float(bounds.top)) / 2.0
        return (
            abs(x_res) * _DEGREE_KM * math.cos(math.radians(center_lat)),
            abs(y_res) * _DEGREE_KM,
            f"approximate km values use centre latitude {center_lat:.3f}",
        )

    factor = _linear_unit_km_factor(crs)
    if factor is None:
        return None, None, None
    return abs(x_res) * factor, abs(y_res) * factor, None


def resolution_info(
    file_path: str,
    levels: list[int] | str | None = None,
    min_dimension: int = 16,
    outer_window: int = 5,
    *,
    window_size: int = 5,
    radius_km: float | None = None,
    lat_correction: bool = False,
):
    """Display expected dimensions and search reach for candidate raster levels.

    This is a planning helper for choosing levels that are not too coarse for a
    given input raster. Levels are generated internally by the Rust library; no
    external GeoTIFF overview layers are required.

    With `radius_km` or `lat_correction`, as in `connectedness()`, each level is shown as the
    coarsest of a run: the distances north-south and east-west that it covers beyond the finer
    levels, whose windows use `window_size`, and about how many of its cells that takes for each
    focal cell with a circular window, at the raster's latitude nearest a pole, where windows are
    widest. The note marks the coarsest level of `levels="auto"`, which lists only the levels it
    uses, and levels too coarse for a run over the whole raster with that radius. Settings that such
    a run refuses are errors here too. Distances are those of the calculation, on a sphere of 6371 km
    radius for geographic coordinates.
    """
    _check_radius(radius_km, window_size)
    _check_correction(lat_correction)
    outer = radius_km is not None or bool(lat_correction)
    auto, fits = [], 0
    if outer:
        _, is_geo, metres = _coordinate_info(file_path)
        if is_geo and not lat_correction:
            raise ValueError(_NEEDS_CORRECTION)
        with rasterio.open(file_path) as ds:
            height_km, widest_km, least_km = _cell_km(ds, is_geo, metres)
            latitude = min(max(abs(ds.bounds.top), abs(ds.bounds.bottom)), 85.0)
            size = math.hypot(ds.height, ds.width)
        if radius_km is not None:
            # As _outer_reach() finds them for a run over the whole raster
            cell = max(height_km, widest_km)
            auto = _auto_levels(radius_km, window_size, cell, size)
            fits = _auto_levels(radius_km, window_size, cell)[-1]
    if levels is None:
        levels = [1, 2, 4, 8, 16, 32, 64, 128, 256, 512]
    elif isinstance(levels, str):
        _normalise_levels(levels, radius_km)
        levels = auto
    levels = sorted({int(level) for level in levels})
    if not levels or any(level <= 0 for level in levels):
        raise ValueError(f"levels must be positive integers, got: {levels}")
    min_dimension = max(1, int(min_dimension))
    outer_window = max(1, int(outer_window))

    with rasterio.open(file_path) as ds:
        base_width = ds.width
        base_height = ds.height
        base_cells = base_width * base_height
        x_res, y_res = (abs(v) for v in ds.res)
        unit = _raster_unit(ds.crs)
        x_res_km, y_res_km, km_note = _resolution_km(x_res, y_res, ds.crs, ds.bounds)

        print(f"\nFile: {file_path}")
        print(
            "Base raster: "
            f"{base_width} x {base_height} cells "
            f"({_format_compact(base_cells)} total)"
        )
        print(f"Base resolution: {_format_resolution(x_res, y_res, unit)}")
        print(f"CRS: {ds.crs if ds.crs is not None else 'unknown'}")
        print(f"Bands: {ds.count}")
        print(f"Data type(s): {', '.join(ds.dtypes)}")
        print(f"Nodata: {ds.nodata}")
        if outer:
            outer_window = max(outer_window, window_size)
            boundary = f"{outer_window}" if radius_km is None else f"radius of {radius_km:g} km"
            print(f"Outer window: {boundary}{', corrected for latitude' if is_geo else ''}")
            print(f"Window size: {window_size}")
            if is_geo:
                km_note = (
                    f"east-west distances and band cells are at {latitude:.1f} degrees latitude, "
                    "where windows are widest"
                )
        else:
            print(f"Outer window: {outer_window}")
        print(f"Small-dimension warning threshold: < {min_dimension} cells")
        if km_note is not None:
            print(f"Distance note: {km_note}")

        title = "Candidate coarsest levels" if outer else "Candidate levels"
        if auto:
            title += f' (levels="auto" selects {auto[-1]})'
        print(f"\n{title}:")
        single_band = outer and not is_geo and np.isclose(x_res, y_res)
        headers = ["Level", "Width", "Height", "Cells", "% base", "Resolution"]
        if outer:
            headers.extend(["Outer band (km)"] if single_band else ["Band N-S km", "Band E-W km"])
            headers.append("Band cells")
        else:
            headers.extend(["Reach", "Reach km"])
        table = [headers + ["Note"]]
        for level in levels:
            width = (base_width + level - 1) // level
            height = (base_height + level - 1) // level
            cells = width * height
            pct_base = 100.0 * cells / base_cells if base_cells else 0.0
            level_res = _format_resolution(x_res * level, y_res * level, unit)
            note = "small grid; review" if min(width, height) < min_dimension else ""
            if not outer:
                native = outer_window * level * max(x_res, y_res)
                reach_native = f"{native:g} m" if unit.lower() in _METRE_UNITS else f"{_format_compact(native)} {unit}"
                reach_km = "-"
                if x_res_km is not None and y_res_km is not None:
                    reach_km = f"{_format_compact(outer_window * level * max(x_res_km, y_res_km))} km"
                reach = [reach_native, reach_km]
            elif auto and level > fits:
                reach = ["-"] * (2 if single_band else 3)
                note = "too coarse for the radius"
            else:
                # The level's part of the window starts where that of the level before it ends
                start = 0.0 if level == 1 else level * window_size / 2
                rows = radius_km or level * outer_window * height_km
                cols = radius_km or level * outer_window * (max(height_km, least_km) if is_geo else least_km)
                band = _band_cells(level, rows / (level * height_km), cols / (level * least_km), window_size)
                spans = [
                    f"{_format_compact(start * cell)}-{_format_compact(end)}"
                    for cell, end in ((height_km, rows), (least_km, cols))
                ]
                reach = (spans[:1] if single_band else spans) + [_format_compact(round(band))]
                if auto and level == auto[-1]:
                    note = "; ".join(filter(None, ("auto", note)))
            table.append([str(level), str(width), str(height), _format_compact(cells),
                          f"{pct_base:.3f}%", level_res, *reach, note])

        widths = [max(map(len, column)) for column in zip(*table)]
        for row in table:
            values = " ".join(value.rjust(width) for value, width in zip(row[:-1], widths))
            print(f"{values} {row[-1]}".rstrip())


def overview_info(
    file_path: str,
    levels: list[int] | None = None,
    min_dimension: int = 16,
    outer_window: int = 5,
):
    """Backward-compatible wrapper for resolution_info()."""
    return resolution_info(
        file_path=file_path,
        levels=levels,
        min_dimension=min_dimension,
        outer_window=outer_window,
    )
