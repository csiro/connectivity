import math
import numpy as np
import warnings
from rasterio.transform import Affine
from rasterio.features import geometry_mask


def _normalise_window_mode(window_mode: str) -> str:
    if not isinstance(window_mode, str):
        raise TypeError("window_mode must be one of 'square' or 'circular'.")
    mode = window_mode.strip().lower()
    if mode not in {"square", "circular"}:
        raise ValueError("window_mode must be one of 'square' or 'circular'.")
    return mode


# Default NoData crossing of connectedness() and beri(): strict, 1 km, cost 4, as in the R
# package. The width is wider than the core's Config::default() (rust_conn.DEFAULT_CROSSING)
CROSSING_WIDTH = 1.0
CROSSING_COST = 4.0


def _is_number(value) -> bool:
    return not isinstance(value, bool) and isinstance(value, (int, float, np.integer, np.floating))


def _check_scale(value, name="scale") -> None:
    """None, 0 and 1 leave the raster unchanged. Other divisors must be finite and positive."""
    if value is not None and (not _is_number(value) or not math.isfinite(value) or value < 0):
        raise ValueError(f"{name} must be None or a finite number >= 0, got {value!r}")


def _normalise_crossing(nodata_crossing, crossing_width, crossing_cost):
    """The NoData crossing mode, "strict", "landmass" or None (legacy), after checking the
    width (km) and cost. Under None both are ignored, with a notice when they are changed."""

    if nodata_crossing is not None and not isinstance(nodata_crossing, str):
        raise TypeError("nodata_crossing must be 'strict', 'landmass' or None.")
    mode = None if nodata_crossing is None else nodata_crossing.strip().lower()
    if mode not in {None, "landmass", "strict"}:
        raise ValueError("nodata_crossing must be 'strict', 'landmass' or None.")
    if not _is_number(crossing_width) or not math.isfinite(crossing_width) or crossing_width < 0:
        raise ValueError(f"crossing_width must be a finite number of kilometres >= 0, got {crossing_width!r}")
    if not _is_number(crossing_cost) or not math.isfinite(crossing_cost) or crossing_cost < 1:
        raise ValueError(f"crossing_cost must be a finite number >= 1, got {crossing_cost!r}")
    if mode is None and (crossing_width != CROSSING_WIDTH or crossing_cost != CROSSING_COST):
        print("Notice: 'crossing_width' and 'crossing_cost' are ignored because 'nodata_crossing' is None "
              "(legacy NoData handling).")
    return mode


# Default outer_window of connectedness() and beri()
OUTER_WINDOW = 9


def _check_correction(lat_correction) -> None:
    """Checks `lat_correction`: a string such as "False" would otherwise turn it on."""
    if not isinstance(lat_correction, (bool, np.bool_)):
        raise TypeError(f"lat_correction must be True or False, got {lat_correction!r}")


# How far a value may lie outside [0, 1] and still be taken as rounding, e.g. of a resampled raster
_ROUNDING = 1e-6


def _unit_values(array, name, scale):
    """`array`, the values of raster `name`, within [0, 1] or NaN as the engine requires them."""
    # fmin and fmax skip NaN, and give NaN without other values
    low, high = np.fmin.reduce(array, axis=None), np.fmax.reduce(array, axis=None)
    if low < -_ROUNDING or high > 1.0 + _ROUNDING:
        raise ValueError(
            f"{name} values must be in [0, 1] once divided by {scale}, but they range from {low:g} to {high:g}"
        )
    return np.clip(array, 0.0, 1.0) if low < 0.0 or high > 1.0 else array


def _check_radius(radius_km, window_size) -> None:
    """Checks `radius_km` and the window size that it is compared with, unless it is None."""
    if radius_km is None:
        return
    if not _is_number(radius_km) or not math.isfinite(radius_km) or radius_km <= 0:
        raise ValueError(f"radius_km must be a finite number of kilometres > 0, got {radius_km!r}")
    if window_size < 1 or window_size % 2 != 1:
        raise ValueError(f"window_size must be a positive odd number, got {window_size!r}")


def _normalise_outer(outer_window, window_size, radius_km):
    """`outer_window`, at least `window_size`; under a radius, which replaces it, `window_size`."""
    _check_radius(radius_km, window_size)
    if radius_km is not None:
        if outer_window != OUTER_WINDOW:
            print("Notice: 'outer_window' is ignored because 'radius_km' is set.")
        return window_size
    if outer_window < window_size:
        print(f"Notice: 'outer_window' was smaller than 'window_size' and has been adjusted to {window_size}.")
        return window_size
    return outer_window


def _normalise_levels(levels, radius_km):
    """Sorted levels, rounded to continuous powers of two with 1 added, or "auto"."""
    if levels is None:
        raise ValueError("levels must be provided")
    if isinstance(levels, str):
        if levels.strip().lower() != "auto":
            raise ValueError("levels must be a list of integers or 'auto'")
        if radius_km is None:
            raise ValueError("levels='auto' needs radius_km, the distance that the levels must reach")
        return "auto"
    # Round to nearest power of 2 (GDAL/rasterio overviews use 2, 4, 8, ...)
    levels = sorted({1, *(_round_to_pow2(x) for x in levels)})
    _check_continuous_levels(levels)
    return levels


# Calculate connected condition
def _connected_habitat(connectivity, habitat, option=3):
    match option:
        case 1:
            return connectivity
        case 2:
            return habitat * connectivity
        case 3:
            out = np.multiply(habitat, connectivity, dtype=np.float32)
            np.sqrt(out, out=out)
            return out
        case _:
            raise ValueError("option must be one of 1, 2, or 3.")


def _round_to_pow2(n: int) -> int:
    # closest lower power of 2
    lower = 1 << (n.bit_length() - 1)
    # closest upper power of 2
    upper = lower << 1
    # choose whichever is nearer
    return lower if n - lower <= upper - n else upper


def _check_continuous_levels(levels: list[int]) -> None:
    for current, next_level in zip(levels, levels[1:]):
        expected = current * 2
        if next_level != expected:
            raise ValueError(
                "levels must form a continuous power-of-two sequence; "
                f"missing level {expected} between {current} and {next_level}"
            )


def _affine_product(transform, other):
    """``transform`` applied to another transform or an (x, y) point, on affine 2 and 3."""
    # affine 3 replaces * with @, which affine 2 does not have
    return transform @ other if hasattr(Affine, "__matmul__") else transform * other


def _metre_transforms(transforms: dict, metres: float) -> dict:
    """Scale level transforms from projected CRS units to metres, the engine's units."""
    if metres == 1.0:
        return transforms
    scale = Affine.scale(metres)
    return {level: tuple(_affine_product(scale, Affine(*t[:6])))[:6] for level, t in transforms.items()}


def _crop_array(array, transform, polygon):
    """
    Crop an array to the cells the polygon touches; other cells become NaN.

    The window is the polygon bounds rounded outwards to the pixel grid, and the mask uses
    ``all_touched=True``: the rule ``read_raster()`` uses to choose the computed cells (and R's
    ``.pixel_window()`` and ``touches = TRUE``). The polygon must be in the raster's CRS.
    Returns a float32 array and the transform of the window.
    """
    # Normalise transform
    if isinstance(transform, (tuple, list)):
        transform = Affine(*transform[:6])
    elif not isinstance(transform, Affine):
        raise TypeError("transform must be an affine.Affine or a 6-element tuple/list")

    # Bounds -> pixel window, rounded outwards (floor start, ceil stop) like R's
    # .pixel_window(); the tolerance stops float noise on a pixel edge adding a row or column
    minx, miny, maxx, maxy = polygon.total_bounds
    inverse = ~transform
    cols, rows = zip(*(_affine_product(inverse, (x, y)) for x in (minx, maxx) for y in (miny, maxy)))
    row_start = math.floor(min(rows) + 1e-9)
    row_stop  = math.ceil(max(rows) - 1e-9)
    col_start = math.floor(min(cols) + 1e-9)
    col_stop  = math.ceil(max(cols) - 1e-9)

    # Clip to array bounds
    nrows = array.shape[-2]
    ncols = array.shape[-1]
    row_start = max(0, row_start)
    col_start = max(0, col_start)
    row_stop  = min(nrows, row_stop)
    col_stop  = min(ncols, col_stop)

    if row_stop <= row_start or col_stop <= col_start:
        raise ValueError("Crop window is empty (polygon may be outside the raster extent).")

    # Crop
    if array.ndim == 3:
        cropped = array[:, row_start:row_stop, col_start:col_stop]
    elif array.ndim == 2:
        cropped = array[row_start:row_stop, col_start:col_stop]
    else:
        raise ValueError("array must be 2D (rows, cols) or 3D (bands, rows, cols).")

    # Update transform for the cropped window
    cropped_transform = _affine_product(transform, Affine.translation(col_start, row_start))

    # Build a mask for the cropped grid:
    # geometry_mask returns True for "masked" pixels by default.
    geoms = polygon.geometry.values
    mask_outside = geometry_mask(
        geoms,
        out_shape=(row_stop - row_start, col_stop - col_start),
        transform=cropped_transform,
        all_touched=True,
        invert=False,  # False means pixels outside polygon are True (masked)
    )

    # NaN outside the polygon (across bands if needed), like every other run's output
    out = cropped.astype(np.float32)
    out[..., mask_outside] = np.nan

    return out, cropped_transform


def _make_traversal(cond_array: np.ndarray, res_array: np.ndarray | None) -> np.ndarray | None:
    """Build the per-cell traversal value fed to the Rust path weight `w`.

    The resistance raster is decoupled from condition: it drives only path traversal, while
    condition still drives the indicator values (habitat area and the value multiplier).

    Returns
    -------
    np.ndarray or None
        ``None`` when no resistance raster is supplied, so Rust falls back to condition for
        path weighting (identical to a resistance-free run). Otherwise a float32 array of
        ``1 - resistance`` (high resistance -> high traversal cost) confined to the condition
        domain (NaN where condition is NaN, since only condition-valid cells are graph nodes).

    Notes
    -----
    Values above 1, infinite ones included, cost as much as 1, the highest resistance; finite ones
    raise a ``UserWarning``, since they may mean a missing ``resistance_scale``. Negative values
    are an error. Only cells with valid condition are judged.

    Cells that are valid in condition but have no resistance value fall back to condition for
    traversal and raise a ``UserWarning`` reporting the count; their result is unchanged from a
    resistance-free run (no cell is dropped, so the valid domain never changes silently).
    """
    if res_array is None:
        return None

    res_nan = np.isnan(res_array)
    used = ~np.isnan(cond_array)
    if np.any(res_array[used] < -_ROUNDING):
        raise ValueError(
            "resistance_file values must not be negative, but they go down to "
            f"{np.fmin.reduce(res_array[used]):g}. 0 costs as much as intact land and 1 the maximum."
        )
    n_high = int(np.count_nonzero(used & np.isfinite(res_array) & (res_array > 1.0 + _ROUNDING)))
    if n_high:
        warnings.warn(
            f"{n_high} cell(s) have resistance above 1, which costs as much as 1. Check resistance_scale.",
            UserWarning,
            stacklevel=3,
        )
    # Inverted resistance in [0, 1]: high resistance -> low traversal value -> high weight.
    tval = np.clip(1.0 - res_array, 0.0, 1.0)

    # Only the condition-valid ∩ resistance-NaN direction changes anything; warn on its count.
    gap = res_nan & used
    n_gap = int(np.count_nonzero(gap))
    if n_gap:
        warnings.warn(
            f"{n_gap} cell(s) have valid condition but missing resistance; using condition "
            "for path traversal there (unchanged from a resistance-free run).",
            UserWarning,
            stacklevel=3,
        )
        tval = np.where(res_nan, cond_array, tval)

    # Confine traversal to the condition domain: non-condition cells are not graph nodes.
    tval = np.where(used, tval, np.nan)
    return tval.astype(np.float32, copy=False)

