import textwrap
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import geopandas as gpd
from rust_conn import connectivity
from .rastio import (
    _check_band,
    _crossing_pad,
    _condition_band,
    _coordinate_info,
    _input_frame,
    _input_window,
    _match_crs,
    _memory_notice,
    _outer_reach,
    _routed_reach,
    _read_window,
    read_raster,
    write_raster,
)
from .runlog import _save_log
from .utils import (
    CROSSING_COST,
    CROSSING_WIDTH,
    OUTER_WINDOW,
    _check_scale,
    _normalise_crossing,
    _normalise_levels,
    _normalise_outer,
    _normalise_window_mode,
    _make_traversal,
    _unit_values,
    _connected_habitat,
    _crop_array,
    _metre_transforms,
)

_MAX_BERI_READ_WORKERS = 8


# Shared parameter descriptions of connectedness() and beri(), placed at "{crossing}"
_CROSSING_DOC = """nodata_crossing : {"strict", "landmass", None}, optional
    How NoData cells of `condition_file` (sea, lakes, rivers) are treated. NoData in gaps at
    most `crossing_width` kilometres wide may be crossed, at `crossing_cost`; crossed NoData
    carries movement only, with no habitat area, protected area or climate. Wider gaps are
    not crossed.
    - "strict" (default): no wider gap is crossed anywhere, at any level, including rivers
      and inlets inside one landmass; routes around them are kept, up to 1.5 times as far out
      as the search window. Only land inside the window counts, and land that can be reached
      only by leaving it counts less the farther out its routes must go, from full weight at
      the window's edge to none at 1.5 times its reach.
    - "landmass": separate landmasses are linked only across such gaps; within one
      landmass coarse levels still link land across wider water (an inlet, or a river
      whose banks join), as with None.
    - None: the legacy handling of versions 2.x, which ignores `crossing_width` and
      `crossing_cost`. The finest level does not cross NoData, but coarser levels link land
      on both sides of gaps narrower than about twice their cell size, at no cost, and only
      from some cells: a compact island near other land can have a linked part and a sealed
      part. Results then differ from version 2.x only by its rounding (see Notes).
    Without NoData every setting gives the same results. "strict" with `crossing_width=0`
    crosses no gap, but it is not None: coarse levels never link land across NoData.
crossing_width : float, optional
    Widest NoData gap crossed, in kilometres (finite, >= 0; default 1). A hard limit: wider
    gaps are never crossed, whatever their cost. Set it to 0 when NoData marks areas that
    should not be traversed. A gap is the straight distance between two shores, from cell
    edge to cell edge at base resolution, and may pass the limit by a millionth of it, for
    rounding. Land on both sides of a gap within the limit is linked, also through islands in
    between: the limit is on each gap, not on all the water a path crosses. Geographic
    rasters use the cell width at the latitude of the gap, which agrees with distances on the
    sphere within 0.1% up to 70 degrees with cells of 1/120 degree or smaller. Nearer the
    poles or with coarser cells, use a projected raster if gaps close to the limit matter.
    With an open-border `polygon_mask`, the read window grows by this width. Ignored when
    `nodata_crossing` is None, with a notice when changed.
crossing_cost : float, optional
    Movement cost of crossed NoData per unit distance, relative to intact land (finite,
    >= 1; default 4): a penalty on permitted crossings, so 1 costs as much as intact land
    and 4 four times as much. It is independent of condition, resistance and `max_cost`,
    and may exceed `max_cost`; a coarse cell holding land and crossable NoData costs the
    mean of their costs. The intact reference landscape pays the same cost, so water never
    lowers the score of intact land by itself; it still makes habitat across water count for
    less. No effect when `crossing_width` is 0; ignored when `nodata_crossing` is None, with
    a notice when changed.
    Width and cost are both independent of `lambdas`. Their defaults are pragmatic,
    literature-informed choices, not universally calibrated ecological parameters:
    appropriate values depend on the species, spatial resolution, timescale and assessment
    objectives, such as longer-term climate-related assessments with `beri()`."""


# Connectedness main funciton
def connectedness(
        condition_file: str,
        *,
        band: int | None = None,
        scale: float | tuple | None = None,
        pa_file: str | None = None,
        pa_to_pa: bool = False,
        option: int = 3,
        resistance_file: str | None = None,
        resistance_scale: float | None = None,
        lambdas: list[float] = [2, 20, 200],
        max_cost: float = 2.0,
        levels: list[int] | str = [2, 4, 8, 16, 32],
        window_size: int = 5,
        outer_window: int = OUTER_WINDOW,
        radius_km: float | None = None,
        lat_correction: bool = False,
        window_mode: str = "circular",
        polygon_mask: gpd.GeoDataFrame | None = None,
        closed_border: bool = False,
        nodata_crossing: str | None = "strict",
        crossing_width: float = CROSSING_WIDTH,
        crossing_cost: float = CROSSING_COST,
        n_threads: int | None = None,
        filename: str = "",
        save_log: bool | None = None,
    ):
    """Computes a multi-scale habitat and PARC connectedness metrics
    
    This based on habiat condition using a hierarchical neighborhood-based over multiple resolution
    levels (raster overviews), which are generated on-the-fly.

    The approximate one-sided search reach in the condition raster is computed as:
    max-reach = outer_window * max(levels) * resolution
    or is `radius_km` when it is given.

    Every argument after `condition_file` is keyword-only, e.g.
    `connectedness("condition.tif", pa_file="pa.tif", lambdas=[2, 20])`.

    Parameters
    ----------
    condition_file : str
        Path to the input habitat-condition raster file. Values must range from 0 to 1, after
        division by `scale` when it is given; others are an error.
    band : int, optional
        The 1-based band of `condition_file` to use, numbered as in GDAL, rasterio and terra,
        e.g. one year of a condition time series stored as a multi-band raster. If None
        (default), `condition_file` must have one band. It selects a band of `condition_file`
        only: `pa_file` and `resistance_file` must have one band whatever `band` is, so write
        the layer to use to a single-band raster first.
    scale : float or tuple, optional
        Finite positive divisors for the condition and PA rasters.
        - If a single float is provided, it is applied only to the condition raster.
        - If a tuple of two values is provided, the first value scales the condition raster
        and the second value scales the PA raster.
        - Each element may be ``None``, ``0``, or ``1`` to indicate no scaling for that raster.
    pa_file : str, optional
        Path to the single-band raster file containing protected-area (PA) proportions, from 0 to
        1 after division by the second value of `scale`. This
        file is required to calculate PARC-connectedness. If provided, the function will
        compute PARC-connectedness instead of standard habitat connectedness. If `None`, only
        habitat connectedness is calculated.
    pa_to_pa : bool, optional
        PARC edition only (requires `pa_file`). If True, restrict the source-destination
        connectivity so that only graph nodes falling on a protected area contribute to the
        connectedness *numerator*. Paths still route through the intermediate non-PA landscape
        and their adjusted/intact distances are unchanged; the *denominator* also keeps the full
        reachable area exactly as when False, so only the numerator changes. A destination cell
        outside every PA contributes nothing to the numerator, and a coarse cell straddling a PA
        boundary contributes only its protected fraction. An isolated PA (one that can reach no
        other PA) scores 0. If False (default), every reachable cell is counted, i.e. the
        original PARC behaviour. Ignored when `pa_file` is None.
    option : int, optional
        Option flag to generate the connected condition from connectedness and input habitat-condition 
        (this is ignored for PARC-connectedness).
        Default is 3:
            - 1: connectedness
            - 2: connectedness * condition
            - 3: sqrt(connectedness * condition)
    resistance_file : str, optional
        Path to an optional single-band resistance raster (values in [0, 1], high = harder to
        cross). When provided it is decoupled from condition and used *only* for path traversal:
        the weight becomes `w = 1 + (max_cost - 1) * resistance`. Condition still
        drives all indicator values (habitat area and the value multiplier). If ``None``
        (default), the condition raster is used for traversal too.
        On valid habitat, NaN and declared NoData use condition with a warning. Positive
        infinity allows passage at `max_cost`. Finite values above 1 are capped at 1 with
        a warning. Negative values raise an error.
    resistance_scale : float, optional
        Finite positive divisor for resistance. None, 0 and 1 leave it unchanged.
    lambdas : list of float, optional
        The bandwidth values for the connectivity kernels. Controls the distance over 
        which the condition is used in the connectivity as a measure of organism 
        dispersal. Default is [2, 20, 200].
    max_cost : float, optional
        The cost of moving through a fully-degraded site. Used in weighting the path traversal
        (default = 2, i.e. twice the cost of passing through an intact cell). Applied as
        `w = 1 + (max_cost - 1) * (1 - t)`, where `t` is the traversal value: the condition
        value by default, or `1 - resistance` when `resistance_file` is given (see above).
        Crossed NoData costs `crossing_cost` instead.
    levels : list of int or "auto"
        List of overview levels used for multi-scale analysis. Must form a continuous
        power-of-two sequence (1 is added internally).
        Default is [2, 4, 8, 16, 32].
        "auto" needs `radius_km`: it uses levels 1, 2, 4, ... up to the first whose window of
        `window_size` reaches the radius, or spans the raster. It depends on the raster, not on
        `polygon_mask`: on geographic grids it takes the raster's widest cells, those nearest
        the equator. No other setting adds levels. The levels decide how distant land is
        aggregated, so scores can step where a larger radius adds one; to compare radii, give
        the same levels to each run.
    window_size : int
        Odd local window width used for non-coarsest levels. For instance,
        window_size=3 produces an effective 6×6 current-level window in the
        multi-resolution framework.
        Default is 5.
    outer_window : int, optional
        Odd coarsest-level window width used to set the long-range search reach.
        Must be greater than or equal to window_size. Ignored when `radius_km` is given.
        Default is 9.
    radius_km : float, optional
        Search radius in kilometres, used instead of `outer_window`: the straight-line radius of
        a circular window, or half the side of a square one. The coarsest level covers the
        distances from the window of the level before it, `max(levels) / 2 * window_size` cells,
        to the radius, and must have some to cover; cells cut by the radius count with the
        fraction inside it. With few levels a large radius needs many cells: it is slow, and a
        notice says when it also needs much memory. Geographic rasters also need
        `lat_correction=True`. Default is None.
    lat_correction : bool, optional
        On geographic rasters, whose cells narrow towards the poles, widen the coarsest level's
        window east-west to reach as many kilometres as north-south, with `outer_window` or
        `radius_km`. Without it the east-west reach shrinks with the cosine of the latitude, to
        half at 60 degrees. Finer levels keep their windows, so at higher latitudes coarser
        cells start at shorter distances east-west. The width follows the focal cell's latitude
        for the whole window, whose reach therefore differs with direction: a radius of 300 km
        reaches 295 to 305 km at 60 degrees, 290 to 310 at 75 and 266 to 328 at 85. Focal cells
        beyond 85 degrees raise an error; the limit bounds the window's width and is not one of
        accuracy, so use a raster in a suitable projection, such as a polar one, for long
        distances at high latitudes. Ignored on projected rasters, with a notice. Default is
        False.
    window_mode : {"circular", "square"}, optional
        Multi-resolution window construction mode. "circular" uses
        source-centered circular annuli with fractional area/count support at
        annulus boundaries. "square" uses the same source-centered fractional
        construction with square annuli. Default is "circular".
    polygon_mask : gpd.GeoDataFrame, optional
        A GeoDataFrame containing polygon geometry that defines the area of
        interest. If provided, analysis is limited to this area; if None,
        the entire image is processed. See `closed_border` for boundary behavior.
        Only cells touched by the polygon are computed and returned; the output covers
        the polygon bounds on the raster grid, with NaN in cells it does not touch.
    closed_border : bool
        Specifies how polygon boundaries are handled when `polygon_mask`
        is provided. If True, only cells inside the polygon are included.
        If False (default), the landscape outside the polygon, within the search reach (1.5
        times as far with "strict" crossing, for its routes), is read and used for routing and
        windows, so the touched cells get the values a whole-raster run gives them.
    {crossing}
    n_threads : int, optional
        Worker threads, default None (all available cores). Each thread needs its own
        graph. Use fewer threads for wide windows or highly fragmented land in strict
        mode, where memory per thread can greatly exceed the estimate.
    filename : str, optional
        Path to save the output file as a GeoTIFF. If empty, the result is not written to disk.
        Default is "".
    save_log : bool, optional
        Whether to write a run log beside `filename` once it is written: a small text file of
        the settings, inputs and output of the run, with the output's extension replaced by
        `.toml` (`result.tif` gets `result.toml`). The log records the NoData crossing used,
        including `nodata_crossing = "none"` for the legacy handling. Eco-Connectivity Studio
        restores the settings of a log dropped on its window. An existing run log is replaced,
        but another file of that name is kept, with a warning. Not writing the log is a
        warning, never an error. If None (default), logs are written unless the environment
        variable `CONNECTIVITY_SAVE_LOG` is `0`, `false`, `no` or `off`, which also turns off
        the R package's logs. Nothing is written when `filename` is empty.

    Returns
    -------
    Connectedness or connected-habiat array (depending on the 'option') and optianlly saves it to disk.

    Notes
    -----
    - `pa_file` and `resistance_file` must have one band and the CRS and resolution of
      `condition_file`, lie on its grid and cover the analysis window, as in the R package; they
      may extend beyond it.
    - `polygon_mask` is reprojected to the CRS of `condition_file`; both must have a CRS, or
      both omit one.
    - Projected CRS units are converted to metres for distances (`lambdas` are in kilometres);
      geographic coordinates use degrees. A missing raster CRS raises a warning, and
      coordinates are then assumed to be degrees for cells smaller than one unit and metres
      for larger cells; mixed cases are judged from whether the extent fits longitude/latitude
      bounds.
    - Paths and sums are calculated in double precision since version 3.1. Earlier versions
      rounded each step of a path to 10 m, so their results differ slightly from these with
      any settings, and more on cells of tens of metres. Scores are repeatable for any number
      of threads on the same build and platform.
    - The default NoData crossing changed in version 3.0 from the legacy handling to
      "strict" with a 1 km width and a cost of 4, an intentional change of method: results
      change wherever NoData lies near land. Pass `nodata_crossing=None` for the handling of
      version 2.x.
    - Appropriate choice of `lambdas` and `levels` significantly affects the output connectedness.
    - This function is suitable for applications in spatial pattern analysis, texture segmentation,

    """
    started = time.perf_counter()
    window_mode = _normalise_window_mode(window_mode)
    _check_band(band)
    nodata_crossing = _normalise_crossing(nodata_crossing, crossing_width, crossing_cost)

    # Before reading raster, fix neighbours window
    outer_window = _normalise_outer(outer_window, window_size, radius_km)

    # PA target-gating only applies to PARC-connectedness (needs a PA file to define targets).
    if pa_to_pa and pa_file is None:
        print("Notice: 'pa_to_pa' is ignored because no 'pa_file' was provided.")
    pa_to_pa = bool(pa_to_pa) and (pa_file is not None)

    # Validate optional divisors even if the focal mask later proves empty.
    if isinstance(scale, tuple):
        if len(scale) not in (1, 2):
            raise ValueError("scale must give one condition divisor or a pair of condition and PA divisors")
        s1, s2 = (scale + (None,))[:2]
    else:
        s1, s2 = scale, None
    _check_scale(s2, "the second value of scale")
    _check_scale(resistance_scale, "resistance_scale")

    levels = _normalise_levels(levels, radius_km)

    # The condition band, then coordinates as in R: the polygon in the raster's CRS, engine
    # units in degrees or metres
    cond_band = _condition_band(condition_file, band)
    crs, is_geo, metres = _coordinate_info(condition_file)
    if polygon_mask is not None:
        polygon_mask = _match_crs(polygon_mask, crs, "polygon_mask")

    # The run's levels, and the cells of the coarsest one that its window reaches along rows and columns
    levels, lat_correction, reach = _outer_reach(
        condition_file, polygon_mask, levels, window_size, outer_window, radius_km, lat_correction,
        window_mode, is_geo, metres,
    )

    # For closed border there'll be no padding. NoData crossing reads its gap width further, and strict
    # crossing the routes beyond the window
    reach = _routed_reach(reach, nodata_crossing)
    pad_size = 0 if closed_border else reach
    if pad_size and nodata_crossing is not None:
        gap = _crossing_pad(condition_file, crossing_width, is_geo, metres, max(levels))
        pad_size = (reach[0] + gap, reach[1] + gap)
    _memory_notice(condition_file, polygon_mask, levels, reach, pad_size or (0, 0), window_size, n_threads,
                   nodata_crossing)

    # Read condition raster overviews; this checks levels as well
    cond_array, mask_array, affine_dict, _, tile_row0, tile_col0 = read_raster(
        file_path=condition_file,
        polygon=polygon_mask, 
        levels=levels, 
        scale=s1, # only for condition raster
        expand_px=pad_size,
        band=cond_band,
    )
    cond_array = _unit_values(cond_array, "condition_file", "scale")

    # Other inputs must cover the condition's window on its grid, as in R; check them all first
    window, outside = _input_frame(polygon_mask, closed_border, affine_dict, mask_array, tile_row0, tile_col0)
    if pa_file is not None:
        pa_window = _input_window(pa_file, "pa_file", condition_file, window)
    if resistance_file is not None:
        res_window = _input_window(resistance_file, "resistance_file", condition_file, window)

    # Return early if the analysis window has no usable condition cells.
    if np.isnan(cond_array).all() or np.all(mask_array):
        out_array = np.full(mask_array.shape, np.nan, dtype=np.float32)
    else:
        # Process PA-array for PARC-connectedness
        pa_mask = None
        if pa_file is not None:
            pa_array = _read_window(pa_file, pa_window, outside, scale=s2, band=1)
            pa_array = _unit_values(pa_array, "pa_file", "the second value of scale")

            # Update the condition dict with the max(c, p) for each cell in each level
            cond_array = np.maximum(cond_array, pa_array)

            # Protected cells, prop > 0, where condition and PA are valid. Those that the polygon
            # touches are the focal cells; the others are destinations of `pa_to_pa` only
            pa_mask = ~((pa_array > 0) & ~np.isnan(cond_array))
            mask_array = mask_array | pa_mask

        # After applying polygon/PA masks, there may be no valid cells left to analyse.
        if np.all(mask_array):
            out_array = np.full(mask_array.shape, np.nan, dtype=np.float32)
        else:
            # Optional resistance raster -> traversal values (decoupled from condition; used
            # only for path weighting). None keeps the resistance-free behaviour unchanged.
            res_array = None
            if resistance_file is not None:
                res_array = _read_window(resistance_file, res_window, outside, scale=resistance_scale, band=1)
            traversal = _make_traversal(cond_array, res_array)

            # The base Rust connectivity funciton
            conn_array = connectivity(
                condition = cond_array,
                mask = mask_array,
                transgrid_list = None,
                transforms = _metre_transforms(affine_dict, metres),
                levels = levels,
                lambdas = lambdas,
                is_geo = is_geo,
                max_cost = max_cost,
                window_size = window_size,
                outer_window = outer_window,
                radius_km = radius_km,
                lat_correction = lat_correction,
                offsets = (tile_row0, tile_col0),
                traversal = traversal,
                n_threads = n_threads,
                window_mode = window_mode,
                pa_to_pa = pa_to_pa,
                pa_mask = pa_mask if pa_to_pa else None,
                nodata_crossing = nodata_crossing,
                crossing_width = crossing_width,
                crossing_cost = crossing_cost,
            )

            # Calculate the connected-habitat or just return the PARC-connectedness
            if pa_file is None:
                out_array = _connected_habitat(conn_array, cond_array, option=option)
            else:
                out_array = conn_array

    tr = affine_dict[1]
    # Crop array back to the cells the polygon touches
    if not closed_border and polygon_mask is not None:
        out_array, tr = _crop_array(out_array, tr, polygon_mask)

    if len(filename) > 3:
        write_raster(out_array, outfile=filename, template=condition_file, transform=tr)
        _save_log(
            filename, save_log, started,
            indicator="connected_habitat" if pa_file is None else "parc",
            option=option, pa_to_pa=pa_to_pa, lambdas=lambdas, levels=levels,
            max_cost=max_cost, window_size=window_size, outer_window=outer_window,
            radius_km=radius_km, lat_correction=lat_correction,
            window_mode=window_mode, condition_scale=s1, protected_areas_scale=s2,
            resistance_scale=resistance_scale, band=band, closed_border=closed_border,
            condition=condition_file, resistance=resistance_file, protected_areas=pa_file,
            polygon_mask=polygon_mask, threads=n_threads, nodata_crossing=nodata_crossing,
            crossing_width=crossing_width, crossing_cost=crossing_cost,
        )

    return out_array



# BERI main funciton
def beri(
        condition_file: str,
        *,
        band: int | None = None,
        scale: float | None = None,
        current_file: str,
        future_files: list[str] | None = None,
        resistance_file: str | None = None,
        resistance_scale: float | None = None,
        lambdas: list[float] = [2, 20, 200],
        max_cost: float = 2.0,
        levels: list[int] | str = [2, 4, 8, 16, 32],
        window_size: int = 5,
        outer_window: int = OUTER_WINDOW,
        radius_km: float | None = None,
        lat_correction: bool = False,
        window_mode: str = "circular",
        polygon_mask: gpd.GeoDataFrame | None = None,
        closed_border: bool = False,
        nodata_crossing: str | None = "strict",
        crossing_width: float = CROSSING_WIDTH,
        crossing_cost: float = CROSSING_COST,
        n_threads: int | None = None,
        filename: str = "",
        save_log: bool | None = None,
    ):
    """Computes the Bioclimatic Ecosystem Resilience Index (BERI)

    BERI measures the capacity of ecosystems to retain biodiversity under 
    projected future climate scenarios. It combines spatial connectedness 
    of habitat condition with projected species turnover, comparing current 
    and future scenarios to assess resilience.

    This algorithm operates on the overview layers of a raster file that are generated on-the-fly.
    
    The approximate one-sided search reach in the condition raster is computed as:
    max-reach = outer_window * max(levels) * resolution
    or is `radius_km` when it is given.

    Every argument after `condition_file` is keyword-only, and `current_file` is required, e.g.
    `beri("condition.tif", current_file="1990.tif", future_files=["2050.tif"])`.

    Parameters
    ----------
    condition_file : str
        Path to the input habitat-condition raster file. Values must range from 0 to 1, after
        division by `scale` when it is given; others are an error.
    band : int, optional
        The 1-based band of `condition_file` to use, numbered as in GDAL, rasterio and terra,
        e.g. one year of a condition time series stored as a multi-band raster. If None
        (default), `condition_file` must have one band. It selects a band of `condition_file`
        only: `resistance_file` must have one band whatever `band` is, and `current_file` and
        `future_files` keep all their bands, which are environmental variables.
    scale : float, optional
        Finite positive divisor for the condition raster. None, 0 and 1 leave it unchanged.
    current_file : str
        Required. Path to the current compositional turnover layer (e.g., dissimilarity surface
        under current climate), with one band or more.
    future_files : list of str, optional
        List of file paths representing future compositional turnover layers (scenarios).
        Each must have the same number and order of bands as `current_file`.
    resistance_file : str, optional
        Path to an optional single-band resistance raster (values in [0, 1], high = harder to
        cross). When provided it is decoupled from condition and used *only* for path traversal:
        the weight becomes `w = 1 + (max_cost - 1) * resistance`. Condition still
        drives all indicator values. If ``None`` (default), condition is used for traversal too.
        On valid habitat, NaN and declared NoData use condition with a warning. Positive
        infinity allows passage at `max_cost`. Finite values above 1 are capped at 1 with
        a warning. Negative values raise an error.
    resistance_scale : float, optional
        Finite positive divisor for resistance. None, 0 and 1 leave it unchanged.
    lambdas : list of float, optional
        The bandwidth values for the connectivity kernels. Controls the distance over 
        which the condition is used in the connectivity as a measure of organism 
        dispersal. Default is [2, 20, 200].
    max_cost : float, optional
        The cost of moving through a fully-degraded site. Used in weighting the path traversal
        (default = 2, i.e. twice the cost of passing through an intact cell). Applied as
        `w = 1 + (max_cost - 1) * (1 - t)`, where `t` is the traversal value: the condition
        value by default, or `1 - resistance` when `resistance_file` is given (see above).
        Crossed NoData costs `crossing_cost` instead.
    levels : list of int or "auto"
        List of overview levels used for multi-scale analysis. Must form a continuous
        power-of-two sequence (1 is added internally).
        Default is [2, 4, 8, 16, 32].
        "auto" needs `radius_km`: it uses levels 1, 2, 4, ... up to the first whose window of
        `window_size` reaches the radius, or spans the raster. It depends on the raster, not on
        `polygon_mask`: on geographic grids it takes the raster's widest cells, those nearest
        the equator. No other setting adds levels. The levels decide how distant land is
        aggregated, so scores can step where a larger radius adds one; to compare radii, give
        the same levels to each run.
    window_size : int
        Odd local window width used for non-coarsest levels. For instance,
        window_size=3 produces an effective 6x6 current-level window in the
        multi-resolution framework.
        Default is 5.
    outer_window : int, optional
        Odd coarsest-level window width used to set the long-range search reach.
        Must be greater than or equal to window_size. Ignored when `radius_km` is given.
        Default is 9.
    radius_km : float, optional
        Search radius in kilometres, used instead of `outer_window`: the straight-line radius of
        a circular window, or half the side of a square one. The coarsest level covers the
        distances from the window of the level before it, `max(levels) / 2 * window_size` cells,
        to the radius, and must have some to cover; cells cut by the radius count with the
        fraction inside it. With few levels a large radius needs many cells: it is slow, and a
        notice says when it also needs much memory. Geographic rasters also need
        `lat_correction=True`. Default is None.
    lat_correction : bool, optional
        On geographic rasters, whose cells narrow towards the poles, widen the coarsest level's
        window east-west to reach as many kilometres as north-south, with `outer_window` or
        `radius_km`. Without it the east-west reach shrinks with the cosine of the latitude, to
        half at 60 degrees. Finer levels keep their windows, so at higher latitudes coarser
        cells start at shorter distances east-west. The width follows the focal cell's latitude
        for the whole window, whose reach therefore differs with direction: a radius of 300 km
        reaches 295 to 305 km at 60 degrees, 290 to 310 at 75 and 266 to 328 at 85. Focal cells
        beyond 85 degrees raise an error; the limit bounds the window's width and is not one of
        accuracy, so use a raster in a suitable projection, such as a polar one, for long
        distances at high latitudes. Ignored on projected rasters, with a notice. Default is
        False.
    window_mode : {"circular", "square"}, optional
        Multi-resolution window construction mode. "circular" uses
        source-centered circular annuli with fractional area/count support at
        annulus boundaries. "square" uses the same source-centered fractional
        construction with square annuli. Default is "circular".
    polygon_mask : gpd.GeoDataFrame, optional
        A GeoDataFrame containing polygon geometry that defines the area of
        interest. If provided, analysis is limited to this area; if None,
        the entire image is processed. See `closed_border` for boundary behavior.
        Only cells touched by the polygon are computed and returned; the output covers
        the polygon bounds on the raster grid, with NaN in cells it does not touch.
    closed_border : bool
        Specifies how polygon boundaries are handled when `polygon_mask`
        is provided. If True, only cells inside the polygon are included.
        If False (default), the landscape outside the polygon, within the search reach (1.5
        times as far with "strict" crossing, for its routes), is read and used for routing and
        windows, so the touched cells get the values a whole-raster run gives them.
    {crossing}
    n_threads : int, optional
        Worker threads, default None (all available cores). Each thread needs its own
        graph. Use fewer threads for wide windows or highly fragmented land in strict
        mode, where memory per thread can greatly exceed the estimate.
    filename : str, optional
        Path to save the resulting BERI raster as a GeoTIFF. If empty, the output is not written
        to disk. Default is "".
    save_log : bool, optional
        Whether to write a run log beside `filename` once it is written, as in
        `connectedness()`: `result.tif` gets `result.toml`. If None (default), logs are written
        unless the environment variable `CONNECTIVITY_SAVE_LOG` is `0`, `false`, `no` or `off`.

    Returns
    -------
    numpy.ndarray
        2D float32 array of BERI scores, with NaN in missing and polygon-masked cells. With an
        open-border `polygon_mask`, it covers the polygon bounds on the raster grid. It is also
        written to `filename` when given.

    Notes
    -----
    - `current_file`, `future_files` and `resistance_file` must have the CRS and resolution of
      `condition_file`, lie on its grid and cover the analysis window, as in the R package; they
      may extend beyond it. Scenarios may have one band or more; `resistance_file` must have one
      band.
    - `polygon_mask` is reprojected to the CRS of `condition_file`; both must have a CRS, or
      both omit one.
    - Projected CRS units are converted to metres for distances (`lambdas` are in kilometres);
      geographic coordinates use degrees. A missing raster CRS raises a warning, and
      coordinates are then assumed to be degrees for cells smaller than one unit and metres
      for larger cells; mixed cases are judged from whether the extent fits longitude/latitude
      bounds.
    - Paths and sums are calculated in double precision since version 3.1. Earlier versions
      rounded each step of a path to 10 m, so their results differ slightly from these with
      any settings, and more on cells of tens of metres. Scores are repeatable for any number
      of threads on the same build and platform.
    - The default NoData crossing changed in version 3.0 from the legacy handling to
      "strict" with a 1 km width and a cost of 4, an intentional change of method: results
      change wherever NoData lies near land. Pass `nodata_crossing=None` for the handling of
      version 2.x. Under "strict" and "landmass", coarse cells' climate is
      averaged over their land cells only, so climate values on NoData never change a score.
    - BERI is derived by aggregating scenario results to capture the capacity of the ecosystem to maintain biodiversity.

    """
    started = time.perf_counter()
    window_mode = _normalise_window_mode(window_mode)
    _check_band(band)
    nodata_crossing = _normalise_crossing(nodata_crossing, crossing_width, crossing_cost)

    # Before reading raster, fix neighbours window
    outer_window = _normalise_outer(outer_window, window_size, radius_km)

    # Avoid mutable default/list aliasing across repeated calls (e.g., tiled loops).
    if future_files is None:
        future_files = []

    # Only the condition divisor applies to BERI.
    if isinstance(scale, tuple):
        if len(scale) not in (1, 2):
            raise ValueError("scale must give a condition divisor")
        scale = scale[0]
    _check_scale(resistance_scale, "resistance_scale")

    levels = _normalise_levels(levels, radius_km)

    # The condition band, then coordinates as in R: the polygon in the raster's CRS, engine
    # units in degrees or metres
    cond_band = _condition_band(condition_file, band)
    crs, is_geo, metres = _coordinate_info(condition_file)
    if polygon_mask is not None:
        polygon_mask = _match_crs(polygon_mask, crs, "polygon_mask")

    # The run's levels, and the cells of the coarsest one that its window reaches along rows and columns
    levels, lat_correction, reach = _outer_reach(
        condition_file, polygon_mask, levels, window_size, outer_window, radius_km, lat_correction,
        window_mode, is_geo, metres,
    )

    # For closed border there'll be no padding. NoData crossing reads its gap width further, and strict
    # crossing the routes beyond the window
    reach = _routed_reach(reach, nodata_crossing)
    pad_size = 0 if closed_border else reach
    if pad_size and nodata_crossing is not None:
        gap = _crossing_pad(condition_file, crossing_width, is_geo, metres, max(levels))
        pad_size = (reach[0] + gap, reach[1] + gap)
    _memory_notice(condition_file, polygon_mask, levels, reach, pad_size or (0, 0), window_size, n_threads,
                   nodata_crossing)

    # Read raster overview as a dictionary; this checks levels as well.
    cond_array, mask_array, affine_dict, _, tile_row0, tile_col0  = read_raster(
        file_path=condition_file,
        polygon=polygon_mask, 
        levels=levels, 
        scale=scale, # only for condition raster
        expand_px=pad_size,
        band=cond_band,
    )
    cond_array = _unit_values(cond_array, "condition_file", "scale")

    # Other inputs must cover the condition's window on its grid, as in R; check them all first.
    # Scenarios, current climate first, keep their band axis even with one band.
    window, outside = _input_frame(polygon_mask, closed_border, affine_dict, mask_array, tile_row0, tile_col0)
    names = ["current_file", *(f"future_files[{i}]" for i in range(len(future_files)))]
    scenarios = [
        (path, _input_window(path, name, condition_file, window, single=False))
        for path, name in zip([current_file, *future_files], names)
    ]
    if len({bands for _, (_, bands) in scenarios}) > 1:
        raise ValueError("Every climate scenario must have the same band count as current_file")
    if resistance_file is not None:
        res_window = _input_window(resistance_file, "resistance_file", condition_file, window)

    # Return early if the analysis window has no usable condition cells.
    if np.isnan(cond_array).all() or np.all(mask_array):
        out_array = np.full(mask_array.shape, np.nan, dtype=np.float32)
    else:
        # Climate bands are not scaled
        def _read_transgrid(scenario):
            path, (scenario_window, _) = scenario
            return _read_window(path, scenario_window, outside)

        if len(scenarios) == 1:
            trans_grids = [_read_transgrid(scenarios[0])]
        else:
            max_workers = min(len(scenarios), _MAX_BERI_READ_WORKERS)
            with ThreadPoolExecutor(max_workers=max_workers) as executor:
                trans_grids = list(executor.map(_read_transgrid, scenarios))

        # Optional resistance raster -> traversal values (decoupled from condition; used only
        # for path weighting). None keeps the resistance-free behaviour unchanged.
        res_array = None
        if resistance_file is not None:
            res_array = _read_window(resistance_file, res_window, outside, scale=resistance_scale, band=1)
        traversal = _make_traversal(cond_array, res_array)

        # The base Rust connectivity funciton
        out_array = connectivity(
            condition = cond_array,
            mask = mask_array,
            transgrid_list = trans_grids,
            transforms = _metre_transforms(affine_dict, metres),
            levels = levels,
            lambdas = lambdas,
            is_geo = is_geo,
            max_cost = max_cost,
            window_size = window_size,
            outer_window = outer_window,
            radius_km = radius_km,
            lat_correction = lat_correction,
            offsets = (tile_row0, tile_col0),
            traversal = traversal,
            n_threads = n_threads,
            window_mode = window_mode,
            nodata_crossing = nodata_crossing,
            crossing_width = crossing_width,
            crossing_cost = crossing_cost,
        )

    tr = affine_dict[1]
    # Crop array back to the cells the polygon touches
    if not closed_border and polygon_mask is not None:
        out_array, tr = _crop_array(out_array, tr, polygon_mask)

    if len(filename) > 3:
        write_raster(out_array, outfile=filename, template=condition_file, transform=tr)
        _save_log(
            filename, save_log, started,
            indicator="beri", lambdas=lambdas, levels=levels, max_cost=max_cost,
            window_size=window_size, outer_window=outer_window, radius_km=radius_km,
            lat_correction=lat_correction, window_mode=window_mode,
            condition_scale=scale, resistance_scale=resistance_scale, band=band,
            closed_border=closed_border, condition=condition_file, resistance=resistance_file,
            current_climate=current_file, future_climates=future_files,
            polygon_mask=polygon_mask, threads=n_threads, nodata_crossing=nodata_crossing,
            crossing_width=crossing_width, crossing_cost=crossing_cost,
        )

    return out_array


def _with_crossing(doc):
    """`doc` with `_CROSSING_DOC` at its "{crossing}" line, indented as that line is (Python 3.13
    removes docstrings' common indentation, earlier versions keep it); None under `python -OO`."""
    if not doc:
        return doc
    line = next(line for line in doc.splitlines() if line.strip() == "{crossing}")
    return doc.replace(line, textwrap.indent(_CROSSING_DOC, line[: len(line) - len(line.lstrip())]))


connectedness.__doc__ = _with_crossing(connectedness.__doc__)
beri.__doc__ = _with_crossing(beri.__doc__)
