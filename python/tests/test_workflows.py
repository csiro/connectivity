"""Regression tests for the Python workflows on the bundled Tasmania example data.

Exact checks (NaN placement, identical repeats, seamless tiles, Connected Habitat
post-processing) are platform independent; the frozen means allow for floating-point differences
between platforms.
"""

import warnings

import numpy as np
import pytest
import rasterio
from affine import Affine

import connectivity as cn
import rust_conn
from connectivity import example_data_path
from connectivity import rastio
from connectivity.rastio import _auto_levels, read_raster
from connectivity.utils import _crop_array

COND = example_data_path("site_condition")
PA = example_data_path("pa_proportion")
CURRENT = example_data_path("transgrids/1990")
FUTURES = [example_data_path(f"transgrids/{n}") for n in ("ACC50_85", "GFD50_85", "IPS50_45")]
THREADS = 4
SHAPE = (516, 588)
RTOL = 1e-5
SHORT = dict(levels=[2, 4], outer_window=3, window_size=3, n_threads=THREADS)
LEGACY = dict(nodata_crossing=None)  # the NoData handling of 2.x, which FROZEN uses

# Means of the f64 engine (default parameters unless noted, window_size 5). Every cell agrees with
# an f64 calculation on the same graphs to 1e-7; 2.5.0's rounded path costs gave means that differ
# by up to 6e-4 relative
FROZEN = {
    "connectedness": 0.3621067514355213,
    "parc": 0.6967334219290383,
    "parc_pa_to_pa": 0.5651665813581837,
    "beri": 0.407775222607516,
    "beri_current": 0.4676257216275008,
    "resistance": 0.31136921942014933,
    "square_short": 0.4178707299667484,  # square windows, levels [2, 4, 8], outer_window 5
}


def bits(a):
    return np.ascontiguousarray(a).view(np.uint32)


def nanmean(a):
    return float(np.nanmean(np.asarray(a, dtype=np.float64)))


@pytest.fixture(scope="module")
def condition():
    return read_raster(COND, levels=[1])[0]


@pytest.fixture(scope="module")
def connectedness():
    return cn.connectedness(condition_file=COND, option=1, n_threads=THREADS, **LEGACY)


def test_habitat_options(condition, connectedness):
    assert connectedness.dtype == np.float32 and connectedness.shape == SHAPE
    np.testing.assert_array_equal(np.isnan(connectedness), np.isnan(condition))
    finite = connectedness[np.isfinite(connectedness)]
    assert finite.min() >= 0 and finite.max() <= 1
    assert nanmean(connectedness) == pytest.approx(FROZEN["connectedness"], rel=RTOL)
    # Connected Habitat stays in Python: option 2 = condition x connectedness, 3 = its sqrt
    option2 = cn.connectedness(condition_file=COND, option=2, n_threads=THREADS, **LEGACY)
    option3 = cn.connectedness(condition_file=COND, n_threads=THREADS, **LEGACY)
    np.testing.assert_array_equal(bits(option2), bits(condition * connectedness))
    np.testing.assert_array_equal(bits(option3), bits(np.sqrt(np.multiply(condition, connectedness, dtype=np.float32))))
    with pytest.raises(ValueError, match="option must be one of 1, 2, or 3"):
        cn.connectedness(condition_file=COND, option=4, levels=[2, 4, 8], outer_window=5, n_threads=THREADS)


def test_thread_counts():
    kwargs = dict(condition_file=COND, levels=[2, 4, 8], outer_window=5, option=1)
    expected = cn.connectedness(**kwargs, n_threads=1)
    for n_threads in (2, THREADS, None):
        np.testing.assert_array_equal(bits(cn.connectedness(**kwargs, n_threads=n_threads)), bits(expected))


def test_window_modes(connectedness):
    square = cn.connectedness(condition_file=COND, option=1, window_mode="square", levels=[2, 4, 8],
                              outer_window=5, n_threads=THREADS, **LEGACY)
    np.testing.assert_array_equal(np.isnan(square), np.isnan(connectedness))
    assert nanmean(square) == pytest.approx(FROZEN["square_short"], rel=RTOL)
    with pytest.raises(ValueError, match="window_mode must be one of"):
        cn.connectedness(condition_file=COND, window_mode="block")


def test_parc_and_pa_to_pa(condition):
    pa = read_raster(PA, levels=[1])[0]
    parc = cn.connectedness(condition_file=COND, pa_file=PA, n_threads=THREADS, **LEGACY)
    gated = cn.connectedness(condition_file=COND, pa_file=PA, pa_to_pa=True, n_threads=THREADS, **LEGACY)
    # PARC evaluates protected cells only; the output is connectedness (no Connected Habitat)
    protected = (pa > 0) & ~np.isnan(np.maximum(condition, pa))
    np.testing.assert_array_equal(np.isfinite(parc), protected)
    np.testing.assert_array_equal(np.isfinite(gated), protected)
    assert nanmean(parc) == pytest.approx(FROZEN["parc"], rel=RTOL)
    assert nanmean(gated) == pytest.approx(FROZEN["parc_pa_to_pa"], rel=RTOL)
    # Gating only removes unprotected destinations from the numerator
    assert (gated[protected] <= parc[protected]).all()
    assert (gated[protected] < parc[protected]).any()


def test_beri(connectedness):
    out = cn.beri(condition_file=COND, current_file=CURRENT, future_files=FUTURES, n_threads=THREADS, **LEGACY)
    current = cn.beri(condition_file=COND, current_file=CURRENT, n_threads=THREADS, **LEGACY)
    for result in (out, current):
        assert result.dtype == np.float32 and result.shape == SHAPE
        np.testing.assert_array_equal(np.isnan(result), np.isnan(connectedness))
        assert (result[np.isfinite(result)] >= 0).all()
    assert nanmean(out) == pytest.approx(FROZEN["beri"], rel=RTOL)
    assert nanmean(current) == pytest.approx(FROZEN["beri_current"], rel=RTOL)
    assert nanmean(out) < nanmean(current)


def write_resistance(path):
    """Resistance rising from west to east, missing in a few rows of valid condition."""
    with rasterio.open(COND) as src:
        profile = src.profile | {"nodata": np.nan, "dtype": "float32"}
        valid = np.isfinite(src.read(1, masked=True).filled(np.nan))
    cols = np.broadcast_to(np.arange(SHAPE[1], dtype=np.float32), SHAPE)
    resistance = np.where(valid, np.float32(0.2) + np.float32(0.6) * cols / np.float32(SHAPE[1]), np.nan)
    resistance[300:303] = np.nan
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(resistance.astype(np.float32), 1)
    return int((valid[300:303]).sum())


def write_grid(path, crs, transform):
    """The condition values with another CRS (None for none) and transform."""
    with rasterio.open(COND) as src:
        profile = src.profile | {"crs": crs, "transform": transform}
        values = src.read(1)
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(values, 1)
    return str(path)


def moved(path, source, cols=0, rows=0, bands=None, pad=0):
    """`source` moved by (fractional) pixels, with only `bands` and `pad` nodata cells around it."""
    with rasterio.open(source) as src:
        values, profile = src.read(bands), src.profile
    nodata = np.nan if profile["nodata"] is None else profile["nodata"]
    values = np.pad(values, ((0, 0), (pad, pad), (pad, pad)), constant_values=nodata)
    profile |= {"transform": profile["transform"] * Affine.translation(cols - pad, rows - pad),
                "count": values.shape[0], "height": values.shape[1], "width": values.shape[2]}
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(values)
    return str(path)


def test_input_grids(tmp_path):
    # Every input must share the condition grid and cover the analysis window, as in R
    cover = "must cover the analysis window on the same grid as condition_file$"
    with pytest.raises(ValueError, match=f"^pa_file {cover}"):
        cn.connectedness(condition_file=COND, pa_file=moved(tmp_path / "pa.tif", PA, cols=50), **SHORT)
    future = moved(tmp_path / "future.tif", FUTURES[1], rows=50)
    with pytest.raises(ValueError, match=f"^future_files\\[1\\] {cover}"):
        cn.beri(condition_file=COND, current_file=CURRENT, future_files=[FUTURES[0], future], **SHORT)
    with pytest.raises(ValueError, match=f"^resistance_file {cover}"):
        cn.connectedness(condition_file=COND, resistance_file=moved(tmp_path / "half.tif", COND, cols=0.5), **SHORT)
    with rasterio.open(COND) as src:
        transform, crs = src.transform, src.crs
    same = "must have the same CRS, resolution and grid alignment as condition_file$"
    with pytest.raises(ValueError, match=f"^resistance_file {same}"):
        cn.connectedness(condition_file=COND, resistance_file=write_grid(tmp_path / "3577.tif", "EPSG:3577", transform),
                         **SHORT)
    with pytest.raises(ValueError, match=f"^current_file {same}"):
        cn.beri(condition_file=COND, current_file=write_grid(tmp_path / "coarse.tif", crs, transform * Affine.scale(2)),
                **SHORT)
    with pytest.raises(ValueError, match="^pa_file must have exactly one layer, but it has 19; band selects a layer"):
        cn.connectedness(condition_file=COND, pa_file=CURRENT, **SHORT)
    fewer = moved(tmp_path / "bands.tif", FUTURES[0], bands=list(range(1, 19)))
    with pytest.raises(ValueError, match="^Every climate scenario must have the same band count as current_file$"):
        cn.beri(condition_file=COND, current_file=CURRENT, future_files=[fewer], **SHORT)


def test_larger_inputs(tmp_path):
    import geopandas as gpd
    from shapely.geometry import box

    # Larger rasters on the condition grid are read on the condition's window
    with rasterio.open(COND) as src:
        transform, crs = src.transform, src.crs
    x0, y0, r = transform.c, transform.f, transform.a
    polygon = gpd.GeoDataFrame(geometry=[box(x0 + 100.3 * r, y0 - 300.7 * r, x0 + 220.6 * r, y0 - 180.2 * r)], crs=crs)
    pa = moved(tmp_path / "pa.tif", PA, pad=7)
    resistance = str(tmp_path / "resistance.tif")
    write_resistance(resistance)
    larger = moved(tmp_path / "larger.tif", resistance, pad=5)
    grids = [moved(tmp_path / f"{k}.tif", f, pad=3 + k) for k, f in enumerate([CURRENT, *FUTURES[:2]])]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)  # missing resistance cells
        for border in ({}, dict(polygon_mask=polygon), dict(polygon_mask=polygon, closed_border=True)):
            args = SHORT | border
            np.testing.assert_array_equal(
                bits(cn.connectedness(condition_file=COND, pa_file=pa, resistance_file=larger, **args)),
                bits(cn.connectedness(condition_file=COND, pa_file=PA, resistance_file=resistance, **args)))
            np.testing.assert_array_equal(
                bits(cn.beri(condition_file=COND, current_file=grids[0], future_files=grids[1:], **args)),
                bits(cn.beri(condition_file=COND, current_file=CURRENT, future_files=FUTURES[:2], **args)))


def test_single_band_beri(tmp_path):
    # Climate rasters with one band keep their band axis, as in R
    current, future = (moved(tmp_path / f"{k}.tif", f, bands=[1]) for k, f in enumerate([CURRENT, FUTURES[0]]))
    out = cn.beri(condition_file=COND, current_file=current, future_files=[future], **SHORT)
    reference = cn.connectedness(condition_file=COND, **SHORT)
    assert out.dtype == np.float32 and out.shape == SHAPE
    np.testing.assert_array_equal(np.isnan(out), np.isnan(reference))
    assert (out[np.isfinite(out)] >= 0).all()
    assert not np.array_equal(bits(out), bits(cn.beri(condition_file=COND, current_file=CURRENT,
                                                       future_files=FUTURES[:1], **SHORT)))


def write_series(path, source, count=3):
    """`source` as a `count`-band series whose band k holds source ** (k / 2)."""
    with rasterio.open(source) as src:
        values, profile = src.read(1, masked=True), src.profile
    series = np.ma.stack([values ** np.float32(k / 2) for k in range(1, count + 1)])
    nodata = np.nan if profile["nodata"] is None else profile["nodata"]
    with rasterio.open(path, "w", **(profile | {"count": count})) as dst:
        dst.write(series.astype(np.float32).filled(nodata))
    return str(path)


def test_band(tmp_path):
    import geopandas as gpd
    from shapely.geometry import box

    resistance = str(tmp_path / "resistance.tif")
    write_resistance(resistance)
    cond, pa, res = (write_series(tmp_path / f"{n}_series.tif", f)
                     for n, f in (("cond", COND), ("pa", PA), ("res", resistance)))
    with rasterio.open(COND) as src:
        transform, crs = src.transform, src.crs
    x0, y0, r = transform.c, transform.f, transform.a
    polygon = gpd.GeoDataFrame(geometry=[box(x0 + 100.3 * r, y0 - 300.7 * r, x0 + 220.6 * r, y0 - 180.2 * r)], crs=crs)
    climate = dict(current_file=CURRENT, future_files=FUTURES[:1])
    # Band k of a condition series gives a result identical to that of a single-band copy of band k.
    # The band selects condition only: single-band PA and resistance rasters are used as they
    # are with every band, and the climate rasters keep all their bands
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)  # missing resistance cells
        for k in (1, 3):
            one = moved(tmp_path / f"cond{k}.tif", cond, bands=[k])
            borders = ({}, dict(polygon_mask=polygon), dict(polygon_mask=polygon, closed_border=True)) if k == 3 else ({},)
            for border in borders:
                args = SHORT | border
                out_file = str(tmp_path / "out.tif")
                out = cn.connectedness(condition_file=cond, band=k, filename=out_file, **args)
                np.testing.assert_array_equal(bits(out), bits(cn.connectedness(condition_file=one, **args)))
                with rasterio.open(out_file) as written:
                    np.testing.assert_array_equal(bits(written.read(1)), bits(out))
                np.testing.assert_array_equal(
                    bits(cn.connectedness(condition_file=cond, pa_file=PA, resistance_file=resistance, band=k, **args)),
                    bits(cn.connectedness(condition_file=one, pa_file=PA, resistance_file=resistance, **args)))
                np.testing.assert_array_equal(
                    bits(cn.beri(condition_file=cond, resistance_file=resistance, band=k, **climate, **args)),
                    bits(cn.beri(condition_file=one, resistance_file=resistance, **climate, **args)))
    # A single-band condition raster is band 1
    np.testing.assert_array_equal(bits(cn.connectedness(condition_file=COND, band=1, **SHORT)),
                                  bits(cn.connectedness(condition_file=COND, **SHORT)))
    # GDAL's vrt:// strings read one band too, and the output is still a GeoTIFF
    k = 3
    out_file = str(tmp_path / "vrt.tif")
    out = cn.connectedness(condition_file=f"vrt://{cond}?bands={k}", filename=out_file, **SHORT)
    np.testing.assert_array_equal(bits(out), bits(cn.connectedness(condition_file=cond, band=k, **SHORT)))
    with rasterio.open(out_file) as written:
        assert written.driver == "GTiff"
        np.testing.assert_array_equal(bits(written.read(1)), bits(out))
    # Errors: a multi-band condition needs band; multi-band PA and resistance rasters are refused
    # with or without band, which never picks one of their bands
    with pytest.raises(ValueError, match="^condition_file must have exactly one layer; choose one with band$"):
        cn.connectedness(condition_file=cond, **SHORT)
    single = ("must have exactly one layer, but it has 3; band selects a layer of condition_file only, so "
              "write the layer to use to a single-band raster first$")
    for band in (None, 1, 3):
        with pytest.raises(ValueError, match=f"^pa_file {single}"):
            cn.connectedness(condition_file=cond if band else COND, pa_file=pa, band=band, **SHORT)
        with pytest.raises(ValueError, match=f"^resistance_file {single}"):
            cn.connectedness(condition_file=cond if band else COND, resistance_file=res, band=band, **SHORT)
        with pytest.raises(ValueError, match=f"^resistance_file {single}"):
            cn.beri(condition_file=cond if band else COND, resistance_file=res, band=band, **climate, **SHORT)
    for count, args in ((3, dict(condition_file=cond, band=4)), (1, dict(condition_file=COND, band=2))):
        with pytest.raises(ValueError, match=f"^band must be between 1 and {count}, the number of layers in condition_file$"):
            cn.connectedness(**args, **SHORT)
    for band in (0, -1, 1.0, True, "1"):
        with pytest.raises(ValueError, match="^band must be a positive integer$"):
            cn.beri(condition_file=cond, current_file=CURRENT, band=band, **SHORT)
    with pytest.raises(ValueError, match="^band must be between 1 and 3, the number of layers in file_path$"):
        read_raster(cond, levels=[1], band=4)


def test_crs_units(tmp_path):
    # Projected units are converted to metres for the engine, as in R, so one grid in metres,
    # kilometres or US survey feet gives the same result
    aea = "+proj=aea +lat_1=-18 +lat_2=-36 +lat_0=0 +lon_0=132 +ellps=GRS80 +units={} +no_defs"
    out = {}
    for units, metres in (("m", 1.0), ("km", 1000.0), ("us-ft", 1200 / 3937)):
        transform = Affine(1000 / metres, 0, 1e6 / metres, 0, -1000 / metres, -4e6 / metres)
        grid = write_grid(tmp_path / f"{units}.tif", aea.format(units), transform)
        out[units] = cn.connectedness(condition_file=grid, **SHORT)
    np.testing.assert_array_equal(bits(out["km"]), bits(out["m"]))
    np.testing.assert_allclose(out["us-ft"], out["m"], rtol=1e-6)  # feet are inexact in binary


def test_missing_crs(tmp_path):
    with rasterio.open(COND) as src:
        transform = src.transform
    # Cells smaller than one unit are taken as degrees, larger cells as metres
    with pytest.warns(UserWarning, match="^Raster CRS is missing; assuming longitude/latitude degrees$"):
        geo = cn.connectedness(condition_file=write_grid(tmp_path / "geo.tif", None, transform), **SHORT)
    np.testing.assert_array_equal(bits(geo), bits(cn.connectedness(condition_file=COND, **SHORT)))
    metric = Affine(1000, 0, 1e6, 0, -1000, -4e6)
    with pytest.warns(UserWarning, match="^Raster CRS is missing; assuming projected metres$"):
        proj = cn.connectedness(condition_file=write_grid(tmp_path / "proj.tif", None, metric), **SHORT)
    albers = cn.connectedness(condition_file=write_grid(tmp_path / "m.tif", "EPSG:3577", metric), **SHORT)
    np.testing.assert_array_equal(bits(proj), bits(albers))


def test_polygon_crs(tmp_path):
    import geopandas as gpd
    from shapely.geometry import box

    with rasterio.open(COND) as src:
        transform, crs = src.transform, src.crs
    x0, y0, r = transform.c, transform.f, transform.a
    naive = gpd.GeoDataFrame(geometry=[box(x0 + 100.3 * r, y0 - 300.7 * r, x0 + 220.6 * r, y0 - 180.2 * r)])
    # The polygon and the raster must both have a CRS, or both omit one, as in R
    rule = "and the raster must both have a CRS, or both omit one$"
    with pytest.raises(ValueError, match=f"^polygon_mask {rule}"):
        cn.connectedness(condition_file=COND, polygon_mask=naive, **SHORT)
    with pytest.raises(ValueError, match=f"^polygon {rule}"):
        cn.pixel_coverage(naive, COND)
    no_crs = write_grid(tmp_path / "no_crs.tif", None, transform)
    with pytest.warns(UserWarning, match="Raster CRS is missing"), pytest.raises(ValueError, match=rule):
        cn.beri(condition_file=no_crs, current_file=CURRENT, polygon_mask=naive.set_crs(crs), **SHORT)
    # Without either CRS, the polygon is in the raster's coordinates
    with pytest.warns(UserWarning, match="Raster CRS is missing"):
        out = cn.connectedness(condition_file=no_crs, polygon_mask=naive, **SHORT)
    expected = cn.connectedness(condition_file=COND, polygon_mask=naive.set_crs(crs), **SHORT)
    np.testing.assert_array_equal(bits(out), bits(expected))


def test_resistance_surface(tmp_path, connectedness):
    res_file = str(tmp_path / "resistance.tif")
    gaps = write_resistance(res_file)
    with pytest.warns(UserWarning, match=f"^{gaps} cell\\(s\\) have valid condition but missing resistance"):
        out = cn.connectedness(condition_file=COND, resistance_file=res_file, option=1, n_threads=THREADS, **LEGACY)
    np.testing.assert_array_equal(np.isnan(out), np.isnan(connectedness))
    assert not np.array_equal(bits(out), bits(connectedness))
    assert nanmean(out) == pytest.approx(FROZEN["resistance"], rel=RTOL)


def test_seamless_tiles():
    whole = cn.connectedness(condition_file=COND, n_threads=THREADS)
    with rasterio.open(COND) as src:
        transform = src.transform
    tiles = cn.make_tiles(COND, nrows=2, ncols=2, align_to=32)
    assert list(tiles["row_start"]) == [0, 0, 256, 256] and list(tiles["col_start"]) == [0, 288, 0, 288]
    for k in range(len(tiles)):
        tile = tiles.iloc[[k]]
        out = cn.connectedness(condition_file=COND, polygon_mask=tile, n_threads=THREADS)
        expected, _ = _crop_array(whole, transform, tile)
        assert type(out) is np.ndarray and out.dtype == np.float32 and out.shape == expected.shape
        # Open-border tiles see the same overview cells and windows as the whole raster
        inside = np.isfinite(expected)
        np.testing.assert_array_equal(np.isfinite(out), inside)
        np.testing.assert_array_equal(bits(out)[inside], bits(expected)[inside])
        closed = cn.connectedness(condition_file=COND, polygon_mask=tile, closed_border=True, n_threads=THREADS)
        assert np.isfinite(closed).any()


def test_polygon_cells(connectedness):
    import geopandas as gpd
    from rasterio.features import geometry_mask
    from shapely.geometry import Point, box

    with rasterio.open(COND) as src:
        transform, crs = src.transform, src.crs
    x0, y0, r = transform.c, transform.f, transform.a
    shapes = [box(x0 + 100.3 * r, y0 - 300.7 * r, x0 + 220.6 * r, y0 - 180.2 * r),  # off pixel edges
              box(x0 + 40 * r, y0 - 160 * r, x0 + 130 * r, y0 - 70 * r),  # on pixel edges
              Point(x0 + 300.45 * r, y0 - 250.55 * r).buffer(60.3 * r)]
    for shape in shapes:
        polygon = gpd.GeoDataFrame(geometry=[shape], crs=crs)
        out = cn.connectedness(condition_file=COND, polygon_mask=polygon, option=1, n_threads=THREADS, **LEGACY)
        assert type(out) is np.ndarray and out.dtype == np.float32
        # Open borders return every valid cell the polygon touches, as the whole raster scores
        # it; R's connectedness() returns the same cells and values
        touched = ~geometry_mask([shape], SHAPE, transform, all_touched=True)
        assert np.isfinite(out).sum() == (touched & np.isfinite(connectedness)).sum()
        expected, _ = _crop_array(connectedness, transform, polygon)
        np.testing.assert_array_equal(bits(out), bits(expected))
    # The crop reprojects a polygon in another CRS, as the read does
    polygon = gpd.GeoDataFrame(geometry=shapes[:1], crs=crs)
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)  # no deprecated path is used internally
        out = cn.connectedness(condition_file=COND, polygon_mask=polygon, option=1, n_threads=THREADS, **LEGACY)
    projected = cn.connectedness(condition_file=COND, polygon_mask=polygon.to_crs(3577), option=1,
                                 n_threads=THREADS, **LEGACY)
    np.testing.assert_array_equal(bits(projected), bits(out))
    # The margin arguments deprecated in 2.5 are gone, so passing them fails
    with pytest.raises(TypeError, match="margin_px"):
        cn.connectedness(condition_file=COND, polygon_mask=polygon, margin_px=32, **SHORT)
    with pytest.raises(TypeError, match="margin_px"):
        cn.beri(condition_file=COND, current_file=CURRENT, polygon_mask=polygon, margin_px=0, **SHORT)
    with pytest.raises(TypeError, match="valid_margin_px"):
        read_raster(COND, polygon=polygon, levels=[1, 2, 4, 8], expand_px=3, valid_margin_px=0)
    # A sixth positional argument, once valid_margin_px, is refused rather than taken as band
    with pytest.raises(TypeError):
        read_raster(COND, polygon, [1, 2], None, 3, 1)
    # read_raster marks only the cells the polygon touches as valid, with open and closed borders;
    # an open border reads the cells around them as context
    for expand in (0, 3):
        data, mask, transforms, _, _, _ = read_raster(COND, polygon=polygon, levels=[1, 2, 4, 8], expand_px=expand)
        touched = ~geometry_mask(shapes[:1], data.shape, Affine(*transforms[1]), all_touched=True)
        np.testing.assert_array_equal(~mask, touched & np.isfinite(data))
        assert (np.isfinite(data) & ~touched).any() == (expand > 0)


def test_pixel_coverage(tmp_path):
    import geopandas as gpd
    from shapely.geometry import Point, box
    from shapely.ops import unary_union

    shapes = [Point(146.5, -42.0).buffer(0.8).difference(Point(146.4, -42.1).buffer(0.3)),
              box(144.0, -41.0, 145.0, -40.5)]
    polygons = gpd.GeoDataFrame(geometry=shapes, crs="EPSG:4326")
    out_file = str(tmp_path / "coverage.tif")
    coverage = cn.pixel_coverage(polygons, COND, n_threads=THREADS, filename=out_file)
    assert coverage.dtype == np.float32 and coverage.shape == SHAPE
    assert coverage.min() == 0 and coverage.max() == 1
    with rasterio.open(COND) as src:
        pixel_area = abs(src.transform.a * src.transform.e)
    assert coverage.sum(dtype=np.float64) * pixel_area == pytest.approx(unary_union(shapes).area, rel=1e-5)
    for n_threads in (1, None):
        np.testing.assert_array_equal(cn.pixel_coverage(polygons, COND, n_threads=n_threads), coverage)
    with rasterio.open(out_file) as written:
        np.testing.assert_array_equal(written.read(1), coverage)


CROSS = dict(levels=[2, 4, 8], window_size=3, outer_window=5, n_threads=THREADS)


def pieces(land):
    """8-connected pieces of `land`, numbered from 1, and their sizes."""
    from collections import deque

    labels = np.zeros(land.shape, dtype=np.int32)
    sizes = [0]
    for start in zip(*np.nonzero(land)):
        if labels[start]:
            continue
        sizes.append(0)
        labels[start] = len(sizes) - 1
        queue = deque([start])
        while queue:
            i, j = queue.popleft()
            sizes[-1] += 1
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    r, c = i + di, j + dj
                    if 0 <= r < land.shape[0] and 0 <= c < land.shape[1] and land[r, c] and not labels[r, c]:
                        labels[r, c] = len(sizes) - 1
                        queue.append((r, c))
    return labels, np.array(sizes)


# Without a permitted crossing, small pieces of land have identical scores alone and with all the
# other land, in both modes; with the legacy handling some do not
def test_crossing_islands(tmp_path, condition):
    labels, sizes = pieces(np.isfinite(condition))
    picks = [p for p in np.argsort(sizes)[::-1][1:] if 100 <= sizes[p] <= 700][:3]
    assert len(picks) == 3
    with rasterio.open(COND) as src:
        profile = src.profile
    alone = {}
    for p in picks:
        path = tmp_path / f"piece_{p}.tif"
        with rasterio.open(path, "w", **profile) as dst:
            dst.write(np.where(labels == p, condition, profile["nodata"]).astype(np.float32), 1)
        alone[p] = str(path)
    for mode in (None, "landmass", "strict"):
        settings = dict(nodata_crossing=mode) if mode is None else dict(nodata_crossing=mode, crossing_width=0)
        together = cn.connectedness(condition_file=COND, option=1, **settings, **CROSS)
        same = []
        for p in picks:
            out = cn.connectedness(condition_file=alone[p], option=1, **settings, **CROSS)
            inside = labels == p
            same.append(np.array_equal(bits(out)[inside], bits(together)[inside]))
        if mode is None:
            assert not all(same)
        else:
            assert all(same), mode


# Open-border tiles give the whole raster's output in both modes, with a permitted crossing
def test_crossing_tiles():
    with rasterio.open(COND) as src:
        transform = src.transform
    tiles = cn.make_tiles(COND, nrows=2, ncols=2, align_to=32)
    for mode in ("landmass", "strict"):
        settings = dict(nodata_crossing=mode, crossing_width=2.0, crossing_cost=3.0, **CROSS)
        whole = cn.connectedness(condition_file=COND, **settings)
        for k in range(len(tiles)):
            tile = tiles.iloc[[k]]
            out = cn.connectedness(condition_file=COND, polygon_mask=tile, **settings)
            expected, _ = _crop_array(whole, transform, tile)
            inside = np.isfinite(expected)
            np.testing.assert_array_equal(np.isfinite(out), inside)
            np.testing.assert_array_equal(bits(out)[inside], bits(expected)[inside], err_msg=f"{mode} tile {k}")


# PARC and BERI run in both modes; a crossing changes some cells and leaves NaN where it was
def test_crossing_indicators():
    plain = cn.beri(condition_file=COND, current_file=CURRENT, future_files=FUTURES[:1], **LEGACY, **CROSS)
    parc = cn.connectedness(condition_file=COND, pa_file=PA, pa_to_pa=True, **LEGACY, **CROSS)
    for mode in ("landmass", "strict"):
        settings = dict(nodata_crossing=mode, crossing_width=2.0, **CROSS)
        beri = cn.beri(condition_file=COND, current_file=CURRENT, future_files=FUTURES[:1], **settings)
        np.testing.assert_array_equal(np.isfinite(beri), np.isfinite(plain))
        assert not np.array_equal(bits(beri), bits(plain)) and np.nanmax(beri) <= 1
        gated = cn.connectedness(condition_file=COND, pa_file=PA, pa_to_pa=True, **settings)
        np.testing.assert_array_equal(np.isfinite(gated), np.isfinite(parc))
        assert np.nanmin(gated) >= 0 and np.nanmax(gated) <= 1


def test_crossing_settings(capsys):
    for bad, error, message in [
        (dict(nodata_crossing="river"), ValueError, "nodata_crossing must be 'strict', 'landmass' or None"),
        (dict(nodata_crossing="none"), ValueError, "nodata_crossing must be 'strict', 'landmass' or None"),
        (dict(nodata_crossing=1), TypeError, "nodata_crossing must be 'strict', 'landmass' or None"),
        (dict(crossing_width=-1), ValueError, "crossing_width must be a finite number of kilometres >= 0, got -1"),
        (dict(crossing_width=float("inf")), ValueError, "crossing_width must be a finite number"),
        (dict(crossing_width=float("nan")), ValueError, "crossing_width must be a finite number"),
        (dict(crossing_width="2"), ValueError, "crossing_width must be a finite number"),
        (dict(crossing_cost=0.5), ValueError, "crossing_cost must be a finite number >= 1, got 0.5"),
        (dict(crossing_cost=0), ValueError, "crossing_cost must be a finite number >= 1, got 0"),
        (dict(crossing_cost=-4), ValueError, "crossing_cost must be a finite number >= 1, got -4"),
        (dict(crossing_cost=float("inf")), ValueError, "crossing_cost must be a finite number >= 1, got inf"),
        (dict(crossing_cost=float("nan")), ValueError, "crossing_cost must be a finite number >= 1, got nan"),
        (dict(crossing_cost=True), ValueError, "crossing_cost must be a finite number >= 1, got True"),
        # Invalid values fail also where they would have no effect
        (dict(nodata_crossing=None, crossing_cost=0.5), ValueError, "crossing_cost must be"),
        (dict(nodata_crossing="landmass", crossing_width=0, crossing_cost=0.5), ValueError, "crossing_cost must be"),
    ]:
        for function, extra in ((cn.connectedness, {}), (cn.beri, dict(current_file=CURRENT))):
            with pytest.raises(error, match=f"^{message}"):
                function(condition_file=COND, **bad, **extra, **SHORT)
    # Under the legacy handling a width and cost have no effect: a notice when they are changed
    legacy = cn.connectedness(condition_file=COND, **LEGACY, **SHORT)
    assert "ignored" not in capsys.readouterr().out
    for changed in (dict(crossing_width=2.0), dict(crossing_cost=1.0), dict(crossing_width=0, crossing_cost=30)):
        out = cn.connectedness(condition_file=COND, **LEGACY, **changed, **SHORT)
        np.testing.assert_array_equal(bits(out), bits(legacy))
        assert "'crossing_width' and 'crossing_cost' are ignored" in capsys.readouterr().out
    # Integer and numpy values are accepted, and the mode ignores case and spaces
    np.testing.assert_array_equal(
        bits(cn.connectedness(condition_file=COND, nodata_crossing=" Strict ", crossing_width=np.float32(1.0),
                              crossing_cost=np.int64(4), **SHORT)),
        bits(cn.connectedness(condition_file=COND, **SHORT)))


CONNECTEDNESS_ORDER = [
    "condition_file", "band", "scale", "pa_file", "pa_to_pa", "option", "resistance_file", "resistance_scale",
    "lambdas", "max_cost", "levels", "window_size", "outer_window", "radius_km", "lat_correction", "window_mode",
    "polygon_mask", "closed_border", "nodata_crossing", "crossing_width", "crossing_cost", "n_threads", "filename",
    "save_log",
]
BERI_ORDER = [
    "condition_file", "band", "scale", "current_file", "future_files", "resistance_file", "resistance_scale",
    "lambdas", "max_cost", "levels", "window_size", "outer_window", "radius_km", "lat_correction", "window_mode",
    "polygon_mask", "closed_border", "nodata_crossing", "crossing_width", "crossing_cost", "n_threads", "filename",
    "save_log",
]
# Defaults kept from 2.x; the crossing defaults are checked on their own
DEFAULTS = dict(band=None, scale=None, pa_file=None, pa_to_pa=False, option=3, resistance_file=None,
                resistance_scale=None, lambdas=[2, 20, 200], max_cost=2.0, levels=[2, 4, 8, 16, 32], window_size=5,
                outer_window=9, radius_km=None, lat_correction=False, window_mode="circular", polygon_mask=None,
                closed_border=False, future_files=None, n_threads=None, filename="", save_log=None)


# Every argument but condition_file is keyword-only, in the documented order, so a positional
# call of 2.x fails instead of binding to another argument
def test_signatures():
    import inspect

    for function, order in ((cn.connectedness, CONNECTEDNESS_ORDER), (cn.beri, BERI_ORDER)):
        params = inspect.signature(function).parameters
        assert list(params) == order
        assert params["condition_file"].kind is inspect.Parameter.POSITIONAL_OR_KEYWORD
        assert all(params[k].kind is inspect.Parameter.KEYWORD_ONLY for k in order[1:])
        crossing = tuple(params[k].default for k in ("nodata_crossing", "crossing_width", "crossing_cost"))
        assert crossing == ("strict", 1.0, 4.0)
        for name in order[1:]:
            if name in DEFAULTS:
                assert params[name].default == DEFAULTS[name], (function.__name__, name)
        # The docstring documents every argument, in this order
        if function.__doc__:
            documented = [line.split(" : ")[0].strip() for line in function.__doc__.splitlines() if " : " in line]
            assert [name for name in documented if name in order] == order, function.__name__
    assert inspect.signature(cn.beri).parameters["current_file"].default is inspect.Parameter.empty
    with pytest.raises(TypeError, match="positional argument"):
        cn.connectedness(COND, PA)
    with pytest.raises(TypeError, match="positional argument"):
        cn.connectedness(COND, None, False, None, False, None, [2, 20])
    with pytest.raises(TypeError, match="positional argument"):
        cn.beri(COND, CURRENT)
    with pytest.raises(TypeError, match="current_file"):
        cn.beri(condition_file=COND, **SHORT)
    for removed in ("margin_px", "valid_margin_px"):
        with pytest.raises(TypeError, match=removed):
            cn.connectedness(condition_file=COND, **{removed: 0}, **SHORT)
    np.testing.assert_array_equal(bits(cn.connectedness(COND, **SHORT)),
                                  bits(cn.connectedness(condition_file=COND, **SHORT)))
    np.testing.assert_array_equal(bits(cn.beri(COND, current_file=CURRENT, **SHORT)),
                                  bits(cn.beri(condition_file=COND, current_file=CURRENT, **SHORT)))


# As FROZEN, with the default strict crossing at 1 km, whose intact reference path pays the
# crossing cost, gaps measured from shore to shore, and routes beyond the window
FROZEN_STRICT = {
    "connectedness": 0.36559553485873286,
    "beri": 0.40939302785249476,
}


# The default is strict crossing at 1 km and cost 4, wider than the core's 0.5 km
# (rust_conn.DEFAULT_CROSSING), and differs from the legacy handling. The bundled cells, about
# 0.69 x 0.93 km, leave gaps that 1 km crosses and 0.5 km does not
def test_default_crossing(connectedness):
    assert rust_conn.DEFAULT_CROSSING == ("strict", 0.5, 4.0)
    out = cn.connectedness(condition_file=COND, option=1, n_threads=THREADS)
    explicit = cn.connectedness(condition_file=COND, option=1, nodata_crossing="strict", crossing_width=1.0,
                                crossing_cost=4.0, n_threads=THREADS)
    np.testing.assert_array_equal(bits(out), bits(explicit))
    zero = cn.connectedness(condition_file=COND, option=1, crossing_width=0, n_threads=THREADS)
    narrow = cn.connectedness(condition_file=COND, option=1, crossing_width=0.5, n_threads=THREADS)
    np.testing.assert_array_equal(bits(narrow), bits(zero))
    assert not np.array_equal(bits(out), bits(zero))
    np.testing.assert_array_equal(np.isnan(out), np.isnan(connectedness))
    assert not np.array_equal(bits(out), bits(connectedness))
    assert nanmean(out) == pytest.approx(FROZEN_STRICT["connectedness"], rel=RTOL)
    beri = cn.beri(condition_file=COND, current_file=CURRENT, future_files=FUTURES, n_threads=THREADS)
    assert nanmean(beri) == pytest.approx(FROZEN_STRICT["beri"], rel=RTOL)


def write_river(path, river=(20, 21), condition=1.0, climate=None, nodata=np.nan):
    """A 30 x 40 raster of 1 km cells (EPSG:3577): land of `condition`, and NoData in the
    columns `river`, a river as wide as their count. With `climate`, a (bands, 30, 40) array,
    it is written instead, with NoData where the condition is."""
    transform = Affine(1000.0, 0, 1_000_000.0, 0, -1000.0, -4_000_000.0)
    values = np.full((30, 40), np.float32(condition), dtype=np.float32)
    values[:, river[0]:river[1]] = np.nan
    if climate is not None:
        values = climate.astype(np.float32)
    values = values.reshape((-1, 30, 40))
    profile = dict(driver="GTiff", width=40, height=30, count=values.shape[0], dtype="float32", crs="EPSG:3577",
                   transform=transform, nodata=nodata)
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(values)
    return str(path)


RIVER = dict(levels=[2, 4, 8], window_size=3, outer_window=5, option=1, n_threads=THREADS)


# The crossing cost is a movement cost per kilometre relative to intact land, independent of
# max_cost, paid by the adjusted and the intact reference path alike. On intact land (condition 1)
# every land cell costs 1 whatever max_cost is, so results do not depend on max_cost, and adjusted
# paths equal intact ones, so every score is 1 at any crossing cost. Water still shapes movement:
# with habitat in good condition on one bank and poor on the other, a dearer crossing makes the far
# bank count for less, which raises scores on the good bank and lowers them on the poor one
def test_crossing_cost(tmp_path):
    intact = write_river(tmp_path / "intact.tif")
    cross = dict(nodata_crossing="strict", crossing_width=1.5)
    runs = {(m, c): cn.connectedness(condition_file=intact, max_cost=m, crossing_cost=c, **cross, **RIVER)
            for m in (1.0, 2.0, 20.0) for c in (1, 4, 30)}
    for (m, c), out in runs.items():
        np.testing.assert_array_equal(bits(out), bits(runs[1.0, c]), err_msg=f"max_cost {m} cost {c}")
        assert np.nanmin(out) == np.nanmax(out) == 1, (m, c)
    # Good land in columns 0-19, the river in column 20 and poor land in columns 21-39; costs
    # below, above and far above max_cost
    river = write_river(tmp_path / "river.tif", condition=np.where(np.arange(40) < 20, 1.0, 0.2))
    one, four, dear = (cn.connectedness(condition_file=river, crossing_cost=c, **cross, **RIVER) for c in (1, 4, 30))
    for low, high in ((one, four), (four, dear)):
        assert (high[:, :20] > low[:, :20]).all() and (high[:, 21:] < low[:, 21:]).all()
    # Widths just below, at and above the river's 1 km: crossed at 1 km and wider only
    zero = cn.connectedness(condition_file=river, nodata_crossing="strict", crossing_width=0, **RIVER)
    for width, crossed in ((0.99, False), (1.0, True), (1.01, True)):
        out = cn.connectedness(condition_file=river, nodata_crossing="strict", crossing_width=width, **RIVER)
        assert np.array_equal(bits(out), bits(zero)) != crossed, width
    # Not crossed: strict mode at width 0 ignores the cost; the legacy handling differs from it
    for cost in (1, 30):
        np.testing.assert_array_equal(
            bits(cn.connectedness(condition_file=river, nodata_crossing="strict", crossing_width=0, crossing_cost=cost,
                                  **RIVER)), bits(zero))
    assert not np.array_equal(bits(cn.connectedness(condition_file=river, **LEGACY, **RIVER)), bits(zero))


# Crossed NoData adds no climate: under the crossing modes, BERI is identical whatever the climate
# values on the river (NaN or not), with multi-band climate rasters; the legacy handling averages
# them into coarse cells
def test_crossing_climate(tmp_path):
    i, j = np.indices((30, 40))
    cond_values = np.where((j >= 20) & (j < 21), np.nan, 0.3 + 0.6 * ((i * 7 + j * 3) % 10) / 10)
    cond = write_river(tmp_path / "cond.tif", climate=cond_values)
    grids = {}
    for name, river in (("nan", np.nan), ("hot", 5.0)):
        for scenario, shift in (("now", 0.0), ("then", 0.3)):
            bands = np.stack([0.1 * k + 0.02 * i + 0.01 * j + shift for k in range(3)])
            bands[:, :, 20:21] = river
            grids[name, scenario] = write_river(tmp_path / f"{name}_{scenario}.tif", climate=bands)
    settings = dict(levels=[2, 4, 8], window_size=3, outer_window=5, n_threads=THREADS)
    run = lambda name, **kw: cn.beri(condition_file=cond, current_file=grids[name, "now"],
                                     future_files=[grids[name, "then"]], **kw, **settings)
    for mode in ("strict", "landmass"):
        np.testing.assert_array_equal(bits(run("nan", nodata_crossing=mode, crossing_width=1.5)),
                                      bits(run("hot", nodata_crossing=mode, crossing_width=1.5)), err_msg=mode)
    assert not np.array_equal(bits(run("nan", **LEGACY)), bits(run("hot", **LEGACY)))


def write_patches(path, lat, shape=(112, 304)):
    """Patchy land on cells of 1/120 degree around latitude `lat`, crossed by a channel."""
    rng = np.random.default_rng(17)
    values = np.where(rng.random(shape) < 0.2, np.nan, 0.1 + 0.09 * rng.integers(0, 10, shape))
    values[:, 150:152] = np.nan
    transform = Affine(1 / 120, 0, 20.0, 0, -1 / 120, lat + shape[0] / 240)
    profile = dict(driver="GTiff", width=shape[1], height=shape[0], count=1, dtype="float32", crs="EPSG:4326",
                   transform=transform, nodata=np.nan)
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(values.astype(np.float32), 1)
    return str(path)


# Open-border tiles give the whole raster's output with a corrected window or a radius. At 60
# degrees the window reaches twice as many columns as rows, further than the padding of rows
@pytest.mark.parametrize("lat", [60.0, -58.0])
def test_outer_tiles(tmp_path, lat):
    cond = write_patches(tmp_path / "patches.tif", lat)
    tiles = cn.make_tiles(cond, nrows=2, ncols=2, align_to=4)
    with rasterio.open(cond) as src:
        transform = src.transform
    plain = cn.connectedness(cond, option=1, levels=[2, 4], window_size=3, n_threads=THREADS)
    for settings in (dict(), dict(radius_km=31.4), dict(radius_km=31.4, window_mode="square")):
        settings |= dict(option=1, levels=[2, 4], window_size=3, lat_correction=True, n_threads=THREADS)
        whole = cn.connectedness(cond, **settings)
        assert not np.array_equal(bits(whole), bits(plain))
        for k in range(len(tiles)):
            tile = tiles.iloc[[k]]
            out = cn.connectedness(cond, polygon_mask=tile, **settings)
            expected, _ = _crop_array(whole, transform, tile)
            inside = np.isfinite(expected)
            np.testing.assert_array_equal(np.isfinite(out), inside)
            np.testing.assert_array_equal(bits(out)[inside], bits(expected)[inside], err_msg=f"{settings} tile {k}")


# A radius of outer_window coarsest-level cells gives that window's results, in any CRS units, and
# replaces outer_window; BERI and PARC take the same settings
def test_radius_window(tmp_path, capsys):
    aea = "+proj=aea +lat_1=-18 +lat_2=-36 +lat_0=0 +lon_0=132 +ellps=GRS80 +units={} +no_defs"
    for units, metres in (("m", 1.0), ("km", 1000.0)):
        transform = Affine(1000 / metres, 0, 1e6 / metres, 0, -1000 / metres, -4e6 / metres)
        grid = write_grid(tmp_path / f"{units}.tif", aea.format(units), transform)
        window = cn.connectedness(grid, **CROSS)
        radius = cn.connectedness(grid, radius_km=40, **CROSS)
        np.testing.assert_array_equal(bits(radius), bits(window))
        assert "Notice: 'outer_window' is ignored because 'radius_km' is set." in capsys.readouterr().out
        auto = cn.connectedness(grid, levels="auto", radius_km=20, window_size=3, n_threads=THREADS)
        assert not np.array_equal(bits(auto), bits(window))
        assert "levels up to 8 for" in capsys.readouterr().out
    settings = dict(levels=[2, 4], window_size=3, lat_correction=True, n_threads=THREADS)
    for function, extra in ((cn.connectedness, dict(pa_file=PA)), (cn.beri, dict(current_file=CURRENT))):
        near, far = (function(COND, radius_km=r, **extra, **settings) for r in (10, 15))
        np.testing.assert_array_equal(np.isfinite(near), np.isfinite(far))
        assert np.isfinite(near).any() and not np.array_equal(bits(near), bits(far))


# levels="auto" is the shortest hierarchy whose standard window reaches the radius: the engine
# accepts it and refuses one level more, also at radii that end exactly at a level's window
def test_auto_levels():
    ones = np.ones((4, 4), dtype=np.float32)

    def run(levels, cell, window, radius):
        transforms = {l: (1000 * cell * l, 0.0, 0.0, 0.0, -1000 * cell * l, 0.0) for l in levels}
        return rust_conn.connectivity(
            condition=ones, mask=ones == 0, transgrid_list=None, transforms=transforms, levels=levels, lambdas=[2.0],
            is_geo=False, max_cost=2.0, window_size=window, outer_window=1, offsets=(0, 0), n_threads=1,
            radius_km=radius)

    for cell in (0.03, 0.09, 0.45, 1.0, 0.9266):
        for window in (3, 5, 7):
            # Radii typed as decimals, whose windows carry rounding errors, and just beside them
            exact = [round(window * cell * level, 6) for level in (1, 2, 8, 64)]
            for radius in [cell * 0.51, 2.0, 33.3, 150.0, *(r * k for r in exact for k in (0.99999, 1, 1.00001))]:
                levels = _auto_levels(radius, window, cell)
                assert levels == [2**k for k in range(len(levels))]
                reach = window * cell * levels[-1]
                assert reach > radius * (1 - 2e-6) and (len(levels) == 1 or reach / 2 < radius), (cell, window, radius)
                run(levels, cell, window, radius)
                with pytest.raises(RuntimeError, match=f"leaves level {2 * levels[-1]} without cells"):
                    run([*levels, 2 * levels[-1]], cell, window, radius)
    settings = dict(window_size=3, radius_km=40, lat_correction=True, n_threads=THREADS)
    np.testing.assert_array_equal(bits(cn.connectedness(COND, levels="auto", **settings)),
                                  bits(cn.connectedness(COND, levels=[2, 4, 8, 16], **settings)))


def test_radius_settings(tmp_path, capsys):
    correct = dict(lat_correction=True)
    for bad, message in [
        *((dict(radius_km=v), "radius_km must be a finite number of kilometres > 0, got")
          for v in (0, -1.5, float("inf"), float("nan"), "150", True)),
        (dict(radius_km=150), "radius_km needs lat_correction=True on geographic rasters"),
        (dict(radius_km=150, levels="auto"), "radius_km needs lat_correction=True on geographic rasters"),
        (dict(levels="auto"), "levels='auto' needs radius_km"),
        (dict(levels="Automatic", radius_km=150), "levels must be a list of integers or 'auto'"),
        (dict(levels=None, radius_km=150), "levels must be provided"),
        (dict(radius_km=150, window_size=4, **correct), "window_size must be a positive odd number, got 4"),
        (dict(radius_km=60, **correct),
         "radius_km = 60 leaves level 32 without cells, since the window of level 16 already reaches 74.13 km: "
         "use a larger radius, levels up to 16, or levels='auto'$"),
        (dict(radius_km=3, levels=[2, 4], **correct),
         "radius_km = 3 leaves level 4 without cells, since the window of level 2 already reaches 9.266 km: "
         "use a larger radius, levels up to 1, or levels='auto'$"),
    ]:
        for function, extra in ((cn.connectedness, {}), (cn.beri, dict(current_file=CURRENT))):
            with pytest.raises(ValueError, match=f"^{message}"):
                function(COND, **bad, **extra)
    # Correction has no effect on projected rasters: a notice, and the same results
    capsys.readouterr()
    river = write_river(tmp_path / "river.tif")
    plain = cn.connectedness(river, **RIVER)
    assert capsys.readouterr().out == ""
    np.testing.assert_array_equal(bits(cn.connectedness(river, lat_correction=True, **RIVER)), bits(plain))
    assert "Notice: 'lat_correction' is ignored because the raster has projected" in capsys.readouterr().out
    # The levels chosen for a radius are reported, and so is a slow choice of levels
    settings = dict(window_size=3, n_threads=THREADS)
    cn.connectedness(river, levels="auto", radius_km=20, **settings)
    assert capsys.readouterr().out == "Notice: levels='auto' uses levels up to 8 for a radius of 20 km.\n"
    cn.connectedness(river, levels=[1], radius_km=20, **settings)
    assert "adds about 1,257 cells of level 1 per focal cell, which is slow; levels='auto'" in capsys.readouterr().out
    cn.connectedness(river, levels=[2], radius_km=20, **settings)
    assert capsys.readouterr().out == ""


def test_resolution_info(tmp_path, capsys):
    def rows(path=COND, **settings):
        cn.resolution_info(path, **settings)
        text = capsys.readouterr().out
        table = text[text.index("Level "):].splitlines()[1:]
        return text, {int(line.split()[0]): line.split() for line in table}

    text, table = rows(outer_window=9)
    assert "Outer window: 9\n" in text and table[32][-2:] == ["266.9", "km"] and "Band cells" not in text
    # Level 32 from the window of level 16, 80 cells, to the radius; its cells at the highest latitude
    text, table = rows(radius_km=140, lat_correction=True)
    cell = 6371 * np.pi / 180 / 120
    with rasterio.open(COND) as src:
        narrow = cell * np.cos(np.radians(max(abs(src.bounds.top), abs(src.bounds.bottom))))
    cells = np.pi * (140**2 / (cell * narrow) - 80**2) / 32**2
    assert 'Candidate coarsest levels (levels="auto" selects 32)' in text
    assert "Band N-S km" in text and "Band E-W km" in text
    assert table[32][7:] == [f"{80 * cell:.4g}-140", f"{80 * narrow:.4g}-140", f"{cells:.0f}", "auto"]
    assert "Outer window: radius of 140 km, corrected for latitude\n" in text
    assert table[64][7:] == ["-", "-", "-", "too", "coarse", "for", "the", "radius"]
    assert list(rows(levels="auto", radius_km=140, lat_correction=True)[1]) == [1, 2, 4, 8, 16, 32]
    # A corrected window reaches as far east-west as north-south
    text, table = rows(outer_window=9, lat_correction=True)
    assert table[32][7:9] == [f"{80 * cell:.4g}-{288 * cell:.4g}", f"{80 * narrow:.4g}-{288 * cell:.4g}"]
    # but on projected rasters each axis keeps its own reach
    tall = write_grid(tmp_path / "tall.tif", "EPSG:3577", Affine(1000, 0, 1e6, 0, -2000, -4e6))
    row = rows(tall, outer_window=9, lat_correction=True)[1][4]
    assert row[5:11] == ["4", "x", "8", "km", "20-72", "10-36"]
    text, table = rows(tall, levels=[4], radius_km=60)
    assert table[4][9:11] == ["20-60", "10-60"]
    assert 'levels="auto" selects 8' in text and "auto" not in table[4]
    square = write_grid(tmp_path / "square.tif", "EPSG:3577", Affine(90, 0, 1e6, 0, -90, -4e6))
    text, table = rows(square)
    assert "Base resolution: 90 m" in text and "Reach km" in text and "Band cells" not in text
    assert [table[i][5:7] for i in (8, 16, 64)] == [["720", "m"], ["1.44", "km"], ["5.76", "km"]]
    text, table = rows(square, radius_km=14)
    assert "Outer band (km)" in text and "Band N-S" not in text and "Band E-W" not in text
    assert table[32][7:] == ["7.2-14", "55", "auto"]
    assert table[64][7:10] == ["-", "-", "too"]
    for bad, message in ((dict(radius_km=140), "radius_km needs lat_correction=True"), (dict(radius_km=0), "radius_km must"),
                         (dict(levels="auto"), "levels='auto' needs radius_km")):
        with pytest.raises(ValueError, match=message):
            cn.resolution_info(COND, **bad)


def write_cells(path, values, west, north, dx, dy=None, nodata=np.nan):
    """`values` on a longitude/latitude grid of `dx` x `dy` degree cells from its north-west corner."""
    values = np.asarray(values, dtype=np.float32)
    profile = dict(driver="GTiff", width=values.shape[1], height=values.shape[0], count=1, dtype="float32",
                   crs="EPSG:4326", transform=Affine(dx, 0, west, 0, -(dy or dx), north), nodata=nodata)
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(values, 1)
    return str(path)


def cell_box(path, row0, row1, col0, col1):
    """A polygon over rows and columns [row0, row1) x [col0, col1), just inside their edges."""
    import geopandas as gpd
    from shapely.geometry import box

    with rasterio.open(path) as src:
        (x0, y1), (x1, y0) = src.transform * (col0 + 0.1, row0 + 0.1), src.transform * (col1 - 0.1, row1 - 0.1)
        return gpd.GeoDataFrame(geometry=[box(x0, y0, x1, y1)], crs=src.crs)


def same_tile(tile, whole, path, polygon):
    """Whether `tile` is the part of `whole` that `polygon` touches, with NaN elsewhere."""
    with rasterio.open(path) as src:
        expected, _ = _crop_array(whole, src.transform, polygon)
    np.testing.assert_array_equal(np.isfinite(tile), np.isfinite(expected))
    np.testing.assert_array_equal(tile, expected)


# The limit of 85 degrees is one of the focal cells: rows read around a polygon, and rows without
# focal cells, may lie beyond it. Row 40 is centred at 85 degrees
def test_latitude_limit(tmp_path):
    rng = np.random.default_rng(3)
    cond = write_cells(tmp_path / "cond.tif", 0.1 + 0.09 * rng.integers(0, 10, (90, 160)), 20, 85.405, 0.01)
    protected = np.where(np.arange(90)[:, None] >= 40, 0.05, 0) * np.ones((1, 160))
    pa = write_cells(tmp_path / "pa.tif", protected, 20, 85.405, 0.01)
    everywhere = write_cells(tmp_path / "everywhere.tif", np.full((90, 160), 0.05), 20, 85.405, 0.01)
    settings = dict(option=1, levels=[2, 4], window_size=3, lat_correction=True, n_threads=THREADS)
    inside, beyond = cell_box(cond, 40, 60, 50, 90), cell_box(cond, 39, 60, 50, 90)
    for extra in (dict(), dict(radius_km=30)):
        assert np.isfinite(cn.connectedness(cond, polygon_mask=inside, **extra, **settings)).all()
        for polygon in (beyond, None):
            with pytest.raises(RuntimeError, match="lat_correction supports focal cells up to 85 degrees latitude"):
                cn.connectedness(cond, polygon_mask=polygon, **extra, **settings)
        for pa_to_pa in (False, True):
            whole = cn.connectedness(cond, pa_file=pa, pa_to_pa=pa_to_pa, **extra, **settings)
            assert np.isfinite(whole[40:]).all() and np.isnan(whole[:40]).all()
            tile = cn.connectedness(cond, pa_file=pa, pa_to_pa=pa_to_pa, polygon_mask=inside, **extra, **settings)
            same_tile(tile, whole, cond, inside)
        # Protected cells beyond the limit are destinations of the polygon's cells, not focal cells
        gated, parc = (cn.connectedness(cond, pa_file=everywhere, pa_to_pa=k, polygon_mask=inside, **extra, **settings)
                       for k in (True, False))
        assert np.isfinite(gated).all()
        np.testing.assert_array_equal(bits(gated), bits(parc))
        with pytest.raises(RuntimeError, match="lat_correction supports focal cells up to 85 degrees latitude"):
            cn.connectedness(cond, pa_file=everywhere, polygon_mask=beyond, **extra, **settings)


# Strict crossing routes 1.5 times as far out as the window, and a polygon reads that much around it: its
# cells have the whole raster's values also where their only crossing lies beyond the window. The other
# modes read as much as the window needs
def test_routes_beyond_window(tmp_path, monkeypatch):
    assert rust_conn.ROUTING_REACH == 1.5
    assert [rastio._routed_reach((9, 11), mode) for mode in ("strict", "landmass", None)] == [(14, 17), (9, 11), (9, 11)]
    # Two shores of 1 km cells, 10 cells of water apart, joined at columns 200 to 202 alone
    values = np.full((300, 520), 0.5)
    values[:140] = 1.0
    values[140:150] = np.where(np.isin(np.arange(520), (200, 201, 202)), 0.5, np.nan)
    path = tmp_path / "strait.tif"
    with rasterio.open(path, "w", driver="GTiff", width=520, height=300, count=1, dtype="float32", nodata=np.nan,
                       crs="EPSG:3577", transform=Affine(1000, 0, 0, 0, -1000, 0)) as dst:
        dst.write(values.astype(np.float32), 1)
    path, tile = str(path), cell_box(path, 150, 158, 288, 296)  # 86 to 94 cells from the crossing, windows of 72
    read, engine = [], cn.core.connectivity
    monkeypatch.setattr(cn.core, "connectivity", lambda **k: read.append(k["condition"].shape) or engine(**k))
    settings = dict(option=1, levels=[2, 4, 8], n_threads=THREADS)
    whole = cn.connectedness(path, **settings)
    same_tile(cn.connectedness(path, polygon_mask=tile, **settings), whole, path, tile)
    cn.connectedness(path, polygon_mask=tile, nodata_crossing="landmass", **settings)
    (_, strict), (_, landmass) = read[1:]
    assert landmass < strict < 520 and strict - landmass == 2 * 5 * 8
    # The far shore adds to those cells' scores
    severed = write_cut(tmp_path / "severed.tif", path)
    assert (whole[150:158, 288:296] > cn.connectedness(severed, **settings)[150:158, 288:296] + 0.01).all()


def write_cut(path, source, rows=slice(0, 150)):
    """A copy of raster `source` with NoData in `rows`."""
    with rasterio.open(source) as src:
        values, profile = src.read(), src.profile
    values[:, rows] = np.nan
    with rasterio.open(path, "w", **profile) as dst:
        dst.write(values)
    return str(path)


# PARC of a polygon is the whole raster's within it, with destinations in protected areas beyond it
@pytest.mark.parametrize("settings", [SHORT, SHORT | LEGACY, SHORT | dict(lat_correction=True, radius_km=12)])
def test_parc_polygon(settings):
    import geopandas as gpd
    from shapely.geometry import Point

    with rasterio.open(COND) as src:
        centre, crs, radius = src.transform * (300.5, 250.5), src.crs, 60 * src.transform.a
    polygon = gpd.GeoDataFrame(geometry=[Point(centre).buffer(radius)], crs=crs)
    for pa_to_pa in (False, True):
        whole = cn.connectedness(COND, pa_file=PA, pa_to_pa=pa_to_pa, **settings)
        tile = cn.connectedness(COND, pa_file=PA, pa_to_pa=pa_to_pa, polygon_mask=polygon, **settings)
        same_tile(tile, whole, COND, polygon)


# Cells twice as many degrees wide as high, which are as wide as high at 60 degrees and up to twice
# as wide nearer the equator: levels="auto" follows the raster, and given levels the focal cells
def test_rect_cells(tmp_path, capsys):
    rng = np.random.default_rng(5)
    km = 6371 * np.pi / 180
    grid = write_cells(tmp_path / "rect.tif", 0.1 + 0.09 * rng.integers(0, 10, (160, 120)), 10, 66, 0.2, 0.1)
    settings = dict(option=1, window_size=3, lat_correction=True, n_threads=THREADS)
    widest = 0.2 * km * np.cos(np.radians(50))
    radius = 3 * widest * 2 * 0.999  # just within the window of level 2 at 50 degrees
    whole = cn.connectedness(grid, levels="auto", radius_km=radius, **settings)
    assert "uses levels up to 2 for" in capsys.readouterr().out
    np.testing.assert_array_equal(bits(whole), bits(cn.connectedness(grid, levels=[2], radius_km=radius, **settings)))
    north = cell_box(grid, 0, 30, 20, 60)
    same_tile(cn.connectedness(grid, levels="auto", radius_km=radius, polygon_mask=north, **settings), whole, grid, north)
    assert "uses levels up to 2 for" in capsys.readouterr().out
    # Level 4 has cells within the radius of the northern rows, but not of the southern ones
    assert np.isfinite(cn.connectedness(grid, levels=[2, 4], radius_km=radius, polygon_mask=north, **settings)).all()
    for polygon in (None, cell_box(grid, 130, 160, 20, 60)):
        with pytest.raises(ValueError, match="leaves level 4 without cells, since the window of level 2 already"):
            cn.connectedness(grid, levels=[2, 4], radius_km=radius, polygon_mask=polygon, **settings)
    cn.resolution_info(grid, levels=[1, 2, 4], window_size=3, radius_km=radius, lat_correction=True)
    text = capsys.readouterr().out
    assert 'levels="auto" selects 2' in text and "too coarse for the radius" in text


# Automatic levels stop once a window spans the raster, however large the radius, with the output of
# any longer hierarchy, and a radius must reach beyond the focal cell
def test_auto_bounds(tmp_path, capsys):
    river = write_river(tmp_path / "river.tif", condition=np.where(np.arange(40) < 20, 1.0, 0.2))
    settings = dict(option=1, window_size=3, n_threads=THREADS)
    for radius in (500, 1e6, 1e300):
        auto = cn.connectedness(river, levels="auto", radius_km=radius, **settings)
        assert "uses levels up to 32 for" in capsys.readouterr().out
    longer = cn.connectedness(river, levels=[2, 4, 8, 16, 32, 64, 128], radius_km=500, **settings)
    np.testing.assert_array_equal(bits(auto), bits(longer))
    for levels in ("auto", [1]):
        for function in (cn.connectedness, cn.resolution_info):
            with pytest.raises(ValueError, match="radius_km = 0.5 does not reach beyond the focal cell"):
                function(river, levels=levels, radius_km=0.5)
        assert np.isfinite(cn.connectedness(river, levels=levels, radius_km=0.51, **settings)).any()


def test_correction_type(tmp_path):
    river = write_river(tmp_path / "river.tif")
    for value in ("False", "True", 0, 1, None):
        for run in (lambda: cn.connectedness(river, lat_correction=value, **RIVER),
                    lambda: cn.beri(river, current_file=river, lat_correction=value, n_threads=THREADS),
                    lambda: cn.resolution_info(river, lat_correction=value)):
            with pytest.raises(TypeError, match="lat_correction must be True or False, got"):
                run()
    np.testing.assert_array_equal(bits(cn.connectedness(COND, lat_correction=np.True_, **SHORT)),
                                  bits(cn.connectedness(COND, lat_correction=True, **SHORT)))


# Condition and PA must lie in [0, 1]; rounding beyond it is clipped, and larger values are an error
def test_input_ranges(tmp_path):
    column = np.arange(40)

    def grid(name, cell, value, other):  # `value` in one column, `other` elsewhere
        values = np.where(column == cell, value, other) * np.ones((30, 1))
        return write_river(tmp_path / f"{name}.tif", climate=values)

    def same(a, b):
        np.testing.assert_array_equal(bits(a), bits(b))

    run = lambda condition, **settings: cn.connectedness(condition, **settings, **RIVER)
    half, one = grid("half", 0, 0.5, 0.5), grid("one", 7, 1.0, 0.5)
    same(run(grid("over", 7, 1 + 5e-7, 0.5)), run(one))
    percent, below = grid("percent", 0, 50, 50), grid("below", 7, -0.2, 0.5)
    for bad, found in ((percent, "50 to 50"), (below, "-0.2 to 0.5")):
        message = f"values must be in \\[0, 1\\] once divided by .*, but they range from {found}$"
        with pytest.raises(ValueError, match=f"^condition_file {message}"):
            run(bad)
        with pytest.raises(ValueError, match=f"^pa_file {message}"):
            run(one, pa_file=bad)
        with pytest.raises(ValueError, match=f"^condition_file {message}"):
            cn.beri(bad, current_file=one, n_threads=THREADS)
    same(run(percent, scale=100), run(half))
    # Resistance: infinite is the highest, finite values above 1 also but with a warning, and
    # negative ones an error; cells without condition are not judged
    gap = grid("gap", 20, np.nan, 0.5)
    expected = run(gap, resistance_file=grid("top", 9, 1.0, 0.3))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        same(run(gap, resistance_file=grid("infinite", 9, np.inf, 0.3)), expected)
        plain = run(gap, resistance_file=grid("plain", 0, 0.3, 0.3))
        for value in (-0.5, 7.0):
            same(run(gap, resistance_file=grid("water", 20, value, 0.3)), plain)
    with pytest.warns(UserWarning, match=r"^30 cell\(s\) have resistance above 1, which costs as much as 1"):
        same(run(gap, resistance_file=grid("high", 9, 7.0, 0.3)), expected)
    with pytest.raises(ValueError, match="^resistance_file values must not be negative, but they go down to -0.5"):
        run(gap, resistance_file=grid("low", 9, -0.5, 0.3))


def test_resistance_pair(tmp_path):
    # Two intact neighbours, 1 km apart. Only the destination's resistance enters the cost.
    land = np.full((30, 40), np.nan, dtype="f")
    land[1, 1:3] = 1
    condition = write_river(tmp_path / "pair.tif", climate=land)

    def score(value, nodata=np.nan, scale=None):
        surface = np.full_like(land, -2)  # ignored outside habitat
        surface[1, 1:3] = [0, value]
        path = write_river(tmp_path / "resistance.tif", climate=surface, nodata=nodata)
        return cn.connectedness(condition, resistance_file=path, resistance_scale=scale, option=1,
                                lambdas=[1], max_cost=5, levels=[1], n_threads=1, **LEGACY)[1, 1]

    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        assert score(1) == score(np.inf) == pytest.approx(np.exp(-4))
        assert score(50, scale=100) == pytest.approx(np.exp(-2))
        assert score(1 + 5e-7) == score(1)
        assert score(-5e-7) == 1
    with pytest.warns(UserWarning, match=r"^1 cell\(s\) have resistance above 1"):
        assert score(2) == score(1)
    for value in (-0.25, -np.inf):
        with pytest.raises(ValueError, match="resistance_file values must not be negative"):
            score(value)
    for sentinel in (np.nan, -9999, 999, np.inf):
        with pytest.warns(UserWarning, match=r"^1 cell\(s\) have valid condition but missing resistance"):
            assert score(sentinel, nodata=sentinel) == 1


def test_untagged_nan_mask(tmp_path):
    land = np.ones((30, 40), dtype="f")
    land[5, 5] = np.nan
    whole = write_river(tmp_path / "whole.tif", climate=land, nodata=None)
    tagged = write_river(tmp_path / "tagged.tif", climate=land)
    np.testing.assert_array_equal(read_raster(whole)[1], np.isnan(land))
    tiles = cn.make_tiles(whole, 2, 2)
    for run, kwargs in ((cn.connectedness, dict(option=1)), (cn.beri, dict(current_file=tagged))):
        settings = dict(**kwargs, levels="auto", radius_km=3, n_threads=1)
        result = run(whole, **settings)
        np.testing.assert_array_equal(np.isnan(result), np.isnan(land))
        np.testing.assert_array_equal(result, run(tagged, **settings))
        for i in range(len(tiles)):
            tile = tiles.iloc[[i]]
            same_tile(run(whole, polygon_mask=tile, **settings), result, whole, tile)

    # All the rows beyond 85 degrees are missing, even without a NoData tag.
    land[:10] = np.nan
    polar = write_cells(tmp_path / "polar.tif", land, 0, 85.1, 0.01, nodata=None)
    scores = cn.connectedness(polar, option=1, levels="auto", radius_km=5, lat_correction=True, n_threads=1)
    np.testing.assert_array_equal(scores, land)


def test_scale_validation(tmp_path):
    path = write_river(tmp_path / "input.tif", condition=0.5)
    for bad in (np.nan, np.inf, -np.inf, -1, True, "1"):
        with pytest.raises(ValueError, match="scale must be"):
            read_raster(path, scale=bad)
        with pytest.raises(ValueError, match="second value of scale"):
            cn.connectedness(path, pa_file=path, scale=(1, bad))
        for run, kwargs in ((cn.connectedness, {}), (cn.beri, dict(current_file=path))):
            with pytest.raises(ValueError, match="scale must be"):
                run(path, scale=bad, **kwargs)
            with pytest.raises(ValueError, match="resistance_scale must be"):
                run(path, resistance_file=path, resistance_scale=bad, **kwargs)
    expected = cn.connectedness(path, pa_file=path, resistance_file=path, **SHORT)
    for scale in (None, 0, 1, np.float32(1)):
        actual = cn.connectedness(path, pa_file=path, resistance_file=path,
                                  scale=(scale, scale), resistance_scale=scale, **SHORT)
        np.testing.assert_array_equal(actual, expected)


# A run whose reach needs much memory says so before it reads anything
def test_memory_notice(tmp_path, capsys, monkeypatch):
    river = write_river(tmp_path / "river.tif")
    settings = dict(option=1, window_size=3, n_threads=2, levels="auto", radius_km=20)
    quiet = cn.connectedness(river, **settings)
    cn.connectedness(river, **RIVER)
    assert "GB" not in capsys.readouterr().out
    monkeypatch.setattr(rastio, "_MEMORY_GB", 0.0)
    np.testing.assert_array_equal(bits(cn.connectedness(river, **settings)), bits(quiet))
    notice = capsys.readouterr().out
    assert "2 threads" in notice and "Peak use can be higher" in notice
    cn.connectedness(river, **RIVER)
    assert "highly fragmented" in capsys.readouterr().out
    cn.beri(river, current_file=river, nodata_crossing=None, **SHORT)
    notice = capsys.readouterr().out
    assert "excludes climate layers" in notice and "fragmented" not in notice


def test_memory_wide_and_fragmented(tmp_path, capsys):
    # Only metadata is needed. Keep the raster empty and never allocate these graphs.
    path = tmp_path / "large.tif"
    with rasterio.open(path, "w", driver="GTiff", width=4096, height=4096, count=1, dtype="uint8",
                       transform=Affine(1000, 0, 1000000, 0, -1000, -4000000), sparse_ok=True):
        pass
    cells, pieces = rastio._graph_cells((4096, 4096), [1], (301, 301), 5)
    assert cells == pieces == (2 * 301 + 1 + 7) ** 2
    rastio._memory_notice(path, None, [1], (301, 301), (0, 0), 5, 40, "strict")
    notice = capsys.readouterr().out
    assert "253 MB per thread" in notice and "fragmented" not in notice

    levels = [1, 2, 4, 8, 16, 32, 64, 128]
    args = (path, None, levels, (9, 9), (0, 0), 5, 12)
    rastio._memory_notice(*args, "landmass")
    assert "GB" not in capsys.readouterr().out
    rastio._memory_notice(*args, "strict")
    notice = capsys.readouterr().out
    assert "highly fragmented" in notice and "one node per cell" in notice
