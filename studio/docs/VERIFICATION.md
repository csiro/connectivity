# Verification

How the outputs were checked against the eco-connectivity Python package and its workflows. Versions and dates are those of the checks. The README gives the summary.

## Raster reading

Raster windows use `terrio =0.8.0` with its `ndarray` feature. Climate windows are read directly into contiguous `(rows, columns, bands)` float32 arrays for the core; single-band inputs use `(rows, columns)` arrays. Pixel validity follows GDAL: an explicit TIFF dataset mask overrides NoData, otherwise each band's NoData is applied. Nonfinite values become NaN. Values are read as stored, then divided by the selected input scale; TIFF scale and offset metadata are not applied automatically.

## Against the Python workflows

On the Connectivity repository's Tasmania fixtures, Connected Habitat, PARC, BERI current-only and BERI with three future climates matched the existing Python workflows **bit for bit** on every finite float32 cell, with identical NaN masks. This was checked on macOS with `connectivity-core =0.1.0` and `terrio =0.4.2` on 25 October 2026. `connectivity-core =0.2.0`, which only adds up-front input checks, wrote byte-identical GeoTIFFs to 0.1.0 for Connected Habitat, PARC and BERI with two future climates in 2 × 2 tiles on 11 November 2026. The fixtures are the Python package's example data in `python/connectivity/data`; they are not copied into `studio/`.

## Tiled runs

On the same fixtures, tiled runs matched whole-raster runs bit for bit, with identical NaN masks, for Connected Habitat, PARC, PARC counting only protected destinations, BERI with and without future climates, and a resistance surface, in layouts from 1 × 1 to 4 × 4 and with default and short windows. Tile breaks match the Python package's `_balanced_breaks` given exact valid-cell costs, and read windows match its `read_raster`. On the six-times upsampled rasters, about 20 of 10.9 million cells differed from the whole-raster run in the last bit of their float32 value, at most 9 × 10⁻⁸, away from tile edges, most likely because each tile's coordinates are computed from its own origin, as in the Python package. Checked on 26 October 2026.

## NoData crossing

Checked on 20 November 2026 with `connectivity-core =0.3.0` against the eco-connectivity Python package 3.0.0 built from the Connectivity repository's source (commit `c9cb14a`), whose `connectedness()` and `beri()` default to strict crossing with a width of 1 km and a cost of 4.

- On the Tasmania fixtures, Connected Habitat, PARC, BERI current-only and BERI with three future climates matched Python's means for the legacy handling (`nodata_crossing=None`, the 2.x results), the default strict crossing and landmass crossing (`tests/tasmania_reference.rs`).
- Python 3.0 run logs of PARC with landmass crossing at 2.5 km and a cost of 3, BERI with one future climate at the default crossing, and Connected Habitat with the legacy handling, repeated with `--log`, gave rasters identical to Python's bit for bit, with identical NaN masks.
- Tiled runs matched whole-raster runs bit for bit with strict crossing (the default in every tiled case), landmass crossing, the legacy handling and a 6 km width (`tests/tiled.rs`). The extra context tiles read for the crossing matches Python's `_crossing_pad` (unit tests).

## Protected-area polygons

Protected-area polygons were checked on 12 November 2026 against the eco-connectivity Python package 2.5.0, with 1,001 polygons made from the Tasmania fixture's protected areas in WGS 84 / UTM zone 55S, buffered so that 7.3% of their area overlaps, as a GeoPackage, a Shapefile and a GeoJSON. For each, the app's proportions matched Python's `pixel_coverage` within 4.2 × 10⁻⁷, on the same 67,904 cells. PARC from the GeoPackage matched PARC from Python's proportions within 1.8 × 10⁻⁷, with identical NaN masks, and its 2 × 2 tiled run matched its whole-raster run bit for bit. The unit tests check that every window's proportions equal `pixel_coverage`'s bit for bit, and that PARC from polygons equals PARC from their proportions written as a GeoTIFF; they need no external data.

## Run logs and bands

- On the Tasmania fixtures, a PARC run repeated from its log was byte-identical to the original. A tiled run needs its `--tiles` given again to repeat it exactly, as tiled values can differ from whole-raster ones in the last bit.
- A chosen band of a multi-band habitat raster gave the same values, bit for bit, as that band saved as a raster of its own, whole and in tiles.

## Running the checks

The checks against these fixtures run when `CONNECTIVITY_DATA_DIR` points at the Python package's example data, `python/connectivity/data`, as the Studio workflow does. From `studio/`:

```sh
CONNECTIVITY_DATA_DIR=../python/connectivity/data cargo test --release
```

The tiling test uses the condition raster as its resistance surface, since the example data has no resistance raster of its own.
