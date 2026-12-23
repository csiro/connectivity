# Python workflow reference values

`python-workflows.csv` contains frozen float32 cell values from the Python
`connectivity` workflows (3.0.1-dev0, Rust core 0.3.1-dev0), using one worker,
`levels = [2, 4]`, `window_size = 3`, `outer_window = 5`, `lambdas = [2, 20]`
and `max_cost = 20`.
The `row` and `col` columns use R's one-based indexing. Missing and
polygon-masked cells are `NA`.

Input rasters and polygons are reconstructed by `helper-raster-fixture.R`:
13 x 14 cells for whole-raster cases and 93 x 101 for polygon cases, with
1000 m cells, EPSG:3857 and affine `(1000, 0, 500000, 0, -1000, 6000000)`.
The polygon cases exercise non-zero global offsets, an irregular boundary and
a hole. Coverage cases include overlapping features and a polygon with a hole.
Geographic cases use EPSG:4326, affine `(1/120, 0, 144, 0, -1/120, -40)` and
the same pixel-relative polygon. They check latitude-dependent distances/areas
for connectedness and BERI. BERI is also checked with resistance and a closed
polygon border. `resistance_inf` adds infinite resistance at some valid
condition cells, and `offpixel_closed` uses a polygon whose bounds fall inside
pixels. Python crops open-border results for such a polygon to fewer edge rows
and columns than the polygon touches, so only its closed-border result is a
reference.

`radius`, `geographic_radius`, `geographic_corrected` and
`geographic_beri_radius` use a radius of 8.3 km on the projected grid and 7.7 km
with `lat_correction` on the geographic one, and a corrected window with
`levels = 2` and `outer_window = 3`. The other settings are as above, with the
legacy NoData handling (`nodata_crossing = None`).

These are end-to-end workflow references, covering raster preparation and
habitat post-processing as well as the shared Rust engine. Tests compare all
cells and missing-value locations with absolute tolerance 1e-6. Python is not
needed to run the R tests.

The values were regenerated in December 2026 for the core's double-precision
paths and sums, which changed them by at most 2e-4 (coverage is unchanged). Every
case agrees with a separate double-precision calculation on the same graphs to
5e-8; the earlier values, from Python 2.4.0 and core 0.1.0, included the rounding
of path lengths to 10 m.
