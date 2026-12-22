# Protected-area polygons

The details behind the polygon input summarised in the README.

PARC takes protected areas as a GeoTIFF of the proportion of each cell protected, on the habitat grid, or as polygons, from which the app computes those proportions. Polygon files are recognised by their extension, `.shp`, `.gpkg`, `.geojson` or `.json`; any other file is read as a raster.

## Reading

- The first layer is read. The command line warns when a file has more, and the window gives their number.
- The layer needs a CRS: a Shapefile's `.prj`, a GeoPackage's spatial reference system, or a GeoJSON's `crs` member, without which GeoJSON is WGS 84. Polygons in another CRS than the habitat raster's are reprojected vertex by vertex with terrio's transformations.
- Polygons whose bounding box misses the raster are left out; a GeoPackage skips them through its spatial index without reading them.
- The rest are unioned, so overlapping areas count once, and cut one cell beyond the raster's edges, in a single overlay. Rings are first wound by their signed area, so either winding order is read correctly.

## Proportions

- Each cell's proportion is the exact share of its area the union covers, measured in the raster's coordinates, so in degrees for a geographic raster. It is computed operation for operation as `connectivity_core::pixel_coverage`, which the R and Python packages' `pixel_coverage` calls, for each window a run reads: tiles still bound memory, and tiled runs give results identical to whole-raster runs.
- Input scaling does not apply to polygons. The run log names the polygon file under `protected_areas`, from which it restores, with `protected_areas_scale = 1`.
- Memory estimates count each window's float32 proportions but not the polygons, which are held from the start of a run in proportion to their vertices near the raster.

## Timings

Reading and unioning is usually quick. On macOS 27.0.1 with 12 threads, 1,001 polygons with 37,000 vertices took 16 ms to read, union and cover over Tasmania, and 6,000 partly overlapping synthetic polygons with 3.3 million vertices took under 2 s to read and union over 3528 × 3096 cells, then 0.1 s to cover. Layers that overlap heavily take longer: 2,000 jagged polygons with 3.3 million vertices, unioned into one area with 435,000 holes, took 18 s.

How the proportions were checked against Python is in [VERIFICATION.md](VERIFICATION.md).
