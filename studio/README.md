# Eco-Connectivity Studio

An early desktop application for Connected Habitat, PARC-connectedness and BERI. The numerical engine is the published [`connectivity-core` 0.2.0](https://crates.io/crates/connectivity-core) dependency from crates.io. This repository contains only the desktop interface, raster preparation and GeoTIFF output code; it does not contain a copy of the core.

![Eco-Connectivity Studio desktop interface showing the Connected Habitat analysis settings](assets/eco-connectivity-analysis.png)

## Run

Requires Rust 1.90 or newer. From this directory:

```sh
cargo run --release
```

The window accepts local GeoTIFF rasters, and protected-area polygons for PARC. Choose an indicator, its inputs, an output path, then **Validate inputs** and **Run analysis**. An input can also be filled by dropping a GeoTIFF from the file manager onto its box, or a polygon file onto the protected-areas box; several can be dropped onto the future climate list, and other files dropped elsewhere are ignored, except run logs. Analysis runs in a worker thread. The output is a float32 GeoTIFF with NaN NoData. The **Guide** tab briefly explains the method, indicators, inputs and settings, following [Valavi et al. (2026)](https://doi.org/10.32942/X2S68V).

Habitat condition, resistance and protected-area proportions are expected in [0, 1]. Rasters stored on another range, such as percentages or 8-bit values, can be divided into it under **Input scaling** in the **Advanced** tab, or with `--habitat-scale`, `--resistance-scale` and `--pa-scale` on the command line.

The Spatial windows row shows the approximate radius reach in kilometres after a habitat raster is selected. It uses the outer window and largest resolution level; geographic rasters show an east–west to north–south range at the raster centre.

For a headless Connected Habitat run:

```sh
cargo run --release -- --cli habitat.tif result.tif
```

Headless PARC and BERI runs are also available through `--parc <habitat> <protected-areas> <output>`, where the protected areas are a GeoTIFF or a polygon file, and `--beri <habitat> <current-climate> [future-climate ...] <output>`.

Options, before or after the files, set what the window's Analysis and Advanced tabs hold, and the others keep their defaults: `--band`, `--levels`, `--lambdas`, `--max-cost`, `--window`, `--outer-window`, `--window-mode`, `--resistance`, `--habitat-output`, `--pa-to-pa`, the input scales, `--threads` and `--tiles`. `--levels` takes a number of levels, `6` for 1 to 32, or the levels themselves. `--help` lists the options with their defaults:

```sh
cargo run --release -- --parc habitat.tif reserves.gpkg parc.tif --levels 5 --lambdas 2,20 --resistance resistance.tif --pa-to-pa
```

## Run logs

Each finished run writes a run log beside its output, `result.tif` getting `result.toml`: a small TOML text file of the indicator, settings, inputs and output. It can be turned off under **Run log** in the **Advanced** tab; headless runs always write one. Dropping a run log anywhere on the window restores its settings and the inputs whose files still exist. The output path, threads and tiles are kept, and settings the app does not support, such as a polygon mask, are named in the status line.

On the command line, `--log <run.toml> <output.tif>` repeats the run a log records, with its settings and inputs, into a new output. Options given with it replace the log's settings, such as `--threads 8` or `--tiles 2x2`; threads and tiles are never taken from the log, as the window does not restore them either. Settings the app does not support are named in a warning, and the run goes without them. On the Tasmania fixtures, a PARC run repeated from its log was byte-identical to the original; give a tiled run's `--tiles` again to repeat it exactly, as tiled values can differ from whole-raster ones in the last bit:

```sh
cargo run --release -- --log results/parc.toml results/parc_again.tif --threads 8
```

The format is shared with the connectivity R and Python packages, so their logs restore here too. It is described in `docs/RUN_LOG.md` of the [connectivity repository](https://github.com/csiro/connectivity).

## Multi-band habitat rasters

A habitat condition raster with several bands, such as a condition time series, is analysed one band at a time, as with the R and Python packages' `band` argument. When one is chosen, a **Band** list appears under its path, naming each band by its number and description, and `--band <n>` chooses one on the command line; bands are numbered from 1, as in GDAL. Without a band, a multi-band habitat raster stops the run. Protected-area and resistance rasters must have one band, which is used with whichever habitat band is chosen; unlike the R and Python packages, the app does not read them at the same band. The run log records `band`, which restores in the window and with `--log`. A chosen band gave the same values, bit for bit, as that band saved as a raster of its own, whole and in tiles.

## Protected-area polygons

PARC takes protected areas as a GeoTIFF of the proportion of each cell protected, on the habitat grid, or as polygons, from which the app computes those proportions. Polygon files are recognised by their extension, `.shp`, `.gpkg`, `.geojson` or `.json`; any other file is read as a raster.

- The first layer is read. The command line warns when a file has more, and the window gives their number.
- The layer needs a CRS: a Shapefile's `.prj`, a GeoPackage's spatial reference system, or a GeoJSON's `crs` member, without which GeoJSON is WGS 84. Polygons in another CRS than the habitat raster's are reprojected vertex by vertex with terrio's transformations.
- Polygons whose bounding box misses the raster are left out; a GeoPackage skips them through its spatial index without reading them.
- The rest are unioned, so overlapping areas count once, and cut one cell beyond the raster's edges, in a single overlay. Rings are first wound by their signed area, so either winding order is read correctly.
- Each cell's proportion is the exact share of its area the union covers, measured in the raster's coordinates, so in degrees for a geographic raster. It is computed operation for operation as `connectivity_core::pixel_coverage`, which the R and Python packages' `pixel_coverage` calls, for each window a run reads: tiles still bound memory, and tiled runs match whole-raster runs bit for bit.
- Input scaling does not apply to polygons. The run log names the polygon file under `protected_areas`, from which it restores, with `protected_areas_scale = 1`.
- Memory estimates count each window's float32 proportions but not the polygons, which are held from the start of a run in proportion to their vertices near the raster.

Reading and unioning is usually quick. On macOS 27.0.1 with 12 threads, 1,001 polygons with 37,000 vertices took 16 ms to read, union and cover over Tasmania, and 6,000 partly overlapping synthetic polygons with 3.3 million vertices took under 2 s to read and union over 3528 × 3096 cells, then 0.1 s to cover. Layers that overlap heavily take longer: 2,000 jagged polygons with 3.3 million vertices, unioned into one area with 435,000 holes, took 18 s.

## Installers

Installers are made with [cargo-packager](https://github.com/crabnebula-dev/cargo-packager), configured under `[package.metadata.packager]` in `Cargo.toml`; `cargo run` is unaffected. Install the tool once, then package from this directory:

```sh
cargo install cargo-packager --locked
cargo packager --release
```

This builds the release binary and writes the installers to `target/dist`: an app and a `.dmg` on macOS, a `-setup.exe` on Windows, and a `.deb`, an AppImage and a pacman package on Linux. `--formats` picks among them, such as `--formats deb,appimage`. Each system packages only for itself.

The **Installers** workflow in `.github/workflows` builds all three on GitHub's runners. Start it from the repository's Actions tab and download the installers from the run, or push a tag such as `v0.1.0` to attach them to a draft release. Its macOS app is universal, for Apple silicon and Intel Macs, and its Linux packages are built on Ubuntu 22.04 so they also run on older distributions.

Neither installer is signed by a registered developer. The macOS app is signed ad hoc and not notarized, so macOS blocks it the first time it is opened; allow it under **System Settings → Privacy & Security → Open Anyway**. Windows SmartScreen warns about the setup program until **More info → Run anyway**. The Windows setup installs for the current user, without administrator rights.

Headless commands use the installed executable: `Eco-Connectivity Studio.app/Contents/MacOS/eco-connectivity-studio` on macOS and `eco-connectivity-studio` on Linux. `assets/icon.png`, the header's `assets/logo.png` and the icons in `packaging/icons` are rendered from `assets/icon.svg`; the Windows build embeds `icon.ico` in the executable.

## Large rasters

A run analyses the whole raster at once by default. For a raster too large for memory, choose **Tiles** in the **Advanced** tab, or add `--tiles <rows>x<cols>` to a headless command:

```sh
cargo run --release -- --tiles 3x3 --beri habitat.tif current.tif future.tif result.tif
```

Tiles follow the eco-connectivity Python package's balanced tiles, `make_tiles(balanced=True)` aligned to the largest level with `io_weight` 0.1. One pass over the habitat raster costs each block of the coarsest level by its valid cells; tile rows split those costs evenly, then each tile row is split into tiles by its own costs, so tiles over mostly empty areas are larger. The app counts valid cells exactly where Python averages a GDAL mask, so tile edges can sit a block or two from Python's; results do not depend on them.

Each tile reads the context Python's `read_raster` reads, (outer window + 4) × largest level cells beyond each inner edge, and computes only its own cells. The exception is **Count only protected destinations**, where the core also reads the mask as protected-area membership, so protected cells in the context are computed too, as in Python. Tiles run one at a time on all threads. Each finished row of tiles is appended to the output, so no tile files are written and one row of results waits in memory. The window shows a bar of finished tiles at the bottom; the command line prints a line per tile.

**Validate inputs** and the command line estimate peak memory from the raster headers. When the estimate exceeds free RAM, they suggest the fewest equal tiles, up to 16 × 16, whose estimate fits in 75% of it; the window offers a button to use them. Header estimates for tiles assume equal tiles, so a tiled run estimates again once its balanced tiles are planned and warns if the largest may not fit.

Context makes small tiles costly: with the default 6 levels and outer window 9, a tile reads 416 cells beyond each inner edge. Use the fewest tiles that fit; the Advanced tab warns when tiles read more than three times the cells they compute.

On macOS the system allocator keeps freed large allocations for reuse and counts them against the process, so a tiled run would hold earlier tiles' arrays besides the current one's. The allocator reads `MallocLargeCache` only at start-up, so on macOS the application restarts itself once with `MallocLargeCache=0` unless that variable is already set.

On Tasmania rasters upsampled six times (3528 × 3096 cells), BERI with the current climate and one future scenario (19 bands each), default settings, 12 threads, macOS 27.0.1:

| Run | Peak memory | Estimate | Time |
| --- | ---: | ---: | ---: |
| Whole raster | 3.8 GB | 4.2 GB | 30 s |
| 2 × 2 tiles | 1.9 GB | 2.2 GB | 32 s |
| 3 × 3 tiles | 1.4 GB | 1.7 GB | 33 s |
| 4 × 4 tiles | 1.2 GB | 1.4 GB | 36 s |

Peaks are the process's peak memory footprint; tile estimates are those of the planned balanced tiles. Before the restart, the 4 × 4 run peaked at 3.4 GB.

## Current limits

- Inputs must have the same dimensions, transform and recognized EPSG CRS. Geographic coordinates must use degrees; projected coordinates must use metres. There is no automatic reprojection or resampling of rasters; only protected-area polygons are reprojected.
- Without tiles, each raster is loaded whole into memory. There is no fixed size cap: a run can use all the RAM the machine has. Memory grows with cell count and, for BERI, with bands × scenarios at 4 bytes per climate value. A run larger than free RAM will slow down as the system swaps, and the system may stop it. **Validate inputs** shows the estimated peak memory from the raster headers, and both the window and the command line warn when that estimate exceeds free RAM; the warning never stops a run. On the upsampled Tasmania runs above, estimates were 10–20% above the measured peaks. Tiles bound memory by the largest tile and its context, plus one row of results; a tile layout cannot go below that context. Estimates include the decoded input chunks terrio caches during a run: up to 64 MiB, unless `TERRIO_CACHEMAX` or `GDAL_CACHEMAX` sets another size.
- The analysis output is a standard compressed GeoTIFF. COG conversion and run cancellation (tiles would allow stopping between them) remain to be developed.
- Release builds on Windows have no console, so headless commands typed at a Windows command prompt print nothing.
- Output paths must not already exist; the application will not replace a file.

## Verification

Raster windows use `terrio =0.8.0` with its `ndarray` feature. Climate windows are read directly into contiguous `(rows, columns, bands)` float32 arrays for the core; single-band inputs use `(rows, columns)` arrays. Pixel validity follows GDAL: an explicit TIFF dataset mask overrides NoData, otherwise each band's NoData is applied. Nonfinite values become NaN. Values are read as stored, then divided by the selected input scale; TIFF scale and offset metadata are not applied automatically.

On the Connectivity repository's Tasmania fixtures, Connected Habitat, PARC, BERI current-only and BERI with three future climates matched the existing Python workflows **bit for bit** on every finite float32 cell, with identical NaN masks. This was checked on macOS with `connectivity-core =0.1.0` and `terrio =0.4.2` on 25 October 2026. `connectivity-core =0.2.0`, which only adds up-front input checks, wrote byte-identical GeoTIFFs to 0.1.0 for Connected Habitat, PARC and BERI with two future climates in 2 × 2 tiles on 11 November 2026. The external fixtures stay in the Connectivity checkout and are not copied into this project.

On the same fixtures, tiled runs matched whole-raster runs bit for bit, with identical NaN masks, for Connected Habitat, PARC, PARC counting only protected destinations, BERI with and without future climates, and a resistance surface, in layouts from 1 × 1 to 4 × 4 and with default and short windows. Tile breaks match the Python package's `_balanced_breaks` given exact valid-cell costs, and read windows match its `read_raster`. On the six-times upsampled rasters, about 20 of 10.9 million cells differed from the whole-raster run in the last bit of their float32 value, at most 9 × 10⁻⁸, away from tile edges, most likely because each tile's coordinates are computed from its own origin, as in the Python package. Checked on 26 October 2026.

Protected-area polygons were checked on 12 November 2026 against the eco-connectivity Python package 2.5.0, with 1,001 polygons made from the Tasmania fixture's protected areas in WGS 84 / UTM zone 55S, buffered so that 7.3% of their area overlaps, as a GeoPackage, a Shapefile and a GeoJSON. For each, the app's proportions matched Python's `pixel_coverage` within 4.2 × 10⁻⁷, on the same 67,904 cells. PARC from the GeoPackage matched PARC from Python's proportions within 1.8 × 10⁻⁷, with identical NaN masks, and its 2 × 2 tiled run matched its whole-raster run bit for bit. The unit tests check that every window's proportions equal `pixel_coverage`'s bit for bit, and that PARC from polygons equals PARC from their proportions written as a GeoTIFF; they need no external data.

The checks against these fixtures run when `CONNECTIVITY_DATA_DIR` points at the Connectivity checkout's `connectivity/data` directory:

```sh
CONNECTIVITY_DATA_DIR=../connectivity/connectivity/data cargo test --release
```

## Citation

To cite Eco-Connectivity Studio in publications and reports, please use:

Valavi, R., Mokany, K., Ware, C., Vickers, M., Giljohann, K. M., & Ferrier, S. (2026). **A scalable multi-resolution framework for connectivity-based biodiversity indicators**. *EcoEvoRxiv*. [https://doi.org/10.32942/X2S68V](https://doi.org/10.32942/X2S68V)
