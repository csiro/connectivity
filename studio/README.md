# Eco-Connectivity Studio

An early desktop application for three connectivity-based biodiversity indicators on GeoTIFF rasters, following [Valavi et al. (2026)](https://doi.org/10.32942/X2S68V):

- **Connected Habitat**: the share of potential connected habitat that remains around each cell, optionally combined with the cell's own condition.
- **PARC-connectedness**: how well protected areas connect to each other and to surrounding intact habitat.
- **BERI**, the Bioclimatic Ecosystem Resilience Index: the capacity of each cell to retain its biodiversity under climate change.

The numerical engine is the published [`connectivity-core` 0.2.0](https://crates.io/crates/connectivity-core) crate. This repository contains only the desktop interface, raster preparation and GeoTIFF output code.

![Eco-Connectivity Studio desktop interface showing the Connected Habitat analysis settings](assets/eco-connectivity-studio.png)

## Run

Requires Rust 1.90 or newer. From this directory:

```sh
cargo run --release
```

Packaged installers are described under [Installers](#installers).

Choose an indicator, its inputs and an output path, then **Validate inputs** and **Run analysis**. An input can also be filled by dropping a file onto its box; several GeoTIFFs can be dropped onto the future climate list. Analysis runs in a worker thread. The output is a float32 GeoTIFF with NaN NoData. The **Guide** tab briefly explains the method, indicators, inputs and settings.

## Command line

For a headless Connected Habitat run:

```sh
cargo run --release -- --cli habitat.tif result.tif
```

PARC and BERI runs use `--parc <habitat> <protected-areas> <output>`, where the protected areas are a GeoTIFF or a polygon file, and `--beri <habitat> <current-climate> [future-climate ...] <output>`.

Options, before or after the files, set what the window's Analysis and Advanced tabs hold, and the others keep their defaults: `--band`, `--levels`, `--lambdas`, `--max-cost`, `--window`, `--outer-window`, `--window-mode`, `--nodata-crossing`, `--crossing-width`, `--crossing-cost`, `--resistance`, `--habitat-output`, `--pa-to-pa`, the input scales, `--threads` and `--tiles`. `--levels` takes a number of levels, `6` for 1 to 32, or the levels themselves. `--help` lists the options with their defaults:

```sh
cargo run --release -- --parc habitat.tif reserves.gpkg parc.tif --levels 5 --lambdas 2,20 --resistance resistance.tif --pa-to-pa
```

## Inputs

- Rasters must have the same dimensions, transform and recognized EPSG CRS. Geographic coordinates must use degrees; projected coordinates must use metres. Rasters are not reprojected or resampled; only protected-area polygons are reprojected.
- Habitat condition, resistance and protected-area proportions are expected in [0, 1]. Rasters stored on another range, such as percentages or 8-bit values, can be divided into it under **Input scaling** in the **Advanced** tab, or with `--habitat-scale`, `--resistance-scale` and `--pa-scale`. Values are read as stored, then divided by the scale; TIFF scale and offset metadata are not applied automatically.
- **Multi-band habitat rasters**, such as a condition time series, are analysed one band at a time. Choose a band from the **Band** list that appears under the path, or with `--band <n>`, numbered from 1 as in GDAL. Without a band, a multi-band habitat raster stops the run. Protected-area and resistance rasters must have one band, used with whichever habitat band is chosen; unlike the R and Python packages, the app does not read them at the same band.
- **Protected-area polygons** for PARC can be a Shapefile, GeoPackage or GeoJSON (`.shp`, `.gpkg`, `.geojson` or `.json`; any other file is read as a raster). Only the first layer is read. The layer needs a CRS and is reprojected to the habitat raster's CRS when it differs. Overlapping polygons count once, and each cell gets the exact share of its area they cover. Input scaling does not apply. See [docs/POLYGONS.md](docs/POLYGONS.md) for details and timings.

## NoData crossing

NoData cells of the habitat raster, such as sea, lakes and rivers, are never habitat, but paths may cross them in narrow gaps. **NoData crossing** in the **Advanced** tab, or `--nodata-crossing`, `--crossing-width` and `--crossing-cost`, sets how, with the options and defaults of the eco-connectivity Python package 3.0:

- **Strict**, the default, crosses NoData only in gaps up to the widest gap, 1 km by default, anywhere and at any level, including rivers and inlets inside one landmass.
- **Landmass** links separate landmasses only across such gaps; within one landmass, coarse levels still link land across wider water.
- **None (legacy)**, `--nodata-crossing none`, is the handling of Studio 0.2 and the Python package 2.x, under which coarser levels link land across NoData gaps narrower than about twice their cell size, at no cost. Use it to reproduce their results.

Crossed NoData costs the crossing cost, 4 by default, per unit distance relative to intact land, independent of the maximum traversal cost and resistance, and adds no habitat, protected area or climate. The width is a hard limit; 0 crosses no gap. The defaults are pragmatic, not calibrated ecological thresholds: suitable values depend on the species, resolution, timescale and assessment. Results change wherever NoData lies near land.

## Large rasters

A run analyses the whole raster at once by default. For a raster too large for memory, choose **Tiles** in the **Advanced** tab, or add `--tiles <rows>x<cols>` to a headless command:

```sh
cargo run --release -- --tiles 3x3 --beri habitat.tif current.tif future.tif result.tif
```

**Validate inputs** and the command line estimate peak memory from the raster headers, and both warn when the estimate exceeds free RAM; the warning never stops a run. They then suggest the fewest equal tiles, up to 16 × 16, that fit, and the window offers a button to use them. Tiles run one at a time and each finished row is appended to the output, so no tile files are written.

Each tile also reads context around it, which makes small tiles costly: use the fewest tiles that fit. The Advanced tab warns when tiles read more than three times the cells they compute. Tiled results match whole-raster results bit for bit on the test fixtures; on very large rasters a few cells can differ in the last bit of their float32 value. See [docs/LARGE_RASTERS.md](docs/LARGE_RASTERS.md) for how tiles are planned, how memory is estimated, and a table of memory and time by tile layout.

## Run logs

Each finished run writes a run log beside its output, `result.tif` getting `result.toml`: a small TOML text file of the indicator, settings, inputs and output. It can be turned off under **Run log** in the **Advanced** tab; headless runs always write one. Dropping a run log anywhere on the window restores its settings and the inputs whose files still exist. The output path, threads and tiles are kept, and settings the app does not support, such as a polygon mask, are named in the status line.

On the command line, `--log <run.toml> <output.tif>` repeats the run a log records into a new output. Options given with it replace the log's settings, such as `--threads 8` or `--tiles 2x2`; threads and tiles are never taken from the log. Settings the app does not support are named in a warning, and the run goes without them. Give a tiled run's `--tiles` again to repeat it exactly, as tiled values can differ from whole-raster ones in the last bit:

```sh
cargo run --release -- --log results/parc.toml results/parc_again.tif --threads 8
```

The format is shared with the connectivity R and Python packages, so their logs restore here too. The app writes format 2, which records the NoData crossing and which Studio 0.2 cannot read; a format 1 log, from Studio 0.2, the R package 0.1 or the Python package 2.x, restores the legacy handling its run used. It is described in `docs/RUN_LOG.md` of the [connectivity repository](https://github.com/csiro/connectivity).

## Installers

Installers are made with [cargo-packager](https://github.com/crabnebula-dev/cargo-packager), configured under `[package.metadata.packager]` in `Cargo.toml`; `cargo run` is unaffected. Install the tool once, then package from this directory:

```sh
cargo install cargo-packager --locked
cargo packager --release
```

This writes the installers to `target/dist`: an app and a `.dmg` on macOS, a `-setup.exe` on Windows, and a `.deb`, an AppImage and a pacman package on Linux. `--formats` picks among them, such as `--formats deb,appimage`. Each system packages only for itself.

The **Installers** workflow in `.github/workflows` builds all three on GitHub's runners. Start it from the repository's Actions tab and download the installers from the run, or push a tag such as `v0.1.0` to attach them to a draft release. The macOS app is universal, for Apple silicon and Intel Macs.

Neither installer is signed by a registered developer. The macOS app is signed ad hoc and not notarized, so macOS blocks it the first time it is opened; allow it under **System Settings → Privacy & Security → Open Anyway**. Windows SmartScreen warns about the setup program until **More info → Run anyway**. The Windows setup installs for the current user, without administrator rights.

Headless commands use the installed executable: `Eco-Connectivity Studio.app/Contents/MacOS/eco-connectivity-studio` on macOS and `eco-connectivity-studio` on Linux. Icons are rendered from `assets/icon.svg`.

## Current limits

- Without tiles, each raster is loaded whole into memory, so a run can use all the RAM the machine has. A run larger than free RAM will slow down as the system swaps, and the system may stop it.
- The analysis output is a standard compressed GeoTIFF. COG conversion and run cancellation (tiles would allow stopping between them) remain to be developed.
- Release builds on Windows have no console, so headless commands typed at a Windows command prompt print nothing.
- Output paths must not already exist; the application will not replace a file.

## Verification

On the Connectivity repository's Tasmania fixtures, Connected Habitat, PARC and BERI matched the existing Python workflows bit for bit on every finite float32 cell, with identical NaN masks, and tiled runs matched whole-raster runs. Protected-area proportions from polygons matched the Python package's `pixel_coverage` within 4.2 × 10⁻⁷. Versions, dates and details are in [docs/VERIFICATION.md](docs/VERIFICATION.md).

These checks run when `CONNECTIVITY_DATA_DIR` points at the Connectivity checkout's `connectivity/data` directory; the fixtures are not copied into this project:

```sh
CONNECTIVITY_DATA_DIR=../connectivity/connectivity/data cargo test --release
```

## Citation

To cite Eco-Connectivity Studio in publications and reports, please use:

Valavi, R., Mokany, K., Ware, C., Vickers, M., Giljohann, K. M., & Ferrier, S. (2026). **A scalable multi-resolution framework for connectivity-based biodiversity indicators**. *EcoEvoRxiv*. [https://doi.org/10.32942/X2S68V](https://doi.org/10.32942/X2S68V)
