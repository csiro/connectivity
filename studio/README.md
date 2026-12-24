# Eco-Connectivity Studio: multi-resolution landscape connectivity on the desktop

[![Studio](https://github.com/csiro/connectivity/actions/workflows/studio.yml/badge.svg?branch=main)](https://github.com/csiro/connectivity/actions/workflows/studio.yml)
[![Studio release](https://img.shields.io/badge/dynamic/toml?url=https%3A%2F%2Fraw.githubusercontent.com%2Fcsiro%2Fconnectivity%2Fmain%2Fstudio%2FCargo.toml&query=%24.package.version&prefix=v&label=Studio&color=blue)](https://github.com/csiro/connectivity/releases/tag/studio-v0.2.0)
[![DOI](https://img.shields.io/badge/DOI-10.32942%2FX2S68V-blue)](https://doi.org/10.32942/X2S68V)

> [!WARNING]
> **Numerical correction: NoData crossing cost**
>
> Version 0.2.0 applied the NoData crossing cost inconsistently: to paths through the condition-adjusted landscape, but not to those through the intact reference landscape. As a result, Connected Habitat, PARC-connectedness and BERI may be underestimated wherever the search window reaches NoData gaps narrow enough to cross, such as small lakes, rivers and inlets. The default settings are affected.
>
> | Package | Affected | Corrected in |
> |---|---|---|
> | Python, `eco-connectivity` | 3.0.0 | 3.1.0 |
> | R, `connectivity` | 0.2.0 | 0.3.0 |
> | Rust engine, `connectivity-core` | 0.3.0 | 0.4.0 |
> | Eco-Connectivity Studio | 0.2.0 | 0.3.0 |
>
> **Not affected:** earlier versions, runs with **NoData crossing** set to **None (legacy)**, a widest gap of 0 or a crossing cost of 1, and rasters without NoData gaps up to the widest gap.
>
> **Recommended:** reassess potentially affected results with a corrected version. Existing [run logs](#run-logs) show the crossing settings and the engine version (`engine = "connectivity-core 0.3.0"` is affected).
>
> See [NEWS.md](NEWS.md) for details. This correction is separate from the new search radius and latitude correction of the Python and R packages, which Studio does not support.

Eco-Connectivity Studio is a desktop application for Windows, macOS and Linux that implements an efficient multi-resolution least-cost algorithm for calculating connectivity-based biodiversity indicators, including **Connected Habitat** (connectivity-adjusted condition), the **Protected Area Connectedness Index (PARC-connectedness)**, and the **Bioclimatic Ecosystem Resilience Index (BERI)**. It combines habitat condition, least-cost paths and dispersal kernels to estimate how much surrounding habitat is accessible across dispersal scales. The algorithm retains fine spatial resolution near each focal cell and progressively coarsens with distance, enabling analysis of large landscapes. PARC-connectedness incorporates protected-area coverage, while BERI uses current and future climate-related compositional similarity to assess ecosystem resilience under climate change.

The app reads and writes GeoTIFF rasters, also takes protected areas as polygons, splits rasters too large for memory into tiles, and records each run in a log that can repeat it. Every run can also be scripted from the command line. It needs no Python, R or GDAL installation, and uses the [`connectivity-core`](../crates/connectivity-core/) Rust engine shared with the R and Python packages. See [Valavi et al. (2026)](https://doi.org/10.32942/X2S68V) for the full method.

## Download

<!-- Each button downloads that release's installer. With each studio-v* release, update the version in these three links, the release badge links here and in ../README.md, and the Studio row of ../README.md -->
<p align="center">
  <a href="https://github.com/csiro/connectivity/releases/download/studio-v0.2.0/eco-connectivity-studio_0.2.0_x64-setup.exe"><img alt="Download for Windows" src="assets/download-windows.svg" height="48"></a>&nbsp;&nbsp;&ensp;
  <a href="https://github.com/csiro/connectivity/releases/download/studio-v0.2.0/Eco-Connectivity.Studio_0.2.0_universal.dmg"><img alt="Download for macOS" src="assets/download-macos.svg" height="48"></a>&nbsp;&nbsp;&ensp;
  <a href="https://github.com/csiro/connectivity/releases/download/studio-v0.2.0/eco-connectivity-studio_0.2.0_x86_64.AppImage"><img alt="Download for Linux" src="assets/download-linux.svg" height="48"></a>
</p>

Each release has a Windows setup program, a macOS disk image for Apple silicon and Intel Macs, and a Debian package and an AppImage for Linux. Studio releases are tagged `studio-vX.Y.Z`, separately from the Python, R and Rust packages. The installers are not signed by a registered developer; see [Installers](#installers) for how to open them the first time. Changes are listed in [NEWS.md](NEWS.md).

## Using the app

Choose an indicator, its inputs and an output path, then **Validate inputs** and **Run analysis**. An input can also be filled by dropping a file onto its box; several GeoTIFFs can be dropped onto the future climate list. Analysis runs in a worker thread. The output is a float32 GeoTIFF with NaN NoData. The **Guide** tab briefly explains the method, indicators, inputs and settings.

<p align="center">
  <img src="assets/eco-connectivity-studio.png" alt="Eco-Connectivity Studio desktop interface showing the Connected Habitat analysis settings" width="80%">
</p>

## Run from source

Requires Rust 1.90 or newer. From this directory:

```sh
cargo run --release
```

Packaged installers are described under [Installers](#installers).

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
- Resistance 0 costs as much as intact land. Both 1 and positive infinity allow passage at the maximum traversal cost. Finite values above 1 are capped with a warning. Negative values, including negative infinity, stop the run. NaN and declared NoData (even an infinite sentinel) use habitat condition with a warning.
- **Multi-band habitat rasters**, such as a condition time series, are analysed one band at a time. Choose a band from the **Band** list that appears under the path, or with `--band <n>`, numbered from 1 as in GDAL. Without a band, a multi-band habitat raster stops the run. Protected-area and resistance rasters must have one band, used with whichever habitat band is chosen, as in the Python package 3.0 and the R package 0.2.0.
- **Protected-area polygons** for PARC can be a Shapefile, GeoPackage or GeoJSON (`.shp`, `.gpkg`, `.geojson` or `.json`; any other file is read as a raster). Only the first layer is read. The layer needs a CRS and is reprojected to the habitat raster's CRS when it differs. Overlapping polygons count once, and each cell gets the exact share of its area they cover. Input scaling does not apply. See [docs/POLYGONS.md](docs/POLYGONS.md) for details and timings.

## NoData crossing

NoData cells of the habitat raster, such as sea, lakes and rivers, are never habitat, but paths may cross them in narrow gaps. **NoData crossing** in the **Advanced** tab, or `--nodata-crossing`, `--crossing-width` and `--crossing-cost`, sets how, with the options and defaults of the eco-connectivity Python package 3.0:

- **Strict**, the default, crosses NoData only in gaps up to the widest gap, 1 km by default, anywhere and at any level, including rivers and inlets inside one landmass.
- **Landmass** links separate landmasses only across such gaps; within one landmass, coarse levels still link land across wider water.
- **None (legacy)**, `--nodata-crossing none`, is the handling of Eco-Connectivity 0.1 and the Python package 2.x, under which coarser levels link land across NoData gaps narrower than about twice their cell size, at no cost. Results still differ slightly from theirs, whose path lengths were rounded.

Crossed NoData costs the crossing cost, 4 by default, per unit distance relative to intact land, independent of the maximum traversal cost and resistance, and adds no habitat, protected area or climate. The intact landscape a score is measured against pays the same cost, so water never lowers the score of intact land by itself. The width is a hard limit; 0 crosses no gap. A gap is the straight distance between two shores, and land on both sides of a gap within the limit is linked, also through islands in between. The defaults are pragmatic, not calibrated ecological thresholds: suitable values depend on the species, resolution, timescale and assessment. Results change wherever NoData lies near land.

## Large rasters

A run analyses the whole raster at once by default. For a raster too large for memory, choose **Tiles** in the **Advanced** tab, or add `--tiles <rows>x<cols>` to a headless command:

```sh
cargo run --release -- --tiles 3x3 --beri habitat.tif current.tif future.tif result.tif
```

**Validate inputs** and the command line estimate peak memory from the raster headers, and both warn when the estimate exceeds free RAM; the warning never stops a run. They then suggest the fewest equal tiles, up to 16 × 16, that fit, and the window offers a button to use them. Tiles run one at a time and each finished row is appended to the output, so no tile files are written.

Each tile also reads context around it, which makes small tiles costly: use the fewest tiles that fit. The Advanced tab warns when tiles read more than three times the cells they compute. Tiled results are identical to whole-raster results on the test fixtures; on very large rasters a few cells can differ in the last bit of their float32 value. See [docs/LARGE_RASTERS.md](docs/LARGE_RASTERS.md) for how tiles are planned, how memory is estimated, and a table of memory and time by tile layout.

## Run logs

Each finished run writes a run log beside its output, `result.tif` getting `result.toml`: a small TOML text file of the indicator, settings, inputs and output. It can be turned off under **Run log** in the **Advanced** tab; headless runs always write one. Dropping a run log anywhere on the window restores its settings and the inputs whose files still exist. The output path, threads and tiles are kept, and settings the app does not support, such as a polygon mask, are named in the status line.

On the command line, `--log <run.toml> <output.tif>` repeats the run a log records into a new output. Options given with it replace the log's settings, such as `--threads 8` or `--tiles 2x2`; threads and tiles are never taken from the log. Settings the app does not support are named in a warning, and the run goes without them. Give a tiled run's `--tiles` again to repeat it exactly, as tiled values can differ from whole-raster ones in the last bit:

```sh
cargo run --release -- --log results/parc.toml results/parc_again.tif --threads 8
```

The format is shared with the connectivity R and Python packages, so their logs restore here too. The app writes format 2, which records the NoData crossing; a format 1 log, from the R package 0.1 or the Python package 2.x, restores the legacy handling its run used. The app does not support the packages' search radius in kilometres or latitude correction, so it refuses the format 3 logs of such runs. The format is described in [docs/RUN_LOG.md](../docs/RUN_LOG.md).

## Installers

Installers are made with [cargo-packager](https://github.com/crabnebula-dev/cargo-packager), configured under `[package.metadata.packager]` in `Cargo.toml`; `cargo run` is unaffected. Install the tool once, then package from this directory:

```sh
cargo install cargo-packager --locked
cargo packager --release
```

This writes the installers to `target/dist`: an app and a `.dmg` on macOS, a `-setup.exe` on Windows, and a `.deb`, an AppImage and a pacman package on Linux. `--formats` picks among them, such as `--formats deb,appimage`. Each system packages only for itself.

Local builds inherit the repository's `.cargo/config.toml`, which tunes code for the build machine's CPU (`target-cpu=native`). That suits running from source, but an installer built that way may crash on older processors. To package for other machines, clear the setting first:

```sh
RUSTFLAGS="" cargo packager --release
```

The **Studio** workflow, [`.github/workflows/studio.yml`](../.github/workflows/studio.yml), tests the app and builds all three on GitHub's runners for every pull request that changes `studio/`; the installers can be downloaded from the run. Pushing a tag `studio-vX.Y.Z` that matches the version in `Cargo.toml` attaches them to a draft release, which is not marked as the repository's latest release. The macOS app is universal, for Apple silicon and Intel Macs.

Neither installer is signed by a registered developer. The macOS app is signed ad hoc and not notarized, so macOS blocks it the first time it is opened; allow it under **System Settings → Privacy & Security → Open Anyway**. Windows SmartScreen warns about the setup program until **More info → Run anyway**. The Windows setup installs for the current user, without administrator rights.

Headless commands use the installed executable: `Eco-Connectivity Studio.app/Contents/MacOS/eco-connectivity-studio` on macOS and `eco-connectivity-studio` on Linux. Icons are rendered from `assets/icon.svg`: the macOS and Linux icons from the whole drawing, and the Windows icon and the window's header logo from its rounded tile alone, without the shadow, so they stay legible at small sizes.

## Current limits

- Without tiles, each raster is loaded whole into memory, so a run can use all the RAM the machine has. A run larger than free RAM will slow down as the system swaps, and the system may stop it.
- The analysis output is a standard compressed GeoTIFF. COG conversion and run cancellation (tiles would allow stopping between them) remain to be developed.
- Release builds on Windows have no console, so headless commands typed at a Windows command prompt print nothing.
- Output paths must not already exist; the application will not replace a file.

## Verification

On the Python package's Tasmania example data, Connected Habitat, PARC and BERI were identical to the existing Python workflows' results on every finite float32 cell, with the same NaN masks, and tiled runs matched whole-raster runs. Protected-area proportions from polygons matched the Python package's `pixel_coverage` within 4.2 × 10⁻⁷. Versions, dates and details are in [docs/VERIFICATION.md](docs/VERIFICATION.md).

These checks run when `CONNECTIVITY_DATA_DIR` points at that data, [`python/connectivity/data`](../python/connectivity/data/), as the Studio workflow does. From this directory:

```sh
CONNECTIVITY_DATA_DIR=../python/connectivity/data cargo test --release
```

## Citation

To cite Eco-Connectivity Studio in publications and reports, please use:

Valavi, R., Mokany, K., Ware, C., Vickers, M., Giljohann, K. M., & Ferrier, S. (2026). **A scalable multi-resolution framework for connectivity-based biodiversity indicators**. *EcoEvoRxiv*. [https://doi.org/10.32942/X2S68V](https://doi.org/10.32942/X2S68V)

## Acknowledgements and licence

Developed at the **Commonwealth Scientific and Industrial Research Organisation (CSIRO)**. Copyright © 2026 CSIRO. The app is distributed under the [MIT licence](LICENSE). It uses `egui`/`eframe` for its interface and `terrio` to read and write rasters and polygons without GDAL. The bundled Roboto fonts are under the Apache License 2.0 (see [assets/fonts](assets/fonts/NOTICE.md)). The installers also contain third-party Rust crates under their own open-source licences, including terrio under MIT, MPL-2.0 and Apache-2.0; their source is available from [crates.io](https://crates.io).
