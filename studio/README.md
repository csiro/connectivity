# Eco-Connectivity

An early desktop application for Connected Habitat, PARC-connectedness and BERI. The numerical engine is the published [`connectivity-core` 0.1.0](https://crates.io/crates/connectivity-core) dependency from crates.io. This repository contains only the desktop interface, raster preparation and GeoTIFF output code; it does not contain a copy of the core.

## Run

Requires Rust 1.90 or newer. From this directory:

```sh
cargo run --release
```

The window accepts local GeoTIFF rasters. Choose an indicator, its inputs, an output path, then **Validate inputs** and **Run analysis**. Analysis runs in a worker thread. The output is a float32 GeoTIFF with NaN NoData. The **Guide** tab briefly explains the method, indicators, inputs and settings, following Valavi et al. (2026).

The Spatial windows row shows the approximate radius reach in kilometres after a habitat raster is selected. It uses the outer window and largest resolution level; geographic rasters show an east–west to north–south range at the raster centre.

For a headless Connected Habitat run:

```sh
cargo run --release -- --cli habitat.tif result.tif
```

Headless PARC and BERI runs are also available through `--parc <habitat> <pa> <output>` and `--beri <habitat> <current-climate> [future-climate ...] <output>`.

## Current limits

- Inputs must have the same dimensions, transform and recognized EPSG CRS. Geographic coordinates must use degrees; projected coordinates must use metres. There is no automatic reprojection or resampling.
- The current implementation loads each raster whole into memory. There is no fixed size cap: a run can use all the RAM the machine has. Memory grows with cell count and, for BERI, with bands × scenarios at 4 bytes per climate value. A run larger than free RAM will slow down as the system swaps, and the system may stop it. **Validate inputs** shows the estimated peak memory from the raster headers, and both the window and the command line warn when that estimate exceeds free RAM; the warning never stops a run. On upsampled Tasmania BERI runs of 0.7–5.4 GB, the estimate was about 5% above the measured peak. Tiled processing and streamed result assembly are the next development step.
- The analysis output is a standard compressed GeoTIFF. COG conversion, input scaling controls in the GUI, run cancellation and installer packaging remain to be developed.
- Output paths must not already exist; the application will not replace a file.

## Verification

On the Connectivity repository's Tasmania fixtures, Connected Habitat, PARC, BERI current-only and BERI with three future climates matched the existing Python workflows **bit for bit** on every finite float32 cell, with identical NaN masks. This was checked on macOS with `connectivity-core =0.1.0` and `terrio =0.4.2` on 25 October 2026. The external fixtures stay in the Connectivity checkout and are not copied into this project.
