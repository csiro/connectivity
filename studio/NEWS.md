# Eco-Connectivity Studio (development version)

## NoData crossing

* NoData crossing, from `connectivity-core` 0.3.0 and the eco-connectivity Python package 3.0, with the same options and defaults. **NoData crossing** in the Advanced tab chooses **Strict**, **Landmass** or **None (legacy)**, the **Widest gap** in kilometres and the **Crossing cost** relative to intact land; **Defaults** restores strict, 1 km and 4. Headless runs take `--nodata-crossing strict|landmass|none`, `--crossing-width <km>` and `--crossing-cost <x>`. The Guide tab explains the modes.
* Breaking: runs now default to strict crossing with a width of 1 km and a cost of 4, as the Python package 3.0 does, so results change wherever NoData lies near land. Choose **None (legacy)**, or `--nodata-crossing none`, to reproduce results of 0.2.
* Tiles read further under a crossing mode, by the crossing width plus one cell rounded up to cells of the coarsest level, as Python's open-border reads do, so tiled runs still match whole-raster runs; the Advanced tab's context per tile includes it. In landmass mode, land joined only outside a tile's context counts as a separate landmass, which the Advanced tab notes. Memory estimates include the crossing's gap test.
* Run logs use format 2, which always records `nodata_crossing`, with `crossing_width_km` and `crossing_cost` under a mode, and restore in the window and with `--log`. Format 1 logs, which have no crossing keys, restore the legacy handling their runs used. Studio 0.2 cannot read format 2 logs.
* Builds against `connectivity-core` 0.3.0. With the legacy handling, the Tasmania outputs match those of 0.2.

# Eco-Connectivity Studio 0.2.0

## Renamed

* Eco-Connectivity is now Eco-Connectivity Studio: the window, the installers (`Eco-Connectivity Studio.app` on macOS) and the executable, `eco-connectivity-studio`, which headless commands now call. The Rust package is `eco-connectivity-studio`, and its library `eco_connectivity_studio`. The app identifier is unchanged, so the saved appearance carries over, but an installed 0.1.0 is not replaced; remove it separately.

## New

* Run logs. Each finished run writes a small TOML record of its indicator, settings, inputs and output beside the output, `result.tif` getting `result.toml`, in the format the connectivity R and Python packages also write (`docs/RUN_LOG.md` of the connectivity repository). Dropping a log from any of the three on the window restores its settings and the inputs whose files still exist; settings the app cannot apply are named in the status line. **Save run log** in the Advanced tab turns them off; headless runs always write one.
* Protected-area polygons for PARC (#3). The protected areas can be a Shapefile, GeoPackage or GeoJSON instead of a GeoTIFF of proportions. The first layer is read, reprojected to the habitat raster's CRS when its own differs, and unioned so that overlaps count once. Each cell gets the exact share of its area the polygons cover, as `pixel_coverage` computes it in the R and Python packages, for each window a run reads, so tiles still bound memory and tiled runs match whole-raster runs bit for bit. terrio reads and reprojects the polygons and `geo` unions them, without GDAL. On test polygons over Tasmania, the proportions matched the Python package's `pixel_coverage` within 4.2 × 10⁻⁷.
* A full command line. Headless runs take every setting of the Analysis and Advanced tabs as an option, before or after the files: `--levels`, `--lambdas`, `--max-cost`, `--window`, `--outer-window`, `--window-mode`, `--resistance`, `--habitat-output`, `--pa-to-pa`, `--habitat-scale`, `--resistance-scale`, `--pa-scale`, `--threads` and `--tiles`. They used to run with the default settings and unscaled inputs. `--log <run.toml> <output.tif>` repeats a logged run, with options given alongside replacing the log's settings, and `--help` lists the options with their defaults. An unknown or repeated option, or one for another indicator, stops the command with exit status 2.
* Multi-band habitat rasters. One band of a multi-band habitat condition raster, such as a year of a condition time series, can be analysed, as with the R and Python packages' `band` argument: from a **Band** list under its path, or with `--band <n>`, numbered from 1. A multi-band protected-area or resistance raster is then read at the same band, and a single-band one as it is. Run logs record `band`, which restores in the window and with `--log`; logs from R and Python that set it no longer report it as unsupported.
* File names in any script (#2). Text in scripts the bundled Roboto font lacks, such as Korean, Japanese and Chinese, is drawn with the system's fonts rather than as empty boxes, and file names that macOS stores decomposed are shown composed, so Hangul syllables and accented letters appear as single characters.

## Changes

* The output file name follows the indicator: switching indicator swaps `connected_habitat.tif`, `parc.tif` and `beri.tif`, keeping the chosen folder, unless a name of your own was typed.
* Memory estimates include terrio's cache of decoded input chunks, up to 64 MiB unless `TERRIO_CACHEMAX` or `GDAL_CACHEMAX` sets another size.
* Builds against `connectivity-core` 0.2.0, which checks its inputs before any work, and terrio 0.8.0. The outputs checked were byte-identical to those of `connectivity-core` 0.1.0.

# Eco-Connectivity 0.1.0

* First release: a desktop app for Connected Habitat, PARC-connectedness and BERI on GeoTIFF rasters, using the `connectivity-core` engine.
* Analysis, Advanced and Guide tabs, inputs chosen in a file dialog or dropped from the file manager, and light and dark appearances.
* Balanced tiles that bound memory and match whole-raster runs, and peak memory estimates that suggest tiles when a run may not fit.
* Headless runs with `--cli`, `--parc` and `--beri`, at the default settings.
* Installers for macOS, Windows and Linux.
