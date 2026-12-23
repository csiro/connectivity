# connectivity (development version)

## New features

* `radius_km` in `connectedness()` and `beri()` sets the search radius in
  kilometres, instead of `outer_window`. Any radius can be used that reaches
  beyond the window of the level before the coarsest; cells cut by it count with
  the fraction inside it.
* `lat_correction = TRUE` widens the outermost window east-west on geographic
  rasters, whose cells narrow towards the poles, to reach as far in kilometres
  as north-south. It works with `outer_window` and `radius_km`, which requires
  it on geographic rasters. Finer levels keep their windows. Focal cells beyond
  85 degrees latitude raise an error.
* `levels = "auto"` chooses the levels for `radius_km`: 1, 2, 4, ... up to the
  first whose window of `window_size` reaches it or spans the raster. Every tile
  of a raster uses the same levels.
* `resolution_info()` takes `radius_km`, `lat_correction` and `window_size`, and
  then shows the distances each level would cover as the coarsest and about how
  many cells that takes.
* A run with a radius or a corrected window that needs more than about 8 GB of
  memory says so.
* Runs with a radius or a corrected window are logged in format 3, with the
  levels used. Studio 0.2 refuses such logs instead of restoring another window.
  Other runs keep format 2.

The default settings are unchanged, and runs without the new settings do not
depend on them. Results of all runs change slightly through the numerical
corrections below.

## Numerical corrections

These change results slightly with any settings, and are separate from the
NoData correction under *Bug fixes* and from the new settings.

* Path lengths are added up in double precision. Before, every step of a path was
  rounded to 10 m before the shortest path was chosen, and the intact landscape's
  path lengths kept that rounding, so scores were biased, the more the smaller
  the cells.
* Sums over the cells of a window, and over the base cells of a coarser one, are
  also double precision. Coarse cells of more than 16.7 million base cells
  (levels of 8192 and above) lost cells from their means before.
* Land in perfect condition with no resistance now scores exactly 1. It could
  score more or less than 1 before, by up to 0.009 with 90 m cells and 0.058 with
  25 m cells on a test landscape.
* A dispersal distance (`lambdas`) many times shorter than a cell no longer gives
  0 where the exact score is above it.
* Whether a gap is within `crossing_width` no longer depends on how the raster is
  tiled when its width equals the limit within rounding: the limit is met up to a
  millionth of the width.

On the bundled Tasmania raster with default settings, the mean of plain
connectedness changes from 0.36720 to 0.36704 and single cells by at most 0.0013;
PARC changes by at most 0.0022 and BERI by at most 0.0002. Smaller cells change
more: with the same values on 25 m cells and `lambdas = c(0.2, 2, 20)`, the mean
changes from 0.41183 to 0.40000. Results of earlier versions cannot be
reproduced exactly by this one: `nodata_crossing = NULL` gives the NoData
handling of 0.1.0, with these corrections.

## Input checks

* Condition and protected-area values up to a millionth outside `[0, 1]`, once
  scaled, are taken as rounding instead of raising an error, as in Python.
* Negative resistance raises an error. Finite resistance above 1 is capped with
  a warning. Positive infinity costs as much as 1 unless declared NoData.

## Bug fixes

* Under a NoData crossing mode, the intact landscape that `connectedness()` and
  `beri()` measure against now crosses NoData at `crossing_cost`, as the
  condition-adjusted landscape does, instead of at no extra cost. Lakes and
  rivers are part of the intact landscape, so they no longer lower scores by
  themselves: fully intact land under unchanged climate now scores 1 whatever
  the crossing cost. Before, gaps up to `crossing_width` lowered the scores of
  intact land while wider gaps did not, which depressed scores in lake-rich and
  coastal areas. Water still shapes movement: habitat across it counts for
  less, and under degradation or climate change it still affects scores.
  Results change wherever permitted crossings are reached; it does not affect
  results with `nodata_crossing = NULL`, `crossing_width = 0`, or without NoData
  within the crossing width of land.
* Gaps are now measured from shore to shore. Before, the width was tested as the
  size of the water around each NoData cell, which could leave land within
  `crossing_width` unlinked, as between small islands or beside headlands, and a
  wider setting could part land that a narrower one linked. Now land across a gap
  within `crossing_width` is always linked, also through islands in between, and a
  wider setting only adds links. Most corners and small bays of a coast are no
  longer crossable, so they add much less to the cost of paths along the shore, while
  rivers and channels up to the width can still be crossed throughout. Where a coarse
  step passed diagonally over water between two pieces of land, it now pays
  `crossing_cost` too. Results change
  near coasts, lakes and islands with `crossing_width` above 0;
  `nodata_crossing = NULL` and `crossing_width = 0` are unaffected. On the bundled
  Tasmania raster with a width of 1 km, the mean of plain connectedness changes from
  0.36704 to 0.36560 and single cells by at most 0.028; land that is newly linked can
  change much more.
* PARC with `polygon_mask` calculates only the cells the polygon touches. It also
  calculated the protected cells read around them, which were not returned.
* `resolution_info()` converts degrees to kilometres as the calculation does, on
  a sphere of 6371 km radius, which shortens its distances by 0.1%.

# connectivity 0.2.0

## Breaking changes

* `connectedness()` and `beri()` now default to `nodata_crossing = "strict"`,
  `crossing_width = 1` km and `crossing_cost = 4`, as the Python package
  3.0. This changes the calculation near NoData: version 0.1.0 could link land
  across wider gaps at no cost at coarser levels, creating steps on islands,
  coastlines and irregular boundaries.
  * Pass `nodata_crossing = NULL` to reproduce results of 0.1.0. When NoData
    marks areas that should not be traversed, set `crossing_width = 0` in
    strict mode.
  * The defaults are pragmatic, literature-informed choices, not universally
    calibrated ecological parameters. The width is a hard limit and the cost a
    penalty on permitted crossings, both independent of `lambdas`; suitable
    values depend on species, resolution, timescale and assessment objectives,
    including longer-term climate-related assessments such as BERI.
  * On the bundled Tasmania raster (cells about 0.69 x 0.93 km), plain
    connectedness changes in almost every valid cell, by 0.008 on average and
    up to 0.71; 17% of cells change by more than 0.01.
* Every argument of `connectedness()` and `beri()` after `condition_file` must
  be named, in full, as Python's keyword-only arguments: they follow `...`,
  so a positional, misspelt or abbreviated argument raises `Arguments after
  condition_file must be named; unknown: ...` instead of being matched or
  ignored. Pass the required `current_file` to `beri()` by name; leaving it out
  raises `current_file is required`.
* The arguments of `connectedness()` and `beri()` are reordered as in Python
  3.0: inputs (`band`, `scale`, `pa_file`, `pa_to_pa`, `option` or
  `current_file`, `future_files`, then `resistance_file`, `resistance_scale`),
  method (`lambdas`, `max_cost`, `levels`, `window_size`, `outer_window`,
  `window_mode`), area of interest (`polygon_mask`, `closed_border`), NoData
  crossing, then execution and output (`n_threads`, `filename`, `overwrite`,
  `wopt`, `save_log`).

## New features

* NoData crossing controls in `connectedness()` and `beri()`:
  * `nodata_crossing = "strict"` limits crossings to gaps within
    `crossing_width` at every level. `"landmass"` applies that limit between
    separate landmasses and keeps coarse-level links across wider gaps within a
    landmass. `NULL` is the legacy handling of 0.1.0.
  * `crossing_width` is a finite distance of at least 0 km. Crossed NoData
    contributes movement cost and carries no habitat area, protected area or
    climate. Cells beyond the raster edge count as NoData, so the edge cannot
    close a gap.
  * `crossing_cost` is a finite cost per unit distance relative to intact land,
    at least 1: 4 costs four times as much as intact land. It is independent of
    condition, resistance and `max_cost`, and can exceed `max_cost`. Coarse
    cells with land and crossable NoData use their mean cost.
  * With a crossing mode, `beri()` averages climate over land cells only:
    climate values on NoData and on unreachable land are excluded from scores.
  * Open-border `polygon_mask` runs, such as tiles, read further by
    `crossing_width`, so adjacent tiles still join without seams.
  * Invalid settings raise errors with the Python package's messages. Under
    `nodata_crossing = NULL`, a changed width or cost is ignored with a message.
  * Grids may be north-up geographic or projected; rotated grids are still
    rejected.
* `connectedness()` and `beri()` gain a `band` argument that selects one layer
  of a multi-layer `condition_file`, such as one year of a condition time
  series, for filenames and `SpatRaster` objects alike. `band` selects a layer
  of `condition_file` only: `pa_file` and `resistance_file` must have one
  layer, which is used with every layer of the condition raster, and a
  multi-layer one raises `<name> must have exactly one layer, but it has <n>;
  band selects a layer of condition_file only, so write the layer to use to a
  single-band raster first`. The `beri()` climate rasters keep all their
  layers. Without `band`, a multi-layer `condition_file` raises
  `condition_file must have exactly one layer; choose one with band`, and a
  `band` outside its layers raises an error. Only the selected layer is read.
* `connectedness()` and `beri()` write a run log beside `filename`: a small
  TOML file of the run's indicator, settings, inputs and output, `result.tif`
  getting `result.toml`, in format 2, which the Python package 3.0 also
  writes. It always records the NoData crossing: `nodata_crossing` is
  `"strict"`, `"landmass"` or `"none"` (`NULL`), with `crossing_width_km` and
  `crossing_cost` under a mode. Dropping a log on Eco-Connectivity Studio's
  window restores its settings, from Studio 0.2, which reads both formats. Logs
  are on by default: `save_log = FALSE` turns them off for one call,
  `options(connectivity.save_log = FALSE)` for a session, and the environment
  variable `CONNECTIVITY_SAVE_LOG` set to `0`, `false`, `no` or `off` for a
  job, in the Python package as well. A `SpatRaster` input is logged by its
  source file, and a layer of a multi-layer file also by its band; one held in
  memory is logged as `<in memory>`. An existing run log is replaced, but
  another file of that name is kept, with a warning. Not writing a log is a
  warning, never an error, and in-memory results (`filename = ""`) never
  write one.

## Minor improvements

* Reworded the package description, the README, the vignette and the help for
  `connectedness()`; results are unchanged.
* Builds against `connectivity-core` 0.3.0, which checks its inputs before any
  work and adds the NoData crossing.
* Links the Windows `synchronization` library, which the Rust standard library
  needs from Rust 1.100, so the package builds on Windows with current Rust.

# connectivity 0.1.0

* First release.
* `connectedness()` calculates Connected Habitat, raw connectedness and
  PARC-connectedness, with optional scaling, resistance surfaces, polygon
  boundaries and file output.
* `beri()` calculates the Bioclimatic Ecosystem Resilience Index from current
  climate and optional future scenarios.
* `pixel_coverage()` calculates exact fractional polygon coverage of raster
  cells.
* `resolution_info()` previews aggregation dimensions, resolutions, cell counts,
  approximate search reach and small-grid flags.
* `connectedness()` and `beri()` use `window_size = 5` and `outer_window = 9`
  by default.
* `make_tiles()` and `make_tile()` split large rasters into aligned, optionally
  cost-balanced tiles. Merged open-border tiles equal a whole-raster result.
* Example rasters for Tasmania and a vignette calculating all four indicators.
* Uses the `connectivity-core` Rust engine, with its dependencies vendored for
  offline source installation.
