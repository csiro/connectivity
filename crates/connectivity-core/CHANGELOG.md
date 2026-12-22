# Unreleased
## Added
- `Config::radius_km`: a search radius in kilometres, instead of `outer_window`. The coarsest level's annulus ends at that distance, wherever it falls, and cells cut by it count with their covered area fraction. A radius that does not reach beyond the window of the level before the coarsest returns an error.
- `Config::lat_correction`: on geographic grids, whose cells narrow towards the poles, widens the coarsest level's window along columns to reach as many kilometres as along rows, with `outer_window` or `radius_km`. The width follows the focal cell's latitude, up to 85 degrees; an unmasked cell beyond that returns an error. `radius_km` requires it on geographic grids. Finer levels keep their windows.
- Both are off by default, and results without them are identical to before.

## Changed
- Breaking: `Config` has two new fields, `radius_km` and `lat_correction`; code that builds `Config` without `..Config::default()` must set them.

## Fixed
- The intact reference path now crosses NoData at `Crossing::cost`, as the adjusted path does, instead of at 1. Lakes and rivers are part of the intact landscape, so they no longer lower scores by themselves: fully intact land under unchanged climate now scores 1 whatever the crossing cost, where before every permitted crossing, and every coarse cell mixing land and crossable NoData, made the adjusted path dearer than the reference. This also removes an inconsistency in which gaps up to `Crossing::width` lowered the scores of intact land while wider gaps, crossed by neither path, did not. Crossing still shapes movement: habitat across water counts for less in the numerator and denominator alike, and under degradation or climate change the two paths still differ. Results change under a crossing mode wherever permitted crossings are reached, for connectedness and BERI; outputs without crossable NoData (no crossing mode, width 0, or no NoData within the width of land) are identical to before.

# Version 0.3.0
## Added
- NoData crossing modes, set with the new `Config::crossing` field and the `Crossing` and `CrossingMode` types. NoData cells in gaps at most `Crossing::width` kilometres wide are crossed at path weight `Crossing::cost` per unit distance and add no habitat area, protected fraction or climate similarity. `CrossingMode::Landmass` links separate landmasses only across such gaps and keeps the graph as before within a landmass; `CrossingMode::Strict` crosses no wider gap anywhere, including rivers and inlets inside one landmass. Both work on tiles with offsets, geographic grids, with PARC gating and for BERI. Under a crossing mode, coarse cells' climate is averaged over their land cells only, as each part's is, so land that cannot be reached never changes a BERI score; traversal values on NoData are ignored. Outside the tile counts as NoData in the gap test, so the tile edge never closes a gap; a width that would need an unreasonably large NoData border around the tile (more than 4,194,304 cells and 16 times the tile) returns an error. `CrossingMode::parse()` reads `"landmass"` and `"strict"`.
- `Crossing::cost` is a path weight independent of condition, traversal values and `Config::max_cost`: 1 costs as much as intact land, 4 four times as much, and it may exceed `max_cost`. A coarse cell, or a part of one, holding land and crossable NoData has the mean of their weights over its cells with a weight.
- Invalid crossing settings return errors before any work: `"Crossing width must be a finite number of kilometres >= 0, got <width>"` and `"Crossing cost must be a finite number >= 1, got <cost>"`. Gap widths are measured along the grid's rows and columns, so rotated projected grids are supported, while a sheared grid, a geographic grid that is not north-up, or zero or non-finite cell sizes return errors under a crossing mode (`"NoData crossing needs perpendicular rows and columns, ..."`, `"NoData crossing needs a north-up geographic grid ..."`, `"NoData crossing needs finite, non-zero cell sizes in the base transform"`). In strict mode, an overview cell holding more than 65,534 separate pieces, possible only at levels of 512 and above, returns an error (`"Strict NoData crossing allows at most 65534 separate pieces ..."`) before any focal cell is computed.

## Changed
- Breaking: `Config` has a new field, `crossing`; code that builds `Config` without `..Config::default()` must set it.
- Breaking: `Config::default()` sets `crossing` to strict crossing with a width of 0.5 km and a cost of 4, the default of the Python package 3.0. This is an intentional change of method: results change wherever NoData lies near land. The width and cost are provisional general-purpose assumptions, not calibrated ecological thresholds. `crossing: None` keeps the NoData handling of 0.2.1, with identical results; strict mode with a width of 0 crosses no gap but is not the same, since coarse levels then never link land across NoData.
- The documentation of `Inputs::condition` no longer says that NaN cells are left out of the graph. Without a crossing mode they are left out at level 1, but coarser levels link land across narrow NoData gaps; the crate docs describe this under NoData.

# Version 0.2.1
## Added
- Added `VERSION`, the crate's version as a string, so that callers can record which engine produced a result, as the run logs of the Python and R packages do. Results are unchanged.

# Version 0.2.0
## Changed
- `connectivity()` now checks shapes, band counts, levels, transforms and window sizes before any work, whatever the mask, and returns an error instead of panicking. The messages are unchanged, except that a level that is not a power of two no longer starts with `Failed average resampling.:`. Levels that skip a power of two, a missing level 1 or level transform and even window sizes used to pass when every cell was masked, and skipped levels also passed when the levels past the gap had no window cells; they now fail in every case.
- A path cost beyond `u32::MAX` now stops the work on every thread and returns an error instead of panicking on a worker thread. The message is unchanged.
- Valid inputs give identical results.

## Fixed
- A mask or transgrid whose rows and columns differ from the condition array's, and transgrids with different band counts, now return errors (`Dimension mismatch for mask: ...`, `Dimension mismatch for transgrid <k>: ...`). They used to panic on indexing or, for band counts, run without an error and give wrong results. A non-positive `window_size` and transgrids without bands also return errors.

# Version 0.1.0
## Added
- First release of the numerical engine of the `eco-connectivity` Python package as a standalone crate: habitat and PARC connectedness, the Bioclimatic Ecosystem Resilience Index (BERI) and fractional pixel coverage of polygons on in-memory `ndarray` arrays of one raster tile, with no Python, GDAL or file I/O dependencies. `eco-connectivity` 2.4.0 calls it through a thin PyO3 wrapper; earlier changes to the engine are listed under the Python package's versions in the repository's [NEWS.md](https://github.com/csiro/connectivity/blob/main/python/NEWS.md).
- Added `connectivity()`, which takes borrowed `Inputs` (condition, mask, optional traversal and BERI transgrids, and level transforms) and `Config` settings, with `Config::default()` matching the Python defaults. Also added `pixel_coverage()` for polygons with holes, `Affine` and `level_transforms()` for tile grids anchored to the full raster, and `WindowMode` with `WindowMode::parse()`.
- Work runs on the current Rayon thread pool, and outputs are identical for any thread count on the same build and platform. The crate re-exports `ndarray` (0.17) so callers can build matching arrays, and requires Rust 1.86 or later.
- Documented the method, array shapes, mask semantics, units, tile offsets, the preparation left to callers, and the error and panic conditions in the crate docs, with a tested example and `examples/synthetic.rs`, which runs every indicator on synthetic arrays.
