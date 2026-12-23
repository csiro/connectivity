# connectivity: multi-resolution landscape connectivity in R

[![R CMD check](https://github.com/csiro/connectivity/actions/workflows/r-cmd-check.yml/badge.svg?branch=main)](https://github.com/csiro/connectivity/actions/workflows/r-cmd-check.yml)
[![R versions](https://img.shields.io/badge/R-%E2%89%A54.2-blue)](https://www.r-project.org/)
[![CRAN version](https://img.shields.io/cran/v/connectivity?label=CRAN&color=4c1)](https://CRAN.R-project.org/package=connectivity)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/connectivity)](https://CRAN.R-project.org/package=connectivity)
[![DOI](https://img.shields.io/badge/DOI-10.32942%2FX2S68V-blue)](https://doi.org/10.32942/X2S68V)

> [!WARNING]
> **Numerical correction: NoData crossing cost**
>
> Version 0.2.0 applied the NoData crossing cost (`crossing_cost`)
> inconsistently: to paths through the condition-adjusted landscape, but not to
> those through the intact reference landscape. As a result, Connected Habitat,
> PARC-connectedness and BERI may be underestimated wherever the search window
> reaches NoData gaps narrow enough to cross, such as small lakes, rivers and
> inlets. The default settings are affected.
>
> | Package | Affected | Corrected in |
> |---|---|---|
> | Python, `eco-connectivity` | 3.0.0 | 3.1.0 |
> | R, `connectivity` | 0.2.0 | 0.3.0 |
> | Rust engine, `connectivity-core` | 0.3.0 | 0.4.0 |
> | Eco-Connectivity Studio | 0.2.0 | 0.3.0 |
>
> **Not affected:** earlier versions, runs with `nodata_crossing = NULL`,
> `crossing_width = 0` or `crossing_cost = 1`, and rasters without NoData gaps
> up to `crossing_width` wide.
>
> **Recommended:** reassess potentially affected results with a corrected
> version. Existing [run logs](#run-logs) show the crossing settings and the
> engine version (`engine = "connectivity-core 0.3.0"` is affected).
>
> See the
> [changelog](https://github.com/csiro/connectivity/blob/main/r/connectivity/NEWS.md)
> for details. This correction is separate from the numerical corrections of
> version 0.3.0, which change every result slightly, and from the new `radius_km`
> and `lat_correction` options, which are off by default.

- [connectivity: multi-resolution landscape connectivity in R](#connectivity-multi-resolution-landscape-connectivity-in-r)
  - [Installation](#installation)
    - [Install from CRAN](#install-from-cran)
    - [Install from GitHub](#install-from-github)
    - [Build a source archive](#build-a-source-archive)
  - [Connectivity analysis](#connectivity-analysis)
    - [Connected Habitat (connectedness)](#connected-habitat-connectedness)
      - [Optional resistance surface](#optional-resistance-surface)
    - [PARC-connectedness](#parc-connectedness)
    - [Bioclimatic Ecosystem Resilience Index (BERI)](#bioclimatic-ecosystem-resilience-index-beri)
  - [Running analysis with tiles](#running-analysis-with-tiles)
  - [Citation and scientific references](#citation-and-scientific-references)
  - [Acknowledgements and licence](#acknowledgements-and-licence)

The `connectivity` R package implements an efficient multi-resolution least-cost
algorithm for calculating connectivity-based biodiversity indicators, including
**Connected Habitat** (connectivity-adjusted condition), the **Protected Area
Connectedness Index (PARC-connectedness)**, and the **Bioclimatic Ecosystem
Resilience Index (BERI)**. It combines habitat condition, least-cost paths and
dispersal kernels to estimate how much surrounding habitat is accessible across
dispersal scales. The algorithm retains fine spatial resolution near each focal
cell and progressively coarsens with distance, enabling analysis of large
landscapes. PARC-connectedness incorporates protected-area coverage, while BERI
uses current and future climate-related compositional similarity to assess
ecosystem resilience under climate change. The package uses `terra` for spatial
data processing and the [`connectivity-core`](https://docs.rs/connectivity-core)
Rust engine, shared with the Python package
[`eco-connectivity`](https://pypi.org/project/eco-connectivity/), for numerical
computations. See [Valavi et al. (2026)](https://doi.org/10.32942/X2S68V) for
the full method.

## Installation

### Install from CRAN

Install the released version from
[CRAN](https://CRAN.R-project.org/package=connectivity):

```r
install.packages("connectivity")
```

CRAN binaries for Windows and macOS need no Rust toolchain. Installing from
source, including from CRAN on Linux and from GitHub, needs **R >= 4.2** and
**Rust >= 1.86** with Cargo, for example from [rustup](https://rustup.rs/).
Windows also needs the Rtools version matching R and the Rust GNU target
(`rustup target add x86_64-pc-windows-gnu`).

### Install from GitHub

Install the latest version from the
[GitHub repository](https://github.com/csiro/connectivity) with `pak`:

```r
# install.packages("pak")
pak::pak("csiro/connectivity/r/connectivity")
```

or with `remotes`:

```r
# install.packages("remotes")
remotes::install_github("csiro/connectivity", subdir = "r/connectivity")
```

Cargo downloads the Rust dependencies, including the published
`connectivity-core` crate, while the package compiles. Add
`build_vignettes = TRUE` to `install_github()` to build the Tasmania vignette
too; this requires Pandoc, `knitr` and `rmarkdown`.

### Build a source archive

To install without network access, or to prepare a CRAN-style source package,
build an archive that vendors the locked Rust dependencies. Preparation needs
access to the Rust registry or a populated Cargo cache:

```r
install.packages(c("terra", "rextendr", "knitr", "rmarkdown"))
```

```sh
git clone https://github.com/csiro/connectivity.git
cd connectivity
Rscript r/connectivity/tools/build-source.R /tmp/connectivity-r-build
R CMD INSTALL /tmp/connectivity-r-build/connectivity_*.tar.gz
```

Use a fresh output directory for the archive. The R package has its own version
and dependency lock and builds against the published `connectivity-core`
release, so local edits to the repository's Rust core do not affect R builds.

## Connectivity analysis

Inputs may be raster filenames or `terra::SpatRaster` objects, and each
indicator returns a georeferenced single-layer `SpatRaster`. Locate the bundled
Tasmania example rasters once so they can be reused throughout the analysis:

```r
library(connectivity)
library(terra)

data_dir <- system.file("extdata", package = "connectivity")
condition_file <- file.path(data_dir, "site_condition.tif")
pa_file <- file.path(data_dir, "pa_proportion.tif")
current_file <- file.path(data_dir, "transgrids", "1990.tif")
future_files <- file.path(
    data_dir, "transgrids", c("IPS50_45.tif", "GFD50_85.tif")
)
condition <- rast(condition_file)
```

Condition and protected-area proportions must be single-layer rasters with
values in `[0, 1]`; missing condition cells are excluded. For a multi-layer
condition raster, such as a time series with one layer per year, `band`
selects the layer to use; it applies to the condition raster only, so
protected-area and resistance rasters must have one layer. Use `scale = 100` for
condition stored as percentages, or `scale = c(100, 100)` to scale both
condition and protected fractions in `connectedness()`. Auxiliary rasters must
share the condition raster's CRS, resolution and pixel grid and cover the
analysis window; they are not resampled automatically. Supply a valid CRS;
projected units are converted internally, and `lambdas` always uses kilometres.

To bound the spatial extent of the calculation, the algorithm limits how far it
searches across neighbouring cells. The approximate search reach is
`outer_window * max(levels) * resolution`. For example, with a 1 km raster, a
maximum level of 32 and an `outer_window` of 9:

```text
reach = outer_window × max_level × resolution
      = 9 × 32 × 1 km
      = 288 km
```

Use `resolution_info()` to preview how candidate `levels` change raster
dimensions and approximate search reach before running the analysis:

```r
resolution_info(condition_file, outer_window = 9)
```

```text
File: .../connectivity/extdata/site_condition.tif
Base raster: 588 x 516 cells (303.41K total)
Base resolution: 0.008333 degrees
CRS: EPSG:4326 (WGS 84)
Bands: 1
Data type(s): FLT4S
Nodata: -9999
Outer window: 9
Small-dimension warning threshold: < 16 cells
Distance note: approximate km values use centre latitude -41.550

Candidate internally generated levels:
Level Width Height   Cells   % base       Resolution         Reach Reach km               Note
    1   588    516 303.41K 100.000% 0.008333 degrees 0.075 degrees  8.34 km
    2   294    258  75.85K  25.000%  0.01667 degrees  0.15 degrees 16.68 km
    4   147    129  18.96K   6.250%  0.03333 degrees   0.3 degrees 33.36 km
    8    74     65   4.81K   1.585%  0.06667 degrees   0.6 degrees 66.72 km
   16    37     33   1.22K   0.402%   0.1333 degrees   1.2 degrees 133.4 km
   32    19     17     323   0.106%   0.2667 degrees   2.4 degrees 266.9 km
   64    10      9      90   0.030%   0.5333 degrees   4.8 degrees 533.7 km small grid; review
  128     5      5      25   0.008%    1.067 degrees   9.6 degrees 1.07K km small grid; review
  256     3      3       9   0.003%    2.133 degrees  19.2 degrees 2.13K km small grid; review
  512     2      2       4   0.001%    4.267 degrees  38.4 degrees 4.27K km small grid; review
```

The table is also returned invisibly as a data frame. Small-grid flags guide
review rather than selecting levels automatically. Indicator calls include
level 1 and require a continuous sequence of powers of two. Both window sizes
must be positive odd integers; `outer_window` is increased to `window_size` if
smaller.

#### Search radius in kilometres

`radius_km` sets the reach as a distance, whatever the resolution, and replaces
`outer_window`:

```r
connectedness(
    condition_file,
    radius_km = 140,
    lat_correction = TRUE,  # needed with radius_km on geographic rasters
    levels = "auto"         # or a vector of levels
)
```

* `radius_km` is the radius of a circular window, or half the side of a square
  one. The coarsest level covers the distances beyond the window of the level
  before it, up to the radius, and cells cut by the radius count with the
  fraction inside it. A radius that leaves the coarsest level without any
  distance to cover raises an error.
* `lat_correction = TRUE` is for geographic rasters, whose cells narrow towards
  the poles: without it the east-west reach shrinks with the cosine of the
  latitude, to half at 60 degrees. It widens the outermost window east-west to
  reach as far in kilometres as north-south, with `outer_window` or
  `radius_km`. Finer levels keep their windows, so at higher latitudes coarser
  cells start at shorter distances east-west.
* The width of the corrected window follows the focal cell's latitude, so the
  reach differs with direction where cells narrow quickly: a radius of 300 km
  reaches 295 to 305 km at 60 degrees latitude, 290 to 310 at 75 and 266 to 328
  at 85. Focal cells beyond 85 degrees raise an error; that limit bounds the
  size of the window and is not one of accuracy. For long distances at high
  latitudes, use a raster in a suitable projection, such as a polar one.
* `levels = "auto"` uses levels 1, 2, 4, ... up to the first whose window of
  `window_size` reaches the radius, or spans the raster. They follow from the
  raster alone, so tiles of one raster use the same levels. Levels are never
  added otherwise: with few levels, a large radius needs many cells, which is
  slow, and a message says when it also needs much memory.
* The levels decide how distant land is aggregated, so a radius that adds a
  level changes scores in a step: by up to 0.005 in a cell, and 0.0001 on
  average, for plain connectedness on the bundled Tasmania raster. To compare
  radii, give the same `levels` to each run.

With these settings, `resolution_info()` shows each level as the coarsest of a
run: the distances it covers, and about how many of its cells that takes for
each focal cell.

```r
resolution_info(condition_file, levels = "auto", radius_km = 140, lat_correction = TRUE)
```

```text
Outer window: radius of 140 km, corrected for latitude
Window size: 5
Distance note: east-west distances and band cells are at 43.7 degrees latitude, where windows are widest

Candidate internally generated levels, each as the coarsest:
Level Width Height   Cells   % base       Resolution Band N-S km Band E-W km Band cells                        Note
    1   588    516 303.41K 100.000% 0.008333 degrees       0-140       0-140     99.19K
    2   294    258  75.85K  25.000%  0.01667 degrees   4.633-140    3.35-140     24.78K
    4   147    129  18.96K   6.250%  0.03333 degrees   9.266-140   6.699-140      6.18K
    8    74     65   4.81K   1.585%  0.06667 degrees   18.53-140    13.4-140      1.53K
   16    37     33   1.22K   0.402%   0.1333 degrees   37.06-140    26.8-140        368
   32    19     17     323   0.106%   0.2667 degrees   74.13-140   53.59-140         77 coarsest of levels = "auto"
```

#### Window mode

The default `window_mode = "circular"` uses circular annuli with fractional
boundary support; `"square"` uses square annuli. Window mode changes indicator
values, so compare outputs only between runs that use the same mode.

<img src="https://raw.githubusercontent.com/csiro/connectivity/main/figs/circular_multires_windows.png" alt="Circular multi-resolution neighbourhoods around a focal cell" width="900">

Each coloured neighbourhood represents a different aggregation level. Fine
levels capture nearby cells at higher resolution, while coarser levels extend
the search over larger distances. Their contributions are combined into a
single graph, in which the least-cost path from the focal cell is calculated
for each aggregated cell. See [Valavi et al. (2026)](https://doi.org/10.32942/X2S68V)
for the full method.

### Connected Habitat (connectedness)

To compute Connected Habitat (or plain connectedness), you only need a habitat
condition raster. Scores are averaged across the dispersal bandwidths in
`lambdas`, and `option` selects the output:

1. connectedness
2. `connectedness * condition`
3. `sqrt(connectedness * condition)`, the geometric mean (default)

Every argument after `condition_file` must be named, in `connectedness()` and
`beri()` alike. The call below spells out the default settings, which the
following examples also use:

```r
habitat <- connectedness(
    condition_file = condition_file,
    lambdas = c(2, 20, 200),
    max_cost = 2,
    window_size = 5,
    outer_window = 9,
    window_mode = "circular",
    nodata_crossing = "strict",
    crossing_width = 1,
    crossing_cost = 4,
    levels = c(2, 4, 8, 16, 32),
    option = 3
)

plot(habitat, col = hcl.colors(100, "fall", rev = TRUE))
```

![Habitat condition, connectedness and connected habitat in Tasmania](man/figures/README-connectedness.png)

The maps show the input habitat condition, connectedness (`option = 1`) and
Connected Habitat (`option = 3`).

Results stay in memory unless you pass `filename`; use `overwrite = TRUE` to
replace an existing file and `wopt` for `terra::writeRaster()` options. Files
default to float32. Set `n_threads` to control the number of workers; `NULL`
uses the engine's default.

#### Optional resistance surface

By default the condition raster does double duty: it sets how costly each cell
is to move through **and** supplies the habitat value. Pass `resistance_file` to
decouple the two roles. The resistance raster (higher means harder to cross,
divided by `resistance_scale` if needed) then drives only the least-cost paths,
while condition still supplies the habitat value:

```r
# Illustrative surface; replace with an independently prepared resistance raster.
resistance <- 1 - condition
habitat_resistance <- connectedness(
    condition_file = condition,
    resistance_file = resistance
)
```

The edge weight is `1 + (max_cost - 1) * resistance`. Resistance 0 costs as much as
intact land. Both 1 and positive infinity allow passage at `max_cost`. Finite values
above 1 are capped with a warning. Negative values, including negative infinity,
raise an error. On valid habitat, NaN and declared NoData (even an infinite sentinel)
use condition with a warning. The same rules apply to `beri()`.

### PARC-connectedness

To compute PARC-connectedness, provide both:

- a habitat condition raster, and
- a protected-area proportion raster.

When `pa_file` is supplied, `connectedness()` returns PARC-connectedness
instead of Connected Habitat:

```r
parc <- connectedness(
    condition_file = condition_file,
    pa_file = pa_file,
    lambdas = c(2, 20, 200),
    max_cost = 2,
    window_size = 5,
    outer_window = 9,
    window_mode = "circular",
    nodata_crossing = "strict",
    crossing_width = 1,
    crossing_cost = 4,
    levels = c(2, 4, 8, 16, 32)
)

plot(parc, main = "PARC-connectedness", col = hcl.colors(100, "viridis"))
```

<img src="man/figures/README-parc.png" alt="PARC-connectedness in Tasmania" width="385">

The calculation uses the maximum of condition and protected fraction, and only
cells with positive protected fractions receive scores. `pa_to_pa = TRUE`
restricts destinations to protected cells, weighted by protected fraction at
coarser levels. PARC returns raw connectedness regardless of `option`.

Use `pixel_coverage()` to prepare protected fractions from polygons. It returns
the exact fraction of each pixel covered, preserving holes and multipart
geometries and unioning overlapping polygons:

```r
# Illustrative rectangle in the example raster's CRS
protected_area <- as.polygons(
    ext(146, 147, -42.5, -41.5), crs = crs(condition)
)
coverage <- pixel_coverage(protected_area, condition)
```

Polygon inputs may also be vector filenames or objects accepted by
`terra::vect()`, and are reprojected when necessary. Coverage fractions refer to
area in the raster coordinate plane; reference nodata does not mask the result.

### Bioclimatic Ecosystem Resilience Index (BERI)

To compute BERI, provide:

- a habitat condition raster,
- current transgrids from generalised dissimilarity modelling (GDM), and
- optionally, one or more future transgrid scenarios.

```r
beri_map <- beri(
    condition_file = condition_file,
    current_file = current_file,
    future_files = future_files,
    lambdas = c(2, 20, 200),
    max_cost = 2,
    window_size = 5,
    outer_window = 9,
    window_mode = "circular",
    nodata_crossing = "strict",
    crossing_width = 1,
    crossing_cost = 4,
    levels = c(2, 4, 8, 16, 32)
)

plot(beri_map, main = "BERI", col = hcl.colors(100, "RdYlGn"))
```

<img src="man/figures/README-beri.png" alt="BERI in Tasmania" width="385">

Each scenario must have the same number and order of bands as the current grid;
the bundled climate rasters each contain 19 bands. `future_files` accepts a
character vector of filenames, a list of rasters or filenames, or one
`SpatRaster` for a single scenario. The result is one BERI raster combining the
supplied scenarios; omit `future_files` for a current-climate index. Climate
bands are not scaled by `scale`, and missing climate bands give a cell
similarity of zero.

### NoData gaps: rivers, coasts and islands

NoData cells of the condition raster, such as sea, lakes and rivers, never count
as habitat. The multi-resolution graph aggregates cells into coarser levels, and
`nodata_crossing` sets whether and where paths may cross NoData:

- `"strict"` (the default; version 0.1.0 used the legacy handling below):
  NoData gaps at most `crossing_width` kilometres wide (default 1) may be
  crossed, at `crossing_cost` (default 4), and no wider gap is crossed at any level,
  including rivers and inlets inside one landmass. Routes around a barrier
  within the search window are kept.
- `"landmass"`: separate landmasses are linked only across such gaps; within
  one landmass coarse levels still link land across wider water.
- `NULL`: the legacy handling of version 0.1.0. The finest level does not cross
  NoData, but coarse levels link land on both sides of gaps narrower than about
  twice their cell size, at no cost, and only from some cells, which can leave
  steps on islands, coastlines and irregular boundaries.

`crossing_width` is a hard limit: wider gaps are never crossed. A gap is the
straight distance between two shores, and land on both sides of a gap within the
limit is linked, also through islands in between. The limit is on each gap, not
on all the water a path crosses.
`crossing_cost` penalises the crossings it permits, as a movement cost per unit
distance relative to intact land: 1 costs as much as intact land, 4 four times
as much. It is independent of condition, resistance and `max_cost`, and neither
setting depends on `lambdas`. Crossed NoData only carries movement: it adds no
habitat area, protected area or climate. The defaults are pragmatic,
literature-informed choices, not universally calibrated ecological parameters;
appropriate values depend on the species, spatial resolution, timescale and
assessment objectives, including longer-term climate-related assessments such
as BERI. When NoData marks areas that should not be traversed, set
`crossing_width = 0`: it crosses no gap but keeps strict routing, which is not
the same as `nodata_crossing = NULL`.

```r
# A sensitivity scenario: cross gaps up to 2 km wide at twice the cost of intact land
habitat_2km <- connectedness(
    condition_file = condition_file,
    nodata_crossing = "strict",
    crossing_width = 2,
    crossing_cost = 2
)

# The NoData handling of version 0.1.0
habitat_legacy <- connectedness(condition_file = condition_file, nodata_crossing = NULL)
```

The default changes results wherever NoData lies near land, an intentional
change of method after version 0.1.0. On the bundled Tasmania raster (cells
about 0.69 x 0.93 km), it changes almost every cell of plain connectedness
compared with `nodata_crossing = NULL` (by 0.004 on average, up to 0.61); 4% of
cells change by more than 0.01, and 94% of those lie within 8 cells of NoData or
the raster edge.

### Run logs

When `filename` is given, `connectedness()` and `beri()` also write a run log
beside the output: `result.tif` gets `result.toml`, a small text file of the
indicator, settings, input paths and output of the run. The Python package and
Eco-Connectivity Studio write the same format, and dropping a log on Studio's
window restores its settings, except those of runs with `radius_km` or
`lat_correction`, whose format 3 Studio 0.2 does not read. Pass
`save_log = FALSE` to skip the log for one
call, set `options(connectivity.save_log = FALSE)` for a session, or set the
environment variable `CONNECTIVITY_SAVE_LOG=0` (or `false`, `no`, `off`) for a
batch job, which turns off the Python package's logs too. An existing run log
is replaced, but another file of that name is kept, with a warning.

## Running analysis with tiles

Pass `polygon_mask` to `connectedness()` or `beri()` to limit the output area.
With the default `closed_border = FALSE`, the package reads the surrounding
landscape, aligns the read window to the coarsest aggregation grid, then crops
and masks the result to the polygon. `closed_border = TRUE` excludes habitat
outside the polygon from both paths and contributions.

Each call loads its analysis window into memory. For large rasters, use
`make_tile()` to create one of a set of non-overlapping tiles whose internal
edges align with the coarsest aggregation level, e.g. for one job in a batch
array. Keep `closed_border = FALSE` and supply the full condition raster, so
each tile reads its surrounding landscape:

```r
levels <- c(2, 4, 8, 16, 32)
tile_id <- 1
tile <- make_tile(
    condition_file,
    nrows = 4,
    ncols = 4,
    tile_id = tile_id,
    align_to = max(levels)
)
habitat_tile <- connectedness(
    condition_file,
    polygon_mask = tile,
    closed_border = FALSE,
    levels = levels,
    filename = sprintf("connected_habitat_tile_%02d.tif", tile_id)
)
```

`make_tiles()` returns every tile. The combined tiles equal a whole-raster
calculation, and `terra::vrt()` reads the tile files as one virtual raster.
`save_log = FALSE` leaves out a run log beside each tile:

```r
tiles <- make_tiles(condition_file, nrows = 2, ncols = 2, align_to = max(levels))
tile_files <- sprintf("connected_habitat_tile_%02d.tif", tiles$id)
for (i in seq_len(nrow(tiles))) {
    connectedness(
        condition_file,
        polygon_mask = tiles[i],
        levels = levels,
        filename = tile_files[i],
        overwrite = TRUE,
        save_log = FALSE
    )
}
habitat_tiled <- vrt(tile_files)
```

Use `merge(sprc(tile_files), filename = ...)` to write a single merged file.
Tile numbers and cell ranges are one-based.

For large, uneven workloads, use balanced tiles:

```r
tile <- make_tile(
    condition_file,
    nrows = 4,
    ncols = 4,
    tile_id = tile_id,
    align_to = max(levels),
    balanced = TRUE,
    io_weight = 0.1
)
```

Balanced tiling places tile edges to balance the number of cells with data
rather than tile sizes, keeping the same `align_to` alignment. It suits rasters
where some tiles are mostly ocean or nodata.

For a full worked analysis, see the [Tasmania vignette](vignettes/tasmania-indicators.Rmd),
or open `vignette("tasmania-indicators", package = "connectivity")` after installation.

## Citation and scientific references

Use `citation("connectivity")` for the package citation:

Valavi, R., Mokany, K., Ware, C., Vickers, M., Giljohann, K. M., & Ferrier,
S. (2026). **A scalable multi-resolution framework for connectivity-based
biodiversity indicators**. *EcoEvoRxiv*, preprint.
[doi:10.32942/X2S68V](https://doi.org/10.32942/X2S68V).

Underlying methods:

- Drielsma, M., Ferrier, S., & Manion, G. (2007). A raster-based technique
  for analysing habitat configuration: The cost–benefit approach.
  *Ecological Modelling*, 202(3–4), 324–332.
  [doi:10.1016/j.ecolmodel.2006.10.016](https://doi.org/10.1016/j.ecolmodel.2006.10.016).
- Drielsma, M. J., Love, J., Taylor, S., Thapa, R., & Williams, K. J. (2022).
  General Landscape Connectivity Model (GLCM): a new way to map whole of
  landscape biodiversity functional connectivity for operational planning
  and reporting. *Ecological Modelling*, 465, 109858.
  [doi:10.1016/j.ecolmodel.2021.109858](https://doi.org/10.1016/j.ecolmodel.2021.109858).
- Harwood, T., Love, J., Drielsma, M., Brandon, C., & Ferrier, S. (2022).
  Staying connected: assessing the capacity of landscapes to retain
  biodiversity in a changing climate. *Landscape Ecology*, 37, 3123–3139.
  [doi:10.1007/s10980-022-01534-5](https://doi.org/10.1007/s10980-022-01534-5).
- Ferrier, S., Harwood, T. D., Ware, C., & Hoskins, A. J. (2020).
  A globally applicable indicator of the capacity of terrestrial ecosystems
  to retain biological diversity under climate change: The bioclimatic
  ecosystem resilience index. *Ecological Indicators*, 117, 106554.
  [doi:10.1016/j.ecolind.2020.106554](https://doi.org/10.1016/j.ecolind.2020.106554).

## Acknowledgements and licence

Developed at the **Commonwealth Scientific and Industrial Research Organisation
(CSIRO)**. Copyright © 2026 CSIRO. The code is distributed under the
[MIT licence](https://github.com/csiro/connectivity/blob/main/LICENSE). The R binding uses
`extendr`/`rextendr` and `terra` for its interface and spatial workflows. The
authors and licences of the vendored Rust crates are listed in
[`LICENSE.note`](LICENSE.note).

The bundled Tasmania data are licensed separately under
[CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). Please cite:

Ware, C., Valavi, R., Vickers, M., Giljohann, K. M., Mokany, K., Purvis, A.,
Walkden, P., De Palma, A., Duffin, C., Contu, S., Harwood, T., Hoskins, A., &
Ferrier, S. (2026). *Global biodiversity indicator data for BHI, BERI,
PARC-representativeness, PARC-connectedness and ecosystem condition (2000–2024)*.
Version 4. CSIRO Data Collection.
[doi:10.25919/3aka-y730](https://doi.org/10.25919/3aka-y730).

See the [example-data README](inst/extdata/README.md) for layer metadata and
attribution, also installed at `file.path(data_dir, "README.md")`.
