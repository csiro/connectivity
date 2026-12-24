# connectivity: multi-resolution landscape connectivity in Python

[![Build](https://github.com/csiro/connectivity/actions/workflows/publish.yml/badge.svg?branch=main)](https://github.com/csiro/connectivity/actions/workflows/publish.yml)
[![CodeQL](https://github.com/csiro/connectivity/actions/workflows/github-code-scanning/codeql/badge.svg)](https://github.com/csiro/connectivity/actions/workflows/github-code-scanning/codeql)
[![Python versions](https://img.shields.io/badge/python-%E2%89%A53.10-blue)](https://pypi.org/project/eco-connectivity/)
[![PyPI version](https://img.shields.io/pypi/v/eco-connectivity)](https://pypi.org/project/eco-connectivity/)
[![Downloads](https://api.pepy.tech/badge/eco-connectivity)](https://pepy.tech/projects/eco-connectivity)
[![DOI](https://img.shields.io/badge/DOI-10.32942%2FX2S68V-blue)](https://doi.org/10.32942/X2S68V)

> [!WARNING]
> **Numerical correction: NoData crossing cost**
>
> Version 3.0.0 applied the NoData crossing cost (`crossing_cost`) inconsistently: to paths through
> the condition-adjusted landscape, but not to those through the intact reference landscape. As a
> result, Connected Habitat, PARC-connectedness and BERI may be underestimated wherever the search
> window reaches NoData gaps narrow enough to cross, such as small lakes, rivers and inlets. The
> default settings are affected.
>
> | Package | Affected | Corrected in |
> |---|---|---|
> | Python, `eco-connectivity` | 3.0.0 | 3.1.0 |
> | R, `connectivity` | 0.2.0 | 0.3.0 |
> | Rust engine, `connectivity-core` | 0.3.0 | 0.4.0 |
> | Eco-Connectivity Studio | 0.2.0 | 0.3.0 |
>
> **Not affected:** earlier versions, runs with `nodata_crossing=None`, `crossing_width=0` or
> `crossing_cost=1`, and rasters without NoData gaps up to `crossing_width` wide.
>
> **Recommended:** reassess potentially affected results with a corrected version. Existing
> [run logs](#run-logs) show the crossing settings and the engine version
> (`engine = "connectivity-core 0.3.0"` is affected).
>
> See the [changelog](https://github.com/csiro/connectivity/blob/main/python/NEWS.md) for details.
> This correction is separate from the numerical corrections of version 3.1, which change every
> result slightly, and from the new `radius_km` and `lat_correction` options, which are off by
> default.

- [connectivity: multi-resolution landscape connectivity in Python](#connectivity-multi-resolution-landscape-connectivity-in-python)
  - [Installation](#installation)
    - [Install from PyPI](#install-from-pypi)
    - [Install from Source](#install-from-source)
    - [Rust Core Library](#rust-core-library)
  - [Connectivity Analysis](#connectivity-analysis)
    - [Connected Habitat (Connectedness)](#connected-habitat-connectedness)
      - [Optional resistance surface](#optional-resistance-surface)
    - [PARC-Connectedness](#parc-connectedness)
    - [Bioclimatic Ecosystem Resilience Index (BERI)](#bioclimatic-ecosystem-resilience-index-beri)
    - [NoData gaps: rivers, coasts and islands](#nodata-gaps-rivers-coasts-and-islands)
    - [Condition time series](#condition-time-series)
    - [Run logs](#run-logs)
  - [Running Analysis with Tiles](#running-analysis-with-tiles)
  - [Migrating from 2.x to 3.0](#migrating-from-2x-to-30)
  - [Citation and scientific references](#citation-and-scientific-references)
  - [Acknowledgements and licence](#acknowledgements-and-licence)
      
The `eco-connectivity` Python package implements an efficient multi-resolution least-cost algorithm for calculating connectivity-based biodiversity indicators, including **Connected Habitat** (connectivity-adjusted condition), the **Protected Area Connectedness Index (PARC-connectedness)**, and the **Bioclimatic Ecosystem Resilience Index (BERI)**. It combines habitat condition, least-cost paths and dispersal kernels to estimate how much surrounding habitat is accessible across dispersal scales. The algorithm retains fine spatial resolution near each focal cell and progressively coarsens with distance, enabling analysis of large landscapes. PARC-connectedness incorporates protected-area coverage, while BERI uses current and future climate-related compositional similarity to assess ecosystem resilience under climate change. The package uses `rasterio` and `geopandas` for spatial data processing and the [`connectivity-core`](https://docs.rs/connectivity-core) Rust engine, shared with the R package [`connectivity`](https://github.com/csiro/connectivity/tree/main/r/connectivity), for numerical computations. See [Valavi et al. (2026)](https://doi.org/10.32942/X2S68V) for the full method.

## Installation
### Install from PyPI
The package is published on PyPI as `eco-connectivity` (NOTE: `pip install connectivity` installs an unrelated package):

```bash
pip install eco-connectivity
```

The import name is still `connectivity`:

```python
from connectivity import connectedness, beri
```

### Install from Source

To build the latest development version from the [GitHub repository](https://github.com/csiro/connectivity), install [Rust](https://www.rust-lang.org/tools/install) first, then run:

```bash
git clone https://github.com/csiro/connectivity.git
cd connectivity
pip install ./python
```

Or install directly from GitHub without cloning:

```bash
pip install "git+https://github.com/csiro/connectivity.git#subdirectory=python"
```

### Rust Core Library

The numerical engine is a separate Rust crate, [`connectivity-core`](https://github.com/csiro/connectivity/tree/main/crates/connectivity-core), which works on in-memory arrays without Python, GDAL or file I/O. Rust programs can use it directly; see its [README](https://github.com/csiro/connectivity/blob/main/crates/connectivity-core/README.md) and crate documentation. `cargo test --workspace` runs every Rust test, and `cargo test -p connectivity-core` needs no Python.

## Connectivity Analysis
Resolve the bundled example paths once so they can be reused throughout the
analysis:

```python
from connectivity import beri, connectedness, example_data_path, resolution_info

condition_file = example_data_path("site_condition")
pa_file = example_data_path("pa_proportion")
current_file = example_data_path("transgrids/1990")
future_files = [
    example_data_path("transgrids/IPS50_45"),
    example_data_path("transgrids/GFD50_85"),
]
```

To bound the spatial extent of the connectivity calculation, the algorithm limits how far it searches across neighboring cells in the condition raster. The approximate one-sided search reach is computed as:
`max_reach = outer_window * max(levels) * resolution`. For example, with a 1 km resolution raster, a max-level of 32, and an `outer_window` of 11, the resulting search reach is:
      
```text
distance = outer_window × max_level × resolution
         = 11 × 32 × 1 km
         = 352 km  
```    

Use `resolution_info()` to preview how candidate `levels` will change raster
dimensions and approximate search reach before running the analysis:

```python
resolution_info(condition_file, outer_window=9)
```

```text
File: .../connectivity/data/site_condition.tif
Base raster: 588 x 516 cells (303.41K total)
Base resolution: 0.008333 degrees
CRS: EPSG:4326
Bands: 1
Data type(s): float32
Nodata: -9999.0
Outer window: 9
Small-dimension warning threshold: < 16 cells
Distance note: approximate km values use centre latitude -41.550

Candidate internally generated levels:
  Level    Width   Height      Cells   % base           Resolution            Reach     Reach km  Note
      1      588      516    303.41K 100.000%     0.008333 degrees    0.075 degrees      8.34 km
      2      294      258     75.85K  25.000%      0.01667 degrees     0.15 degrees     16.68 km
      4      147      129     18.96K   6.250%      0.03333 degrees      0.3 degrees     33.36 km
      8       74       65      4.81K   1.585%      0.06667 degrees      0.6 degrees     66.72 km
     16       37       33      1.22K   0.402%       0.1333 degrees      1.2 degrees     133.4 km
     32       19       17        323   0.106%       0.2667 degrees      2.4 degrees     266.9 km
     64       10        9         90   0.030%       0.5333 degrees      4.8 degrees     533.7 km  small grid; review
    128        5        5         25   0.008%        1.067 degrees      9.6 degrees     1.07K km  small grid; review
    256        3        3          9   0.003%        2.133 degrees     19.2 degrees     2.13K km  small grid; review
    512        2        2          4   0.001%        4.267 degrees     38.4 degrees     4.27K km  small grid; review
```

#### Search radius in kilometres

`radius_km` sets the reach as a distance, whatever the resolution, and replaces `outer_window`:

```python
connd = connectedness(
    condition_file = condition_file,
    radius_km = 140,
    lat_correction = True,  # needed with radius_km on geographic rasters
    levels = "auto",        # or a list of levels
)
```

- `radius_km` is the radius of a circular window, or half the side of a square one. The coarsest
  level covers the distances beyond the window of the level before it, up to the radius, and cells
  cut by the radius count with the fraction inside it. A radius that leaves the coarsest level
  without any distance to cover raises an error.
- `lat_correction=True` is for geographic rasters, whose cells narrow towards the poles: without it
  the east-west reach shrinks with the cosine of the latitude, to half at 60 degrees. It widens the
  outermost window east-west to reach as far in kilometres as north-south, with `outer_window` or
  `radius_km`. Finer levels keep their windows, so at higher latitudes coarser cells start at
  shorter distances east-west.
- The width of the corrected window follows the focal cell's latitude, so the reach differs with
  direction where cells narrow quickly: a radius of 300 km reaches 295 to 305 km at 60 degrees
  latitude, 290 to 310 at 75 and 266 to 328 at 85. Focal cells beyond 85 degrees raise an error;
  that limit bounds the size of the window and is not one of accuracy. For long distances at high
  latitudes, use a raster in a suitable projection, such as a polar one.
- `levels="auto"` uses levels 1, 2, 4, ... up to the first whose window of `window_size` reaches
  the radius, or spans the raster. They follow from the raster alone, so tiles of one raster use
  the same levels. With few levels, a large radius needs many cells and can be slow and memory intensive.
- The levels decide how distant land is aggregated, so a radius that adds a level changes scores
  in a step: by up to 0.005 in a cell, and 0.0001 on average, for plain connectedness on the
  bundled Tasmania raster. To compare radii, give the same `levels` to each run.

With these settings, `resolution_info()` shows each level as the coarsest of a run: the distances
it covers, and about how many of its cells that takes for each focal cell.

```python
resolution_info(condition_file, levels="auto", radius_km=140, lat_correction=True)
```

```text
Outer window: radius of 140 km, corrected for latitude
Window size: 5
Distance note: east-west distances and band cells are at 43.7 degrees latitude, where windows are widest

Candidate internally generated levels, each as the coarsest:
  Level    Width   Height      Cells   % base           Resolution     Band N-S km     Band E-W km Band cells  Note
      1      588      516    303.41K 100.000%     0.008333 degrees           0-140           0-140     99.19K
      2      294      258     75.85K  25.000%      0.01667 degrees       4.633-140        3.35-140     24.78K
      4      147      129     18.96K   6.250%      0.03333 degrees       9.266-140       6.699-140      6.18K
      8       74       65      4.81K   1.585%      0.06667 degrees       18.53-140        13.4-140      1.53K
     16       37       33      1.22K   0.402%       0.1333 degrees       37.06-140        26.8-140        368
     32       19       17        323   0.106%       0.2667 degrees       74.13-140       53.59-140         77  coarsest of levels='auto'
```

#### Window mode

The default `window_mode="circular"` uses source-centered circular annuli with
fractional area/count support at annulus boundaries. The
`window_mode="square"` option uses the same source-centered fractional
construction with square annuli. These modes change indicator values, so
compare outputs only between runs that use the same window mode.

<img src="https://raw.githubusercontent.com/csiro/connectivity/main/figs/circular_multires_windows.png" alt="Circular multi-resolution windows" width="900">

Each coloured neighbourhood represents a different raster aggregation level.
Fine levels capture nearby cells at higher resolution, while coarser levels
extend the search over larger distances. Their contributions are combined into
a single graph, in which the least-cost path from the focal cell is calculated
for each aggregated cell.
See [Valavi et al. (2026)](https://doi.org/10.32942/X2S68V) for the full method.

### Connected Habitat (Connectedness)

To compute connected-habitat (or plain connectedness), you only need a habitat condition raster. Use `option` argument to generate the connected-habitat from connectedness and input condition with:    
1. `connectedness`
2. `connectedness * condition`
3. `sqrt(connectedness * condition)` — geometric mean (default)

```python
connd = connectedness(
    condition_file = condition_file,
    lambdas = [2, 20, 200],
    max_cost = 2.0, 
    window_size = 5, 
    outer_window = 11,
    window_mode = "circular",
    levels = [2, 4, 8, 16, 32], 
    nodata_crossing = "strict",
    crossing_width = 1.0,
    crossing_cost = 4.0,
    option = 3,
    filename = "./results/connected_habitat.tif"
)
```

![](https://raw.githubusercontent.com/csiro/connectivity/main/figs/condition.png)

#### Optional resistance surface

By default the habitat condition raster does double duty: it weights how costly each cell is to
move through **and** supplies the habitat value used in the indicator. Pass an optional
`resistance_file` to **decouple** these two roles. The resistance raster (values in `[0, 1]`,
higher = harder to cross, scaled with `resistance_scale`) then drives **only** the least-cost path
traversal, while condition still supplies the habitat value:

```python
connd = connectedness(
    condition_file = condition_file,
    resistance_file = resistance_file,   # optional; decoupled movement-cost surface
    resistance_scale = None,             # divide resistance into [0, 1] if needed
    max_cost = 2.0,
    window_mode = "circular",
    levels = [2, 4, 8, 16, 32],
)
```

The edge weight is `1 + (max_cost - 1) * resistance`. Resistance 0 costs as much as
intact land. Both 1 and positive infinity allow passage at `max_cost`. Finite values
above 1 are capped with a warning. Negative values, including negative infinity,
raise an error. On valid habitat, NaN and declared NoData (even an infinite sentinel)
use condition with a warning. The same rules apply to `beri()`.

Use finite positive divisors for `scale` and `resistance_scale`. `None`, 0 and 1 leave
values unchanged. Condition cells containing NaN are excluded even without a NoData tag.

### PARC-Connectedness
To compute PARC-connectedness, provide both:
* a habitat condition raster, and
* a protected-areas proportion raster.    
     
When `pa_file` (proportion of protected-areas in each cell) is supplied, the function automatically returns PARC-connectedness instead of standard connectedness.

```python
parcc = connectedness(
    condition_file = condition_file,
    pa_file = pa_file,
    lambdas = [2, 20, 200],
    max_cost = 2.0, 
    window_size = 5, 
    outer_window = 11,
    window_mode = "circular",
    levels = [2, 4, 8, 16, 32], 
    filename = "./results/parc_connectedness.tif"
)
```

<img src="https://raw.githubusercontent.com/csiro/connectivity/main/figs/parc.png" width="385" height="300">

Use `pixel_coverage()` when you need the proportion of each raster pixel covered
by polygon geometry. The calculation is backed by a performant Rust
implementation:

```python
from connectivity import pixel_coverage

coverage = pixel_coverage(
    "./data/polygons.gpkg",
    condition_file,
)
```

### Bioclimatic Ecosystem Resilience Index (BERI)
To compute BERI, you must provide:
* a condition raster
* current GDM transgrids
* one or more future transgrids scenarios (as a list)

```python
beris = beri(
    condition_file = condition_file,
    current_file = current_file,
    future_files = future_files,
    lambdas = [2, 20, 200], 
    max_cost = 2.0, 
    window_size = 5, 
    outer_window = 11,
    window_mode = "circular",
    levels = [2, 4, 8, 16, 32],
    nodata_crossing = "strict",
    crossing_width = 1.0,
    crossing_cost = 4.0,
    filename = "./results/berri.tif"
)
```
<img src="https://raw.githubusercontent.com/csiro/connectivity/main/figs/beri.png" width="385" height="300">

### NoData gaps: rivers, coasts and islands
NoData cells of the condition raster, such as sea, lakes and rivers, never count
as habitat. The multi-resolution graph aggregates cells into coarser levels, and
`nodata_crossing` sets whether and where paths may cross NoData:

- `"strict"` (the default since 3.0): NoData gaps at most `crossing_width`
  kilometres wide (default 1) may be crossed, at `crossing_cost` (default 4),
  and no wider gap is crossed at any level, including rivers and inlets inside
  one landmass. Routes around a barrier within the search window are kept.
- `"landmass"`: separate landmasses are linked only across such gaps; within
  one landmass coarse levels still link land across wider water.
- `None`: the legacy handling of versions 2.x. The finest level does not cross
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
setting depends on `lambdas`. The intact landscape each score is measured against
pays the same cost, since lakes and rivers belong to it: water never lowers the
score of intact land by itself, but habitat across water still counts for less.
Crossed NoData only carries movement: it adds no
habitat area, protected area or climate. The defaults are pragmatic,
literature-informed choices, not universally calibrated ecological parameters;
appropriate values depend on the species, spatial resolution, timescale and
assessment objectives, including longer-term climate-related assessments such
as BERI. When NoData marks areas that should not be traversed, set
`crossing_width = 0`: it crosses no gap but keeps strict routing, which is not
the same as `nodata_crossing = None`.

```python
# A sensitivity scenario: cross gaps up to 2 km wide at twice the cost of intact land
connd_2km = connectedness(
    condition_file = condition_file,
    nodata_crossing = "strict",
    crossing_width = 2.0,
    crossing_cost = 2.0,
)

# The NoData handling of version 2.x
connd_legacy = connectedness(condition_file = condition_file, nodata_crossing = None)
```

The default changes results wherever NoData lies near land, an intentional
change of method in 3.0. On the bundled Tasmania raster (cells about
0.69 x 0.93 km), it changes almost every cell of plain connectedness compared with
`nodata_crossing=None` (by 0.004 on average, up to 0.61); 4% of cells change by
more than 0.01, and 94% of those lie within 8 cells of NoData or the raster edge.

### Condition time series
Use `band` to select one band of a multi-band condition raster, such as one
year of a time series stored as a multi-band GeoTIFF. Bands are numbered from
1, as in GDAL, rasterio and terra. `band` applies to the condition raster only:
`pa_file` and `resistance_file` must have one band, which is used with every
band of the condition raster, so a layer of a multi-band protected-area or
resistance raster has to be written to its own file first. The climate rasters
of `beri()` keep all their bands, which are environmental variables. Without
`band`, a multi-band condition raster raises an error.

```python
import rasterio

series_file = "./data/condition_2001_2020.tif"  # one band per year
with rasterio.open(series_file) as src:
    n_years = src.count

for band, year in enumerate(range(2001, 2001 + n_years), start=1):
    connectedness(
        condition_file = series_file,
        band = band,
        pa_file = pa_file,  # one band: the same protected areas every year
        filename = f"./results/parc_{year}.tif",
    )
```

### Run logs
When `filename` is given, `connectedness()` and `beri()` also write a run log
beside the output: `result.tif` gets `result.toml`, a small text file of the
indicator, settings, input paths and output of the run. The R package and
Eco-Connectivity Studio write the same format, and dropping a log on Studio's
window restores its settings. Version 3.0 writes format 2, which always records
the NoData crossing (`nodata_crossing = "none"` for the legacy handling); a log
of format 1 without one describes a legacy run. Runs with `radius_km` or
`lat_correction` are logged in format 3, which Studio 0.2 does not restore. Pass `save_log=False` to skip the log for one
call, or set the environment variable `CONNECTIVITY_SAVE_LOG=0` (or `false`,
`no`, `off`) for a whole session or batch job, which turns off the R package's
logs too. An existing run log is replaced, but another file of that name is
kept, with a warning.


## Planning memory

Each thread needs its own graph. For wide windows, reduce `n_threads` first. With level 1 alone
and `outer_window=301`, allow roughly 193 MB per thread for the graph on a large raster.
Smaller tiles reduce raster memory but still need the full search window around each focal cell.

Python prints a notice when the raster and graph estimate exceeds 8 GB or when extreme fragmentation
could push a strict-mode run past that threshold. The estimate assumes one node per cell across the
windows of an 8 × 8 block. Highly fragmented land can require many nodes per coarse cell in strict
mode, increasing both graph memory and shared tables. Climate layers and caches are extra. Peak use
can exceed the estimate even without a notice. For global runs, check memory on a representative
fragmented tile before increasing the thread count.

## Running Analysis with Tiles

To run the model using tiles, create a rectangular tile polygon as a GeoDataFrame
and pass it to the `polygon_mask` argument. This limits data loading to only the
portion required for the tile, i.e. the output core plus the internally buffered
neighborhood.

Use `make_tile()` to generate non-overlapping output-core tiles whose internal
boundaries align with the coarsest aggregation level. This is preferred over
creating overlap-expanded tile polygons externally. Be sure to set
`closed_border = False` (the default) so that neighborhood information is
included around each tile core.

```python
from connectivity import connectedness, make_tile

levels = [2, 4, 8, 16, 32]

tile_id = 0
tile_poly = make_tile(
    raster_file = condition_file,
    nrows = 4,
    ncols = 4,
    tile_id = tile_id,
    align_to = max(levels),
)

connd = connectedness(
    condition_file = condition_file,
    polygon_mask = tile_poly,
    closed_border = False,
    lambdas = [2, 20, 200],
    max_cost = 2.0, 
    window_size = 5, 
    outer_window = 11,
    window_mode = "circular",
    levels = levels, 
    option = 1,
    filename = f"./results/connected_habitat_tile_{tile_id}.tif"
)
```

For large, uneven workloads, use balanced tiles:

```python
tile_poly = make_tile(
    raster_file = condition_file,
    nrows = 4,
    ncols = 4,
    tile_id = tile_id,
    align_to = max(levels),
    balanced = True,
    io_weight = 0.1,
)
```

<img src="https://raw.githubusercontent.com/csiro/connectivity/main/figs/balanced_tiles.png" width="500" height="440">

Balanced tiling uses a deterministic raster-mask cost estimate while preserving
the same `align_to` boundary alignment. It is useful for global rasters where
some tiles contain mostly ocean or nodata and others contain many valid land
pixels. Use `balanced = False` (the default) when equal aligned tiles are enough.
When `balanced = False`, `io_weight` is ignored.

## Citation and scientific references

To cite the `connectivity` library in publications and reports, please use:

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
[MIT licence](https://github.com/csiro/connectivity/blob/main/python/LICENSE).
The Python binding uses `PyO3`/`maturin` for its interface and `rasterio`,
`geopandas` and `shapely` for its spatial workflows.

The bundled Tasmania data are licensed separately under
[CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). Please cite:

Ware, C., Valavi, R., Vickers, M., Giljohann, K. M., Mokany, K., Purvis, A.,
Walkden, P., De Palma, A., Duffin, C., Contu, S., Harwood, T., Hoskins, A., &
Ferrier, S. (2026). *Global biodiversity indicator data for BHI, BERI,
PARC-representativeness, PARC-connectedness and ecosystem condition (2000–2024)*.
Version 4. CSIRO Data Collection.
[doi:10.25919/3aka-y730](https://doi.org/10.25919/3aka-y730).

See the [example-data README](https://github.com/csiro/connectivity/blob/main/python/connectivity/data/README.md)
for layer metadata and attribution, also installed with the package as
`connectivity/data/README.md`.

## Migrating from 2.x to 3.0

Version 3.0 settles the API; see [NEWS.md](https://github.com/csiro/connectivity/blob/main/python/NEWS.md) for every change.

- **Keyword arguments.** Every argument after `condition_file` is keyword-only,
  and `beri()` requires `current_file`. A positional call of 2.x raises
  `TypeError` instead of binding to another argument.

  ```python
  # 2.x
  connectedness("condition.tif", "pa.tif", True)
  beri("condition.tif", "current.tif", ["future.tif"])
  # 3.0
  connectedness("condition.tif", pa_file="pa.tif", pa_to_pa=True)
  beri("condition.tif", current_file="current.tif", future_files=["future.tif"])
  ```

- **NoData crossing.** The default is now strict crossing of gaps up to 1 km
  at a cost of 4, a change of method that changes results near NoData. Pass
  `nodata_crossing=None` for the handling of 2.x. Version 3.0 then reproduces
  2.x results; later versions differ from them slightly, since 2.x and 3.0
  rounded path lengths.

  ```python
  connectedness("condition.tif", nodata_crossing=None)  # as 2.x
  connectedness("condition.tif", crossing_width=2.0, crossing_cost=2.0)  # a scenario
  ```

- **Bands.** `band` selects a band of `condition_file` only. A multi-band
  `pa_file` or `resistance_file` raises `ValueError`; write the layer you need
  to a single-band raster first, for example with
  `gdal_translate -b 3 pa_series.tif pa_2003.tif`.
- **Removed margins.** `margin_px` (`connectedness()`, `beri()`) and
  `valid_margin_px` (`read_raster()`), deprecated in 2.5, are removed: drop
  them. `read_raster()` marks only the cells a polygon touches as valid, and
  its `band` argument is keyword-only.
- **Argument order.** The documented order runs from inputs (`band`, `scale`,
  protected areas or climate, resistance) through the method (`lambdas`,
  `max_cost`, `levels`, windows), the area of interest (`polygon_mask`,
  `closed_border`) and NoData crossing to execution and output (`n_threads`,
  `filename`, `save_log`).
- **Run logs** are written in format 2.

[Back to top!](#connectivity-multi-resolution-landscape-connectivity-in-python)
