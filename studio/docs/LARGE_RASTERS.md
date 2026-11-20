# Large rasters

The details behind the **Tiles** option summarised in the README.

## Balanced tiles

Tiles follow the eco-connectivity Python package's balanced tiles, `make_tiles(balanced=True)` aligned to the largest level with `io_weight` 0.1. One pass over the habitat raster costs each block of the coarsest level by its valid cells; tile rows split those costs evenly, then each tile row is split into tiles by its own costs, so tiles over mostly empty areas are larger. The app counts valid cells exactly where Python averages a GDAL mask, so tile edges can sit a block or two from Python's; results do not depend on them.

## Context

Each tile reads the context Python's `read_raster` reads, (outer window + 4) × largest level cells beyond each inner edge, and computes only its own cells. Under a NoData crossing mode it reads further, as Python's open-border reads do: the crossing width in the raster's narrowest cells, plus one cell, rounded up to whole cells of the largest level, so that gaps near the tile's cells are judged as in the whole raster. The exception is **Count only protected destinations**, where the core also reads the mask as protected-area membership, so protected cells in the context are computed too, as in Python.

Context makes small tiles costly: with the default 6 levels and outer window 9, a tile reads 416 cells beyond each inner edge, and 448 with the default 1 km NoData crossing on cells of 33 m or more. Use the fewest tiles that fit; the Advanced tab warns when tiles read more than three times the cells they compute.

## Running tiles

Tiles run one at a time on all threads. Each finished row of tiles is appended to the output, so no tile files are written and one row of results waits in memory. The window shows a bar of finished tiles at the bottom; the command line prints a line per tile.

## Memory

Without tiles, each raster is loaded whole into memory. There is no fixed size cap: a run can use all the RAM the machine has. Memory grows with cell count and, for BERI, with bands × scenarios at 4 bytes per climate value. A run larger than free RAM will slow down as the system swaps, and the system may stop it.

**Validate inputs** and the command line estimate peak memory from the raster headers. When the estimate exceeds free RAM, they suggest the fewest equal tiles, up to 16 × 16, whose estimate fits in 75% of it; the window offers a button to use them. The warning never stops a run. Header estimates for tiles assume equal tiles, so a tiled run estimates again once its balanced tiles are planned and warns if the largest may not fit.

Tiles bound memory by the largest tile and its context, plus one row of results; a tile layout cannot go below that context. Estimates include the decoded input chunks terrio caches during a run: up to 64 MiB, unless `TERRIO_CACHEMAX` or `GDAL_CACHEMAX` sets another size. On the upsampled Tasmania runs below, estimates were 10–20% above the measured peaks.

## macOS allocator

On macOS the system allocator keeps freed large allocations for reuse and counts them against the process, so a tiled run would hold earlier tiles' arrays besides the current one's. The allocator reads `MallocLargeCache` only at start-up, so on macOS the application restarts itself once with `MallocLargeCache=0` unless that variable is already set.

## Example

On Tasmania rasters upsampled six times (3528 × 3096 cells), BERI with the current climate and one future scenario (19 bands each), default settings, 12 threads, macOS 27.0.1:

| Run | Peak memory | Estimate | Time |
| --- | ---: | ---: | ---: |
| Whole raster | 3.8 GB | 4.2 GB | 30 s |
| 2 × 2 tiles | 1.9 GB | 2.2 GB | 32 s |
| 3 × 3 tiles | 1.4 GB | 1.7 GB | 33 s |
| 4 × 4 tiles | 1.2 GB | 1.4 GB | 36 s |

Peaks are the process's peak memory footprint; tile estimates are those of the planned balanced tiles. Before the restart, the 4 × 4 run peaked at 3.4 GB.
