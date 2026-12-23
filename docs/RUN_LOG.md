# Run log format 2

Format 2 (introduced by the Python package 3.0, 2026-11-18) differs from format 1 only in the NoData crossing keys, so that a log always says how NoData was treated: `nodata_crossing` is always written, `"none"` for the legacy handling. See [Format 1 and reading older logs](#format-1-and-reading-older-logs). Eco-Connectivity Studio 0.2 and the R package 0.2.0 write format 2 too; the R package 0.1.0 writes format 1, with the legacy handling, its only one. Runs with a search radius or latitude correction are written in [format 3](#format-3).

A run log is a small text file beside an output raster that records the settings that produced it. Eco-Connectivity Studio writes one after each run, restores the settings of a log dropped on its window, and repeats a logged run with `--log`. The connectivity R package and the eco-connectivity Python package write the same format, so a log from any of them restores in the app.

For the same settings, the `[parameters]` table is byte-identical whichever interface wrote it. `[inputs]` and `[output]` match when the paths do. The header and `[execution]` describe the interface and machine, so they differ.

## File

- **Name:** the output's path with its last extension replaced by `.toml`. `result.tif` gets `result.toml`, `beri.v2.TIFF` gets `beri.v2.toml`, and `result` gets `result.toml`. Rust: `Path::with_extension("toml")`. Python: `os.path.splitext(filename)[0] + ".toml"`. R: `paste0(sub("([^/\\\\])\\.[^./\\\\]*$", "\\1", filename), ".toml")`, since `tools::file_path_sans_ext()` keeps extensions that are not alphanumeric.
- **When:** only after the output is written successfully, and only when the output is written to a file. A result returned in memory, such as R's and Python's `filename = ""`, never writes a log, nor does an output written through a GDAL connection string such as `/vsis3/...` or `s3://...`. Not writing the log is a warning; it never fails the run.
- **Replacing:** a log beside a new output describes that output, so an existing log is replaced. R and Python replace only a file whose first line is `# Connectivity run log` and keep any other file of that name, with a warning, so that a `.toml` file of the user's is never lost.
- **Encoding:** UTF-8 without a byte-order mark, LF line endings on every platform, ending with a newline. R: `writeBin(charToRaw(enc2utf8(text)), path)`; a text-mode connection writes CRLF on Windows. Python: `open(path, "w", encoding="utf-8", newline="\n")`.

### On by default

Every interface writes run logs unless told not to. A log is under a kilobyte, it records the values a run actually used, which a script that changes later does not, and it lets a map made anywhere restore in the app.

| Interface | Turn off for one run | Turn off for a session or job |
| --- | --- | --- |
| Eco-Connectivity Studio | — | **Save run log** in the Advanced tab, which is on again in each new session. Headless runs always write one. |
| R | `save_log = FALSE` in `connectedness()` or `beri()` | `options(connectivity.save_log = FALSE)`, or the environment variable below |
| Python | `save_log=False` in `connectedness()` or `beri()` | The environment variable below |

- **R:** the argument's default is `getOption("connectivity.save_log", <environment variable>)`, so an explicit argument wins, then the option, then the variable.
- **Python:** the argument's default is `None`, which reads the variable when the function is called, so setting `os.environ` in a running session takes effect.
- **Environment variable:** `CONNECTIVITY_SAVE_LOG` set to `0`, `false`, `no` or `off`, in any case and with surrounding spaces ignored, turns logs off. Unset or any other value leaves them on. Both packages read it, so one line in a batch or HPC job script covers R and Python alike.
- **Tiles written to disk:** a loop over `make_tiles()` that writes every tile to a file leaves a log beside each one. The tiling documentation shows `save_log = FALSE` for such loops.
- **Examples, tests and vignettes** already write outputs under `tempdir()` or `tempfile()`, so their logs go there too, as CRAN's policy on writing files requires.

## Syntax

The file is valid [TOML 1.0](https://toml.io/en/v1.0.0), restricted to the following so that every writer gives the same text.

- Each line is blank, a `# comment`, a `[table]` header, or `key = value`, separated by single spaces as shown.
- **Strings** are double-quoted. Escape `\` as `\\`, `"` as `\"`, tab as `\t`, newline as `\n`, carriage return as `\r`, and any other character from U+0000 to U+001F, or U+007F, as `\u00XX` with uppercase hexadecimal. Write every other character as itself. A file name that is not valid Unicode has each invalid part written as U+FFFD.
- **Integers**, for window sizes, levels, band, threads and tiles, are plain decimal integers.
- **Real numbers** are written in plain decimal notation, never with an exponent, as the shortest text that reads back to the value the interface holds. A whole number has no decimal point: `2`, not `2.0`. Rust: `format!("{value}")`. Python: `numpy.format_float_positional(value, trim="-")`. R: `format(value, digits = d, scientific = FALSE, decimal.mark = ".")` with `d` of 15, 16 and then 17, the first that reads back, one element at a time, since `format` pads the elements of a vector to a common width. Studio holds lambdas, `max_cost` and scales as 32-bit floats, and R and Python as 64-bit doubles, so values with more than about seven significant digits can differ in their last digits.
- **Booleans** are `true` or `false`.
- **Arrays** are on one line: `[2, 20, 200]`, `["a.tif", "b.tif"]`, or `[]` when empty.

Readers must accept an integer wherever a real number is expected, and ignore keys and tables they do not know.

## Contents

Keys appear in the order listed. A key marked with a condition is written only when the condition holds.

### Header

The first line is `# Connectivity run log`. The header keys come before any table.

| Key | Value |
| --- | --- |
| `format` | `2` |
| `software` | Name and version of the writer: `"Eco-Connectivity Studio 0.2.0"`, `"connectivity R package 0.1.0.9000"` or `"eco-connectivity Python package 3.0.0"` |
| `engine` | `"connectivity-core "` and the core's version. Python reads `connectivity_core::VERSION`; R and Studio read the version their `Cargo.lock` pins. |
| `created` | When the log was written, UTC to the second: `"2026-11-11T03:14:15Z"`. R: `format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")` |
| `elapsed_seconds` | Run time, rounded to one decimal place and always written with it: `42.0` |

### `[parameters]`

Values are those the run used, after each interface's adjustments: levels after rounding and with 1 added, `outer_window` after being raised to `window_size`, `pa_to_pa` after being turned off without protected areas, and so on.

| Key | When | Value |
| --- | --- | --- |
| `indicator` | always | `"connected_habitat"`, `"parc"` (protected areas were given) or `"beri"` |
| `habitat_output` | `connected_habitat` | `"connectedness"` (R and Python `option = 1`), `"condition_times_connectedness"` (2) or `"connected_habitat"`, the square root of that product (3) |
| `pa_to_pa` | `parc` | Whether only protected destinations count |
| `lambdas_km` | always | Dispersal scales in kilometres, in the order given |
| `levels` | always | Resolution levels, starting at 1: `[1, 2, 4, 8, 16, 32]` |
| `max_cost` | always | Maximum traversal cost |
| `window_size` | always | Local window, in cells |
| `outer_window` | always | Outer window, in cells |
| `window_mode` | always | `"circular"` or `"square"` |
| `nodata_crossing` | always | `"strict"`, `"landmass"` or `"none"`: the legacy handling (Python `nodata_crossing=None`, R `NULL`), under which coarse levels link land across narrow NoData gaps at no cost |
| `crossing_width_km` | a crossing mode was used | Widest NoData gap crossed, in kilometres |
| `crossing_cost` | a crossing mode was used | Path weight of crossed NoData per unit distance, >= 1, independent of `max_cost`: 1 costs as much as intact land |
| `condition_scale` | always | Divisor of habitat condition values; `1` when they are not scaled, including R's and Python's `NULL`/`None` and `0` |
| `protected_areas_scale` | `parc` | Divisor of protected-area values; `1` when they are not scaled, and for a polygon file in Studio, whose coverage is a proportion already |
| `resistance_scale` | a resistance raster was used | Divisor of resistance values, `1` when not scaled |
| `band` | a band was chosen | The 1-based band of the condition raster's file. R also writes it for a `SpatRaster` layer of a multi-layer file given without `band`, which restoring needs. It selects a band of the condition raster only: protected-area and resistance rasters have one band. |
| `closed_border` | a polygon mask was used | Whether the landscape outside the polygons was excluded |

### `[inputs]`

Absolute paths, without resolving symbolic links: `.` components and repeated separators are dropped and `..` is kept, as Rust's `std::path::absolute()` does on Unix; Windows paths are full paths. GDAL connection strings and subdatasets, such as `vrt://...`, `/vsis3/...` or `NETCDF:"x.nc":tas`, are written as given.

An input held in memory rather than read from a file, such as an R `SpatRaster` without a source file or a Python `GeoDataFrame`, is written as `"<in memory>"`. An R `SpatRaster` is written as its file when it holds every layer of that file in order, or, for `condition`, one layer of it, whose band goes in `band`. A `SpatVector` is always `"<in memory>"`.

| Key | When | Value |
| --- | --- | --- |
| `condition` | always | Habitat condition raster |
| `resistance` | a resistance raster was used | Resistance raster |
| `protected_areas` | `parc` | Protected-area proportion raster, or in Studio a polygon file |
| `current_climate` | `beri` | Current climate transgrid |
| `future_climates` | `beri` | Future climate transgrids, in order; `[]` for none |
| `polygon_mask` | a polygon mask was used | Polygon vector file |

### `[output]`

| Key | Value |
| --- | --- |
| `file` | Absolute path of the output raster |

### `[execution]`

How the run was carried out on its machine, without effect on the values. Written only when one of its keys is; never restored.

| Key | When | Value |
| --- | --- | --- |
| `threads` | a thread count was set | Threads used for the analysis |
| `tiles` | Studio ran in tiles | `[rows, columns]` |

## Example

A Connected Habitat run with a resistance raster, with the default NoData crossing, written by the Python package 3.0:

```toml
# Connectivity run log
format = 2
software = "eco-connectivity Python package 3.0.0"
engine = "connectivity-core 0.3.0"
created = "2026-11-11T03:14:15Z"
elapsed_seconds = 42.5

[parameters]
indicator = "connected_habitat"
habitat_output = "connected_habitat"
lambdas_km = [2, 20, 200]
levels = [1, 2, 4, 8, 16, 32]
max_cost = 2
window_size = 5
outer_window = 9
window_mode = "circular"
nodata_crossing = "strict"
crossing_width_km = 1
crossing_cost = 4
condition_scale = 1
resistance_scale = 100

[inputs]
condition = "/data/tasmania/site_condition.tif"
resistance = "/data/tasmania/resistance.tif"

[output]
file = "/data/results/connected_habitat.tif"

[execution]
threads = 8
```

It comes from `connectedness("site_condition.tif", resistance_file="resistance.tif", resistance_scale=100, n_threads=8, filename="/data/results/connected_habitat.tif")` run in `/data/tasmania`. Writers of format 2 give the same lines from `[parameters]` to the end of `[output]` for the same run; Studio adds `tiles` to `[execution]` when it runs in tiles. The Python package's tests and the R package's development version (19 Nov 2026) check this example; Studio 0.2 checks it too, with `tiles` added.

## Format 3

Written only for runs with a search radius or latitude correction (Python and R packages, development versions of December 2026). All other runs are still written in format 2, so their logs restore in Studio 0.2. The only differences are these `[parameters]`, in the place of `outer_window`:

| Key | When | Value |
| --- | --- | --- |
| `outer_window` | no radius was given | Outer window, in cells |
| `radius_km` | a radius was given | Search radius, in kilometres |
| `lat_correction` | the outermost window was corrected for latitude | `true` |

`levels` are the levels the run used, also when they were chosen by `levels = "auto"`. Correction has no effect on a projected raster and is not recorded there, so such a run is written in format 2 unless it has a radius. Readers of format 2 refuse format 3, as the rules below require, instead of restoring the run with another window; Studio 0.2 does.

## Format 1 and reading older logs

Format 1, from the R package 0.1.0 and the Python package 2.5, has no crossing keys: their only NoData handling was the legacy one. No release of Studio writes it.

A reader that restores settings must:

- read a format 1 log without `nodata_crossing` as `"none"`, the legacy handling, never as the newer strict default, so that reusing an old log reproduces its run;
- refuse a format 2 log without `nodata_crossing`;
- refuse a format newer than the one it reads, rather than ignore keys that change results. A format 1 reader therefore refuses format 2 logs, whose crossing it could not apply.

## Restoring in Eco-Connectivity Studio

Dropping a `.toml` run log anywhere on the window restores its settings:

- All of `[parameters]`, except `closed_border`. Levels restore as their count, since they run from 1 in powers of two. More levels, or larger windows, than the app offers are kept as they were and named in the status line.
- The NoData crossing, under **NoData crossing** in the Advanced tab. A format 1 log restores the legacy handling, **None (legacy)**; a log with `nodata_crossing = "none"` keeps the width and cost shown, which that handling ignores.
- Inputs whose files exist. Missing ones are left as they are and named in the status line. A log without `resistance` clears the resistance field, since its run used none. The future climates are replaced together, or kept when any is missing.
- Not a polygon mask, which the app does not support; the status line says so.
- Never the output path, which would name the existing result, nor `[execution]`, which depends on the machine.

`eco-connectivity-studio --log <run.toml> <output.tif>` repeats a logged run without the window, with options given alongside replacing the log's settings. A polygon mask is left out, with a warning.

A log without `format`, or with a format newer than 2, is refused, as is a format 2 log without `nodata_crossing` (Studio 0.2).
