## Update

This is an early update of version 0.1.0, released on CRAN in November 2026.
I apologise for submitting again so soon.

Shortly after submitting 0.1.0 I found a bug in how NoData cells are handled
in the main functions. The fix changes their default results, so I have raised
the version to 0.2.0 rather than releasing a patch. Details are in `NEWS.md`.

No further update is planned for the foreseeable future.

## Test environments

* Local: macOS 27.0.1 (aarch64), R 4.6.1, rustc 1.99.1.
* GitHub Actions: ubuntu-latest and macos-latest (R 4.6.2, `--as-cran`), and
  windows-latest (R 4.6.2, without `--as-cran` because `checkbashisms` is
  unavailable on Windows).
* CRAN checks of version 0.1.0: OK on all flavours reported so far, including
  r-oldrel-windows-x86_64.

## R CMD check results

0 errors | 0 warnings | 2 notes

* The HTML manual note only reports that the 'V8' package is not installed
  locally, so math rendering was not checked.
* The tarball is about 35 MB. Of this, 32 MB are the example rasters in
  `inst/extdata`, used by the vignette to reproduce the published Tasmania
  example of the companion Python package with all four indicators. The
  GeoTIFFs are already DEFLATE-compressed; lossless recompression saves less
  than 2%. I would welcome advice if a separate data package is preferred.

## Example data licence

The package code is MIT-licensed. The bundled example rasters are published
by CSIRO under CC BY-NC-SA 4.0 (Ware et al. 2026,
<https://doi.org/10.25919/3aka-y730>). This is declared in the `Description`
field and documented in `inst/extdata/README.md`. The code does not depend on
the data.

## Rust

* All crates are vendored in `src/rust/vendor.tar.xz` (xz) and built offline
  with `cargo build -j 2 --offline`. The `rustc` version is reported in the
  installation log, and `SystemRequirements` declares Cargo and rustc >= 1.86.
* Authors and licences of the vendored crates are listed in `LICENSE.note`,
  referenced from the `Copyright` field.
