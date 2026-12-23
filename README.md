# connectivity: a multi-resolution landscape connectivity algorithm

[![Python](https://github.com/csiro/connectivity/actions/workflows/publish.yml/badge.svg?branch=main)](https://github.com/csiro/connectivity/actions/workflows/publish.yml)
[![R](https://github.com/csiro/connectivity/actions/workflows/r-cmd-check.yml/badge.svg?branch=main)](https://github.com/csiro/connectivity/actions/workflows/r-cmd-check.yml)
[![Rust core](https://github.com/csiro/connectivity/actions/workflows/core.yml/badge.svg?branch=main)](https://github.com/csiro/connectivity/actions/workflows/core.yml)
[![Studio](https://github.com/csiro/connectivity/actions/workflows/studio.yml/badge.svg?branch=main)](https://github.com/csiro/connectivity/actions/workflows/studio.yml)
[![PyPI version](https://img.shields.io/pypi/v/eco-connectivity)](https://pypi.org/project/eco-connectivity/)
[![CRAN version](https://img.shields.io/cran/v/connectivity?label=CRAN&color=4c1)](https://CRAN.R-project.org/package=connectivity)
[![crates.io](https://img.shields.io/crates/v/connectivity-core)](https://crates.io/crates/connectivity-core)
[![Studio release](https://img.shields.io/badge/dynamic/toml?url=https%3A%2F%2Fraw.githubusercontent.com%2Fcsiro%2Fconnectivity%2Fmain%2Fstudio%2FCargo.toml&query=%24.package.version&prefix=v&label=Studio&color=blue)](https://github.com/csiro/connectivity/releases/tag/studio-v0.2.0)
[![DOI](https://img.shields.io/badge/DOI-10.32942%2FX2S68V-blue)](https://doi.org/10.32942/X2S68V)

This repository implements an efficient multi-resolution least-cost algorithm for calculating connectivity-based biodiversity indicators, including **Connected Habitat** (connectivity-adjusted condition), the **Protected Area Connectedness Index (PARC-connectedness)**, and the **Bioclimatic Ecosystem Resilience Index (BERI)**. It combines habitat condition, least-cost paths and dispersal kernels to estimate how much surrounding habitat is accessible across dispersal scales. The algorithm retains fine spatial resolution near each focal cell and progressively coarsens with distance, enabling analysis of large landscapes. PARC-connectedness incorporates protected-area coverage, while BERI uses current and future climate-related compositional similarity to assess ecosystem resilience under climate change. The software is built around a shared Rust numerical engine, [`connectivity-core`](crates/connectivity-core/), with R and Python packages for spatial data processing and analysis, and a desktop application, Eco-Connectivity Studio, for running the indicators without code. See [Valavi et al. (2026)](https://doi.org/10.32942/X2S68V) for the full method.

> [!WARNING]
> **Numerical correction: NoData crossing cost**
>
> The affected versions omitted the NoData crossing cost from paths through the intact reference landscape. This can underestimate Connected Habitat, PARC-connectedness and BERI wherever the search window reaches NoData gaps narrow enough to cross. **The default settings are affected.**
>
> | Package | Affected | Corrected in |
> |---|---|---|
> | Python, [`eco-connectivity`](python/README.md) | 3.0.0 | 3.1.0 |
> | R, [`connectivity`](r/connectivity/README.md) | 0.2.0 | 0.3.0 |
> | Rust engine, [`connectivity-core`](crates/connectivity-core/README.md) | 0.3.0 | 0.4.0 |
> | [Eco-Connectivity Studio](studio/README.md) | 0.2.0 | 0.3.0 |
>
> **Please update to the corrected version once available and reassess any potentially affected results.**

## Packages

Each package has its own installation instructions, documentation and changelog:

| Package | Engine | Directory | Install |
|---|---|---|---|
| Python, [`eco-connectivity`](https://pypi.org/project/eco-connectivity/) (imported as `connectivity`) | `0.3.0` | [`python/`](python/) | `pip install eco-connectivity` |
| R, [`connectivity`](https://CRAN.R-project.org/package=connectivity) | `0.3.0` | [`r/connectivity/`](r/connectivity/) | `install.packages("connectivity")` |
| Rust, [`connectivity-core`](https://crates.io/crates/connectivity-core) | — | [`crates/connectivity-core/`](crates/connectivity-core/) | `connectivity-core = "0.3"` in `Cargo.toml` |
| Desktop app and CLI, [Eco-Connectivity Studio](studio/README.md) for Windows, macOS and Linux | `0.3.0` | [`studio/`](studio/) | Installers from the [Studio release](https://github.com/csiro/connectivity/releases/tag/studio-v0.2.0) |

Engine versions refer to the latest published release of each interface. The engine version used for an individual analysis is recorded in its run log.

## Development

The repository root is a Cargo workspace containing the core crate and the PyO3 extension in `python/`. The R binding and Studio each have their own Cargo workspace and lockfile, and build against the published `connectivity-core` release; the core workflow also tests Studio against the core in the checkout.

```bash
cargo test --workspace          # every Rust test (the extension links libpython)
cargo test -p connectivity-core # the core alone, without Python
pip install ./python            # build and install the Python package
```

## Releases

Each package has its own version and release tags:

| Package | Tag | Release |
|---|---|---|
| Python, `eco-connectivity` | `vX.Y.Z` | CI publishes the wheels and sdist to PyPI and creates the GitHub Release |
| Rust, `connectivity-core` | `connectivity-core-vX.Y.Z` | CI checks the tag; the crate is published with `cargo publish -p connectivity-core` |
| R, `connectivity` | `r-vX.Y.Z` | Tag only; the package is submitted to CRAN separately |
| Eco-Connectivity Studio | `studio-vX.Y.Z` | CI builds the installers and creates a draft GitHub Release; publish it without setting it as the latest release |

Python and Studio releases appear under GitHub Releases; the latest release is always the Python package's. The Python version is set in `python/Cargo.toml` and the Studio version in `studio/Cargo.toml`. Changes are listed in [python/NEWS.md](python/NEWS.md), [crates/connectivity-core/CHANGELOG.md](crates/connectivity-core/CHANGELOG.md), [r/connectivity/NEWS.md](r/connectivity/NEWS.md) and [studio/NEWS.md](studio/NEWS.md).

## Citation
To cite `connectivity` in publications and reports, please use:

Valavi, R., Mokany, K., Ware, C., Vickers, M., Giljohann, K. M., & Ferrier, S. (2026). **A scalable multi-resolution framework for connectivity-based biodiversity indicators**. *EcoEvoRxiv*. [https://doi.org/10.32942/X2S68V](https://doi.org/10.32942/X2S68V)
