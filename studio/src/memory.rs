//! Pre-run estimate of peak memory, compared with the RAM the system reports as free.
//! The model follows `run`, for the whole raster or its largest tile, the allocations of
//! `connectivity-core` 0.1.0 and the gap test that 0.3.0 adds for NoData crossing, and terrio's
//! cache of decoded chunks.

use crate::geo_io::{Grid, open_raster};
use crate::polygons::is_polygon_file;
use crate::spec::{Indicator, RunSpec, Tiling};
use crate::tiles::{self, Tile};
use anyhow::Result;
use std::path::Path;

/// The core's shared budget for distance tables and window templates.
const CORE_CACHE: f64 = (128 << 20) as f64;
/// Approximate per-node bytes of one thread's node, graph and routing scratch, before
/// 4 bytes per BERI scenario.
const NODE_BYTES: f64 = 512.0;
/// Executable, libraries, allocator and thread stacks; about 40 MB measured in the CLI.
const PROCESS: f64 = (64 << 20) as f64;
/// Bytes per cell of the NoData crossing's gap test: boolean land, cover and opening grids, and
/// the f64 and f32 distances of two distance transforms that can coexist.
const GAP_TEST_BYTES: f64 = 28.0;
/// Allocator rounding and decoder temporaries the arrays below leave out. Measured peaks of
/// upsampled Tasmania BERI runs were within 2% of the model at 2 GB.
const SLACK: f64 = 1.05;
/// Tiles a side that a suggested layout may have.
const SUGGESTED_TILES: usize = 16;
/// Share of free memory a suggested layout may need, leaving room for balanced tiles, which
/// vary in size, and for other programs.
const SUGGESTED_SHARE: f64 = 0.75;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MemoryCheck {
    /// Estimated peak bytes of the run.
    pub needed: u64,
    /// RAM the system reports as free, when it reports any.
    pub available: Option<u64>,
}

impl MemoryCheck {
    pub fn exceeds_available(&self) -> bool {
        self.available.is_some_and(|free| self.needed > free)
    }

    /// The estimate alone, such as "≈2.1 GB".
    pub fn needed_text(&self) -> String {
        format!("≈{}", gigabytes(self.needed))
    }

    /// One line for the status bar or terminal, phrased as a warning when the run may not fit.
    pub fn summary(&self) -> String {
        let needed = gigabytes(self.needed);
        match self.available {
            Some(free) if self.needed > free => format!(
                "May need ≈{needed} of memory but only {} is free; the run may swap heavily or be stopped",
                gigabytes(free)
            ),
            Some(free) => format!(
                "Estimated peak memory ≈{needed} of {} free",
                gigabytes(free)
            ),
            None => format!("Estimated peak memory ≈{needed}"),
        }
    }
}

/// Estimate the run's peak memory from raster headers only; nothing is decoded.
/// Errors are those `run` would report when opening the same inputs.
///
/// A tiled run is estimated from equal tiles, since balancing needs a full read of the habitat
/// raster; balanced tiles over sparse areas are larger than that.
pub fn check_memory(spec: &RunSpec) -> Result<MemoryCheck> {
    let headers = Headers::read(spec)?;
    let needed = match spec.tiling {
        None => whole_peak(spec, &headers),
        Some(tiling) => {
            let tiles = tiles::uniform(&headers.grid, tiling.rows, tiling.cols, max_level(spec))?;
            tiled_peak(spec, &headers, &tiles)
        }
    };
    Ok(MemoryCheck {
        needed: needed as u64,
        available: available_memory(),
    })
}

/// The estimate for the balanced `tiles` a tiled run has planned.
pub(crate) fn check_tiles(spec: &RunSpec, tiles: &[Tile]) -> Result<MemoryCheck> {
    let headers = Headers::read(spec)?;
    Ok(MemoryCheck {
        needed: tiled_peak(spec, &headers, tiles) as u64,
        available: available_memory(),
    })
}

/// The fewest equal tiles, up to `SUGGESTED_TILES` a side, whose estimate fits in
/// `SUGGESTED_SHARE` of free memory, preferring tiles nearest to square for the least context;
/// `None` when free memory is unknown or no such layout fits.
pub fn suggest_tiling(spec: &RunSpec) -> Result<Option<(Tiling, MemoryCheck)>> {
    let Some(free) = available_memory() else {
        return Ok(None);
    };
    let headers = Headers::read(spec)?;
    let grid = &headers.grid;
    let level = max_level(spec);
    let (block_rows, block_cols) = (grid.height.div_ceil(level), grid.width.div_ceil(level));
    // How far a layout's tiles are from square, as a log ratio of their sides
    let skew = |&(rows, cols): &(usize, usize)| {
        let ratio = (grid.height as f64 / rows as f64) / (grid.width as f64 / cols as f64);
        ratio.ln().abs()
    };
    let mut layouts: Vec<(usize, usize)> = (1..=SUGGESTED_TILES.min(block_rows))
        .flat_map(|rows| (1..=SUGGESTED_TILES.min(block_cols)).map(move |cols| (rows, cols)))
        .filter(|&(rows, cols)| rows * cols > 1)
        .collect();
    layouts.sort_by(|a, b| {
        (a.0 * a.1)
            .cmp(&(b.0 * b.1))
            .then(skew(a).total_cmp(&skew(b)))
    });
    for (rows, cols) in layouts {
        let tiles = tiles::uniform(grid, rows, cols, level)?;
        let needed = tiled_peak(spec, &headers, &tiles);
        if needed <= SUGGESTED_SHARE * free as f64 {
            let check = MemoryCheck {
                needed: needed as u64,
                available: Some(free),
            };
            return Ok(Some((Tiling { rows, cols }, check)));
        }
    }
    Ok(None)
}

/// Free RAM as the system's own monitor reports it. Total minus used matches Activity Monitor
/// on macOS, where sysinfo's `available_memory` also counts other processes' active pages, and
/// equals the available figure on Linux and Windows.
fn available_memory() -> Option<u64> {
    let mut system = sysinfo::System::new();
    system.refresh_memory();
    let total = system.total_memory();
    (total > 0).then(|| total.saturating_sub(system.used_memory()))
}

fn max_level(spec: &RunSpec) -> usize {
    *spec.levels.last().unwrap_or(&1)
}

/// The habitat grid and, for each input, its band count and decoded bytes per sample.
struct Headers {
    grid: Grid,
    habitat: f64,
    protected_areas: Option<ProtectedAreas>,
    climates: Vec<(f64, f64)>,
    resistance: Option<f64>,
}

impl Headers {
    fn read(spec: &RunSpec) -> Result<Self> {
        let (habitat, grid) = open_raster(&spec.habitat)?;
        let mut protected_areas = None;
        if spec.indicator == Indicator::Parc
            && let Some(path) = &spec.protected_areas
        {
            protected_areas = Some(if is_polygon_file(path) {
                ProtectedAreas::Polygons
            } else {
                ProtectedAreas::Raster {
                    sample: layout(path)?.1,
                }
            });
        }
        let mut climates = Vec::new();
        if spec.indicator == Indicator::Beri {
            for path in spec.current_climate.iter().chain(&spec.future_climates) {
                climates.push(layout(path)?);
            }
        }
        let resistance = match &spec.resistance {
            Some(path) => Some(layout(path)?.1),
            None => None,
        };
        Ok(Self {
            grid,
            habitat: habitat.data_type().size_bytes() as f64,
            protected_areas,
            climates,
            resistance,
        })
    }
}

/// How protected areas enter a window.
#[derive(Clone, Copy)]
enum ProtectedAreas {
    /// Decoded like the other rasters, `sample` bytes a value.
    Raster { sample: f64 },
    /// Covered straight into float32 values. The polygons themselves, held from the start of
    /// the run, are left out: their size depends on their vertices, which headers do not give.
    Polygons,
}

/// Band count and decoded bytes per sample.
fn layout(path: &Path) -> Result<(f64, f64)> {
    let (reader, _) = open_raster(path)?;
    Ok((
        reader.band_count() as f64,
        reader.data_type().size_bytes() as f64,
    ))
}

/// Bytes terrio keeps of the inputs' decoded chunks while they are open: its cache's size
/// (64 MiB unless `TERRIO_CACHEMAX` or `GDAL_CACHEMAX` sets another), or the inputs' decoded
/// bytes when they are smaller.
fn chunk_cache(headers: &Headers) -> f64 {
    let grid = &headers.grid;
    let protected_areas = match headers.protected_areas {
        Some(ProtectedAreas::Raster { sample }) => sample,
        Some(ProtectedAreas::Polygons) | None => 0.0,
    };
    let per_cell = headers.habitat
        + protected_areas
        + headers
            .climates
            .iter()
            .map(|(bands, sample)| bands * sample)
            .sum::<f64>()
        + headers.resistance.unwrap_or(0.0);
    let inputs = per_cell * grid.width as f64 * grid.height as f64;
    (terrio::block_cache::max_bytes() as f64).min(inputs)
}

/// Peak bytes of a whole-raster run, in floating point so that no input size can overflow.
fn whole_peak(spec: &RunSpec, headers: &Headers) -> f64 {
    let grid = &headers.grid;
    let window = window_peak(spec, headers, grid.height as f64, grid.width as f64);
    (window + chunk_cache(headers) + PROCESS) * SLACK
}

/// Peak bytes of a run over `tiles`: its largest read window, plus the values a tile row holds
/// until it is written.
fn tiled_peak(spec: &RunSpec, headers: &Headers, tiles: &[Tile]) -> f64 {
    let grid = &headers.grid;
    let context = tiles::context(grid, max_level(spec), spec.outer_window, spec.crossing);
    let read = tiles
        .iter()
        .map(|tile| tile.read_window(grid, max_level(spec), context))
        .max_by_key(|read| read.width * read.height)
        .expect("at least one tile");
    let core = tiles
        .iter()
        .map(|t| t.rows.len() * t.cols.len())
        .max()
        .unwrap_or(0);
    let band_rows = tiles.iter().map(|t| t.rows.len()).max().unwrap_or(0);
    // A tile's cropped values join its tile row's band, which waits in memory until written
    let held = 4.0 * (core as f64 + band_rows as f64 * grid.width as f64);
    let window = window_peak(spec, headers, read.height as f64, read.width as f64);
    (window + held + chunk_cache(headers) + PROCESS) * SLACK
}

/// Peak bytes of computing a window of `rows` by `cols` cells, besides the process itself.
fn window_peak(spec: &RunSpec, headers: &Headers, rows: f64, cols: f64) -> f64 {
    let cells = rows * cols;
    // Reading holds the decoded window, its validity mask and the float32 copy together
    let read = |bands: f64, sample: f64| cells * (bands * (sample + 4.0) + 1.0);

    let mut peak = read(1.0, headers.habitat);
    let mut resident = 4.0 * cells; // condition
    // Inputs the core resamples to every level: condition and cell weights, then optional ones
    let mut layers = 2.0;
    let mut scenarios = 0.0;
    if spec.indicator == Indicator::Parc {
        match headers.protected_areas {
            Some(ProtectedAreas::Raster { sample }) => {
                peak = peak.max(resident + read(1.0, sample));
                resident += 4.0 * cells;
            }
            Some(ProtectedAreas::Polygons) => resident += 4.0 * cells,
            None => {}
        }
        if spec.pa_to_pa {
            layers += 1.0;
        }
    }
    resident += cells; // mask
    if spec.indicator == Indicator::Beri {
        for &(bands, sample) in &headers.climates {
            peak = peak.max(resident + read(bands, sample));
            resident += 4.0 * cells * bands;
            layers += bands;
            scenarios += 1.0;
        }
    }
    if let Some(sample) = headers.resistance {
        // The float32 resistance values and the traversal built from them coexist
        peak = peak.max(resident + read(1.0, sample).max(8.0 * cells));
        resident += 4.0 * cells;
        layers += 1.0;
    }

    // Level 1 of each resampled input is a full copy; coarser levels add about a third more
    let level_cells: f64 = spec
        .levels
        .iter()
        .map(|&level| (rows / level as f64).ceil() * (cols / level as f64).ceil())
        .sum();
    // Each thread's scratch covers every level's search box, whose side is about twice the
    // level's window: the outer window at the last level, the local window below it
    let nodes: f64 = spec
        .levels
        .iter()
        .enumerate()
        .map(|(l, &level)| {
            let window = if l + 1 == spec.levels.len() {
                spec.outer_window
            } else {
                spec.window_size
            };
            let side = 2.0 * window as f64 + 2.0;
            let grid = (rows / level as f64).ceil() * (cols / level as f64).ceil();
            (side * side).min(grid)
        })
        .sum();
    // The gap test runs on the window set in a NoData border more than half the width deep
    let gap_test = match spec.crossing {
        Some(crossing) if crossing.width > 0.0 => {
            let half = 0.5 * f64::from(crossing.width) / tiles::narrowest_cell_km(&headers.grid);
            let border = 2.0 * (half.ceil() + 1.0);
            GAP_TEST_BYTES * (rows + border) * (cols + border)
        }
        _ => 0.0,
    };
    let threads = spec.threads.unwrap_or_else(rayon::current_num_threads) as f64;
    let core = 4.0 * level_cells * layers
        + gap_test
        + 4.0 * cells // output
        + CORE_CACHE
        + threads * nodes * (NODE_BYTES + 4.0 * scenarios);
    peak.max(resident + core)
}

/// Binary gigabytes, labelled GB as macOS and Windows show memory.
fn gigabytes(bytes: u64) -> String {
    let gb = bytes as f64 / (1u64 << 30) as f64;
    if gb < 1.0 {
        format!("{:.0} MB", bytes as f64 / (1u64 << 20) as f64)
    } else if gb < 10.0 {
        format!("{gb:.1} GB")
    } else {
        format!("{gb:.0} GB")
    }
}
