//! Pre-run estimate of peak memory, compared with the RAM the system reports as free.
//! The model follows the whole-raster `run` and the allocations of `connectivity-core` 0.1.0.

use crate::geo_io::open_raster;
use crate::spec::{Indicator, RunSpec};
use anyhow::Result;
use std::path::Path;

/// The core's shared budget for distance tables and window templates.
const CORE_CACHE: f64 = (128 << 20) as f64;
/// Approximate per-node bytes of one thread's node, graph and routing scratch, before
/// 4 bytes per BERI scenario.
const NODE_BYTES: f64 = 512.0;
/// Executable, libraries, allocator and thread stacks; about 40 MB measured in the CLI.
const PROCESS: f64 = (64 << 20) as f64;
/// Allocator rounding and decoder temporaries the arrays below leave out. Measured peaks of
/// upsampled Tasmania BERI runs were within 2% of the model at 2 GB.
const SLACK: f64 = 1.05;

#[derive(Clone, Copy, Debug)]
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
pub fn check_memory(spec: &RunSpec) -> Result<MemoryCheck> {
    Ok(MemoryCheck {
        needed: estimate_peak(spec)? as u64,
        available: available_memory(),
    })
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

/// Band count and decoded bytes per sample.
fn layout(path: &Path) -> Result<(f64, f64)> {
    let (reader, _) = open_raster(path)?;
    Ok((
        reader.band_count() as f64,
        reader.data_type().size_bytes() as f64,
    ))
}

/// Peak bytes, in floating point so that no input size can overflow the sum.
fn estimate_peak(spec: &RunSpec) -> Result<f64> {
    let (habitat, grid) = open_raster(&spec.habitat)?;
    let (rows, cols) = (grid.height as f64, grid.width as f64);
    let cells = rows * cols;
    // Reading holds the decoded window, its validity mask and the float32 copy together
    let read = |bands: f64, sample: f64| cells * (bands * (sample + 4.0) + 1.0);

    let mut peak = read(1.0, habitat.data_type().size_bytes() as f64);
    let mut resident = 4.0 * cells; // condition
    // Inputs the core resamples to every level: condition and cell weights, then optional ones
    let mut layers = 2.0;
    let mut scenarios = 0.0;
    if spec.indicator == Indicator::Parc {
        if let Some(path) = &spec.protected_areas {
            let (_, sample) = layout(path)?;
            peak = peak.max(resident + read(1.0, sample));
            resident += 4.0 * cells;
        }
        if spec.pa_to_pa {
            layers += 1.0;
        }
    }
    resident += cells; // mask
    if spec.indicator == Indicator::Beri {
        for path in spec.current_climate.iter().chain(&spec.future_climates) {
            let (bands, sample) = layout(path)?;
            peak = peak.max(resident + read(bands, sample));
            resident += 4.0 * cells * bands;
            layers += bands;
            scenarios += 1.0;
        }
    }
    if let Some(path) = &spec.resistance {
        let (_, sample) = layout(path)?;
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
    let threads = spec.threads.unwrap_or_else(rayon::current_num_threads) as f64;
    let core = 4.0 * level_cells * layers
        + 4.0 * cells // output
        + CORE_CACHE
        + threads * nodes * (NODE_BYTES + 4.0 * scenarios);
    Ok((peak.max(resident + core) + PROCESS) * SLACK)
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
