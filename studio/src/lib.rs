//! Raster preparation and application orchestration for Eco-Connectivity.
//! The numerical engine is the published `connectivity-core` crate.

mod geo_io;
mod spec;

pub use spec::{HabitatOutput, Indicator, RunSpec};

use anyhow::{Result, bail, ensure};
use connectivity_core::ndarray::Array2;
use connectivity_core::{Config, Inputs, connectivity, level_transforms};
use geo_io::{
    matching_grid, open_raster, open_single_band, read_f32, read_multiband_f32, write_output,
};
use rayon::ThreadPoolBuilder;
use std::path::Path;

/// Approximate one-sided search reach along the raster's east-west and north-south axes.
/// Geographic distances are evaluated at the raster centre, so they may vary elsewhere.
pub fn approximate_radius_reach_km(
    habitat_path: &Path,
    max_level: usize,
    outer_window: i32,
) -> Result<(f64, f64)> {
    ensure!(
        max_level > 0 && outer_window > 0,
        "Levels and outer window must be positive"
    );
    let (east_west_cell, north_south_cell) = geo_io::cell_size_km_at_center(habitat_path)?;
    let factor = max_level as f64 * outer_window as f64;
    let reaches = (east_west_cell * factor, north_south_cell * factor);
    ensure!(
        reaches.0.is_finite() && reaches.1.is_finite(),
        "Search reach is too large to display"
    );
    Ok(reaches)
}

/// Run a whole-raster Connected Habitat, PARC, or BERI workflow.
/// Large-raster tiling will share this boundary.
pub fn run(spec: &RunSpec) -> Result<()> {
    spec.validate()?;
    let (mut habitat, grid) = open_single_band(&spec.habitat)?;
    let cells = grid
        .width
        .checked_mul(grid.height)
        .ok_or_else(|| anyhow::anyhow!("Raster dimensions overflow"))?;
    ensure!(
        cells <= 25_000_000,
        "This first implementation supports at most 25 million cells; tiled processing is next"
    );
    let mut condition = read_f32(&mut habitat, spec.habitat_scale)?;
    for &value in condition.iter().filter(|v| v.is_finite()) {
        ensure!(
            (0.0..=1.0).contains(&value),
            "Habitat values must be in [0,1] after scaling"
        );
    }
    let mut protected = None;
    if spec.indicator == Indicator::Parc {
        let path = spec.protected_areas.as_ref().expect("validated PA path");
        let (mut reader, pa_grid) = open_single_band(path)?;
        matching_grid("Protected areas", &grid, &pa_grid)?;
        let pa = read_f32(&mut reader, spec.protected_areas_scale)?;
        for &value in pa.iter().filter(|v| v.is_finite()) {
            ensure!(
                (0.0..=1.0).contains(&value),
                "Protected-area proportions must be in [0,1] after scaling"
            );
        }
        condition.zip_mut_with(&pa, |c, p| {
            *c = if c.is_nan() || p.is_nan() {
                f32::NAN
            } else {
                c.max(*p)
            };
        });
        protected = Some(pa);
    }
    let mask = Array2::from_shape_fn(condition.dim(), |index| {
        let missing = !condition[index].is_finite();
        missing
            || protected
                .as_ref()
                .is_some_and(|pa| !pa[index].is_finite() || pa[index] <= 0.0)
    });
    if mask.iter().all(|v| *v) {
        bail!("Habitat raster has no valid cells");
    }

    let mut transgrids = Vec::new();
    if spec.indicator == Indicator::Beri {
        let paths = std::iter::once(
            spec.current_climate
                .as_ref()
                .expect("validated climate path"),
        )
        .chain(spec.future_climates.iter());
        let mut expected_bands = None;
        for path in paths {
            let (mut reader, climate_grid) = open_raster(path)?;
            matching_grid("Climate", &grid, &climate_grid)?;
            let bands = reader.band_count();
            ensure!(
                bands <= 64,
                "Climate raster has too many bands for this whole-raster implementation"
            );
            if let Some(expected) = expected_bands {
                ensure!(
                    bands == expected,
                    "Climate scenarios must have the same number of bands"
                );
            }
            expected_bands = Some(bands);
            let total_samples = cells
                .checked_mul(bands)
                .and_then(|n| n.checked_mul(spec.future_climates.len() + 1))
                .ok_or_else(|| anyhow::anyhow!("Climate raster size overflows"))?;
            ensure!(
                total_samples <= 25_000_000,
                "Climate scenarios exceed this first implementation's memory limit; tiled processing is next"
            );
            transgrids.push(read_multiband_f32(&mut reader)?);
        }
    }

    let traversal = if let Some(path) = &spec.resistance {
        let (mut resistance, resistance_grid) = open_single_band(path)?;
        matching_grid("Resistance", &grid, &resistance_grid)?;
        let values = read_f32(&mut resistance, spec.resistance_scale)?;
        let mut fallback = 0usize;
        let result = Array2::from_shape_fn(condition.dim(), |(row, col)| {
            let habitat = condition[[row, col]];
            if !habitat.is_finite() {
                return f32::NAN;
            }
            let resistance = values[[row, col]];
            if resistance.is_finite() {
                (1.0 - resistance).clamp(0.0, 1.0)
            } else {
                fallback += 1;
                habitat
            }
        });
        if fallback > 0 {
            eprintln!(
                "Warning: {fallback} cells lack resistance; using habitat condition for traversal there"
            );
        }
        Some(result)
    } else {
        None
    };

    let gt = grid.transform;
    let base = (gt[1], gt[2], gt[0], gt[4], gt[5], gt[3]);
    let transforms = level_transforms(base, &spec.levels, (0, 0));
    let inputs = Inputs {
        condition: &condition,
        mask: &mask,
        traversal: traversal.as_ref(),
        transgrids: (!transgrids.is_empty()).then_some(transgrids.as_slice()),
        transforms: &transforms,
    };
    let config = Config {
        levels: &spec.levels,
        lambdas: &spec.lambdas_km,
        is_geo: grid.is_geo,
        max_cost: spec.max_cost,
        window_size: spec.window_size,
        outer_window: spec.outer_window,
        offsets: (0, 0),
        window_mode: spec.window_mode,
        pa_to_pa: spec.pa_to_pa && spec.indicator == Indicator::Parc,
    };
    let pool = ThreadPoolBuilder::new()
        .num_threads(spec.threads.unwrap_or_else(rayon::current_num_threads))
        .build()?;
    let mut result = pool.install(|| connectivity(&inputs, &config))?;
    if spec.indicator == Indicator::ConnectedHabitat {
        match spec.habitat_output {
            HabitatOutput::Connectedness => {}
            HabitatOutput::ConditionTimesConnectedness => {
                result.zip_mut_with(&condition, |out, habitat| *out *= *habitat);
            }
            HabitatOutput::SquareRoot => {
                result.zip_mut_with(&condition, |out, habitat| *out = (*out * *habitat).sqrt());
            }
        }
    }
    write_output(&spec.output, &grid, result)
}
