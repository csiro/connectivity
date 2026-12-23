//! Raster preparation and application orchestration for Eco-Connectivity Studio.
//! The numerical engine is the published `connectivity-core` crate.

mod geo_io;
mod memory;
mod polygons;
mod runlog;
mod spec;
mod tiles;

pub use memory::{MemoryCheck, check_memory, suggest_tiling};
pub use polygons::{POLYGON_EXTENSIONS, is_polygon_file};
pub use runlog::{
    HABITAT_OUTPUTS, LOG_FORMAT, NODATA_CROSSINGS, RunLog, WINDOW_MODES, format_run_log,
    is_run_log, log_path, parse_run_log, read_run_log, write_run_log,
};
pub use spec::{DEFAULT_CROSSING, HabitatOutput, Indicator, RunSpec, Tiling};

use anyhow::{Context, Result, bail, ensure};
use connectivity_core::ndarray::{Array2, s};
use connectivity_core::{Config, Crossing, Inputs, connectivity, level_transforms};
use geo_io::{
    BandReader, Grid, OutputWriter, matching_grid, open_band, open_raster, open_single_band,
    read_multiband_f32,
};
use polygons::Coverage;
use rayon::{ThreadPool, ThreadPoolBuilder};
use std::path::Path;
use terrio::{LazyRaster, Window};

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

/// The bands of the raster at `path`, in order, each with its description when the file gives
/// one, from its header.
pub fn band_names(path: &Path) -> Result<Vec<Option<String>>> {
    let (reader, _) = open_raster(path)?;
    let metadata = reader.band_metadata();
    Ok((0..reader.band_count())
        .map(|index| {
            metadata
                .get(index)
                .and_then(|band| band.description.clone())
                .filter(|description| !description.trim().is_empty())
        })
        .collect())
}

/// Context and read cost of a tile layout, from the habitat raster's header. Equal tiles stand
/// in for balanced ones, whose context is the same.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TilePreview {
    /// The most base pixels a tile reads beyond its edge.
    pub context_px: usize,
    /// Of those, the base pixels read for the NoData crossing's gap test, beyond the windows'
    /// reach; 0 without a crossing mode.
    pub crossing_px: usize,
    /// That context in kilometres east–west and north–south, at the raster centre.
    pub context_km: (f64, f64),
    /// Cells read per cell computed, over all tiles.
    pub read_ratio: f64,
}

/// Preview `tiling` on the habitat raster for windows reaching `outer_window` cells at
/// `max_level`, with the NoData `crossing` of the run. Fails when the raster has too few blocks
/// of `max_level` pixels for the layout.
pub fn preview_tiles(
    habitat: &Path,
    tiling: Tiling,
    max_level: usize,
    outer_window: i32,
    crossing: Option<Crossing>,
) -> Result<TilePreview> {
    let (_, grid) = open_raster(habitat)?;
    let tiles = tiles::uniform(&grid, tiling.rows, tiling.cols, max_level)?;
    let context = tiles::context(&grid, max_level, outer_window, crossing);
    let crossing_px = tiles::crossing_pad(&grid, crossing, max_level) as usize * max_level;
    let (mut rows, mut cols, mut read_cells) = (0, 0, 0.0);
    for tile in &tiles {
        let read = tile.read_window(&grid, max_level, context);
        rows = rows
            .max(tile.rows.start - read.y)
            .max(read.y + read.height - tile.rows.end);
        cols = cols
            .max(tile.cols.start - read.x)
            .max(read.x + read.width - tile.cols.end);
        read_cells += read.width as f64 * read.height as f64;
    }
    let (east_west, north_south) = geo_io::cell_size_km_at_center(habitat)?;
    Ok(TilePreview {
        context_px: rows.max(cols),
        crossing_px,
        context_km: (cols as f64 * east_west, rows as f64 * north_south),
        read_ratio: read_cells / (grid.width as f64 * grid.height as f64),
    })
}

/// How far a run has got. Whole-raster runs report only the reading of protected-area polygons.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Progress {
    /// Reading the protected-area polygons and unioning those that reach the habitat raster.
    ReadingPolygons,
    /// `features` polygon features reach the habitat raster, read from the first of the file's
    /// `layers` layers.
    PolygonsRead { features: usize, layers: usize },
    /// Counting valid habitat cells to balance the tiles.
    Planning,
    /// The run has `tiles` balanced tiles; `memory` estimates the run's peak with the largest.
    Planned { tiles: usize, memory: MemoryCheck },
    /// `done` of `total` tiles are computed.
    Tiles { done: usize, total: usize },
}

/// Run a Connected Habitat, PARC, or BERI workflow over the whole raster, or tile by tile.
pub fn run(spec: &RunSpec) -> Result<()> {
    run_with_progress(spec, |_| {})
}

/// [`run`], calling `progress` as a tiled run moves from planning through its tiles.
///
/// A tiled run computes one balanced tile at a time, reading each with the context its
/// windows reach, and appends each completed row of tiles to the output, so only that row's
/// values wait in memory. The values match a whole-raster run's, apart from rare cells that
/// differ in the last bit of their float32 value.
pub fn run_with_progress(spec: &RunSpec, progress: impl FnMut(Progress)) -> Result<()> {
    for warning in run_with_warnings(spec, progress)? {
        eprintln!("Warning: {warning}");
    }
    Ok(())
}

/// As [`run_with_progress`], returning resistance warnings for display in the window.
pub fn run_with_warnings(
    spec: &RunSpec,
    mut progress: impl FnMut(Progress),
) -> Result<Vec<String>> {
    spec.validate()?;
    let mut sources = Sources::open(spec, &mut progress)?;
    let grid = sources.grid.clone();
    let pool = ThreadPoolBuilder::new()
        .num_threads(spec.threads.unwrap_or_else(rayon::current_num_threads))
        .build()?;
    let mut counts = ResistanceCounts::default();
    let Some(tiling) = spec.tiling else {
        let window = Window::full(grid.width, grid.height);
        let values = compute(spec, &mut sources, &pool, window, window, &mut counts)?
            .context("Habitat raster has no valid cells")?;
        let mut output = OutputWriter::create(&spec.output, &grid)?;
        output.write(values.as_slice().expect("standard layout"))?;
        output.finish()?;
        return Ok(counts.warnings());
    };

    progress(Progress::Planning);
    let max_level = *spec.levels.last().expect("validated levels");
    let tiles = tiles::balanced(
        &mut sources.habitat,
        &grid,
        tiling.rows,
        tiling.cols,
        max_level,
        spec.habitat_scale,
    )?;
    let total = tiles.len();
    progress(Progress::Planned {
        tiles: total,
        memory: memory::check_tiles(spec, &tiles)?,
    });
    let mut output = OutputWriter::create(&spec.output, &grid)?;
    let (mut done, mut computed) = (0, false);
    let context = tiles::context(&grid, max_level, spec.outer_window, spec.crossing);
    // Balanced tile rows span the full width, so each one completes a band of output rows
    for row in tiles.chunk_by(|a, b| a.rows == b.rows) {
        let mut band = Array2::from_elem((row[0].rows.len(), grid.width), f32::NAN);
        for tile in row {
            let read = tile.read_window(&grid, max_level, context);
            let result = compute(spec, &mut sources, &pool, read, tile.core(), &mut counts)
                .with_context(|| format!("Tile {} of {total}", done + 1))?;
            if let Some(values) = result {
                band.slice_mut(s![.., tile.cols.clone()]).assign(&values);
                computed = true;
            }
            done += 1;
            progress(Progress::Tiles { done, total });
        }
        output.write(band.as_slice().expect("standard layout"))?;
    }
    if !computed {
        bail!("Habitat raster has no valid cells");
    }
    output.finish()?;
    Ok(counts.warnings())
}

/// The run's inputs, open and checked against the habitat grid.
struct Sources {
    grid: Grid,
    habitat: BandReader,
    protected_areas: Option<ProtectedAreas>,
    climates: Vec<LazyRaster>,
    resistance: Option<BandReader>,
}

/// Protected areas as a raster of proportions, or as polygons whose cell coverage gives them.
enum ProtectedAreas {
    Raster(BandReader),
    Polygons(Coverage),
}

impl Sources {
    fn open(spec: &RunSpec, progress: &mut impl FnMut(Progress)) -> Result<Self> {
        let (habitat, grid) = open_band(&spec.habitat, spec.band)?;
        // Memory is bounded only by the machine; the core indexes rows and columns as i32.
        ensure!(
            i32::try_from(grid.width).is_ok() && i32::try_from(grid.height).is_ok(),
            "Raster rows and columns must each be below 2^31"
        );
        let mut protected_areas = None;
        if spec.indicator == Indicator::Parc {
            let path = spec.protected_areas.as_ref().expect("validated PA path");
            protected_areas = Some(if polygons::is_polygon_file(path) {
                progress(Progress::ReadingPolygons);
                let coverage = Coverage::load(path, &grid)?;
                progress(Progress::PolygonsRead {
                    features: coverage.features,
                    layers: coverage.layers,
                });
                if coverage.layers > 1 {
                    eprintln!(
                        "Warning: {} has {} layers; protected areas were read from the first",
                        path.display(),
                        coverage.layers
                    );
                }
                ProtectedAreas::Polygons(coverage)
            } else {
                let (reader, pa_grid) = open_single_band(path)?;
                matching_grid("Protected areas", &grid, &pa_grid)?;
                ProtectedAreas::Raster(reader)
            });
        }
        let mut climates = Vec::new();
        if spec.indicator == Indicator::Beri {
            let paths = std::iter::once(
                spec.current_climate
                    .as_ref()
                    .expect("validated climate path"),
            )
            .chain(spec.future_climates.iter());
            for path in paths {
                let (reader, climate_grid) = open_raster(path)?;
                matching_grid("Climate", &grid, &climate_grid)?;
                ensure!(
                    climates
                        .first()
                        .is_none_or(|first: &LazyRaster| first.band_count() == reader.band_count()),
                    "Climate scenarios must have the same number of bands"
                );
                climates.push(reader);
            }
        }
        let mut resistance = None;
        if let Some(path) = &spec.resistance {
            let (reader, resistance_grid) = open_single_band(path)?;
            matching_grid("Resistance", &grid, &resistance_grid)?;
            resistance = Some(reader);
        }
        Ok(Self {
            grid,
            habitat,
            protected_areas,
            climates,
            resistance,
        })
    }
}

/// Values of the `core` cells, computed from inputs read over `read`, which contains `core`
/// and gives its cells their context. Count resistance warnings only in the core.
fn compute(
    spec: &RunSpec,
    sources: &mut Sources,
    pool: &ThreadPool,
    read: Window,
    core: Window,
    counts: &mut ResistanceCounts,
) -> Result<Option<Array2<f32>>> {
    let mut condition = sources.habitat.read(read, spec.habitat_scale)?;
    for &value in condition.iter().filter(|v| v.is_finite()) {
        ensure!(
            (0.0..=1.0).contains(&value),
            "Habitat values must be in [0,1] after scaling"
        );
    }
    let mut protected = None;
    if let Some(source) = &mut sources.protected_areas {
        let pa = match source {
            ProtectedAreas::Raster(reader) => reader.read(read, spec.protected_areas_scale)?,
            // Coverage is a proportion already, so it is not scaled
            ProtectedAreas::Polygons(coverage) => pool.install(|| coverage.read(read)),
        };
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

    let (top, left) = (core.y - read.y, core.x - read.x);
    let inner = s![top..top + core.height, left..left + core.width];
    let in_core = |(row, col): (usize, usize)| {
        (top..top + core.height).contains(&row) && (left..left + core.width).contains(&col)
    };
    // Masked cells are not computed but still serve as destinations and paths. With pa_to_pa
    // the core also reads the mask as protected-area membership, so the context keeps it, as
    // in Python, and its protected cells are computed too.
    let pa_to_pa = spec.pa_to_pa && spec.indicator == Indicator::Parc;
    let mask = Array2::from_shape_fn(condition.dim(), |index| {
        let missing = !condition[index].is_finite();
        missing
            || protected
                .as_ref()
                .is_some_and(|pa| !pa[index].is_finite() || pa[index] <= 0.0)
            || (!pa_to_pa && !in_core(index))
    });
    let empty = mask.slice(inner).iter().all(|v| *v);
    if empty
        && (sources.resistance.is_none() || !condition.slice(inner).iter().any(|v| v.is_finite()))
    {
        return Ok(None);
    }

    // Even a tile without protected focal cells can supply traversal to adjacent tiles.
    let traversal = if let Some(reader) = &mut sources.resistance {
        let mut values = reader.read_resistance(read)?;
        for (index, value) in values.indexed_iter_mut() {
            let habitat = condition[index];
            if !habitat.is_finite() {
                *value = f32::NAN;
                continue;
            }
            let resistance = *value / spec.resistance_scale;
            if resistance.is_nan() {
                counts.missing += usize::from(in_core(index));
                *value = habitat;
            } else {
                const ROUNDING: f32 = 1e-6;
                ensure!(
                    resistance >= -ROUNDING,
                    "Resistance values must not be negative. Found {resistance} after scaling"
                );
                if resistance.is_finite() && resistance > 1.0 + ROUNDING {
                    counts.high += usize::from(in_core(index));
                }
                // Positive infinity has the same finite cost as resistance 1.
                *value = (1.0 - resistance).clamp(0.0, 1.0);
            }
        }
        Some(values)
    } else {
        None
    };
    if empty {
        return Ok(None);
    }

    let transgrids = sources
        .climates
        .iter_mut()
        .map(|reader| read_multiband_f32(reader, read))
        .collect::<Result<Vec<_>>>()?;

    let gt = sources.grid.transform;
    let base = (gt[1], gt[2], gt[0], gt[4], gt[5], gt[3]);
    let offsets = (read.y, read.x);
    let transforms = level_transforms(base, &spec.levels, offsets);
    let inputs = Inputs {
        condition: &condition,
        mask: &mask,
        traversal: traversal.as_ref(),
        transgrids: (!transgrids.is_empty()).then_some(transgrids.as_slice()),
        transforms: &transforms,
    };
    // Settings that later core versions add keep their defaults, which change no results
    #[allow(clippy::needless_update)]
    let config = Config {
        levels: &spec.levels,
        lambdas: &spec.lambdas_km,
        is_geo: sources.grid.is_geo,
        max_cost: spec.max_cost,
        window_size: spec.window_size,
        outer_window: spec.outer_window,
        offsets,
        window_mode: spec.window_mode,
        pa_to_pa,
        crossing: spec.crossing,
        ..Config::default()
    };
    let result = pool.install(|| connectivity(&inputs, &config))?;
    let mut result = if read == core {
        result
    } else {
        result.slice(inner).to_owned()
    };
    if spec.indicator == Indicator::ConnectedHabitat {
        let condition = condition.slice(inner);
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
    Ok(Some(result))
}

#[derive(Default)]
struct ResistanceCounts {
    high: usize,
    missing: usize,
}

impl ResistanceCounts {
    fn warnings(&self) -> Vec<String> {
        let mut messages = Vec::new();
        if self.high > 0 {
            messages.push(format!(
                "{} cell(s) have resistance above 1, capped at 1. Check the resistance scale.",
                self.high
            ));
        }
        if self.missing > 0 {
            messages.push(format!(
                "{} cell(s) have missing resistance. Using habitat condition for traversal.",
                self.missing
            ));
        }
        messages
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use terrio::raster::{CrsInfo, RasterData};
    use terrio::{DataType, Raster, RasterConfig, RasterDataset, WindowOptions};

    const ROWS: usize = 24;
    const COLS: usize = 32;

    /// Writes `bands` band-major planes as a float32 GeoTIFF in EPSG:3857.
    fn write_tiff(path: &Path, bands: &[Vec<f32>]) {
        write_tiff_nodata(path, bands, f64::NAN);
    }

    fn write_tiff_nodata(path: &Path, bands: &[Vec<f32>], nodata: f64) {
        let config = RasterConfig {
            cols: COLS,
            rows: ROWS,
            bands: bands.len(),
            x_min: 500_000.0,
            y_min: 6_000_000.0 - 100.0 * ROWS as f64,
            cell_size: 100.0,
            cell_size_y: Some(100.0),
            nodata,
            data_type: DataType::F32,
            crs: CrsInfo::from_epsg(3857),
            ..Default::default()
        };
        let raster = Raster::from_data_native(config, RasterData::F32(bands.concat())).unwrap();
        terrio::write_raster_dataset(
            &RasterDataset::new(raster, true),
            &path.to_string_lossy(),
            &Default::default(),
        )
        .unwrap();
    }

    /// A band of values in [0, 1] that differs with `seed`, with a few NaN cells.
    fn plane(seed: usize) -> Vec<f32> {
        (0..ROWS * COLS)
            .map(|i| {
                if (i + seed).is_multiple_of(37) {
                    f32::NAN
                } else {
                    ((i * (seed + 3) + 7 * seed) % 19) as f32 / 18.0
                }
            })
            .collect()
    }

    fn bits(path: &Path) -> Vec<u32> {
        let (mut reader, _) = open_raster(path).unwrap();
        let raster = reader
            .read_window(Window::full(COLS, ROWS), &WindowOptions::default())
            .unwrap();
        let data = &raster.raster.data;
        (0..data.len())
            .map(|i| {
                let v = data.get_f64(i) as f32;
                if v.is_nan() { u32::MAX } else { v.to_bits() }
            })
            .collect()
    }

    #[test]
    fn resistance_pair_distinguishes_maximum_cost_from_nodata() {
        let directory =
            std::env::temp_dir().join(format!("eco-connectivity-pair-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let source = ROWS / 2 * COLS + COLS / 2 - 1;
        let mut habitat = vec![f32::NAN; ROWS * COLS];
        habitat[source..=source + 1].fill(1.0);
        write_tiff(&directory.join("land.tif"), &[habitat]);
        let pair = |value: f32, nodata: f64, tiling| {
            let resistance = directory.join("resistance.tif");
            let mut surface = vec![-2.0; ROWS * COLS]; // ignored outside habitat
            surface[source] = 0.0;
            surface[source + 1] = value;
            write_tiff_nodata(&resistance, &[surface], nodata);
            let spec = RunSpec {
                habitat: directory.join("land.tif"),
                resistance: Some(resistance),
                output: directory.join("result.tif"),
                habitat_output: HabitatOutput::Connectedness,
                levels: vec![1],
                lambdas_km: vec![0.1], // one cell, as in the Python and R pair
                max_cost: 5.0,
                threads: Some(1),
                crossing: None,
                tiling,
                ..RunSpec::default()
            };
            let warnings = run_with_warnings(&spec, |_| {})?;
            let score = f32::from_bits(bits(&spec.output)[source]);
            std::fs::remove_file(spec.output).unwrap();
            Ok::<_, anyhow::Error>((score, warnings))
        };
        let (top, warnings) = pair(f32::INFINITY, f64::NAN, None).unwrap();
        assert!(warnings.is_empty());
        assert!((top - (-4.0_f32).exp()).abs() < 1e-7);
        assert_eq!(pair(1.0, f64::NAN, None).unwrap().0, top);
        assert_eq!(pair(1.0 + 5e-7, f64::NAN, None).unwrap(), (top, vec![]));
        assert_eq!(pair(-5e-7, f64::NAN, None).unwrap(), (1.0, vec![]));
        for tiling in [None, Some(Tiling { rows: 2, cols: 2 })] {
            let (score, warnings) = pair(2.0, f64::NAN, tiling).unwrap();
            assert_eq!(score, top);
            assert_eq!(warnings.len(), 1);
            assert!(warnings[0].starts_with("1 cell(s) have resistance above 1"));
            for nodata in [f64::NAN, -9999.0, 999.0, f64::INFINITY] {
                let (score, warnings) = pair(nodata as f32, nodata, tiling).unwrap();
                assert_eq!(score, 1.0, "NoData {nodata}");
                assert_eq!(warnings.len(), 1);
                assert!(warnings[0].starts_with("1 cell(s) have missing resistance"));
            }
        }
        for value in [-0.25, f32::NEG_INFINITY] {
            let error = pair(value, f64::NAN, None).unwrap_err();
            assert!(error.to_string().contains("must not be negative"));
        }
        std::fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    fn a_band_of_a_series_matches_that_band_on_its_own() {
        let directory =
            std::env::temp_dir().join(format!("eco-connectivity-bands-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&directory);
        std::fs::create_dir_all(&directory).unwrap();
        let file = |name: &str| directory.join(name);
        let series: Vec<_> = (0..3).map(plane).collect();
        let resistance: Vec<_> = (3..6).map(plane).collect();
        write_tiff(&file("series.tif"), &series);
        write_tiff(&file("band2.tif"), &series[1..2]);
        write_tiff(&file("resistance.tif"), &resistance);
        write_tiff(&file("resistance2.tif"), &resistance[1..2]);
        let pa: Vec<f32> = plane(9)
            .iter()
            .map(|v| if *v > 0.5 { *v } else { 0.0 })
            .collect();
        write_tiff(&file("pa.tif"), &[pa]);

        let base = |habitat: &str, band, resistance: &str, output: &str| RunSpec {
            indicator: Indicator::Parc,
            habitat: file(habitat),
            band,
            resistance: Some(file(resistance)),
            protected_areas: Some(file("pa.tif")),
            output: file(output),
            levels: vec![1, 2, 4],
            lambdas_km: vec![0.5, 2.0],
            outer_window: 5,
            threads: Some(2),
            ..RunSpec::default()
        };
        // Band 2 of the series, with single-band resistance and protected areas
        let chosen = base("series.tif", Some(2), "resistance2.tif", "chosen.tif");
        run(&chosen).unwrap();
        let alone = base("band2.tif", None, "resistance2.tif", "alone.tif");
        run(&alone).unwrap();
        assert_eq!(bits(&chosen.output), bits(&alone.output));
        let tiled = RunSpec {
            output: file("tiled.tif"),
            tiling: Some(Tiling { rows: 2, cols: 2 }),
            ..chosen.clone()
        };
        run(&tiled).unwrap();
        assert_eq!(bits(&tiled.output), bits(&chosen.output));

        let error = |spec: RunSpec| run(&spec).unwrap_err().to_string();
        let message = error(base("series.tif", None, "resistance2.tif", "a.tif"));
        assert!(
            message.contains("has 3 bands; choose the band"),
            "{message}"
        );
        let message = error(base("series.tif", Some(4), "resistance2.tif", "b.tif"));
        assert!(
            message.contains("has no band 4; it has 3 bands"),
            "{message}"
        );
        // Resistance has one band whichever habitat band is chosen
        let message = error(base("series.tif", Some(2), "resistance.tif", "c.tif"));
        assert!(message.contains("must have one band, not 3"), "{message}");
        // A single-band habitat raster has only band 1
        run(&base("band2.tif", Some(1), "resistance2.tif", "d.tif")).unwrap();
        let message = error(base("band2.tif", Some(2), "resistance2.tif", "e.tif"));
        assert!(
            message.contains("has no band 2; it has 1 band"),
            "{message}"
        );
        std::fs::remove_dir_all(directory).unwrap();
    }
}
