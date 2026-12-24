use anyhow::{bail, ensure, Result};
use ndarray::parallel::prelude::*;
use ndarray::{Array2, ArrayView2, ArrayViewMut2, Axis, CowArray, Ix2};
use std::sync::{Mutex, PoisonError};
use std::time::Instant;
// local modules
use crate::affine;
use crate::block::{intact_fits, SIDE};
use crate::builder::{Context, Cross, Scratch, MAX_CELLS};
use crate::climate::Climate;
use crate::crossing::{self, Base};
#[cfg(test)]
use crate::gate::GateStats;
use crate::gate::{Gate, Groups};
use crate::halo::Halo;
use crate::strict::Strict;
#[cfg(test)]
use crate::strict::StrictStats;
use crate::{Crossing, CrossingMode};
use crate::overview;
use crate::tables::{Tables, STATUSES};
use crate::template::{inner_edge, Outer, Templates, CACHE_BUDGET};
use crate::{Config, Inputs};
use affine::Affine;
use overview::Resampling;

/// Call-level resource statistics.
#[derive(Debug, Default, Clone)]
#[cfg_attr(not(test), allow(dead_code))]
pub struct Stats {
    pub scratch: Vec<usize>, // retained bytes of each scratch instance
    pub cache_bytes: usize,  // retained shared cache: templates and distance tables
    pub cache_peak: usize,   // largest cache heap while building, temporaries included
    pub cache_fixed: usize,  // per-level descriptors, allocated whatever the budget
    pub table_bytes: usize,  // distance tables alone
    pub climate_bytes: usize, // BERI climate held by the call: coarse means and any layout copies
    pub cached: Vec<usize>,  // template phases cached per level
    pub edges: [u64; STATUSES], // edges of all graphs by distance-table status (hits, then fallback reasons)
    pub alone: u64,          // focal cells evaluated alone rather than with their block
    pub setup_s: f64,        // overviews, templates, contexts and scratch
    pub process_s: f64,      // focal-cell loop
    #[cfg(test)]
    pub gate: Option<GateStats>, // crossing mode 1 diagnostics
    #[cfg(test)]
    pub strict: Option<StrictStats>, // crossing mode 2 diagnostics
}

/// Columns of the focal cells that one thread evaluates at a time, `SIDE` rows of them
const STRETCH: usize = 8 * SIDE;

/// Core connectivity function (`crate::connectivity`)
/// # Returns
/// A 2D array of connectivity values for each cell at the native resolution.
pub fn conn(inputs: &Inputs, config: &Config) -> Result<Array2<f32>> {
    conn_stats(inputs, config).map(|(out, _)| out)
}

/// `conn` that also reports scratch memory and setup/processing time.
pub fn conn_stats(inputs: &Inputs, config: &Config) -> Result<(Array2<f32>, Stats)> {
    let start = Instant::now();
    let ctx = match &config.crossing {
        None => prepare(inputs, config)?,
        Some(cross) => prepare_cross(inputs, config, cross, true)?,
    };
    run(inputs, ctx, start)
}

/// `conn_stats` under a NoData crossing mode; `relax` selects relaxed contact in mode 2 (the
/// rule; tests compare it with plain contact).
#[cfg(test)]
pub fn conn_cross(inputs: &Inputs, config: &Config, cross: &Crossing, relax: bool) -> Result<(Array2<f32>, Stats)> {
    let start = Instant::now();
    let ctx = prepare_cross(inputs, config, cross, relax)?;
    run(inputs, ctx, start)
}

/// `prepare` under a NoData crossing mode. NoData in gaps up to `cross.width` km wide is
/// crossed at path weight `cross.cost` and carries no habitat area. Mode 1 admits only the focal
/// cell's group of touching land and crossable NoData; mode 2 splits coarse cells into pieces of
/// touching traversable cells, linked only where their base cells touch.
pub fn prepare_cross<'a>(inputs: &Inputs<'a>, config: &Config<'a>, cross: &Crossing, relax: bool) -> Result<Context<'a>> {
    validate(inputs, config)?;
    check_crossing(cross, &inputs.transforms[&1], config.is_geo)?;
    let cond = inputs.condition;
    let mut sorted: Vec<i32> = config.levels.iter().map(|&l| l as i32).collect();
    sorted.sort_unstable();
    sorted.dedup();
    let base_tr = inputs.transforms[&1];
    let (dy, dx) = crossing::cell_km(&base_tr, cond.nrows(), config.is_geo);
    let cells = crossing::crossable(&cond.mapv(f32::is_finite), cross.width as f64, dy, &dx)?;
    // Traversal values are those of land: a traversal input with finite values on NoData is
    // confined to land (copied), so they never make NoData passable or enter coarse means;
    // otherwise it is borrowed, and without one condition serves, as without a crossing mode.
    let traversal = inputs.traversal;
    let stray = |t: &Array2<f32>| t.indexed_iter().any(|(ij, v)| v.is_finite() && !cond[ij].is_finite());
    let confined = traversal.filter(|t| stray(t)).map(|t| {
        Array2::from_shape_fn(cond.dim(), |ij| if cond[ij].is_finite() { t[ij] } else { f32::NAN })
    });
    let trav = confined.as_ref().or(traversal);
    let areas = config.is_geo.then(|| overview::row_areas(&base_tr, cond.nrows()));
    let mask = config.pa_to_pa.then_some(config.pa_mask.unwrap_or(inputs.mask));
    let trans = inputs.transgrids.unwrap_or_default();
    let base = Base::new(&cells, cond, trav.unwrap_or(cond), &sorted, config.offsets, areas, mask, trans);
    let (gate, strict) = match cross.mode {
        CrossingMode::Landmass => (Some(Gate::build(&base)), None),
        CrossingMode::Strict => {
            let mut st = Strict::build(&base)?;
            st.relax = relax;
            (None, Some((st, Groups::new(&base))))
        }
    };
    drop(base);
    // The context owns a confined traversal; it borrows a caller's
    let trav = match confined {
        Some(owned) => Some(CowArray::from(owned)),
        None => traversal.map(|t| CowArray::from(t.view())),
    };
    // Without crossable cells the weights are those of land, as without a crossing mode
    let cells = cells.iter().any(|&c| c).then_some(cells);
    let mut ctx = prepare_with(inputs, config, true, trav, cells)?;
    ctx.cost = cross.cost;
    ctx.gate = gate;
    if let Some((strict, groups)) = strict {
        let budget = CACHE_BUDGET.saturating_sub(ctx.tables.bytes + ctx.templates.bytes);
        ctx.halo = Some(Halo::new(inputs, config, &ctx.levels, groups, budget)?);
        ctx.strict = Some(strict);
    }
    Ok(ctx)
}

fn run(inputs: &Inputs, ctx: Context, start: Instant) -> Result<(Array2<f32>, Stats)> {
    let (cond_base, mask_array) = (inputs.condition, inputs.mask);
    let cells = ctx.window_cells();
    ensure!(
        cells <= MAX_CELLS,
        "A focal cell's window can hold {cells} cells, more than the {MAX_CELLS} that its graph can index: use more \
         levels or a smaller window or radius"
    );

    // One scratch per pool thread, sized up front for blocks; a stretch of blocks borrows its thread's.
    // Only cells in several pieces and focal cells evaluated alone still allocate, until the buffers
    // they use have grown.
    let threads = rayon::current_num_threads();
    let scratch: Vec<Mutex<Scratch>> =
        (0..threads).map(|_| Mutex::new(Scratch::new(&ctx))).collect();
    let setup_s = start.elapsed().as_secs_f64();

    // Initialize output with NaNs so masked cells keep the previous output semantics.
    let mut outarray = Array2::<f32>::from_elem(cond_base.dim(), f32::NAN);
    // Focal cells of one block share a graph, under crossing mode 1 those of one group
    let evaluate = |mut out: ArrayViewMut2<f32>, first: (usize, usize)| -> Result<()> {
        let slot = rayon::current_thread_index().unwrap_or(0) % threads;
        // A panicking cell poisons its scratch, but every block resets what it uses
        let mut scratch = scratch[slot].lock().unwrap_or_else(PoisonError::into_inner);
        let group = |&(i, j): &(usize, usize)| ctx.gate.as_ref().map_or(0, |gate| gate.group(0, [i, j]));
        let mut cells = Vec::with_capacity(SIDE * SIDE);
        for left in (0..out.ncols()).step_by(SIDE) {
            cells.clear();
            for i in 0..out.nrows() {
                for j in left..out.ncols().min(left + SIDE) {
                    let cell = (first.0 + i, first.1 + j);
                    if !mask_array[cell] {
                        cells.push(cell);
                    }
                }
            }
            cells.sort_by_key(group); // stable
            for cells in cells.chunk_by(|a, b| group(a) == group(b)) {
                scratch.eval_block(&ctx, cells, |(i, j), value| out[[i - first.0, j - first.1]] = value)?;
            }
        }
        Ok(())
    };
    // A path-cost overflow on any worker stops the loop and is returned
    outarray.axis_chunks_iter_mut(Axis(0), SIDE).into_par_iter().enumerate().try_for_each(|(r, mut rows)| {
        let stretches = rows.axis_chunks_iter_mut(Axis(1), STRETCH).into_par_iter().enumerate();
        stretches.try_for_each(|(c, out)| evaluate(out, (r * SIDE, c * STRETCH)))
    })?;

    let halo = ctx.halo.as_ref().map(|h| &h.templates);
    let stats = Stats {
        scratch: scratch
            .iter()
            .map(|s| s.lock().unwrap_or_else(PoisonError::into_inner).bytes())
            .collect(),
        cache_bytes: ctx.templates.bytes + ctx.tables.bytes + halo.map_or(0, |t| t.bytes),
        cache_peak: ctx.tables.bytes + ctx.templates.peak.max(halo.map_or(0, |t| ctx.templates.bytes + t.peak)),
        cache_fixed: ctx.templates.fixed + ctx.tables.fixed + halo.map_or(0, |t| t.fixed),
        table_bytes: ctx.tables.bytes,
        climate_bytes: ctx.climate.as_ref().map_or(0, |c| c.bytes),
        cached: ctx.templates.cached.to_vec(),
        edges: scratch.iter().fold([0; STATUSES], |mut acc, s| {
            let s = s.lock().unwrap_or_else(PoisonError::into_inner);
            acc.iter_mut().zip(s.counts).for_each(|(a, c)| *a += c);
            acc
        }),
        alone: scratch.iter().map(|s| s.lock().unwrap_or_else(PoisonError::into_inner).alone).sum(),
        setup_s,
        process_s: start.elapsed().as_secs_f64() - setup_s,
        #[cfg(test)]
        gate: ctx.gate.as_ref().map(|g| g.stats.clone()),
        #[cfg(test)]
        strict: ctx.strict.as_ref().map(|s| s.stats.clone()),
    };
    Ok((outarray, stats))
}

/// Shapes, band counts, levels, transforms, window sizes and values of one call, checked before any
/// work so invalid inputs fail with an error rather than a panic or a wrong result.
pub fn validate(inputs: &Inputs, config: &Config) -> Result<()> {
    let shape = inputs.condition.dim();
    let mask = inputs.mask.dim();
    ensure!(mask == shape, "Dimension mismatch for mask: {mask:?} vs {shape:?}");
    if let Some(traversal) = inputs.traversal {
        let dim = traversal.dim();
        ensure!(dim == shape, "Dimension mismatch for key 1: {dim:?} vs {shape:?}");
    }
    if let Some(protected) = config.pa_mask {
        let dim = protected.dim();
        ensure!(dim == shape, "Dimension mismatch for pa_mask: {dim:?} vs {shape:?}");
    }
    // Every transgrid has condition's rows and columns and the first one's bands
    let grids = inputs.transgrids.unwrap_or_default();
    if let Some(first) = grids.first() {
        let expected = (shape.0, shape.1, first.dim().2);
        ensure!(expected.2 > 0, "Transgrids must have at least one band");
        for (k, grid) in grids.iter().enumerate() {
            let dim = grid.dim();
            ensure!(dim == expected, "Dimension mismatch for transgrid {k}: {dim:?} vs {expected:?}");
        }
    }

    for &level in config.levels {
        ensure!(level.is_power_of_two(), "Level {level} is not a power of 2");
    }
    let mut levels = config.levels.to_vec();
    levels.sort_unstable();
    levels.dedup();
    ensure!(levels.first() == Some(&1), "Base condition level not found!");
    ensure!(
        levels.windows(2).all(|pair| pair[1] == pair[0] * 2),
        "levels must form a continuous power-of-two sequence"
    );
    let transforms = inputs.transforms;
    ensure!(transforms.contains_key(&1), "Missing base-level transform (key=1).");
    for &level in &levels {
        ensure!(transforms.contains_key(&(level as i32)), "Missing level in Affine set.");
    }

    // Path weights are at least 1 for these values, so no path is free or shorter than its intact
    // reference
    ensure!(
        config.max_cost.is_finite() && config.max_cost >= 1.0,
        "max_cost must be a finite number >= 1, got {}",
        config.max_cost
    );
    for &lambda in config.lambdas {
        ensure!(
            lambda.is_finite() && lambda > 0.0,
            "Lambdas must be finite numbers of kilometres > 0, got {lambda}"
        );
    }

    // Outer windows below window_size use window_size
    let (window, outer) = (config.window_size, config.outer_window);
    ensure!(window > 0, "Window size must be positive");
    ensure!(window % 2 == 1, "Window size must be odd-numbered");
    ensure!(
        config.radius_km.is_some() || outer < window || outer % 2 == 1,
        "Outer window size must be odd-numbered"
    );
    // Cells of the coarsest level's window are indexed by their base cells in i32
    let (top, widest) = (levels[levels.len() - 1], if config.radius_km.is_some() { window } else { outer.max(window) });
    ensure!(
        top.checked_mul(2 * widest as usize + 2).is_some_and(|span| span <= i32::MAX as usize),
        "Level {top} is too large for a window of {widest} cells"
    );
    outer_edge(inputs, config)?;
    if let Some(cross) = &config.crossing {
        check_crossing(cross, &transforms[&1], config.is_geo)?;
    }
    check_unit("Condition", inputs.condition)?;
    if let Some(traversal) = inputs.traversal {
        check_unit("Traversal", traversal)?;
    }
    Ok(())
}

/// Condition and traversal values are proportions, or NaN where missing.
fn check_unit(name: &str, values: &Array2<f32>) -> Result<()> {
    let outside = |v: &f32| !v.is_nan() && !(0.0..=1.0).contains(v);
    let rows = values.axis_iter(Axis(0)).into_par_iter().enumerate();
    if let Some((i, j)) = rows.find_map_first(|(i, row)| row.iter().position(outside).map(|j| (i, j))) {
        bail!(
            "{name} values must be in [0, 1], with NaN for missing cells, but row {i}, column {j} of the tile holds {}",
            values[[i, j]]
        );
    }
    Ok(())
}

/// Highest latitude of focal cells under latitude correction. Towards the poles the window widens
/// without limit, and the focal cell's latitude stops being a fair measure of the whole window. It
/// bounds the work, and does not mark where the correction stops being accurate.
const MAX_LATITUDE: f64 = 85.0;

/// Degrees by which a latitude may pass `MAX_LATITUDE`: far above the rounding of a cell centre, which
/// differs between a tile's transform and the full raster's, and far below a cell.
const LATITUDE_SLACK: f64 = 1.0e-9;

/// Relative margin by which `radius_km` must exceed the preceding level's window, so that rounding
/// in cell sizes never leaves the coarsest level a window of negligible width. The Python and R
/// packages ask for twice this margin, so that they never accept a radius that is rejected here.
const RADIUS_MARGIN: f64 = 1.0e-6;

/// Outer boundary of the coarsest level's window under `Config::radius_km` or
/// `Config::lat_correction`, or `None` for the usual window. Reaches are measured along rows and
/// columns; on geographic grids the reach along columns is that of the focal cell's latitude.
pub fn outer_edge(inputs: &Inputs, config: &Config) -> Result<Option<Outer>> {
    let correct = config.lat_correction && config.is_geo;
    if config.radius_km.is_none() && !correct {
        return Ok(None);
    }
    if let Some(radius) = config.radius_km {
        ensure!(radius.is_finite() && radius > 0.0, "radius_km must be a finite number of kilometres > 0, got {radius}");
        ensure!(
            correct || !config.is_geo,
            "radius_km needs lat_correction on geographic grids, whose cells narrow towards the poles"
        );
    }
    let base = &inputs.transforms[&1];
    check_grid(if config.radius_km.is_some() { "radius_km" } else { "lat_correction" }, base, config.is_geo)?;

    // Cell height and width in kilometres, at the equator on geographic grids (the 6371 km sphere of
    // `distances::haversine`)
    let unit = if config.is_geo { 6371.0 * std::f64::consts::PI / 180.0 } else { 1.0e-3 };
    let (dy, dx) = (base.x_skew.hypot(base.y_scale) * unit, base.x_scale.hypot(base.y_skew) * unit);
    // Latitudes of the focal rows. A cell's width there is `dx` times their cosine
    let mut focal = Vec::new();
    if config.is_geo {
        for (i, row) in inputs.mask.axis_iter(Axis(0)).enumerate() {
            if row.iter().any(|&masked| !masked) {
                let latitude = base.xy(i as i32, 0).1;
                ensure!(
                    latitude.abs() <= MAX_LATITUDE + LATITUDE_SLACK,
                    "lat_correction supports focal cells up to {MAX_LATITUDE} degrees latitude, but row {i} is at \
                     {latitude:.4}: mask those cells or use a raster in a polar projection"
                );
                focal.push((i, latitude));
            }
        }
    }
    let window = config.window_size;
    let top = config.levels.iter().max().map_or(1, |&l| l as i32); // the coarsest level
    let rows = match config.radius_km {
        Some(radius) => {
            // Where the preceding level's window ends, along the longer side of the widest focal cells
            let width = match config.is_geo {
                true => focal.iter().fold(0.0, |widest: f64, (_, lat)| widest.max(dx * lat.to_radians().cos())),
                false => dx,
            };
            let cell = dy.max(width);
            let reached = |edge: f64| radius <= edge * cell * (1.0 + RADIUS_MARGIN);
            let digits = |x: f64| {
                let scale = 10f64.powi(4 - x.log10().floor() as i32);
                (x * scale).round() / scale
            };
            ensure!(
                top > 1 || !reached(0.5),
                "radius_km = {radius} does not reach beyond the focal cell: use a radius above {} km",
                digits(0.5 * cell)
            );
            let edge = inner_edge(top, window);
            if top > 1 && reached(edge) {
                let mut fits = 1;
                while !reached(fits as f64 * window as f64) {
                    fits *= 2;
                }
                bail!(
                    "radius_km = {radius} leaves level {top} without cells, since the window of level {} already \
                     reaches {} km: use a larger radius or levels up to {fits}",
                    top / 2,
                    digits(edge * cell)
                );
            }
            radius / dy
        }
        None => top as f64 * config.outer_window.max(window) as f64,
    };
    if !config.is_geo {
        return Ok(Some(Outer { rows, stretch: vec![dy / dx], land: None }));
    }

    // Per focal row, from the f32 cosines of the area weights: latitudes derived from a tile's
    // transform differ from the full raster's in their last bits
    let cosines = overview::row_areas(base, inputs.mask.nrows());
    let mut stretch = vec![1.0; cosines.len()];
    for (i, _) in focal {
        let ratio = dy / (dx * cosines[i] as f64);
        stretch[i] = if config.radius_km.is_some() { ratio } else { ratio.max(1.0) }; // only ever widened
    }
    Ok(Some(Outer { rows, stretch, land: None }))
}

/// Crossing settings, and a base grid on which gap widths can be measured (`crossing::cell_km`).
fn check_crossing(cross: &Crossing, base: &Affine, is_geo: bool) -> Result<()> {
    ensure!(
        cross.width.is_finite() && cross.width >= 0.0,
        "Crossing width must be a finite number of kilometres >= 0, got {}",
        cross.width
    );
    ensure!(
        cross.cost.is_finite() && cross.cost >= 1.0,
        "Crossing cost must be a finite number >= 1, got {}",
        cross.cost
    );
    check_grid("NoData crossing", base, is_geo)
}

/// A base grid on which `feature` can measure kilometres along rows and columns: finite cell sizes,
/// perpendicular rows and columns, and north-up on geographic grids.
fn check_grid(feature: &str, base: &Affine, is_geo: bool) -> Result<()> {
    let Affine { x_scale: a, x_skew: b, y_skew: d, y_scale: e, .. } = *base;
    let (width, height) = (a.hypot(d), b.hypot(e));
    ensure!(
        width.is_finite() && height.is_finite() && width > 0.0 && height > 0.0,
        "{feature} needs finite, non-zero cell sizes in the base transform"
    );
    if b != 0.0 || d != 0.0 {
        ensure!(!is_geo, "{feature} needs a north-up geographic grid (transform terms b and d of 0), got b = {b}, d = {d}");
        ensure!(
            (a * b + d * e).abs() <= 1.0e-6 * width * height,
            "{feature} needs perpendicular rows and columns, but the base transform is sheared: (a, b, d, e) = ({a}, {b}, {d}, {e})"
        );
    }
    Ok(())
}

/// Overviews and settings for one call without a crossing mode (`Config::crossing` `None`, the
/// legacy NoData handling), indexed by ascending level.
pub fn prepare<'a>(inputs: &Inputs<'a>, config: &Config<'a>) -> Result<Context<'a>> {
    validate(inputs, config)?;
    prepare_with(inputs, config, false, inputs.traversal.map(|t| CowArray::from(t.view())), None)
}

/// `prepare` for inputs that `validate` has accepted; with `land_climate`, coarse cells' transgrid
/// means use their land (finite condition) cells only, as the crossing modes' parts do, so a cell
/// holding one part gets that part's climate and land that cannot be reached never changes it.
/// `trav` is the traversal used for path weights (a crossing mode can confine one to land), replacing
/// `inputs.traversal`, and `crossable` the base cells of NoData that paths may cross
/// (crossing modes).
///
/// Ownership: the base level of condition, traversal and transgrids is borrowed from the caller
/// (a transgrid that is not in standard layout is copied once into it, so each cell's bands are
/// contiguous; see `climate`); the context owns only what it derives: coarse levels, weights, the
/// protected fraction, a confined traversal and the crossing share.
fn prepare_with<'a>(
    inputs: &Inputs<'a>,
    config: &Config<'a>,
    land_climate: bool,
    trav: Option<CowArray<'a, f32, Ix2>>,
    crossable: Option<Array2<bool>>,
) -> Result<Context<'a>> {
    let Inputs {
        condition: cond_base,
        mask: mask_array,
        traversal: _,
        transgrids: trans_arrays,
        transforms: transform_map,
    } = *inputs;
    let Config {
        levels: _,
        lambdas,
        is_geo,
        max_cost,
        window_size,
        outer_window,
        radius_km: _,
        lat_correction: _,
        offsets,
        window_mode,
        pa_to_pa,
        pa_mask,
        crossing: _,
    } = *config;
    let (nrows, ncols) = (cond_base.shape()[0], cond_base.shape()[1]);

    // Ascending distinct levels; every per-level vector below is indexed like them
    let mut sorted_levels: Vec<i32> = config.levels.iter().map(|&l| l as i32).collect();
    sorted_levels.sort_unstable();
    sorted_levels.dedup();
    let coarse = &sorted_levels[1..]; // `validate` requires level 1
    let overviews = |base: ArrayView2<f32>, method: Resampling, areas: Option<&[f32]>| -> Vec<Array2<f32>> {
        coarse.iter().map(|&l| overview::coarse_level(base, l as usize, offsets, method, areas)).collect()
    };
    // The coarse levels' overviews, after an empty one for the base level
    let above = |levels: Vec<Array2<f32>>| std::iter::once(Array2::default((0, 0))).chain(levels).collect();

    // Condition: the caller's base level, then averages
    let cond: Vec<CowArray<f32, Ix2>> = std::iter::once(CowArray::from(cond_base.view()))
        .chain(overviews(cond_base.view(), Resampling::Average, None).into_iter().map(CowArray::from))
        .collect();
    // Habitat area weights: valid-cell counts, or cos-latitude areas on geographic grids. Those of the
    // base level follow from the condition
    let weight_method = if is_geo { Resampling::Area } else { Resampling::Count };
    let areas = overview::area_rows(weight_method, transform_map.get(&1), nrows)?;
    let weight: Vec<Array2<f32>> = above(overviews(cond_base.view(), weight_method, areas.as_deref()));

    // PARC target-gating: build a PA-membership overview from `pa_mask`, or the mask without one.
    // Each cell holds the fraction of its condition-valid sub-cells that fall on a protected area.
    // The base indicator is NaN where condition is NaN so the average shares the cell-weights valid
    // set, making `num_cells * pa` the number of protected cells at every level. On geographic
    // grids `num_cells` is an area, and the product the protected area up to how much latitude
    // varies within the cell. When disabled, no gating is applied and the output is identical
    // to the original PARC path.
    let pa: Option<Vec<Array2<f32>>> = pa_to_pa.then(|| {
        let unprotected = pa_mask.unwrap_or(mask_array);
        let pa_indicator = Array2::<f32>::from_shape_fn((nrows, ncols), |(i, j)| {
            if cond_base[[i, j]].is_nan() {
                f32::NAN
            } else if !unprotected[[i, j]] {
                1.0
            } else {
                0.0
            }
        });
        let rest = overviews(pa_indicator.view(), Resampling::Average, None);
        std::iter::once(pa_indicator).chain(rest).collect()
    });

    // Optional traversal overview (resistance-derived, averaged like condition). Built
    // only when a resistance raster is supplied; when None the graph weight falls back to
    // condition, so the output is identical to a resistance-free run.
    let trav: Option<Vec<CowArray<f32, Ix2>>> = trav.map(|base| {
        let rest = overviews(base.view(), Resampling::Average, None);
        std::iter::once(base).chain(rest.into_iter().map(CowArray::from)).collect()
    });
    // Crossing modes: crossable NoData costs `Crossing::cost` in place of a traversal value. Its share
    // among each cell's cells with a path weight (1 on crossable NoData, 0 on land with a traversal
    // value, NaN elsewhere) mixes the two weights (`crossing::mixed_weight`)
    let cross = crossable.map(|cells| {
        let weighted = |ij| cond_base[ij].is_finite() && trav.as_ref().is_none_or(|t| t[0][ij].is_finite());
        let base = Array2::from_shape_fn(cond_base.dim(), |ij| match cells[ij] {
            true => 1.0,
            false if weighted(ij) => 0.0,
            false => f32::NAN,
        });
        Cross { share: above(overviews(base.view(), Resampling::Average, None)), cells }
    });

    // BERI climate: every scenario's base level (borrowed in standard layout) and band means
    let dims: Vec<(usize, usize)> = cond.iter().map(|a| a.dim()).collect();
    let climate = match trans_arrays {
        Some(arrays) if !arrays.is_empty() => {
            Some(Climate::new(arrays, &sorted_levels, &dims, offsets, land_climate.then_some(cond_base))?)
        }
        _ => None,
    };
    let fringe: Vec<bool> = (0..sorted_levels.len())
        .map(|l| sorted_levels.get(l + 1) == Some(&(sorted_levels[l] * 2)))
        .collect();
    let transforms: Vec<Option<Affine>> =
        sorted_levels.iter().map(|l| transform_map.get(l).copied()).collect();

    // If outer_win is lower than win_size, use the regular win_size. A radius or latitude
    // correction gives the coarsest level its own boundary instead
    let outer = outer_window.max(window_size);
    let edge = outer_edge(inputs, config)?;

    // Tile edges that cut the first or last cells of each level grid
    let clip = sorted_levels
        .iter()
        .map(|&level| {
            let (r0, c0) = (offsets.0 as i32, offsets.1 as i32);
            let (r1, c1) = (r0 + nrows as i32, c0 + ncols as i32);
            [r0 % level != 0, r1 % level != 0, c0 % level != 0, c1 % level != 0]
        })
        .collect();
    let effective: Vec<i32> = (0..sorted_levels.len())
        .map(|l| if l + 1 == sorted_levels.len() { outer } else { window_size })
        .collect();
    // Distance tables first, then window templates, within one shared cache budget that bounds
    // the cache's heap while it is built and afterwards
    let reserved = Templates::fixed(sorted_levels.len());
    let budget = CACHE_BUDGET.saturating_sub(reserved);
    let tables = Tables::new(&sorted_levels, &transforms, &dims, offsets, &fringe, is_geo, budget);
    let templates = Templates::new(
        &sorted_levels,
        &effective,
        window_size,
        edge.as_ref(),
        window_mode,
        mask_array,
        offsets,
        CACHE_BUDGET.saturating_sub(tables.bytes),
        None,
    );

    // Sharing needs full coarsest cells and room for a repeated column phase. Skip both
    // the land map and worker caches where we can already rule it out.
    let last = sorted_levels.len() - 1;
    let top = sorted_levels[last] as usize;
    let (rows, cols) = templates.shapes[last].side;
    let can_share = climate.is_none()
        && intact_fits(top, lambdas.len())
        && nrows / top >= rows as usize
        && ncols > top
        && (edge.as_ref().is_some_and(Outer::by_row) || ncols / top >= cols as usize)
        && mask_array.iter().filter(|&&masked| !masked).nth(1).is_some();
    let whole = can_share
        .then(|| {
            let full = |count| count == (top * top) as f32;
            if top == 1 {
                cond_base.mapv(f32::is_finite)
            } else if !is_geo {
                weight[last].mapv(full) // projected weights already count the land cells
            } else {
                overview::coarse_level(cond_base.view(), top, offsets, Resampling::Count, None).mapv(full)
            }
        })
        .filter(|map| map.iter().any(|&full| full));

    Ok(Context {
        levels: sorted_levels,
        cond,
        weight,
        areas,
        pa,
        trav,
        cross,
        climate,
        transforms,
        fringe,
        whole,
        clip,
        outer: edge,
        templates,
        tables,
        base_shape: (nrows as i32, ncols as i32),
        offsets,
        mode: window_mode,
        is_geo,
        factor: max_cost,
        cost: 1.0,
        pa_to_pa,
        lambdas,
        gate: None,
        strict: None,
        halo: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::window::WindowMode;
    use ndarray::Array3;
    use std::collections::HashMap;

    // Repeated runs must give identical output.
    #[test]
    fn repeats_exactly() {
        let cond = Array2::from_shape_fn((32, 32), |(i, j)| {
            ((i * 7 + j * 13) % 10 + 1) as f32 / 10.0
        });
        let mask = Array2::from_elem((32, 32), false);
        let levels = vec![1, 2, 4];
        let transforms: HashMap<i32, Affine> = levels
            .iter()
            .map(|&l| {
                let s = 1000.0 * l as f64;
                (l as i32, Affine::from((s, 0.0, 0.0, 0.0, -s, 32_000.0)))
            })
            .collect();
        let inputs = Inputs { condition: &cond, mask: &mask, traversal: None, transgrids: None, transforms: &transforms };
        let config = Config {
            levels: &levels, lambdas: &[2.0, 20.0], is_geo: false, max_cost: 2.0, window_size: 3,
            outer_window: 5, offsets: (0, 0), window_mode: WindowMode::Circular, pa_to_pa: false, crossing: None,
            ..Config::default()
        };
        let run = || conn(&inputs, &config).unwrap();

        let first = run();
        assert!(first.iter().any(|&v| v > 0.0));
        for _ in 0..3 {
            let next = run();
            assert!(first.iter().zip(&next).all(|(a, b)| a.to_bits() == b.to_bits()));
        }
    }

    #[test]
    fn multilevel_regression() {
        let cond = Some(Array2::from_shape_fn((13, 14), |(i, j)| {
            if (i * 7 + j * 11) % 29 == 0 {
                f32::NAN
            } else {
                ((i * 7 + j * 13) % 10 + 1) as f32 / 10.0
            }
        }));
        let condition = cond.as_ref().unwrap();
        let mask = Array2::from_shape_fn((13, 14), |(i, j)| {
            !condition[[i, j]].is_finite() || (i * 3 + j * 5) % 7 == 0
        });
        let traversal = Array2::from_shape_fn((13, 14), |(i, j)| {
            if (i + j * 3) % 13 == 0 {
                f32::NAN
            } else {
                ((i * 5 + j * 3) % 11) as f32 / 10.0
            }
        });
        let transitions: Vec<Array3<f32>> = (0..2)
            .map(|scenario| {
                Array3::from_shape_fn((13, 14, 2), |(i, j, k)| {
                    if (i * 3 + j * 5 + scenario + k) % 31 == 0 {
                        f32::NAN
                    } else {
                        ((i * 7 + j * 3 + scenario * 11 + k * 2) % 23) as f32 / 23.0
                    }
                })
            })
            .collect();
        let levels = vec![1, 2, 4];
        let offsets = (3, 5);
        let transforms: HashMap<i32, Affine> = levels
            .iter()
            .map(|&level| {
                let scale = 1000.0 * level as f64;
                let row0 = offsets.0 / level * level;
                let col0 = offsets.1 / level * level;
                (
                    level as i32,
                    Affine::from((
                        scale,
                        0.0,
                        500_000.0 + col0 as f64 * 1000.0,
                        0.0,
                        -scale,
                        6_000_000.0 - row0 as f64 * 1000.0,
                    )),
                )
            })
            .collect();
        let sample_cells = [(0, 1), (3, 5), (6, 8), (12, 13)];

        // Frozen CPU outputs from before the dense-array rewrite, including fringe links,
        // traversal fallback and missing similarities. Allow platform float-math variation. They
        // anchor the legacy graphs that the f64 reference (`legacy::canonical`) is built on;
        // production's values are in `multilevel_values`.
        for (mode, beri, pa_to_pa, expected) in [
            (
                WindowMode::Circular,
                false,
                false,
                [0.035036724, 0.060928639, 0.057472181, 0.023413222],
            ),
            (
                WindowMode::Circular,
                false,
                true,
                [0.031013189, 0.051940750, 0.050136760, 0.017623197],
            ),
            (
                WindowMode::Circular,
                true,
                false,
                [0.287769228, 0.330879152, 0.336351663, 0.270322204],
            ),
            (
                WindowMode::Circular,
                true,
                true,
                [0.287769228, 0.330879152, 0.336351663, 0.270322204],
            ),
            (
                WindowMode::Square,
                false,
                false,
                [0.036365397, 0.062699854, 0.057887629, 0.023465034],
            ),
            (
                WindowMode::Square,
                false,
                true,
                [0.032288730, 0.053552385, 0.050358951, 0.017685590],
            ),
            (
                WindowMode::Square,
                true,
                false,
                [0.288273066, 0.334522188, 0.339534730, 0.269480884],
            ),
            (
                WindowMode::Square,
                true,
                true,
                [0.288273066, 0.334522188, 0.339534730, 0.269480884],
            ),
        ] {
            let output = crate::legacy::conn(
                &cond,
                Some(&traversal),
                beri.then_some(transitions.as_slice()),
                &transforms,
                &mask,
                &levels,
                &[2.0, 20.0],
                false,
                20.0,
                3,
                5,
                offsets,
                mode,
                pa_to_pa,
            )
            .unwrap();

            for (cell, expected) in sample_cells.iter().zip(expected) {
                let actual = output[*cell];
                assert!(actual.is_finite());
                assert!(
                    (actual - expected).abs() <= 1.0e-6,
                    "{mode:?}, beri={beri}, pa_to_pa={pa_to_pa}, cell={cell:?}: {actual} != {expected}"
                );
            }
            for ((i, j), &masked) in mask.indexed_iter() {
                if masked {
                    assert!(output[[i, j]].is_nan());
                }
            }
        }
    }

    // Transgrids in any memory layout give the same bits: standard layout (borrowed), band-major
    // and Fortran order (each copied once into standard layout), without and with crossing modes
    #[test]
    fn transgrid_layouts() {
        use crate::{Crossing, CrossingMode};
        let modes = [None, Some(CrossingMode::Strict), Some(CrossingMode::Landmass)];
        for (mode, crossing) in [WindowMode::Circular, WindowMode::Square].into_iter().flat_map(|m| modes.map(|c| (m, c))) {
            let mut f = crate::testkit::Fixture::multilevel(mode, true, false);
            f.crossing = crossing.map(|mode| Crossing { mode, width: 1.5, cost: 3.5 });
            let expected = conn(&f.inputs(), &f.config()).unwrap();
            let grids = f.trans.clone().unwrap();
            let band_major: Vec<Array3<f32>> = grids
                .iter()
                .map(|g| g.view().permuted_axes([2, 0, 1]).as_standard_layout().into_owned().permuted_axes([1, 2, 0]))
                .collect();
            let fortran: Vec<Array3<f32>> =
                grids.iter().map(|g| g.view().reversed_axes().as_standard_layout().into_owned().reversed_axes()).collect();
            assert!(!band_major[0].is_standard_layout() && !fortran[0].is_standard_layout());
            for layout in [band_major, fortran] {
                f.trans = Some(layout);
                let out = conn(&f.inputs(), &f.config()).unwrap();
                assert!(crate::testkit::same_bits(&out, &expected), "{mode:?} {crossing:?}");
            }
        }
    }

    // The production path at sample cells, with values from the f64 reference
    // (`legacy::canonical::tests::print_multilevel`)
    #[test]
    fn multilevel_values() {
        let cells = [(0, 1), (3, 5), (6, 8), (12, 13)];
        for (mode, beri, pa_to_pa, expected) in [
            (WindowMode::Circular, false, false, [0.035048712, 0.060955435, 0.057493471, 0.023422170]),
            (WindowMode::Circular, false, true, [0.031024139, 0.051964313, 0.050155673, 0.017629460]),
            (WindowMode::Circular, true, false, [0.287772715, 0.330885977, 0.336357504, 0.270324707]),
            (WindowMode::Circular, true, true, [0.287772715, 0.330885977, 0.336357504, 0.270324707]),
            (WindowMode::Square, false, false, [0.036377102, 0.062731005, 0.057909112, 0.023474086]),
            (WindowMode::Square, false, true, [0.032299470, 0.053579751, 0.050377980, 0.017691970]),
            (WindowMode::Square, true, false, [0.288276345, 0.334530979, 0.339540899, 0.269483536]),
            (WindowMode::Square, true, true, [0.288276345, 0.334530979, 0.339540899, 0.269483536]),
        ] {
            let f = crate::testkit::Fixture::multilevel(mode, beri, pa_to_pa);
            let output = conn(&f.inputs(), &f.config()).unwrap();
            for (cell, expected) in cells.iter().zip(expected) {
                let actual = output[*cell];
                assert!(
                    (actual - expected).abs() <= 2.0e-7,
                    "{mode:?}, beri={beri}, pa_to_pa={pa_to_pa}, cell={cell:?}: {actual} != {expected}"
                );
            }
        }
    }
}
