use connectivity_core::{Affine, Config, Crossing, CrossingMode, Inputs, WindowMode};
use ndarray::{Array2, Array3};
use numpy::{PyArray2, ToPyArray};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyList};
use pyo3::Bound;
use std::collections::HashMap;
// local modules
mod extract;

/// Compute habitat/PARC connectivity and BERI.
///
/// # Arguments
/// * `condition` - 2D array of habitat-condition values in [0, 1]. Values are
///   pre-scaled (Python-side); higher values represent better condition.
/// * `mask` - 2D boolean array. `true` marks cells excluded from analysis (skipped as
///   focal sources); in the PARC edition `false` marks protected-area cells.
/// * `transgrid_list` - List of transition / cost grids (one per resolution level) used
///   for multi-scale connectivity calculations.
/// * `transforms` - List of spatial transforms corresponding to `transgrid_list`.
/// * `lambdas` - Bandwidth values for the connectivity kernels, controlling the
///   effective dispersal distance (e.g. [2.0, 20.0, 200.0]).
/// * `is_geo` - Whether coordinates are geographic (lat/lon) rather than projected.
/// * `max_cost` - Relative cost of moving through a fully-degraded cell (traversal value 0).
///   The path weight is `w = 1 + (max_cost - 1) * (1 - t)`, where `t` is the traversal
///   value: the `condition` value by default, or the (pre-inverted) `traversal` raster when
///   supplied. `t = 1` gives `w = 1` (cheapest), `t = 0` gives `w = max_cost` (costliest).
/// * `window_size` - Odd local window width used for non-coarsest levels
///   (e.g. 3 gives an effective 6×6 current-level window).
/// * `outer_window` - Odd coarsest-level window width used to set the long-range
///   search reach. Must be ≥ `window_size`.
/// * `offsets` - (row, col) of the tile's top-left pixel in the full raster, in base pixels.
/// * `window_mode` - "circular" for source-centered circular annuli or
///   "square" for source-centered square annuli.
/// * `traversal` - Optional 2D array (same shape as `condition`) of pre-inverted, [0, 1]
///   traversal values (high = easy passage, i.e. `1 - resistance`) used only for the path
///   weight `w`. `None` falls back to `condition`, giving identical output. Indicator
///   values (habitat area and the condition multiplier) always use `condition`, not this.
/// * `pa_to_pa` - PARC edition only. When `true`, only nodes on a protected area are
///   counted as destinations (weighted by their protected fraction); paths still route through
///   the non-PA landscape. An isolated PA scores 0. When `false`, all reachable nodes count.
/// * `pa_mask` - Optional 2D boolean array for `pa_to_pa`: `false` marks protected cells, in place
///   of `mask`, so that protected cells around the focal cells count as destinations.
/// * `n_threads` - Optional number of CPU threads to use. If `None`, all available
///   cores are used.
/// * `nodata_crossing` - `"strict"` (default), `"landmass"`, or `None` for the legacy NoData
///   handling of 2.x; see `connectivity_core::CrossingMode`.
/// * `crossing_width` - Widest NoData gap crossed, in kilometres (finite, >= 0; default 0.5).
/// * `crossing_cost` - Path weight of crossed NoData per unit distance (finite, >= 1; default
///   4), independent of `max_cost`: 1 costs as much as intact land.
/// * `radius_km` - Radius of the whole window in kilometres, instead of `outer_window`, or `None`.
///   Geographic coordinates also need `lat_correction`.
/// * `lat_correction` - Widen the coarsest level's window along columns to reach as many
///   kilometres as along rows, on geographic coordinates.
///
/// The crossing defaults are those of `connectivity_core::Config::default()`, which the module
/// exposes as `DEFAULT_CROSSING`.
///
/// # Returns
/// A 2D array of connectivity values for each cell at the native resolution.
#[pyfunction(signature = (condition, mask, transgrid_list, transforms, levels, lambdas, is_geo, max_cost, window_size, outer_window, offsets, traversal=None, n_threads=None, window_mode="circular", pa_to_pa=false, nodata_crossing=Some("strict"), crossing_width=0.5, crossing_cost=4.0, radius_km=None, lat_correction=false, pa_mask=None))]
// Spelled out because PyO3 shows the `Some("strict")` default as `...`
#[pyo3(text_signature = "(condition, mask, transgrid_list, transforms, levels, lambdas, is_geo, max_cost, window_size, outer_window, offsets, traversal=None, n_threads=None, window_mode='circular', pa_to_pa=False, nodata_crossing='strict', crossing_width=0.5, crossing_cost=4.0, radius_km=None, lat_correction=False, pa_mask=None)")]
fn connectivity(
    py: Python<'_>,
    condition: &Bound<PyAny>,
    mask: &Bound<PyAny>,
    transgrid_list: &Bound<PyAny>,
    transforms: &Bound<PyAny>,
    levels: Vec<usize>,
    lambdas: Vec<f32>,
    is_geo: bool,
    max_cost: f32,
    window_size: i32,
    outer_window: i32,
    offsets: (usize, usize),
    traversal: Option<Bound<PyAny>>,
    n_threads: Option<usize>,
    window_mode: &str,
    pa_to_pa: bool,
    nodata_crossing: Option<&str>,
    crossing_width: f32,
    crossing_cost: f32,
    radius_km: Option<f64>,
    lat_correction: bool,
    pa_mask: Option<Bound<PyAny>>,
) -> PyResult<Py<PyArray2<f32>>> {
    // Get the Numpy array
    let cond_array = extract::to_array(condition)
        .map_err(|er| PyRuntimeError::new_err(format!("Reading condition failed: {er}")))?;

    // Convert Python list into a native Rust Vec<Array3<f32>> or None
    let trans_arrays: Option<Vec<Array3<f32>>> = if transgrid_list.is_none() {
        None
    } else {
        // `None` items are skipped
        let arrays: Vec<Array3<f32>> = transgrid_list
            .cast::<PyList>()?
            .iter()
            .filter_map(|item| extract::to_array_3d(&item).transpose())
            .collect::<anyhow::Result<_>>()
            .map_err(|er| PyRuntimeError::new_err(format!("Reading transgrids failed: {er}")))?;

        (!arrays.is_empty()).then_some(arrays)
    };

    // Convert the tranform of each level for coordinate and distance calcaulations
    let transform_map: HashMap<i32, Affine> =
        extract::to_transform_map(transforms).map_err(|er| {
            PyRuntimeError::new_err(format!("Faild getting transform information: {er}"))
        })?;

    let mask_array = extract::to_mask(mask)
        .map_err(|er| PyRuntimeError::new_err(format!("Reading mask failed: {er}")))?;
    let pa_mask = pa_mask
        .map(|obj| extract::to_mask(&obj))
        .transpose()
        .map_err(|er| PyRuntimeError::new_err(format!("Reading pa_mask failed: {er}")))?;

    // Optional traversal raster (resistance-derived; pre-inverted Python-side). `None` when
    // absent, in which case the graph weight falls back to condition.
    let trav_array: Option<Array2<f32>> = match traversal {
        Some(obj) => extract::to_array(&obj)
            .map_err(|er| PyRuntimeError::new_err(format!("Reading traversal failed: {er}")))?,
        None => None,
    };

    let window_mode = WindowMode::parse(window_mode).map_err(PyValueError::new_err)?;
    let crossing = match nodata_crossing {
        Some(mode) => Some(Crossing {
            mode: CrossingMode::parse(mode).map_err(PyValueError::new_err)?,
            width: crossing_width,
            cost: crossing_cost,
        }),
        None => None,
    };

    // Set the number of cores for parallel processing with Rayon
    // Use a local pool to safely control exact number of core
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(n_threads.unwrap_or(num_cpus::get()).max(1))
        .build()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    // The core requires a condition array; a missing one fails as the core call used to
    let Some(cond_array) = cond_array else {
        return Err(PyRuntimeError::new_err(
            "Connectivity failed: No base level (key=1) in condition array",
        ));
    };
    let inputs = Inputs {
        condition: &cond_array,
        mask: &mask_array,
        traversal: trav_array.as_ref(),
        transgrids: trans_arrays.as_deref(),
        transforms: &transform_map,
    };
    let config = Config {
        levels: &levels,
        lambdas: &lambdas,
        is_geo,
        max_cost,
        window_size,
        outer_window,
        radius_km,
        lat_correction,
        offsets,
        window_mode,
        pa_to_pa,
        pa_mask: pa_mask.as_ref(),
        crossing,
    };

    // Core connectivity function. The inputs are owned Rust arrays, so the GIL is released
    // while it runs and other Python threads keep going.
    let outarray: Array2<f32> = py
        .detach(|| pool.install(|| connectivity_core::connectivity(&inputs, &config)))
        .map_err(|er| PyRuntimeError::new_err(format!("Connectivity failed: {er}")))?;

    Ok(outarray.to_pyarray(py).unbind())
}


/// Compute the proportion of each raster pixel covered by a (multi)polygon.
///
/// # Arguments
/// * `polygons` - Python list of `(exterior_xy, [hole_xy, ...])` tuples, where each
///   ring is an `(N, 2)` float64 numpy array of (x, y) world-coordinate vertices.
///   Polygons are assumed already-unioned on the Python side.
/// * `transform` - Affine 6-tuple `(a, b, c, d, e, f)` of the reference raster.
/// * `shape` - Output raster shape `(nrows, ncols)`.
/// * `n_threads` - Optional number of CPU threads to use. If `None`, all available
///   cores are used.
///
/// # Returns
/// A 2D float32 array of shape `shape` with values in [0, 1].
#[pyfunction(signature = (polygons, transform, shape, n_threads=None))]
fn pixel_coverage(
    py: Python<'_>,
    polygons: &Bound<PyAny>,
    transform: (f64, f64, f64, f64, f64, f64),
    shape: (usize, usize),
    n_threads: Option<usize>,
) -> PyResult<Py<PyArray2<f32>>> {
    let rings = extract::to_polygon_rings(polygons)
        .map_err(|er| PyRuntimeError::new_err(format!("Reading polygons failed: {er}")))?;
    let tr: Affine = transform.into();
    let (nrows, ncols) = shape;

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(n_threads.unwrap_or(num_cpus::get()).max(1))
        .build()
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    // The rings are owned Rust data, so the GIL is released during the computation
    let outarray =
        py.detach(|| pool.install(|| connectivity_core::pixel_coverage(&rings, &tr, nrows, ncols)));

    Ok(outarray.to_pyarray(py).unbind())
}

#[pymodule(gil_used = true)]
fn rust_conn(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(connectivity, m)?)?;
    m.add_function(wrap_pyfunction!(pixel_coverage, m)?)?;
    // The engine's version, which run logs record
    m.add("CORE_VERSION", connectivity_core::VERSION)?;
    // How far strict NoData crossing routes, over the window's reach: tiles need that much context
    m.add("ROUTING_REACH", connectivity_core::ROUTING_REACH)?;
    // The engine's default NoData crossing, (mode, width in km, cost); None if it ever defaults to
    // the legacy handling. connectedness() and beri() widen the width to 1 km
    let crossing = Config::default().crossing.map(|c| {
        let mode = match c.mode {
            CrossingMode::Landmass => "landmass",
            CrossingMode::Strict => "strict",
        };
        (mode, c.width as f64, c.cost as f64)
    });
    m.add("DEFAULT_CROSSING", crossing)?;
    Ok(())
}
