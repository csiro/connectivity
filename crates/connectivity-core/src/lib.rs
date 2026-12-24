//! Efficient multi-resolution least-cost algorithm for connectivity-based biodiversity
//! indicators on in-memory raster arrays.
//!
//! This is the numerical engine shared by the Python package
//! [`eco-connectivity`](https://pypi.org/project/eco-connectivity/) and the R package
//! [`connectivity`](https://github.com/csiro/connectivity/tree/main/r/connectivity). For every
//! unmasked focal cell of a raster tile, the [`connectivity`] function computes
//! - habitat or PARC **connectedness**, when no transgrids are given, or
//! - the Bioclimatic Ecosystem Resilience Index (**BERI**), when transgrids are given,
//!
//! and [`pixel_coverage`] computes the fraction of each pixel covered by polygons, e.g. to
//! build protected-area proportion rasters. The crate has no Python, R, GDAL or file I/O
//! dependencies: callers read rasters and pass plain [`ndarray`] arrays.
//!
//! # Method
//! Each level `L` of [`Config::levels`] aggregates `L x L` base pixels into overview cells.
//! Around a focal pixel, every level contributes the overview cells of an annulus (see
//! [`Config::window_size`]), so detail is kept near the cell and distant areas are coarse.
//! These cells form a graph with queen-neighbour edges within a level and links from the rim
//! of each level to the next coarser one. Two least-cost searches from the focal cell give, for
//! every reached cell `v`, the condition-adjusted path length `a_v` and the intact path length
//! `g_v` in kilometres: an edge into `v` of length `d` costs `w_v * d` and `d`, with
//! `w_v = 1 + (max_cost - 1) * (1 - t_v)` for traversal value `t_v` (crossable NoData costs
//! [`Crossing::cost`] instead, in both paths; see NoData). With `q_v` the condition, `A_v` the
//! habitat area weight and `p_v` the protected fraction (1 unless [`Config::pa_to_pa`]),
//! connectedness for one lambda is
//!
//! `sum_v exp(-a_v / lambda) q_v p_v A_v / sum_v exp(-g_v / lambda) A_v`.
//!
//! BERI uses Gaussian kernels `exp(-(x / lambda)^2 / 283.465)` instead, without `p_v`, and
//! weights each scenario's numerator by that scenario's climate similarity and the
//! denominator by the current climate's. A similarity is `exp(-L1 distance)` between the
//! focal cell's current-climate bands and the cell's scenario bands, and scenario
//! numerators are aggregated as `0.5 * (mean + min)` over all scenarios, current climate
//! included. The output is the mean over [`Config::lambdas`]. BERI has no upper bound: it exceeds
//! 1 where future similarities exceed current ones. A similarity below the smallest f32, an L1
//! distance above about 103, counts as 0.
//!
//! **Precision.** Lengths, means and weights are stored in f32; path lengths, coarse means and the
//! sums of a score are accumulated in f64, so rounding does not grow with the number of cells or
//! steps. Connectedness of intact land (condition and traversal 1, without target gating) is
//! exactly 1, at any resolution and lambda. Versions up to 0.3.0 rounded path costs to 10 m for
//! routing and summed in f32, so their results differ slightly from these.
//!
//! The coarsest level's annulus ends at [`Config::outer_window`] of its cells, or at
//! [`Config::radius_km`]. The cells of geographic grids narrow towards the poles, and
//! [`Config::lat_correction`] widens that outermost boundary along columns to the distance it
//! reaches along rows. Finer levels keep their windows, so at higher latitudes coarser cells start
//! at shorter distances along columns, and only the number of coarsest cells grows.
//!
//! # NoData
//! NaN condition cells (NoData, e.g. sea, lakes or rivers in global condition data) never carry
//! habitat area. [`Config::crossing`] sets how the graph treats them:
//! - [`CrossingMode::Strict`], the default (`Config::default()` sets a width of 0.5 km and a cost
//!   of 4): no gap wider than [`Crossing::width`] is crossed anywhere, including rivers and inlets
//!   inside one landmass; routes around a barrier are kept, also where they leave the window.
//! - [`CrossingMode::Landmass`]: separate landmasses are linked only across gaps at most
//!   [`Crossing::width`] kilometres wide; within one landmass the graph is as with `None`.
//! - `None`, the legacy handling (the only one before 0.3.0): NoData is left out at level 1, but an
//!   overview cell is valid when any of its base cells is finite and coarse cells are linked by
//!   position alone, so coarse levels link land on both sides of a gap narrower than about twice
//!   their size, at no cost. Whether a focal cell uses such a link depends on its window, so a
//!   compact island near other land can have a linked part and a sealed part.
//!
//! **Routes beyond the window.** Under strict crossing, a second search follows where a window misses
//! land that touching traversable cells link to its focal cell. Its routes may use cells of the coarsest
//! level up to [`ROUTING_REACH`] times the window's reach, and step back to finer levels. Only land inside
//! the window counts, and land found this way counts less the farther out its routes must go, in the
//! numerator and denominator alike: from full weight at the window's edge to none at the end of that
//! reach. Without it, all the land behind a narrow crossing would drop out at once where the crossing
//! leaves the window, in a ring around the crossing. What the first search reaches keeps its paths and
//! weight.
//!
//! In both modes NoData in permitted gaps is crossed at path weight [`Crossing::cost`] per unit
//! distance, independent of condition, traversal and [`Config::max_cost`], and adds no habitat
//! area, protected fraction or climate similarity; it facilitates movement only. Lakes and rivers
//! are part of the intact landscape, so the intact path `g_v` crosses them at the same cost as the
//! adjusted path `a_v`, with only land counted as intact: on fully intact land under unchanged
//! climate both paths are equal and the score is 1 whatever the cost, while the cost still makes
//! habitat across water count for less, in the numerator and denominator alike. Outputs without
//! NoData are identical to `None`. A strict mode with a width of 0 crosses no gap, so its cost
//! has no effect, but it is not `None`: coarse cells are still split into pieces linked only where
//! their base cells touch, so coarse levels never link land across NoData. See [`Crossing`] for
//! how gaps are measured and how tiles behave.
//!
//! The default width and cost are provisional general-purpose assumptions that allow limited
//! crossing of narrow gaps, not calibrated ecological thresholds; wider gaps or other costs are
//! sensitivity scenarios for the caller to choose.
//!
//! The modes cost extra setup and memory: group labels for the cells of every level (about
//! 5.3 bytes per base cell), in strict mode three bytes per coarse cell plus a table of cells
//! holding several pieces, and with permitted gaps the crossable cells and their share
//! of each coarse cell (one byte per base cell, 1.3 for the coarse levels, and four more during setup).
//! Strict mode also builds graphs more slowly: whole connectedness runs on a 450 m test raster
//! (levels 1 to 32, window size 5, 8 threads) took about 1.15 to 1.25 times as long as without a
//! mode at widths of 0 to 1.8 km, and landmass mode about 1.1 times. Routes beyond the window
//! add to strict mode's time: 1.3 to 1.9 times on three rasters broken up by water or NoData, and 1.03
//! times on one without any.
//!
//! # Inputs
//! All 2-D arrays are `(rows, cols)` grids of one tile with the same shape, indexed
//! `[[row, col]]` from the tile's top-left pixel; NaN marks missing values. Transgrids add a
//! trailing band axis. See [`Inputs`] for each array.
//!
//! **Coordinates and units.** [`Affine`] maps (row, col) pixel centres to world coordinates.
//! Projected grids (`is_geo = false`) must be in metres; geographic grids (`is_geo = true`)
//! are longitude/latitude in degrees, with great-circle distances on a 6371 km sphere and
//! habitat area weighted by cos(latitude). Distances and lambdas are in kilometres.
//! Transform tuples follow the rasterio/`affine` order `(a, b, c, d, e, f)`, i.e.
//! `x = a * col + b * row + c` and `y = d * col + e * row + f`, not GDAL's geotransform order.
//!
//! **Geographic grids.** Path lengths are great-circle distances, but windows are shapes of whole
//! cells, which narrow towards the poles. [`Config::lat_correction`] widens the coarsest level's
//! outer boundary by the cosine of the focal cell's latitude alone. The window then covers the area
//! of a circle of its radius (within 0.03% up to 500 km), but its reach differs with direction, most
//! of all towards and away from the pole: a radius of 300 km reaches 295 to 305 km at 60 degrees, 290
//! to 310 km at 75 and 266 to 328 km at 85, and one of 500 km reaches 400 to 571 km at 85. The limit
//! of 85 degrees bounds the size of windows and is no guarantee of accuracy: for large radii at high
//! latitudes, project the raster to a suitable coordinate system. The finer levels' windows are not
//! corrected.
//!
//! **Tiles and offsets.** [`Config::offsets`] is the global `(row0, col0)` of the tile's
//! top-left pixel in the full raster. Overview cells are anchored to the full raster's grid:
//! level-`L` cell `(R, C)` covers global base rows `R * L .. (R + 1) * L` and columns
//! `C * L .. (C + 1) * L`, and a tile's level-`L` grid covers every such cell that intersects
//! the tile, averaging only the tile's pixels in cells cut by its edge. The level-`L`
//! transform must map that grid ([`level_transforms`] builds it from the full raster's base
//! transform), so tiles evaluated separately with enough context around their cores join
//! without seams (see [`Crossing`], Tiles).
//!
//! # Caller responsibilities
//! The core aggregates overviews from base-resolution arrays: averages of condition,
//! traversal and transgrids, habitat area weights (valid-cell counts, or cos-latitude areas)
//! and protected fractions (shares of valid cells; on geographic grids a share times the area
//! weight is the protected area only as far as latitude hardly varies within the coarse cell).
//! Callers, such as the Python package, remain responsible for:
//! - reading rasters, detecting geographic CRSs, converting nodata to NaN and scaling
//!   condition, protected-area (PA) and resistance values to [0, 1];
//! - planning tiles, their context padding and read windows, and passing matching offsets
//!   and level transforms;
//! - building the mask from polygons, nodata and, for PARC, non-protected cells;
//! - PARC preparation: `condition = max(condition, pa)` and a mask that also covers cells where
//!   `!(pa > 0 && condition is finite)`; those cells alone, over the whole tile, are
//!   [`Config::pa_mask`] where the mask leaves out more, such as the context around a tile's core;
//! - resistance surfaces: `traversal = clip(1 - resistance, 0, 1)`, falling back to condition
//!   where resistance is missing and NaN where condition is missing;
//! - BERI inputs: current-climate transgrid first, then future scenarios, bands last;
//! - normalising levels (add 1, round to powers of two) and requiring
//!   `outer_window >= window_size`, as the Python wrappers do before calling: the core rejects
//!   levels that do not form a continuous sequence with an error, but uses `window_size` for a
//!   smaller `outer_window`;
//! - post-processing: Connected Habitat for habitat (not PARC) connectedness with Python's
//!   `option` 1 (connectedness), 2 (condition x connectedness) or 3 (the default,
//!   sqrt(condition x connectedness)); cropping tiles back to their polygons; writing rasters.
//!
//! # Threads and memory
//! Work runs on the current [Rayon](https://docs.rs/rayon) thread pool: the global pool, or
//! the pool of an enclosing `ThreadPool::install`, which is how the Python binding applies
//! `n_threads`. Outputs are identical for any thread count on the same build and
//! platform. Each pool thread reuses a graph buffer. For planning, allow about 520 bytes per
//! cell in the box enclosing an 8 × 8 block's windows at each level, summed across levels. Under
//! strict crossing allow 680, with the coarsest level's box as wide as routes reach.
//! This assumes one node per cell. In highly fragmented [`CrossingMode::Strict`] landscapes,
//! separate pieces within a coarse cell can require many nodes, increasing both per-thread
//! buffers and shared connectivity tables. Wide windows can take gigabytes per thread even on
//! continuous land. Use fewer threads to reduce graph memory and smaller tiles to reduce raster
//! memory. These estimates do not bound peak use.
//!
//! Besides inputs, overviews and outputs, allow up to 128 MiB for shared window templates and
//! distance tables. Each thread may cache up to 1 MiB of intact denominators and, with
//! [`Config::lat_correction`] on a geographic grid, up to 8 MiB of area fractions, or 16 MiB under
//! strict crossing.
//!
//! # Example
//! ```
//! use connectivity_core::ndarray::Array2;
//! use connectivity_core::{connectivity, level_transforms, Config, Inputs};
//!
//! // A 24 x 24 tile at the top-left of a projected raster with 100 m pixels
//! let condition = Array2::from_shape_fn((24, 24), |(i, j)| ((i * 7 + j * 3) % 10) as f32 / 10.0);
//! let mask = condition.mapv(f32::is_nan);
//! let levels = [1, 2, 4];
//! let base = (100.0, 0.0, 500_000.0, 0.0, -100.0, 6_000_000.0);
//! let transforms = level_transforms(base, &levels, (0, 0));
//! let inputs = Inputs {
//!     condition: &condition,
//!     mask: &mask,
//!     traversal: None,
//!     transgrids: None,
//!     transforms: &transforms,
//! };
//! let config = Config { levels: &levels, outer_window: 5, ..Config::default() };
//! let out = connectivity(&inputs, &config).unwrap();
//! assert_eq!(out.dim(), (24, 24));
//! assert!(out.iter().all(|v| (0.0..=1.0).contains(v)));
//! ```
mod affine;
mod block;
mod builder;
mod climate;
mod core;
mod coverage;
mod crossing;
mod distances;
mod gate;
mod graph;
mod halo;
#[cfg(test)]
mod legacy;
mod metrics;
mod overview;
mod routing;
mod strict;
mod tables;
mod template;
#[cfg(test)]
mod testkit;
#[cfg(test)]
mod utils;
#[cfg(test)]
mod verify;
#[cfg(test)]
mod island;
#[cfg(test)]
mod radius;
mod window;

pub use affine::{level_transforms, Affine};
pub use coverage::{pixel_coverage, Polygon};
pub use halo::ROUTING_REACH;
/// The `ndarray` version of this crate's array types.
pub use ndarray;
pub use window::WindowMode;

/// This crate's version, such as `"0.2.1"`, for callers that record which engine produced a
/// result, as the run logs of the Python and R packages do.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

use ndarray::{Array2, Array3};
use std::collections::HashMap;

/// Borrowed arrays of one tile for [`connectivity`]. 2-D arrays share the `(rows, cols)`
/// shape of `condition`.
#[derive(Clone, Copy, Debug)]
pub struct Inputs<'a> {
    /// Habitat condition in [0, 1], with higher values for better condition. It sets
    /// each destination's value and habitat area, and the path weights unless `traversal` is
    /// given. NaN cells (NoData) carry no habitat area and coarser overview cells average the
    /// finite cells they contain; how the graph treats NoData is set by [`Config::crossing`]
    /// (see the crate docs, NoData).
    pub condition: &'a Array2<f32>,
    /// `true` skips a focal cell, whose output stays NaN. Masked cells with finite condition
    /// still serve as destinations and path cells. Under [`Config::pa_to_pa`], `false` also
    /// marks protected cells, unless [`Config::pa_mask`] does. Unmasked cells with NaN condition
    /// reach nothing and score 0, so callers normally mask them.
    pub mask: &'a Array2<bool>,
    /// Optional traversal values in [0, 1], high for easy passage (e.g. `1 - resistance`),
    /// used only for path weights. `None` uses condition; cells whose traversal overview is
    /// NaN fall back to condition.
    pub traversal: Option<&'a Array2<f32>>,
    /// BERI scenarios: the current climate first, then future scenarios. Each array is
    /// `(rows, cols, bands)` with condition's rows and columns and the same bands in the same
    /// order; any memory layout works, e.g. a band-major view, but an array in standard layout
    /// (each cell's bands contiguous) is used in place, while another is copied once. A cell whose
    /// bands are not all finite has similarity 0. `None` or an empty slice computes connectedness
    /// instead.
    pub transgrids: Option<&'a [Array3<f32>]>,
    /// Transform of each level's grid, keyed by level; see [`level_transforms`].
    pub transforms: &'a HashMap<i32, Affine>,
}

/// How NoData cells may be crossed; see [`Crossing`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CrossingMode {
    /// Landmasses: land and crossable NoData that touch form groups, and a focal cell reaches
    /// only cells of its own group. Groups farther apart than the width are never linked;
    /// within a group the graph is as without a crossing mode, so coarse levels still link
    /// land across wider water inside one landmass (an inlet, or a river whose banks join).
    Landmass,
    /// Strict gap width: every overview cell is split into pieces, the 8-connected groups of
    /// its land and crossable cells, and pieces are linked only where their base cells touch
    /// (or, diagonally, both touch one piece of a cell sharing their corner, whose water an edge
    /// between two pieces of land then pays for). Every path then follows a base-resolution route
    /// that crosses no gap wider than the width, inside a landmass as well as between landmasses;
    /// routes around a barrier are kept. This sets which land is reached, not how far the route is:
    /// path lengths are measured between coarse cell centres, as without a crossing mode, so a route
    /// that winds inside one coarse cell, such as along a meandering corridor, counts only the
    /// distance between centres.
    Strict,
}

impl CrossingMode {
    /// Parse `"landmass"` or `"strict"`, ignoring case and surrounding whitespace. The error is
    /// the message the Python binding raises as `ValueError`.
    pub fn parse(value: &str) -> Result<Self, String> {
        match value.trim().to_ascii_lowercase().as_str() {
            "landmass" => Ok(Self::Landmass),
            "strict" => Ok(Self::Strict),
            other => Err(format!("Invalid nodata_crossing '{other}'. Expected 'landmass' or 'strict'.")),
        }
    }
}

/// NoData crossing settings for [`Config::crossing`].
///
/// Land is linked across NoData (NaN condition) wherever two shores lie at most `width` kilometres
/// apart. A crossing is a straight line between two land cells, as long as the distance between their
/// nearest edges. It is permitted when that is at most `width` and the circle with the crossing as its
/// diameter touches no other land: land inside the circle is a stepping stone, crossed to and from
/// instead. The NoData cells on the line or centred in the circle are crossable: they are traversable
/// at path weight `cost`, carry no habitat area, are never destinations and have no protected
/// fraction or climate similarity. Other NoData stays out of the graph, whatever its value in
/// [`Inputs::traversal`].
///
/// Crossings are found once, at base resolution. Land joined by a chain of gaps of at most `width` is
/// always linked, and a larger `width` never parts land or closes a crossable cell. (Scores can still
/// fall as `width` grows, since more land is reached.) Rivers and channels up to `width` wide are
/// crossable throughout, while right-angled corners, one-cell bays and square ponds of a coast are not.
/// `width` limits each crossing, not the water on a whole route, which may cross from island to
/// island, or follow a narrow channel.
///
/// Distances follow the grid: exact on projected grids, rotated ones included, while sheared grids return
/// an error. On geographic grids a crossing is measured with the cell width at the latitude of its
/// midpoint. Up to 70 degrees of latitude and cells of 1/120 degree, whether land is linked then agrees
/// with distances on the sphere except for gaps within 0.1% of `width`. Nearer the poles or on coarser
/// cells the difference can be larger, so use a projected grid there when a gap close to `width` matters.
///
/// Path weights: an overview cell, or a part of one, holding land and crossable NoData has the
/// mean of their weights over its cells with a weight: crossable cells at `cost`, land at
/// `1 + (max_cost - 1) * (1 - t)` for its mean traversal value `t`, as the overviews average
/// traversal values. Its weight in the intact reference path is the same mean with land at 1, so
/// crossable NoData costs `cost` in both paths and only the land's condition separates them.
///
/// BERI: a coarse cell's climate is the mean of its land (finite condition) cells' bands, as for
/// each part of a cell holding several, so land that cannot be reached never changes a score.
/// Without a crossing mode it is the mean over every cell with climate values.
///
/// Tiles: crossings are found and landmasses labelled from the tile's own cells, and the tile's edge is
/// not a shore. A tile therefore matches a whole-raster run at focal cells whose window lies at least
/// `width` and one cell inside the tile edge, and in [`CrossingMode::Landmass`] only where land joined
/// outside the tile does not matter (it counts as separate). In [`CrossingMode::Strict`] the same holds
/// for the reach of routes, [`ROUTING_REACH`] times the window's, plus one cell of the coarsest level.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Crossing {
    pub mode: CrossingMode,
    /// Longest crossing, in kilometres, finite and `>= 0`; 0 permits none. Gaps are compared with it
    /// within one part in a million, whatever the cell size, so a gap exactly as wide as it is crossed.
    pub width: f32,
    /// Path weight of crossable NoData per unit distance, finite and `>= 1`: 1 costs as much as
    /// intact land (traversal value 1), 4 four times as much. It is independent of condition,
    /// traversal values and [`Config::max_cost`], and may exceed `max_cost`. The intact reference
    /// path pays it too, so it never lowers the score of intact land by itself.
    pub cost: f32,
}

/// Settings of one [`connectivity`] call. `Config::default()` gives the defaults of the Python
/// package (3.0), with level 1 included as the core requires, except `window_size`: 3 here, 5 in
/// the Python and R packages. Its crossing is strict, with a width of 0.5 km and a cost of 4.
#[derive(Clone, Copy, Debug)]
pub struct Config<'a> {
    /// Overview levels in base pixels per overview cell: powers of two forming a continuous
    /// sequence that includes 1, such as `[1, 2, 4, 8, 16, 32]`, in any order.
    pub levels: &'a [usize],
    /// Dispersal kernel bandwidths in kilometres, finite and above 0; the output is the mean of their
    /// scores. An empty slice scores every evaluated cell 0.
    pub lambdas: &'a [f32],
    /// Whether transforms are geographic (degrees) rather than projected (metres).
    pub is_geo: bool,
    /// Relative cost of crossing a fully degraded cell, finite and at least 1: a cell with traversal
    /// value `t` has path weight `1 + (max_cost - 1) * (1 - t)`, so `t = 1` costs 1 and `t = 0`
    /// costs `max_cost`.
    pub max_cost: f32,
    /// Positive odd window size of every level but the coarsest. The level-`L` annulus spans
    /// `L * window_size / 2` to `L * window_size` base pixels from the focal pixel centre, and
    /// level 1 is the disc of radius `window_size`; in square mode these are half-widths.
    pub window_size: i32,
    /// Odd window size of the coarsest level `L`, whose annulus reaches `L * outer_window`
    /// base pixels. Values below `window_size` use `window_size`. Ignored with `radius_km`.
    pub outer_window: i32,
    /// Radius of the whole window in kilometres (a half-width in square mode), instead of
    /// `outer_window`: the coarsest level's annulus ends at this distance, wherever it falls, and
    /// cells cut by it count with their covered area fraction. The other levels keep their windows,
    /// so the radius must exceed the reach of the level before the coarsest, along rows and columns
    /// and, on geographic grids, at the latitude of every focal cell. Geographic grids also need
    /// `lat_correction`.
    pub radius_km: Option<f64>,
    /// On geographic grids, widen the coarsest level's window along columns to reach as many
    /// kilometres as along rows, with `outer_window` or `radius_km`. The width follows the focal
    /// cell's latitude, up to 85 degrees (focal cells beyond return an error; other cells may lie
    /// beyond). One latitude for the whole window makes the boundary approximate, the more so for
    /// large radii at high latitudes (see the crate docs, Geographic grids). The other levels keep
    /// their windows of whole cells, which narrow towards the poles, so coarser cells start at
    /// shorter distances along columns. It has no effect on projected grids.
    pub lat_correction: bool,
    /// Global `(row0, col0)` of the tile's top-left pixel in the full raster, in base pixels;
    /// `(0, 0)` for a whole raster.
    pub offsets: (usize, usize),
    /// Circular or square annuli.
    pub window_mode: WindowMode,
    /// PARC target gating: only protected destinations, weighted by each overview cell's
    /// protected fraction (unmasked share of its valid pixels), count in the connectedness
    /// numerator. Paths and the denominator are unchanged, and a focal cell that reaches no
    /// protected destination scores 0. For BERI it only makes focal cells without neighbours
    /// score 0; Python's `beri()` never sets it.
    pub pa_to_pa: bool,
    /// Protected cells for `pa_to_pa`, where they are not all focal cells: `false` marks a protected
    /// cell and `true` any other, in place of [`Inputs::mask`], with its shape. A tile's caller needs
    /// it to count protected destinations around the cells it computes. `None` uses `Inputs::mask`.
    pub pa_mask: Option<&'a Array2<bool>>,
    /// NoData crossing; `None` is the legacy handling of 0.2 and earlier, not the default (see
    /// the crate docs, NoData, and [`Crossing`]).
    pub crossing: Option<Crossing>,
}

impl Default for Config<'_> {
    fn default() -> Self {
        Self {
            levels: &[1, 2, 4, 8, 16, 32],
            lambdas: &[2.0, 20.0, 200.0],
            is_geo: false,
            max_cost: 2.0,
            window_size: 3,
            outer_window: 9,
            radius_km: None,
            lat_correction: false,
            offsets: (0, 0),
            window_mode: WindowMode::Circular,
            pa_to_pa: false,
            pa_mask: None,
            crossing: Some(Crossing { mode: CrossingMode::Strict, width: 0.5, cost: 4.0 }),
        }
    }
}

/// Connectedness, or BERI when [`Inputs::transgrids`] is non-empty, of every unmasked cell.
///
/// Returns an array with the shape of [`Inputs::condition`]: NaN where the mask is `true`,
/// otherwise the mean score over [`Config::lambdas`]: in [0, 1] for connectedness, usually so for
/// BERI, and 0 for a cell that reaches no destination.
///
/// # Errors
/// Invalid inputs are checked before any work, whatever the mask, and return an error with
/// one of these messages. The Python binding raises errors as
/// `RuntimeError("Connectivity failed: <message>")`.
/// - A mask, traversal, [`Config::pa_mask`] or transgrid whose rows and columns differ from the
///   condition array's, or a transgrid whose band count differs from the first one's, e.g.
///   `"Dimension mismatch for mask: (12, 14) vs (13, 14)"`,
///   `"Dimension mismatch for key 1: (12, 14) vs (13, 14)"` for traversal and
///   `"Dimension mismatch for transgrid 1: (13, 14, 3) vs (13, 14, 2)"`; transgrids without
///   bands (`"Transgrids must have at least one band"`).
/// - A level that is not a power of two (`"Level 3 is not a power of 2"`), no level 1
///   (`"Base condition level not found!"`), or levels that skip a power of two
///   (`"levels must form a continuous power-of-two sequence"`).
/// - No level-1 transform (`"Missing base-level transform (key=1)."`) or no transform for
///   another level (`"Missing level in Affine set."`).
/// - A condition or traversal value outside [0, 1] that is not NaN, on any cell
///   (`"Condition values must be in [0, 1], with NaN for missing cells, but row 7, column 3 of the
///   tile holds 50"`), a `max_cost` below 1 or not finite (`"max_cost must be a finite number >= 1,
///   got 0.5"`) and a lambda that is not positive and finite (`"Lambdas must be finite numbers of
///   kilometres > 0, got 0"`).
/// - A `window_size` below 1 (`"Window size must be positive"`) or even
///   (`"Window size must be odd-numbered"`), or an even `outer_window >= window_size` without
///   `radius_km` (`"Outer window size must be odd-numbered"`).
/// - A `radius_km` that is not positive and finite
///   (`"radius_km must be a finite number of kilometres > 0, got 0"`), is set without
///   `lat_correction` on a geographic grid (`"radius_km needs lat_correction on geographic grids,
///   whose cells narrow towards the poles"`), or does not extend beyond the window of the level
///   before the coarsest (`"radius_km = 60 leaves level 32 without cells, since the window of level
///   16 already reaches 80 km: use a larger radius or levels up to 16"`) or, with level 1 alone,
///   beyond the focal cell.
/// - Under `lat_correction` on a geographic grid, an unmasked cell beyond 85 degrees latitude.
/// - A coarsest level whose window spans more base cells than an `i32` holds (`"Level 268435456 is too
///   large for a window of 5 cells"`), or windows of more than 357,913,941 cells, which few levels
///   and a very long reach would need (`"A focal cell's window can hold ..."`).
/// - A crossing width that is negative or not finite
///   (`"Crossing width must be a finite number of kilometres >= 0, got -1"`) or a crossing
///   cost below 1 or not finite (`"Crossing cost must be a finite number >= 1, got 0.5"`).
/// - Under a crossing mode, `radius_km` or `lat_correction` on a geographic grid, a base transform
///   on which kilometres cannot be measured along rows and columns: zero or non-finite cell sizes
///   (`"NoData crossing needs finite, non-zero cell sizes in the base transform"`), a sheared
///   grid (`"NoData crossing needs perpendicular rows and columns, but the base transform is
///   sheared: (a, b, d, e) = (1000, 300, 0, -1000)"`) or a geographic grid that is not north-up
///   (`"NoData crossing needs a north-up geographic grid (transform terms b and d of 0), got
///   b = 300, d = 0"`). Rotated projected grids are supported.
///
/// In [`CrossingMode::Strict`], an overview cell holding more than 65,534 separate pieces of
/// land and crossable NoData, which only cells of level 512 and above can and which grows likelier
/// with the level where land is fragmented, returns an error
/// while the call is prepared, before any focal cell: `"Strict NoData crossing allows at most
/// 65534 separate pieces of land and crossable NoData in one overview cell, but a level-512 cell
/// holds more; use levels up to 256"`.
///
/// A path length beyond the largest f32, from an extreme `max_cost` or crossing cost, stops the work
/// on every thread and returns `"Path cost overflow; check max_cost and resistance scaling!"`. So does
/// a BERI score beyond it, `"BERI score too large to represent: ..."`, where cells near a focal cell
/// have future but no current climate values and the current climate is only found hundreds of lambdas
/// away.
pub fn connectivity(inputs: &Inputs, config: &Config) -> anyhow::Result<Array2<f32>> {
    core::conn(inputs, config)
}
