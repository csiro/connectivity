//! NoData crossing: the shared crossing rule and the per-part values used by both modes.
//!
//! NoData cells on permitted crossings between shores at most `width` kilometres apart are crossable
//! (`crossable`): they are traversable at a set path weight (the crossing cost) and carry no habitat
//! area. The rule is applied once at base resolution with distances in kilometres, so it does not
//! depend on the overview grid. Mode 1 (`gate`) groups touching traversable cells into landmasses;
//! mode 2 (`strict`) splits coarse cells into pieces linked only where their base cells touch.
//!
//! Both modes work on a frame that adds `offsets % max_level` empty rows and columns before the
//! tile, so every level's cells are aligned with the frame: level-`L` frame cell `(I, J)` covers
//! frame rows `I * L .. (I + 1) * L`, and its parent is `(I / 2, J / 2)`. The tile's level-`L`
//! cell `(i, j)` is frame cell `(i + pad.0 / L, j + pad.1 / L)`.
use crate::affine::Affine;
use ndarray::parallel::prelude::*;
use ndarray::{Array2, Array3, Axis};
use std::cmp::Ordering;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

/// Values of one part of a coarse cell: a mode 1 group part or a mode 2 piece.
#[derive(Clone, Debug)]
pub struct Part {
    pub cond: f32,  // mean condition of the part's land cells, NaN when it has none
    pub count: f32, // habitat area weight: land cells, or their cos-latitude areas
    pub trav: f32,  // mean finite traversal value of the part's land cells, else its condition
    /// Share of crossable NoData among the part's cells with a path weight (crossable cells and
    /// land with a finite traversal value); NaN when it has neither (`mixed_weight`)
    pub cross: f32,
    pub pa: f32,    // protected fraction of its land cells (PARC gating), else 1
    /// Mean of each scenario's bands over the part's land cells, scenario-major (BERI only)
    pub bands: Box<[f32]>,
}

impl Part {
    /// Condition and area weight of a node: crossable NoData alone has no habitat area.
    #[inline]
    pub fn habitat(&self) -> (f32, f32) {
        if self.count > 0.0 {
            (self.cond, self.count)
        } else {
            (0.0, 0.0)
        }
    }

    #[cfg(test)]
    pub fn bytes(&self) -> usize {
        std::mem::size_of::<Self>() + self.bands.len() * 4
    }
}

/// Path weight of land at traversal value `t` in [0, 1]: 1 at `t = 1` and `max_cost` at `t = 0`. In
/// this form it is exactly 1 on intact land and never below 1, whatever `max_cost`;
/// `(1 - max_cost) * t + max_cost` loses digits to cancellation as `max_cost` grows.
#[inline(always)]
pub fn land_weight(t: f32, max_cost: f32) -> f32 {
    1.0 + (max_cost - 1.0) * (1.0 - t)
}

/// Mean of a node's path weights: a share `cross` of its cells with a path weight are crossable
/// NoData at `cost` per unit distance, the others land at a mean weight of `land`. A share of 0, or
/// NaN for a node without such cells, gives `land`; a share of 1 gives `cost`.
#[inline(always)]
fn share_weight(land: f32, cross: f32, cost: f32) -> f32 {
    if cross > 0.0 {
        if cross >= 1.0 {
            cost
        } else {
            (1.0 - cross) * land + cross * cost
        }
    } else {
        land
    }
}

/// Path weight of a node with crossable NoData in a share `cross` of its cells (`share_weight`) and
/// land at mean traversal value `t`. A share of 0 gives a weight identical to land's without
/// crossable cells; a share of 1 gives `cost` whatever `t`, condition, resistance and `max_cost` are.
#[inline(always)]
pub fn mixed_weight(t: f32, cross: f32, max_cost: f32, cost: f32) -> f32 {
    share_weight(land_weight(t, max_cost), cross, cost)
}

/// Intact reference path weight of the same node: `mixed_weight` with its land intact (weight 1)
/// and its crossable NoData still at `cost`, since lakes and rivers are part of the intact
/// landscape. Exactly 1 for a node without crossable NoData (share 0 or NaN), so the reference
/// path then costs its distance, as without a crossing mode. Never above `mixed_weight`.
#[inline(always)]
pub fn reference_weight(cross: f32, cost: f32) -> f32 {
    share_weight(1.0, cross, cost)
}

/// Running sums of one part, accumulated in f64 as `overview` does, so a part gets the values the
/// overviews would give its cell if it held only that part.
#[derive(Clone, Default)]
pub struct Acc {
    cond: f64,
    land: f64,
    area: f64,
    trav: f64,
    cells: f64, // land cells with a finite traversal value
    cross: f64, // crossable NoData cells
    pa: f64,
    bands: Vec<(f64, f64)>, // sum and finite count per scenario band
}

/// Base-resolution data of one call under a crossing mode, in frame coordinates.
pub struct Base<'a> {
    pub pad: (usize, usize),
    pub land: Array2<bool>,   // finite condition
    pub domain: Array2<bool>, // land or crossable NoData
    pub levels: Vec<i32>,     // ascending, from 1
    #[cfg(test)]
    pub crossable: usize,
    cond: &'a Array2<f32>, // tile
    trav: &'a Array2<f32>, // tile: traversal values of land (NaN elsewhere), or condition
    areas: Option<Vec<f32>>, // cos-latitude area factor of each tile row (geographic grids)
    mask: Option<&'a Array2<bool>>, // PARC gating: `false` marks protected cells
    trans: &'a [Array3<f32>],
}

impl<'a> Base<'a> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        cross: &Array2<bool>,
        cond: &'a Array2<f32>,
        trav: &'a Array2<f32>,
        levels: &[i32],
        offsets: (usize, usize),
        areas: Option<Vec<f32>>,
        mask: Option<&'a Array2<bool>>,
        trans: &'a [Array3<f32>],
    ) -> Self {
        let top = *levels.last().unwrap() as usize;
        let pad = (offsets.0 % top, offsets.1 % top);
        let (h, w) = cond.dim();
        let dim = (h + pad.0, w + pad.1);
        let inside = |(r, c): (usize, usize)| (r >= pad.0 && c >= pad.1).then(|| (r - pad.0, c - pad.1));
        let land = Array2::from_shape_fn(dim, |rc| inside(rc).is_some_and(|ij| cond[ij].is_finite()));
        let domain = Array2::from_shape_fn(dim, |rc| inside(rc).is_some_and(|ij| cond[ij].is_finite() || cross[ij]));
        Self {
            pad,
            land,
            domain,
            levels: levels.to_vec(),
            #[cfg(test)]
            crossable: cross.iter().filter(|&&c| c).count(),
            cond,
            trav,
            areas,
            mask,
            trans,
        }
    }

    /// Frame offset of the tile's cells at level index `l`.
    #[inline]
    pub fn shift(&self, l: usize) -> (usize, usize) {
        let size = self.levels[l] as usize;
        (self.pad.0 / size, self.pad.1 / size)
    }

    /// Rows `r0..r1` and columns `c0..c1` of frame cell (i, j) at level size `size`.
    #[inline]
    pub fn footprint(&self, i: usize, j: usize, size: usize) -> (usize, usize, usize, usize) {
        let (h, w) = self.domain.dim();
        (i * size, ((i + 1) * size).min(h), j * size, ((j + 1) * size).min(w))
    }

    fn bands(&self) -> usize {
        self.trans.first().map_or(0, |t| t.dim().2) * self.trans.len()
    }

    /// Adds traversable frame cell (r, c) to `acc`. Crossable NoData only counts towards the
    /// part's crossing share: it has no traversal value, habitat, protected fraction or climate.
    #[inline]
    pub fn add(&self, acc: &mut Acc, r: usize, c: usize) {
        if !self.land[[r, c]] {
            acc.cross += 1.0;
            return;
        }
        let ij = (r - self.pad.0, c - self.pad.1);
        let t = self.trav[ij];
        if t.is_finite() {
            acc.trav += t as f64;
            acc.cells += 1.0;
        }
        acc.cond += self.cond[ij] as f64;
        acc.land += 1.0;
        acc.area += self.areas.as_ref().map_or(1.0, |a| a[ij.0] as f64);
        if let Some(mask) = self.mask {
            acc.pa += if mask[ij] { 0.0 } else { 1.0 };
        }
        if !self.trans.is_empty() {
            let n = self.trans[0].dim().2;
            if acc.bands.is_empty() {
                acc.bands = vec![(0.0, 0.0); self.bands()];
            }
            for (s, grid) in self.trans.iter().enumerate() {
                for b in 0..n {
                    let v = grid[[ij.0, ij.1, b]];
                    if v.is_finite() {
                        let slot = &mut acc.bands[s * n + b];
                        slot.0 += v as f64;
                        slot.1 += 1.0;
                    }
                }
            }
        }
    }

    pub fn finish(&self, acc: &Acc) -> Part {
        let land = acc.land > 0.0;
        let mut bands = vec![f32::NAN; if land { self.bands() } else { 0 }];
        for (out, &(sum, n)) in bands.iter_mut().zip(&acc.bands) {
            if n > 0.0 {
                *out = (sum / n) as f32;
            }
        }
        let weighted = acc.cells + acc.cross;
        Part {
            cond: (acc.cond / acc.land) as f32, // NaN without land
            count: acc.area as f32,
            // Mean of the finite traversal values of land, else condition
            trav: (if acc.cells > 0.0 { acc.trav / acc.cells } else { acc.cond / acc.land }) as f32,
            // As the `cross` overview averages it: crossable 1, land with a traversal value 0
            cross: (acc.cross / weighted) as f32, // NaN without either
            pa: match self.mask {
                Some(_) if land => (acc.pa / acc.land) as f32,
                Some(_) => 0.0,
                None => 1.0,
            },
            bands: bands.into_boxed_slice(),
        }
    }
}

/// Cell sizes in kilometres: height, and width of each row (it shrinks with latitude on
/// geographic grids). On projected grids they are the lengths of a row and a column step, so a
/// rotated grid keeps its cell sizes; `core::check_crossing` rejects sheared grids and
/// geographic grids that are not north-up.
pub fn cell_km(base: &Affine, rows: usize, is_geo: bool) -> (f64, Vec<f64>) {
    if is_geo {
        // Arc lengths on the 6371 km sphere of `distances::haversine`
        let km = 6371.0 * std::f64::consts::PI / 180.0;
        let widths = (0..rows)
            .map(|r| base.x_scale.abs() * km * base.xy(r as i32, 0).1.to_radians().cos().abs())
            .collect();
        (base.y_scale.abs() * km, widths)
    } else {
        let len = |p: f64, q: f64| if q == 0.0 { p.abs() } else { p.hypot(q) };
        let (height, width) = (len(base.y_scale, base.x_skew), len(base.x_scale, base.y_skew));
        (height / 1000.0, vec![width / 1000.0; rows])
    }
}

/// Relative margin of the crossing test (`crossable`): one part in a million of the width (1 mm per
/// km). It allows for a width rounded to f32 (at most 6e-8 of it) and for rounding in the cell
/// sizes, and depends on neither the cell size nor the tile.
const WIDTH_MARGIN: f64 = 1.0e-6;

/// Two distances are equal when they differ by no more than rounding of the cell sizes can explain, as
/// a share of the terms compared (`Metric::cmp`).
const TIE: f64 = 16.0 * f64::EPSILON;

/// Most rows or columns of a tile: squared distances in half cells then fit i64.
const MAX_SIDE: usize = 1 << 30;

/// Squared height and width in km² of half a cell. Offsets are (rows, columns) in half cells: whole
/// numbers, so two of them are compared without rounding their lengths first.
#[derive(Clone, Copy)]
struct Metric {
    y: f64,
    x: f64,
}

impl Metric {
    /// Squared length in km² of an offset.
    #[inline]
    fn sq(&self, d: (i64, i64)) -> f64 {
        (d.0 * d.0) as f64 * self.y + (d.1 * d.1) as f64 * self.x
    }

    /// Which of two offsets is longer. The squares are subtracted as integers, so lengths that differ
    /// by one part in 10^10, as beside a crossing of 10^5 cells, are still told apart.
    #[inline]
    fn cmp(&self, a: (i64, i64), b: (i64, i64)) -> Ordering {
        let (u, v) = ((a.0 * a.0 - b.0 * b.0) as f64 * self.y, (a.1 * a.1 - b.1 * b.1) as f64 * self.x);
        let d = u + v;
        if d.abs() <= TIE * u.abs().max(v.abs()) {
            Ordering::Equal
        } else if d > 0.0 {
            Ordering::Greater
        } else {
            Ordering::Less
        }
    }

    /// Largest n up to `most` for which the offset (dy, n) is no longer than `d`; -1 when none is.
    #[inline]
    fn across(&self, dy: i64, d: (i64, i64), most: i64) -> i64 {
        let left = (self.sq(d) - (dy * dy) as f64 * self.y).max(0.0);
        let mut n = ((left / self.x).sqrt() as i64).min(most);
        while n < most && self.cmp((dy, n + 1), d) != Ordering::Greater {
            n += 1;
        }
        while n >= 0 && self.cmp((dy, n), d) == Ordering::Greater {
            n -= 1;
        }
        n
    }
}

/// Offset in half cells from lattice coordinate `at` to the nearest edge of cell `cell`, 0 inside it.
#[inline]
fn to_edge(at: i64, cell: i64) -> i64 {
    ((at - 2 * cell).abs() - 1).max(0)
}

/// Land of a tile, with the row of the nearest land cell at or above, and at or below, every cell.
struct Shores<'a> {
    land: &'a [bool],
    dim: (usize, usize),
    up: Vec<u32>,
    down: Vec<u32>,
}

const NO_ROW: u32 = u32::MAX;

impl<'a> Shores<'a> {
    fn new(land: &'a [bool], (h, w): (usize, usize)) -> Self {
        let (mut up, mut down) = (vec![NO_ROW; h * w], vec![NO_ROW; h * w]);
        for i in 0..h {
            for at in i * w..(i + 1) * w {
                up[at] = if land[at] { i as u32 } else if i > 0 { up[at - w] } else { NO_ROW };
            }
        }
        for i in (0..h).rev() {
            for at in i * w..(i + 1) * w {
                down[at] = if land[at] { i as u32 } else if i + 1 < h { down[at + w] } else { NO_ROW };
            }
        }
        Self { land, dim: (h, w), up, down }
    }

    /// Rows of the nearest land cells at or above, and at or below, lattice row `y` in column `j`; the
    /// same row twice where the point lies in a land cell.
    #[inline]
    fn near(&self, y: usize, j: usize) -> [Option<i64>; 2] {
        let w = self.dim.1;
        [self.up[y / 2 * w + j], self.down[y.div_ceil(2) * w + j]].map(|r| (r != NO_ROW).then_some(r as i64))
    }

    /// Whether the circle around lattice point (y, x) that just reaches its nearest land, at offset
    /// `d`, touches exactly two land cells.
    fn two_shores(&self, y: usize, x: usize, m: Metric, d: (i64, i64)) -> bool {
        let last = self.dim.1 as i64 - 1;
        let (at, reach) = (x as i64, m.across(0, d, 2 * last) + 1);
        let mut n = 0;
        for j in ((at - reach).max(0) + 1) / 2..=((at + reach) / 2).min(last) {
            let dx = to_edge(at, j);
            let [a, b] = self.near(y, j as usize);
            for row in [a, b.filter(|_| a != b)].into_iter().flatten() {
                n += (m.cmp((to_edge(y as i64, row), dx), d) != Ordering::Greater) as usize;
            }
            if n > 2 {
                return false;
            }
        }
        n == 2
    }
}

/// Lower envelope of the squared distances from the points of one lattice row to the nearest land of
/// each column (the linear distance transform of Felzenszwalb and Huttenlocher). A cell counts as three
/// parabolas, at its centre and its edges, which together are exact at lattice points.
#[derive(Default)]
struct Envelope {
    sites: Vec<(i64, i64, (i64, i64))>, // lattice column, offset in rows to the land, its cell
    keep: Vec<usize>,                   // sites on the envelope
    from: Vec<f64>,                     // lattice column from which each is the nearest
}

impl Envelope {
    /// The envelope of lattice row `y`, without land farther than `sqrt(r2)` km along its column.
    fn build(&mut self, shores: &Shores, y: usize, m: Metric, r2: f64) {
        self.sites.clear();
        self.keep.clear();
        self.from.clear();
        let mut left: Option<(i64, (i64, i64))> = None; // nearest land of the previous column
        for j in 0..=shores.dim.1 {
            let here = if j < shores.dim.1 {
                let rows = shores.near(y, j).into_iter().flatten();
                rows.map(|r| (to_edge(y as i64, r), (r, j as i64))).min().filter(|s| m.sq((s.0, 0)) <= r2)
            } else {
                None
            };
            // The edge shared by the two columns, then this column's centre
            let edge = left.into_iter().chain(here).min_by_key(|s| s.0);
            self.sites.extend(edge.map(|(dy, cell)| (2 * j as i64 - 1, dy, cell)));
            self.sites.extend(here.map(|(dy, cell)| (2 * j as i64, dy, cell)));
            left = here;
        }
        for (q, &(b, dq, _)) in self.sites.iter().enumerate() {
            let cut = loop {
                let Some(&p) = self.keep.last() else { break f64::NEG_INFINITY };
                let (a, dp, _) = self.sites[p];
                let cut = 0.5 * (a + b) as f64 + (dq * dq - dp * dp) as f64 * (m.y / m.x) / (2 * (b - a)) as f64;
                if cut > *self.from.last().unwrap() {
                    break cut;
                }
                self.keep.pop();
                self.from.pop();
            };
            self.keep.push(q);
            self.from.push(cut);
        }
    }

    /// Calls `f(x, offset, cell)` for the first `columns` points of the row, with the nearest land cell
    /// and the offset to its edge; not at all when no land is in reach.
    fn walk(&self, columns: usize, m: Metric, mut f: impl FnMut(usize, (i64, i64), (i64, i64))) {
        const SLIP: f64 = 1.0e-6; // far above the rounding of `from`, and below the spacing of its values
        if self.keep.is_empty() {
            return;
        }
        let at = |k: usize, x: usize| {
            let (pos, dy, cell) = self.sites[self.keep[k]];
            ((dy, (x as i64 - pos).abs()), cell)
        };
        let mut k = 0;
        for x in 0..columns {
            while k + 1 < self.keep.len() && self.from[k + 1] < x as f64 - SLIP {
                k += 1;
            }
            let mut best = at(k, x);
            // Where the nearest land changes at x itself, the lengths decide
            if k + 1 < self.keep.len() && self.from[k + 1] < x as f64 + SLIP {
                let next = at(k + 1, x);
                if m.cmp(next.0, best.0) == Ordering::Less {
                    best = next;
                }
            }
            f(x, best.0, best.1);
        }
    }
}

/// Cells marked by several threads at once, one bit each. Marks are only ever added, so the result does
/// not depend on their order.
struct Marks {
    stride: usize, // words per row
    words: Vec<AtomicU64>,
}

impl Marks {
    fn new((h, w): (usize, usize)) -> Self {
        let stride = w.div_ceil(64);
        Self { stride, words: std::iter::repeat_with(AtomicU64::default).take(h * stride).collect() }
    }

    /// Marks columns lo..=hi of row `i`.
    #[inline]
    fn fill(&self, i: usize, lo: usize, hi: usize) {
        for k in lo / 64..=hi / 64 {
            let from = if k == lo / 64 { lo % 64 } else { 0 };
            let to = if k == hi / 64 { hi % 64 } else { 63 };
            let bits = (u64::MAX >> (63 - (to - from))) << from;
            let word = &self.words[i * self.stride + k];
            // Circles overlap, so most cells are marked already, and reading is cheaper than writing
            if word.load(Relaxed) & bits != bits {
                word.fetch_or(bits, Relaxed);
            }
        }
    }

    /// Marks the cells of the crossing between land cells `p` and `q`, whose ends are at offset `d`
    /// from its midpoint: those on the line that joins the two cells' centres, and those centred in
    /// the circle.
    fn crossing(&self, (h, w): (usize, usize), p: (i64, i64), q: (i64, i64), m: Metric, d: (i64, i64)) {
        // At each step along the line's longer side, the cell nearest to it. Of two equally near, always
        // the lower or right one: taking both could join crossings that lie farther apart than the width
        let (a, b) = (q.0 - p.0, q.1 - p.1);
        let n = a.abs().max(b.abs());
        for k in 1..n {
            let step = |along: i64| (2 * along * k + n).div_euclid(2 * n);
            let (i, j) = ((p.0 + step(a)) as usize, (p.1 + step(b)) as usize);
            self.fill(i, j, j);
        }
        let (y, x) = (p.0 + q.0, p.1 + q.1); // the midpoint, on the lattice
        let rows = ((m.sq(d) / m.y).sqrt() as i64 + 1).min(2 * h as i64);
        for i in ((y - rows).max(0) + 1) / 2..=((y + rows) / 2).min(h as i64 - 1) {
            let half = m.across(2 * i - y, d, 2 * w as i64);
            let (lo, hi) = (((x - half).max(0) + 1) / 2, ((x + half) / 2).min(w as i64 - 1));
            if half >= 0 && lo <= hi {
                self.fill(i as usize, lo as usize, hi as usize);
            }
        }
    }

    #[inline]
    fn get(&self, i: usize, j: usize) -> bool {
        self.words[i * self.stride + j / 64].load(Relaxed) >> (j % 64) & 1 == 1
    }
}

/// NoData cells on permitted crossings, at most `width` km long. `dy` and `dx` are cell sizes from
/// `cell_km`.
///
/// A crossing joins two land cells that are not neighbours by a straight line. Its length is the
/// distance between their nearest edges, and it is permitted when that is at most `width` and the
/// circle with the crossing as its diameter touches no land but the two cells. Its cells, those on the line
/// and those centred in the circle, are crossable. This is the condition of a Gabriel graph with a
/// closed circle: other land in the circle is a stepping stone, and the way over it is two shorter
/// crossings.
///
/// - Land joined by a chain of gaps of at most `width` is linked. Between any two groups of land cells
///   the closest pair has a permitted crossing, since other land in its circle would be closer to both than they
///   are to each other. (A neighbour of one of them can touch the circle at that end. The crossing
///   from the neighbour is then as long and straighter, and is the permitted one.)
/// - The circle does not depend on `width`, so a larger width only adds crossable cells.
/// - Right-angled corners, one-cell bays and square ponds hold no crossing. Straight channels up to
///   `width` wide are crossable throughout.
///
/// The first is exact on projected grids. On geographic grids a crossing is measured with the cell
/// width at the latitude of its midpoint, so its length differs slightly from the distance on the sphere, the
/// more so the longer it is and the nearer to a pole.
///
/// Midpoints of cell pairs lie on the half-cell lattice, so one nearest-land transform of the lattice
/// finds every candidate, whatever `width` is. Circles are checked and marked as they are found, and
/// no list of them is kept. A cell depends on land up to `width` and one cell away; land outside the
/// tile is unknown to it.
pub fn crossable(land: &Array2<bool>, width: f64, dy: f64, dx: &[f64]) -> anyhow::Result<Array2<bool>> {
    let (h, w) = land.dim();
    let mut out = Array2::from_elem((h, w), false);
    // Without NoData, or without land, no cell is crossable
    if width <= 0.0 || land.is_empty() || land.iter().all(|&l| l) || !land.iter().any(|&l| l) {
        return Ok(out);
    }
    anyhow::ensure!(
        h.max(w) <= MAX_SIDE,
        "NoData crossing takes at most {MAX_SIDE} rows and {MAX_SIDE} columns at a time, got {h} x {w}"
    );
    let r2 = (0.5 * width * (1.0 + WIDTH_MARGIN)).powi(2);
    let cells = land.as_standard_layout();
    let shores = Shores::new(cells.as_slice().unwrap(), (h, w));
    let marks = Marks::new((h, w));
    (0..2 * h - 1).into_par_iter().for_each_init(Envelope::default, |envelope, y| {
        // A lattice row between two rows of cells takes the mean of their widths
        let half = 0.25 * (dx[y / 2] + dx[y.div_ceil(2)]);
        let m = Metric { y: (0.5 * dy).powi(2), x: half * half };
        envelope.build(&shores, y, m, r2);
        envelope.walk(2 * w - 1, m, |x, d, p| {
            if d == (0, 0) || m.sq(d) > r2 {
                return; // on land, or too far from it
            }
            // The other end lies opposite the nearest land
            let q = (y as i64 - p.0, x as i64 - p.1);
            let inside = q.0 >= 0 && q.1 >= 0 && q.0 < h as i64 && q.1 < w as i64;
            if inside && shores.land[q.0 as usize * w + q.1 as usize] && shores.two_shores(y, x, m, d) {
                marks.crossing((h, w), p, q, m, d);
            }
        });
    });
    drop(shores);
    out.axis_iter_mut(Axis(0)).into_par_iter().enumerate().for_each(|(i, mut row)| {
        for (j, out) in row.iter_mut().enumerate() {
            *out = !land[[i, j]] && marks.get(i, j);
        }
    });
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::Rng;

    /// `crossable` on square cells `km` wide.
    fn square(land: &Array2<bool>, width: f64, km: f64) -> Array2<bool> {
        crossable(land, width, km, &vec![km; land.nrows()]).unwrap()
    }

    /// Group of 8-connected cells of every cell of `mask`, from 1; 0 elsewhere.
    fn groups(mask: &Array2<bool>) -> Array2<usize> {
        let (h, w) = mask.dim();
        let mut group = Array2::zeros((h, w));
        let mut n = 0;
        for (start, &on) in mask.indexed_iter() {
            if !on || group[start] != 0 {
                continue;
            }
            n += 1;
            group[start] = n;
            let mut stack = vec![start];
            while let Some((r, c)) = stack.pop() {
                for i in r.saturating_sub(1)..(r + 2).min(h) {
                    for j in c.saturating_sub(1)..(c + 2).min(w) {
                        if mask[[i, j]] && group[[i, j]] == 0 {
                            group[[i, j]] = n;
                            stack.push((i, j));
                        }
                    }
                }
            }
        }
        group
    }

    /// Whether the first and the last land cell are linked by land and crossable cells.
    fn linked(land: &Array2<bool>, cross: &Array2<bool>) -> bool {
        let group = groups(&(land | cross));
        let mut cells = land.indexed_iter().filter(|(_, &l)| l).map(|(c, _)| c);
        let first = cells.next().unwrap();
        group[first] == group[cells.last().unwrap()]
    }

    /// Two land cells `rows` and `cols` apart.
    fn pair(rows: usize, cols: usize) -> Array2<bool> {
        Array2::from_shape_fn((rows + 1, cols + 1), |c| c == (0, 0) || c == (rows, cols))
    }

    /// Squared distance in m² between the nearest edges of two cells of `size` m.
    fn gap_sq(p: (usize, usize), q: (usize, usize), size: (i64, i64)) -> i64 {
        let v = (p.0.abs_diff(q.0) as i64 - 1).max(0) * size.0;
        let u = (p.1.abs_diff(q.1) as i64 - 1).max(0) * size.1;
        v * v + u * u
    }

    /// The rule from its definition, over all pairs of land cells and in whole metres.
    fn definition(land: &Array2<bool>, width: i64, size: (i64, i64)) -> Array2<bool> {
        let shore: Vec<(usize, usize)> = land.indexed_iter().filter(|(_, &l)| l).map(|(c, _)| c).collect();
        let mut out = Array2::from_elem(land.dim(), false);
        for (k, &p) in shore.iter().enumerate() {
            for &q in &shore[k + 1..] {
                let gap = gap_sq(p, q, size);
                if gap == 0 || gap > width * width {
                    continue;
                }
                // Twice every coordinate, so that the midpoint is whole
                let mid = ((p.0 + q.0) as i64, (p.1 + q.1) as i64);
                let from = |c: (usize, usize), less: i64| {
                    let v = ((mid.0 - 2 * c.0 as i64).abs() - less).max(0) * size.0;
                    let u = ((mid.1 - 2 * c.1 as i64).abs() - less).max(0) * size.1;
                    v * v + u * u
                };
                if shore.iter().filter(|&&c| from(c, 1) <= gap).count() != 2 {
                    continue;
                }
                let (a, b) = (q.0 as i64 - p.0 as i64, q.1 as i64 - p.1 as i64);
                let n = a.abs().max(b.abs());
                for (c, cell) in out.indexed_iter_mut() {
                    // On the line: in half a cell of it across each step, ties to the lower or right cell
                    let near = |k: i64| {
                        let off = |at: usize, from: usize, along: i64| 2 * n * (at as i64 - from as i64) - 2 * along * k;
                        let (v, u) = (off(c.0, p.0, a), off(c.1, p.1, b));
                        v > -n && v <= n && u > -n && u <= n
                    };
                    *cell |= !land[c] && (from(c, 0) <= gap || (1..n).any(near));
                }
            }
        }
        out
    }

    /// Random land: scattered cells, or a few blocks.
    fn scene(rng: &mut Rng, h: usize, w: usize) -> Array2<bool> {
        let blocks: Vec<_> = (0..3).map(|_| (rng.below(h), rng.below(w), 1 + rng.below(4), 1 + rng.below(4))).collect();
        let density = rng.pick(&[0.04, 0.1, 0.25, 0.5]);
        let scatter = rng.chance(0.6);
        Array2::from_shape_fn((h, w), |(i, j)| match scatter {
            true => rng.chance(density),
            false => blocks.iter().any(|&(r, c, a, b)| i.abs_diff(r) < a && j.abs_diff(c) < b),
        })
    }

    // Random scenes on square and rectangular cells: the cells are those of the definition, land is
    // linked exactly where a chain of gaps within the width joins it, and a larger width loses no cell
    #[test]
    fn random_scenes() {
        let mut rng = Rng::new(17);
        let (mut cells, mut joins) = (0, 0);
        for _ in 0..400 {
            let (h, w) = (3 + rng.below(12), 3 + rng.below(12));
            let land = scene(&mut rng, h, w);
            let size = rng.pick(&[(450, 450), (90, 90), (300, 200), (200, 300), (100, 1000), (1000, 100)]);
            let (dy, dx) = (size.0 as f64 / 1000.0, vec![size.1 as f64 / 1000.0; h]);
            let mut previous = Array2::from_elem((h, w), false);
            for width in [400, 1000, 1270, 1280, 2000, 5000] {
                let cross = crossable(&land, width as f64 / 1000.0, dy, &dx).unwrap();
                let name = format!("{h} x {w} cells of {size:?} m, width {width} m\n{land:?}");
                assert_eq!(cross, definition(&land, width, size), "{name}");
                assert!(previous.iter().zip(&cross).all(|(&a, &b)| !a || b), "lost a cell: {name}");
                // Land groups under the width: those of single steps, repeated until nothing changes
                let shore: Vec<_> = land.indexed_iter().filter(|(_, &l)| l).map(|(c, _)| c).collect();
                let mut group: Vec<usize> = (0..shore.len()).collect();
                for a in 0..shore.len() {
                    for b in a + 1..shore.len() {
                        if gap_sq(shore[a], shore[b], size) <= width * width && group[a] != group[b] {
                            let (old, new) = (group[b], group[a]);
                            group.iter_mut().filter(|g| **g == old).for_each(|g| *g = new);
                        }
                    }
                }
                let actual = groups(&(&land | &cross));
                for a in 0..shore.len() {
                    for b in a + 1..shore.len() {
                        assert_eq!(actual[shore[a]] == actual[shore[b]], group[a] == group[b], "{name}");
                        joins += (group[a] == group[b]) as usize;
                    }
                }
                cells += cross.iter().filter(|&&c| c).count();
                previous = cross;
            }
        }
        assert!(cells > 10_000 && joins > 10_000, "{cells} {joins}");
    }

    // Two 450 m cells three rows and one column apart, 0.9 km edge to edge: the closing linked them at
    // 1.27 km, not at 1.28 and again at 2. And single 90 m cells, which it linked at no width
    #[test]
    fn island_pairs() {
        for land in [pair(3, 1), pair(1, 3)] {
            for width in [0.9, 1.0, 1.26, 1.27, 1.28, 1.35, 2.0, 5.0, 10.0] {
                assert!(linked(&land, &square(&land, width, 0.45)), "{width}");
            }
            assert!(!linked(&land, &square(&land, 0.89, 0.45)));
        }
        for (width, most) in [(1.0, 11), (10.0, 111)] {
            for land in [pair(0, most + 1), pair(most + 1, 0)] {
                assert!(linked(&land, &square(&land, width, 0.09)), "{most} cells at {width} km");
            }
            for land in [pair(0, most + 2), pair(most + 2, 0)] {
                assert_eq!(square(&land, width, 0.09).iter().filter(|&&c| c).count(), 0, "{} cells at {width} km", most + 1);
            }
        }
    }

    // A gap of 600 m by 800 m between two corners is 1 km: crossed up to a millionth of the width beyond
    // it, and no farther, at any scale
    #[test]
    fn width_limit() {
        for scale in [1.0, 10.0] {
            for (land, dy, dx) in [(pair(3, 5), 0.3, 0.2), (pair(5, 3), 0.2, 0.3), (pair(4, 5), 0.2, 0.2)] {
                let at = |width: f64| crossable(&land, scale * width, scale * dy, &[scale * dx; 6][..land.nrows()]).unwrap();
                for (share, crossed) in [(1.0, true), (1.0 - 0.5e-6, true), (1.0 - 2.0e-6, false)] {
                    assert_eq!(linked(&land, &at(share)), crossed, "{share} of the gap, x{scale}, cells {dy} x {dx}");
                }
            }
        }
    }

    // A straight channel is crossable throughout up to the width, and nowhere beyond it
    #[test]
    fn channel_width() {
        for gap in 1..=10usize {
            for rows in [true, false] {
                let land = Array2::from_shape_fn((40, 30), |(i, j)| {
                    let k = if rows { i } else { j };
                    k < 15 || k >= 15 + gap
                });
                for cells in [0.5, 3.0, 4.0, 5.5, 8.0] {
                    let n = square(&land, cells * 0.25, 0.25).iter().filter(|&&c| c).count();
                    let all = gap * if rows { 30 } else { 40 };
                    assert_eq!(n, if gap as f64 <= cells { all } else { 0 }, "gap {gap}, width {cells} cells, rows {rows}");
                }
            }
        }
    }

    // Water that no crossing needs stays closed: in a right-angled corner, a one-cell bay, square ponds and
    // beside a diagonal chain of land, at ten cells a width
    #[test]
    fn coast_shapes() {
        let sea = |r: usize, c: usize| move |(i, j): (usize, usize)| !(i >= r && j >= c);
        let mut shapes = vec![
            ("corner", Array2::from_shape_fn((40, 40), sea(20, 20))),
            ("bay", Array2::from_shape_fn((40, 40), |(i, j)| i < 20 && (i, j) != (19, 20))),
            ("chain", Array2::from_shape_fn((40, 40), |(i, j)| i == j)),
        ];
        for side in 1..=5 {
            let pond = 15..15 + side;
            shapes.push(("pond", Array2::from_shape_fn((40, 40), |(i, j)| !(pond.contains(&i) && pond.contains(&j)))));
        }
        for (name, land) in &shapes {
            for width in [1.0, 10.0] {
                let n = square(land, width, width / 10.0).iter().filter(|&&c| c).count();
                assert_eq!(n, 0, "{name} at {width} km");
            }
        }
    }

    // Two pairs of cells, each one width apart, whose lines pass exactly between cells. The pairs are two
    // widths from each other, and marking both cells of a tie would join them
    #[test]
    fn line_ties() {
        let land = Array2::from_shape_fn((4, 4), |c| [(0, 1), (2, 0), (1, 3), (3, 2)].contains(&c));
        for width in [1.0, 10.0] {
            let cross = crossable(&land, width, width, &[2.0 * width; 4]).unwrap();
            let group = groups(&(&land | &cross));
            assert_eq!(group[[0, 1]], group[[2, 0]]);
            assert_eq!(group[[1, 3]], group[[3, 2]]);
            assert_ne!(group[[0, 1]], group[[1, 3]]);
        }
    }

    // Crossings of 10^4 to 10^5 cells: beyond 32-bit products and 16-bit distances, and where the next
    // column is farther by only one part in 10^9
    #[test]
    fn long_crossings() {
        let ends = |h: usize, w: usize, rows: bool| {
            Array2::from_shape_fn((h, w), |(i, j)| if rows { i == 0 || i == h - 1 } else { j == 0 || j == w - 1 })
        };
        for (land, res) in [
            (ends(1, 33_335, false), 0.0003),
            (ends(131_079, 1, true), 0.000075),
            (ends(32_002, 1, true), 0.0003125),
            (ends(32_002, 3, true), 0.0003125), // exactly 10 km
            (ends(3, 32_002, false), 0.0003125),
        ] {
            let cross = square(&land, 10.0, res);
            assert!(land.iter().zip(&cross).all(|(&l, &c)| l != c), "{:?} cells of {res} km", land.dim());
            assert_eq!(square(&land, 9.0, res).iter().filter(|&&c| c).count(), 0);
        }
    }

    // Land outside the tile is unknown to it, not a shore: the result is that of the tile set in NoData, and
    // that of the whole raster wherever the tile reaches one width and one cell further
    #[test]
    fn tile_context() {
        let mut rng = Rng::new(7);
        for _ in 0..200 {
            let (h, w) = (30 + rng.below(20), 30 + rng.below(20));
            let land = scene(&mut rng, h, w);
            let (dy, dx) = (1.0, (0..h).map(|i| 0.8 + 0.001 * i as f64).collect::<Vec<_>>());
            let width = 1.0 + rng.unit() * 6.0;
            let whole = crossable(&land, width, dy, &dx).unwrap();
            let wide = Array2::from_shape_fn((h + 14, w + 14), |(i, j)| {
                (7..h + 7).contains(&i) && (7..w + 7).contains(&j) && land[[i - 7, j - 7]]
            });
            let wide_dx: Vec<f64> = (0..h + 14).map(|i| 0.8 + 0.001 * (i as f64 - 7.0)).collect();
            let framed = crossable(&wide, width, dy, &wide_dx).unwrap();
            let pad = (width / 0.8).ceil() as usize + 1;
            let (r, c) = (rng.below(h - 10), rng.below(w - 10));
            let (r1, c1) = (r + 10, c + 10);
            let (top, left) = (r.saturating_sub(pad), c.saturating_sub(pad));
            let tile = ndarray::s![top..(r1 + pad).min(h), left..(c1 + pad).min(w)];
            let part = crossable(&land.slice(tile).to_owned(), width, dy, &dx[top..(r1 + pad).min(h)]).unwrap();
            for ((i, j), &cross) in whole.indexed_iter() {
                assert_eq!(framed[[i + 7, j + 7]], cross, "border, {h} x {w}, width {width:.2}, cell ({i}, {j})");
                if (r..r1).contains(&i) && (c..c1).contains(&j) {
                    assert_eq!(part[[i - top, j - left]], cross, "tile, {h} x {w}, width {width:.2}, cell ({i}, {j})");
                }
            }
        }
    }

    // Threads mark cells at once, in any order
    #[test]
    fn thread_counts() {
        let land = scene(&mut Rng::new(2), 300, 260);
        let run = |threads: usize| {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            pool.install(|| square(&land, 1.0, 0.09))
        };
        let one = run(1);
        assert!(one.iter().any(|&c| c) && one == run(2) && one == run(8));
    }

    // Nothing is crossable without NoData, without land or at a width of 0
    #[test]
    fn no_crossings() {
        let half = Array2::from_shape_fn((20, 20), |(i, _)| i < 10);
        for (land, width) in [(half.mapv(|_| true), 5.0), (half.mapv(|_| false), 5.0), (half.clone(), 0.0), (half, 5.0)] {
            assert_eq!(square(&land, width, 0.0003).iter().filter(|&&c| c).count(), 0);
        }
    }

    // A rotated projected grid keeps its cell sizes: 0.25 km wide and 0.5 km high at any angle
    #[test]
    fn rotated_cells() {
        for deg in [0.0f64, 30.0, 45.0, 90.0, 135.0, 270.0] {
            let (s, c) = deg.to_radians().sin_cos();
            let base = Affine::from((250.0 * c, 500.0 * s, 0.0, 250.0 * s, -500.0 * c, 0.0));
            let (dy, dx) = cell_km(&base, 3, false);
            assert!((dy - 0.5).abs() < 1.0e-12 && dx.iter().all(|&w| (w - 0.25).abs() < 1.0e-12), "{deg}: {dy} {dx:?}");
        }
    }

    // On a geographic grid a column gap of fixed degrees narrows in km towards the pole
    #[test]
    fn geo_width() {
        let base = Affine::from((0.01, 0.0, 140.0, 0.0, -0.01, -40.0));
        let (dy, dx) = cell_km(&base, 4000, true);
        assert!((dy - 1.1119).abs() < 1.0e-3);
        assert!((dx[0] - 1.1119 * (40.005f64).to_radians().cos()).abs() < 1.0e-3);
        // Three columns of NoData from 40 S to 80 S: 2.6 km wide at 40 S, 1.7 km at 60 S
        let land = Array2::from_shape_fn((4000, 20), |(_, j)| !(8..11).contains(&j));
        let cross = crossable(&land, 2.0, dy, &dx).unwrap();
        let lat = |r: usize| base.xy(r as i32, 0).1;
        for r in [100, 2000, 3000, 3999] {
            let width = 3.0 * dx[r];
            assert_eq!(cross[[r, 9]], width <= 2.0, "row {r} at {:.1}, width {width:.2} km", lat(r));
        }
    }

    // Pairs of cells on geographic grids against the distance on the sphere between their nearest corners,
    // which the rule does not use: up to 70 degrees and cells of 1/120 degree they agree wherever the
    // gap is more than 0.1% from the width
    #[test]
    fn geo_accuracy() {
        let (mut within, mut beyond) = (0, 0);
        for cell in [1.0 / 120.0, 0.0025] {
            for lat in [0.0f64, 25.0, -42.0, 55.0, 70.0] {
                for width in [1.0, 10.0] {
                    let most = (width / (111.2 * cell * lat.to_radians().cos())) as usize + 2;
                    for (rows, cols) in (0..=most).flat_map(|r| [(r, most - r), (r, most.saturating_sub(r + 1)), (r, most / 2)]) {
                        if rows.max(cols) < 2 {
                            continue;
                        }
                        let base = Affine::from((cell, 0.0, 10.0, 0.0, -cell, lat + 0.5 * cell * rows as f64));
                        let (dy, dx) = cell_km(&base, rows + 1, true);
                        // Nearest corners, or for cells of one row or column the edges' ends nearer the pole
                        let north = lat + 0.5 * cell * rows as f64 - cell;
                        let south = north - cell * (rows as f64 - 1.0).max(0.0);
                        let ends = if rows == 0 { [if lat < 0.0 { north } else { north + cell }; 2] } else { [north, south] };
                        let across = cell * (cols as f64 - 1.0).max(0.0);
                        let gap = crate::distances::distance_km64(0.0, ends[0], across, ends[1], true);
                        let land = pair(rows, cols);
                        let found = linked(&land, &crossable(&land, width, dy, &dx).unwrap());
                        let name = format!("({rows}, {cols}) cells of {cell} at {lat}, width {width}: gap {gap}");
                        if gap <= 0.999 * width {
                            assert!(found, "{name}");
                            within += 1;
                        } else if gap >= 1.001 * width {
                            assert!(!found, "{name}");
                            beyond += 1;
                        }
                    }
                }
            }
        }
        assert!(within > 300 && beyond > 300, "{within} {beyond}");
    }
}
