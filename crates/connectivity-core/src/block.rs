//! Focal cells evaluated together, a block at a time.
//!
//! Focal cells a few base cells apart share almost all of their windows, and the edge between two
//! cells depends on those cells alone. So `SIDE` x `SIDE` focal cells share one graph (`unite`): every
//! node in the box around their windows, linked to the next level whether or not it is at a window's
//! rim. What does depend on the focal cell is kept per node for `LANES` focal cells at a time
//! (`admit_lanes`): the windows that hold the node, its area in each and the windows where it is at
//! the rim. One search then advances the path lengths of all lanes together, and one pass over the
//! nodes sums their scores. Where a window misses land that belongs to its focal cell's group, the graph
//! is built again with the halo, and a second search looks for that land (`halo`).
//!
//! The denominator of connectedness depends on the condition only through the cells that hold land.
//! Where windows hold land throughout, focal cells of one row that share a position inside their
//! coarsest cell share it too, and it is computed once for all of them (`Intact`).
//!
//! # Values
//! `Scratch::eval`, which evaluates one focal cell, defines each value, and a block gives the
//! identical f32:
//! - **Path lengths** are identical in f64. A length is the sum of edge lengths from the source
//!   outwards. Edge lengths are not negative and rounded addition never decreases when a term grows,
//!   so the least such sum over all paths is the one value that no edge can improve on, whatever the
//!   order of the search. Dijkstra's search ends with it, and so do `search` and `fill`. The widest
//!   passage of `grade` is as independent of the order.
//! - **Scores** sum the same f32 terms, in node order rather than order of settlement. All terms are
//!   non-negative, so the order moves a sum by a relative error of at most its number of terms times
//!   `f64::EPSILON`. A score is kept only when every value that close to it rounds to the same f32
//!   (`settle`); otherwise, for about 4 in 100,000 focal cells at default settings, `eval` decides.
//!
//! `eval` also takes focal cells without neighbours, sums too small for f32 weights, and every cell of
//! a block whose edges are so long that a path could overflow, so that errors arise as they do there.
use crate::builder::{Bounds, Context, Scratch, MAX_CELLS};
use crate::climate::{part_sims, Climate};
use crate::graph::{Csr, Edge, Nodes, NONE};
use crate::halo::Halo;
use crate::metrics::{decay, gaussian, known, minimax, TINY};
use crate::tables::BOUNDED;
use crate::template::RowShape;
use crate::window::WindowMode;
use anyhow::Result;
use std::ops::Range;

/// Focal cells searched together, each in its own lane of the vectors below
pub const LANES: usize = 8;

/// Rows and columns of the focal cells that share one graph
pub const SIDE: usize = 8;

const _: () = assert!(SIDE * SIDE <= u64::BITS as usize && LANES <= u8::BITS as usize);

/// Path lengths in kilometres, infinite where none is known
type Lengths = [f64; LANES];

/// `Lanes::last` of a node outside a lane's window, or whose length is settled
const OUTSIDE: f64 = f64::NEG_INFINITY;

/// Per-worker budget for intact denominators. If the full set of phases does not fit,
/// both searches still run in lanes, just as for windows containing NoData.
const INTACT_BYTES: usize = 1 << 20;

pub(crate) fn intact_fits(top: usize, lambdas: usize) -> bool {
    // Land counts must be exact in f32. Divide the budget before multiplying dimensions.
    top <= 4096 && lambdas > 0 && lambdas <= INTACT_BYTES / size_of::<f64>() / SIDE / top
}

/// What differs between focal cells that share a graph, by node; masks have one bit per lane.
#[derive(Default)]
pub struct Lanes {
    first: Vec<Vec<u32>>,         // first node of each row of the graph's box, and the end, per level
    spans: Vec<Range<usize>>,     // nodes in the rows of these lanes' windows, per level
    source: [u32; LANES],         // the focal cell, NONE in a lane without a search
    inside: Vec<u8>,              // lanes whose window holds the node
    rim: Vec<u8>,                 // lanes in which it links to the next level
    area: Vec<[f32; LANES]>,      // habitat area inside each window
    adj: Vec<Lengths>,            // adjusted path lengths
    geo: Vec<Lengths>,            // intact path lengths
    last: Vec<Lengths>,           // lengths that the node last passed on, `OUTSIDE` outside the window
    frac: Vec<[f32; LANES]>,      // one level's area fractions, by cell of the box around the windows
    flags: Vec<u8>,               // its outer-edge flags
    // Second search (`halo`)
    halo: Vec<u8>,                // lanes in which the node only routes
    missing: Vec<u8>,             // lanes whose first search did not reach it
    found: Vec<Lengths>,          // its lengths in those, from the second one
    passage: Vec<[f32; LANES]>,   // its passage: 1 inside the window, 0 outside the halo
    widest: Vec<[f32; LANES]>,    // widest passage of any route to it
    sent: Vec<[f32; LANES]>,      // passage that it last passed on
    missed: bool,                 // windows of the last block missed land
    strip: (Vec<f32>, Vec<bool>), // one row of one window (`Window::strip`)
    sims: Vec<f32>,               // similarities of one node in one lane (BERI)
    sums: Vec<f64>,               // per lambda and lane: each scenario's numerator, then the denominator
    intact: Intact,
}

/// Denominators of the connectedness of focal cells whose windows hold land throughout. They depend on
/// the row and on the column inside the coarsest cell alone, and are kept for `SIDE` rows.
#[derive(Default)]
struct Intact {
    rows: [Option<usize>; SIDE],
    sums: Vec<f64>, // [row % SIDE][column inside the coarsest cell][lambda], NaN until known
}

impl Intact {
    /// Denominators of focal cell (i, j), one per lambda.
    fn of(&mut self, ctx: &Context, (i, j): (usize, usize)) -> &mut [f64] {
        let (top, lambdas) = (ctx.levels[ctx.levels.len() - 1] as usize, ctx.lambdas.len());
        let row = i % SIDE;
        if self.rows[row].replace(i) != Some(i) {
            self.sums[row * top * lambdas..(row + 1) * top * lambdas].fill(f64::NAN);
        }
        let at = (row * top + (ctx.offsets.1 + j) % top) * lambdas;
        &mut self.sums[at..at + lambdas]
    }
}

impl Lanes {
    /// Room for graphs of `nodes` nodes, so that focal cells never allocate.
    pub fn reserve(&mut self, ctx: &Context, nodes: usize) {
        let widest = |f: fn((usize, usize)) -> usize| ctx.cond.iter().map(|c| f(c.dim())).max().unwrap_or(0);
        let (height, width) = (widest(|d| d.0), widest(|d| d.1));
        self.first.resize_with(ctx.levels.len(), Vec::new);
        for (l, first) in self.first.iter_mut().enumerate() {
            first.reserve(height.min(ctx.widest(l).side.0 as usize + SIDE) + 1);
        }
        self.spans.reserve(ctx.levels.len());
        for masks in [&mut self.inside, &mut self.rim, &mut self.flags] {
            masks.reserve(nodes);
        }
        for areas in [&mut self.area, &mut self.frac] {
            areas.reserve(nodes);
        }
        for lengths in [&mut self.adj, &mut self.geo, &mut self.last] {
            lengths.reserve(nodes);
        }
        if ctx.halo.is_some() {
            self.halo.reserve(nodes);
            self.missing.reserve(nodes);
            self.found.reserve(nodes);
            for passages in [&mut self.passage, &mut self.widest, &mut self.sent] {
                passages.reserve(nodes);
            }
        }
        let side = (0..ctx.levels.len()).map(|l| ctx.widest(l).side.1 as usize).max().unwrap_or(0).min(width);
        self.strip.0.reserve(side);
        self.strip.1.reserve(side);
        self.sims.reserve(ctx.n_scen());
        self.sums.reserve(ctx.lambdas.len() * LANES * (ctx.n_scen().max(1) + 1));
        if ctx.whole.is_some() {
            let top = ctx.levels[ctx.levels.len() - 1] as usize;
            debug_assert!(intact_fits(top, ctx.lambdas.len()));
            self.intact.sums.resize(SIDE * top * ctx.lambdas.len(), f64::NAN);
        }
    }

    /// Retained capacity in bytes
    pub fn bytes(&self) -> usize {
        self.first.capacity() * size_of::<Vec<u32>>()
            + self.first.iter().map(|f| f.capacity() * 4).sum::<usize>()
            + self.spans.capacity() * std::mem::size_of::<Range<usize>>()
            + self.inside.capacity()
            + self.rim.capacity()
            + self.flags.capacity()
            + (self.area.capacity() + self.frac.capacity()) * 4 * LANES
            + (self.adj.capacity() + self.geo.capacity() + self.last.capacity()) * 8 * LANES
            + self.halo.capacity()
            + self.missing.capacity()
            + self.found.capacity() * 8 * LANES
            + (self.passage.capacity() + self.widest.capacity() + self.sent.capacity()) * 4 * LANES
            + self.strip.0.capacity() * 4
            + self.strip.1.capacity()
            + self.sims.capacity() * 4
            + (self.sums.capacity() + self.intact.sums.capacity()) * 8
    }

    /// Lengths of the adjusted or, if `INTACT`, the intact paths of every lane from its source, infinite
    /// where there is none. Links only lead up, so each level is finished before its links are
    /// followed: its nodes are visited down and up the rows in turn, and each passes its lengths on when
    /// they have become shorter since it last did, until none has.
    ///
    /// A path stays in its window: `last` is `OUTSIDE` in the lanes whose window does not hold the node,
    /// where no length is shorter, so none is passed on.
    fn search<const INTACT: bool>(&mut self, csr: &Csr) {
        let Self { spans, source, inside, rim, adj, geo, last, .. } = self;
        let cost = if INTACT { geo } else { adj };
        for u in spans.iter().cloned().flatten() {
            cost[u] = [f64::INFINITY; LANES];
            last[u] = std::array::from_fn(|b| if inside[u] >> b & 1 == 1 { f64::INFINITY } else { OUTSIDE });
        }
        for (b, &source) in source.iter().enumerate().filter(|(_, &source)| source != NONE) {
            cost[source as usize][b] = 0.0;
        }
        for span in spans {
            let pass = |u: usize, cost: &mut [Lengths], last: &mut [Lengths]| {
                let held = |b: usize| last[u][b] > OUTSIDE;
                let from = pick(held, &cost[u], f64::INFINITY);
                last[u] = pick(held, &from, OUTSIDE);
                relax::<INTACT>(&csr.edges[csr.offsets[u] as usize..csr.links[u] as usize], &from, cost);
            };
            loop {
                let (mut u, mut still) = (span.start, true);
                while let Some(ahead) = cost[u..span.end].iter().zip(&last[u..span.end]).position(shorter) {
                    pass(u + ahead, cost, last);
                    (u, still) = (u + ahead + 1, false);
                }
                if still {
                    break;
                }
                (u, still) = (span.end, true);
                while let Some(below) = cost[span.start..u].iter().zip(&last[span.start..u]).rposition(shorter) {
                    u = span.start + below;
                    pass(u, cost, last);
                    still = false;
                }
                if still {
                    break;
                }
            }
            for u in span.clone().filter(|&u| rim[u] != 0) {
                let from = pick(|b| rim[u] >> b & 1 == 1, &cost[u], f64::INFINITY);
                relax::<INTACT>(&csr.edges[csr.links[u] as usize..csr.offsets[u + 1] as usize], &from, cost);
            }
        }
    }

    /// Marks the nodes in the windows and their halos that the first search did not reach, and returns
    /// whether that leaves out land which touching traversable cells link to the focal cell (`cells`).
    fn misses(&mut self, halo: &Halo, nodes: &Nodes, cells: &[(usize, usize)]) -> bool {
        let Self { spans, source, inside, adj, halo: routes, missing, area, .. } = self;
        let searched = bits(|b| source[b] != NONE);
        let mut any = 0;
        for v in spans.iter().cloned().flatten() {
            // `adj` is also set beside a lane's window, so in the halo
            missing[v] = (inside[v] & bits(|b| adj[v][b] == f64::INFINITY) | routes[v]) & searched;
            any |= missing[v] & inside[v];
        }
        if any == 0 {
            return false;
        }
        let own: [u32; LANES] = std::array::from_fn(|b| cells.get(b).map_or(0, |&cell| halo.own(cell)));
        spans.iter().cloned().flatten().any(|v| {
            let land = missing[v] & bits(|b| area[v][b] > 0.0);
            land != 0 && (0..LANES).any(|b| on(land, b) && halo.linked(own[b], nodes.level[v] as usize, nodes.cell[v]))
        })
    }

    /// Second search: `search`'s lengths of the `missing` nodes, through the halo and by links back to the
    /// finer level. The other nodes keep theirs.
    ///
    /// The levels are visited from the coarsest down, each until its lengths no longer change, and all of
    /// them again until none does.
    fn fill<const INTACT: bool>(&mut self, csr: &Csr, nodes: &Nodes) {
        let Self { spans, inside, halo, rim, adj, geo, last, missing, found, .. } = self;
        let (cost, weight) = if INTACT { (geo, &nodes.reference) } else { (adj, &nodes.weight) };
        for u in spans.iter().cloned().flatten() {
            found[u] = std::array::from_fn(|b| if on(missing[u], b) { f64::INFINITY } else { OUTSIDE });
            last[u] = found[u];
        }
        for u in border(spans, csr, missing) {
            let near = inside[u] & !missing[u];
            relax::<INTACT>(csr.beside(u), &pick(|b| on(near, b), &cost[u], f64::INFINITY), found);
            relax::<INTACT>(csr.above(u), &pick(|b| on(near & rim[u], b), &cost[u], f64::INFINITY), found);
        }
        loop {
            let mut changed = false;
            for (l, span) in spans.iter().enumerate().rev() {
                if l + 1 < spans.len() {
                    // Links back from the next level
                    for u in span.clone().filter(|&u| rim[u] & missing[u] != 0) {
                        for link in csr.above(u) {
                            let v = link.to as usize;
                            let open = rim[u] & missing[u] & (inside[v] | halo[v]);
                            let step = (link.geo / nodes.reference[v]) as f64 * weight[u] as f64;
                            for b in (0..LANES).filter(|&b| on(open, b)) {
                                let new = if on(missing[v], b) { found[v][b] } else { cost[v][b] } + step;
                                found[u][b] = found[u][b].min(new);
                            }
                        }
                    }
                }
                changed |= sweep(span, |u| {
                    if !shorter((&found[u], &last[u])) {
                        return false;
                    }
                    last[u] = found[u];
                    let from = pick(|b| on(missing[u], b), &found[u], f64::INFINITY);
                    relax::<INTACT>(csr.beside(u), &from, found);
                    if rim[u] & missing[u] != 0 {
                        relax::<INTACT>(csr.above(u), &pick(|b| on(rim[u], b), &from, f64::INFINITY), found);
                    }
                    true
                });
            }
            if !changed {
                break;
            }
        }
        for u in spans.iter().cloned().flatten().filter(|&u| missing[u] != 0) {
            cost[u] = std::array::from_fn(|b| if on(missing[u], b) { found[u][b] } else { cost[u][b] });
        }
    }

    /// Scales the areas of the `missing` nodes by the widest passage of any route to them, which is the
    /// least passage of the halo cells it goes through. Visits the nodes as `fill` does.
    fn grade(&mut self, csr: &Csr) {
        let Self { spans, inside, rim, adj, missing, area, passage, widest, sent, .. } = self;
        for u in spans.iter().cloned().flatten() {
            widest[u] = std::array::from_fn(|b| on(inside[u] & !missing[u], b) as u8 as f32);
            sent[u] = widest[u];
        }
        let through = |u: usize, lanes: u8, widest: &[[f32; LANES]]| -> [f32; LANES] {
            std::array::from_fn(|b| if on(lanes, b) { widest[u][b].min(passage[u][b]) } else { 0.0 })
        };
        for u in border(spans, csr, missing) {
            let near = inside[u] & !missing[u];
            widen(csr.beside(u), &through(u, near, widest), widest);
            widen(csr.above(u), &through(u, near & rim[u], widest), widest);
        }
        loop {
            let mut changed = false;
            for (l, span) in spans.iter().enumerate().rev() {
                if l + 1 < spans.len() {
                    for u in span.clone().filter(|&u| rim[u] & missing[u] != 0) {
                        for link in csr.above(u) {
                            let from = through(link.to as usize, rim[u] & missing[u], widest);
                            widest[u] = std::array::from_fn(|b| widest[u][b].max(from[b]));
                        }
                    }
                }
                changed |= sweep(span, |u| {
                    if missing[u] == 0 {
                        return false;
                    }
                    let from = through(u, missing[u], widest);
                    if (0..LANES).all(|b| from[b] <= sent[u][b]) {
                        return false;
                    }
                    sent[u] = std::array::from_fn(|b| sent[u][b].max(from[b]));
                    widen(csr.beside(u), &from, widest);
                    if rim[u] & missing[u] != 0 {
                        widen(csr.above(u), &through(u, rim[u] & missing[u], widest), widest);
                    }
                    true
                });
            }
            if !changed {
                break;
            }
        }
        for v in spans.iter().cloned().flatten().filter(|&v| missing[v] != 0) {
            for b in (0..LANES).filter(|&b| on(missing[v], b) && adj[v][b] < f64::INFINITY) {
                area[v][b] *= widest[v][b];
            }
        }
    }

    /// Numerators and, if `BOTH`, denominators of the connectedness (`metrics::connectedness`).
    fn connectedness<const BOTH: bool>(&mut self, nodes: &Nodes, lambdas: &[f32]) {
        self.sums.clear();
        self.sums.resize(lambdas.len() * LANES * 2, 0.0);
        for v in self.spans.iter().cloned().flatten() {
            let (cond, pa) = (nodes.cond[v], nodes.pa[v]);
            let counts = cond > 0.0 && pa > 0.0; // the numerator's terms are 0 otherwise
            if !(counts || BOTH) {
                continue;
            }
            let (area, adj, geo) = (&self.area[v], &self.adj[v], &self.geo[v]);
            for b in 0..LANES {
                if area[b] > 0.0 && adj[b] < f64::INFINITY {
                    let (area, adj, geo) = (area[b], adj[b] as f32, geo[b] as f32);
                    for (&lambda, sums) in lambdas.iter().zip(self.sums.chunks_exact_mut(LANES * 2)) {
                        if counts {
                            sums[b * 2] += (decay(adj, lambda) * cond * pa * area) as f64;
                        }
                        if BOTH {
                            sums[b * 2 + 1] += (decay(geo, lambda) * area) as f64;
                        }
                    }
                }
            }
        }
    }
}

/// Rows and columns of the tile's grid of level index l in the box around the windows of `cells`, `far`: with
/// their halos.
fn hull(ctx: &Context, rows: &mut [RowShape], l: usize, cells: &[(usize, usize)], far: bool) -> (Range<i32>, Range<i32>) {
    let mut window = |&(i, j): &(usize, usize)| ctx.window(rows, l, (i as i32, j as i32), far).cells(ctx, l);
    let first = window(&cells[0]);
    cells[1..].iter().map(window).fold(first, |hull, (r, c)| {
        (hull.0.start.min(r.start)..hull.0.end.max(r.end), hull.1.start.min(c.start)..hull.1.end.max(c.end))
    })
}

/// Whether lane `b` is in `mask`
#[inline(always)]
fn on(mask: u8, b: usize) -> bool {
    mask >> b & 1 == 1
}

/// Mask of the lanes where `holds`
#[inline(always)]
fn bits(holds: impl Fn(usize) -> bool) -> u8 {
    (0..LANES).fold(0, |mask, b| mask | (holds(b) as u8) << b)
}

/// Nodes with an edge into the halo, which is of the coarsest level: some of that level and the one before.
/// The first search leaves out no other neighbour of a node that it reached, but for links back.
fn border<'a>(spans: &'a [Range<usize>], csr: &'a Csr, missing: &'a [u8]) -> impl Iterator<Item = usize> + 'a {
    let near = spans[spans.len().saturating_sub(2)..].iter().cloned().flatten();
    near.filter(|&u| csr.beside(u).iter().chain(csr.above(u)).any(|e| missing[e.to as usize] != 0))
}

/// Visits the nodes of `span` down and up in turn until `step` changes none; returns whether it changed any.
fn sweep(span: &Range<usize>, mut step: impl FnMut(usize) -> bool) -> bool {
    let mut any = false;
    loop {
        if !span.clone().fold(false, |changed, u| step(u) | changed) {
            return any;
        }
        any = true;
        if !span.clone().rev().fold(false, |changed, u| step(u) | changed) {
            return any;
        }
    }
}

/// Raises the widest passages of the targets of `edges` to those of routes that pass `from`.
#[inline(always)]
fn widen(edges: &[Edge], from: &[f32; LANES], widest: &mut [[f32; LANES]]) {
    for edge in edges {
        let to = &mut widest[edge.to as usize];
        for b in 0..LANES {
            to[b] = to[b].max(from[b]);
        }
    }
}

/// `lengths` in the lanes where `keep` holds, `other` in the rest.
#[inline(always)]
fn pick(keep: impl Fn(usize) -> bool, lengths: &Lengths, other: f64) -> Lengths {
    std::array::from_fn(|b| if keep(b) { lengths[b] } else { other })
}

/// Whether `lengths` are shorter than `last` in any lane.
#[inline(always)]
fn shorter((lengths, last): (&Lengths, &Lengths)) -> bool {
    let mut any = false;
    for b in 0..LANES {
        any |= lengths[b] < last[b];
    }
    any
}

/// Shortens the adjusted or, if `INTACT`, the intact lengths of the targets of `edges` from a node at
/// `from`.
#[inline(always)]
fn relax<const INTACT: bool>(edges: &[Edge], from: &Lengths, cost: &mut [Lengths]) {
    for edge in edges {
        let step = if INTACT { edge.geo } else { edge.adj } as f64;
        let to = &mut cost[edge.to as usize];
        for b in 0..LANES {
            let new = from[b] + step;
            to[b] = if new < to[b] { new } else { to[b] };
        }
    }
}

/// `score` as an f32, unless a value within a relative `slack` of it rounds to another one.
#[inline]
fn settle(score: f64, slack: f64) -> Option<f32> {
    let (low, high) = ((score * (1.0 - slack)) as f32, (score * (1.0 + slack)) as f32);
    (low == high && high.is_finite()).then_some(high)
}

impl Scratch {
    /// Values of `cells`, focal cells of one block and, under crossing mode 1, of one group, each given to
    /// `put`: the same as `eval`'s.
    pub fn eval_block(
        &mut self,
        ctx: &Context,
        cells: &[(usize, usize)],
        mut put: impl FnMut((usize, usize), f32),
    ) -> Result<()> {
        // Cells left to `eval`, which replaces the graph
        let mut alone = u64::MAX >> (u64::BITS as usize - cells.len());
        if cells.len() > 1 && !ctx.lambdas.is_empty() && ctx.block_cells() <= MAX_CELLS {
            // Where the last block's windows missed land, so do most of this one's: both searches then run
            // on the graph with the halo at once
            let missed;
            (missed, alone) = if self.lanes.missed { (u64::MAX, 0) } else { self.eval_groups(ctx, cells, u64::MAX, &mut put) };
            self.lanes.missed = false;
            if missed != 0 {
                self.far = true;
                let (missed, left) = self.eval_groups(ctx, cells, missed, &mut put);
                self.far = false;
                self.lanes.missed = missed != 0;
                alone |= left;
            }
        }
        self.alone += alone.count_ones() as u64;
        for (_, &(i, j)) in cells.iter().enumerate().filter(|(k, _)| alone >> k & 1 == 1) {
            put((i, j), self.eval(ctx, i, j)?);
        }
        Ok(())
    }

    /// Values of `cells` on one graph, each given to `put`: those of the lanes' `groups`, one bit each.
    /// Returns the groups with a window that misses land, whose values are given with the halo only
    /// (`far`), and the cells left to `eval`.
    fn eval_groups(
        &mut self,
        ctx: &Context,
        cells: &[(usize, usize)],
        groups: u64,
        put: &mut impl FnMut((usize, usize), f32),
    ) -> (u64, u64) {
        let (mut missed, mut alone) = (0, 0);
        let computed = self.computed();
        let fits = self.unite(ctx, cells);
        let whole = fits && !self.far && self.computed() == computed && self.whole(ctx, cells);
        for (n, group) in cells.chunks(LANES).enumerate().filter(|(n, _)| groups >> n & 1 == 1) {
            let (scores, misses) = if fits { self.eval_lanes(ctx, group, whole) } else { ([None; LANES], false) };
            missed |= (misses as u64) << n;
            if misses && !self.far {
                continue;
            }
            for (b, (&cell, score)) in group.iter().zip(scores).enumerate() {
                match score {
                    Some(score) => put(cell, score),
                    None => alone |= 1 << (n * LANES + b),
                }
            }
        }
        (missed, alone)
    }

    /// Edges linked so far whose distance no table held
    fn computed(&self) -> u64 {
        self.counts[BOUNDED as usize + 1..].iter().sum()
    }

    /// Whether the windows of `cells` lie in the tile and hold land throughout. The coarsest level's box
    /// holds those of the finer levels. Then, if every distance is a table's, their intact paths are
    /// those of any such focal cell of the same row and column phase (`Intact`).
    fn whole(&mut self, ctx: &Context, cells: &[(usize, usize)]) -> bool {
        let Some(whole) = &ctx.whole else { return false };
        let l = ctx.levels.len() - 1;
        let (rows, cols) = hull(ctx, &mut self.rows, l, cells, false);
        cells.iter().all(|&(i, j)| ctx.window(&mut self.rows, l, (i as i32, j as i32), false).inside(ctx, l))
            && rows.into_iter().all(|i| cols.clone().all(|j| whole[[i as usize, j as usize]]))
    }

    /// Builds the graph that `cells` share. Returns whether every path in it is short enough for an f32.
    fn unite(&mut self, ctx: &Context, cells: &[(usize, usize)]) -> bool {
        self.clear();
        if let Some(gate) = &ctx.gate {
            self.group = gate.group(0, [cells[0].0, cells[0].1]);
        }
        for l in 0..ctx.levels.len() {
            let (rows, cols) = hull(ctx, &mut self.rows, l, cells, self.far);
            let start = self.nodes.len() as u32;
            self.grids[l].reset(&rows, &cols);
            self.lanes.first[l].clear();
            for i in rows {
                self.lanes.first[l].push(self.nodes.len() as u32);
                for j in cols.clone() {
                    let node = self.nodes.len() as u32;
                    if self.push_cell(ctx, l, [i as usize, j as usize], 1.0, true) {
                        self.grids[l].set(i, j, node);
                    }
                }
            }
            self.lanes.first[l].push(self.nodes.len() as u32);
            self.ranges.push((start, self.nodes.len() as u32));
        }
        match &ctx.strict {
            None => self.link(ctx),
            Some(st) => self.link_strict(ctx, st),
        }
        // Dijkstra checks even the next edge after a simple path: up to N steps for N nodes.
        // MAX / N can round up. Leave a factor of two for the f32 quotient and accumulated
        // f64 rounding (at most u32::MAX steps). Only the single-cell search reports overflow.
        let longest = (0.5 * f32::MAX) / self.nodes.len().max(1) as f32;
        self.csr.edges.iter().all(|edge| edge.adj <= longest && edge.geo <= longest)
            && (!self.far || self.returns(longest))
    }

    /// Whether every link back to a finer level is at most `longest`; its intact length is no longer than
    /// the adjusted one.
    fn returns(&self, longest: f32) -> bool {
        let (csr, nodes) = (&self.csr, &self.nodes);
        (0..nodes.len()).all(|u| {
            csr.above(u).iter().all(|link| link.geo / nodes.reference[link.to as usize] * nodes.weight[u] <= longest)
        })
    }

    /// The windows of `cells`, one per lane, over the nodes of the graph.
    fn admit_lanes(&mut self, ctx: &Context, cells: &[(usize, usize)]) {
        let Self { nodes, grids, rows: shapes, lanes, far, .. } = self;
        let far = *far;
        for masks in [&mut lanes.inside, &mut lanes.rim] {
            masks.resize(nodes.len(), 0);
        }
        lanes.area.resize(nodes.len(), [0.0; LANES]);
        if ctx.halo.is_some() {
            lanes.halo.resize(nodes.len(), 0);
            lanes.missing.resize(nodes.len(), 0);
        }
        if far {
            lanes.found.resize(nodes.len(), [0.0; LANES]);
            for passages in [&mut lanes.passage, &mut lanes.widest, &mut lanes.sent] {
                passages.resize(nodes.len(), [0.0; LANES]);
            }
        }
        for lengths in [&mut lanes.adj, &mut lanes.geo, &mut lanes.last] {
            lengths.resize(nodes.len(), [0.0; LANES]);
        }
        lanes.spans.clear();
        for (l, grid) in grids.iter().enumerate() {
            // Area fractions and flags of every cell in the box around the windows
            let (rows, cols) = hull(ctx, shapes, l, cells, far);
            let width = cols.len();
            lanes.frac.clear();
            lanes.frac.resize(rows.len() * width, [0.0; LANES]);
            lanes.flags.clear();
            lanes.flags.resize(rows.len() * width, 0);
            for (b, &(i, j)) in cells.iter().enumerate() {
                let window = ctx.window(shapes, l, (i as i32, j as i32), far);
                let (own, across) = window.cells(ctx, l);
                for i in own {
                    let (frac, rim) = window.strip(ctx, l, i, across.clone(), &mut lanes.strip);
                    let at = (i - rows.start) as usize * width + (across.start - cols.start) as usize;
                    let to = lanes.frac[at..at + frac.len()].iter_mut().zip(&mut lanes.flags[at..at + frac.len()]);
                    for ((to, flags), (&frac, &rim)) in to.zip(frac.iter().zip(rim)) {
                        to[b] = frac;
                        *flags |= (rim as u8) << b;
                    }
                }
            }

            // The nodes in those rows
            let node = |i: i32| lanes.first[l][(i - grid.origin.0) as usize] as usize;
            let span = node(rows.start)..node(rows.end);
            for u in span.clone() {
                let ((i, j), count) = (nodes.cell[u], nodes.count[u]);
                let (mut inside, mut rim, mut area) = (0, 0, [0.0; LANES]);
                let (mut halo, mut passage) = (0, [0.0; LANES]);
                if cols.contains(&j) {
                    let at = (i - rows.start) as usize * width + (j - cols.start) as usize;
                    let frac = &lanes.frac[at];
                    for b in 0..LANES {
                        inside |= ((frac[b] > 0.0) as u8) << b;
                        area[b] = count * frac[b].max(0.0);
                    }
                    rim = lanes.flags[at] & inside;
                    if far {
                        halo = bits(|b| frac[b] < 0.0);
                        passage = std::array::from_fn(|b| if on(inside, b) { 1.0 } else { -frac[b] });
                    }
                }
                (lanes.inside[u], lanes.rim[u], lanes.area[u]) = (inside, rim, area);
                if ctx.halo.is_some() {
                    lanes.halo[u] = halo;
                }
                if far {
                    lanes.passage[u] = passage;
                }
            }
            if ctx.mode == WindowMode::Square {
                for b in 0..cells.len() {
                    let held = |u: &usize| lanes.inside[*u] >> b & 1 == 1;
                    let mut bounds = Bounds::default();
                    span.clone().filter(held).for_each(|u| bounds.add(nodes.cell[u]));
                    for u in span.clone().filter(held) {
                        lanes.rim[u] |= (bounds.edge(nodes.cell[u]) as u8) << b;
                    }
                }
            }
            lanes.spans.push(span);
        }
    }

    /// Finds the source of every lane that has paths to search. The others are given their value, or `None`
    /// for `eval` to decide.
    fn place(&mut self, cells: &[(usize, usize)]) -> [Option<f32>; LANES] {
        let Self { grids, lanes, .. } = self;
        let mut scores = [None; LANES];
        lanes.source = [NONE; LANES];
        for (b, &(i, j)) in cells.iter().enumerate() {
            let held = |&u: &u32| u != NONE && lanes.inside[u as usize] >> b & 1 == 1;
            let (i, j) = (i as i32, j as i32);
            let source = grids[0].get(i, j);
            if !held(&source) {
                scores[b] = Some(0.0); // not a node: no destinations
            } else if grids[0].neighbours(i, j).iter().any(held) {
                lanes.source[b] = source;
                lanes.area[source as usize][b] = 0.0; // the focal cell is not a destination
            }
        }
        scores
    }

    /// Values of `cells`, one per lane, `None` for those that `eval` decides, and whether a window misses
    /// land; the values then need the halo (`far`). `whole`: the windows hold land throughout.
    fn eval_lanes(&mut self, ctx: &Context, cells: &[(usize, usize)], whole: bool) -> ([Option<f32>; LANES], bool) {
        self.admit_lanes(ctx, cells);
        let mut scores = self.place(cells);
        let Self { csr, nodes, lanes, .. } = self;
        if lanes.source == [NONE; LANES] {
            return (scores, false);
        }
        lanes.search::<false>(csr);
        let known = whole && cells.iter().all(|&cell| !lanes.intact.of(ctx, cell)[0].is_nan());
        if !known {
            lanes.search::<true>(csr);
        }
        let misses = !whole && ctx.halo.as_ref().is_some_and(|halo| lanes.misses(halo, nodes, cells));
        if misses && !self.far {
            return (scores, true);
        }
        if misses {
            lanes.fill::<false>(csr, nodes);
            lanes.fill::<true>(csr, nodes);
            lanes.grade(csr);
        }
        match (&ctx.climate, known) {
            (Some(climate), _) => self.beri(ctx, climate, cells),
            (None, false) => lanes.connectedness::<true>(nodes, ctx.lambdas),
            (None, true) => lanes.connectedness::<false>(nodes, ctx.lambdas),
        }

        let lanes = &mut self.lanes;
        if whole {
            for (b, &cell) in cells.iter().enumerate() {
                let sums = lanes.sums.iter_mut().skip(b * 2 + 1).step_by(LANES * 2);
                for (sum, kept) in sums.zip(lanes.intact.of(ctx, cell)) {
                    if known {
                        *sum = *kept;
                    } else {
                        *kept = *sum;
                    }
                }
            }
        }
        let n_lambdas = ctx.lambdas.len();
        let width = lanes.sums.len() / (n_lambdas * LANES);
        let slack = 8.0 * (self.nodes.len() + ctx.n_scen() + n_lambdas + 8) as f64 * f64::EPSILON;
        for (b, score) in scores.iter_mut().enumerate().filter(|&(b, _)| lanes.source[b] != NONE) {
            let mut sum = 0.0;
            for sums in lanes.sums.chunks_exact(LANES * width) {
                let (numerators, denominator) = sums[b * width..(b + 1) * width].split_at(width - 1);
                // `metrics` computes them again with rescaled weights where the denominator is too small
                let scored = denominator[0] > 2.0 * TINY;
                // One numerator is its own minimax
                sum += if scored { minimax(numerators) / denominator[0] } else { f64::NAN };
            }
            *score = settle(sum / n_lambdas as f64, slack);
        }
        (scores, misses)
    }

    /// Numerators of every scenario and denominators of BERI (`metrics::beri_score`).
    fn beri(&mut self, ctx: &Context, climate: &Climate, cells: &[(usize, usize)]) {
        let (n_scen, width) = (climate.scenarios(), climate.scenarios() + 1);
        let (mut sims, mut sums) = (std::mem::take(&mut self.lanes.sims), std::mem::take(&mut self.lanes.sums));
        sums.clear();
        sums.resize(ctx.lambdas.len() * LANES * width, 0.0);
        let Lanes { spans, area, adj, geo, .. } = &self.lanes;
        for v in spans.iter().cloned().flatten() {
            let (level, at) = (self.nodes.level[v] as usize, self.nodes.cell[v]);
            let (part, cond) = (self.part(ctx, v), self.nodes.cond[v]);
            for (b, &(i, j)) in cells.iter().enumerate() {
                let (area, adj, geo) = (area[v][b], adj[v][b], geo[v][b]);
                if !(area > 0.0 && adj < f64::INFINITY) {
                    continue;
                }
                let (current, finite) = climate.current(i, j);
                sims.clear();
                match part {
                    Some(part) => part_sims(current, &part.bands, n_scen, &mut sims),
                    None => climate.sims(current, finite, level, (at.0 as usize, at.1 as usize), &mut sims),
                }
                for (&lambda, sums) in ctx.lambdas.iter().zip(sums.chunks_exact_mut(LANES * width)) {
                    let inverse = 1.0 / lambda;
                    let weight = gaussian(adj as f32, inverse) * cond * area;
                    let sums = &mut sums[b * width..(b + 1) * width];
                    for (sum, &sim) in sums.iter_mut().zip(&sims) {
                        *sum += (weight * known(sim)) as f64;
                    }
                    // The first similarity is the current climate's
                    sums[n_scen] += (gaussian(geo as f32, inverse) * area * known(sims[0])) as f64;
                }
            }
        }
        (self.lanes.sims, self.lanes.sums) = (sims, sums);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{conn_stats, prepare, prepare_cross};
    use crate::crossing::cell_km;
    use crate::testkit::{Fixture, Rng};
    use crate::{Config, Crossing, CrossingMode};
    use ndarray::Array2;

    fn context<'a>(f: &'a Fixture, config: &Config<'a>) -> Context<'a> {
        match &config.crossing {
            None => prepare(&f.inputs(), config).unwrap(),
            Some(cross) => prepare_cross(&f.inputs(), config, cross, true).unwrap(),
        }
    }

    /// A randomized fixture under one of the crossing modes, some with their own outer boundary.
    fn varied(seed: u64) -> (Fixture, Option<f64>, bool) {
        let (mut f, mut rng) = (Fixture::random(seed), Rng::new(seed ^ 0xb10c));
        if f.lambdas.is_empty() {
            f.lambdas = vec![5.0];
        }
        if rng.chance(0.2) {
            f.cond.mapv_inplace(|v| if rng.chance(0.8) { f32::NAN } else { v }); // mostly isolated cells
        }
        let (dy, dx) = cell_km(&f.transforms[&1], f.cond.nrows(), f.is_geo);
        let cell = dx.iter().fold(dy, |widest: f64, &x| widest.max(x));
        let mode = rng.pick(&[None, Some(CrossingMode::Landmass), Some(CrossingMode::Strict), Some(CrossingMode::Strict)]);
        f.crossing = mode.map(|mode| Crossing { mode, width: (cell * rng.pick(&[1.1, 2.5, 4.0])) as f32, cost: rng.pick(&[1.0, 4.0]) });
        let reach = (*f.levels.last().unwrap() * f.window_size as usize) as f64 * cell;
        let radius = rng.chance(0.3).then(|| reach * rng.pick(&[1.1, 1.7]));
        let corrected = rng.chance(0.3) || (radius.is_some() && f.is_geo);
        (f, radius, corrected)
    }

    /// Focal cells of `f` by block, one landmass group at a time
    fn blocks(ctx: &Context, f: &Fixture) -> Vec<Vec<(usize, usize)>> {
        let group = |cell: &(usize, usize)| ctx.gate.as_ref().map_or(0, |gate| gate.group(0, [cell.0, cell.1]));
        let mut cells: Vec<_> = f.mask.indexed_iter().filter(|(_, &masked)| !masked).map(|(cell, _)| cell).collect();
        let block = |cell: &(usize, usize)| (cell.0 / SIDE, cell.1 / SIDE, group(cell));
        cells.sort_by_key(block);
        cells.chunk_by(|a, b| block(a) == block(b)).map(<[_]>::to_vec).collect()
    }

    // Each lane has the nodes, habitat areas, rims and f64 path lengths of its focal cell's own graph
    #[test]
    fn lanes_match_cells() {
        let (mut searched, mut isolated, mut outside) = (0, 0, 0);
        for seed in 0..120 {
            let (f, radius_km, lat_correction) = varied(seed);
            let config = Config { radius_km, lat_correction, ..f.config() };
            let ctx = context(&f, &config);
            let (mut block, mut single) = (Scratch::new(&ctx), Scratch::new(&ctx));
            for cells in blocks(&ctx, &f) {
                assert!(block.unite(&ctx, &cells), "seed {seed}");
                for cells in cells.chunks(LANES) {
                    block.admit_lanes(&ctx, cells);
                    let scores = block.place(cells);
                    block.lanes.search::<false>(&block.csr);
                    block.lanes.search::<true>(&block.csr);
                    for (b, &(i, j)) in cells.iter().enumerate() {
                        single.build(&ctx, i, j);
                        let at = format!("seed {seed}, focal cell ({i}, {j})");
                        let own = if single.isolated { single.nodes.len() - !ctx.pa_to_pa as usize } else { single.nodes.len() };
                        let held: Vec<usize> = block.lanes.spans.iter().cloned().flatten()
                            .filter(|&v| block.lanes.inside[v] >> b & 1 == 1).collect();
                        assert_eq!(held.len(), own, "{at}");
                        for (u, &v) in held.iter().enumerate() {
                            assert_eq!((single.nodes.level[u], single.nodes.cell[u]), (block.nodes.level[v], block.nodes.cell[v]), "{at}");
                            if ctx.fringe[single.nodes.level[u] as usize] {
                                assert_eq!(single.nodes.rim[u], block.lanes.rim[v] >> b & 1 == 1, "{at}, rim");
                            }
                            if v as u32 != block.lanes.source[b] {
                                assert_eq!(single.nodes.count[u].to_bits(), block.lanes.area[v][b].to_bits(), "{at}, area");
                            }
                        }
                        if single.source == NONE || single.isolated {
                            assert_eq!(block.lanes.source[b], NONE, "{at}");
                            assert_eq!(scores[b], (single.source == NONE).then_some(0.0), "{at}");
                            isolated += single.isolated as usize;
                            outside += (single.source == NONE) as usize;
                            continue;
                        }
                        assert_eq!(block.lanes.source[b] as usize, held[single.source as usize], "{at}");
                        single.route(&ctx).unwrap();
                        let trees = [(&single.router.altered, &block.lanes.adj), (&single.router.intact, &block.lanes.geo)];
                        for (tree, lengths) in trees {
                            for (u, &v) in held.iter().enumerate() {
                                let length = if tree.parent[u] == NONE { f64::INFINITY } else { tree.cost[u] };
                                assert_eq!(length.to_bits(), lengths[v][b].to_bits(), "{at}, path to {:?}", single.nodes.cell[u]);
                            }
                        }
                        searched += 1;
                    }
                }
            }
        }
        assert!(searched > 10_000 && isolated > 100 && outside > 100, "{searched}, {isolated}, {outside}");
    }

    // A run gives every focal cell the value that `eval` gives it, or fails where one of them does
    #[test]
    fn blocks_match_cells() {
        let (mut cells, mut alone) = (0, 0);
        for seed in 0..200 {
            let (mut f, radius_km, lat_correction) = varied(seed);
            if seed % 20 == 0 {
                f.max_cost = [1.0e36, 3.0e37][seed as usize / 20 % 2]; // long edges
            }
            let config = Config { radius_km, lat_correction, ..f.config() };
            let ctx = context(&f, &config);
            let mut single = Scratch::new(&ctx);
            let run = conn_stats(&f.inputs(), &config);
            let mut fails = false;
            for ((i, j), _) in f.mask.indexed_iter().filter(|(_, &masked)| !masked) {
                match (single.eval(&ctx, i, j), &run) {
                    (Err(_), _) => fails = true,
                    (Ok(value), Ok((out, _))) => {
                        assert_eq!(value.to_bits(), out[[i, j]].to_bits(), "seed {seed}, ({i}, {j})");
                    }
                    (Ok(_), Err(_)) => {}
                }
                cells += 1;
            }
            assert_eq!(fails, run.is_err(), "seed {seed}");
            alone += run.map_or(0, |(_, stats)| stats.alone);
        }
        assert!(cells > 30_000 && alone > 100 && alone < cells / 4, "{alone} of {cells} alone");
    }

    // Also where the second search finds land that the first one missed (`halo`): behind walls of NoData,
    // each with one gate
    #[test]
    fn detours_match_cells() {
        let (mut cells, mut far) = (0, 0);
        for seed in 0..60 {
            let ((mut f, _, lat_correction), mut rng) = (varied(seed), Rng::new(seed));
            let shape = (40, 44);
            f.cond = Array2::from_shape_fn(shape, |_| (0.1 + 0.9 * rng.unit()) as f32);
            for wall in (3..shape.0).step_by(rng.pick(&[5, 8, 13])) {
                let gate = rng.below(shape.1);
                (0..shape.1).filter(|&j| j != gate).for_each(|j| f.cond[[wall, j]] = f32::NAN);
            }
            f.mask = Array2::from_shape_fn(shape, |(i, j)| f.cond[[i, j]].is_nan() || (i / 8 + j / 8) % 3 != 0);
            f.trav = None;
            let climate = |_| ndarray::Array3::from_shape_fn((shape.0, shape.1, 2), |_| rng.unit() as f32);
            f.trans = f.trans.is_some().then(|| (0..2).map(climate).collect());
            f.crossing = Some(Crossing { mode: CrossingMode::Strict, width: 0.0, cost: 4.0 });
            let config = Config { lat_correction, ..f.config() };
            let ctx = context(&f, &config);
            let (mut block, mut single) = (Scratch::new(&ctx), Scratch::new(&ctx));
            for cells_ in blocks(&ctx, &f) {
                block
                    .eval_block(&ctx, &cells_, |(i, j), score| {
                        assert_eq!(score.to_bits(), single.eval(&ctx, i, j).unwrap().to_bits(), "seed {seed}, ({i}, {j})");
                    })
                    .unwrap();
                cells += cells_.len();
                far += if block.lanes.missed { cells_.len() } else { 0 };
            }
        }
        assert!(cells > 10_000 && far > cells / 4, "{far} of {cells} in blocks that missed land");
    }

    // Focal cells in land without gaps reuse the denominators of the same row and column phase
    #[test]
    fn shared_denominators() {
        for seed in 0..12u64 {
            let mut rng = Rng::new(seed);
            let mut f = Fixture::random((0..).find(|&s| Fixture::random(1000 * seed + s).trans.is_none()).unwrap() + 1000 * seed);
            let (rows, cols) = (62, 120);
            f.levels = vec![1, 2, 4];
            (f.window_size, f.outer_window) = (3, 3);
            f.lambdas = vec![2.0, 50.0];
            f.trav = None;
            f.cond = Array2::from_shape_fn((rows, cols), |_| rng.unit() as f32);
            f.mask = Array2::from_elem((rows, cols), false);
            let t = f.transforms[&1];
            let base = (t.x_scale, t.x_skew, t.x_origin, t.y_skew, t.y_scale, t.y_origin);
            f.transforms = crate::level_transforms(base, &f.levels, f.offsets);
            let gap = (rows / 2, cols - 12);
            f.cond[gap] = f32::NAN;
            f.mask[gap] = true;
            f.crossing = rng.chance(0.5).then_some(Crossing { mode: CrossingMode::Strict, width: 1.0, cost: 4.0 });
            let config = Config { lat_correction: rng.chance(0.5), ..f.config() };
            let ctx = context(&f, &config);
            let (mut block, mut single) = (Scratch::new(&ctx), Scratch::new(&ctx));
            let mut whole = 0;
            for cells in blocks(&ctx, &f) {
                let mut values = Vec::new();
                block.eval_block(&ctx, &cells, |cell, value| values.push((cell, value))).unwrap();
                whole += block.whole(&ctx, &cells) as usize;
                let near = |&(i, j): &(usize, usize)| i.abs_diff(gap.0).max(j.abs_diff(gap.1)) < 12;
                assert!(!(cells.iter().any(near) && block.whole(&ctx, &cells)), "seed {seed}");
                for ((i, j), value) in values {
                    assert_eq!(value.to_bits(), single.eval(&ctx, i, j).unwrap().to_bits(), "seed {seed}, ({i}, {j})");
                }
            }
            assert!(whole >= 10, "seed {seed}: {whole} blocks");
        }
    }

    #[test]
    fn denominator_cache_budget() {
        let mut f = Fixture::multilevel(WindowMode::Circular, false, false);
        f.cond = Array2::from_shape_fn((48, 64), |(i, j)| ((i + 3 * j) % 13) as f32 / 12.0);
        f.mask = Array2::from_elem(f.cond.dim(), false);
        f.trav = None;
        let top = *f.levels.last().unwrap();
        let limit = INTACT_BYTES / (SIDE * top * size_of::<f64>());
        assert!(intact_fits(4096, 3));
        assert!(!intact_fits(8192, 1)); // in budget, but land counts can round
        assert!(!intact_fits(262144, 3));
        assert!(!intact_fits(top, usize::MAX));
        let cells = [(24, 24), (24, 25)];
        for count in [limit, limit + 1] {
            f.lambdas = vec![7.0; count];
            let ctx = context(&f, &f.config());
            let mut block = Scratch::new(&ctx);
            let mut single = Scratch::new(&ctx);
            let expected = if count == limit { INTACT_BYTES } else { 0 };
            assert_eq!(block.whole(&ctx, &cells), count == limit);
            block
                .eval_block(&ctx, &cells, |(i, j), score| {
                    assert_eq!(score.to_bits(), single.eval(&ctx, i, j).unwrap().to_bits());
                })
                .unwrap();
            assert_eq!(block.lanes.intact.sums.capacity() * size_of::<f64>(), expected);
        }
    }

    #[test]
    fn no_cache_without_sharing() {
        let check = |f: &Fixture| {
            let ctx = context(f, &f.config());
            assert!(ctx.whole.is_none());
            assert_eq!(Scratch::new(&ctx).lanes.intact.sums.capacity(), 0);
        };
        let mut f = Fixture::multilevel(WindowMode::Square, true, false);
        f.cond.fill(1.0);
        f.levels = vec![1];
        check(&f); // BERI
        f.trans = None;
        f.outer_window = 21;
        check(&f); // even one complete window cannot fit
        f.outer_window = 3;
        f.mask.fill(true);
        check(&f);
        f.mask[[0, 0]] = false;
        check(&f); // no second focal cell
        f.mask.fill(false);
        f.cond.fill(f32::NAN);
        check(&f);
        f.cond.fill(1.0);
        f.lambdas.clear();
        check(&f);
    }

    // Blocks allocate nothing, except for focal cells evaluated alone and cells in several pieces, and
    // evaluating them again allocates nothing at all
    #[test]
    fn steady_blocks() {
        use crate::testkit::alloc;
        for seed in 0..40 {
            let (f, radius_km, lat_correction) = varied(seed);
            let config = Config { radius_km, lat_correction, ..f.config() };
            let ctx = context(&f, &config);
            let mut block = Scratch::new(&ctx);
            let all = blocks(&ctx, &f);
            for cells in &all {
                let (start, alone) = (alloc::count(), block.alone);
                block.eval_block(&ctx, cells, |_, _| ()).unwrap();
                if block.alone == alone && ctx.strict.is_none() {
                    assert_eq!(alloc::count() - start, 0, "seed {seed}");
                }
            }
            let start = alloc::count();
            all.iter().for_each(|cells| block.eval_block(&ctx, cells, |_, _| ()).unwrap());
            assert_eq!(alloc::count() - start, 0, "seed {seed}, second pass");
        }
    }

    #[test]
    fn settle_bounds() {
        let next = f32::from_bits(0.3f32.to_bits() + 1);
        let middle = (0.3f32 as f64 + next as f64) / 2.0;
        assert_eq!(settle(0.3f32 as f64, 1.0e-12), Some(0.3));
        assert_eq!(settle(middle * (1.0 - 2.0e-12), 1.0e-12), Some(0.3));
        assert_eq!(settle(middle * (1.0 + 2.0e-12), 1.0e-12), Some(next));
        for score in [middle, middle * (1.0 - 0.5e-12), middle * (1.0 + 0.5e-12), f64::NAN, f64::INFINITY, 1.0e39] {
            assert_eq!(settle(score, 1.0e-12), None, "{score}");
        }
        assert_eq!(settle(0.0, 1.0e-12), Some(0.0));
    }
}
