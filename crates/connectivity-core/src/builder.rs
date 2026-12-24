use crate::affine::Affine;
use crate::block::{Lanes, SIDE};
use crate::climate::{part_sims, Climate};
use crate::crossing::{land_weight, mixed_weight, reference_weight, Part};
use crate::distances;
use crate::gate::{Gate, MIXED};
use crate::halo::Halo;
use crate::strict::{Strict, MULTI};
use crate::graph::{Csr, Edge, Nodes, COLS, NONE, ROWS};
use crate::metrics;
use crate::routing::Router;
use crate::tables::{Row, Tables, BOUNDED, STATUSES, SYNTHETIC};
use crate::template::{links, Geom, Outer, RowShape, Shape, Templates};
use crate::window::WindowMode;
use anyhow::{ensure, Result};
use ndarray::{Array2, CowArray, Ix2};
use std::ops::Range;

/// Level-indexed overviews and settings shared by every focal cell of one call.
pub struct Context<'a> {
    pub levels: Vec<i32>, // ascending
    // Level-indexed overviews; the base level is borrowed from the call's inputs where it can be
    pub cond: Vec<CowArray<'a, f32, Ix2>>,
    pub weight: Vec<Array2<f32>>, // cell count or area weight, empty at level 1 (`Context::area`)
    pub areas: Option<Vec<f32>>,  // area weight of a base cell of each row (geographic grids)
    pub pa: Option<Vec<Array2<f32>>>,
    pub trav: Option<Vec<CowArray<'a, f32, Ix2>>>,
    pub cross: Option<Cross>,
    pub climate: Option<Climate<'a>>, // BERI: transgrids given
    pub transforms: Vec<Option<Affine>>,
    pub fringe: Vec<bool>, // links to the next level (it is twice this one)
    pub whole: Option<Array2<bool>>, // coarsest cells holding only land, when denominators can be shared
    pub clip: Vec<[bool; 4]>, // first/last row and column cells are cut by the tile edge
    pub outer: Option<Outer>, // coarsest level's outer boundary, when it has its own
    pub templates: Templates,
    pub tables: Tables,
    pub base_shape: (i32, i32),
    pub offsets: (usize, usize),
    pub mode: WindowMode,
    pub is_geo: bool,
    pub factor: f32, // max_cost
    pub cost: f32,   // path weight of crossable NoData (crossing modes)
    pub pa_to_pa: bool,
    pub lambdas: &'a [f32],
    pub gate: Option<Gate>,     // NoData crossing mode 1 (landmass)
    pub strict: Option<Strict>, // NoData crossing mode 2 (strict gap width)
    pub halo: Option<Halo>,     // routes beyond the window, under mode 2
}

/// Crossable NoData of the crossing modes
pub struct Cross {
    pub cells: Array2<bool>,     // base cells
    pub share: Vec<Array2<f32>>, // its share of each cell's path weights, empty at level 1 (`Context::share`)
}

impl Context<'_> {
    /// Habitat area of the tile's cell `at` of level index l; NaN without land.
    #[inline]
    fn area(&self, l: usize, at: [usize; 2]) -> f32 {
        match &self.areas {
            _ if l > 0 => self.weight[l][at],
            _ if !self.cond[0][at].is_finite() => f32::NAN,
            Some(areas) => areas[at[0]],
            None => 1.0,
        }
    }

    /// Crossable NoData's share of the path weights of the tile's cell `at` of level index l
    /// (`crossing::mixed_weight`); NaN for a coarse cell whose land has no traversal value.
    #[inline]
    fn share(&self, l: usize, at: [usize; 2]) -> f32 {
        match &self.cross {
            None => 0.0,
            Some(cross) if l == 0 => cross.cells[at] as u8 as f32,
            Some(cross) => cross.share[l][at],
        }
    }

    pub fn n_scen(&self) -> usize {
        self.climate.as_ref().map_or(0, Climate::scenarios)
    }

    /// Most cells that one focal cell's window can hold: at each level, those of its search box inside
    /// the tile's level grid.
    pub fn window_cells(&self) -> usize {
        self.cond.iter().zip(&self.templates.shapes).map(|(cond, shape)| shape.len().min(cond.len())).sum()
    }

    /// Window at level index l, with its halo if the call has one.
    pub fn widest(&self, l: usize) -> &Shape {
        &self.halo.as_ref().map_or(&self.templates, |halo| &halo.templates).shapes[l]
    }

    /// Most rows and columns of the tile's grid of level index l in the box around the windows of a block
    /// of focal cells.
    fn block_box(&self, l: usize) -> (usize, usize) {
        let ((height, width), side) = (self.cond[l].dim(), self.widest(l).side);
        let spread = (SIDE - 1).div_ceil(self.levels[l] as usize);
        (height.min(side.0 as usize + spread), width.min(side.1 as usize + spread))
    }

    /// Most cells in those boxes
    pub fn block_cells(&self) -> usize {
        (0..self.levels.len()).map(|l| self.block_box(l)).map(|(rows, cols)| rows * cols).sum()
    }

    /// Global row and column of the tile's first cell at level index l.
    #[inline]
    fn origin(&self, l: usize) -> (i32, i32) {
        ((self.offsets.0 as i32).div_euclid(self.levels[l]), (self.offsets.1 as i32).div_euclid(self.levels[l]))
    }

    /// Focal cell `base`'s window at level index l, `far`: with its halo. Where it depends on the focal
    /// row, `rows` keeps its shape and geometry.
    #[inline]
    pub fn window<'s>(&'s self, rows: &'s mut [RowShape], l: usize, base: (i32, i32), far: bool) -> Window<'s> {
        let level = self.levels[l]; // a power of two
        let global = (self.offsets.0 as i32 + base.0, self.offsets.1 as i32 + base.1);
        let phase = (global.0 & (level - 1), global.1 & (level - 1));
        let coarsest = l + 1 == self.levels.len();
        let halo = self.halo.as_ref().filter(|_| far && coarsest);
        let (outer, templates) = match halo {
            Some(halo) => (Some(&halo.outer), &halo.templates),
            None => (self.outer.as_ref(), &self.templates),
        };
        let (shape, cached) = match outer {
            Some(outer) if coarsest && outer.by_row() => {
                let slot = base.0 as usize % SIDE + if halo.is_some() { SIDE } else { 0 };
                rows[slot].at(self.mode, base, phase, || {
                    templates.shapes[l].stretched(outer.stretch[base.0 as usize], self.cond[l].ncols())
                })
            }
            _ => (&templates.shapes[l], templates.geom(l, phase)),
        };
        let (origin, shift) = (self.origin(l), level.trailing_zeros());
        let source = ((global.0 >> shift) - origin.0, (global.1 >> shift) - origin.1);
        let first = (source.0 + shape.start.0, source.1 + shape.start.1);
        Window { shape, cached, base, phase, first }
    }

    /// Whether the tile's base cell (i, j) is land or crossable NoData (crossing modes).
    #[inline]
    pub fn passable(&self, i: i32, j: i32) -> bool {
        let (h, w) = self.base_shape;
        if i < 0 || j < 0 || i >= h || j >= w {
            return false;
        }
        let at = [i as usize, j as usize];
        self.cond[0][at].is_finite() || self.cross.as_ref().is_some_and(|x| x.cells[at])
    }

    /// Share of crossable NoData in piece `a` of the tile's cell at level index l > 0 (strict mode);
    /// NaN for land without a traversal value.
    #[inline]
    fn water(&self, st: &Strict, l: usize, (i, j): (i32, i32), a: usize) -> f32 {
        match st.multi(l, i, j) {
            Some(m) => m.parts[a].cross,
            None => self.share(l, [i as usize, j as usize]),
        }
    }

    /// Area fraction and outer-edge flag of local cell (li, lj) of the window `shape` whose footprint
    /// is cut by the tile edge, computed as `collect_annulus` does on the clipped footprint.
    fn clipped(&self, shape: &Shape, li: i32, lj: i32, base_i: i32, base_j: i32) -> (f32, bool) {
        let level = shape.level;
        let (tile_row0, tile_col0) = (self.offsets.0 as i32, self.offsets.1 as i32);
        let tile_r0 = tile_row0 as f64;
        let tile_c0 = tile_col0 as f64;
        let tile_r1 = (tile_row0 + self.base_shape.0) as f64;
        let tile_c1 = (tile_col0 + self.base_shape.1) as f64;
        let source_r = tile_row0 as f64 + base_i as f64 + 0.5;
        let source_c = tile_col0 as f64 + base_j as f64 + 0.5;

        let global_i = tile_row0.div_euclid(level) + li;
        let cell_r0 = (global_i * level) as f64;
        let cell_r1 = cell_r0 + level as f64;
        let global_j = tile_col0.div_euclid(level) + lj;
        let cell_c0 = (global_j * level) as f64;
        let cell_c1 = cell_c0 + level as f64;
        let (r0, r1) = (cell_r0.max(tile_r0), cell_r1.min(tile_r1));
        let (c0, c1) = (cell_c0.max(tile_c0), cell_c1.min(tile_c1));
        shape.footprint(self.mode, (r0, r1), (c0, c1), (source_r, source_c))
    }
}

/// A focal cell's window at one level.
pub struct Window<'s> {
    shape: &'s Shape,
    cached: Geom<'s>,  // geometry of every candidate, if cached
    base: (i32, i32),  // the focal cell
    phase: (i32, i32), // its position inside its cell of this level
    first: (i32, i32), // local cell of the first candidate
}

impl Window<'_> {
    /// Whether the box of the window at level index l lies in the tile.
    pub fn inside(&self, ctx: &Context, l: usize) -> bool {
        let (rows, cols) = self.cells(ctx, l);
        (rows.len(), cols.len()) == (self.shape.side.0 as usize, self.shape.side.1 as usize)
    }

    /// Rows and columns of the box's cells inside the tile's grid of level index l.
    #[inline]
    pub fn cells(&self, ctx: &Context, l: usize) -> (Range<i32>, Range<i32>) {
        let (height, width) = ctx.cond[l].dim();
        let inside = |first: i32, side: i32, dim: usize| first.max(0)..(first + side).min(dim as i32);
        (inside(self.first.0, self.shape.side.0, height), inside(self.first.1, self.shape.side.1, width))
    }

    /// Position of local cell (i, j) in the cached geometry
    #[inline]
    fn at(&self, i: i32, j: i32) -> usize {
        ((i - self.first.0) * self.shape.side.1 + j - self.first.1) as usize
    }

    /// Area fraction and outer-edge flag of cell (i, j) of `cells` (`Shape::footprint`).
    #[inline]
    fn geom(&self, ctx: &Context, l: usize, i: i32, j: i32) -> (f32, bool) {
        let (clip, (height, width)) = (ctx.clip[l], ctx.cond[l].dim());
        let cut = |at: i32, dim: usize, [low, high]: [bool; 2]| (at == 0 && low) || (at == dim as i32 - 1 && high);
        if cut(i, height, [clip[0], clip[1]]) || cut(j, width, [clip[2], clip[3]]) {
            ctx.clipped(self.shape, i, j, self.base.0, self.base.1)
        } else if let Some((frac, rim)) = self.cached {
            let at = self.at(i, j);
            (frac[at], rim[at])
        } else {
            self.shape.cell_geom(ctx.mode, self.phase, i - self.first.0, j - self.first.1)
        }
    }

    /// `geom` of the cells of row i in columns `cols`: the cached values themselves, or else a copy in
    /// `row`.
    #[inline]
    pub fn strip<'r>(&'r self, ctx: &Context, l: usize, i: i32, cols: Range<i32>, row: &'r mut (Vec<f32>, Vec<bool>)) -> (&'r [f32], &'r [bool]) {
        let (clip, (height, width)) = (ctx.clip[l], ctx.cond[l].dim());
        let whole = !(i == 0 && clip[0] || i == height as i32 - 1 && clip[1])
            && !(cols.start == 0 && clip[2] || cols.end == width as i32 && clip[3]);
        if let (Some((frac, rim)), true) = (self.cached, whole) {
            let cells = self.at(i, cols.start)..self.at(i, cols.end);
            return (&frac[cells.clone()], &rim[cells]);
        }
        row.0.clear();
        row.1.clear();
        for j in cols {
            let (fraction, rim) = self.geom(ctx, l, i, j);
            row.0.push(fraction);
            row.1.push(rim);
        }
        (&row.0, &row.1)
    }
}

/// First and last row and column of the cells added.
pub struct Bounds(i32, i32, i32, i32);

impl Default for Bounds {
    fn default() -> Self {
        Self(i32::MAX, i32::MIN, i32::MAX, i32::MIN)
    }
}

impl Bounds {
    #[inline]
    pub fn add(&mut self, (i, j): (i32, i32)) {
        *self = Self(self.0.min(i), self.1.max(i), self.2.min(j), self.3.max(j));
    }

    /// Whether a cell is in the first or last row or column
    #[inline]
    pub fn edge(&self, (i, j): (i32, i32)) -> bool {
        i == self.0 || i == self.1 || j == self.2 || j == self.3
    }
}

/// Dense lookup over a box of cells of one level, in the tile's local cells; NONE marks cells that are
/// not nodes. The array has a one-cell border of NONE around the box, so the eight neighbours of any
/// cell in the box are in it.
#[derive(Default)]
pub struct Grid {
    pub origin: (i32, i32),
    shape: (i32, i32),
    index: Vec<u32>, // (shape.0 + 2) x (shape.1 + 2), row-major
}

impl Grid {
    /// Array length for a box of `shape` cells
    fn padded(shape: (usize, usize)) -> usize {
        (shape.0 + 2) * (shape.1 + 2)
    }

    /// An empty box of rows `rows` and columns `cols`
    pub fn reset(&mut self, rows: &Range<i32>, cols: &Range<i32>) {
        self.origin = (rows.start, cols.start);
        self.shape = (rows.len() as i32, cols.len() as i32);
        self.index.clear();
        self.index.resize(Self::padded((rows.len(), cols.len())), NONE);
    }

    /// Array position of box cell (i, j)
    #[inline]
    fn pos(&self, i: i32, j: i32) -> usize {
        (i - self.origin.0 + 1) as usize * (self.shape.1 + 2) as usize + (j - self.origin.1 + 1) as usize
    }

    #[inline]
    pub fn get(&self, i: i32, j: i32) -> u32 {
        let (r, c) = (i - self.origin.0, j - self.origin.1);
        if r < 0 || c < 0 || r >= self.shape.0 || c >= self.shape.1 {
            return NONE;
        }
        self.index[self.pos(i, j)]
    }

    #[inline]
    pub fn set(&mut self, i: i32, j: i32, node: u32) {
        let at = self.pos(i, j);
        self.index[at] = node;
    }

    /// Nodes of the eight neighbours of box cell (i, j) in COLS/ROWS order (E, S, W, N, SE, SW, NE,
    /// NW), read from the three array rows around it.
    #[inline]
    pub fn neighbours(&self, i: i32, j: i32) -> [u32; 8] {
        let stride = (self.shape.1 + 2) as usize;
        let west = self.pos(i, j) - 1;
        let n = &self.index[west - stride..west - stride + 3];
        let m = &self.index[west..west + 3];
        let s = &self.index[west + stride..west + stride + 3];
        [m[2], s[1], m[0], n[1], s[2], s[0], n[2], n[0]]
    }
}

/// Table entries of the eight same-level slots for one source row (`Tables::row`), read once for
/// every node of that row.
struct Slots<'t> {
    row: Row<'t>,     // every slot, links included
    key: i32,         // source row on geographic grids, 0 on projected ones
    dist: [f32; 8],   // same-level slots
    status: [u8; 8],
}

impl<'t> Slots<'t> {
    fn new(ctx: &'t Context, l: usize, i: i32) -> Self {
        let key = if ctx.is_geo { i } else { 0 };
        let row = ctx.tables.row(l, key);
        let mut slots = Self { row, key, dist: [0.0; 8], status: [0; 8] };
        for k in 0..8 {
            (slots.dist[k], slots.status[k]) = row.get(k);
        }
        slots
    }

    /// These slots, or those of the row of a source at local row `i`.
    #[inline]
    fn at(self, ctx: &'t Context, l: usize, i: i32) -> Self {
        if ctx.is_geo && i != self.key {
            Self::new(ctx, l, i)
        } else {
            self
        }
    }
}

/// Reusable per-thread state: the graph of one focal cell or of a block of them (`block`), routing and
/// metrics.
#[derive(Default)]
pub struct Scratch {
    pub nodes: Nodes,
    pub csr: Csr,
    pub router: Router,
    pub ranges: Vec<(u32, u32)>, // node range of each level
    pub grids: Vec<Grid>,      // node of each searched cell, per level
    numerator: Vec<f64>,       // BERI scenario accumulator
    pub counts: [u64; STATUSES], // edges by distance-table status
    pub source: u32,           // NONE when the focal cell is not in its own window
    pub isolated: bool,
    pub group: u32,      // focal cell's group under mode 1
    pub piece: Vec<u16>,  // piece of each node's cell under mode 2
    pub pieces: Vec<u16>, // pieces in each node's cell under mode 2
    multi: Vec<u32>,      // `Strict::multi_id` of each node's cell under mode 2
    linked: Vec<u16>,     // mode 2: pieces of a neighbouring cell linked to one node
    // Coarsest level's window where it depends on the focal row, for `SIDE` rows, then with its halo
    pub rows: Vec<RowShape>,
    pub far: bool,           // windows have their halo, during the second search (`halo`)
    pub lanes: Lanes,        // focal cells searched together
    pub alone: u64,          // focal cells of blocks that were evaluated alone
}

/// Edges per node that `Scratch` has room for: eight neighbours and four links to the next level
const NODE_EDGES: usize = 12;

/// Most cells of one focal cell's window whose edges `Csr` can index in u32
pub const MAX_CELLS: usize = u32::MAX as usize / NODE_EDGES;

impl Scratch {
    /// Scratch sized for the largest graph of a block inside the tile, so blocks never allocate. The
    /// router serves few focal cells (`block`) and grows with the windows it meets.
    pub fn new(ctx: &Context) -> Self {
        let mut scratch = Self::default();
        let n_levels = ctx.levels.len();
        // The graph of a block of focal cells is the largest
        let nodes = ctx.block_cells().min(MAX_CELLS);
        for l in 0..n_levels {
            let mut grid = Grid::default();
            grid.index.reserve(Grid::padded(ctx.block_box(l)));
            scratch.grids.push(grid);
        }
        let n = &mut scratch.nodes;
        n.level.reserve(nodes + 1);
        n.cell.reserve(nodes + 1);
        n.frac.reserve(nodes + 1);
        n.cond.reserve(nodes + 1);
        n.trav.reserve(nodes + 1);
        n.weight.reserve(nodes + 1);
        n.reference.reserve(nodes + 1);
        n.count.reserve(nodes + 1);
        n.pa.reserve(nodes + 1);
        n.rim.reserve(nodes + 1);
        if ctx.strict.is_some() {
            scratch.piece.reserve(nodes + 1);
            scratch.pieces.reserve(nodes + 1);
            scratch.multi.reserve(nodes + 1);
        }
        n.sims.reserve((nodes + 1) * ctx.n_scen());
        scratch.csr.offsets.reserve(nodes + 2);
        scratch.csr.edges.reserve(NODE_EDGES * nodes);
        scratch.csr.links.reserve(nodes + 1);
        scratch.ranges.reserve(n_levels);
        scratch.numerator.reserve(ctx.n_scen());
        scratch.lanes.reserve(ctx, nodes);
        if ctx.outer.as_ref().is_some_and(Outer::by_row) {
            let row = |templates: &Templates| RowShape::new(&templates.shapes[n_levels - 1], ctx.cond[0].ncols());
            scratch.rows.resize_with(SIDE, || row(&ctx.templates));
            if let Some(halo) = &ctx.halo {
                scratch.rows.resize_with(2 * SIDE, || row(&halo.templates));
            }
        }
        scratch
    }

    /// Retained capacity in bytes
    pub fn bytes(&self) -> usize {
        self.nodes.bytes()
            + self.csr.bytes()
            + self.router.bytes()
            + self.ranges.capacity() * 8
            + self.grids.iter().map(|g| g.index.capacity() * 4).sum::<usize>()
            + self.grids.capacity() * std::mem::size_of::<Grid>()
            + self.numerator.capacity() * 8
            + std::mem::size_of_val(&self.counts)
            + (self.piece.capacity() + self.pieces.capacity()) * 2
            + self.multi.capacity() * 4
            + self.linked.capacity() * 2
            + self.rows.capacity() * std::mem::size_of::<RowShape>()
            + self.rows.iter().map(RowShape::bytes).sum::<usize>()
            + self.lanes.bytes()
    }

    /// Indicator value of focal cell ij; fails when a path length or the score has no f32 value.
    pub fn eval(&mut self, ctx: &Context, i: usize, j: usize) -> Result<f32> {
        self.build(ctx, i, j);
        self.route(ctx)?;
        if self.misses(ctx, i, j) {
            self.far = true;
            self.build(ctx, i, j);
            let routed = self.route(ctx);
            self.far = false;
            routed?;
        }
        self.score(ctx)
    }

    /// Nodes and edges of focal cell ij. `eval`'s steps are separate functions so diagnostics
    /// (`verify::profile_phases`) can time the same code.
    pub fn build(&mut self, ctx: &Context, i: usize, j: usize) {
        self.admit_window(ctx, i, j);
        self.climate(ctx, i, j);
        self.connect(ctx, i, j);
    }

    /// Whether the search missed land in the window that touching traversable cells link to focal cell ij.
    fn misses(&self, ctx: &Context, i: usize, j: usize) -> bool {
        let Some(halo) = &ctx.halo else { return false };
        let (nodes, tree, own) = (&self.nodes, &self.router.altered, halo.own((i, j)));
        !tree.order.is_empty()
            && (0..nodes.len()).any(|u| {
                tree.parent[u] == NONE && nodes.count[u] > 0.0 && halo.linked(own, nodes.level[u] as usize, nodes.cell[u])
            })
    }

    /// Both searches from the focal cell, or none when it has no destinations. With the halo, what they
    /// miss is then looked for beyond the window, and its area scaled by its passage (`halo`).
    pub(crate) fn route(&mut self, ctx: &Context) -> Result<()> {
        if self.source == NONE || (self.isolated && ctx.pa_to_pa) {
            // No destinations: the legacy graph searched from a phantom node, or was emptied
            self.router.clear();
            Ok(())
        } else if self.far {
            self.router.route_far(&self.csr, &mut self.nodes, self.source)
        } else {
            self.router.route(&self.csr, self.source)
        }
    }

    /// Empties the graph.
    pub fn clear(&mut self) {
        self.nodes.clear();
        self.csr.clear();
        self.ranges.clear();
        self.piece.clear();
        self.pieces.clear();
        self.multi.clear();
    }

    /// Nodes of focal cell ij: every level's window cells.
    pub(crate) fn admit_window(&mut self, ctx: &Context, i: usize, j: usize) {
        self.clear();
        if let Some(gate) = &ctx.gate {
            self.group = gate.group(0, [i, j]);
        }
        let mut rows = std::mem::take(&mut self.rows);
        for l in 0..ctx.levels.len() {
            self.admit(ctx, l, &ctx.window(&mut rows, l, (i as i32, j as i32), self.far));
        }
        self.rows = rows;
    }

    /// BERI: the similarity of every node, for every scenario, with focal cell ij's current
    /// climate: from the node's part when it stands for one part of a cell holding several (crossing
    /// modes), else from its cell's means. Kept out of admission and out of line, so connectedness
    /// runs do not carry it (inlined into `eval` it slowed connectedness by about 8%).
    #[inline(never)]
    pub(crate) fn climate(&mut self, ctx: &Context, i: usize, j: usize) {
        let Some(climate) = &ctx.climate else { return };
        let (current, finite) = climate.current(i, j);
        self.nodes.sims.clear();
        for u in 0..self.nodes.len() {
            let part = self.part(ctx, u);
            let sims = &mut self.nodes.sims;
            match part {
                Some(part) => part_sims(current, &part.bands, climate.scenarios(), sims),
                None => {
                    let (l, (ci, cj)) = (self.nodes.level[u] as usize, self.nodes.cell[u]);
                    climate.sims(current, finite, l, (ci as usize, cj as usize), sims);
                }
            }
        }
    }

    /// Under a crossing mode, the part node u stands for when its cell holds several.
    #[inline]
    pub fn part<'c>(&self, ctx: &'c Context, u: usize) -> Option<&'c Part> {
        let l = self.nodes.level[u] as usize;
        match (&ctx.gate, &ctx.strict) {
            (Some(gate), _) => {
                let at = [self.nodes.cell[u].0 as usize, self.nodes.cell[u].1 as usize];
                (gate.group(l, at) == MIXED).then(|| gate.part(l, at, self.group)).flatten()
            }
            (None, Some(st)) => st.body(l, self.multi[u]).map(|m| &m.parts[self.piece[u] as usize]),
            (None, None) => None,
        }
    }

    /// Edges of the admitted nodes, from focal cell ij as the source.
    pub(crate) fn connect(&mut self, ctx: &Context, i: usize, j: usize) {
        let (bi, bj) = (i as i32, j as i32);
        // The focal cell must be in its own first-level window to be a source
        self.source = self.grids[0].get(bi, bj);
        self.isolated = self.source != NONE
            && (0..8).all(|k| self.grids[0].get(bi + COLS[k], bj + ROWS[k]) == NONE);
        if self.isolated {
            self.synthetic(ctx, bi, bj);
        } else {
            match &ctx.strict {
                None => self.link(ctx),
                Some(st) => self.link_strict(ctx, st),
            }
        }
    }

    /// Admit level `l`'s window cells row by row, as `collect_annulus` does.
    fn admit(&mut self, ctx: &Context, l: usize, window: &Window) {
        let start = self.nodes.len();
        let (rows, cols) = window.cells(ctx, l);
        self.grids[l].reset(&rows, &cols);
        let mut bounds = Bounds::default();
        for i in rows {
            for j in cols.clone() {
                let (fraction, rim) = window.geom(ctx, l, i, j);
                if fraction == 0.0 {
                    continue;
                }
                let node = self.nodes.len() as u32;
                if self.push_cell(ctx, l, [i as usize, j as usize], fraction, rim) {
                    self.grids[l].set(i, j, node);
                    bounds.add((i, j));
                }
            }
        }
        if ctx.mode == WindowMode::Square {
            // A square window's rim is the edge of the box around its admitted cells
            for u in start..self.nodes.len() {
                self.nodes.rim[u] = bounds.edge(self.nodes.cell[u]);
            }
        }
        self.ranges.push((start as u32, self.nodes.len() as u32));
    }

    /// Admit the nodes of one cell under the call's crossing mode; returns whether there are any.
    #[inline]
    pub fn push_cell(&mut self, ctx: &Context, l: usize, at: [usize; 2], fraction: f32, rim: bool) -> bool {
        match (&ctx.gate, &ctx.strict) {
            (Some(gate), _) => self.push_gated(ctx, gate, l, at, fraction, rim),
            (None, Some(st)) => self.push_strict(ctx, st, l, at, fraction, rim),
            (None, None) => self.push(ctx, l, at, fraction, rim),
        }
    }

    /// Admit one cell when its condition and weight are usable; returns whether it was added.
    #[inline]
    fn push(&mut self, ctx: &Context, l: usize, at: [usize; 2], fraction: f32, rim: bool) -> bool {
        let condition = ctx.cond[l][at];
        if condition.is_nan() {
            return false;
        }
        let weight = ctx.area(l, at);
        if !weight.is_finite() {
            return false;
        }

        // PARC target-gating: protected fraction of this destination cell (1.0 when gating is
        // off), applied to the connectedness numerator only (see metrics.rs).
        let pa_value = match &ctx.pa {
            Some(pa) => {
                let f = pa[l][at];
                if f.is_finite() {
                    f
                } else {
                    0.0
                }
            }
            None => 1.0,
        };
        // Traversal value falls back to the condition value if resistance is missing or
        // non-finite here, so admitted cells always have a finite traversal value.
        let t = match &ctx.trav {
            Some(trav) => Some(trav[l][at]).filter(|v| v.is_finite()).unwrap_or(condition),
            None => condition,
        };

        let n = &mut self.nodes;
        n.level.push(l as u8);
        n.cell.push((at[0] as i32, at[1] as i32));
        n.frac.push(fraction);
        n.cond.push(condition);
        n.trav.push(t);
        n.weight.push(land_weight(t, ctx.factor));
        n.reference.push(1.0);
        n.count.push(weight * fraction);
        n.pa.push(pa_value);
        n.rim.push(rim);
        true
    }

    /// Mode 1: `push` admitting only the focal cell's group, with crossable NoData at no area.
    #[inline]
    fn push_gated(&mut self, ctx: &Context, gate: &Gate, l: usize, at: [usize; 2], fraction: f32, rim: bool) -> bool {
        let group = gate.group(l, at);
        if group == MIXED {
            // The focal group's part of a cell holding several groups
            let Some(part) = gate.part(l, at, self.group) else { return false };
            let (c, w) = part.habitat();
            self.push_node(ctx, l, at, fraction, rim, c, w, part.trav, part.cross, part.pa);
            return true;
        }
        if group == 0 || group != self.group {
            return false; // nothing traversable here, or another group's land
        }
        self.push_single(ctx, l, at, fraction, rim);
        true
    }

    /// A cell whose traversable cells form one group or piece: the overviews hold its values,
    /// land only for condition, weight, traversal and protected fraction, with crossable NoData's
    /// share of path weights.
    #[inline(always)]
    fn push_single(&mut self, ctx: &Context, l: usize, at: [usize; 2], fraction: f32, rim: bool) {
        let (mut c, mut w) = (ctx.cond[l][at], ctx.area(l, at));
        let t = match &ctx.trav {
            Some(trav) => Some(trav[l][at]).filter(|v| v.is_finite()).unwrap_or(c),
            None => c,
        };
        let x = ctx.share(l, at);
        if c.is_nan() || !w.is_finite() {
            (c, w) = (0.0, 0.0); // crossable NoData only: no habitat area
        }
        let pa = match &ctx.pa {
            Some(pa) => Some(pa[l][at]).filter(|f| f.is_finite()).unwrap_or(0.0),
            None => 1.0,
        };
        self.push_node(ctx, l, at, fraction, rim, c, w, t, x, pa);
    }

    /// Strict mode: admit every piece of one cell, in piece order; returns whether it has any.
    #[inline]
    fn push_strict(&mut self, ctx: &Context, st: &Strict, l: usize, at: [usize; 2], fraction: f32, rim: bool) -> bool {
        let (i, j) = (at[0] as i32, at[1] as i32);
        let kind = if l == 0 { 1 } else { st.kind(l, i, j) };
        match kind {
            0 => false,
            MULTI => {
                let id = st.multi_id(l, i, j);
                let m = st.body(l, id).unwrap();
                for (b, p) in m.parts.iter().enumerate() {
                    let (c, w) = p.habitat();
                    self.push_node(ctx, l, at, fraction, rim, c, w, p.trav, p.cross, p.pa);
                    self.piece.push(b as u16);
                    self.pieces.push(m.parts.len() as u16);
                    self.multi.push(id);
                }
                true
            }
            _ => {
                if l == 0 && !ctx.passable(i, j) {
                    return false; // NoData that cannot be crossed
                }
                self.push_single(ctx, l, at, fraction, rim);
                self.piece.push(0);
                self.pieces.push(1);
                self.multi.push(NONE);
                true
            }
        }
    }

    /// A node under a crossing mode: habitat `c` and area `w`, land traversal `t` and crossable
    /// NoData's share `x` of its path weights.
    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn push_node(&mut self, ctx: &Context, l: usize, at: [usize; 2], fraction: f32, rim: bool, c: f32, w: f32, t: f32, x: f32, pa: f32) {
        let n = &mut self.nodes;
        n.level.push(l as u8);
        n.cell.push((at[0] as i32, at[1] as i32));
        n.frac.push(fraction);
        n.cond.push(c);
        n.trav.push(t);
        n.weight.push(mixed_weight(t, x, ctx.factor, ctx.cost));
        n.reference.push(reference_weight(x, ctx.cost));
        n.count.push(w * fraction.max(0.0));
        n.pa.push(pa);
        n.rim.push(rim);
    }

    /// Strict mode `link`: the same candidate edges, kept only between pieces whose base cells
    /// overlap or are 8-adjacent, or that relaxed contact links. Edge distances and order are those of
    /// `link`; the pieces of one target cell follow in piece order.
    ///
    /// An edge pays for the water of the piece it enters. A diagonal under relaxed contact passes through a
    /// piece of a corner cell without entering it, so between two pieces of land alone the water in
    /// that piece would be crossed for nothing. Such an edge pays a `toll` besides, on both landscapes.
    #[inline(never)]
    pub fn link_strict(&mut self, ctx: &Context, st: &Strict) {
        let tolled = ctx.cost > 1.0 && ctx.cross.is_some();
        for l in 0..ctx.levels.len() {
            let transform = ctx.transforms[l].expect("Missing level in Affine set.");
            let (start, end) = self.ranges[l];
            let origin = ctx.origin(l);
            let mut slots = Slots::new(ctx, l, self.nodes.cell.get(start as usize).map_or(0, |c| c.0));

            for u in start as usize..end as usize {
                let (i, j) = self.nodes.cell[u];
                slots = slots.at(ctx, l, i);
                let a = self.piece[u] as usize;
                let multi_u = st.body(l, self.multi[u]);
                // Directions in which this piece touches some piece of the neighbouring cell.
                // Level 1: every admitted neighbour is a traversable base cell, and touches
                let dirs = match multi_u {
                    Some(m) => m.touch[a].iter().fold(0u8, |acc, &(k, _)| acc | 1 << k),
                    None if l == 0 => 0xFF,
                    None => st.bits(l, i, j, |_, _| false),
                };
                // Relaxed contact of a single piece with single diagonal neighbours, precomputed
                let relaxed = if st.relax && l > 0 && multi_u.is_none() { st.relaxed(l, i, j) } else { 0 };
                for (k, v0) in self.grids[l].neighbours(i, j).into_iter().enumerate() {
                    if v0 == NONE {
                        continue;
                    }
                    // Relaxed contact: diagonal pieces that both touch a piece of a corner cell
                    let relax = st.relax && l > 0 && k >= 4;
                    let touching = dirs & (1 << k) != 0;
                    if !touching && !relax {
                        continue;
                    }
                    let multi_v = st.body(l, self.multi[v0 as usize]);
                    let status = slots.status[k];
                    let dist = if status <= BOUNDED {
                        slots.dist[k]
                    } else {
                        far(&transform, (i, j), &transform, self.nodes.cell[v0 as usize], ctx.is_geo)
                    };
                    if multi_u.is_none() && multi_v.is_none() {
                        // Two single pieces: their touch bit, else the precomputed relaxed bit
                        if touching || relaxed & (1 << k) != 0 {
                            self.counts[status as usize] += 1;
                            let (w, r) = (self.nodes.weight[v0 as usize], self.nodes.reference[v0 as usize]);
                            self.csr.edges.push(Edge::new(v0, w, r, dist));
                            if tolled && !touching && self.dry(u) && self.dry(v0 as usize) {
                                self.toll(ctx, st, &slots, l, u, k, 0);
                            }
                        }
                        continue;
                    }
                    // A cell of several pieces: the neighbour's pieces that `Strict::touches` or
                    // `through` accept, listed from the contacts, in piece order
                    let mut linked = std::mem::take(&mut self.linked);
                    linked.clear();
                    st.contacts(l, i, j, a, k, multi_u, multi_v, |b| linked.push(b));
                    if relax {
                        st.through_all(l, i, j, a, k, multi_u, |b, _, _, _| linked.push(b));
                    }
                    linked.sort_unstable();
                    linked.dedup();
                    for &b in &linked {
                        self.counts[status as usize] += 1;
                        let v = v0 + b as u32;
                        let (w, r) = (self.nodes.weight[v as usize], self.nodes.reference[v as usize]);
                        self.csr.edges.push(Edge::new(v, w, r, dist));
                        if tolled && relax && self.dry(u) && self.dry(v as usize) {
                            self.toll(ctx, st, &slots, l, u, k, b);
                        }
                    }
                    self.linked = linked;
                }

                self.csr.turn();
                if ctx.fringe[l] && self.nodes.rim[u] {
                    let upper = ctx.transforms[l + 1].unwrap();
                    // Next-level cells, as offsets from this cell's parent, that hold base cells
                    // this piece overlaps or touches: bit (di + 1) * 3 + dj + 1
                    let dirs = if l == 0 { st.bits(0, i, j, |a, b| ctx.passable(a, b)) } else { dirs };
                    let parent = st.parent(l, i, j);
                    let mut near = 1u16 << 4;
                    for k in 0..8 {
                        if dirs & (1 << k) != 0 {
                            let q = st.parent(l, i + COLS[k], j + ROWS[k]);
                            near |= 1 << ((q.0 - parent.0 + 1) * 3 + q.1 - parent.1 + 1);
                        }
                    }
                    for ((di, dj), slot) in links(((origin.0 + i) & 1, (origin.1 + j) & 1)) {
                        let target = (parent.0 + di, parent.1 + dj);
                        let v0 = self.grids[l + 1].get(target.0, target.1);
                        if v0 == NONE {
                            continue;
                        }
                        let count = self.pieces[v0 as usize] as usize;
                        let multi_t = st.body(l + 1, self.multi[v0 as usize]);
                        let rel = st.rel(l, i, j, target);
                        // The distance, from the first linked piece on
                        let mut dist = None;
                        for q in 0..count {
                            // Pieces of the target linked to this piece
                            let linked = match multi_t {
                                Some(mt) => mt.kids[q].binary_search(&(rel.0, rel.1, a as u16)).is_ok(), // sorted
                                // One piece: it contains this piece, or holds a piece it touches
                                None => near & (1 << ((di + 1) * 3 + dj + 1)) != 0,
                            };
                            if linked {
                                let (d, status) = *dist.get_or_insert_with(|| {
                                    let (d, status) = slots.row.get(8 + slot as usize);
                                    if status <= BOUNDED {
                                        (d, status)
                                    } else {
                                        (far(&transform, (i, j), &upper, self.nodes.cell[v0 as usize], ctx.is_geo), status)
                                    }
                                });
                                self.edge(v0 + q as u32, d, status);
                            }
                        }
                    }
                }
                self.csr.close();
            }
        }
    }

    /// Whether node u is land alone, so that edges into it pay for no water.
    #[inline]
    fn dry(&self, u: usize) -> bool {
        self.nodes.reference[u] <= 1.0
    }

    /// Strict mode: lengthens the last edge, a diagonal in direction k from node u to piece b of the
    /// neighbouring cell, by what water adds to the step into a corner cell's piece that links the two:
    /// the least over such pieces, and nothing where u and b touch.
    #[inline(never)]
    #[allow(clippy::too_many_arguments)]
    fn toll(&mut self, ctx: &Context, st: &Strict, slots: &Slots, l: usize, u: usize, k: usize, b: u16) {
        let ((i, j), a, multi) = (self.nodes.cell[u], self.piece[u] as usize, st.body(l, self.multi[u]));
        let transform = ctx.transforms[l].expect("Missing level in Affine set.");
        let mut least = f32::INFINITY;
        st.contacts(l, i, j, a, k, multi, st.multi(l, i + COLS[k], j + ROWS[k]), |c| {
            if c == b {
                least = 0.0;
            }
        });
        st.through_all(l, i, j, a, k, multi, |c, corner, piece, first| {
            if c == b && least > 0.0 {
                let share = ctx.water(st, l, corner, piece);
                let dist = if slots.status[first] <= BOUNDED {
                    slots.dist[first]
                } else {
                    far(&transform, (i, j), &transform, corner, ctx.is_geo)
                };
                least = least.min(if share > 0.0 { dist * share * (ctx.cost - 1.0) } else { 0.0 });
            }
        });
        debug_assert!(least.is_finite());
        let edge = self.csr.edges.last_mut().expect("toll follows its edge");
        edge.adj += least;
        edge.geo += least;
    }

    #[inline]
    fn edge(&mut self, v: u32, dist: f32, status: u8) {
        self.counts[status as usize] += 1;
        let (w, r) = (self.nodes.weight[v as usize], self.nodes.reference[v as usize]);
        self.csr.edges.push(Edge::new(v, w, r, dist));
    }

    /// Edges of every node in node order: same-level queen neighbours in COLS/ROWS order, then
    /// links to the next level in `get_edge_neighbours` order for fringe-eligible nodes. Table
    /// distances are read once per level, or per source row on geographic grids; edges whose slot
    /// has no table distance get the legacy distance (`far`).
    pub fn link(&mut self, ctx: &Context) {
        for l in 0..ctx.levels.len() {
            // `core::validate` requires a transform for every level and continuous levels, which
            // the legacy builder needs for its node mapping
            let transform = ctx.transforms[l].expect("Missing level in Affine set.");
            let (start, end) = self.ranges[l];
            debug_assert!(
                l == 0 || ctx.fringe[l - 1] || start == end,
                "levels must form a continuous power-of-two sequence"
            );
            let origin = ctx.origin(l);
            let mut slots = Slots::new(ctx, l, self.nodes.cell.get(start as usize).map_or(0, |c| c.0));

            for u in start as usize..end as usize {
                let (i, j) = self.nodes.cell[u];
                slots = slots.at(ctx, l, i);
                for (k, v) in self.grids[l].neighbours(i, j).into_iter().enumerate() {
                    if v == NONE {
                        continue;
                    }
                    let status = slots.status[k];
                    self.counts[status as usize] += 1;
                    let (w, r) = (self.nodes.weight[v as usize], self.nodes.reference[v as usize]);
                    let dist = if status <= BOUNDED {
                        slots.dist[k]
                    } else {
                        far(&transform, (i, j), &transform, self.nodes.cell[v as usize], ctx.is_geo)
                    };
                    self.csr.edges.push(Edge::new(v, w, r, dist));
                }

                self.csr.turn();
                if ctx.fringe[l] && self.nodes.rim[u] {
                    let (upper, up) = (ctx.transforms[l + 1].unwrap(), ctx.origin(l + 1));
                    let (gi, gj) = (origin.0 + i, origin.1 + j);
                    let parent = ((gi >> 1) - up.0, (gj >> 1) - up.1);
                    for ((di, dj), slot) in links((gi & 1, gj & 1)) {
                        let v = self.grids[l + 1].get(parent.0 + di, parent.1 + dj);
                        if v != NONE {
                            let (d, status) = slots.row.get(8 + slot as usize);
                            self.counts[status as usize] += 1;
                            let dist = if status <= BOUNDED {
                                d
                            } else {
                                far(&transform, (i, j), &upper, self.nodes.cell[v as usize], ctx.is_geo)
                            };
                            let (w, r) = (self.nodes.weight[v as usize], self.nodes.reference[v as usize]);
                            self.csr.edges.push(Edge::new(v, w, r, dist));
                        }
                    }
                }
                self.csr.close();
            }
        }
    }

    /// An isolated source keeps only a synthetic edge to a fake copy of itself one row down,
    /// or no edge at all under PA target-gating.
    fn synthetic(&mut self, ctx: &Context, bi: i32, bj: i32) {
        let transform = ctx.transforms[0].expect("Missing level in Affine set.");
        if ctx.pa_to_pa {
            return;
        }
        let s = self.source as usize;
        // Distance to the next row's centre, also outside the raster
        let (d, status) = ctx.tables.get(0, bi, SYNTHETIC);
        self.counts[status as usize] += 1;
        let dist = if status <= BOUNDED {
            d
        } else {
            let (x1, y1) = transform.xy(bi, bj);
            let (x2, y2) = transform.xy(bi + 1, bj);
            distances::distance_km(x1, y1, x2, y2, ctx.is_geo)
        };
        // The legacy fake node id is the source's + 1, i.e. the next column
        let fake = self.nodes.len() as u32;
        self.nodes.push_copy(s, (bi, bj + 1), ctx.n_scen());
        for u in 0..self.nodes.len() {
            if u == s {
                let (w, r) = (self.nodes.weight[s], self.nodes.reference[s]);
                self.csr.edges.push(Edge::new(fake, w, r, dist));
            }
            self.csr.turn();
            self.csr.close();
        }
    }

    /// BERI or connectedness of the routed destinations, averaged over lambdas; fails when it is too
    /// large for an f32 (`metrics::beri_score`).
    pub(crate) fn score(&mut self, ctx: &Context) -> Result<f32> {
        if ctx.lambdas.is_empty() {
            return Ok(0.0);
        }
        let (paths, nodes, numerator) = (&self.router.paths, &self.nodes, &mut self.numerator);
        let sum: f64 = ctx
            .lambdas
            .iter()
            .map(|&lambda| {
                if ctx.climate.is_some() {
                    metrics::beri_score(paths, nodes, ctx.n_scen(), lambda, numerator)
                } else {
                    metrics::connectedness(paths, nodes, lambda)
                }
            })
            .sum();
        let score = (sum / ctx.lambdas.len() as f64) as f32;
        ensure!(score.is_finite(), metrics::OVERFLOW);
        Ok(score)
    }
}

/// Distance in km between cell `a` of the grid `ta` and cell `b` of the grid `tb`, for edges
/// whose table entry is missing. Cold and out of line so that the optimiser does not compute it
/// speculatively inside the strict-mode loops (libm calls count as free of side effects).
#[cold]
#[inline(never)]
fn far(ta: &Affine, a: (i32, i32), tb: &Affine, b: (i32, i32), geo: bool) -> f32 {
    let (x1, y1) = ta.xy(a.0, a.1);
    let (x2, y2) = tb.xy(b.0, b.1);
    distances::distance_km(x1, y1, x2, y2, geo)
}

#[cfg(test)]
pub mod tests {
    use super::*;
    use crate::graph::NO_SIM;
    use crate::core::prepare;
    use crate::template::link_slot;
    use rayon::prelude::*;
    use crate::legacy::canonical::{self, edge_order, encode};
    use crate::legacy::Prepared;
    use crate::testkit::Fixture;

    /// The fixture's context, under its crossing mode if any (relaxed contact, as `conn` uses).
    pub fn context(f: &Fixture) -> Context<'_> {
        match &f.crossing {
            None => prepare(&f.inputs(), &f.config()).unwrap(),
            Some(cross) => crate::core::prepare_cross(&f.inputs(), &f.config(), cross, true).unwrap(),
        }
    }

    /// Legacy node id of optimized node u.
    pub fn node_id(ctx: &Context, s: &Scratch, u: usize) -> u64 {
        let level = ctx.levels[s.nodes.level[u] as usize];
        let (i, j) = s.nodes.cell[u];
        let origin = |tile0: usize| (tile0 as i32).div_euclid(level);
        encode(level, origin(ctx.offsets.0) + i, origin(ctx.offsets.1) + j).unwrap()
    }

    fn bits(sim: Option<f32>) -> u32 {
        sim.unwrap_or(NO_SIM).to_bits()
    }

    /// Per-edge distance verification counts.
    #[derive(Debug, Default, Clone, Copy)]
    pub struct Tally {
        pub edges: u64,
        pub status: [u64; STATUSES], // table hits, then fallback reasons
        pub ulp1: u64,               // distances one f32 ulp from the legacy value
        pub ulp_more: u64,           // distances further away
        pub error: f64,              // largest difference of a score from the f64 reference
    }

    impl Tally {
        pub fn add(&mut self, other: &Tally) {
            self.edges += other.edges;
            self.status.iter_mut().zip(other.status).for_each(|(a, b)| *a += b);
            self.ulp1 += other.ulp1;
            self.ulp_more += other.ulp_more;
            self.error = self.error.max(other.error);
        }
    }

    /// Distance slot of edge u -> v derived from node cells, independently of templates.
    pub fn edge_slot(ctx: &Context, s: &Scratch, u: usize, v: usize) -> usize {
        if s.isolated {
            return SYNTHETIC;
        }
        let (lu, lv) = (s.nodes.level[u] as usize, s.nodes.level[v] as usize);
        let ((i, j), (ni, nj)) = (s.nodes.cell[u], s.nodes.cell[v]);
        if lu == lv {
            return (0..8).find(|&k| (COLS[k], ROWS[k]) == (ni - i, nj - j)).unwrap();
        }
        let origin = |level: i32| ((ctx.offsets.0 as i32).div_euclid(level), (ctx.offsets.1 as i32).div_euclid(level));
        let (o, ou) = (origin(ctx.levels[lu]), origin(ctx.levels[lv]));
        let (g, h) = ((o.0 + i, o.1 + j), (ou.0 + ni, ou.1 + nj));
        let parity = (g.0.rem_euclid(2), g.1.rem_euclid(2));
        8 + link_slot(parity, (h.0 - g.0.div_euclid(2), h.1 - g.1.div_euclid(2))) as usize
    }

    /// Compare one focal cell against the canonical reference; returns the edge count.
    pub fn compare_cell(ctx: &Context, prepared: &Prepared, s: &mut Scratch, i: usize, j: usize) -> usize {
        let mut tally = Tally::default();
        compare_tally(ctx, prepared, s, i, j, &mut tally)
    }

    /// Largest difference allowed between a score and the f64 reference: f32 rounding of the kernels.
    pub const SCORE_TOL: f64 = 2.0e-7;

    /// `compare_cell`, also counting table hits, fallbacks and distance and score differences.
    pub fn compare_tally(
        ctx: &Context,
        prepared: &Prepared,
        s: &mut Scratch,
        i: usize,
        j: usize,
        tally: &mut Tally,
    ) -> usize {
        let at = format!("cell ({i}, {j})");
        let value = s.eval(ctx, i, j).unwrap();
        let n_scen = ctx.n_scen();

        // Nodes: legacy window cells in level order, then row-major
        let windows = prepared.windows(i, j);
        let mut u = 0;
        for (l, (level, win)) in windows.iter().enumerate() {
            assert_eq!(*level, ctx.levels[l]);
            for idx in 0..win.i_array.len() {
                assert_eq!(s.nodes.level[u] as usize, l, "{at}");
                assert_eq!(s.nodes.cell[u], (win.i_array[idx], win.j_array[idx]), "{at}");
                let trav = win.trav_values.as_ref().map_or(win.values[idx], |t| t[idx]);
                let expected = [win.fractions[idx], win.values[idx], trav, win.counts[idx], win.pa_values[idx]];
                let actual = [s.nodes.frac[u], s.nodes.cond[u], s.nodes.trav[u], s.nodes.count[u], s.nodes.pa[u]];
                assert_eq!(expected.map(f32::to_bits), actual.map(f32::to_bits), "{at}, node {u}");
                for scen in 0..n_scen {
                    assert_eq!(bits(win.sims[scen][idx]), s.nodes.sims[u * n_scen + scen].to_bits(), "{at}");
                }
                u += 1;
            }
        }
        let real_nodes = u;
        assert!(s.nodes.len() == real_nodes || (s.isolated && s.nodes.len() == real_nodes + 1));

        // Directed edges in canonical order, with their adjusted and intact lengths
        let graph = canonical::graph(prepared, i, j, &windows, None);
        let keys = edge_order(&graph, ctx.offsets);
        let mut ordered = Vec::new();
        if s.source != NONE && !(s.isolated && ctx.pa_to_pa) {
            for u in 0..s.nodes.len() {
                let (start, end) = (s.csr.offsets[u] as usize, s.csr.offsets[u + 1] as usize);
                for edge in &s.csr.edges[start..end] {
                    let key = (node_id(ctx, s, u), node_id(ctx, s, edge.to as usize));
                    let legacy = &graph.data[&key];
                    let level = if s.isolated { 0 } else { s.nodes.level[u] as usize };
                    let slot = edge_slot(ctx, s, u, edge.to as usize);
                    tally.status[ctx.tables.get(level, s.nodes.cell[u].0, slot).1 as usize] += 1;
                    tally.edges += 1;
                    let ulps = (edge.geo.to_bits() as i64 - legacy.geo_dist.to_bits() as i64).abs();
                    tally.ulp1 += (ulps == 1) as u64;
                    tally.ulp_more += (ulps > 1) as u64;
                    assert_eq!(
                        [edge.adj, edge.geo].map(f32::to_bits),
                        [legacy.adj_dist, legacy.geo_dist].map(f32::to_bits),
                        "{at}, edge {key:?}"
                    );
                    ordered.push(key);
                }
            }
            assert_eq!(ordered, keys, "{at}: edge order");
        } else if s.source == NONE {
            // The legacy graph still has its edges but routes from a phantom node
            assert_eq!(graph.source, 0, "{at}");
        } else {
            assert!(graph.data.is_empty(), "{at}");
        }

        // Destinations, both path lengths and the final value. The lengths are the same sums whatever
        // the search, so they are equal; settlement is in order of adjusted length
        let reached = canonical::reach(&graph);
        let paths = &s.router.paths;
        assert_eq!(paths.len(), reached.paths.len(), "{at}: destinations");
        for k in 0..paths.len() {
            let v = paths.node[k] as usize;
            let (adj, geo, edge) = reached.paths[&node_id(ctx, s, v)];
            assert_eq!([s.router.altered.cost[v], s.router.intact.cost[v]], [adj, geo], "{at}: path lengths");
            assert_eq!([paths.adj[k], paths.geo[k]], [adj as f32, geo as f32], "{at}: path lengths");
            assert!(paths.adj[k] >= paths.geo[k], "{at}: adjusted path shorter than the intact one");
            assert!(k == 0 || paths.adj[k] >= paths.adj[k - 1], "{at}: settlement order");
            assert_eq!(
                [s.nodes.cond[v], s.nodes.pa[v], s.nodes.count[v]].map(f32::to_bits),
                [edge.condition, edge.pa, edge.num_cells].map(f32::to_bits),
                "{at}: destination {k}"
            );
            for scen in 0..n_scen {
                assert_eq!(bits(edge.similarities[scen]), s.nodes.sims[v * n_scen + scen].to_bits());
            }
        }
        let error = (value as f64 - reached.score(prepared)).abs();
        assert!(error <= SCORE_TOL, "{at}: value {value}, off by {error}");
        tally.error = tally.error.max(error);
        ordered.len()
    }

    pub fn compare_fixture(fixture: &Fixture) -> usize {
        compare_ctx(fixture, &context(fixture))
    }

    pub fn compare_ctx(fixture: &Fixture, ctx: &Context) -> usize {
        let prepared = fixture.prepared();
        let mut scratch = Scratch::new(ctx);
        let mut edges = 0;
        for ((i, j), &masked) in fixture.mask.indexed_iter() {
            if !masked {
                edges += compare_cell(ctx, &prepared, &mut scratch, i, j);
            }
        }
        edges
    }

    #[test]
    fn matches_canonical() {
        let mut edges = 0;
        for seed in 0..300 {
            edges += compare_fixture(&Fixture::random(seed));
        }
        assert!(edges > 100_000, "{edges}");
    }

    #[test]
    fn multilevel_canonical() {
        for mode in [WindowMode::Circular, WindowMode::Square] {
            for beri in [false, true] {
                for pa_to_pa in [false, true] {
                    compare_fixture(&Fixture::multilevel(mode, beri, pa_to_pa));
                }
            }
        }
    }

    #[test]
    fn focused_cases() {
        for seed in 0..40 {
            for fixture in Fixture::focused(seed) {
                compare_fixture(&fixture);
            }
        }
    }

    // Identical output for 1, 2 and all available threads, and equal to the f64 reference within
    // rounding
    #[test]
    fn thread_counts() {
        for seed in [3, 8, 21, 42, 77] {
            let f = Fixture::random(seed);
            let mut first = None;
            for threads in [1, 2, num_cpus::get().max(3)] {
                let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
                let out = pool.install(|| crate::core::conn(&f.inputs(), &f.config()).unwrap());
                let first = first.get_or_insert_with(|| out.clone());
                assert!(crate::testkit::same_bits(&out, first), "seed {seed}, {threads} threads");
            }
            let d = crate::testkit::diff(&first.unwrap(), &f.canonical(None));
            assert!(d.mask_mismatch == 0 && d.max_abs <= SCORE_TOL, "seed {seed}: {d:?}");
        }
    }

    // After one pass over a fixture, evaluating its cells again allocates nothing
    #[test]
    fn steady_state_allocs() {
        use crate::testkit::alloc;
        for seed in [1, 5, 9, 14, 30] {
            let f = Fixture::random(seed);
            let ctx = context(&f);
            let mut scratch = Scratch::new(&ctx);
            let cells: Vec<(usize, usize)> =
                f.mask.indexed_iter().filter(|(_, &m)| !m).map(|(c, _)| c).collect();
            let first = alloc::count();
            for &(i, j) in &cells {
                scratch.eval(&ctx, i, j).unwrap();
            }
            let growth = alloc::count() - first;
            let start = alloc::count();
            for &(i, j) in &cells {
                scratch.eval(&ctx, i, j).unwrap();
            }
            assert_eq!(alloc::count() - start, 0, "seed {seed}: steady-state allocations");
            println!("seed {seed}: {} cells, {growth} growth allocations on the first pass", cells.len());
        }
    }

    /// Rebuild a context's templates with another budget and, optionally, build order.
    pub fn retemplate(ctx: &mut Context, f: &Fixture, budget: usize, order: Option<&[(usize, usize)]>) {
        let n = ctx.levels.len();
        let outer = if f.outer_window < f.window_size { f.window_size } else { f.outer_window };
        let effective: Vec<i32> = (0..n).map(|l| if l + 1 == n { outer } else { f.window_size }).collect();
        ctx.templates = Templates::new(
            &ctx.levels, &effective, f.window_size, ctx.outer.as_ref(), f.mode, &f.mask, f.offsets, budget, order,
        );
    }

    fn evaluate(ctx: &Context, f: &Fixture) -> Vec<u32> {
        let mut scratch = Scratch::new(ctx);
        f.mask
            .indexed_iter()
            .filter(|(_, &m)| !m)
            .map(|((i, j), _)| scratch.eval(ctx, i, j).unwrap().to_bits())
            .collect()
    }

    /// Distance tables and templates for a context built on one thread as `prepare` does, with
    /// the heap they retain and the peak heap while building, both counted by the allocator.
    pub fn measured(ctx: &Context, f: &Fixture, budget: usize) -> (Tables, Templates, usize, usize) {
        use crate::testkit::alloc;
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        pool.install(|| {
            // Warm rayon's own buffers on this thread first
            (0..4096).into_par_iter().for_each(|k| _ = std::hint::black_box(k));
            let n = ctx.levels.len();
            let outer = if f.outer_window < f.window_size { f.window_size } else { f.outer_window };
            let effective: Vec<i32> = (0..n).map(|l| if l + 1 == n { outer } else { f.window_size }).collect();
            let dims: Vec<(usize, usize)> = ctx.cond.iter().map(|a| a.dim()).collect();
            let before = alloc::live();
            alloc::reset_peak();
            let reserve = budget.saturating_sub(Templates::fixed(n));
            let tables = Tables::new(&ctx.levels, &ctx.transforms, &dims, ctx.offsets, &ctx.fringe, ctx.is_geo, reserve);
            let rest = budget.saturating_sub(tables.bytes);
            let outer = ctx.outer.as_ref();
            let templates = Templates::new(&ctx.levels, &effective, f.window_size, outer, f.mode, &f.mask, ctx.offsets, rest, None);
            let retained = (alloc::live() - before) as usize;
            let peak = (alloc::peak() - before) as usize;
            (tables, templates, retained, peak)
        })
    }

    // Allocator-measured cache memory equals the reported retained bytes, and the peak while
    // building stays within the reported peak and the budget, from no budget to unlimited
    #[test]
    fn cache_memory() {
        for seed in 0..20 {
            let f = Fixture::random(seed);
            let ctx = context(&f);
            let full = ctx.templates.bytes + ctx.tables.bytes;
            for budget in [0, 1 << 10, full / 3, full / 2, full, usize::MAX] {
                let (tables, templates, retained, peak) = measured(&ctx, &f, budget);
                let fixed = tables.fixed + templates.fixed;
                let at = format!("seed {seed}, budget {budget}");
                assert_eq!(retained, tables.bytes + templates.bytes, "{at}");
                assert!(peak <= tables.bytes + templates.peak, "{at}: measured peak {peak}");
                assert!(peak <= budget.max(fixed), "{at}: peak {peak}, fixed {fixed}");
            }
        }
    }

    // No cache, partial caches and shuffled build orders give the same nodes and values
    #[test]
    fn cache_variants() {
        for seed in 0..30 {
            let f = Fixture::random(seed);
            let mut ctx = context(&f);
            let expected = evaluate(&ctx, &f);
            let full = ctx.templates.bytes;
            let keys: Vec<(usize, usize)> = (0..ctx.levels.len())
                .flat_map(|l| (0..(ctx.levels[l] * ctx.levels[l]) as usize).map(move |p| (l, p)))
                .collect();
            let mut rng = crate::testkit::Rng::new(seed);
            let mut shuffled = keys.clone();
            for k in (1..shuffled.len()).rev() {
                shuffled.swap(k, rng.below(k + 1));
            }
            let reversed: Vec<(usize, usize)> = keys.iter().rev().copied().collect();
            for (budget, order) in [
                (0, None),
                (full / 2, None),
                (full, Some(shuffled.as_slice())),
                (full, Some(reversed.as_slice())),
            ] {
                retemplate(&mut ctx, &f, budget, order);
                assert!(ctx.templates.bytes <= budget.max(ctx.templates.fixed), "seed {seed}, budget {budget}");
                assert_eq!(evaluate(&ctx, &f), expected, "seed {seed}, budget {budget}");
            }
            // Nothing cached: geometry is computed per cell
            retemplate(&mut ctx, &f, 0, None);
            assert!(ctx.templates.cached.iter().all(|&n| n == 0));
            compare_ctx(&f, &ctx);
        }
    }

    // A coarsest level with its own outer boundary gives the same values whether its geometry is cached
    // for the call, for one focal row or not at all, on any number of threads. The caches stay within
    // their budgets, and evaluating cells again allocates nothing
    #[test]
    fn outer_caches() {
        use crate::testkit::{alloc, Rng};
        use crate::Config;
        let mut kinds = [0; 2]; // same window for every row, and one per row
        for seed in 0..80 {
            let f = Fixture::random(seed);
            let mut rng = Rng::new(seed);
            let base = &f.transforms[&1];
            let km = if f.is_geo { 111.2 } else { 0.001 };
            let edge = crate::template::inner_edge(*f.levels.last().unwrap() as i32, f.window_size).max(0.5);
            let radius = edge * base.x_scale.max(-base.y_scale) * km * (1.01 + 2.0 * rng.unit());
            let radius_km = (!f.is_geo || rng.chance(0.7)).then_some(radius);
            let config = Config { radius_km, lat_correction: true, ..f.config() };
            let mut ctx = prepare(&f.inputs(), &config).unwrap();
            let expected = evaluate(&ctx, &f);
            for threads in [1, 3, 8] {
                let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
                let out = pool.install(|| crate::core::conn(&f.inputs(), &config).unwrap());
                let values: Vec<u32> = out.iter().zip(&f.mask).filter(|(_, &m)| !m).map(|(v, _)| v.to_bits()).collect();
                assert_eq!(values, expected, "seed {seed}, {threads} threads");
            }

            let by_row = ctx.outer.as_ref().unwrap().by_row();
            kinds[by_row as usize] += 1;
            let mut scratch = Scratch::new(&ctx);
            let held = |s: &Scratch| s.rows.iter().map(RowShape::bytes).sum::<usize>();
            assert_eq!(held(&scratch) > 0, by_row, "seed {seed}");
            let cells: Vec<(usize, usize)> = f.mask.indexed_iter().filter(|(_, &m)| !m).map(|(c, _)| c).collect();
            let mut values = || -> Vec<u32> { cells.iter().map(|&(i, j)| scratch.eval(&ctx, i, j).unwrap().to_bits()).collect() };
            values();
            let window = held(&scratch);
            let start = alloc::count();
            cells.iter().for_each(|&(i, j)| _ = scratch.eval(&ctx, i, j).unwrap());
            assert_eq!(alloc::count() - start, 0, "seed {seed}: steady-state allocations");
            assert_eq!(window, held(&Scratch::new(&ctx)), "seed {seed}: the row cache grew");
            scratch.rows.iter_mut().for_each(|row| *row = RowShape::default()); // no row cache
            let mut values = || -> Vec<u32> { cells.iter().map(|&(i, j)| scratch.eval(&ctx, i, j).unwrap().to_bits()).collect() };
            assert_eq!(values(), expected, "seed {seed}: no row cache");

            let full = ctx.templates.bytes + ctx.tables.bytes;
            for budget in [full, full / 2, 0] {
                let (tables, templates, retained, peak) = measured(&ctx, &f, budget);
                assert_eq!(retained, tables.bytes + templates.bytes, "seed {seed}, budget {budget}");
                assert!(peak <= budget.max(tables.fixed + templates.fixed), "seed {seed}, budget {budget}: peak {peak}");
                (ctx.tables, ctx.templates) = (tables, templates);
                assert_eq!(evaluate(&ctx, &f), expected, "seed {seed}, budget {budget}");
            }
        }
        assert!(kinds.iter().all(|&n| n > 15), "{kinds:?}");
    }

    // Maximum levels 32 to 512 on small, sparse tiles: the measured cache stays within its budget
    // and levels that do not fit are evaluated per cell with identical results
    #[test]
    fn max_levels() {
        for (max_level, budget) in [(32usize, 1usize << 20), (64, 1 << 20), (128, 4 << 20), (512, 16 << 20)] {
            let mut f = Fixture::random(max_level as u64);
            f.levels = (0..=max_level.trailing_zeros()).map(|k| 1usize << k).collect();
            f.window_size = 3;
            f.outer_window = 3;
            f.offsets = (3 * max_level + 5, 7 * max_level - 3);
            f.mask.indexed_iter_mut().for_each(|((i, j), m)| *m |= (i * 7 + j * 3) % 5 != 0);
            let base_t = f.transforms[&1];
            let t = (base_t.x_scale, base_t.x_skew, base_t.x_origin, base_t.y_skew, base_t.y_scale, base_t.y_origin);
            f.transforms = crate::level_transforms(t, &f.levels, f.offsets);
            let mut ctx = context(&f);
            for budget in [budget, 64 << 10, 0] {
                let (tables, templates, retained, peak) = measured(&ctx, &f, budget);
                let fixed = tables.fixed + templates.fixed;
                assert_eq!(retained, tables.bytes + templates.bytes, "{max_level}");
                assert!(peak <= budget.max(fixed), "{max_level}: peak {peak} over {budget}");
                let uncached = templates.cached.iter().filter(|&&n| n == 0).count();
                println!(
                    "max level {max_level}, budget {budget}: retained {retained}, peak {peak}, phases {:?}",
                    templates.cached
                );
                assert!(budget > 64 << 10 || max_level < 128 || uncached > 0);
                (ctx.tables, ctx.templates) = (tables, templates);
                compare_ctx(&f, &ctx);
            }
            let stats = crate::core::conn_stats(&f.inputs(), &f.config()).unwrap().1;
            assert!(stats.cache_peak <= crate::template::CACHE_BUDGET);
            assert!(stats.cache_bytes <= stats.cache_peak && stats.cache_fixed <= stats.cache_bytes);
            assert_eq!(stats.scratch.len(), rayon::current_num_threads());
            assert!(stats.setup_s >= 0.0 && stats.process_s >= 0.0 && stats.cached.len() == f.levels.len());
        }
    }

    // Dense 256 x 256 tiles at maximum level 256, with a standard and a much larger outer window:
    // the measured cache peak stays within the 128 MiB budget (near the limit for 5/9), saturated
    // levels fall back to per-cell evaluation, and sampled cells agree across full, partial and
    // empty caches and with the canonical reference
    #[test]
    fn dense_saturation() {
        use crate::template::CACHE_BUDGET;
        for (window_size, outer_window) in [(5, 9), (9, 31)] {
            let mut f = Fixture::random(256 + outer_window as u64);
            let mut rng = crate::testkit::Rng::new(outer_window as u64);
            f.cond = Array2::from_shape_fn((256, 256), |_| 0.05 + 0.95 * rng.unit() as f32);
            f.mask = Array2::from_elem((256, 256), false);
            f.trav = None;
            f.trans = None;
            f.levels = (0..=8).map(|k| 1usize << k).collect();
            (f.window_size, f.outer_window) = (window_size, outer_window);
            f.offsets = (5, 3);
            f.transforms = crate::level_transforms(
                (100.0, 0.0, 400_000.0, 0.0, -100.0, 6_000_000.0),
                &f.levels,
                f.offsets,
            );
            let mut ctx = context(&f);
            let cells: Vec<(usize, usize)> = (0..48).map(|k| ((k * 37 + 3) % 256, (k * 91 + 11) % 256)).collect();
            let values = |ctx: &Context| -> Vec<u32> {
                let mut scratch = Scratch::new(ctx);
                cells.iter().map(|&(i, j)| scratch.eval(ctx, i, j).unwrap().to_bits()).collect()
            };
            let mut expected = None;
            for budget in [CACHE_BUDGET, CACHE_BUDGET / 8, 0] {
                let (tables, templates, retained, peak) = measured(&ctx, &f, budget);
                let fixed = tables.fixed + templates.fixed;
                println!(
                    "window {window_size}/{outer_window}, budget {budget}: retained {retained}, peak {peak}, phases {:?}",
                    templates.cached
                );
                assert_eq!(retained, tables.bytes + templates.bytes);
                assert!(peak <= budget.max(fixed), "peak {peak} over budget {budget}");
                (ctx.tables, ctx.templates) = (tables, templates);
                let got = values(&ctx);
                assert_eq!(expected.get_or_insert_with(|| got.clone()), &got, "budget {budget}");
            }
            let prepared = f.prepared();
            let mut scratch = Scratch::new(&ctx);
            for &(i, j) in cells.iter().step_by(6) {
                compare_cell(&ctx, &prepared, &mut scratch, i, j);
            }
        }
    }

    // Windows far larger than the tile: scratch grows with the tile rather than the window, and
    // uncached geometry matches the canonical reference
    #[test]
    fn huge_windows() {
        for seed in 0..6 {
            let mut f = Fixture::random(seed);
            (f.window_size, f.outer_window) = (41, 101);
            let mut ctx = context(&f);
            let scratch = Scratch::new(&ctx);
            let tile: usize = ctx.cond.iter().map(|a| a.len()).sum();
            let window: usize = ctx.templates.shapes.iter().map(|s| s.len()).sum();
            assert!(tile < window / 4, "seed {seed}: tile {tile}, window {window}");
            assert!(scratch.bytes() < (tile + 1) * 2048, "seed {seed}: scratch {}", scratch.bytes());
            for budget in [crate::template::CACHE_BUDGET, 0] {
                retemplate(&mut ctx, &f, budget, None);
                compare_ctx(&f, &ctx);
            }
        }
    }

    /// Table distances keyed by legacy node ids, for injection into the canonical reference.
    pub fn table_inject<'c, 'a>(ctx: &'c Context<'a>) -> impl Fn(u64, u64, bool) -> Option<f32> + Sync + use<'c, 'a> {
        use crate::legacy::canonical::decode;
        move |u, v, synthetic| {
            let (lu, gr, gc) = decode(u);
            let l = ctx.levels.iter().position(|&x| x == lu).unwrap();
            let row = gr - (ctx.offsets.0 as i32).div_euclid(lu);
            let slot = if synthetic {
                SYNTHETIC
            } else {
                let (lv, hr, hc) = decode(v);
                if lv == lu {
                    (0..8).find(|&k| (COLS[k], ROWS[k]) == (hr - gr, hc - gc)).unwrap()
                } else {
                    let parity = (gr.rem_euclid(2), gc.rem_euclid(2));
                    8 + link_slot(parity, (hr - gr.div_euclid(2), hc - gc.div_euclid(2))) as usize
                }
            };
            let (d, status) = ctx.tables.get(l, row, slot);
            (status <= BOUNDED).then_some(d)
        }
    }

    /// Structural comparison with tallies over a fixture set; returns the summed tally.
    fn tally_fixtures(fixtures: impl Iterator<Item = Fixture>) -> Tally {
        let mut total = Tally::default();
        for f in fixtures {
            let ctx = context(&f);
            let prepared = f.prepared();
            let mut scratch = Scratch::new(&ctx);
            for ((i, j), &masked) in f.mask.indexed_iter() {
                if !masked {
                    compare_tally(&ctx, &prepared, &mut scratch, i, j, &mut total);
                }
            }
        }
        total
    }

    // Table hits, fallbacks, one-ulp distance changes and score errors on fixtures
    #[test]
    fn table_tally() {
        let fixtures = (0..300).map(Fixture::random).chain((0..20).flat_map(Fixture::focused));
        let tally = tally_fixtures(fixtures.chain((0..40).map(Fixture::thresholds)));
        println!("{tally:?}");
        assert_eq!((tally.ulp1, tally.ulp_more), (0, 0));
        assert!(tally.status[crate::tables::EXACT as usize] > 0);
        assert!(tally.status[crate::tables::BOUNDED as usize] > 0);
        let skew = tally_fixtures((0..20).map(Fixture::skewed));
        println!("skewed: {skew:?}");
        assert_eq!(skew.status[crate::tables::SKEW as usize], skew.edges);
    }

    // Table distances injected into the f64 reference after its edge set is built change its scores by
    // rounding alone, and production equals the reference on them
    #[test]
    fn injected_canonical() {
        let fixtures = (0..80).map(Fixture::random).chain((0..20).map(Fixture::thresholds));
        for (n, f) in fixtures.chain((0..10).map(Fixture::skewed)).enumerate() {
            let ctx = context(&f);
            let inject = table_inject(&ctx);
            let injected = f.canonical(Some(&inject));
            let optimized = crate::core::conn(&f.inputs(), &f.config()).unwrap();
            for other in [optimized, f.canonical(None)] {
                let d = crate::testkit::diff(&other, &injected);
                assert!(d.mask_mismatch == 0 && d.max_abs <= SCORE_TOL, "fixture {n}: {d:?}");
            }
        }
    }
}
