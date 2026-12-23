//! Canonical reference: the legacy graph (its nodes, edge set and distances, which come from the
//! frozen construction), with the documented path weights, routed and scored independently of the
//! production code in f64:
//! - path lengths are sums of the same f32 edge lengths as in production, found by a queue-based
//!   Bellman-Ford search, so production's must equal them exactly;
//! - scores use f64 kernels with the nearest destination's exponent taken out of every weight, so
//!   production's f32 kernels must agree within rounding.
//!
//! Each source's out-edges are also enumerated in the documented production order, from decoded
//! node coordinates, independently of the production builder:
//! 1. same-level queen neighbours in the legacy `neighbours` order, which visits
//!    (di, dj) = (COLS[k], ROWS[k]) for COLS = [0, 1, 0, -1, 1, 1, -1, -1] and
//!    ROWS = [1, 0, -1, 0, 1, -1, 1, -1];
//! 2. links to the next level in `get_edge_neighbours` order.
//! The isolated-source synthetic edge (u, u + 1) is the only edge of its graph, and it is
//! enumerated as the (0, 1) neighbour.
use super::graph::{get_edge_neighbours, EdgeData, Graph, NodeId};
use super::window::FocalWindow;
use super::{map_cells, Prepared};
use ndarray::Array2;
use rustc_hash::FxHashMap;
use std::collections::VecDeque;

const COLS: [i32; 8] = [0, 1, 0, -1, 1, 1, -1, -1];
const ROWS: [i32; 8] = [1, 0, -1, 0, 1, -1, 1, -1];

/// Distance override applied once the canonical edge set is fixed: the distance of edge
/// (u, v), flagged when it is the synthetic edge, or `None` to keep the legacy distance.
pub type Inject<'a> = &'a (dyn Fn(NodeId, NodeId, bool) -> Option<f32> + Sync);

/// Decode a legacy node id into (level, global row, global column).
pub fn decode(id: NodeId) -> (i32, i32, i32) {
    ((id >> 48) as i32, ((id >> 24) & 0xFF_FFFF) as i32, (id & 0xFF_FFFF) as i32)
}

/// Encode (level, global row, global column) with the legacy [level:16 | row:24 | col:24] layout.
pub fn encode(level: i32, row: i32, col: i32) -> Option<NodeId> {
    (row >= 0 && col >= 0).then(|| ((level as u64) << 48) | ((row as u64) << 24) | col as u64)
}

/// Every edge of `graph`, grouped by source in ascending node id, in the documented order.
pub fn edge_order(graph: &Graph, offsets: (usize, usize)) -> Vec<(NodeId, NodeId)> {
    let mut sources: Vec<NodeId> = graph.data.keys().map(|&(u, _)| u).collect();
    sources.sort_unstable();
    sources.dedup();

    let origin = |tile0: usize, level: i32| (tile0 as i32).div_euclid(level);
    let mut keys = Vec::with_capacity(graph.data.len());
    for u in sources {
        let (level, row, col) = decode(u);
        for k in 0..8 {
            if let Some(v) = encode(level, row + COLS[k], col + ROWS[k]) {
                if graph.data.contains_key(&(u, v)) {
                    keys.push((u, v));
                }
            }
        }

        let local = (row - origin(offsets.0, level), col - origin(offsets.1, level));
        let (higher, count) = get_edge_neighbours(local.0, local.1, level, offsets);
        for &(hi, hj) in &higher[..count] {
            let up = level * 2;
            let global = (hi + origin(offsets.0, up), hj + origin(offsets.1, up));
            if let Some(v) = encode(up, global.0, global.1) {
                if graph.data.contains_key(&(u, v)) {
                    keys.push((u, v));
                }
            }
        }
    }
    assert_eq!(keys.len(), graph.data.len(), "Canonical order must enumerate every edge.");
    keys
}

/// Traversal value of every window node, keyed by legacy node id.
pub fn traversal(windows: &[(i32, FocalWindow)], offsets: (usize, usize)) -> FxHashMap<NodeId, f32> {
    let mut trav = FxHashMap::default();
    for (level, win) in windows {
        let origin = (
            (offsets.0 as i32).div_euclid(*level),
            (offsets.1 as i32).div_euclid(*level),
        );
        for (idx, (&i, &j)) in win.i_array.iter().zip(&win.j_array).enumerate() {
            let t = match &win.trav_values {
                Some(tv) => tv[idx],
                None => win.values[idx],
            };
            trav.insert(encode(*level, origin.0 + i, origin.1 + j).unwrap(), t);
        }
    }
    trav
}

/// Path weight of land: 1 at traversal value 1 and `max_cost` at 0.
fn land_weight(t: f32, max_cost: f32) -> f32 {
    1.0 + (max_cost - 1.0) * (1.0 - t)
}

/// The graph of cell ij once its edge set is fixed: distances replaced where `inject` gives one, and
/// `adj_dist` from the destination's traversal value and `land_weight`. The synthetic edge's fake
/// node carries the source's values.
pub fn graph(prepared: &Prepared, i: usize, j: usize, windows: &[(i32, FocalWindow)], inject: Option<Inject>) -> Graph {
    let mut graph = prepared.graph(i, j, windows);
    let trav = traversal(windows, prepared.offsets);
    let source_t = trav.get(&graph.source).copied();
    for (&(u, v), edge) in graph.data.iter_mut() {
        if let Some(d) = inject.and_then(|dist| dist(u, v, !trav.contains_key(&v))) {
            edge.geo_dist = d;
        }
        let t = trav.get(&v).copied().or(source_t).expect("Unknown edge target.");
        edge.adj_dist = land_weight(t, prepared.max_cost) * edge.geo_dist;
    }
    graph
}

/// Destinations of one graph with their f64 adjusted and intact path lengths, and an edge into each
/// for its attributes.
pub struct Reached<'a> {
    pub paths: FxHashMap<NodeId, (f64, f64, &'a EdgeData)>,
}

/// Shortest paths from the graph's source.
pub fn reach(graph: &Graph) -> Reached<'_> {
    let mut index: FxHashMap<NodeId, usize> = FxHashMap::default();
    let mut nodes: Vec<(NodeId, Option<&EdgeData>)> = Vec::new();
    let mut out: Vec<Vec<(usize, &EdgeData)>> = Vec::new();
    let mut at = |node: NodeId, nodes: &mut Vec<_>, out: &mut Vec<Vec<_>>| {
        *index.entry(node).or_insert_with(|| {
            nodes.push((node, None));
            out.push(Vec::new());
            nodes.len() - 1
        })
    };
    let source = at(graph.source, &mut nodes, &mut out);
    for (&(u, v), edge) in &graph.data {
        let (u, v) = (at(u, &mut nodes, &mut out), at(v, &mut nodes, &mut out));
        nodes[v].1 = Some(edge);
        out[u].push((v, edge));
    }
    let search = |length: fn(&EdgeData) -> f32| {
        let mut best = vec![f64::INFINITY; nodes.len()];
        best[source] = 0.0;
        let mut queue = VecDeque::from([source]);
        while let Some(u) = queue.pop_front() {
            for &(v, edge) in &out[u] {
                let cost = best[u] + length(edge) as f64;
                if cost < best[v] {
                    best[v] = cost;
                    queue.push_back(v);
                }
            }
        }
        best
    };
    let (adj, geo) = (search(|e| e.adj_dist), search(|e| e.geo_dist));
    let paths = nodes
        .iter()
        .enumerate()
        .filter(|&(v, _)| v != source && adj[v].is_finite())
        .map(|(v, &(node, edge))| (node, (adj[v], geo[v], edge.unwrap())))
        .collect();
    Reached { paths }
}

impl Reached<'_> {
    /// Mean score over the lambdas, 0 without destinations that count towards the denominator.
    pub fn score(&self, prepared: &Prepared) -> f64 {
        let n = prepared.lambdas.len();
        prepared.lambdas.iter().map(|&l| self.score_one(prepared.run_beri, l as f64)).sum::<f64>() / n.max(1) as f64
    }

    fn score_one(&self, beri: bool, lambda: f64) -> f64 {
        let exponent = |d: f64| if beri { (d / lambda).powi(2) / 283.465 } else { d / lambda };
        let sim = |e: &EdgeData, s: usize| if beri { e.similarities[s].map_or(0.0, |v| v as f64) } else { 1.0 };
        let area = |e: &EdgeData| e.num_cells as f64;
        let nearest = self.paths.values().filter(|(_, _, e)| area(e) * sim(e, 0) > 0.0).map(|&(_, g, _)| exponent(g));
        let Some(nearest) = nearest.reduce(f64::min) else { return 0.0 };
        let scenarios = if beri { self.paths.values().next().map_or(0, |(_, _, e)| e.similarities.len()) } else { 1 };
        let den: f64 =
            self.paths.values().map(|&(_, g, e)| (nearest - exponent(g)).exp() * area(e) * sim(e, 0)).sum();
        let ratios: Vec<f64> = (0..scenarios)
            .map(|s| {
                let pa = |e: &EdgeData| if beri { 1.0 } else { e.pa as f64 };
                let num: f64 = self
                    .paths
                    .values()
                    .map(|&(a, _, e)| (nearest - exponent(a)).exp() * e.condition as f64 * pa(e) * area(e) * sim(e, s))
                    .sum();
                num / den
            })
            .collect();
        let mean = ratios.iter().sum::<f64>() / scenarios as f64;
        0.5 * (mean + ratios.iter().copied().fold(f64::INFINITY, f64::min))
    }
}

/// Canonical value of cell ij, optionally with injected distances.
pub fn cell(prepared: &Prepared, i: usize, j: usize, inject: Option<Inject>) -> f32 {
    let windows = prepared.windows(i, j);
    reach(&graph(prepared, i, j, &windows, inject)).score(prepared) as f32
}

/// Canonical reference output for every unmasked cell.
pub fn conn(
    prepared: &Prepared,
    cond: &Array2<f32>,
    mask: &Array2<bool>,
    inject: Option<Inject>,
) -> Array2<f32> {
    map_cells(cond, mask, |i, j| cell(prepared, i, j, inject))
}

mod tests {
    use crate::testkit::{diff, same_bits, Fixture};
    use crate::window::WindowMode;
    use rustc_hash::FxHashMap;

    // Injecting the legacy distances themselves leaves the reference unchanged
    #[test]
    fn identity_injection() {
        for seed in 0..20 {
            let fixture = Fixture::random(seed);
            let prepared = fixture.prepared();
            let mut legacy_dist: FxHashMap<(u64, u64), f32> = FxHashMap::default();
            for ((i, j), &masked) in fixture.mask.indexed_iter() {
                if !masked {
                    let windows = prepared.windows(i, j);
                    for (&key, edge) in &prepared.graph(i, j, &windows).data {
                        legacy_dist.insert(key, edge.geo_dist);
                    }
                }
            }
            let inject = |u: u64, v: u64, _: bool| legacy_dist.get(&(u, v)).copied();
            assert!(same_bits(&fixture.canonical(None), &fixture.canonical(Some(&inject))), "seed {seed}");
        }
    }

    // Prints reference values at the multilevel sample cells, and the frozen legacy ones
    #[test]
    #[ignore]
    fn print_multilevel() {
        let cells = [(0, 1), (3, 5), (6, 8), (12, 13)];
        for mode in [WindowMode::Circular, WindowMode::Square] {
            for (beri, pa_to_pa) in [(false, false), (false, true), (true, false), (true, true)] {
                let f = Fixture::multilevel(mode, beri, pa_to_pa);
                let (legacy, canonical) = (f.legacy(), f.canonical(None));
                let show = |a: &ndarray::Array2<f32>| cells.map(|c| format!("{:.9}", a[c])).join(", ");
                println!("{mode:?} beri={beri} pa={pa_to_pa}\n  legacy    [{}]\n  canonical [{}]", show(&legacy), show(&canonical));
                println!("  whole fixture: {:?}", diff(&canonical, &legacy));
            }
        }
    }
}
