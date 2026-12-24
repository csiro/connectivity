use crate::graph::{Csr, Edge, Nodes, NONE};
use anyhow::{bail, Result};
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// Heap entry ordered by cost alone, lowest first, as in `pathfinding::dijkstra_all`,
/// so equal-cost entries pop in the same order and ties resolve the same way.
struct Queued {
    cost: f64,
    index: u32,
}

impl PartialEq for Queued {
    fn eq(&self, other: &Self) -> bool {
        self.cost == other.cost
    }
}

impl Eq for Queued {}

impl PartialOrd for Queued {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Queued {
    fn cmp(&self, other: &Self) -> Ordering {
        // Costs are finite and >= 0, and never -0 (each is a sum that starts at +0), so their bits
        // order as their values do
        other.cost.to_bits().cmp(&self.cost.to_bits())
    }
}

/// Error of a path length that is not a finite f32 number of kilometres
pub const OVERFLOW: &str = "Path cost overflow; check max_cost and resistance scaling!";

/// Shortest-path state indexed by node; `parent` is NONE until a node is reached.
#[derive(Default)]
pub struct Tree {
    pub parent: Vec<u32>,
    pub cost: Vec<f64>,  // path length in kilometres
    pub order: Vec<u32>, // settlement order
}

impl Tree {
    fn bytes(&self) -> usize {
        4 * (self.parent.capacity() + self.order.capacity()) + 8 * self.cost.capacity()
    }
}

/// Dijkstra over edge lengths in kilometres to `open` nodes, summed in f64 from the source outwards, with
/// a cost-only heap ordering and strict improvement rule. Rounding never makes a longer sum
/// shorter, so where every adjusted edge is at least as long as its intact edge, so is every
/// adjusted path.
/// Adapted from `run_dijkstra` in the pathfinding crate (Samuel Tardieu, MIT OR Apache-2.0).
fn dijkstra(
    csr: &Csr,
    source: u32,
    tree: &mut Tree,
    heap: &mut BinaryHeap<Queued>,
    length: impl Fn(&Edge) -> f32,
    open: impl Fn(usize) -> bool,
) -> Result<()> {
    let num_nodes = csr.offsets.len() - 1;
    tree.parent.clear();
    tree.parent.resize(num_nodes, NONE);
    tree.cost.clear();
    tree.cost.resize(num_nodes, 0.0);
    tree.order.clear();
    tree.parent[source as usize] = source;

    heap.clear();
    heap.push(Queued { cost: 0.0, index: source });
    while let Some(Queued { cost, index }) = heap.pop() {
        // Skip entries superseded by a cheaper path
        if cost > tree.cost[index as usize] {
            continue;
        }
        tree.order.push(index);
        let (start, end) = (csr.offsets[index as usize], csr.offsets[index as usize + 1]);
        for edge in &csr.edges[start as usize..end as usize] {
            if !open(edge.to as usize) {
                continue;
            }
            let new_cost = cost + length(edge) as f64;
            // Also fails for NaN. Negative lengths cannot occur: `core::validate` bounds the values
            // that path weights are made of
            debug_assert!(!(length(edge) < 0.0), "negative edge length");
            if !(new_cost <= f32::MAX as f64) {
                bail!(OVERFLOW);
            }
            let next = edge.to as usize;
            // Only a strictly cheaper path replaces the parent
            if tree.parent[next] != NONE && tree.cost[next] <= new_cost {
                continue;
            }
            tree.parent[next] = index;
            tree.cost[next] = new_cost;
            heap.push(Queued {
                cost: new_cost,
                index: edge.to,
            });
        }
    }
    Ok(())
}

/// Destinations in adjusted settlement order (source excluded) with their adjusted and intact
/// path lengths in kilometres, each the cost of its own search. Both cross NoData at the crossing
/// cost; the intact path has land at weight 1.
#[derive(Default)]
pub struct Paths {
    pub node: Vec<u32>,
    pub adj: Vec<f32>,
    pub geo: Vec<f32>,
}

impl Paths {
    pub fn len(&self) -> usize {
        self.node.len()
    }

    pub fn is_empty(&self) -> bool {
        self.node.is_empty()
    }

    pub fn clear(&mut self) {
        self.node.clear();
        self.adj.clear();
        self.geo.clear();
    }
}

/// A link followed from its coarser node back to the finer one
struct Back {
    from: u32,
    to: u32,
    length: f32, // distance in kilometres, without a path weight
}

/// Reusable routing state: both trees, the heap and the path stream.
#[derive(Default)]
pub struct Router {
    pub altered: Tree,
    pub intact: Tree,
    heap: BinaryHeap<Queued>,
    pub paths: Paths,
    // Second search (`halo`)
    missing: Vec<bool>, // nodes that the first search leaves out
    back: Vec<Back>,    // links back to those, by coarser node
    widest: Vec<f32>,   // widest passage of any route to each node
}

/// Links back from node `u`
fn links_back(back: &[Back], u: u32) -> &[Back] {
    let links = &back[back.partition_point(|b| b.from < u)..];
    &links[..links.partition_point(|b| b.from == u)]
}

/// Continues a finished search to the `missing` nodes, also by the links `back`, whose length is weighted
/// by the node that they lead to (`weight`). The other nodes keep their lengths. Fails as `dijkstra`
/// does.
fn fill(
    csr: &Csr,
    back: &[Back],
    missing: &[bool],
    weight: &[f32],
    tree: &mut Tree,
    heap: &mut BinaryHeap<Queued>,
    length: impl Fn(&Edge) -> f32,
) -> Result<()> {
    let reached = tree.order.len();
    heap.clear();
    for k in 0.. {
        // The nodes reached before, then the nearest of the others in turn
        let index = if k < reached {
            tree.order[k]
        } else {
            let Some(Queued { cost, index }) = heap.pop() else { break };
            if cost > tree.cost[index as usize] {
                continue;
            }
            tree.order.push(index);
            index
        };
        let u = index as usize;
        let ahead = csr.edges[csr.offsets[u] as usize..csr.offsets[u + 1] as usize].iter();
        let ahead = ahead.map(|e| (e.to as usize, length(e) as f64));
        let behind = links_back(back, index).iter().map(|b| (b.to as usize, b.length as f64 * weight[b.to as usize] as f64));
        for (to, step) in ahead.chain(behind).filter(|&(to, _)| missing[to]) {
            let cost = tree.cost[u] + step;
            if !(cost <= f32::MAX as f64) {
                bail!(OVERFLOW);
            }
            if tree.parent[to] == NONE || cost < tree.cost[to] {
                tree.parent[to] = index;
                tree.cost[to] = cost;
                heap.push(Queued { cost, index: to as u32 });
            }
        }
    }
    Ok(())
}

impl Router {
    /// Adjusted and intact searches over the same CSR from `source`; fails when a path length is not
    /// a finite f32.
    pub fn route(&mut self, csr: &Csr, source: u32) -> Result<()> {
        self.search(csr, source, |_| true)
    }

    /// `route` inside the window, whose halo is in the graph too. The nodes that it leaves out then get
    /// the lengths of routes through the halo and back to finer levels, which leave the others as they are,
    /// and their areas are scaled by the widest passage of any route to them (`halo`).
    pub fn route_far(&mut self, csr: &Csr, nodes: &mut Nodes, source: u32) -> Result<()> {
        self.search(csr, source, |v| nodes.frac[v] > 0.0)?;
        self.missing.clear();
        self.missing.extend(self.altered.parent.iter().map(|&p| p == NONE));
        self.back.clear();
        for u in (0..nodes.len()).filter(|&u| self.missing[u]) {
            for link in csr.above(u) {
                let length = link.geo / nodes.reference[link.to as usize];
                self.back.push(Back { from: link.to, to: u as u32, length });
            }
        }
        self.back.sort_unstable_by_key(|b| (b.from, b.to));

        let reached = self.altered.order.len();
        fill(csr, &self.back, &self.missing, &nodes.weight, &mut self.altered, &mut self.heap, |e| e.adj)?;
        fill(csr, &self.back, &self.missing, &nodes.reference, &mut self.intact, &mut self.heap, |e| e.geo)?;
        self.stream(reached);
        self.grade(csr, nodes);
        Ok(())
    }

    fn search(&mut self, csr: &Csr, source: u32, open: impl Fn(usize) -> bool) -> Result<()> {
        dijkstra(csr, source, &mut self.altered, &mut self.heap, |e| e.adj, &open)?;
        dijkstra(csr, source, &mut self.intact, &mut self.heap, |e| e.geo, &open)?;
        self.paths.clear();
        self.stream(1); // the source settles first
        Ok(())
    }

    /// Adds the destinations settled from position `from` on to the path stream.
    fn stream(&mut self, from: usize) {
        for &v in &self.altered.order[from..] {
            self.paths.node.push(v);
            self.paths.adj.push(self.altered.cost[v as usize] as f32);
            self.paths.geo.push(self.intact.cost[v as usize] as f32);
        }
    }

    /// Scales the areas of the `missing` nodes by the widest passage of any route to them, which is the
    /// least passage of the halo cells it goes through.
    fn grade(&mut self, csr: &Csr, nodes: &mut Nodes) {
        let Self { heap, missing, back, widest, .. } = self;
        widest.clear();
        widest.extend(missing.iter().map(|&m| if m { 0.0 } else { 1.0 }));
        heap.clear(); // widest first: the cost is 1 less the passage
        heap.extend((0..nodes.len()).filter(|&u| !missing[u]).map(|u| Queued { cost: 0.0, index: u as u32 }));
        while let Some(Queued { cost, index }) = heap.pop() {
            let u = index as usize;
            if cost > 1.0 - widest[u] as f64 {
                continue;
            }
            let through = if nodes.frac[u] < 0.0 { widest[u].min(-nodes.frac[u]) } else { widest[u] };
            let ahead = csr.edges[csr.offsets[u] as usize..csr.offsets[u + 1] as usize].iter().map(|e| e.to);
            for to in ahead.chain(links_back(back, index).iter().map(|b| b.to)) {
                if through > widest[to as usize] {
                    widest[to as usize] = through;
                    heap.push(Queued { cost: 1.0 - through as f64, index: to });
                }
            }
        }
        for (count, &widest) in nodes.count.iter_mut().zip(widest.iter()) {
            *count *= widest;
        }
    }

    /// No destinations: an empty graph or a source outside its window
    pub fn clear(&mut self) {
        self.altered.order.clear();
        self.intact.order.clear();
        self.paths.clear();
    }

    pub fn bytes(&self) -> usize {
        self.altered.bytes()
            + self.intact.bytes()
            + self.heap.capacity() * std::mem::size_of::<Queued>()
            + 4 * (self.paths.node.capacity() + self.paths.adj.capacity() + self.paths.geo.capacity())
            + self.missing.capacity()
            + self.back.capacity() * std::mem::size_of::<Back>()
            + self.widest.capacity() * 4
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testkit::Rng;
    use pathfinding::prelude::dijkstra_all;
    use std::cell::RefCell;

    fn csr(lists: &[Vec<(u32, f32)>]) -> Csr {
        let mut csr = Csr::default();
        csr.clear();
        for list in lists {
            for &(to, dist) in list {
                csr.edges.push(Edge::new(to, 1.0, 1.0, dist));
            }
            csr.close();
        }
        csr
    }

    /// Queen-linked grid with a shuffled per-node edge order, many ties and zero lengths. Lengths are
    /// multiples of 1/128, so that the integer costs of pathfinding's search are exact.
    fn random_graph(rng: &mut Rng, size: usize, zero_cost: bool) -> Csr {
        let mut lists = vec![Vec::new(); size * size];
        for i in 0..size as i32 {
            for j in 0..size as i32 {
                let u = i as usize * size + j as usize;
                for di in -1..=1 {
                    for dj in -1..=1 {
                        let (ni, nj) = (i + di, j + dj);
                        let outside = ni < 0 || nj < 0 || ni >= size as i32 || nj >= size as i32;
                        if (di, dj) == (0, 0) || outside {
                            continue;
                        }
                        let v = ni as usize * size + nj as usize;
                        let base = if zero_cost { 0 } else { 128 };
                        lists[u].push((v as u32, (base + rng.below(3)) as f32 / 128.0));
                    }
                }
                let n = lists[u].len();
                for k in (1..n).rev() {
                    lists[u].swap(k, rng.below(k + 1));
                }
            }
        }
        csr(&lists)
    }

    // Parents, costs and settlement order match pathfinding's search with successors in CSR order
    #[test]
    fn matches_pathfinding() {
        let mut rng = Rng::new(7);
        let mut router = Router::default();
        for size in [2, 5, 11, 25] {
            for zero_cost in [false, true] {
                let graph = random_graph(&mut rng, size, zero_cost);
                let source = rng.below(size * size) as u32;
                router.route(&graph, source).unwrap();
                for adjusted in [true, false] {
                    let order = RefCell::new(Vec::new());
                    let successors = |&u: &u32| {
                        if u != source {
                            order.borrow_mut().push(u);
                        }
                        let (s, e) = (graph.offsets[u as usize], graph.offsets[u as usize + 1]);
                        graph.edges[s as usize..e as usize]
                            .iter()
                            .map(move |e| (e.to, (if adjusted { e.adj } else { e.geo } * 128.0) as u64))
                    };
                    let expected = dijkstra_all(&source, successors);
                    let tree = if adjusted { &router.altered } else { &router.intact };
                    assert_eq!(tree.order.len(), expected.len() + 1);
                    for &i in &tree.order[1..] {
                        let (parent, cost) = expected[&i];
                        assert_eq!((parent, cost as f64 / 128.0), (tree.parent[i as usize], tree.cost[i as usize]));
                    }
                    if adjusted {
                        assert_eq!(&tree.order[1..], order.borrow().as_slice());
                    }
                }
            }
        }
    }

    // Path lengths do not depend on the order of edges, whatever ties it settles, also with land and
    // crossed NoData of different weights in both searches; adjusted paths are never the shorter
    #[test]
    fn shuffled_edges() {
        use crate::crossing::{mixed_weight, reference_weight};
        let mut rng = Rng::new(11);
        let mut router = Router::default();
        for size in [3, 9, 17] {
            let mut graph = random_graph(&mut rng, size, false);
            let share: Vec<f32> = (0..size * size).map(|_| rng.pick(&[0.0, 0.0, 0.25, 0.7, 1.0])).collect();
            let trav: Vec<f32> = (0..size * size).map(|_| rng.pick(&[0.0, 0.5, 1.0, 1.0])).collect();
            for e in &mut graph.edges {
                let v = e.to as usize;
                *e = Edge::new(e.to, mixed_weight(trav[v], share[v], 20.0, 4.0), reference_weight(share[v], 4.0), e.geo);
            }
            let mut first = None;
            for _ in 0..5 {
                router.route(&graph, 0).unwrap();
                let costs = (router.altered.cost.clone(), router.intact.cost.clone());
                assert!(costs.0.iter().zip(&costs.1).all(|(a, g)| a >= g));
                assert_eq!(first.get_or_insert_with(|| costs.clone()), &costs);
                for (&start, &end) in graph.offsets.iter().zip(&graph.offsets[1..]) {
                    let edges = &mut graph.edges[start as usize..end as usize];
                    (1..edges.len()).rev().for_each(|k| edges.swap(k, rng.below(k + 1)));
                }
            }
        }
    }

    // Steps far shorter than the path add up: in f32 both 1 km steps would vanish at 16,777 km
    #[test]
    fn sums_small_steps() {
        let graph = csr(&[vec![(1, 16_777_216.0)], vec![(2, 1.0)], vec![(3, 1.0)], vec![]]);
        let mut router = Router::default();
        router.route(&graph, 0).unwrap();
        assert_eq!(*router.paths.adj.last().unwrap(), 16_777_218.0);
    }

    // A path length without a finite f32 value fails, in every build profile, and so does NaN
    #[test]
    fn rejects_overflow() {
        for length in [f32::MAX, f32::INFINITY, f32::NAN] {
            let graph = csr(&[vec![(1, 3.0e38)], vec![(2, length)], vec![]]);
            let error = Router::default().route(&graph, 0).unwrap_err();
            assert_eq!(error.to_string(), OVERFLOW);
        }
        let graph = csr(&[vec![(1, 3.0e38)], vec![(2, 1.0)], vec![]]);
        assert!(Router::default().route(&graph, 0).is_ok());
    }

    // Source, a halo cell of passage 0.25, a coarse cell and a finer one that only links up to it: the last
    // two are found through the halo, the finer one by its link back, whose length its own weight sets
    #[test]
    fn routes_through_halo() {
        let mut nodes = Nodes::default();
        for (frac, weight) in [(1.0, 1.0), (-0.25, 1.0), (1.0, 2.0), (1.0, 3.0)] {
            nodes.frac.push(frac);
            nodes.cond.push(1.0);
            nodes.weight.push(weight);
            nodes.reference.push(1.0);
            nodes.count.push(4.0 * f32::max(frac, 0.0));
        }
        let graph = |last: f32| {
            let mut csr = Csr::default();
            csr.clear();
            for (u, edges) in [vec![(1, 1.0, 1.0)], vec![(2, 2.0, 5.0)], vec![], vec![(2, 2.0, last)]].iter().enumerate() {
                let first = csr.edges.len() as u32;
                csr.edges.extend(edges.iter().map(|&(to, w, dist)| Edge::new(to, w, 1.0, dist)));
                csr.links.push(if u == 3 { first } else { csr.edges.len() as u32 });
                csr.close();
            }
            csr
        };
        let mut router = Router::default();
        router.route_far(&graph(7.0), &mut nodes, 0).unwrap();
        assert_eq!(router.paths.node, vec![1, 2, 3]);
        assert_eq!((&router.paths.adj, &router.paths.geo), (&vec![1.0, 11.0, 32.0], &vec![1.0, 6.0, 13.0]));
        assert_eq!(nodes.count, vec![4.0, 0.0, 1.0, 1.0]);
        let error = router.route_far(&graph(1.6e38), &mut nodes, 0).unwrap_err();
        assert_eq!(error.to_string(), OVERFLOW);
    }

    #[test]
    fn empty_and_isolated() {
        let mut router = Router::default();
        router.route(&csr(&[vec![]]), 0).unwrap();
        assert!(router.paths.is_empty());

        // A source whose only edge leads to its fake copy, plus an unreachable edge
        let graph = csr(&[vec![], vec![(2, 0.987)], vec![], vec![(4, 1.0)], vec![]]);
        router.route(&graph, 1).unwrap();
        assert_eq!(router.paths.node, vec![2]);
        assert_eq!((router.paths.adj[0], router.paths.geo[0]), (0.987, 0.987));
        assert_eq!(router.altered.parent[3], NONE);
    }

    // Each path has its own search and length: the adjusted route avoids the short but costly step
    #[test]
    fn separate_searches() {
        let mut graph = csr(&[vec![(1, 2.0), (2, 1.0)], vec![(2, 0.5)], vec![]]);
        graph.edges[1].adj = 9.0;
        let mut router = Router::default();
        router.route(&graph, 0).unwrap();
        assert_eq!(router.paths.node, vec![1, 2]);
        assert_eq!((&router.paths.adj, &router.paths.geo), (&vec![2.0, 2.5], &vec![2.0, 1.0]));
        assert_eq!((router.altered.parent[2], router.intact.parent[2]), (1, 0));
    }
}
