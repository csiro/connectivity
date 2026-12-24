//! Routes beyond the search window, under strict NoData crossing.
//!
//! The window decides which land counts. If routes had to stay inside it as well, all the land behind a
//! narrow crossing would drop out of a score at once where the crossing leaves the window: scores
//! would step along a ring around every such crossing. So where a window misses land that touching
//! traversable cells link to its focal cell, a second search looks for it:
//! - **Halo.** Cells of the coarsest level, up to `ROUTING_REACH` times the window's reach, carry
//!   routes. They add nothing to a score themselves.
//! - **Return links.** Routes may also step back from a level to the next finer one, at the same
//!   distance as the link up. In the first search they only lead up, so a route that reached a coarse
//!   cell could not end in a finer one behind it.
//! - **Grading.** The land found counts by the widest passage of any route to it, in the numerator and the
//!   denominator alike. The passage of a route is the least of its halo cells', which falls from 1 at
//!   the window's edge to 0 at the halo's (`Shape::footprint`), so land fades out instead of dropping
//!   out where its routes leave the halo.
//!
//! What the first search reached keeps its path lengths and its full weight, so windows without
//! missed land have the scores of that search alone.
use crate::core::outer_edge;
use crate::gate::{Groups, MIXED};
use crate::template::{Outer, Templates};
use crate::{Config, Inputs};
use anyhow::Result;

/// How far routes may reach, as a multiple of the search window's reach, under
/// [`CrossingMode::Strict`](crate::CrossingMode::Strict). Land counts only inside the window, but the
/// context around a tile must hold the routes to it (see the crate docs, NoData and Tiles and offsets).
pub const ROUTING_REACH: f64 = 1.5;

/// What the second search needs of a call
pub struct Halo {
    pub outer: Outer,         // the halo's edge, with that of the land that counts
    pub templates: Templates, // windows with their halo
    groups: Groups,
}

impl Halo {
    /// `budget`: bytes for the cached geometry
    pub fn new(inputs: &Inputs, config: &Config, levels: &[i32], groups: Groups, budget: usize) -> Result<Self> {
        let top = levels[levels.len() - 1] as f64;
        let mut outer = outer_edge(inputs, config)?.unwrap_or_else(|| Outer {
            rows: top * config.outer_window.max(config.window_size) as f64,
            stretch: vec![1.0],
            land: None,
        });
        outer.land = Some(outer.rows);
        outer.rows *= ROUTING_REACH;
        let window = config.window_size;
        let effective = vec![window; levels.len()];
        let (mode, mask, offsets) = (config.window_mode, inputs.mask, config.offsets);
        let templates = Templates::new(levels, &effective, window, Some(&outer), mode, mask, offsets, budget, None);
        Ok(Self { outer, templates, groups })
    }

    /// Group of the focal cell (i, j)
    #[inline]
    pub fn own(&self, (i, j): (usize, usize)) -> u32 {
        self.groups.group(0, [i, j])
    }

    /// Whether cell `at` of level index l may hold land of group `own`.
    #[inline]
    pub fn linked(&self, own: u32, l: usize, at: (i32, i32)) -> bool {
        let group = self.groups.group(l, [at.0 as usize, at.1 as usize]);
        group == own || group == MIXED
    }
}

#[cfg(test)]
mod tests {
    use crate::core::{prepare, prepare_cross};
    use crate::testkit::{same_bits, Fixture};
    use crate::{connectivity, level_transforms, Crossing, CrossingMode, WindowMode};
    use ndarray::{s, Array2, Array3};

    const ROW: usize = 72; // focal cells

    /// Two shores of 100 m cells, in condition 1 in the north and 0.5 in the south, 10 cells of water apart
    /// and joined by a causeway that ends at column `end`. The window reaches 72 cells and routes 108.
    fn strait(end: usize, mode: WindowMode, beri: bool) -> Fixture {
        let cond = Array2::from_shape_fn((130, 240), |(i, j)| match i {
            0..60 => 1.0,
            60..70 if j > end || j + 3 <= end => f32::NAN,
            _ => 0.5,
        });
        let levels = vec![1, 2, 4, 8];
        Fixture {
            mask: Array2::from_shape_fn(cond.dim(), |(i, _)| i != ROW),
            trav: None,
            trans: beri.then(|| [0.3, 0.31].map(|v| Array3::from_elem((130, 240, 1), v)).to_vec()),
            transforms: level_transforms((100.0, 0.0, 0.0, 0.0, -100.0, 0.0), &levels, (0, 0)),
            cond,
            levels,
            lambdas: vec![2.0, 20.0, 200.0],
            is_geo: false,
            max_cost: 2.0,
            window_size: 5,
            outer_window: 9,
            offsets: (0, 0),
            mode,
            pa_to_pa: false,
            crossing: Some(Crossing { mode: CrossingMode::Strict, width: 0.5, cost: 4.0 }),
        }
    }

    /// What the northern shore adds to the scores of the focal cells, by column.
    fn gain(f: &Fixture) -> Vec<f32> {
        let mut cond = f.cond.clone();
        cond.slice_mut(s![..70, ..]).fill(f32::NAN);
        let alone = connectivity(&crate::Inputs { condition: &cond, ..f.inputs() }, &f.config()).unwrap();
        let linked = connectivity(&f.inputs(), &f.config()).unwrap();
        (&linked - &alone).row(ROW).to_vec()
    }

    // Land across a strait fades out as its only crossing recedes. It used to drop out at once where the
    // crossing left the window
    #[test]
    fn fades_out() {
        for (mode, beri) in [(WindowMode::Circular, false), (WindowMode::Circular, true), (WindowMode::Square, true)] {
            let gain = gain(&strait(20, mode, beri));
            let near = gain[20 + 60]; // the crossing is inside the window
            assert!(near > 0.05 && gain[20 + 85] > 0.2 * near, "{near}, then {}", gain[20 + 85]);
            // Out of reach by a coarsest cell. Other land leaves differences of 1e-6 in square windows
            assert!(gain[20 + 108 + 8..].iter().all(|&g| g.abs() < 1.0e-5));
            let step = gain[20 + 60..].windows(2).map(|g| (g[1] - g[0]).abs()).fold(0.0, f32::max);
            assert!(step < 0.1 * near, "step {step} of {near}");
        }
    }

    // Numerator and denominator count land by the same passage, so intact land scores 1 throughout
    #[test]
    fn intact_scores_one() {
        for beri in [false, true] {
            let mut f = strait(20, WindowMode::Circular, beri);
            f.cond.mapv_inplace(|v| if v.is_nan() { v } else { 1.0 });
            if let Some(grids) = &mut f.trans {
                grids[1] = grids[0].clone();
            }
            let out = connectivity(&f.inputs(), &f.config()).unwrap();
            assert!(out.row(ROW).iter().all(|&v| v == 1.0));
        }
    }

    // A tile with the reach of routes and two coarsest cells around it has the raster's scores
    #[test]
    fn tiles_match() {
        let mut f = strait(120, WindowMode::Circular, true);
        f.mask = Array2::from_shape_fn(f.cond.dim(), |(i, j)| i != ROW || !(207..215).contains(&j));
        assert!(gain(&f)[207..215].iter().all(|&g| g > 0.0)); // the crossing is beyond the window
        let whole = connectivity(&f.inputs(), &f.config()).unwrap();
        let first = 207 - 108 - 16;
        let transforms = level_transforms((100.0, 0.0, 0.0, 0.0, -100.0, 0.0), &f.levels, (0, first));
        let tile = Fixture {
            cond: f.cond.slice(s![.., first..]).to_owned(),
            mask: f.mask.slice(s![.., first..]).to_owned(),
            trans: f.trans.as_ref().map(|t| t.iter().map(|t| t.slice(s![.., first.., ..]).to_owned()).collect()),
            transforms,
            offsets: (0, first),
            ..f
        };
        let out = connectivity(&tile.inputs(), &tile.config()).unwrap();
        assert!(same_bits(&out, &whole.slice(s![.., first..]).to_owned()));
    }

    // The other ways to treat NoData search the window alone
    #[test]
    fn strict_alone() {
        let f = strait(20, WindowMode::Circular, false);
        let halo = |mode| {
            let cross = Crossing { mode, width: 0.5, cost: 4.0 };
            prepare_cross(&f.inputs(), &f.config(), &cross, true).unwrap().halo.is_some()
        };
        assert!(halo(CrossingMode::Strict) && !halo(CrossingMode::Landmass));
        assert!(prepare(&f.inputs(), &f.config()).unwrap().halo.is_none());
    }
}
