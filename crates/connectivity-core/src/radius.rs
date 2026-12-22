//! Windows with their own outer boundary (`Config::radius_km`, `Config::lat_correction`): geometry
//! against independent areas and great-circle distances, graphs, NoData crossing and tiles.
//! `builder` tests their caches and `tests/api.rs` their errors.
use crate::affine::level_transforms;
use crate::builder::{Context, Scratch};
use crate::core::{conn, prepare, prepare_cross};
use crate::distances::distance_km;
use crate::island::tile_of;
use crate::testkit::{same_bits, Fixture, Rng};
use crate::window::WindowMode;
use crate::{Config, Crossing, CrossingMode};
use ndarray::Array2;
use std::collections::HashMap;

const DEGREE: f64 = 6371.0 * std::f64::consts::PI / 180.0; // km
const MODES: [WindowMode; 2] = [WindowMode::Circular, WindowMode::Square];
const TOP: usize = 8; // coarsest level of `land`

/// Land without gaps, levels 1 to 8 with windows of 3 and 5, on a grid of `res` degrees whose middle
/// row lies at latitude `lat`, or on a projected grid of `res` km. The level before the coarsest
/// reaches 12 cells.
fn land((rows, cols): (usize, usize), lat: Option<f64>, res: f64) -> Fixture {
    let base = match lat {
        Some(lat) => (res, 0.0, 20.0, 0.0, -res, lat + 0.5 * rows as f64 * res),
        None => (1000.0 * res, 0.0, 0.0, 0.0, -1000.0 * res, 0.0),
    };
    let levels = vec![1, 2, 4, TOP];
    Fixture {
        cond: Array2::from_shape_fn((rows, cols), |(i, j)| 0.1 + ((i * 7 + j * 13) % 10) as f32 * 0.09),
        mask: Array2::from_elem((rows, cols), false),
        trav: None,
        trans: None,
        transforms: level_transforms(base, &levels, (0, 0)),
        levels,
        lambdas: vec![2.0, 20.0, 200.0],
        is_geo: lat.is_some(),
        max_cost: 2.0,
        window_size: 3,
        outer_window: 5,
        offsets: (0, 0),
        mode: WindowMode::Circular,
        pa_to_pa: false,
        crossing: None,
    }
}

fn context<'a>(f: &'a Fixture, config: &Config<'a>) -> Context<'a> {
    match &config.crossing {
        None => prepare(&f.inputs(), config).unwrap(),
        Some(cross) => prepare_cross(&f.inputs(), config, cross, true).unwrap(),
    }
}

/// Settings of `f` with a corrected outer window, or a radius in km.
fn physical<'a>(f: &'a Fixture, mode: WindowMode, radius_km: Option<f64>) -> Config<'a> {
    Config { window_mode: mode, radius_km, lat_correction: f.is_geo, ..f.config() }
}

/// Rows or columns of the raster in cell `cell` of a level grid of a tile's `len` rows or columns
/// from `offset`: cells at the tile's edges are cut.
fn span(cell: usize, level: usize, offset: usize, len: usize) -> (usize, usize) {
    let start = (offset / level + cell) * level;
    (start.max(offset), (start + level).min(offset + len))
}

/// Base cells covered by the window's nodes in each cell of the coarsest level.
fn covered(ctx: &Context, s: &Scratch) -> Array2<f64> {
    let (offsets, dim) = (ctx.offsets, ctx.cond[0].dim());
    let mut area = Array2::zeros(ctx.cond.last().unwrap().dim());
    for u in 0..s.nodes.len() {
        let level = ctx.levels[s.nodes.level[u] as usize] as usize;
        let (i, j) = s.nodes.cell[u];
        let (rows, cols) = (span(i as usize, level, offsets.0, dim.0), span(j as usize, level, offsets.1, dim.1));
        let at = [rows.0 / TOP - offsets.0 / TOP, cols.0 / TOP - offsets.1 / TOP];
        area[at] += s.nodes.frac[u] as f64 * ((rows.1 - rows.0) * (cols.1 - cols.0)) as f64;
    }
    area
}

/// Area of a cell, its rows and columns measured from the focal cell's centre, inside an ellipse or
/// rectangle with half-axes `a` along rows and `b` along columns: integrated over thin rows,
/// independently of `window`.
fn inside(mode: WindowMode, (r0, r1): (f64, f64), (c0, c1): (f64, f64), (a, b): (f64, f64)) -> f64 {
    const STRIPS: usize = 4000;
    let step = (r1 - r0) / STRIPS as f64;
    let strip = |k: usize| {
        let y = (r0 + (k as f64 + 0.5) * step) / a;
        let half = match mode {
            WindowMode::Circular => b * (1.0 - y * y).max(0.0).sqrt(),
            WindowMode::Square => b * (y.abs() < 1.0) as u8 as f64,
        };
        (c1.min(half) - c0.max(-half)).max(0.0) * step
    };
    (0..STRIPS).map(strip).sum()
}

// The levels together cover the outer boundary's shape once, without gaps or overlaps between them,
// in every coarse cell: for fractional radii, widened windows, cells that are not square, both shapes
// and hemispheres, focal cells anywhere in their coarse cell and tiles whose edges cut windows and
// coarse cells
#[test]
fn covers_once() {
    let mut worst = 0.0f64;
    // Latitude, columns, and cell width over height
    for (lat, cols, ratio) in [
        (None, 144, 1.0),
        (None, 208, 0.5),
        (None, 144, 1.6),
        (Some(0.0), 144, 1.0),
        (Some(43.0), 192, 1.0),
        (Some(-60.0), 272, 1.0),
        (Some(75.0), 520, 1.0),
        (Some(20.0), 144, 1.5),
    ] {
        let mut whole = land((144, cols), lat, if lat.is_some() { 1.0 / 120.0 } else { 1.0 });
        let t = whole.transforms[&1];
        whole.transforms = level_transforms((t.x_scale * ratio, 0.0, 0.0, 0.0, t.y_scale, t.y_origin), &whole.levels, (0, 0));
        let dy = if lat.is_some() { DEGREE / 120.0 } else { 1.0 };
        let cut = tile_of(&whole, (45, cols / 2 - 21), (57, 61));
        // Just beyond the level before the coarsest (12 cells), and up to almost 6 coarse cells
        for reach in [None, Some(12.2), Some(17.3), Some(24.0), Some(46.9)].map(|r| r.map(|cells: f64| cells * ratio.max(1.0))) {
            for (f, mode) in [&whole, &cut].into_iter().flat_map(|f| MODES.map(|mode| (f, mode))) {
                if lat.is_none() && reach.is_none() {
                    continue;
                }
                let config = physical(f, mode, reach.map(|cells| cells * dy));
                let ctx = context(f, &config);
                let mut s = Scratch::new(&ctx);
                let dim = f.cond.dim();
                for (i, j) in [(0, 0), (3, 5), (7, 7), (4, 2)].map(|(i, j)| (dim.0 / 2 + i, dim.1 / 2 + j)) {
                    s.build(&ctx, i, j);
                    let a = reach.unwrap_or(40.0);
                    let width = ratio * lat.map_or(1.0, |_| f.transforms[&1].xy(i as i32, 0).1.to_radians().cos());
                    let b = a / if reach.is_some() { width } else { width.min(1.0) };
                    for ((ci, cj), &area) in covered(&ctx, &s).indexed_iter() {
                        let from = |(start, end): (usize, usize), x: usize| (start as f64 - x as f64 - 0.5, end as f64 - x as f64 - 0.5);
                        let rows = from(span(ci, TOP, f.offsets.0, dim.0), f.offsets.0 + i);
                        let expected = inside(mode, rows, from(span(cj, TOP, f.offsets.1, dim.1), f.offsets.1 + j), (a, b));
                        worst = worst.max((area - expected).abs());
                        assert!((area - expected).abs() < 0.05, "{mode:?} {lat:?} {ratio} {reach:?} ({ci}, {cj}): {area} vs {expected}");
                    }
                }
            }
        }
    }
    println!("largest difference {worst:.4} of a coarse cell's 64 base cells");
}

// Great-circle distances: at the focal cell's latitude the window reaches the radius in every
// direction, and it covers the area of a spherical cap
#[test]
fn reaches_radius() {
    let (res, radius) = (1.0 / 60.0, 100.0);
    for (lat, tolerance) in [(0.0, 0.002), (43.0, 0.005), (-43.0, 0.005), (60.0, 0.01), (-60.0, 0.01), (75.0, 0.02)] {
        let cols = (120.0 / f64::to_radians(lat).cos() / TOP as f64).ceil() as usize * TOP;
        let f = land((120, cols), Some(lat), res);
        let ctx = context(&f, &physical(&f, WindowMode::Circular, Some(radius)));
        let mut s = Scratch::new(&ctx);
        let (i, j) = (60, cols / 2);
        s.build(&ctx, i, j);
        let base = f.transforms[&1];
        let focal = base.xy(i as i32, j as i32);
        let covered = covered(&ctx, &s);
        let (mut near, mut far) = (0, 0);
        for ((ci, cj), &area) in covered.indexed_iter() {
            // Distances of the coarse cell's base cells, whose corners are within 1.4 km of their centres
            let cells = (0..TOP * TOP).map(|k| {
                let (x, y) = base.xy((ci * TOP + k / TOP) as i32, (cj * TOP + k % TOP) as i32);
                distance_km(focal.0, focal.1, x, y, true) as f64
            });
            let (lo, hi) = cells.fold((f64::MAX, 0.0f64), |(lo, hi), d| (lo.min(d), hi.max(d)));
            if hi + 1.4 < radius * (1.0 - tolerance) {
                assert!((area - 64.0).abs() < 1.0e-3, "{lat}: ({ci}, {cj}) at {hi} km has {area}");
                near += 1;
            } else if lo - 1.4 > radius * (1.0 + tolerance) {
                assert_eq!(area, 0.0, "{lat}: ({ci}, {cj}) at {lo} km");
                far += 1;
            }
        }
        assert!(near > 80 && far > 20, "{lat}: {near} {far}");
        let area: f64 = s.nodes.count.iter().map(|&c| c as f64).sum::<f64>() * (res * DEGREE).powi(2);
        let cap = std::f64::consts::TAU * 6371.0 * 6371.0 * (1.0 - (radius / 6371.0f64).cos());
        assert!((area / cap - 1.0).abs() < 0.001, "{lat}: {area} vs {cap}");
        println!("latitude {lat}: {near} cells inside, {far} outside, area {:+.3}%", 100.0 * (area / cap - 1.0));
    }
}

// On land without gaps every node is reached, neighbours of a level are linked and every rim cell
// links to the next level, from radii just beyond the preceding level's window upwards
#[test]
fn links_levels() {
    for (lat, cols) in [(None, 160), (Some(35.0), 192), (Some(-65.0), 336)] {
        let f = land((160, cols), lat, if lat.is_some() { 1.0 / DEGREE } else { 1.0 });
        for mode in MODES {
            for radius in [Some(12.001), Some(12.5), Some(20.0), Some(33.3), Some(61.7), None] {
                let config = physical(&f, mode, radius);
                let ctx = context(&f, &config);
                let mut s = Scratch::new(&ctx);
                for (i, j) in (0..8).map(|k| (76 + k, cols / 2 + 3 * k)) {
                    s.eval(&ctx, i, j).unwrap();
                    let (n, at) = (&s.nodes, format!("{lat:?} {mode:?} {radius:?} ({i}, {j})"));
                    assert_eq!(s.router.paths.len(), n.len() - 1, "{at}: nodes not reached");
                    let node: HashMap<(u8, (i32, i32)), u32> = (0..n.len()).map(|u| ((n.level[u], n.cell[u]), u as u32)).collect();
                    let top = ctx.levels.len() - 1;
                    for u in 0..n.len() {
                        let (l, (r, c)) = (n.level[u], n.cell[u]);
                        let edges = &s.csr.edges[s.csr.offsets[u] as usize..s.csr.offsets[u + 1] as usize];
                        let around = (-1..2).flat_map(|di| (-1..2).map(move |dj| (di, dj))).filter(|&d| d != (0, 0));
                        let mut expected: Vec<u32> =
                            around.filter_map(|(di, dj)| node.get(&(l, (r + di, c + dj))).copied()).collect();
                        let mut actual: Vec<u32> = edges.iter().map(|e| e.to).filter(|&v| n.level[v as usize] == l).collect();
                        expected.sort_unstable();
                        actual.sort_unstable();
                        assert_eq!(actual, expected, "{at}: neighbours of {l} ({r}, {c})");
                        if (l as usize) < top && n.rim[u] && mode == WindowMode::Circular {
                            assert!(edges.iter().any(|e| n.level[e.to as usize] == l + 1), "{at}: rim cell {l} ({r}, {c})");
                        }
                    }
                }
            }
        }
    }
}

// A radius of `outer_window` coarse cells gives results identical to that window's, with every kind of
// input and crossing mode, whatever `outer_window` itself says and although cell sizes carry
// rounding errors
#[test]
fn radius_is_window() {
    let mut runs = 0;
    for mut f in (0..120).map(Fixture::random).filter(|f| !f.is_geo && f.transforms[&1].x_scale == -f.transforms[&1].y_scale) {
        let t = f.transforms[&1];
        let res = t.x_scale / 1000.0;
        f.transforms = level_transforms((t.x_scale.next_up(), 0.0, t.x_origin, 0.0, t.y_scale, t.y_origin), &f.levels, f.offsets);
        let reach = f.levels.iter().max().unwrap() * f.outer_window.max(f.window_size) as usize;
        for mode in [None, Some(CrossingMode::Strict), Some(CrossingMode::Landmass)] {
            let crossing = mode.map(|mode| Crossing { mode, width: 1.5 * res as f32, cost: 4.0 });
            let window = Config { crossing, ..f.config() };
            let radius = Config { radius_km: Some(reach as f64 * res), outer_window: 2, ..window };
            let (a, b) = (conn(&f.inputs(), &window).unwrap(), conn(&f.inputs(), &radius).unwrap());
            assert!(same_bits(&a, &b), "{mode:?} {window:?}");
            runs += 1;
        }
    }
    assert!(runs > 100, "{runs}");
}

// Latitude correction changes nothing on projected grids or at the equator, and elsewhere only the
// coarsest level's cells
#[test]
fn corrects_outermost() {
    for f in (0..60).map(Fixture::random).filter(|f| !f.is_geo) {
        let corrected = Config { lat_correction: true, ..f.config() };
        assert!(same_bits(&conn(&f.inputs(), &f.config()).unwrap(), &conn(&f.inputs(), &corrected).unwrap()));
    }
    let f = land((40, 40), Some(0.0), 0.0003);
    let corrected = Config { lat_correction: true, ..f.config() };
    assert!(same_bits(&conn(&f.inputs(), &f.config()).unwrap(), &conn(&f.inputs(), &corrected).unwrap()));

    let f = land((112, 240), Some(-55.0), 0.01);
    for mode in MODES {
        let nodes = |config: &Config| {
            let ctx = context(&f, config);
            let mut s = Scratch::new(&ctx);
            s.build(&ctx, 57, 119);
            let (inner, outer): (Vec<_>, Vec<_>) = (0..s.nodes.len())
                .map(|u| (s.nodes.level[u], s.nodes.cell[u], s.nodes.frac[u].to_bits(), s.nodes.rim[u]))
                .partition(|node| node.0 < 3);
            (inner, outer.len())
        };
        let plain = nodes(&Config { window_mode: mode, ..f.config() });
        for radius in [None, Some(20.0), Some(60.0)] {
            let own = nodes(&physical(&f, mode, radius));
            assert!(own.0 == plain.0, "{mode:?} {radius:?}: inner levels differ");
            assert!(radius == Some(20.0) || own.1 > plain.1, "{mode:?} {radius:?}: {} vs {}", own.1, plain.1);
        }
    }
}

/// Patchy land around latitude `lat`: a random fifth of 3 x 3 blocks and some single cells are
/// NoData, with channels three cells wide along rows and columns, broken by a few land bridges.
fn patchy(dim: (usize, usize), lat: f64) -> Fixture {
    let mut f = land(dim, Some(lat), 1.0 / 120.0);
    let mut rng = Rng::new(17);
    let blocks = Array2::from_shape_fn((dim.0 / 3 + 1, dim.1 / 3 + 1), |_| rng.chance(0.2));
    let single = Array2::from_shape_fn(dim, |_| rng.chance(0.05));
    f.cond = Array2::from_shape_fn(dim, |(i, j)| {
        let channel = ((60..63).contains(&(i % 90)) && j % 71 > 1) || ((40..43).contains(&(j % 110)) && i % 53 > 1);
        if channel || blocks[[i / 3, j / 3]] || single[[i, j]] { f32::NAN } else { f.cond[[i, j]] }
    });
    f.mask = f.cond.mapv(f32::is_nan);
    f
}

/// 8-connected groups of the cells where `open` is true, 0 elsewhere.
fn groups(open: &Array2<bool>) -> Array2<u32> {
    let (h, w) = open.dim();
    let mut group = Array2::zeros((h, w));
    let mut next = 0;
    for start in open.indexed_iter().filter(|(_, &o)| o).map(|(ij, _)| ij) {
        if group[start] != 0 {
            continue;
        }
        next += 1;
        group[start] = next;
        let mut stack = vec![start];
        while let Some((i, j)) = stack.pop() {
            for a in i.saturating_sub(1)..(i + 2).min(h) {
                for b in j.saturating_sub(1)..(j + 2).min(w) {
                    if open[[a, b]] && group[[a, b]] == 0 {
                        group[[a, b]] = next;
                        stack.push((a, b));
                    }
                }
            }
        }
    }
    group
}

// Strict crossing in patchy landscapes at several latitudes: widened windows reach only cells joined
// to the focal cell by land and crossable NoData at the base resolution
#[test]
fn strict_reach() {
    let mut reached = [0usize; 2]; // coarsest cells in the focal cell's group, and with other land only
    for (lat, cols) in [(0.0, 240), (-43.0, 240), (62.0, 400)] {
        let f = patchy((160, cols), lat);
        for (width, radius) in [(0.0, Some(37.5)), (0.6, Some(37.5)), (1.2, Some(37.5)), (0.6, None)] {
            let crossing = Some(Crossing { mode: CrossingMode::Strict, width, cost: 4.0 });
            let config = Config { crossing, ..physical(&f, WindowMode::Circular, radius) };
            let ctx = context(&f, &config);
            let open = Array2::from_shape_fn(f.cond.dim(), |(i, j)| ctx.passable(i as i32, j as i32));
            let group = groups(&open);
            let mut s = Scratch::new(&ctx);
            for (i, j) in (0..40).map(|k| (62 + k % 37, cols / 2 - 20 + 3 * k % 41)).filter(|&ij| f.cond[ij].is_finite()) {
                s.eval(&ctx, i, j).unwrap();
                let mut seen = vec![false; s.nodes.len()];
                s.router.paths.node.iter().for_each(|&v| seen[v as usize] = true);
                for u in (0..s.nodes.len()).filter(|&u| s.nodes.level[u] == 3) {
                    // Cells of a single piece: all their open base cells belong to one group
                    let (ci, cj) = s.nodes.cell[u];
                    let cells = (0..TOP * TOP).map(|k| (ci as usize * TOP + k / TOP, cj as usize * TOP + k % TOP));
                    let own = cells.filter(|&(a, b)| open[[a, b]]).any(|ab| group[ab] == group[[i, j]]);
                    if s.pieces[u] == 1 {
                        assert!(own || !seen[u], "{lat} {width} {radius:?}: ({ci}, {cj}) reached from ({i}, {j})");
                    }
                    reached[!own as usize] += seen[u] as usize;
                }
            }
        }
    }
    assert!(reached[0] > 1000 && reached[1] == 0, "{reached:?}");
}

// Land east of a channel, beyond the usual window and within the corrected one, counts when the
// channel is within the crossing width, and otherwise leaves every score as it is
#[test]
fn widened_crossing() {
    // At 60 N cells are 0.93 km by 0.46 km: the windows of 40 cells reach 40 and 80 columns
    let mut f = land((96, 240), Some(60.0), 1.0 / 120.0);
    f.mask = Array2::from_shape_fn(f.cond.dim(), |(i, j)| !(40..56).contains(&i) || !(96..104).contains(&j));
    let scene = |far: bool| {
        let mut f = f.clone();
        f.cond.indexed_iter_mut().filter(|((_, j), _)| *j >= 160 && (*j < 163 || !far)).for_each(|(_, v)| *v = f32::NAN);
        f
    };
    let (with, alone) = (scene(true), scene(false));
    for (mode, width, lat_correction, expected) in [
        (CrossingMode::Strict, 1.0, true, false),
        (CrossingMode::Strict, 1.5, true, true),
        (CrossingMode::Strict, 1.5, false, false),
        (CrossingMode::Landmass, 1.0, true, false),
        (CrossingMode::Landmass, 1.5, true, true),
    ] {
        let run = |f: &Fixture| {
            let crossing = Some(Crossing { mode, width, cost: 4.0 });
            conn(&f.inputs(), &Config { crossing, lat_correction, ..f.config() }).unwrap()
        };
        let (a, b) = (run(&with), run(&alone));
        let changed = a.iter().zip(&b).filter(|(x, y)| x.is_finite() && x.to_bits() != y.to_bits()).count();
        assert_eq!(changed, if expected { 128 } else { 0 }, "{mode:?} {width} {lat_correction}");
    }
}

// A tile's results are identical to the whole raster's at focal cells whose window lies inside it, in
// patchy landscapes with strict crossing: its latitudes come from its own transform, whose origin is
// rounded differently
#[test]
fn corrected_tiles() {
    for (lat, cols) in [(-43.0, 330), (58.0, 420)] {
        let mut whole = patchy((230, cols), lat);
        whole.crossing = Some(Crossing { mode: CrossingMode::Strict, width: 0.6, cost: 4.0 });
        let (at, dim) = ((37, 45), (170, cols - 75));
        for (radius, mode) in [(None, WindowMode::Circular), (Some(31.4), WindowMode::Circular), (Some(31.4), WindowMode::Square)] {
            // Reach of 40 cells or 31.4 km along rows, and that over cos(latitude) along columns, with
            // two coarse cells and two cells of crossable NoData and contact around it
            let rows = radius.map_or(40.0, |r| r / (DEGREE / 120.0));
            let margin = |reach: f64| reach.ceil() as usize + 18;
            let (mi, mj) = (margin(rows), margin(rows / f64::to_radians(lat.abs() + 1.0).cos()));
            let mut f = whole.clone();
            f.mask.indexed_iter_mut().for_each(|((i, j), m)| {
                let core = (at.0 + mi..at.0 + dim.0 - mi).contains(&i) && (at.1 + mj..at.1 + dim.1 - mj).contains(&j);
                *m |= !core;
            });
            let tile = tile_of(&f, at, dim);
            let run = |f: &Fixture| conn(&f.inputs(), &physical(f, mode, radius)).unwrap();
            let (a, b) = (run(&f), run(&tile));
            let mut cells = 0;
            for ((i, j), v) in b.indexed_iter().filter(|(_, v)| v.is_finite()) {
                assert_eq!(v.to_bits(), a[[i + at.0, j + at.1]].to_bits(), "{lat} {radius:?} {mode:?} at ({i}, {j})");
                cells += 1;
            }
            println!("{lat} {radius:?} {mode:?}: {cells} cells");
            assert!(cells > 500, "{lat} {radius:?} {mode:?}: {cells}");
        }
    }
}

// Mirrored rasters at opposite latitudes give mirrored results
#[test]
fn mirrors_latitude() {
    let north = patchy((96, 200), 50.0);
    let mut south = patchy((96, 200), -50.0);
    south.cond = north.cond.slice(ndarray::s![..;-1, ..]).to_owned();
    south.mask = north.mask.slice(ndarray::s![..;-1, ..]).to_owned();
    for radius in [None, Some(28.8)] {
        let run = |f: &Fixture| conn(&f.inputs(), &physical(f, WindowMode::Circular, radius)).unwrap();
        let (a, b) = (run(&north), run(&south));
        for ((i, j), &x) in a.indexed_iter().filter(|(_, v)| v.is_finite()) {
            let y = b[[95 - i, j]];
            assert!((x - y).abs() <= 2.0e-4 * x, "{radius:?} ({i}, {j}): {x} vs {y}");
        }
    }
}
