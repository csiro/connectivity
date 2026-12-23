//! Numerical guarantees through the public API: counterexamples of the December 2026 numerical
//! reviews, and invariants that hold exactly whatever the resolution, lambda, tile or thread count.
use connectivity_core::ndarray::{s, Array2, Array3};
use connectivity_core::{connectivity, level_transforms, Config, Crossing, CrossingMode, Inputs, WindowMode};

const MODES: [CrossingMode; 2] = [CrossingMode::Strict, CrossingMode::Landmass];

/// A projected grid of `res` metres.
fn metres(res: f64) -> (f64, f64, f64, f64, f64, f64) {
    (res, 0.0, 0.0, 0.0, -res, 0.0)
}

/// Scores of the finite cells of `cond`, or of `focal` alone, without traversal or climates.
fn run(cond: &Array2<f32>, focal: Option<(usize, usize)>, base: (f64, f64, f64, f64, f64, f64), config: &Config) -> Array2<f32> {
    let mask = Array2::from_shape_fn(cond.dim(), |ij| !cond[ij].is_finite() || focal.is_some_and(|f| f != ij));
    let transforms = level_transforms(base, config.levels, config.offsets);
    let inputs = Inputs { condition: cond, mask: &mask, traversal: None, transgrids: None, transforms: &transforms };
    connectivity(&inputs, config).unwrap()
}

/// Largest departure from `value` among the scored cells, of which there must be some.
fn departure(out: &Array2<f32>, value: f32) -> f32 {
    assert!(out.iter().any(|v| v.is_finite()));
    out.iter().filter(|v| v.is_finite()).fold(0.0, |m, v| m.max((v - value).abs()))
}

fn identical(a: &Array2<f32>, b: &Array2<f32>) -> bool {
    a.dim() == b.dim() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

/// Land with a lake, a river and islands, cut by nothing at the tile edge.
fn coast(rows: usize, cols: usize) -> Array2<f32> {
    Array2::from_shape_fn((rows, cols), |(i, j)| match (i, j) {
        _ if j == cols / 3 || (i * i + j * 3) % 41 == 0 => f32::NAN,
        _ if (rows / 2..rows / 2 + 4).contains(&i) && j > cols / 2 => f32::NAN,
        _ => ((i * 7 + j * 13) % 11) as f32 / 10.0,
    })
}

// Intact land scores exactly 1 at any resolution, lambda and max_cost, in every NoData handling. With
// path costs rounded to 10 m, 25 m cells scored 1.051 at a lambda of 0.1 km and 1 m cells 0.63, and
// (1 - max_cost) + max_cost lost its unit at a max_cost of 1e8 (1.649 at 1 km)
#[test]
fn intact_land() {
    let levels = [1, 2, 4];
    let land = Array2::from_elem((30, 26), 1.0f32);
    let lakes = coast(30, 26).mapv(|v| if v.is_nan() { v } else { 1.0 });
    for (res, lambdas) in [
        (1.0, vec![0.1f32]),
        (2.0, vec![0.05]),
        (25.0, vec![0.1, 0.5]),
        (90.0, vec![0.2, 2.0, 20.0]),
        (1000.0, vec![0.05, 2.0, 200.0]),
        (10_000.0, vec![0.05, 2.0]),
    ] {
        for max_cost in [1.0f32, 2.0, 1.0e8] {
            for crossing in [None].into_iter().chain(MODES.map(|mode| Some(Crossing { mode, width: 2.5e-3 * res as f32, cost: 4.0 }))) {
                let config = Config { levels: &levels, lambdas: &lambdas, max_cost, outer_window: 5, crossing, ..Config::default() };
                for cond in [&land, &lakes] {
                    let off = departure(&run(cond, None, metres(res), &config), 1.0);
                    assert_eq!(off, 0.0, "{res} m, lambdas {lambdas:?}, max_cost {max_cost}, {crossing:?}");
                }
            }
        }
    }
}

// Kernel weights too small for f32 still give the ratio of the two sums: one intact cell across 1 km of
// crossable NoData at a cost of 5 is 6 km away in both paths, 120 lambdas of 50 m, and scored 0
#[test]
fn distant_destination() {
    let cond = Array2::from_shape_vec((1, 3), vec![1.0, f32::NAN, 1.0]).unwrap();
    for mode in MODES {
        let config = Config {
            levels: &[1], lambdas: &[0.05], outer_window: 3, crossing: Some(Crossing { mode, width: 1.0, cost: 5.0 }), ..Config::default()
        };
        assert_eq!(departure(&run(&cond, None, metres(1000.0), &config), 1.0), 0.0, "{mode:?}");
        // At a condition of 0.99 the adjusted path is 10 m longer: 0.99 exp(-0.01 / 0.05)
        let worn = cond.mapv(|v| 0.99 * v);
        let out = run(&worn, None, metres(1000.0), &config);
        assert!(departure(&out, 0.99 * (-0.2f32).exp()) < 5.0e-6, "{mode:?}: {out}");
    }
}

// Coarse cells of more than 2^24 base cells: an f32 count stops there, so their means and areas came out
// up to a quarter too high. At max_cost 1 every path equals its intact one, so uniform land scores its
// condition, also in a cell holding two pieces of land
#[test]
fn large_cells() {
    let levels: Vec<usize> = (0..=13).map(|k| 1 << k).collect();
    let mut cond = Array2::from_elem((4096, 5120), 0.7f32);
    let config = |crossing| Config {
        levels: &levels, lambdas: &[200.0], max_cost: 1.0, window_size: 1, outer_window: 1, crossing, ..Config::default()
    };
    let score = |cond: &Array2<f32>, crossing| departure(&run(cond, Some((0, 0)), metres(10.0), &config(crossing)), 0.7);
    assert!(score(&cond, None) < 1.0e-6);
    cond.slice_mut(s![4000.., ..]).fill(0.1);
    cond.slice_mut(s![3990..4000, ..]).fill(f32::NAN);
    for mode in MODES {
        assert!(score(&cond, Some(Crossing { mode, width: 0.0, cost: 4.0 })) < 1.0e-6, "{mode:?}");
    }
}

// Means over a large block keep their digits: f32 sums of 4 million values of 0.1 drifted by 1%
#[test]
fn block_means() {
    let levels: Vec<usize> = (0..=11).map(|k| 1 << k).collect();
    let cond = Array2::from_elem((2048, 2048), 0.1f32);
    let config = Config { levels: &levels, lambdas: &[2.0e3], max_cost: 1.0, window_size: 1, outer_window: 1, crossing: None, ..Config::default() };
    let off = departure(&run(&cond, Some((0, 0)), metres(100.0), &config), 0.1);
    assert!(off < 1.0e-8, "{off}");
}

/// Far-bank effect on a focal cell beside a straight gap of `cells` NoData cells, along either axis.
fn crossed(cells: usize, res: f64, width: f32, across_rows: bool, mode: CrossingMode) -> bool {
    let scene = |far: bool| {
        let land = Array2::from_shape_fn((24, 12 + cells), |(_, j)| match j {
            _ if (6..6 + cells).contains(&j) => f32::NAN,
            _ if j >= 6 + cells => if far { 0.9 } else { f32::NAN },
            _ => 0.5,
        });
        if across_rows { land.reversed_axes().as_standard_layout().into_owned() } else { land }
    };
    let focal = if across_rows { (5, 12) } else { (12, 5) };
    let config = Config {
        levels: &[1, 2], lambdas: &[2.0], outer_window: 5, crossing: Some(Crossing { mode, width, cost: 4.0 }), ..Config::default()
    };
    let score = |far| run(&scene(far), Some(focal), metres(res), &config)[focal];
    score(true) != score(false)
}

// A gap is crossed up to the width, compared within one part in a million of it whatever the cell size:
// the margin used to be a share of the cell area, so four 250 m cells were crossed at 0.99995 km too
#[test]
fn width_margin() {
    for (cells, res) in [(1usize, 1000.0), (4, 250.0), (3, 100.0), (7, 30.0)] {
        let gap = cells as f64 * res / 1000.0;
        for across_rows in [true, false] {
            for mode in MODES {
                for (factor, expected) in [(0.9999, false), (0.99995, false), (0.999998, false), (0.9999995, true), (1.0, true), (1.000002, true)] {
                    let got = crossed(cells, res, (gap * factor) as f32, across_rows, mode);
                    assert_eq!(got, expected, "{cells} x {res} m at {factor} of the gap, rows {across_rows}, {mode:?}");
                }
            }
        }
    }
}

// A gap of exactly the width is crossed however many cells it spans, and one a cell wider is not: in f32,
// 330 cells of 30 m came out wider than 9.9 km
#[test]
fn wide_gaps() {
    let config = Config {
        levels: &[1, 2, 4, 8, 16, 32, 64, 128], lambdas: &[50.0], outer_window: 9,
        crossing: Some(Crossing { mode: CrossingMode::Strict, width: 9.9, cost: 1.0 }), ..Config::default()
    };
    for (cells, expected) in [(330, true), (331, false)] {
        let score = |far: f32| {
            let land = Array2::from_shape_fn((1400, 200 + cells), |(_, j)| match j {
                _ if j < 100 => 0.5,
                _ if j < 100 + cells => f32::NAN,
                _ => far,
            });
            run(&land, Some((700, 99)), metres(30.0), &config)[(700, 99)]
        };
        assert_eq!(score(0.9) != score(f32::NAN), expected, "{cells} cells");
    }
}

// The same gap is judged alike in every tile: a strait one row of 0.009 degrees (1.0008 km) high, at a
// width of 1 km, was crossed in tiles nearer the equator only
#[test]
fn width_tiles() {
    let (rows, cols, strait) = (120, 40, 100);
    let cond = Array2::from_shape_fn((rows, cols), |(i, j)| match i {
        _ if i == strait => f32::NAN,
        _ => 0.3 + 0.05 * ((i * 3 + j) % 11) as f32,
    });
    let base = (0.009, 0.0, 145.0, 0.0, -0.009, 52.4); // the old rule changed near 52.1 degrees
    for mode in MODES {
        let config = Config {
            levels: &[1, 2, 4], lambdas: &[2.0, 20.0], is_geo: true, outer_window: 5,
            crossing: Some(Crossing { mode, width: 1.0, cost: 4.0 }), ..Config::default()
        };
        let whole = run(&cond, None, base, &config);
        // A tile of the lower rows, with the full context of the focal rows compared
        let top = 60;
        let tile = cond.slice(s![top.., ..]).to_owned();
        let part = run(&tile, None, base, &Config { offsets: (top, 0), ..config });
        for i in 90..rows {
            for j in 0..cols {
                assert_eq!(part[[i - top, j]].to_bits(), whole[[i, j]].to_bits(), "{mode:?} ({i}, {j})");
            }
        }
    }
}

// Scores depend on ratios of lengths alone: with cells, lambdas, crossing width and radius all four
// times larger every score is identical
#[test]
fn scaled_lengths() {
    let cond = coast(40, 36);
    for (mode, window_mode) in MODES.into_iter().zip([WindowMode::Circular, WindowMode::Square]) {
        for radius in [None, Some(37.3)] {
            let scores = |k: f64| {
                let config = Config {
                    levels: &[1, 2, 4], lambdas: &[0.7 * k as f32, 13.0 * k as f32], window_mode, outer_window: 5,
                    radius_km: radius.map(|r| r * k), crossing: Some(Crossing { mode, width: 2.0 * k as f32, cost: 4.0 }),
                    ..Config::default()
                };
                run(&cond, None, metres(1000.0 * k), &config)
            };
            assert!(identical(&scores(1.0), &scores(4.0)) && identical(&scores(1.0), &scores(0.25)), "{mode:?} {radius:?}");
        }
    }
}

// Averaging many lambdas adds no drift of its own
#[test]
fn repeated_lambda() {
    let cond = coast(20, 20);
    let config = Config { levels: &[1, 2], outer_window: 5, ..Config::default() };
    let once = run(&cond, None, metres(1000.0), &Config { lambdas: &[7.0], ..config });
    let often = run(&cond, None, metres(1000.0), &Config { lambdas: &[7.0; 1000], ..config });
    assert!(identical(&once, &often));
}

// BERI: a current climate that is missing near the focal cell leaves a ratio to a vanishing sum. It is
// reported when it has no f32 value; without any current climate the score is 0
#[test]
fn beri_ratios() {
    let cond = Array2::from_elem((1, 60), 1.0f32);
    let mask = Array2::from_shape_fn((1, 60), |(_, j)| j != 0);
    let transforms = level_transforms(metres(1000.0), &[1], (0, 0));
    let run = |known: std::ops::Range<usize>, lambda: f32| {
        let now = Array3::from_shape_fn((1, 60, 1), |(_, j, _)| if j == 0 || known.contains(&j) { 0.5 } else { f32::NAN });
        let grids = [now, Array3::from_elem((1, 60, 1), 0.5)];
        let inputs = Inputs { condition: &cond, mask: &mask, traversal: None, transgrids: Some(&grids), transforms: &transforms };
        let config = Config { levels: &[1], lambdas: &[lambda], window_size: 61, outer_window: 61, crossing: None, ..Config::default() };
        connectivity(&inputs, &config).map(|out| out[[0, 0]])
    };
    assert_eq!(run(1..60, 2.0).unwrap(), 1.0);
    assert_eq!(run(0..0, 2.0).unwrap(), 0.0);
    assert!(run(50..60, 2.0).unwrap() > 1.0);
    let error = run(50..60, 0.1).unwrap_err().to_string();
    assert!(error.starts_with("BERI score too large to represent"), "{error}");
}

// Values that would make paths free, negative or undefined are rejected wherever they lie; NaN means
// missing and stays accepted
#[test]
fn invalid_values() {
    let cond = coast(12, 14);
    let trav = Array2::from_elem((12, 14), 0.5f32);
    let mask = Array2::from_elem((12, 14), true);
    let transforms = level_transforms(metres(1000.0), &[1, 2], (0, 0));
    let config = Config { levels: &[1, 2], ..Config::default() };
    let run = |cond: &Array2<f32>, trav: &Array2<f32>, config: &Config| {
        let inputs = Inputs { condition: cond, mask: &mask, traversal: Some(trav), transgrids: None, transforms: &transforms };
        connectivity(&inputs, config).map_err(|e| e.to_string())
    };
    let set = |a: &Array2<f32>, v: f32| {
        let mut a = a.clone();
        a[[7, 3]] = v;
        a
    };
    for (value, shown) in [(1.000_001f32, "1.000001"), (-1.0e-6, "-0.000001"), (50.0, "50"), (f32::INFINITY, "inf")] {
        for (name, result) in [("Condition", run(&set(&cond, value), &trav, &config)), ("Traversal", run(&cond, &set(&trav, value), &config))] {
            let message = format!(
                "{name} values must be in [0, 1], with NaN for missing cells, but row 7, column 3 of the tile holds {shown}"
            );
            assert_eq!(result.unwrap_err(), message);
        }
    }
    for value in [f32::NAN, 0.0, -0.0, 1.0] {
        assert!(run(&set(&cond, value), &set(&trav, value), &config).is_ok(), "{value}");
    }
    for (max_cost, shown) in [(0.5f32, "0.5"), (-2.0, "-2"), (f32::NAN, "NaN"), (f32::INFINITY, "inf")] {
        let error = run(&cond, &trav, &Config { max_cost, ..config }).unwrap_err();
        assert_eq!(error, format!("max_cost must be a finite number >= 1, got {shown}"));
    }
    for (lambda, shown) in [(0.0f32, "0"), (-3.0, "-3"), (f32::NAN, "NaN"), (f32::INFINITY, "inf")] {
        let error = run(&cond, &trav, &Config { lambdas: &[2.0, lambda], ..config }).unwrap_err();
        assert_eq!(error, format!("Lambdas must be finite numbers of kilometres > 0, got {shown}"));
    }
}
