//! Search radius and latitude correction through the public API: which settings and focal cells are
//! accepted, on whole rasters and tiles alike, and protected destinations outside the focal cells.
use connectivity_core::ndarray::{s, Array2};
use connectivity_core::{connectivity, level_transforms, Config, Crossing, CrossingMode, Inputs};

type Base = (f64, f64, f64, f64, f64, f64);

fn land(rows: usize, cols: usize) -> Array2<f32> {
    Array2::from_shape_fn((rows, cols), |(i, j)| match (i * 5 + j * 3) % 23 {
        0 => f32::NAN,
        k => (k % 11) as f32 / 10.0,
    })
}

fn run(cond: &Array2<f32>, mask: &Array2<bool>, base: Base, config: &Config) -> Result<Array2<f32>, String> {
    let transforms = level_transforms(base, config.levels, config.offsets);
    let inputs = Inputs { condition: cond, mask, traversal: None, transgrids: None, transforms: &transforms };
    connectivity(&inputs, config).map_err(|e| e.to_string())
}

fn corrected(radius_km: f64) -> Config<'static> {
    Config { levels: &[1, 2], is_geo: true, lat_correction: true, radius_km: Some(radius_km), window_size: 5, ..Config::default() }
}

// A focal row centred at 85 degrees is accepted wherever its tile starts: the centre computed from a
// tile's transform can fall on the other side of 85 from the full raster's. The next row is not
#[test]
fn limit_rows() {
    let mut apart = 0;
    for cell in [0.1, 0.01, 0.07, 1.0 / 120.0, 0.009] {
        for above in 1..45 {
            let base = (cell, 0.0, 20.0, 0.0, -cell, 85.0 + cell * (above as f64 + 0.5));
            let row = above; // centred at 85
            let cond = land(row + 3, 4);
            for (first, focal) in [(0, row), (row - row / 2, row), (row, row), (0, row - 1)] {
                let tile = cond.slice(s![first.., ..]).to_owned();
                let mask = Array2::from_shape_fn(tile.dim(), |(i, _)| first + i != focal);
                let config = Config { offsets: (first, 0), ..corrected(9.0 * 111.2 * cell) };
                let result = run(&tile, &mask, base, &config);
                if focal == row {
                    assert!(result.is_ok(), "{cell} degrees, tile row {first} of {row}: {result:?}");
                    let latitude = level_transforms(base, &[1], (first, 0))[&1].xy((row - first) as i32, 0).1;
                    apart += (latitude > 85.0) as usize;
                } else {
                    assert!(result.unwrap_err().starts_with("lat_correction supports focal cells up to 85 degrees"));
                }
            }
        }
    }
    assert!(apart > 0, "no centre was rounded past 85 degrees");
}

// A radius must pass the finer level's window in the focal cells' own kilometres. Cells of 0.018 by
// 0.009 degrees are 2 km wide at the equator but 1 km at 60 degrees, where a radius of 8 km passes the
// 5 cells of level 1
#[test]
fn rect_cells() {
    let cond = land(24, 24);
    let mask = cond.mapv(f32::is_nan);
    let base = |top: f64| (0.018, 0.0, 10.0, 0.0, -0.009, top);
    let out = run(&cond, &mask, base(60.1), &corrected(8.0)).unwrap();
    assert!(out.iter().zip(&mask).all(|(v, &m)| if m { v.is_nan() } else { *v > 0.0 }));
    let error = run(&cond, &mask, base(0.1), &corrected(8.0)).unwrap_err();
    assert_eq!(
        error,
        "radius_km = 8 leaves level 2 without cells, since the window of level 1 already reaches 10.008 km: \
         use a larger radius or levels up to 1"
    );
    // Level 1 alone needs a radius beyond half a cell, along rows here
    let single = Config { levels: &[1], ..corrected(0.5) };
    let error = run(&cond, &mask, base(70.0), &single).unwrap_err();
    assert_eq!(error, "radius_km = 0.5 does not reach beyond the focal cell: use a radius above 0.50038 km");
    // Only focal rows decide: from 0 to 60 degrees, the rows near the equator are context
    let tall = land(60, 6);
    let far = Array2::from_shape_fn((60, 6), |(i, j)| i > 1 || tall[[i, j]].is_nan());
    let coarse = (2.0, 0.0, 10.0, 0.0, -1.0, 61.0);
    let config = Config { crossing: None, ..corrected(6.0 * 111.2) };
    assert!(run(&tall, &far, coarse, &config).is_ok());
    let near = Array2::from_shape_fn((60, 6), |(i, j)| i < 50 || tall[[i, j]].is_nan());
    assert!(run(&tall, &near, coarse, &config).unwrap_err().starts_with("radius_km = 667.2 leaves level 2"));
}

// Protected cells around the focal ones are destinations through `pa_mask`, with the values of a run
// over every protected cell
#[test]
fn pa_context() {
    let cond = land(30, 28);
    let pa = Array2::from_shape_fn(cond.dim(), |ij| cond[ij].is_nan() || (ij.0 / 3 + ij.1 / 4) % 3 != 0);
    let core = Array2::from_shape_fn(cond.dim(), |ij| pa[ij] || !(10..20).contains(&ij.0) || ij.1 < 9);
    let crossings = [None, Some(CrossingMode::Strict), Some(CrossingMode::Landmass)]
        .map(|mode| mode.map(|mode| Crossing { mode, width: 1.0, cost: 4.0 }));
    for crossing in crossings {
        for (base, geo) in [((1000.0, 0.0, 0.0, 0.0, -1000.0, 0.0), false), ((0.01, 0.0, 10.0, 0.0, -0.01, 60.0), true)] {
            let config = Config { is_geo: geo, lat_correction: geo, pa_to_pa: true, crossing, radius_km: Some(14.0), ..corrected(14.0) };
            let all = run(&cond, &pa, base, &config).unwrap();
            let some = run(&cond, &core, base, &Config { pa_mask: Some(&pa), ..config }).unwrap();
            let alone = run(&cond, &core, base, &config).unwrap();
            for ((ij, v), &masked) in some.indexed_iter().zip(&core) {
                assert!(if masked { v.is_nan() } else { v.to_bits() == all[ij].to_bits() }, "{crossing:?} {ij:?}");
            }
            assert!(some.iter().zip(&alone).any(|(a, b)| a > b)); // the context's protected cells count
        }
    }

    // Protected context beyond 85 degrees is no focal cell
    let base = (0.01, 0.0, 10.0, 0.0, -0.01, 85.1);
    let config = Config { pa_to_pa: true, ..corrected(14.0) };
    assert!(run(&cond, &pa, base, &config).unwrap_err().contains("but row 0 is at 85.0950"));
    assert!(run(&cond, &core, base, &Config { pa_mask: Some(&pa), ..config }).is_ok());
    let wrong = Array2::from_elem((30, 27), true);
    let error = run(&cond, &core, base, &Config { pa_mask: Some(&wrong), ..config }).unwrap_err();
    assert_eq!(error, "Dimension mismatch for pa_mask: (30, 27) vs (30, 28)");
}

// A radius beyond the tile takes in all of it and costs no more
#[test]
fn far_radius() {
    let cond = land(20, 22);
    let mask = cond.mapv(f32::is_nan);
    for (base, geo) in [((1000.0, 0.0, 0.0, 0.0, -1000.0, 0.0), false), ((0.01, 0.0, 10.0, 0.0, -0.01, 60.0), true)] {
        let scores = |radius| run(&cond, &mask, base, &Config { is_geo: geo, lat_correction: geo, ..corrected(radius) }).unwrap();
        let near = scores(60.0);
        for radius in [1.0e4, 1.0e9, 1.0e300] {
            assert!(scores(radius).iter().zip(&near).all(|(a, b)| a.to_bits() == b.to_bits()), "{radius}");
        }
    }
}

// Levels whose windows span more base cells than can be indexed return an error, not wrong cells
#[test]
fn large_levels() {
    let cond = land(20, 22);
    let mask = cond.mapv(f32::is_nan);
    let base = (1000.0, 0.0, 0.0, 0.0, -1000.0, 0.0);
    let levels: Vec<usize> = (0..33).map(|k| 1 << k).collect();
    let run = |top: usize, window: i32| {
        run(&cond, &mask, base, &Config { levels: &levels[..=top], window_size: window, outer_window: window, ..Config::default() })
    };
    assert_eq!(run(28, 5).unwrap_err(), "Level 268435456 is too large for a window of 5 cells");
    assert_eq!(run(32, 1).unwrap_err(), "Level 4294967296 is too large for a window of 1 cells");
    assert!(run(12, 5).is_ok());
}
