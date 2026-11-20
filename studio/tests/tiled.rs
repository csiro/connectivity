//! Tiled runs against whole-raster runs on the Connectivity project's published example data.
//! Set CONNECTIVITY_DATA_DIR to its `connectivity/data` directory; no fixture is copied here.

use connectivity_core::{Crossing, CrossingMode};
use eco_connectivity_studio::{
    DEFAULT_CROSSING, Indicator, Progress, RunSpec, Tiling, check_memory, preview_tiles, run,
    run_with_progress, suggest_tiling,
};
use std::path::{Path, PathBuf};
use terrio::{Window, WindowOptions, open_raster_lazy};

fn values(path: &Path) -> Vec<f32> {
    let mut reader = open_raster_lazy(&path.to_string_lossy()).unwrap();
    let window = Window::full(reader.width(), reader.height());
    let raster = reader
        .read_window(window, &WindowOptions::default())
        .unwrap();
    let data = &raster.raster.data;
    (0..data.len()).map(|i| data.get_f64(i) as f32).collect()
}

fn assert_identical(name: &str, tiled: &[f32], whole: &[f32]) {
    assert_eq!(tiled.len(), whole.len(), "{name}: cell counts differ");
    let differing = tiled
        .iter()
        .zip(whole)
        .filter(|(a, b)| !(a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())))
        .count();
    assert_eq!(
        differing, 0,
        "{name}: {differing} cells differ from the whole-raster run"
    );
    assert!(
        whole.iter().any(|v| v.is_finite()),
        "{name} has no finite cells"
    );
}

#[test]
fn tiled_runs_match_whole_raster_runs() {
    let Ok(data_dir) = std::env::var("CONNECTIVITY_DATA_DIR") else {
        eprintln!("Set CONNECTIVITY_DATA_DIR to run the external tiling test");
        return;
    };
    let data = PathBuf::from(data_dir);
    let habitat = data.join("site_condition.tif");
    assert!(habitat.is_file(), "Fixture missing: {}", habitat.display());
    // The Connectivity checkout keeps a resistance raster on the same grid at its root
    let resistance = data.join("../../resistance_tass.tif");
    let resistance = resistance.is_file().then_some(resistance);
    let directory =
        std::env::temp_dir().join(format!("eco-connectivity-tiled-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();

    let base = |indicator| RunSpec {
        indicator,
        habitat: habitat.clone(),
        protected_areas: (indicator == Indicator::Parc).then(|| data.join("pa_proportion.tif")),
        current_climate: (indicator == Indicator::Beri).then(|| data.join("transgrids/1990.tif")),
        ..RunSpec::default()
    };
    let futures = ["ACC50_85", "GFD50_85", "IPS50_45"]
        .map(|s| data.join(format!("transgrids/{s}.tif")))
        .to_vec();
    // Default windows reach past most of this small raster; four levels and an outer window of
    // 5 leave tiles whose context is clipped well inside it
    let short = |mut spec: RunSpec| {
        spec.levels = vec![1, 2, 4, 8];
        spec.outer_window = 5;
        spec
    };
    let mut cases = vec![
        (
            "habitat",
            base(Indicator::ConnectedHabitat),
            vec![(2, 2), (3, 4)],
        ),
        ("parc", base(Indicator::Parc), vec![(3, 4)]),
        (
            "parc-pa-to-pa",
            RunSpec {
                pa_to_pa: true,
                ..base(Indicator::Parc)
            },
            vec![(2, 2)],
        ),
        (
            "beri-futures",
            RunSpec {
                future_climates: futures.clone(),
                ..base(Indicator::Beri)
            },
            vec![(2, 3)],
        ),
        (
            "habitat-short",
            short(base(Indicator::ConnectedHabitat)),
            vec![(4, 4), (3, 2), (1, 1)],
        ),
        (
            "parc-pa-to-pa-short",
            short(RunSpec {
                pa_to_pa: true,
                ..base(Indicator::Parc)
            }),
            vec![(4, 4)],
        ),
        ("beri-short", short(base(Indicator::Beri)), vec![(3, 4)]),
        // The default is strict crossing; the other NoData handlings, and a width of several
        // cells, which tiles read further for
        (
            "landmass-short",
            short(RunSpec {
                crossing: Some(Crossing {
                    mode: CrossingMode::Landmass,
                    ..DEFAULT_CROSSING
                }),
                ..base(Indicator::ConnectedHabitat)
            }),
            vec![(4, 4), (2, 3)],
        ),
        (
            "legacy-short",
            short(RunSpec {
                crossing: None,
                ..base(Indicator::Parc)
            }),
            vec![(4, 4)],
        ),
        (
            "strict-wide-short",
            short(RunSpec {
                crossing: Some(Crossing {
                    width: 6.0,
                    cost: 2.5,
                    ..DEFAULT_CROSSING
                }),
                ..base(Indicator::Beri)
            }),
            vec![(4, 4)],
        ),
    ];
    if let Some(path) = &resistance {
        cases.push((
            "resistance-short",
            short(RunSpec {
                resistance: Some(path.clone()),
                ..base(Indicator::ConnectedHabitat)
            }),
            vec![(3, 3)],
        ));
    } else {
        eprintln!("No resistance raster beside the data directory; skipping that case");
    }

    for (name, spec, layouts) in cases {
        let output = directory.join(format!("{name}.tif"));
        run(&RunSpec {
            output: output.clone(),
            ..spec.clone()
        })
        .unwrap();
        let whole = values(&output);
        for (rows, cols) in layouts {
            let label = format!("{name} {rows}×{cols}");
            let output = directory.join(format!("{name}-{rows}x{cols}.tif"));
            let mut events = Vec::new();
            run_with_progress(
                &RunSpec {
                    output: output.clone(),
                    tiling: Some(Tiling { rows, cols }),
                    ..spec.clone()
                },
                |event| events.push(event),
            )
            .unwrap();
            let total = rows * cols;
            assert_eq!(events.len(), total + 2, "{label}: progress");
            assert_eq!(events[0], Progress::Planning);
            assert!(
                matches!(events[1], Progress::Planned { tiles, memory } if tiles == total && memory.needed > 0),
                "{label}: {:?}",
                events[1]
            );
            for (done, event) in (1..=total).zip(&events[2..]) {
                assert_eq!(*event, Progress::Tiles { done, total }, "{label}: progress");
            }
            assert_identical(&label, &values(&output), &whole);
            assert!(!output.with_extension("partial.tif").exists());
        }
    }
    std::fs::remove_dir_all(directory).unwrap();
}

#[test]
fn impossible_layouts_fail_without_output() {
    let Ok(data_dir) = std::env::var("CONNECTIVITY_DATA_DIR") else {
        eprintln!("Set CONNECTIVITY_DATA_DIR to run the external tiling test");
        return;
    };
    let output = std::env::temp_dir().join(format!(
        "eco-connectivity-tiled-layout-{}.tif",
        std::process::id()
    ));
    // 516 rows hold 17 blocks of 32 pixels, the default coarsest level
    let error = run(&RunSpec {
        habitat: PathBuf::from(data_dir).join("site_condition.tif"),
        output: output.clone(),
        tiling: Some(Tiling { rows: 18, cols: 1 }),
        ..RunSpec::default()
    })
    .unwrap_err();
    assert!(format!("{error:#}").contains("18 × 1 tiles"), "{error:#}");
    assert!(!output.exists() && !output.with_extension("partial.tif").exists());
}

#[test]
fn tiles_lower_the_memory_estimate() {
    let Ok(data_dir) = std::env::var("CONNECTIVITY_DATA_DIR") else {
        eprintln!("Set CONNECTIVITY_DATA_DIR to run the external tiling test");
        return;
    };
    let data = PathBuf::from(data_dir);
    let spec = RunSpec {
        indicator: Indicator::Beri,
        habitat: data.join("site_condition.tif"),
        current_climate: Some(data.join("transgrids/1990.tif")),
        levels: vec![1, 2, 4, 8],
        outer_window: 5,
        ..RunSpec::default()
    };
    let whole = check_memory(&spec).unwrap().needed;
    let tiled = |rows, cols| {
        check_memory(&RunSpec {
            tiling: Some(Tiling { rows, cols }),
            ..spec.clone()
        })
    };
    let four = tiled(4, 4).unwrap().needed;
    assert!(
        four < whole,
        "4 × 4 tiles: {four} bytes, whole raster: {whole}"
    );
    assert!(tiled(1, 1).unwrap().needed >= whole);
    // 516 rows hold 65 blocks of 8 pixels
    assert!(tiled(65, 1).is_ok() && tiled(66, 1).is_err());
}

#[test]
fn tile_previews_measure_context() {
    let Ok(data_dir) = std::env::var("CONNECTIVITY_DATA_DIR") else {
        eprintln!("Set CONNECTIVITY_DATA_DIR to run the external tiling test");
        return;
    };
    let habitat = PathBuf::from(data_dir).join("site_condition.tif");
    // (5 + 4) × 8 pixels of context without crossing; 4 × 4 tiles of this raster read about 3.2
    // times its cells
    let preview = |tiling, crossing| preview_tiles(&habitat, tiling, 8, 5, crossing);
    let four = Tiling { rows: 4, cols: 4 };
    let legacy = preview(four, None).unwrap();
    assert_eq!((legacy.context_px, legacy.crossing_px), (72, 0));
    assert!((2.0..3.5).contains(&legacy.read_ratio), "{legacy:?}");
    let (east_west, north_south) = legacy.context_km;
    assert!(east_west > 40.0 && north_south > east_west, "{legacy:?}");
    // A 1 km gap is 2 of the narrowest cells, about 0.67 km, plus one: one more cell of level 8
    let strict = preview(four, Some(DEFAULT_CROSSING)).unwrap();
    assert_eq!((strict.context_px, strict.crossing_px), (80, 8));
    assert!(strict.read_ratio > legacy.read_ratio, "{strict:?}");
    let wide = Crossing {
        width: 10.0,
        ..DEFAULT_CROSSING
    };
    assert_eq!(preview(four, Some(wide)).unwrap().crossing_px, 16);
    let none = Crossing {
        width: 0.0,
        ..DEFAULT_CROSSING
    };
    assert_eq!(preview(four, Some(none)).unwrap(), legacy);
    assert!(preview(Tiling { rows: 66, cols: 1 }, None).is_err());
    let single = preview(Tiling { rows: 1, cols: 1 }, Some(DEFAULT_CROSSING)).unwrap();
    assert_eq!((single.context_px, single.read_ratio), (0, 1.0));
}

#[test]
fn suggested_tiles_fit_their_share_of_free_memory() {
    let Ok(data_dir) = std::env::var("CONNECTIVITY_DATA_DIR") else {
        eprintln!("Set CONNECTIVITY_DATA_DIR to run the external tiling test");
        return;
    };
    let spec = RunSpec {
        habitat: PathBuf::from(data_dir).join("site_condition.tif"),
        levels: vec![1, 2, 4, 8],
        outer_window: 5,
        ..RunSpec::default()
    };
    // A small raster fits at once, so the fewest tiles, two, are suggested
    let (tiling, check) = suggest_tiling(&spec)
        .unwrap()
        .expect("free memory is known");
    assert_eq!(tiling.rows * tiling.cols, 2);
    assert!(!check.exceeds_available());
}
