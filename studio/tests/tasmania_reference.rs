//! Optional integration check against the Connectivity project's published example data.
//! Set CONNECTIVITY_DATA_DIR to `python/connectivity/data` in this repository; no fixture is copied here.

use connectivity_core::{Crossing, CrossingMode};
use eco_connectivity_studio::{
    DEFAULT_CROSSING, HabitatOutput, Indicator, RunSpec, approximate_radius_reach_km, run,
};
use std::path::{Path, PathBuf};
use terrio::{Window, WindowOptions, open_raster_lazy};

fn finite_mean(path: &Path) -> (f64, usize) {
    let mut reader = open_raster_lazy(&path.to_string_lossy()).unwrap();
    assert_eq!(
        (reader.width(), reader.height(), reader.band_count()),
        (588, 516, 1)
    );
    assert_eq!(reader.crs().epsg, Some(4326));
    let raster = reader
        .read_window(Window::full(588, 516), &WindowOptions::default())
        .unwrap();
    let values = &raster.raster.data;
    let (sum, count) = (0..values.len())
        .map(|i| values.get_f64(i))
        .filter(|v| v.is_finite())
        .fold((0.0, 0), |(sum, count), v| (sum + v, count + 1));
    (sum / count as f64, count)
}

#[test]
fn matches_tasmania_reference_means() {
    let Ok(data_dir) = std::env::var("CONNECTIVITY_DATA_DIR") else {
        eprintln!("Set CONNECTIVITY_DATA_DIR to run the external Tasmania reference test");
        return;
    };
    let data = PathBuf::from(data_dir);
    let habitat = data.join("site_condition.tif");
    assert!(habitat.is_file(), "Fixture missing: {}", habitat.display());
    let (east_west, north_south) = approximate_radius_reach_km(&habitat, 32, 9).unwrap();
    assert!(
        (195.0..205.0).contains(&east_west),
        "east-west reach: {east_west}"
    );
    assert!(
        (262.0..272.0).contains(&north_south),
        "north-south reach: {north_south}"
    );
    let directory =
        std::env::temp_dir().join(format!("eco-connectivity-reference-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();

    // Means of the eco-connectivity Python package 3.0 with window_size=3: the legacy handling
    // (`nodata_crossing=None`, as in 2.x), its default strict crossing, and landmass crossing
    let landmass = Crossing {
        mode: CrossingMode::Landmass,
        ..DEFAULT_CROSSING
    };
    let crossings = [
        (
            "legacy",
            None,
            [
                0.3594061735617171,
                0.6910263746707314,
                0.46590158319867997,
                0.40609480758632494,
            ],
        ),
        (
            "strict",
            Some(DEFAULT_CROSSING),
            [
                0.35487514334528825,
                0.6747182758496973,
                0.46372830656714736,
                0.4026544397717447,
            ],
        ),
        (
            "landmass",
            Some(landmass),
            [
                0.35450184263749523,
                0.673661208836009,
                0.46348871411561654,
                0.40247557513699084,
            ],
        ),
    ];
    let indicators = [
        ("connectedness", Indicator::ConnectedHabitat),
        ("parc", Indicator::Parc),
        ("beri-current", Indicator::Beri),
        ("beri-futures", Indicator::Beri),
    ];
    let cases = crossings.iter().flat_map(|(mode, crossing, references)| {
        indicators
            .iter()
            .zip(references)
            .map(move |(&(name, indicator), &reference)| {
                (
                    format!("{name}-{mode}"),
                    name,
                    indicator,
                    *crossing,
                    reference,
                )
            })
    });
    for (label, name, indicator, crossing, reference) in cases {
        let output = directory.join(format!("{label}.tif"));
        let spec = RunSpec {
            indicator,
            habitat: habitat.clone(),
            protected_areas: (indicator == Indicator::Parc).then(|| data.join("pa_proportion.tif")),
            current_climate: (indicator == Indicator::Beri)
                .then(|| data.join("transgrids/1990.tif")),
            future_climates: if name == "beri-futures" {
                ["ACC50_85", "GFD50_85", "IPS50_45"]
                    .map(|s| data.join(format!("transgrids/{s}.tif")))
                    .to_vec()
            } else {
                Vec::new()
            },
            habitat_output: HabitatOutput::Connectedness,
            crossing,
            output: output.clone(),
            threads: Some(4),
            ..RunSpec::default()
        };
        run(&spec).unwrap();
        let (actual, count) = finite_mean(&output);
        assert!(count > 0, "{label} has no finite pixels");
        assert!(
            (actual - reference).abs() <= reference.abs() * 1e-5,
            "{label}: expected {reference}, found {actual}"
        );
    }
    std::fs::remove_dir_all(directory).unwrap();
}
