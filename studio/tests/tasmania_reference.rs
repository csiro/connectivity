//! Optional integration check against the Connectivity project's published example data.
//! Set CONNECTIVITY_DATA_DIR to its `connectivity/data` directory; no fixture is copied here.

use eco_connectivity_studio::{HabitatOutput, Indicator, RunSpec, approximate_radius_reach_km, run};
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

    let cases = [
        (
            "connectedness",
            Indicator::ConnectedHabitat,
            0.3594061735617171,
        ),
        ("parc", Indicator::Parc, 0.6910263746707314),
        ("beri-current", Indicator::Beri, 0.46590158319867997),
        ("beri-futures", Indicator::Beri, 0.40609480758632494),
    ];
    for (name, indicator, reference) in cases {
        let output = directory.join(format!("{name}.tif"));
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
            output: output.clone(),
            threads: Some(4),
            ..RunSpec::default()
        };
        run(&spec).unwrap();
        let (actual, count) = finite_mean(&output);
        assert!(count > 0, "{name} has no finite pixels");
        assert!(
            (actual - reference).abs() <= reference.abs() * 1e-5,
            "{name}: expected {reference}, found {actual}"
        );
    }
    std::fs::remove_dir_all(directory).unwrap();
}
