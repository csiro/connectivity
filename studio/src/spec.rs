use anyhow::{Result, ensure};
use connectivity_core::{Crossing, CrossingMode, WindowMode};
use std::path::PathBuf;

/// The default NoData crossing of the eco-connectivity Python package 3.0 and the R package:
/// strict, gaps up to 1 km wide, at four times the cost of intact land. `connectivity-core`'s own
/// `Config::default()` uses a width of 0.5 km. The width and cost are pragmatic defaults, not
/// calibrated ecological thresholds.
pub const DEFAULT_CROSSING: Crossing = Crossing {
    mode: CrossingMode::Strict,
    width: 1.0,
    cost: 4.0,
};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum HabitatOutput {
    Connectedness,
    ConditionTimesConnectedness,
    #[default]
    SquareRoot,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Indicator {
    #[default]
    ConnectedHabitat,
    Parc,
    Beri,
}

impl Indicator {
    pub const ALL: [Self; 3] = [Self::ConnectedHabitat, Self::Parc, Self::Beri];

    /// The output file name suggested for this indicator.
    pub fn default_output_name(self) -> &'static str {
        match self {
            Self::ConnectedHabitat => "connected_habitat.tif",
            Self::Parc => "parc.tif",
            Self::Beri => "beri.tif",
        }
    }
}

/// Balanced tiles in `rows` rows of `cols` tiles, computed one at a time to bound memory.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Tiling {
    pub rows: usize,
    pub cols: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct RunSpec {
    pub indicator: Indicator,
    pub habitat: PathBuf,
    /// The habitat raster's band to analyse, numbered from 1; `None` requires a single-band
    /// habitat raster. Protected-area and resistance rasters always have one band.
    pub band: Option<usize>,
    pub resistance: Option<PathBuf>,
    /// A GeoTIFF of protected proportions, or a polygon file ([`crate::is_polygon_file`])
    /// whose coverage of each cell gives them.
    pub protected_areas: Option<PathBuf>,
    /// Divides protected-area raster values; polygon coverage is not scaled.
    pub protected_areas_scale: f32,
    pub pa_to_pa: bool,
    pub current_climate: Option<PathBuf>,
    pub future_climates: Vec<PathBuf>,
    pub output: PathBuf,
    pub habitat_output: HabitatOutput,
    pub levels: Vec<usize>,
    pub lambdas_km: Vec<f32>,
    pub max_cost: f32,
    pub window_size: i32,
    pub outer_window: i32,
    pub window_mode: WindowMode,
    /// How paths cross NoData cells of the habitat raster; `None` is the legacy handling of
    /// Eco-Connectivity 0.1 and the Python package 2.x, under which coarse levels link land across narrow
    /// NoData gaps at no cost.
    pub crossing: Option<Crossing>,
    pub threads: Option<usize>,
    pub habitat_scale: f32,
    pub resistance_scale: f32,
    /// `None` runs the whole raster at once.
    pub tiling: Option<Tiling>,
}

impl Default for RunSpec {
    fn default() -> Self {
        Self {
            indicator: Indicator::ConnectedHabitat,
            habitat: PathBuf::new(),
            band: None,
            resistance: None,
            protected_areas: None,
            protected_areas_scale: 1.0,
            pa_to_pa: false,
            current_climate: None,
            future_climates: Vec::new(),
            output: PathBuf::new(),
            habitat_output: HabitatOutput::SquareRoot,
            levels: vec![1, 2, 4, 8, 16, 32],
            lambdas_km: vec![2.0, 20.0, 200.0],
            max_cost: 2.0,
            window_size: 3,
            outer_window: 9,
            window_mode: WindowMode::Circular,
            crossing: Some(DEFAULT_CROSSING),
            threads: None,
            habitat_scale: 1.0,
            resistance_scale: 1.0,
            tiling: None,
        }
    }
}

impl RunSpec {
    pub fn validate(&self) -> Result<()> {
        ensure!(
            self.habitat.is_file(),
            "Habitat GeoTIFF does not exist: {}",
            self.habitat.display()
        );
        if let Some(path) = &self.resistance {
            ensure!(
                path.is_file(),
                "Resistance GeoTIFF does not exist: {}",
                path.display()
            );
        }
        if self.indicator == Indicator::Parc {
            ensure!(
                self.protected_areas.as_ref().is_some_and(|p| p.is_file()),
                "Choose a protected-area GeoTIFF or polygon file for PARC"
            );
        }
        if self.indicator == Indicator::Beri {
            ensure!(
                self.current_climate.as_ref().is_some_and(|p| p.is_file()),
                "Choose a current climate transgrid GeoTIFF for BERI"
            );
            for path in &self.future_climates {
                ensure!(
                    path.is_file(),
                    "Future climate GeoTIFF does not exist: {}",
                    path.display()
                );
            }
        }
        ensure!(
            self.band.is_none_or(|band| band > 0),
            "Bands are numbered from 1"
        );
        ensure!(
            !self.output.as_os_str().is_empty(),
            "Choose an output GeoTIFF path"
        );
        ensure!(
            self.output
                .extension()
                .is_some_and(|e| e.eq_ignore_ascii_case("tif") || e.eq_ignore_ascii_case("tiff")),
            "Output must end in .tif or .tiff"
        );
        ensure!(
            self.output != self.habitat
                && self.resistance.as_ref() != Some(&self.output)
                && self.protected_areas.as_ref() != Some(&self.output)
                && self.current_climate.as_ref() != Some(&self.output)
                && !self.future_climates.contains(&self.output),
            "Output must differ from input files"
        );
        ensure!(
            !self.output.exists(),
            "Output already exists: {}",
            self.output.display()
        );
        ensure!(
            !self.levels.is_empty() && self.levels[0] == 1,
            "Levels must begin with 1"
        );
        for pair in self.levels.windows(2) {
            ensure!(
                pair[1] == pair[0] * 2,
                "Levels must be continuous powers of two, including 1"
            );
        }
        ensure!(
            !self.lambdas_km.is_empty()
                && self.lambdas_km.iter().all(|v| v.is_finite() && *v > 0.0),
            "Dispersal scales must be positive finite kilometres"
        );
        ensure!(
            self.max_cost.is_finite() && self.max_cost >= 1.0,
            "Maximum traversal cost must be finite and at least 1"
        );
        ensure!(
            self.window_size > 0 && self.window_size % 2 == 1,
            "Local window must be a positive odd number"
        );
        ensure!(
            self.outer_window >= self.window_size && self.outer_window % 2 == 1,
            "Outer window must be odd and at least the local window"
        );
        if let Some(crossing) = self.crossing {
            ensure!(
                crossing.width.is_finite() && crossing.width >= 0.0,
                "NoData crossing width must be finite and at least 0 km"
            );
            ensure!(
                crossing.cost.is_finite() && crossing.cost >= 1.0,
                "NoData crossing cost must be finite and at least 1"
            );
        }
        ensure!(
            self.threads.is_none_or(|n| n > 0),
            "CPU threads must be positive"
        );
        ensure!(
            self.habitat_scale.is_finite() && self.habitat_scale > 0.0,
            "Habitat scale must be positive and finite"
        );
        ensure!(
            self.resistance_scale.is_finite() && self.resistance_scale > 0.0,
            "Resistance scale must be positive and finite"
        );
        ensure!(
            self.protected_areas_scale.is_finite() && self.protected_areas_scale > 0.0,
            "Protected-area scale must be positive and finite"
        );
        ensure!(
            self.tiling.is_none_or(|t| t.rows > 0 && t.cols > 0),
            "Tile rows and columns must be positive"
        );
        if let Some(parent) = self.output.parent() {
            ensure!(
                parent.as_os_str().is_empty() || parent.is_dir(),
                "Output directory does not exist: {}",
                parent.display()
            );
        }
        Ok(())
    }
}
