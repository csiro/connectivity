mod theme;
mod view;

use eco_connectivity::{
    HabitatOutput, Indicator, RunSpec, approximate_radius_reach_km, check_memory, run,
};
use eframe::egui::{self, Color32, RichText};
use std::path::PathBuf;
use std::sync::mpsc::{self, Receiver};
use std::time::Instant;

pub fn launch() -> eframe::Result {
    let icon = eframe::icon_data::from_png_bytes(include_bytes!("../assets/icon.png"))
        .expect("the bundled icon is a valid PNG");
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_app_id("org.eco-connectivity.studio")
            .with_title("Eco-Connectivity")
            .with_icon(icon)
            .with_inner_size([1120.0, 800.0])
            .with_min_inner_size([760.0, 580.0]),
        ..Default::default()
    };
    eframe::run_native(
        "Eco-Connectivity",
        options,
        Box::new(|cc| Ok(Box::new(Studio::new(cc)))),
    )
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Tone {
    Neutral,
    Busy,
    Success,
    Warning,
    Error,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Tab {
    Analysis,
    Advanced,
}

struct Studio {
    tab: Tab,
    indicator: Indicator,
    habitat: String,
    resistance: String,
    protected_areas: String,
    current_climate: String,
    future_climates: String,
    output: String,
    lambdas: String,
    level_count: u32,
    max_cost: f32,
    window_size: i32,
    outer_window: i32,
    square_window: bool,
    habitat_output: HabitatOutput,
    pa_to_pa: bool,
    threads: String,
    status: String,
    tone: Tone,
    started: Option<Instant>,
    running: Option<Receiver<Result<PathBuf, String>>>,
    reach_key: Option<(String, usize, i32)>,
    reach_label: String,
}

impl Studio {
    fn new(cc: &eframe::CreationContext<'_>) -> Self {
        theme::configure(&cc.egui_ctx);
        Self {
            tab: Tab::Analysis,
            indicator: Indicator::ConnectedHabitat,
            habitat: String::new(),
            resistance: String::new(),
            protected_areas: String::new(),
            current_climate: String::new(),
            future_climates: String::new(),
            output: "connected_habitat.tif".into(),
            lambdas: "2, 20, 200".into(),
            level_count: 6,
            max_cost: 2.0,
            window_size: 5,
            outer_window: 9,
            square_window: false,
            habitat_output: HabitatOutput::SquareRoot,
            pa_to_pa: false,
            threads: String::new(),
            status: "Ready · Choose a habitat condition GeoTIFF".into(),
            tone: Tone::Neutral,
            started: None,
            running: None,
            reach_key: None,
            reach_label: "—".into(),
        }
    }

    fn set_status(&mut self, tone: Tone, text: impl Into<String>) {
        self.tone = tone;
        self.status = text.into();
    }

    /// Levels are continuous powers of two from 1, so a count defines them.
    fn levels(&self) -> Vec<usize> {
        (0..self.level_count).map(|i| 1 << i).collect()
    }

    fn radius_reach_label(&mut self) -> String {
        let max_level = 1 << self.level_count.saturating_sub(1);
        let path = self.habitat.trim();
        if path.is_empty() || self.outer_window <= 0 {
            return "—".into();
        }
        let key = (path.to_owned(), max_level, self.outer_window);
        if self.reach_key.as_ref() != Some(&key) {
            self.reach_label =
                approximate_radius_reach_km(&PathBuf::from(path), max_level, self.outer_window)
                    .map(|(east_west, north_south)| {
                        let low = east_west.min(north_south);
                        let high = east_west.max(north_south);
                        if high - low <= high * 0.02 {
                            if high < 1.0 {
                                format!("≈{high:.2}")
                            } else if high < 10.0 {
                                format!("≈{high:.1}")
                            } else {
                                format!("≈{high:.0}")
                            }
                        } else {
                            if high < 1.0 {
                                format!("≈{low:.2}–{high:.2}")
                            } else if high < 10.0 {
                                format!("≈{low:.1}–{high:.1}")
                            } else {
                                format!("≈{low:.0}–{high:.0}")
                            }
                        }
                    })
                    .unwrap_or_else(|_| "—".into());
            self.reach_key = Some(key);
        }
        self.reach_label.clone()
    }

    fn parse_list<T: std::str::FromStr>(text: &str, name: &str) -> Result<Vec<T>, String> {
        text.split(',')
            .map(|s| s.trim().parse::<T>())
            .collect::<Result<Vec<_>, _>>()
            .map_err(|_| format!("{name} must be comma-separated numbers"))
    }

    fn spec(&self) -> Result<RunSpec, String> {
        let threads = if self.threads.trim().is_empty() {
            None
        } else {
            Some(
                self.threads
                    .trim()
                    .parse()
                    .map_err(|_| "CPU threads must be a positive integer".to_string())?,
            )
        };
        let spec = RunSpec {
            indicator: self.indicator,
            habitat: PathBuf::from(self.habitat.trim()),
            resistance: (!self.resistance.trim().is_empty())
                .then(|| PathBuf::from(self.resistance.trim())),
            protected_areas: (!self.protected_areas.trim().is_empty())
                .then(|| PathBuf::from(self.protected_areas.trim())),
            current_climate: (!self.current_climate.trim().is_empty())
                .then(|| PathBuf::from(self.current_climate.trim())),
            future_climates: self
                .future_climates
                .lines()
                .filter(|s| !s.trim().is_empty())
                .map(|s| PathBuf::from(s.trim()))
                .collect(),
            output: PathBuf::from(self.output.trim()),
            habitat_output: self.habitat_output,
            levels: self.levels(),
            lambdas_km: Self::parse_list(&self.lambdas, "Dispersal scales")?,
            max_cost: self.max_cost,
            window_size: self.window_size,
            outer_window: self.outer_window,
            window_mode: if self.square_window {
                connectivity_core::WindowMode::Square
            } else {
                connectivity_core::WindowMode::Circular
            },
            threads,
            pa_to_pa: self.pa_to_pa,
            ..RunSpec::default()
        };
        spec.validate().map_err(|e| e.to_string())?;
        Ok(spec)
    }

    fn start(&mut self, ctx: &egui::Context) {
        if self.running.is_some() {
            return;
        }
        let spec = match self.spec() {
            Ok(spec) => spec,
            Err(error) => {
                self.set_status(Tone::Error, format!("Check inputs: {error}"));
                return;
            }
        };
        let (sender, receiver) = mpsc::channel();
        let repaint = ctx.clone();
        // A memory warning never blocks; input errors are left for the run to report
        match check_memory(&spec) {
            Ok(check) if check.exceeds_available() => self.set_status(
                Tone::Warning,
                format!("Running analysis… · {}", check.summary()),
            ),
            _ => self.set_status(Tone::Busy, "Running analysis…"),
        }
        self.started = Some(Instant::now());
        self.running = Some(receiver);
        std::thread::spawn(move || {
            let result = run(&spec)
                .map(|()| spec.output.clone())
                .map_err(|e| format!("{e:#}"));
            let _ = sender.send(result);
            repaint.request_repaint();
        });
    }

    fn poll_job(&mut self) {
        let Some(receiver) = &self.running else {
            return;
        };
        let (tone, status) = match receiver.try_recv() {
            Ok(Ok(path)) => (Tone::Success, format!("Completed · {}", path.display())),
            Ok(Err(error)) => (Tone::Error, format!("Analysis failed: {error}")),
            Err(mpsc::TryRecvError::Disconnected) => {
                (Tone::Error, "Analysis worker stopped unexpectedly".into())
            }
            Err(mpsc::TryRecvError::Empty) => return,
        };
        self.set_status(tone, status);
        self.running = None;
        self.started = None;
    }
}
