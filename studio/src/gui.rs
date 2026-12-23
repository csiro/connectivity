mod cursor;
mod fonts;
mod theme;
mod view;

use connectivity_core::{Crossing, CrossingMode};
use eco_connectivity_studio::{
    DEFAULT_CROSSING, HabitatOutput, Indicator, MemoryCheck, POLYGON_EXTENSIONS, Progress, RunLog,
    RunSpec, TilePreview, Tiling, approximate_radius_reach_km, band_names, check_memory,
    is_polygon_file, is_run_log, log_path, preview_tiles, read_run_log, run_with_warnings,
    suggest_tiling, write_run_log,
};
use eframe::egui::{self, Color32, RichText};
use std::borrow::Cow;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{self, Receiver};
use std::time::Instant;

/// `text` with decomposed characters composed (NFC). macOS often stores file
/// names decomposed, which egui, drawing one character at a time, shows as
/// loose Hangul jamo or as accents beside their letters.
fn composed(text: &str) -> Cow<'_, str> {
    use unicode_normalization::UnicodeNormalization;
    if unicode_normalization::is_nfc(text) {
        Cow::Borrowed(text)
    } else {
        Cow::Owned(text.nfc().collect())
    }
}

/// `path` as text for a field, composed when the composed form names the same
/// file or folder, as on macOS, whose file systems treat the forms as equal.
fn path_text(path: &Path) -> String {
    let raw = path.to_string_lossy();
    match composed(&raw) {
        Cow::Owned(text) => {
            let candidate = Path::new(&text);
            let same = if path.exists() {
                candidate.exists()
            } else {
                candidate.parent().is_some_and(|parent| parent.is_dir())
            };
            if same { text } else { raw.into_owned() }
        }
        Cow::Borrowed(_) => raw.into_owned(),
    }
}

pub fn launch() -> eframe::Result {
    let icon = eframe::icon_data::from_png_bytes(include_bytes!("../assets/icon.png"))
        .expect("the bundled icon is a valid PNG");
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_app_id("org.eco-connectivity.studio")
            .with_title("Eco-Connectivity Studio")
            .with_icon(icon)
            .with_inner_size([1120.0, 800.0])
            .with_min_inner_size([760.0, 580.0]),
        // Only the appearance is kept between sessions
        persist_window: false,
        ..Default::default()
    };
    eframe::run_native(
        "Eco-Connectivity Studio",
        options,
        Box::new(|cc| Ok(Box::new(Studio::new(cc)))),
    )
}

/// The header logo: 32 points drawn from 128 pixels, so it stays sharp up to 4× display scaling.
fn load_logo(ctx: &egui::Context) -> egui::TextureHandle {
    let logo = eframe::icon_data::from_png_bytes(include_bytes!("../assets/logo.png"))
        .expect("the bundled logo is a valid PNG");
    let image = egui::ColorImage::from_rgba_unmultiplied(
        [logo.width as usize, logo.height as usize],
        &logo.rgba,
    );
    // Mipmaps keep the fine lines smooth where the image is drawn smaller than its pixels
    let options = egui::TextureOptions {
        mipmap_mode: Some(egui::TextureFilter::Linear),
        ..egui::TextureOptions::LINEAR
    };
    ctx.load_texture("logo", image, options)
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
    Guide,
}

/// A path field that a file dialog can fill.
#[derive(Clone, Copy, PartialEq, Eq)]
enum PathField {
    Habitat,
    Resistance,
    ProtectedAreas,
    CurrentClimate,
    FutureClimates,
    Output,
}

/// What the analysis worker reports.
enum JobEvent {
    Progress(Progress),
    Done(Result<Finished, String>),
}

/// A completed run: its output, and how writing its run log went when one was asked for.
struct Finished {
    output: PathBuf,
    log: Option<Result<PathBuf, String>>,
    warnings: Vec<String>,
}

/// Window sizes, in cells, that the spatial-window inputs offer.
const MAX_WINDOW: i32 = 99;
const MAX_OUTER_WINDOW: i32 = 199;
/// Resolution levels the levels input offers: connectivity-core keys levels by `i32`, so the
/// coarsest factor, 2^(count − 1), must fit one.
const MAX_LEVELS: u32 = i32::BITS - 1;

/// A future climate scenario; only selected ones are run.
struct FutureClimate {
    path: PathBuf,
    selected: bool,
}

/// The storage key of the appearance chosen in the header.
const APPEARANCE_KEY: &str = "appearance";

struct Studio {
    tab: Tab,
    /// Auto, light or dark; saved on exit and restored at start-up.
    appearance: egui::ThemePreference,
    logo: egui::TextureHandle,
    indicator: Indicator,
    habitat: String,
    /// The band chosen for a multi-band habitat raster, with the path it was chosen for.
    band: Option<(String, usize)>,
    resistance: String,
    protected_areas: String,
    current_climate: String,
    future_climates: Vec<FutureClimate>,
    output: String,
    lambdas: String,
    level_count: u32,
    max_cost: f32,
    window_size: i32,
    outer_window: i32,
    square_window: bool,
    /// The NoData crossing mode; `None` is the legacy handling, which ignores width and cost.
    crossing_mode: Option<CrossingMode>,
    /// Widest NoData gap crossed, in kilometres, kept while the legacy handling is chosen.
    crossing_width: f32,
    /// Movement cost of crossed NoData relative to intact land, kept like the width.
    crossing_cost: f32,
    habitat_output: HabitatOutput,
    pa_to_pa: bool,
    threads: String,
    tiled: bool,
    tile_rows: usize,
    tile_cols: usize,
    /// Write a run log beside each output.
    save_log: bool,
    /// Divisors that bring each raster's values into [0, 1].
    habitat_scale: f32,
    resistance_scale: f32,
    protected_areas_scale: f32,
    status: String,
    tone: Tone,
    /// A layout the status suggests for a run that may not fit in memory.
    suggestion: Option<Tiling>,
    started: Option<Instant>,
    running: Option<Receiver<JobEvent>>,
    /// Finished and total tiles of a tiled run once its tiles are planned.
    progress: Option<(usize, usize)>,
    /// A memory warning kept beside a tiled run's changing status.
    run_note: String,
    dialog: Option<(PathField, Receiver<Vec<PathBuf>>)>,
    reach_key: Option<(String, usize, i32)>,
    reach_label: String,
    /// The preview's habitat path, layout, coarsest level, outer window, and crossing width in
    /// kilometres when a crossing mode is chosen.
    tile_key: Option<(String, Tiling, usize, i32, Option<u32>)>,
    tile_preview: Result<TilePreview, String>,
    /// The habitat raster's bands, read from its header, for the path they belong to.
    bands: Option<(String, Vec<Option<String>>)>,
}

impl Studio {
    fn new(cc: &eframe::CreationContext<'_>) -> Self {
        let appearance = cc
            .storage
            .and_then(|storage| eframe::get_value(storage, APPEARANCE_KEY))
            .unwrap_or(egui::ThemePreference::System);
        theme::configure(&cc.egui_ctx, appearance);
        Self {
            tab: Tab::Analysis,
            appearance,
            logo: load_logo(&cc.egui_ctx),
            indicator: Indicator::ConnectedHabitat,
            habitat: String::new(),
            band: None,
            resistance: String::new(),
            protected_areas: String::new(),
            current_climate: String::new(),
            future_climates: Vec::new(),
            output: Indicator::ConnectedHabitat.default_output_name().into(),
            lambdas: "2, 20, 200".into(),
            level_count: 6,
            max_cost: 2.0,
            window_size: 5,
            outer_window: 9,
            square_window: false,
            crossing_mode: Some(DEFAULT_CROSSING.mode),
            crossing_width: DEFAULT_CROSSING.width,
            crossing_cost: DEFAULT_CROSSING.cost,
            habitat_output: HabitatOutput::SquareRoot,
            pa_to_pa: false,
            threads: String::new(),
            tiled: false,
            tile_rows: 2,
            tile_cols: 2,
            save_log: true,
            habitat_scale: 1.0,
            resistance_scale: 1.0,
            protected_areas_scale: 1.0,
            status: "Ready · Choose a habitat condition GeoTIFF".into(),
            tone: Tone::Neutral,
            suggestion: None,
            started: None,
            running: None,
            progress: None,
            run_note: String::new(),
            dialog: None,
            reach_key: None,
            reach_label: "—".into(),
            tile_key: None,
            tile_preview: Err(String::new()),
            bands: None,
        }
    }

    fn set_status(&mut self, tone: Tone, text: impl Into<String>) {
        self.tone = tone;
        self.status = composed(&text.into()).into_owned();
        self.suggestion = None;
    }

    fn tiling(&self) -> Tiling {
        Tiling {
            rows: self.tile_rows,
            cols: self.tile_cols,
        }
    }

    /// The NoData crossing a run uses: `None` for the legacy handling.
    fn crossing(&self) -> Option<Crossing> {
        self.crossing_mode.map(|mode| Crossing {
            mode,
            width: self.crossing_width,
            cost: self.crossing_cost,
        })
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
                    .map(km_range)
                    .unwrap_or_else(|_| "—".into());
            self.reach_key = Some(key);
        }
        self.reach_label.clone()
    }

    /// The tile preview for the current habitat raster and settings; `Err("")` without a raster.
    fn tile_preview(&mut self) -> Result<TilePreview, String> {
        let path = self.habitat.trim();
        if path.is_empty() {
            return Err(String::new());
        }
        let max_level = 1 << self.level_count.saturating_sub(1);
        let crossing = self.crossing();
        let width = crossing.map(|crossing| crossing.width.to_bits());
        let key = (
            path.to_owned(),
            self.tiling(),
            max_level,
            self.outer_window,
            width,
        );
        if self.tile_key.as_ref() != Some(&key) {
            self.tile_preview = preview_tiles(
                Path::new(path),
                self.tiling(),
                max_level,
                self.outer_window,
                crossing,
            )
            .map_err(|e| format!("{e:#}"));
            self.tile_key = Some(key);
        }
        self.tile_preview.clone()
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
        let band = self.chosen_band();
        if band.is_none()
            && let Ok(bands) = band_names(Path::new(self.habitat.trim()))
            && bands.len() > 1
        {
            return Err(format!(
                "The habitat raster has {} bands; choose the band to analyse",
                bands.len()
            ));
        }
        let spec = RunSpec {
            indicator: self.indicator,
            habitat: PathBuf::from(self.habitat.trim()),
            band,
            resistance: (!self.resistance.trim().is_empty())
                .then(|| PathBuf::from(self.resistance.trim())),
            protected_areas: (!self.protected_areas.trim().is_empty())
                .then(|| PathBuf::from(self.protected_areas.trim())),
            current_climate: (!self.current_climate.trim().is_empty())
                .then(|| PathBuf::from(self.current_climate.trim())),
            future_climates: self
                .future_climates
                .iter()
                .filter(|scenario| scenario.selected)
                .map(|scenario| scenario.path.clone())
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
            crossing: self.crossing(),
            threads,
            pa_to_pa: self.pa_to_pa,
            habitat_scale: self.habitat_scale,
            resistance_scale: self.resistance_scale,
            protected_areas_scale: self.protected_areas_scale,
            tiling: self.tiled.then(|| self.tiling()),
        };
        spec.validate().map_err(|e| e.to_string())?;
        Ok(spec)
    }

    /// Checks the inputs and estimates the run's memory, suggesting tiles when it may not fit.
    fn validate(&mut self) {
        let spec = match self.spec() {
            Ok(spec) => spec,
            Err(error) => return self.set_status(Tone::Error, format!("Check inputs: {error}")),
        };
        match check_memory(&spec) {
            Ok(check) if check.exceeds_available() => {
                let (advice, suggestion) = memory_advice(&spec, &check);
                self.set_status(Tone::Warning, format!("Inputs are valid · {advice}"));
                self.suggestion = suggestion;
            }
            Ok(check) => self.set_status(
                Tone::Success,
                format!("Inputs are valid · {}", check.summary()),
            ),
            Err(error) => self.set_status(Tone::Error, format!("Check inputs: {error:#}")),
        }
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
        self.run_note.clear();
        match check_memory(&spec) {
            Ok(check) if check.exceeds_available() => {
                let (advice, _) = memory_advice(&spec, &check);
                self.run_note = format!(" · {advice}");
                self.set_status(Tone::Warning, format!("Running analysis…{}", self.run_note));
            }
            _ => self.set_status(Tone::Busy, "Running analysis…"),
        }
        self.started = Some(Instant::now());
        self.running = Some(receiver);
        self.progress = None;
        let save_log = self.save_log;
        std::thread::spawn(move || {
            let started = Instant::now();
            let result = run_with_warnings(&spec, |progress| {
                let _ = sender.send(JobEvent::Progress(progress));
                repaint.request_repaint();
            })
            .map(|warnings| Finished {
                warnings,
                output: spec.output.clone(),
                log: save_log
                    .then(|| write_run_log(&spec, started.elapsed()).map_err(|e| format!("{e:#}"))),
            })
            .map_err(|e| format!("{e:#}"));
            let _ = sender.send(JobEvent::Done(result));
            repaint.request_repaint();
        });
    }

    /// Shows a run's stage and keeps its memory warning, updated once tiles are planned.
    fn show_progress(&mut self, progress: Progress) {
        let text = match progress {
            Progress::ReadingPolygons => "Reading protected-area polygons…".to_owned(),
            Progress::PolygonsRead { features, layers } => {
                let polygons = if features == 1 {
                    "1 protected-area feature".to_owned()
                } else {
                    format!("{features} protected-area features")
                };
                self.run_note = if layers > 1 {
                    format!(
                        " · {polygons}, from the first of {layers} layers{}",
                        self.run_note
                    )
                } else {
                    format!(" · {polygons}{}", self.run_note)
                };
                "Running analysis…".to_owned()
            }
            Progress::Planning => "Balancing tiles…".to_owned(),
            Progress::Planned { tiles, memory } => {
                self.progress = Some((0, tiles));
                self.run_note = if memory.exceeds_available() {
                    format!(" · Largest tile: {}", memory.summary())
                } else {
                    String::new()
                };
                self.tone = if memory.exceeds_available() {
                    Tone::Warning
                } else {
                    Tone::Busy
                };
                format!("Running tile 1 of {tiles}…")
            }
            Progress::Tiles { done, total } => {
                self.progress = Some((done, total));
                if done < total {
                    format!("Running tile {} of {total}…", done + 1)
                } else {
                    "Writing output…".to_owned()
                }
            }
        };
        self.status = format!("{text}{}", self.run_note);
    }

    /// Turns tiled processing on with the suggested layout.
    fn use_suggestion(&mut self) {
        if let Some(tiling) = self.suggestion {
            self.tiled = true;
            (self.tile_rows, self.tile_cols) = (tiling.rows, tiling.cols);
            self.set_status(
                Tone::Neutral,
                format!(
                    "Tiled processing on with {} × {} tiles · see Advanced",
                    tiling.rows, tiling.cols
                ),
            );
        }
    }

    /// Swaps the output file name for the current indicator's default when the field is
    /// empty or still holds one of the default names, keeping the chosen directory.
    /// A name the user typed is left alone.
    fn sync_output_name(&mut self) {
        let new_name = self.indicator.default_output_name();
        let current = self.output.trim();
        if current.is_empty() {
            self.output = new_name.to_owned();
            return;
        }
        let path = Path::new(current);
        let is_default = path
            .file_name()
            .and_then(|name| name.to_str())
            .is_some_and(|name| {
                Indicator::ALL
                    .iter()
                    .any(|indicator| indicator.default_output_name() == name)
            });
        if is_default {
            self.output = path.with_file_name(new_name).to_string_lossy().into_owned();
        }
    }

    /// The text of a single-path field; `None` for the future-climate list.
    fn path_mut(&mut self, field: PathField) -> Option<&mut String> {
        match field {
            PathField::Habitat => Some(&mut self.habitat),
            PathField::Resistance => Some(&mut self.resistance),
            PathField::ProtectedAreas => Some(&mut self.protected_areas),
            PathField::CurrentClimate => Some(&mut self.current_climate),
            PathField::FutureClimates => None,
            PathField::Output => Some(&mut self.output),
        }
    }

    /// Shows a file dialog for `field` from a worker thread: GeoTIFFs, and polygon files too
    /// for protected areas. On macOS a dialog shown inside the frame callback runs a nested
    /// event loop that re-enters winit, which aborts the app when the dialog is resized.
    fn browse(&mut self, ctx: &egui::Context, field: PathField) {
        if self.dialog.is_some() {
            return;
        }
        let mut dialog = rfd::FileDialog::new();
        if field == PathField::ProtectedAreas {
            let all: Vec<_> = GEOTIFF_EXTENSIONS
                .iter()
                .chain(&POLYGON_EXTENSIONS)
                .copied()
                .collect();
            dialog = dialog
                .add_filter("GeoTIFF or polygons", &all)
                .add_filter("GeoTIFF", &GEOTIFF_EXTENSIONS)
                .add_filter("Polygons", &POLYGON_EXTENSIONS);
        } else {
            dialog = dialog.add_filter("GeoTIFF", &GEOTIFF_EXTENSIONS);
        }
        if let Some(value) = self.path_mut(field)
            && let Some(directory) = Path::new(value.trim())
                .parent()
                .filter(|dir| !dir.as_os_str().is_empty() && dir.is_dir())
        {
            dialog = dialog.set_directory(directory);
        }
        let (sender, receiver) = mpsc::channel();
        let repaint = ctx.clone();
        std::thread::spawn(move || {
            let paths = match field {
                PathField::FutureClimates => dialog.pick_files().unwrap_or_default(),
                PathField::Output => dialog.save_file().into_iter().collect(),
                _ => dialog.pick_file().into_iter().collect(),
            };
            let _ = sender.send(paths);
            repaint.request_repaint();
        });
        self.dialog = Some((field, receiver));
    }

    fn poll_dialog(&mut self) {
        let Some((field, receiver)) = &self.dialog else {
            return;
        };
        let field = *field;
        let paths = match receiver.try_recv() {
            Ok(paths) => paths,
            Err(mpsc::TryRecvError::Disconnected) => Vec::new(),
            Err(mpsc::TryRecvError::Empty) => return,
        };
        self.dialog = None;
        self.set_paths(field, paths);
    }

    /// Fills `field` with the GeoTIFFs among files dropped on its box, or for protected areas
    /// with the GeoTIFFs and polygon files, such as the .shp among a shapefile's parts.
    fn drop_files(&mut self, field: PathField, paths: Vec<PathBuf>) {
        let polygons = field == PathField::ProtectedAreas;
        let accepted: Vec<_> = paths
            .into_iter()
            .filter(|path| is_geotiff(path) || (polygons && is_polygon_file(path)))
            .collect();
        if accepted.is_empty() {
            let message = if polygons {
                "Only GeoTIFF files or polygons (.shp, .gpkg or .geojson) can be dropped here"
            } else {
                "Only GeoTIFF files (.tif or .tiff) can be dropped here"
            };
            return self.set_status(Tone::Warning, message);
        }
        self.set_paths(field, accepted);
    }

    /// The band chosen for the habitat raster now in its field.
    fn chosen_band(&self) -> Option<usize> {
        self.band
            .as_ref()
            .filter(|(path, _)| path == self.habitat.trim())
            .map(|(_, band)| *band)
    }

    /// The habitat raster's bands, read again only when its path changes; `None` when it
    /// cannot be read.
    fn habitat_bands(&mut self) -> Option<&[Option<String>]> {
        let path = self.habitat.trim();
        if self.bands.as_ref().is_none_or(|(key, _)| key != path) {
            let bands = if path.is_empty() {
                Vec::new()
            } else {
                band_names(Path::new(path)).unwrap_or_default()
            };
            self.bands = Some((path.to_owned(), bands));
        }
        self.bands.as_ref().map(|(_, bands)| bands.as_slice())
    }

    /// Whether protected areas are given as polygons, whose coverage is not scaled.
    fn protected_areas_are_polygons(&self) -> bool {
        is_polygon_file(Path::new(self.protected_areas.trim()))
    }

    /// The first path fills a single-path field; new paths join the future-climate list.
    fn set_paths(&mut self, field: PathField, paths: Vec<PathBuf>) {
        if let Some(value) = self.path_mut(field) {
            if let Some(path) = paths.into_iter().next() {
                *value = path_text(&path);
            }
        } else {
            for path in paths {
                if !self
                    .future_climates
                    .iter()
                    .any(|scenario| scenario.path == path)
                {
                    self.future_climates.push(FutureClimate {
                        path,
                        selected: true,
                    });
                }
            }
        }
    }

    /// Applies the settings of the run log at `path`, from this app or the R or Python
    /// package. Inputs are filled only where their files exist; the output path and how the
    /// run was carried out, its threads and tiles, are left as they are.
    fn restore_log(&mut self, path: &Path) {
        let name = path.file_name().map_or_else(
            || path.display().to_string(),
            |n| n.to_string_lossy().into_owned(),
        );
        if self.running.is_some() {
            return self.set_status(
                Tone::Warning,
                format!("{name} can be restored once the analysis finishes"),
            );
        }
        let log = match read_run_log(path) {
            Ok(log) => log,
            Err(error) => {
                return self
                    .set_status(Tone::Error, format!("Could not restore {name}: {error:#}"));
            }
        };
        let mut notes = self.restore_settings(&log);
        let missing = self.restore_inputs(&log);
        if !missing.is_empty() {
            notes.push(format!("Not found, kept: {}", missing.join(", ")));
        }
        if !log.unsupported.is_empty() {
            notes.push(format!(
                "Not available here: {}",
                log.unsupported.join(", ")
            ));
        }
        let tone = if notes.is_empty() {
            Tone::Success
        } else {
            Tone::Warning
        };
        let text = std::iter::once(format!("Restored settings from {name}"))
            .chain(notes)
            .collect::<Vec<_>>()
            .join(" · ");
        self.set_status(tone, text);
    }

    /// Applies the log's parameters, returning notes on any the inputs cannot hold.
    fn restore_settings(&mut self, log: &RunLog) -> Vec<String> {
        let previous = self.indicator;
        self.indicator = log.indicator;
        if self.indicator != previous {
            self.sync_output_name();
        }
        match log.indicator {
            Indicator::ConnectedHabitat => self.habitat_output = log.habitat_output,
            Indicator::Parc => {
                self.pa_to_pa = log.pa_to_pa;
                self.protected_areas_scale = log.protected_areas_scale;
            }
            Indicator::Beri => {}
        }
        let lambdas: Vec<_> = log.lambdas_km.iter().map(f32::to_string).collect();
        self.lambdas = lambdas.join(", ");
        self.max_cost = log.max_cost;
        self.square_window = log.window_mode == connectivity_core::WindowMode::Square;
        // The legacy handling keeps the width and cost shown, for switching back to a mode
        self.crossing_mode = log.crossing.map(|crossing| crossing.mode);
        if let Some(crossing) = log.crossing {
            (self.crossing_width, self.crossing_cost) = (crossing.width, crossing.cost);
        }
        self.habitat_scale = log.habitat_scale;
        self.resistance_scale = log.resistance_scale;
        // The inputs clamp to what they offer, so a value beyond that is kept out and named
        let mut notes = Vec::new();
        match u32::try_from(log.levels.len()) {
            Ok(count) if count <= MAX_LEVELS => self.level_count = count,
            _ => notes.push(format!(
                "{} levels exceed the {MAX_LEVELS} offered, kept {}",
                log.levels.len(),
                self.level_count
            )),
        }
        if log.window_size <= MAX_WINDOW && log.outer_window <= MAX_OUTER_WINDOW {
            (self.window_size, self.outer_window) = (log.window_size, log.outer_window);
        } else {
            notes.push(format!(
                "Windows of {} and {} cells exceed the {MAX_WINDOW} and {MAX_OUTER_WINDOW} offered, kept {} and {}",
                log.window_size, log.outer_window, self.window_size, self.outer_window
            ));
        }
        notes
    }

    /// Fills the inputs the log's indicator uses with its files that exist, returning the
    /// names of those that do not. A log without resistance clears it, as its run used none.
    fn restore_inputs(&mut self, log: &RunLog) -> Vec<&'static str> {
        let mut missing = Vec::new();
        let mut fill = |field: &mut String, path: &Option<PathBuf>, name| match path {
            Some(path) if path.is_file() => *field = path_text(path),
            Some(_) => missing.push(name),
            None => {}
        };
        fill(&mut self.habitat, &log.habitat, "habitat condition");
        self.band = log.band.map(|band| (self.habitat.trim().to_owned(), band));
        if log.resistance.is_none() {
            self.resistance.clear();
        }
        fill(&mut self.resistance, &log.resistance, "resistance");
        if log.indicator == Indicator::Parc {
            fill(
                &mut self.protected_areas,
                &log.protected_areas,
                "protected areas",
            );
        }
        if log.indicator == Indicator::Beri {
            fill(
                &mut self.current_climate,
                &log.current_climate,
                "current climate",
            );
            // The scenarios are one input: replaced together, or kept when any is missing
            if log.future_climates.iter().all(|path| path.is_file()) {
                self.future_climates = log
                    .future_climates
                    .iter()
                    .map(|path| FutureClimate {
                        path: PathBuf::from(path_text(path)),
                        selected: true,
                    })
                    .collect();
            } else {
                missing.push("future climates");
            }
        }
        missing
    }

    fn poll_job(&mut self) {
        while let Some(receiver) = &self.running {
            let event = match receiver.try_recv() {
                Ok(event) => event,
                Err(mpsc::TryRecvError::Empty) => return,
                Err(mpsc::TryRecvError::Disconnected) => {
                    JobEvent::Done(Err("Analysis worker stopped unexpectedly".into()))
                }
            };
            let result = match event {
                JobEvent::Progress(progress) => {
                    self.show_progress(progress);
                    continue;
                }
                JobEvent::Done(result) => result,
            };
            match result {
                Ok(Finished {
                    output,
                    log,
                    mut warnings,
                }) => {
                    let mut done = format!("Completed · {}", output.display());
                    match log {
                        Some(Err(error)) => warnings.push(format!("Run log not saved: {error}")),
                        Some(Ok(_)) => done.push_str(" · Run log saved"),
                        None => {}
                    }
                    if warnings.is_empty() {
                        self.set_status(Tone::Success, done);
                    } else {
                        self.set_status(
                            Tone::Warning,
                            format!("{done} · {}", warnings.join(" · ")),
                        );
                    }
                }
                Err(error) => self.set_status(Tone::Error, format!("Analysis failed: {error}")),
            }
            self.running = None;
            self.started = None;
            self.progress = None;
        }
    }
}

/// The status advice for a run whose estimate exceeds free memory, with a tile layout that
/// would fit when one does and differs from the run's own.
fn memory_advice(spec: &RunSpec, check: &MemoryCheck) -> (String, Option<Tiling>) {
    let summary = check.summary();
    match suggest_tiling(spec) {
        Ok(Some((tiling, tiled))) if spec.tiling != Some(tiling) => (
            format!(
                "{summary} · {} × {} tiles would need {}",
                tiling.rows,
                tiling.cols,
                tiled.needed_text()
            ),
            Some(tiling),
        ),
        _ => (summary, None),
    }
}

const GEOTIFF_EXTENSIONS: [&str; 2] = ["tif", "tiff"];

fn is_geotiff(path: &Path) -> bool {
    path.extension()
        .and_then(|extension| extension.to_str())
        .is_some_and(|extension| {
            GEOTIFF_EXTENSIONS
                .iter()
                .any(|known| extension.eq_ignore_ascii_case(known))
        })
}

/// Kilometres rounded for display, as a low–high range when the two differ by more than 2%.
fn km_range((a, b): (f64, f64)) -> String {
    let (low, high) = (a.min(b), a.max(b));
    let one = |v: f64| {
        if high < 1.0 {
            format!("{v:.2}")
        } else if high < 10.0 {
            format!("{v:.1}")
        } else {
            format!("{v:.0}")
        }
    };
    if high - low <= high * 0.02 {
        format!("≈{}", one(high))
    } else {
        format!("≈{}–{}", one(low), one(high))
    }
}
