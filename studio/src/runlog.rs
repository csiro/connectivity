//! Run logs: a text record, beside each output, of the settings that produced it. The format
//! is shared with the connectivity R and Python packages and described in `docs/RUN_LOG.md`
//! of the connectivity repository.
//!
//! Format 2, written since the Python package 3.0 and Studio 0.2, always records the NoData
//! crossing. A format 1 log has no crossing keys and describes a run with the legacy handling,
//! then the only one, so it is restored as `"none"`, never as the newer strict default.

use crate::polygons::is_polygon_file;
use crate::spec::{HabitatOutput, Indicator, RunSpec};
use anyhow::{Context, Result, bail, ensure};
use connectivity_core::{Crossing, CrossingMode, WindowMode};
use std::fmt::{Display, Write as _};
use std::path::{Path, PathBuf};
use std::time::{Duration, SystemTime, UNIX_EPOCH};
use toml::{Table, Value};

/// The run log format this version writes, and the newest it reads.
pub const LOG_FORMAT: i64 = 2;

const INDICATORS: [(Indicator, &str); 3] = [
    (Indicator::ConnectedHabitat, "connected_habitat"),
    (Indicator::Parc, "parc"),
    (Indicator::Beri, "beri"),
];

/// Connected Habitat outputs by the names run logs and the command line give them.
pub const HABITAT_OUTPUTS: [(HabitatOutput, &str); 3] = [
    (HabitatOutput::Connectedness, "connectedness"),
    (
        HabitatOutput::ConditionTimesConnectedness,
        "condition_times_connectedness",
    ),
    (HabitatOutput::SquareRoot, "connected_habitat"),
];

/// Window modes by the names run logs and the command line give them.
pub const WINDOW_MODES: [(WindowMode, &str); 2] = [
    (WindowMode::Circular, "circular"),
    (WindowMode::Square, "square"),
];

/// NoData crossing modes by the names run logs and the command line give them; `None`, `"none"`,
/// is the legacy handling.
pub const NODATA_CROSSINGS: [(Option<CrossingMode>, &str); 3] = [
    (Some(CrossingMode::Strict), "strict"),
    (Some(CrossingMode::Landmass), "landmass"),
    (None, "none"),
];

/// The run log of `output`: its path with a `.toml` extension.
pub fn log_path(output: &Path) -> PathBuf {
    output.with_extension("toml")
}

/// Whether `path` names a run log, by its extension.
pub fn is_run_log(path: &Path) -> bool {
    path.extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("toml"))
}

/// Writes the log of a finished run of `spec`, which took `elapsed`, beside its output,
/// replacing an older one, and returns its path.
pub fn write_run_log(spec: &RunSpec, elapsed: Duration) -> Result<PathBuf> {
    let path = log_path(&spec.output);
    std::fs::write(&path, format_run_log(spec, SystemTime::now(), elapsed))
        .with_context(|| format!("Could not write {}", path.display()))?;
    Ok(path)
}

/// The run log of `spec`, written at `created` after a run of `elapsed`.
pub fn format_run_log(spec: &RunSpec, created: SystemTime, elapsed: Duration) -> String {
    let mut log = Writer(String::from("# Connectivity run log\n"));
    log.entry("format", LOG_FORMAT);
    log.entry(
        "software",
        quoted(concat!(
            "Eco-Connectivity Studio ",
            env!("CARGO_PKG_VERSION")
        )),
    );
    log.entry(
        "engine",
        quoted(concat!(
            "connectivity-core ",
            env!("CONNECTIVITY_CORE_VERSION")
        )),
    );
    log.entry("created", quoted(&utc_timestamp(created)));
    log.entry("elapsed_seconds", format!("{:.1}", elapsed.as_secs_f64()));

    log.table("parameters");
    log.entry("indicator", quoted(name(&INDICATORS, spec.indicator)));
    match spec.indicator {
        Indicator::ConnectedHabitat => log.entry(
            "habitat_output",
            quoted(name(&HABITAT_OUTPUTS, spec.habitat_output)),
        ),
        Indicator::Parc => log.entry("pa_to_pa", spec.pa_to_pa),
        Indicator::Beri => {}
    }
    log.entry("lambdas_km", array(&spec.lambdas_km));
    log.entry("levels", array(&spec.levels));
    log.entry("max_cost", spec.max_cost);
    log.entry("window_size", spec.window_size);
    log.entry("outer_window", spec.outer_window);
    log.entry("window_mode", quoted(name(&WINDOW_MODES, spec.window_mode)));
    // Always written, so a log of a legacy run is never restored with a newer default
    let mode = spec.crossing.map(|crossing| crossing.mode);
    log.entry("nodata_crossing", quoted(name(&NODATA_CROSSINGS, mode)));
    if let Some(crossing) = spec.crossing {
        log.entry("crossing_width_km", crossing.width);
        log.entry("crossing_cost", crossing.cost);
    }
    log.entry("condition_scale", spec.habitat_scale);
    if spec.indicator == Indicator::Parc {
        // Polygon coverage is a proportion already, so it is not scaled
        let polygons = spec.protected_areas.as_deref().is_some_and(is_polygon_file);
        let scale = if polygons {
            1.0
        } else {
            spec.protected_areas_scale
        };
        log.entry("protected_areas_scale", scale);
    }
    if spec.resistance.is_some() {
        log.entry("resistance_scale", spec.resistance_scale);
    }
    if let Some(band) = spec.band {
        log.entry("band", band);
    }

    log.table("inputs");
    log.entry("condition", path_text(&spec.habitat));
    if let Some(path) = &spec.resistance {
        log.entry("resistance", path_text(path));
    }
    if spec.indicator == Indicator::Parc
        && let Some(path) = &spec.protected_areas
    {
        log.entry("protected_areas", path_text(path));
    }
    if spec.indicator == Indicator::Beri {
        if let Some(path) = &spec.current_climate {
            log.entry("current_climate", path_text(path));
        }
        let futures: Vec<_> = spec.future_climates.iter().map(|p| path_text(p)).collect();
        log.entry("future_climates", array(&futures));
    }

    log.table("output");
    log.entry("file", path_text(&spec.output));

    if spec.threads.is_some() || spec.tiling.is_some() {
        log.table("execution");
        if let Some(threads) = spec.threads {
            log.entry("threads", threads);
        }
        if let Some(tiling) = spec.tiling {
            log.entry("tiles", array(&[tiling.rows, tiling.cols]));
        }
    }
    log.0
}

/// Settings read from a run log, by any interface that writes the format.
#[derive(Clone, Debug, PartialEq)]
pub struct RunLog {
    pub indicator: Indicator,
    pub habitat_output: HabitatOutput,
    pub pa_to_pa: bool,
    pub lambdas_km: Vec<f32>,
    pub levels: Vec<usize>,
    pub max_cost: f32,
    pub window_size: i32,
    pub outer_window: i32,
    pub window_mode: WindowMode,
    /// The NoData crossing; `None` for the legacy handling, as in every format 1 log.
    pub crossing: Option<Crossing>,
    pub habitat_scale: f32,
    pub protected_areas_scale: f32,
    pub resistance_scale: f32,
    /// The habitat raster's band, numbered from 1, when the run chose one.
    pub band: Option<usize>,
    pub habitat: Option<PathBuf>,
    pub resistance: Option<PathBuf>,
    pub protected_areas: Option<PathBuf>,
    pub current_climate: Option<PathBuf>,
    pub future_climates: Vec<PathBuf>,
    /// Settings of the log that the app cannot apply, such as a polygon mask.
    pub unsupported: Vec<&'static str>,
}

impl RunLog {
    /// A run of the log's settings and inputs, as the window restores them, writing `output`.
    /// Threads and tiles depend on the machine, so they are left to the caller. Fails when the
    /// log names no habitat condition raster.
    pub fn spec(&self, output: PathBuf) -> Result<RunSpec> {
        let habitat = self
            .habitat
            .clone()
            .context("The run log names no habitat condition raster")?;
        let parc = self.indicator == Indicator::Parc;
        let beri = self.indicator == Indicator::Beri;
        Ok(RunSpec {
            indicator: self.indicator,
            habitat,
            band: self.band,
            resistance: self.resistance.clone(),
            protected_areas: self.protected_areas.clone().filter(|_| parc),
            protected_areas_scale: self.protected_areas_scale,
            pa_to_pa: self.pa_to_pa && parc,
            current_climate: self.current_climate.clone().filter(|_| beri),
            future_climates: if beri {
                self.future_climates.clone()
            } else {
                Vec::new()
            },
            output,
            habitat_output: self.habitat_output,
            levels: self.levels.clone(),
            lambdas_km: self.lambdas_km.clone(),
            max_cost: self.max_cost,
            window_size: self.window_size,
            outer_window: self.outer_window,
            window_mode: self.window_mode,
            crossing: self.crossing,
            threads: None,
            habitat_scale: self.habitat_scale,
            resistance_scale: self.resistance_scale,
            tiling: None,
        })
    }
}

/// Reads the run log at `path`.
pub fn read_run_log(path: &Path) -> Result<RunLog> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("Could not read {}", path.display()))?;
    parse_run_log(&text)
}

/// Reads a run log's settings. Keys the format leaves out for a run take the values the
/// interfaces use without them; unknown keys and the `[execution]` table are ignored.
pub fn parse_run_log(text: &str) -> Result<RunLog> {
    let root: Table = text
        .parse()
        .map_err(|error| anyhow::anyhow!("Not a run log: {error}"))?;
    let format = root
        .get("format")
        .and_then(Value::as_integer)
        .context("Not a run log: it has no format number")?;
    ensure!(format >= 1, "Not a run log: format {format} is unknown");
    ensure!(
        format <= LOG_FORMAT,
        "The run log has format {format}, newer than the format {LOG_FORMAT} this version reads"
    );
    let parameters = Section::new(&root, "parameters", true)?;
    let inputs = Section::new(&root, "inputs", false)?;

    let indicator = parameters.named(&INDICATORS, "indicator")?;
    let lambdas_km = parameters
        .array("lambdas_km")?
        .iter()
        .map(|value| Ok(real(value, "lambdas_km")? as f32))
        .collect::<Result<Vec<_>>>()?;
    ensure!(
        !lambdas_km.is_empty() && lambdas_km.iter().all(|v| v.is_finite() && *v > 0.0),
        "lambdas_km must be positive kilometres"
    );
    let levels = parameters
        .array("levels")?
        .iter()
        .map(|value| usize::try_from(integer(value, "levels")?).context("levels must be positive"))
        .collect::<Result<Vec<_>>>()?;
    ensure!(
        levels.first() == Some(&1)
            && levels
                .windows(2)
                .all(|pair| pair[0].checked_mul(2) == Some(pair[1])),
        "levels must be continuous powers of two from 1"
    );
    let max_cost = real(parameters.required("max_cost")?, "max_cost")? as f32;
    ensure!(
        max_cost.is_finite() && max_cost >= 1.0,
        "max_cost must be finite and at least 1"
    );
    let window = |key| -> Result<i32> {
        let cells = integer(parameters.required(key)?, key)?;
        i32::try_from(cells)
            .ok()
            .filter(|cells| *cells > 0 && cells % 2 == 1)
            .with_context(|| format!("{key} must be a positive odd number of cells"))
    };
    let (window_size, outer_window) = (window("window_size")?, window("outer_window")?);
    ensure!(
        outer_window >= window_size,
        "outer_window must be at least window_size"
    );
    // R and Python leave a raster unscaled for a divisor of 0, as for 1
    let scale = |key| -> Result<f32> {
        let Some(value) = parameters.get(key) else {
            return Ok(1.0);
        };
        let scale = real(value, key)? as f32;
        ensure!(
            scale.is_finite() && scale >= 0.0,
            "{key} must be a positive number"
        );
        Ok(if scale == 0.0 { 1.0 } else { scale })
    };
    let path = |key| -> Result<Option<PathBuf>> {
        inputs
            .get(key)
            .map(|value| Ok(PathBuf::from(string(value, key)?)))
            .transpose()
    };

    let band = parameters
        .get("band")
        .map(|value| {
            usize::try_from(integer(value, "band")?)
                .ok()
                .filter(|band| *band > 0)
                .context("band must be numbered from 1")
        })
        .transpose()?;
    let crossing = match parameters.get("nodata_crossing") {
        // Format 1 knew only the legacy handling
        None if format < 2 => None,
        None => bail!("The run log has no nodata_crossing in [parameters]"),
        Some(_) => match parameters.named(&NODATA_CROSSINGS, "nodata_crossing")? {
            None => None,
            Some(mode) => {
                let width = real(
                    parameters.required("crossing_width_km")?,
                    "crossing_width_km",
                )? as f32;
                ensure!(
                    width.is_finite() && width >= 0.0,
                    "crossing_width_km must be finite and at least 0"
                );
                let cost = real(parameters.required("crossing_cost")?, "crossing_cost")? as f32;
                ensure!(
                    cost.is_finite() && cost >= 1.0,
                    "crossing_cost must be finite and at least 1"
                );
                Some(Crossing { mode, width, cost })
            }
        },
    };
    let mut unsupported = Vec::new();
    if inputs.get("polygon_mask").is_some() {
        unsupported.push("polygon mask");
    }
    Ok(RunLog {
        indicator,
        habitat_output: if parameters.get("habitat_output").is_some() {
            parameters.named(&HABITAT_OUTPUTS, "habitat_output")?
        } else {
            HabitatOutput::SquareRoot
        },
        pa_to_pa: parameters
            .get("pa_to_pa")
            .map(|value| value.as_bool().context("pa_to_pa must be true or false"))
            .transpose()?
            .unwrap_or(false),
        lambdas_km,
        levels,
        max_cost,
        window_size,
        outer_window,
        window_mode: parameters.named(&WINDOW_MODES, "window_mode")?,
        crossing,
        habitat_scale: scale("condition_scale")?,
        protected_areas_scale: scale("protected_areas_scale")?,
        resistance_scale: scale("resistance_scale")?,
        band,
        habitat: path("condition")?,
        resistance: path("resistance")?,
        protected_areas: path("protected_areas")?,
        current_climate: path("current_climate")?,
        future_climates: match inputs.get("future_climates") {
            Some(_) => inputs
                .array("future_climates")?
                .iter()
                .map(|value| Ok(PathBuf::from(string(value, "future_climates")?)))
                .collect::<Result<_>>()?,
            None => Vec::new(),
        },
        unsupported,
    })
}

/// Builds the log text, one `key = value` line at a time.
struct Writer(String);

impl Writer {
    fn entry(&mut self, key: &str, value: impl Display) {
        writeln!(self.0, "{key} = {value}").expect("writing to a String");
    }

    fn table(&mut self, name: &str) {
        write!(self.0, "\n[{name}]\n").expect("writing to a String");
    }
}

/// A TOML basic string, escaped as the format requires.
fn quoted(text: &str) -> String {
    let mut out = String::with_capacity(text.len() + 2);
    out.push('"');
    for c in text.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '"' => out.push_str("\\\""),
            '\t' => out.push_str("\\t"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\u{0}'..='\u{1f}' | '\u{7f}' => {
                write!(out, "\\u{:04X}", c as u32).expect("writing to a String");
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// `path` made absolute, without resolving symbolic links, as a TOML string.
fn path_text(path: &Path) -> String {
    let path = std::path::absolute(path).unwrap_or_else(|_| path.to_owned());
    quoted(&path.to_string_lossy())
}

/// A one-line TOML array. Display writes floats as their shortest round-trip text, without
/// an exponent or a decimal point for whole numbers, as the format requires.
fn array<T: Display>(items: &[T]) -> String {
    let items: Vec<_> = items.iter().map(ToString::to_string).collect();
    format!("[{}]", items.join(", "))
}

fn name<T: Copy + PartialEq>(names: &[(T, &'static str)], value: T) -> &'static str {
    names
        .iter()
        .find(|(candidate, _)| *candidate == value)
        .map(|(_, name)| *name)
        .expect("every value is named")
}

/// `time` as an RFC 3339 UTC timestamp to the second.
fn utc_timestamp(time: SystemTime) -> String {
    let seconds = time.duration_since(UNIX_EPOCH).map_or(0, |d| d.as_secs());
    let (days, rest) = (seconds / 86_400, seconds % 86_400);
    // The civil date of a day count from 1970-01-01, after Howard Hinnant's days_from_civil
    let z = days + 719_468;
    let era = z / 146_097;
    let day_of_era = z % 146_097;
    let year_of_era =
        (day_of_era - day_of_era / 1460 + day_of_era / 36_524 - day_of_era / 146_096) / 365;
    let day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    let shifted_month = (5 * day_of_year + 2) / 153;
    let day = day_of_year - (153 * shifted_month + 2) / 5 + 1;
    let month = if shifted_month < 10 {
        shifted_month + 3
    } else {
        shifted_month - 9
    };
    let year = year_of_era + era * 400 + u64::from(month <= 2);
    format!(
        "{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}Z",
        rest / 3600,
        rest / 60 % 60,
        rest % 60
    )
}

/// A table of the log, named in its error messages.
struct Section<'a> {
    name: &'static str,
    table: Option<&'a Table>,
}

impl<'a> Section<'a> {
    fn new(root: &'a Table, name: &'static str, required: bool) -> Result<Self> {
        let table = match root.get(name) {
            Some(Value::Table(table)) => Some(table),
            Some(_) => bail!("[{name}] in the run log is not a table"),
            None if required => bail!("The run log has no [{name}] table"),
            None => None,
        };
        Ok(Self { name, table })
    }

    fn get(&self, key: &str) -> Option<&'a Value> {
        self.table.and_then(|table| table.get(key))
    }

    fn required(&self, key: &str) -> Result<&'a Value> {
        self.get(key)
            .with_context(|| format!("The run log has no {key} in [{}]", self.name))
    }

    fn array(&self, key: &str) -> Result<&'a [Value]> {
        self.required(key)?
            .as_array()
            .map(Vec::as_slice)
            .with_context(|| format!("{key} must be an array"))
    }

    fn named<T: Copy>(&self, names: &[(T, &str)], key: &str) -> Result<T> {
        let text = string(self.required(key)?, key)?;
        names
            .iter()
            .find(|(_, name)| *name == text)
            .map(|(value, _)| *value)
            .with_context(|| {
                let known: Vec<_> = names
                    .iter()
                    .map(|(_, name)| format!("\"{name}\""))
                    .collect();
                format!("{key} must be one of {}, not \"{text}\"", known.join(", "))
            })
    }
}

fn real(value: &Value, key: &str) -> Result<f64> {
    match value {
        Value::Integer(v) => Ok(*v as f64),
        Value::Float(v) => Ok(*v),
        _ => bail!("{key} must be a number"),
    }
}

/// An integer, also accepted as a whole float.
fn integer(value: &Value, key: &str) -> Result<i64> {
    match value {
        Value::Integer(v) => Ok(*v),
        Value::Float(v) if v.fract() == 0.0 && v.abs() < 2f64.powi(53) => Ok(*v as i64),
        _ => bail!("{key} must be a whole number"),
    }
}

fn string<'a>(value: &'a Value, key: &str) -> Result<&'a str> {
    value
        .as_str()
        .with_context(|| format!("{key} must be a string"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spec::{DEFAULT_CROSSING, Tiling};

    fn at(seconds: u64) -> SystemTime {
        UNIX_EPOCH + Duration::from_secs(seconds)
    }

    #[test]
    fn logs_sit_beside_their_output_as_toml() {
        assert_eq!(
            log_path(Path::new("maps/connected_habitat.tif")),
            Path::new("maps/connected_habitat.toml")
        );
        assert_eq!(
            log_path(Path::new("beri.v2.TIFF")),
            Path::new("beri.v2.toml")
        );
        assert!(is_run_log(Path::new("maps/parc.TOML")));
        assert!(!is_run_log(Path::new("maps/parc.log")));
        assert!(!is_run_log(Path::new("maps/parc.tif")));
    }

    #[test]
    fn timestamps_are_utc_civil_dates() {
        assert_eq!(utc_timestamp(at(0)), "1970-01-01T00:00:00Z");
        assert_eq!(utc_timestamp(at(951_868_800)), "2000-03-01T00:00:00Z");
        assert_eq!(utc_timestamp(at(1_709_251_199)), "2024-02-29T23:59:59Z");
        assert_eq!(utc_timestamp(at(1_794_366_855)), "2026-11-11T03:14:15Z");
    }

    #[test]
    fn strings_are_escaped_as_toml() {
        let text = "C:\\maps\\\"x\"\t\u{1}é";
        assert_eq!(quoted(text), r#""C:\\maps\\\"x\"\t\u0001é""#);
        let parsed: Table = format!("key = {}", quoted(text)).parse().unwrap();
        assert_eq!(parsed["key"].as_str(), Some(text));
    }

    // The example of `docs/RUN_LOG.md`, written by the Python package 3.0; Studio adds its tiles
    #[cfg(unix)]
    #[test]
    fn writes_the_documented_example() {
        let spec = RunSpec {
            habitat: "/data/tasmania/site_condition.tif".into(),
            resistance: Some("/data/tasmania/resistance.tif".into()),
            resistance_scale: 100.0,
            output: "/data/results/connected_habitat.tif".into(),
            window_size: 5,
            threads: Some(8),
            tiling: Some(Tiling { rows: 2, cols: 2 }),
            ..RunSpec::default()
        };
        let log = format_run_log(&spec, at(1_794_366_855), Duration::from_millis(42_480));
        let expected = format!(
            r#"# Connectivity run log
format = 2
software = "Eco-Connectivity Studio {}"
engine = "connectivity-core {}"
created = "2026-11-11T03:14:15Z"
elapsed_seconds = 42.5

[parameters]
indicator = "connected_habitat"
habitat_output = "connected_habitat"
lambdas_km = [2, 20, 200]
levels = [1, 2, 4, 8, 16, 32]
max_cost = 2
window_size = 5
outer_window = 9
window_mode = "circular"
nodata_crossing = "strict"
crossing_width_km = 1
crossing_cost = 4
condition_scale = 1
resistance_scale = 100

[inputs]
condition = "/data/tasmania/site_condition.tif"
resistance = "/data/tasmania/resistance.tif"

[output]
file = "/data/results/connected_habitat.tif"

[execution]
threads = 8
tiles = [2, 2]
"#,
            env!("CARGO_PKG_VERSION"),
            env!("CONNECTIVITY_CORE_VERSION")
        );
        assert_eq!(log, expected);
    }

    #[test]
    fn written_logs_read_back() {
        let base = RunSpec {
            habitat: "habitat.tif".into(),
            output: "out dir/result.tif".into(),
            lambdas_km: vec![0.5, 2.5, 1000.0],
            levels: vec![1, 2, 4, 8],
            max_cost: 3.5,
            window_size: 7,
            outer_window: 11,
            window_mode: WindowMode::Square,
            habitat_scale: 255.0,
            ..RunSpec::default()
        };
        let parc = RunSpec {
            indicator: Indicator::Parc,
            protected_areas: Some("pa.tif".into()),
            protected_areas_scale: 100.0,
            pa_to_pa: true,
            ..base.clone()
        };
        let beri = RunSpec {
            indicator: Indicator::Beri,
            current_climate: Some("current.tif".into()),
            future_climates: vec!["a \"b\".tif".into(), "c.tif".into()],
            resistance: Some("resistance.tif".into()),
            resistance_scale: 0.5,
            ..base.clone()
        };
        let habitat = RunSpec {
            habitat_output: HabitatOutput::Connectedness,
            ..base
        };
        for spec in [habitat, parc, beri] {
            let log = parse_run_log(&format_run_log(&spec, at(0), Duration::ZERO)).unwrap();
            let absolute = |path: &Path| std::path::absolute(path).unwrap();
            assert_eq!(log.indicator, spec.indicator);
            assert_eq!(log.lambdas_km, spec.lambdas_km);
            assert_eq!(log.levels, spec.levels);
            assert_eq!(
                (log.max_cost, log.window_size, log.outer_window),
                (spec.max_cost, spec.window_size, spec.outer_window)
            );
            assert_eq!(log.window_mode, spec.window_mode);
            assert_eq!(log.crossing, spec.crossing);
            assert_eq!(log.habitat_scale, spec.habitat_scale);
            assert_eq!(log.habitat, Some(absolute(&spec.habitat)));
            assert_eq!(log.resistance, spec.resistance.as_deref().map(absolute));
            assert!(log.unsupported.is_empty());
            match spec.indicator {
                Indicator::ConnectedHabitat => {
                    assert_eq!(log.habitat_output, spec.habitat_output);
                }
                Indicator::Parc => {
                    assert!(log.pa_to_pa);
                    assert_eq!(log.protected_areas_scale, 100.0);
                    assert_eq!(log.protected_areas, Some(absolute(Path::new("pa.tif"))));
                }
                Indicator::Beri => {
                    assert_eq!(log.resistance_scale, 0.5);
                    assert_eq!(
                        log.current_climate,
                        Some(absolute(Path::new("current.tif")))
                    );
                    let futures: Vec<_> =
                        spec.future_climates.iter().map(|p| absolute(p)).collect();
                    assert_eq!(log.future_climates, futures);
                }
            }
        }
    }

    #[test]
    fn nodata_crossing_is_logged_and_restored() {
        let spec = |crossing| RunSpec {
            habitat: "h.tif".into(),
            output: "o.tif".into(),
            crossing,
            ..RunSpec::default()
        };
        let landmass = Crossing {
            mode: CrossingMode::Landmass,
            width: 0.25,
            cost: 1.5,
        };
        let text = format_run_log(&spec(Some(landmass)), at(0), Duration::ZERO);
        assert!(
            text.contains(
                "window_mode = \"circular\"\nnodata_crossing = \"landmass\"\n\
                 crossing_width_km = 0.25\ncrossing_cost = 1.5\ncondition_scale = 1\n"
            ),
            "{text}"
        );
        let log = parse_run_log(&text).unwrap();
        assert_eq!(log.crossing, Some(landmass));
        assert_eq!(
            log.spec("again.tif".into()).unwrap().crossing,
            Some(landmass)
        );
        // The legacy handling is written as "none", without width and cost
        let legacy = format_run_log(&spec(None), at(0), Duration::ZERO);
        assert!(
            legacy.contains("nodata_crossing = \"none\"\ncondition_scale"),
            "{legacy}"
        );
        assert!(!legacy.contains("crossing_width_km") && !legacy.contains("crossing_cost"));
        assert_eq!(parse_run_log(&legacy).unwrap().crossing, None);

        let error = |text: &str| parse_run_log(text).unwrap_err().to_string();
        let strict = format_run_log(&spec(Some(DEFAULT_CROSSING)), at(0), Duration::ZERO);
        assert!(
            error(&strict.replace("\"strict\"", "\"bridges\""))
                .contains("\"strict\", \"landmass\", \"none\"")
        );
        assert!(
            error(&strict.replace("crossing_width_km = 1\n", "")).contains("no crossing_width_km")
        );
        assert!(
            error(&strict.replace("crossing_width_km = 1", "crossing_width_km = -1"))
                .contains("at least 0")
        );
        assert!(
            error(&strict.replace("crossing_cost = 4", "crossing_cost = 0.5"))
                .contains("at least 1")
        );
        assert!(
            error(&strict.replace("crossing_cost = 4", "crossing_cost = nan"))
                .contains("at least 1")
        );
        // Format 2 always records the crossing; format 1 knew only the legacy handling
        let unrecorded = strict
            .lines()
            .filter(|line| !line.starts_with("nodata_crossing") && !line.starts_with("crossing_"))
            .collect::<Vec<_>>()
            .join("\n");
        assert!(error(&unrecorded).contains("no nodata_crossing"));
        let format1 = unrecorded.replace("format = 2", "format = 1");
        assert_eq!(parse_run_log(&format1).unwrap().crossing, None);
    }

    #[test]
    fn a_chosen_band_is_logged_and_restored() {
        let spec = RunSpec {
            habitat: "series.tif".into(),
            band: Some(4),
            resistance: Some("r.tif".into()),
            output: "c.tif".into(),
            ..RunSpec::default()
        };
        let text = format_run_log(&spec, at(0), Duration::ZERO);
        assert!(text.contains("resistance_scale = 1\nband = 4\n"), "{text}");
        let log = parse_run_log(&text).unwrap();
        assert_eq!(log.band, Some(4));
        assert!(log.unsupported.is_empty());
        assert_eq!(log.spec("again.tif".into()).unwrap().band, Some(4));
        let without = format_run_log(&RunSpec { band: None, ..spec }, at(0), Duration::ZERO);
        assert!(!without.contains("band ="));
        assert_eq!(parse_run_log(&without).unwrap().band, None);
        let zero = text.replace("band = 4", "band = 0");
        assert!(
            parse_run_log(&zero)
                .unwrap_err()
                .to_string()
                .contains("numbered from 1")
        );
    }

    #[test]
    fn polygon_protected_areas_are_logged_unscaled() {
        let spec = RunSpec {
            indicator: Indicator::Parc,
            habitat: "habitat.tif".into(),
            protected_areas: Some("reserves.gpkg".into()),
            protected_areas_scale: 100.0,
            output: "parc.tif".into(),
            ..RunSpec::default()
        };
        let text = format_run_log(&spec, at(0), Duration::ZERO);
        assert!(text.contains("\nprotected_areas_scale = 1\n"), "{text}");
        let log = parse_run_log(&text).unwrap();
        assert_eq!(log.protected_areas_scale, 1.0);
        assert_eq!(
            log.protected_areas,
            Some(std::path::absolute("reserves.gpkg").unwrap())
        );
    }

    #[test]
    fn reads_package_logs() {
        let log = parse_run_log(
            r#"# Connectivity run log
format = 1
software = "connectivity R package 0.1.0.9000"
created = "2026-11-11T03:14:15Z"

[parameters]
indicator = "parc"
pa_to_pa = false
lambdas_km = [2, 20.5, 200]
levels = [1, 2, 4]
max_cost = 2.0
window_size = 5
outer_window = 9.0
window_mode = "square"
condition_scale = 0
protected_areas_scale = 100
band = 3
closed_border = true
something_new = "ignored"

[inputs]
condition = "<in memory>"
protected_areas = "C:\\data\\pa.tif"
polygon_mask = "/data/area.gpkg"

[execution]
threads = 4
"#,
        )
        .unwrap();
        assert_eq!(log.indicator, Indicator::Parc);
        assert_eq!(log.lambdas_km, vec![2.0, 20.5, 200.0]);
        assert_eq!(log.outer_window, 9);
        assert_eq!(log.window_mode, WindowMode::Square);
        assert_eq!((log.habitat_scale, log.protected_areas_scale), (1.0, 100.0));
        assert_eq!(log.habitat, Some(PathBuf::from("<in memory>")));
        assert_eq!(log.protected_areas, Some(PathBuf::from("C:\\data\\pa.tif")));
        assert_eq!(log.resistance, None);
        assert_eq!(log.band, Some(3));
        assert_eq!(log.unsupported, vec!["polygon mask"]);
    }

    #[test]
    fn refuses_other_files() {
        let error = |text: &str| parse_run_log(text).unwrap_err().to_string();
        assert!(error("2026-11-11 run finished").starts_with("Not a run log"));
        assert!(error("[parameters]\nindicator = \"parc\"").contains("no format number"));
        assert!(error("format = 3\n[parameters]").contains("newer"));
        assert!(error("format = 1\n[parameters]\nindicator = \"parc\"").contains("lambdas_km"));
        let bad_levels = "format = 1\n[parameters]\nindicator = \"beri\"\nlambdas_km = [2]\n\
                          levels = [2, 4]\nmax_cost = 2\nwindow_size = 3\nouter_window = 9\n\
                          window_mode = \"circular\"";
        assert!(error(bad_levels).contains("powers of two"));
        let minimal = bad_levels.replace("[2, 4]", "[1, 2]");
        assert!(parse_run_log(&minimal).is_ok());
        let bad_indicator = minimal.replace("\"beri\"", "\"cost\"");
        assert!(error(&bad_indicator).contains("indicator must be one of"));
    }
}
