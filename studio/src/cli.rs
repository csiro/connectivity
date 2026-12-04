//! The command line of headless runs: an indicator's input and output files, or a run log to
//! repeat, with options for the settings the window's Analysis and Advanced tabs hold.

use connectivity_core::{Crossing, CrossingMode, WindowMode};
use eco_connectivity_studio::{
    DEFAULT_CROSSING, HABITAT_OUTPUTS, HabitatOutput, Indicator, NODATA_CROSSINGS,
    POLYGON_EXTENSIONS, RunSpec, Tiling, WINDOW_MODES, read_run_log,
};
use std::collections::HashSet;
use std::ffi::{OsStr, OsString};
use std::path::PathBuf;

/// The most resolution levels, as the window offers: the core keys levels by `i32`.
const MAX_LEVELS: u32 = i32::BITS - 1;

/// What the command line asks for.
#[derive(Debug, PartialEq)]
pub enum Command {
    /// A headless run, with warnings about settings of its run log that it leaves out.
    Run {
        spec: Box<RunSpec>,
        notes: Vec<String>,
    },
    /// The usage text.
    Help,
}

/// The commands, by what their files name.
#[derive(Clone, Copy, PartialEq)]
enum Mode {
    ConnectedHabitat,
    Parc,
    Beri,
    Log,
}

/// Settings given as options, applied over the defaults or a run log's.
#[derive(Default)]
struct Options {
    band: Option<usize>,
    levels: Option<Vec<usize>>,
    lambdas_km: Option<Vec<f32>>,
    max_cost: Option<f32>,
    window_size: Option<i32>,
    outer_window: Option<i32>,
    window_mode: Option<WindowMode>,
    /// `Some(None)` asks for the legacy handling.
    nodata_crossing: Option<Option<CrossingMode>>,
    crossing_width: Option<f32>,
    crossing_cost: Option<f32>,
    habitat_output: Option<HabitatOutput>,
    resistance: Option<PathBuf>,
    pa_to_pa: bool,
    habitat_scale: Option<f32>,
    resistance_scale: Option<f32>,
    protected_areas_scale: Option<f32>,
    threads: Option<usize>,
    tiling: Option<Tiling>,
}

/// The usage text, with the defaults of [`RunSpec::default`].
pub fn usage() -> String {
    fn name_of<T: PartialEq>(table: &[(T, &'static str)], value: T) -> &'static str {
        table
            .iter()
            .find(|(candidate, _)| *candidate == value)
            .map_or("", |(_, name)| *name)
    }
    let defaults = RunSpec::default();
    let window_modes: Vec<_> = WINDOW_MODES.iter().map(|(_, name)| *name).collect();
    let outputs: Vec<_> = HABITAT_OUTPUTS.iter().map(|(_, name)| *name).collect();
    let lambdas: Vec<_> = defaults.lambdas_km.iter().map(f32::to_string).collect();
    let polygons: Vec<_> = POLYGON_EXTENSIONS.iter().map(|e| format!(".{e}")).collect();
    let crossings: Vec<_> = NODATA_CROSSINGS.iter().map(|(_, name)| *name).collect();
    let crossing = defaults.crossing.unwrap_or(DEFAULT_CROSSING);
    format!(
        "Eco-Connectivity Studio: Connected Habitat, PARC-connectedness and BERI for GeoTIFF rasters.
Without arguments, it opens its window.

Usage:
  eco-connectivity-studio --cli <habitat.tif> <output.tif>
  eco-connectivity-studio --parc <habitat.tif> <protected-areas> <output.tif>
  eco-connectivity-studio --beri <habitat.tif> <current.tif> [future.tif ...] <output.tif>
  eco-connectivity-studio --log <run.toml> <output.tif>

--cli computes Connected Habitat, --parc PARC-connectedness and --beri BERI.
The protected areas of --parc are a GeoTIFF of proportions or a polygon file
({polygons}).
--log repeats the run a run log records, with its inputs and settings; options
given with it replace the log's. Options may come before or after the files.

Options:
  --band <n>                Band of a multi-band habitat raster, numbered from 1;
                            protected areas and resistance must have one band
  --levels <n | 1,2,4,…>    Resolution levels: how many, or the levels [default: {levels}]
  --lambdas <km,…>          Dispersal scales in kilometres [default: {lambdas}]
  --max-cost <cost>         Maximum traversal cost, at least 1 [default: {max_cost}]
  --window <cells>          Local window, an odd number of cells [default: {window}]
  --outer-window <cells>    Outer window, odd, at least the local window [default: {outer}]
  --window-mode <mode>      {window_modes} [default: {window_mode}]
  --nodata-crossing <mode>  How paths cross NoData gaps: {crossings}
                            [default: {crossing_mode}]; none is the legacy handling
                            of Eco-Connectivity 0.1 and the Python package 2.x
  --crossing-width <km>     Widest NoData gap crossed, at least 0 [default: {crossing_width}]
  --crossing-cost <x>       Cost of crossed NoData per unit distance relative to
                            intact land, at least 1 [default: {crossing_cost}]
  --resistance <file.tif>   Resistance raster; without one, condition sets movement cost
  --habitat-output <name>   Output of --cli [default: {output}], one of
                            {outputs}
  --pa-to-pa                For --parc, count only protected destinations
  --habitat-scale <x>       Divide habitat condition values by x [default: {habitat_scale}]
  --resistance-scale <x>    Divide resistance values by x [default: {resistance_scale}]
  --pa-scale <x>            For --parc, divide protected-area raster values by x
                            [default: {pa_scale}]
  --threads <n>             CPU threads [default: all]
  --tiles <rows>x<cols>     Compute balanced tiles one at a time, to bound memory
  -h, --help                Show this help",
        polygons = polygons.join(", "),
        levels = defaults.levels.len(),
        lambdas = lambdas.join(","),
        max_cost = defaults.max_cost,
        window = defaults.window_size,
        outer = defaults.outer_window,
        window_modes = window_modes.join(" or "),
        window_mode = name_of(&WINDOW_MODES, defaults.window_mode),
        crossings = crossings.join(", "),
        crossing_mode = name_of(&NODATA_CROSSINGS, defaults.crossing.map(|c| c.mode)),
        crossing_width = crossing.width,
        crossing_cost = crossing.cost,
        outputs = outputs.join(", "),
        output = name_of(&HABITAT_OUTPUTS, defaults.habitat_output),
        habitat_scale = defaults.habitat_scale,
        resistance_scale = defaults.resistance_scale,
        pa_scale = defaults.protected_areas_scale,
    )
}

/// Reads the arguments that follow the program's name.
pub fn parse(args: &[OsString]) -> Result<Command, String> {
    let mut mode = None;
    let mut files = Vec::new();
    let mut options = Options::default();
    let mut seen = HashSet::new();
    let mut only_files = false;
    let mut args = args.iter();
    while let Some(arg) = args.next() {
        let Some(text) = arg
            .to_str()
            .filter(|text| !only_files && text.starts_with('-') && text.len() > 1)
        else {
            files.push(PathBuf::from(arg));
            continue;
        };
        if text == "--" {
            only_files = true;
            continue;
        }
        let (name, inline) = match text.split_once('=') {
            Some((name, value)) => (name, Some(value)),
            None => (text, None),
        };
        if matches!(name, "-h" | "--help") {
            return Ok(Command::Help);
        }
        let command = match name {
            "--cli" => Some(Mode::ConnectedHabitat),
            "--parc" => Some(Mode::Parc),
            "--beri" => Some(Mode::Beri),
            "--log" => Some(Mode::Log),
            _ => None,
        };
        let flag = command.is_some() || name == "--pa-to-pa";
        if flag && inline.is_some() {
            return Err(format!("{name} takes no value"));
        }
        if let Some(command) = command {
            if mode.replace(command).is_some() {
                return Err("Give only one of --cli, --parc, --beri and --log".into());
            }
            continue;
        }
        if !seen.insert(name.to_owned()) {
            return Err(format!("{name} is given twice"));
        }
        if name == "--pa-to-pa" {
            options.pa_to_pa = true;
            continue;
        }
        let value: OsString = match inline {
            Some(value) => value.into(),
            None => args
                .next()
                .filter(|value| !value.to_string_lossy().starts_with("--"))
                .cloned()
                .ok_or_else(|| format!("{name} needs a value"))?,
        };
        options.set(name, &value)?;
    }

    let Some(mode) = mode else {
        return Err("Choose --cli, --parc, --beri or --log".into());
    };
    let defaults = RunSpec::default();
    let mut notes = Vec::new();
    let mut spec = match (mode, files.as_slice()) {
        (Mode::ConnectedHabitat, [habitat, output]) => RunSpec {
            habitat: habitat.clone(),
            output: output.clone(),
            ..defaults
        },
        (Mode::Parc, [habitat, protected_areas, output]) => RunSpec {
            indicator: Indicator::Parc,
            habitat: habitat.clone(),
            protected_areas: Some(protected_areas.clone()),
            output: output.clone(),
            ..defaults
        },
        (Mode::Beri, [habitat, current, futures @ .., output]) => RunSpec {
            indicator: Indicator::Beri,
            habitat: habitat.clone(),
            current_climate: Some(current.clone()),
            future_climates: futures.to_vec(),
            output: output.clone(),
            ..defaults
        },
        (Mode::Log, [log, output]) => {
            let log = read_run_log(log).map_err(|e| format!("{e:#}"))?;
            notes.extend(log.unsupported.iter().map(|setting| {
                format!("the run log's {setting} is not supported, so the run goes without it")
            }));
            log.spec(output.clone()).map_err(|e| format!("{e:#}"))?
        }
        (mode, files) => {
            let expected = match mode {
                Mode::ConnectedHabitat => "--cli takes <habitat.tif> <output.tif>",
                Mode::Parc => "--parc takes <habitat.tif> <protected-areas> <output.tif>",
                Mode::Beri => {
                    "--beri takes <habitat.tif> <current.tif> [future.tif ...] <output.tif>"
                }
                Mode::Log => "--log takes <run.toml> <output.tif>",
            };
            let given = match files.len() {
                1 => "1 file was".to_owned(),
                count => format!("{count} files were"),
            };
            return Err(format!("{expected}, but {given} given"));
        }
    };
    options.apply(&mut spec)?;
    Ok(Command::Run {
        spec: Box::new(spec),
        notes,
    })
}

impl Options {
    /// Reads the value of option `name`.
    fn set(&mut self, name: &str, value: &OsStr) -> Result<(), String> {
        if name == "--resistance" {
            self.resistance = Some(PathBuf::from(value));
            return Ok(());
        }
        let text = value
            .to_str()
            .ok_or_else(|| format!("{name} needs a value in plain text"))?
            .trim();
        match name {
            "--band" => {
                let band: usize = number(name, text)?;
                if band == 0 {
                    return Err("--band is numbered from 1".into());
                }
                self.band = Some(band);
            }
            "--levels" => self.levels = Some(levels(text)?),
            "--lambdas" => self.lambdas_km = Some(list(name, text)?),
            "--max-cost" => self.max_cost = Some(number(name, text)?),
            "--window" => self.window_size = Some(number(name, text)?),
            "--outer-window" => self.outer_window = Some(number(name, text)?),
            "--window-mode" => self.window_mode = Some(named(name, &WINDOW_MODES, text)?),
            "--nodata-crossing" => {
                self.nodata_crossing = Some(named(name, &NODATA_CROSSINGS, text)?);
            }
            "--crossing-width" => self.crossing_width = Some(number(name, text)?),
            "--crossing-cost" => self.crossing_cost = Some(number(name, text)?),
            "--habitat-output" => self.habitat_output = Some(named(name, &HABITAT_OUTPUTS, text)?),
            "--habitat-scale" => self.habitat_scale = Some(number(name, text)?),
            "--resistance-scale" => self.resistance_scale = Some(number(name, text)?),
            "--pa-scale" => self.protected_areas_scale = Some(number(name, text)?),
            "--threads" => self.threads = Some(number(name, text)?),
            "--tiles" => {
                let tiling = tiles(text).ok_or_else(|| {
                    format!("--tiles needs a layout such as 3x4, 3 rows of 4 tiles, not \"{text}\"")
                })?;
                self.tiling = Some(tiling);
            }
            _ => return Err(format!("Unknown option {name}")),
        }
        Ok(())
    }

    /// Sets the options given in `spec`, refusing those its indicator does not use.
    fn apply(self, spec: &mut RunSpec) -> Result<(), String> {
        if spec.indicator != Indicator::Parc {
            if self.pa_to_pa {
                return Err("--pa-to-pa is for PARC only".into());
            }
            if self.protected_areas_scale.is_some() {
                return Err("--pa-scale is for PARC only".into());
            }
        }
        if spec.indicator != Indicator::ConnectedHabitat && self.habitat_output.is_some() {
            return Err("--habitat-output is for Connected Habitat only".into());
        }
        fn replace<T>(target: &mut T, value: Option<T>) {
            if let Some(value) = value {
                *target = value;
            }
        }
        if self.band.is_some() {
            spec.band = self.band;
        }
        replace(&mut spec.levels, self.levels);
        replace(&mut spec.lambdas_km, self.lambdas_km);
        replace(&mut spec.max_cost, self.max_cost);
        replace(&mut spec.window_size, self.window_size);
        replace(&mut spec.outer_window, self.outer_window);
        replace(&mut spec.window_mode, self.window_mode);
        // A mode keeps the width and cost of the log, or the defaults after a legacy log
        if let Some(mode) = self.nodata_crossing {
            let base = spec.crossing.unwrap_or(DEFAULT_CROSSING);
            spec.crossing = mode.map(|mode| Crossing { mode, ..base });
        }
        if self.crossing_width.is_some() || self.crossing_cost.is_some() {
            let Some(crossing) = &mut spec.crossing else {
                let name = if self.crossing_width.is_some() {
                    "--crossing-width"
                } else {
                    "--crossing-cost"
                };
                return Err(format!(
                    "{name} has no effect without a NoData crossing mode; add --nodata-crossing strict or landmass"
                ));
            };
            replace(&mut crossing.width, self.crossing_width);
            replace(&mut crossing.cost, self.crossing_cost);
        }
        replace(&mut spec.habitat_output, self.habitat_output);
        replace(&mut spec.habitat_scale, self.habitat_scale);
        replace(&mut spec.resistance_scale, self.resistance_scale);
        replace(&mut spec.protected_areas_scale, self.protected_areas_scale);
        spec.pa_to_pa |= self.pa_to_pa;
        if self.resistance.is_some() {
            spec.resistance = self.resistance;
        }
        if self.threads.is_some() {
            spec.threads = self.threads;
        }
        if self.tiling.is_some() {
            spec.tiling = self.tiling;
        }
        Ok(())
    }
}

/// Levels as a count, `6` for 1 to 32, or as the levels themselves, `1,2,4`. The run checks
/// that listed levels are continuous powers of two.
fn levels(text: &str) -> Result<Vec<usize>, String> {
    if text.contains(',') {
        return list("--levels", text);
    }
    let count: u32 = number("--levels", text)?;
    if !(1..=MAX_LEVELS).contains(&count) {
        return Err(format!(
            "--levels needs 1 to {MAX_LEVELS} levels, or the levels themselves such as 1,2,4"
        ));
    }
    Ok((0..count).map(|i| 1 << i).collect())
}

/// A layout such as `3x4`: 3 rows of 4 tiles.
fn tiles(text: &str) -> Option<Tiling> {
    let (rows, cols) = text.split_once(['x', 'X', '×'])?;
    let tiling = Tiling {
        rows: rows.trim().parse().ok()?,
        cols: cols.trim().parse().ok()?,
    };
    (tiling.rows > 0 && tiling.cols > 0).then_some(tiling)
}

fn number<T: std::str::FromStr>(name: &str, text: &str) -> Result<T, String> {
    text.parse()
        .map_err(|_| format!("{name} needs a number, not \"{text}\""))
}

fn list<T: std::str::FromStr>(name: &str, text: &str) -> Result<Vec<T>, String> {
    text.split(',')
        .map(|item| item.trim().parse())
        .collect::<Result<_, _>>()
        .map_err(|_| format!("{name} needs comma-separated numbers, not \"{text}\""))
}

fn named<T: Copy>(name: &str, table: &[(T, &str)], text: &str) -> Result<T, String> {
    table
        .iter()
        .find(|(_, candidate)| *candidate == text)
        .map(|(value, _)| *value)
        .ok_or_else(|| {
            let names: Vec<_> = table.iter().map(|(_, name)| *name).collect();
            format!("{name} must be one of {}, not \"{text}\"", names.join(", "))
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use eco_connectivity_studio::format_run_log;
    use std::path::{Path, absolute};
    use std::time::{Duration, UNIX_EPOCH};

    fn args(text: &str) -> Vec<OsString> {
        text.split_whitespace().map(OsString::from).collect()
    }

    fn spec(text: &str) -> RunSpec {
        match parse(&args(text)) {
            Ok(Command::Run { spec, notes }) => {
                assert!(notes.is_empty(), "{notes:?}");
                *spec
            }
            other => panic!("{text}: {other:?}"),
        }
    }

    fn error(text: &str) -> String {
        parse(&args(text)).unwrap_err()
    }

    #[test]
    fn commands_take_their_files_with_default_settings() {
        assert_eq!(
            spec("--cli h.tif o.tif"),
            RunSpec {
                habitat: "h.tif".into(),
                output: "o.tif".into(),
                ..RunSpec::default()
            }
        );
        assert_eq!(
            spec("--parc h.tif reserves.gpkg o.tif"),
            RunSpec {
                indicator: Indicator::Parc,
                habitat: "h.tif".into(),
                protected_areas: Some("reserves.gpkg".into()),
                output: "o.tif".into(),
                ..RunSpec::default()
            }
        );
        let beri = spec("--beri h.tif now.tif a.tif b.tif o.tif");
        assert_eq!(beri.current_climate, Some("now.tif".into()));
        assert_eq!(
            beri.future_climates,
            [PathBuf::from("a.tif"), "b.tif".into()]
        );
        assert_eq!(beri.output, Path::new("o.tif"));
        assert!(
            spec("--beri h.tif now.tif o.tif")
                .future_climates
                .is_empty()
        );
    }

    #[test]
    fn options_set_settings_before_or_after_the_files() {
        let given = spec(
            "--levels 4 --cli h.tif o.tif --lambdas 1,5.5 --max-cost 3 --window 5 \
             --outer-window=7 --window-mode square --habitat-output connectedness \
             --resistance r.tif --habitat-scale 100 --resistance-scale 255 --threads 2 \
             --tiles 2x3",
        );
        let expected = RunSpec {
            habitat: "h.tif".into(),
            output: "o.tif".into(),
            levels: vec![1, 2, 4, 8],
            lambdas_km: vec![1.0, 5.5],
            max_cost: 3.0,
            window_size: 5,
            outer_window: 7,
            window_mode: WindowMode::Square,
            habitat_output: HabitatOutput::Connectedness,
            resistance: Some("r.tif".into()),
            habitat_scale: 100.0,
            resistance_scale: 255.0,
            threads: Some(2),
            tiling: Some(Tiling { rows: 2, cols: 3 }),
            ..RunSpec::default()
        };
        assert_eq!(given, expected);
        assert_eq!(spec("--cli h.tif o.tif --levels 1,2,4").levels, [1, 2, 4]);
        assert_eq!(spec("--cli h.tif o.tif --levels 1").levels, [1]);
        let parc = spec("--parc h.tif pa.tif o.tif --pa-to-pa --pa-scale 100");
        assert!(parc.pa_to_pa);
        assert_eq!(parc.protected_areas_scale, 100.0);
        assert_eq!(spec("--cli h.tif o.tif --band 5").band, Some(5));
        assert_eq!(spec("--cli h.tif o.tif").band, None);
        assert!(error("--cli h.tif o.tif --band 0").contains("numbered from 1"));
        assert!(error("--cli h.tif o.tif --band two").contains("needs a number"));
        // NoData crossing: the mode, width and cost apart or together
        assert_eq!(spec("--cli h.tif o.tif").crossing, Some(DEFAULT_CROSSING));
        assert_eq!(
            spec("--cli h.tif o.tif --nodata-crossing none").crossing,
            None
        );
        let landmass = Crossing {
            mode: CrossingMode::Landmass,
            ..DEFAULT_CROSSING
        };
        assert_eq!(
            spec("--cli h.tif o.tif --nodata-crossing landmass").crossing,
            Some(landmass)
        );
        let custom = Crossing {
            width: 0.25,
            cost: 2.0,
            ..landmass
        };
        assert_eq!(
            spec("--nodata-crossing landmass --crossing-width 0.25 --crossing-cost=2 --cli h.tif o.tif")
                .crossing,
            Some(custom)
        );
        assert_eq!(
            spec("--cli h.tif o.tif --crossing-width 0").crossing,
            Some(Crossing {
                width: 0.0,
                ..DEFAULT_CROSSING
            })
        );
        // After --, every argument is a file
        assert_eq!(spec("--cli -- -h.tif o.tif").habitat, Path::new("-h.tif"));
    }

    #[test]
    fn help_is_shown_wherever_it_is_asked_for() {
        assert_eq!(parse(&args("--cli h.tif o.tif --help")), Ok(Command::Help));
        assert_eq!(parse(&args("-h")), Ok(Command::Help));
        let text = usage();
        assert!(text.contains("[default: 6]") && text.contains("[default: 2,20,200]"));
        assert!(text.contains("circular or square [default: circular]"));
        assert!(text.contains("strict, landmass, none\n") && text.contains("[default: strict]"));
        assert!(text.contains("[default: 1]") && text.contains("[default: 4]"));
    }

    #[test]
    fn mistakes_are_named() {
        let cases = [
            ("h.tif o.tif", "Choose --cli"),
            (
                "--cli h.tif",
                "--cli takes <habitat.tif> <output.tif>, but 1 file was given",
            ),
            ("--log a.toml b.tif c.tif", "but 3 files were given"),
            ("--beri h.tif o.tif", "--beri takes"),
            ("--cli --parc h.tif p.tif o.tif", "only one of"),
            (
                "--cli h.tif o.tif --pa-to-pa",
                "--pa-to-pa is for PARC only",
            ),
            (
                "--cli h.tif o.tif --pa-scale 100",
                "--pa-scale is for PARC only",
            ),
            (
                "--parc h p o --habitat-output connectedness",
                "Connected Habitat only",
            ),
            ("--cli h.tif o.tif --levels", "--levels needs a value"),
            (
                "--resistance --cli h.tif o.tif",
                "--resistance needs a value",
            ),
            ("--cli h.tif o.tif --levels 0", "1 to 31 levels"),
            ("--cli h.tif o.tif --levels 32", "1 to 31 levels"),
            (
                "--cli h.tif o.tif --levels 1,two",
                "comma-separated numbers",
            ),
            (
                "--cli h.tif o.tif --window three",
                "--window needs a number",
            ),
            (
                "--cli h.tif o.tif --window-mode round",
                "circular, square, not \"round\"",
            ),
            (
                "--cli h.tif o.tif --threads 2 --threads=3",
                "--threads is given twice",
            ),
            ("--cli h.tif o.tif --tiles 0x2", "--tiles needs a layout"),
            (
                "--cli h.tif o.tif --frobnicate 1",
                "Unknown option --frobnicate",
            ),
            ("--cli=h.tif o.tif", "--cli takes no value"),
            (
                "--cli h.tif o.tif --nodata-crossing bridges",
                "strict, landmass, none, not \"bridges\"",
            ),
            (
                "--cli h.tif o.tif --nodata-crossing none --crossing-width 2",
                "--crossing-width has no effect without a NoData crossing mode",
            ),
            (
                "--cli h.tif o.tif --nodata-crossing none --crossing-cost 2",
                "--crossing-cost has no effect",
            ),
            (
                "--cli h.tif o.tif --crossing-cost four",
                "--crossing-cost needs a number",
            ),
            ("--pa-to-pa=yes --parc h p o", "--pa-to-pa takes no value"),
        ];
        for (text, expected) in cases {
            let message = error(text);
            assert!(message.contains(expected), "{text}: {message}");
        }
    }

    #[test]
    fn run_logs_are_repeated_with_options_over_them() {
        let directory =
            std::env::temp_dir().join(format!("eco-connectivity-cli-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let logged = RunSpec {
            indicator: Indicator::Parc,
            habitat: "habitat.tif".into(),
            protected_areas: Some("reserves.tif".into()),
            protected_areas_scale: 100.0,
            resistance: Some("resistance.tif".into()),
            resistance_scale: 255.0,
            output: "parc.tif".into(),
            levels: vec![1, 2, 4],
            lambdas_km: vec![0.5, 5.0],
            window_size: 5,
            outer_window: 11,
            window_mode: WindowMode::Square,
            threads: Some(8),
            tiling: Some(Tiling { rows: 3, cols: 3 }),
            ..RunSpec::default()
        };
        let log = directory.join("parc.toml");
        std::fs::write(&log, format_run_log(&logged, UNIX_EPOCH, Duration::ZERO)).unwrap();
        let text = format!("--log {} again.tif --pa-to-pa --window 7", log.display());
        let expected = RunSpec {
            habitat: absolute("habitat.tif").unwrap(),
            protected_areas: Some(absolute("reserves.tif").unwrap()),
            resistance: Some(absolute("resistance.tif").unwrap()),
            output: "again.tif".into(),
            pa_to_pa: true,
            window_size: 7,
            // The machine's own: neither threads nor tiles are restored
            threads: None,
            tiling: None,
            ..logged
        };
        assert_eq!(spec(&text), expected);

        let foreign = directory.join("foreign.toml");
        std::fs::write(
            &foreign,
            "format = 1\n[parameters]\nindicator = \"connected_habitat\"\nlambdas_km = [2]\n\
             levels = [1, 2]\nmax_cost = 2\nwindow_size = 3\nouter_window = 9\n\
             window_mode = \"circular\"\n[inputs]\ncondition = \"/data/h.tif\"\n\
             polygon_mask = \"/data/area.gpkg\"\n",
        )
        .unwrap();
        let text = format!("--log {} o.tif", foreign.display());
        let Ok(Command::Run { spec, notes }) = parse(&args(&text)) else {
            panic!("{text}");
        };
        assert_eq!(spec.habitat, Path::new("/data/h.tif"));
        assert_eq!(spec.levels, [1, 2]);
        assert_eq!(notes.len(), 1);
        assert!(notes[0].contains("polygon mask"), "{notes:?}");

        // A format 1 log restores the legacy handling; a mode given with it takes the defaults
        assert_eq!(spec.crossing, None);
        let text = format!("--log {} o.tif --crossing-width 2", foreign.display());
        assert!(error(&text).contains("no effect without a NoData crossing mode"));
        let text = format!(
            "--log {} o.tif --nodata-crossing strict --crossing-cost 3",
            foreign.display()
        );
        let Ok(Command::Run { spec, .. }) = parse(&args(&text)) else {
            panic!("{text}");
        };
        assert_eq!(
            spec.crossing,
            Some(Crossing {
                cost: 3.0,
                ..DEFAULT_CROSSING
            })
        );

        let missing = error(&format!(
            "--log {} o.tif",
            directory.join("none.toml").display()
        ));
        assert!(missing.contains("Could not read"), "{missing}");
        std::fs::remove_dir_all(directory).unwrap();
    }
}
