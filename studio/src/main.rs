#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod gui;

use eco_connectivity::{
    Indicator, Progress, RunSpec, Tiling, check_memory, run_with_progress, suggest_tiling,
    write_run_log,
};
use std::ffi::OsStr;
use std::path::PathBuf;
use std::time::Instant;

const USAGE: &str = "Usage: eco-connectivity [--tiles <rows>x<cols>] [--cli <habitat.tif> <output.tif> | --parc <habitat.tif> <pa.tif|pa.shp|pa.gpkg|pa.geojson> <output.tif> | --beri <habitat.tif> <current.tif> [future.tif ...] <output.tif>]";

/// A layout such as `3x4`: 3 rows of 4 tiles.
fn parse_tiles(text: &OsStr) -> Option<Tiling> {
    let (rows, cols) = text.to_str()?.split_once(['x', 'X', '×'])?;
    let tiling = Tiling {
        rows: rows.trim().parse().ok()?,
        cols: cols.trim().parse().ok()?,
    };
    (tiling.rows > 0 && tiling.cols > 0).then_some(tiling)
}

/// macOS keeps freed large allocations cached for reuse and counts them against the process, so
/// a tiled run's peak included two earlier tiles' arrays, and a whole-raster run would keep its
/// arrays after finishing. The allocator reads `MallocLargeCache` only as a process starts, so
/// the application starts itself again with the cache off, unless the variable is already set.
#[cfg(target_os = "macos")]
fn restart_without_large_cache() {
    use std::os::unix::process::CommandExt;
    if std::env::var_os("MallocLargeCache").is_some() {
        return;
    }
    if let Ok(executable) = std::env::current_exe() {
        // Returns only when the restart fails; the run then goes on in this process
        let error = std::process::Command::new(executable)
            .args(std::env::args_os().skip(1))
            .env("MallocLargeCache", "0")
            .exec();
        eprintln!("Warning: could not restart without the macOS large-allocation cache: {error}");
    }
}

fn main() {
    #[cfg(target_os = "macos")]
    restart_without_large_cache();
    let mut args: Vec<_> = std::env::args_os().collect();
    if args.len() == 1 {
        if let Err(error) = gui::launch() {
            eprintln!("Could not start Eco-Connectivity: {error}");
            std::process::exit(1);
        }
        return;
    }
    let mut tiling = None;
    if args[1] == "--tiles" {
        tiling = args.get(2).and_then(|text| parse_tiles(text));
        if tiling.is_none() {
            eprintln!("--tiles needs a layout such as 3x4: 3 rows of 4 tiles\n{USAGE}");
            std::process::exit(2);
        }
        args.drain(1..3);
    }
    if !((args.len() == 4 && args[1] == "--cli")
        || (args.len() == 5 && args[1] == "--parc")
        || (args.len() >= 5 && args[1] == "--beri"))
    {
        eprintln!("{USAGE}");
        std::process::exit(2);
    }
    let spec = if args[1] == "--parc" {
        RunSpec {
            indicator: Indicator::Parc,
            habitat: PathBuf::from(&args[2]),
            protected_areas: Some(PathBuf::from(&args[3])),
            output: PathBuf::from(&args[4]),
            tiling,
            ..RunSpec::default()
        }
    } else if args[1] == "--beri" {
        RunSpec {
            indicator: Indicator::Beri,
            habitat: PathBuf::from(&args[2]),
            current_climate: Some(PathBuf::from(&args[3])),
            future_climates: args[4..args.len() - 1].iter().map(PathBuf::from).collect(),
            output: PathBuf::from(args.last().expect("validated output")),
            tiling,
            ..RunSpec::default()
        }
    } else {
        RunSpec {
            habitat: PathBuf::from(&args[2]),
            output: PathBuf::from(&args[3]),
            tiling,
            ..RunSpec::default()
        }
    };
    // Warn without stopping; input errors are left for the run to report
    if let Ok(check) = check_memory(&spec)
        && check.exceeds_available()
    {
        eprintln!("Warning: {}", check.summary());
        if let Ok(Some((suggested, tiled))) = suggest_tiling(&spec)
            && spec.tiling != Some(suggested)
        {
            eprintln!(
                "--tiles {}x{} would need {}",
                suggested.rows,
                suggested.cols,
                tiled.needed_text()
            );
        }
    }
    let started = Instant::now();
    let report = |progress| match progress {
        Progress::ReadingPolygons => eprintln!("Reading protected-area polygons…"),
        Progress::PolygonsRead { features, .. } => {
            eprintln!("{features} protected-area polygon features reach the habitat raster");
        }
        Progress::Planning => eprintln!("Balancing tiles by valid habitat cells…"),
        Progress::Planned { tiles, memory } if memory.exceeds_available() => {
            eprintln!("{tiles} tiles · Warning: {}", memory.summary());
        }
        Progress::Planned { tiles, memory } => eprintln!("{tiles} tiles · {}", memory.summary()),
        Progress::Tiles { done, total } => {
            let seconds = started.elapsed().as_secs();
            eprintln!(
                "Tile {done} of {total} done · {}:{:02}",
                seconds / 60,
                seconds % 60
            );
        }
    };
    if let Err(error) = run_with_progress(&spec, report) {
        eprintln!("Analysis failed: {error:#}");
        std::process::exit(1);
    }
    println!("Wrote {}", spec.output.display());
    // A missing run log is reported, but the analysis itself succeeded
    match write_run_log(&spec, started.elapsed()) {
        Ok(log) => println!("Wrote {}", log.display()),
        Err(error) => eprintln!("Warning: run log not saved: {error:#}"),
    }
}
