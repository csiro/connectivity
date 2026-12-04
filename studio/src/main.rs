#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod cli;
mod gui;

use eco_connectivity_studio::{Progress, check_memory, run_with_progress, suggest_tiling, write_run_log};
use std::time::Instant;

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
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.is_empty() {
        if let Err(error) = gui::launch() {
            eprintln!("Could not start Eco-Connectivity Studio: {error}");
            std::process::exit(1);
        }
        return;
    }
    let spec = match cli::parse(&args) {
        Ok(cli::Command::Help) => {
            println!("{}", cli::usage());
            return;
        }
        Ok(cli::Command::Run { spec, notes }) => {
            for note in notes {
                eprintln!("Warning: {note}");
            }
            *spec
        }
        Err(error) => {
            eprintln!("{error}\nRun eco-connectivity-studio --help for usage");
            std::process::exit(2);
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
