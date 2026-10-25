#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod gui;

use eco_connectivity::{Indicator, RunSpec, check_memory, run};
use std::path::PathBuf;

fn main() {
    let args: Vec<_> = std::env::args_os().collect();
    if args.len() == 1 {
        if let Err(error) = gui::launch() {
            eprintln!("Could not start Eco-Connectivity: {error}");
            std::process::exit(1);
        }
        return;
    }
    if !((args.len() == 4 && args[1] == "--cli")
        || (args.len() == 5 && args[1] == "--parc")
        || (args.len() >= 5 && args[1] == "--beri"))
    {
        eprintln!(
            "Usage: eco-connectivity [--cli <habitat.tif> <output.tif> | --parc <habitat.tif> <pa.tif> <output.tif> | --beri <habitat.tif> <current.tif> [future.tif ...] <output.tif>]"
        );
        std::process::exit(2);
    }
    let spec = if args[1] == "--parc" {
        RunSpec {
            indicator: Indicator::Parc,
            habitat: PathBuf::from(&args[2]),
            protected_areas: Some(PathBuf::from(&args[3])),
            output: PathBuf::from(&args[4]),
            ..RunSpec::default()
        }
    } else if args[1] == "--beri" {
        RunSpec {
            indicator: Indicator::Beri,
            habitat: PathBuf::from(&args[2]),
            current_climate: Some(PathBuf::from(&args[3])),
            future_climates: args[4..args.len() - 1].iter().map(PathBuf::from).collect(),
            output: PathBuf::from(args.last().expect("validated output")),
            ..RunSpec::default()
        }
    } else {
        RunSpec {
            habitat: PathBuf::from(&args[2]),
            output: PathBuf::from(&args[3]),
            ..RunSpec::default()
        }
    };
    // Warn without stopping; input errors are left for the run to report
    if let Ok(check) = check_memory(&spec)
        && check.exceeds_available()
    {
        eprintln!("Warning: {}", check.summary());
    }
    if let Err(error) = run(&spec) {
        eprintln!("Analysis failed: {error:#}");
        std::process::exit(1);
    }
    println!("Wrote {}", spec.output.display());
}
