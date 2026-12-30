mod cli;
mod commands;
mod config;
mod presets;

use std::process::ExitCode;

fn main() -> ExitCode {
    let matches = cli::build_cli().get_matches();
    let quiet = matches.get_flag("quiet");

    if let Some(&jobs) = matches.get_one::<usize>("jobs") {
        if jobs == 0 {
            eprintln!("error: --jobs (-j) must be >= 1");
            return ExitCode::from(2);
        }
        if let Err(err) = rayon::ThreadPoolBuilder::new()
            .num_threads(jobs)
            .build_global()
        {
            eprintln!("error: failed to initialize Rayon worker pool with {jobs} jobs: {err}");
            return ExitCode::from(2);
        }
    }

    let result = match matches.subcommand() {
        Some(("generate", sub)) => commands::run_generate_or_erode(sub, false, quiet),
        Some(("erode", sub)) => commands::run_generate_or_erode(sub, true, quiet),
        Some(("glacial", sub)) => commands::run_glacial(sub, quiet),
        Some(("render", sub)) => commands::run_render(sub, quiet),
        Some(("uplift", sub)) => commands::run_uplift(sub, quiet),
        Some(("presets", sub)) => commands::run_presets(sub, quiet),
        _ => Err("No subcommand provided".to_string()),
    };

    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(msg) => {
            eprintln!("error: {msg}");
            ExitCode::FAILURE
        }
    }
}
