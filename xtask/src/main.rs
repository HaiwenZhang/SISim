// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

mod ngspice;
mod policy;

use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(name = "xtask", about = "SISim build, policy, and regression tasks")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Check SPDX headers and crate dependency layering rules.
    CheckPolicy,
    /// Build the reference ngspice binary out-of-tree into target/ngspice-47.
    NgspiceBuild {
        /// Parallel build jobs (default: 32).
        #[arg(short = 'j', long, default_value_t = 32)]
        jobs: usize,
        /// Force rebuild even if binary already exists.
        #[arg(long)]
        force: bool,
    },
    /// Run all regression cases under cases/.
    Regress {
        /// Optional path filter substring.
        #[arg(long)]
        filter: Option<String>,
        /// Parallel regression worker count (`0` = auto up to 16, `1` = sequential).
        #[arg(short = 'j', long, default_value_t = 0)]
        jobs: usize,
    },
}

fn workspace_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("xtask must sit under workspace root")
        .to_path_buf()
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    let root = workspace_root();
    let result = match cli.command {
        Command::CheckPolicy => policy::check_policy(&root),
        Command::NgspiceBuild { jobs, force } => ngspice::build_ngspice(&root, jobs, force),
        Command::Regress { filter, jobs } => {
            sisim_testkit::run_all_cases_with_jobs(&root.join("cases"), filter.as_deref(), jobs)
                .map(|summary| {
                    println!(
                        "Regression complete: {} passed, {} failed, {} skipped",
                        summary.passed, summary.failed, summary.skipped
                    );
                    if summary.failed > 0 {
                        Err(format!("{} regression case(s) failed", summary.failed))
                    } else {
                        Ok(())
                    }
                })
                .and_then(|r| r)
        }
    };

    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("xtask error: {err}");
            ExitCode::FAILURE
        }
    }
}
