// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Parser, Subcommand, ValueEnum};
use sisim::{
    BackendKind, NativeSolver, OutputFormat, RunConfig, assess_touchstone_quality, check_ami_model,
    check_netlist, convert_touchstone_to_spice_with_threads, resolve_num_threads, run_netlist,
};
use sisim_wave::{compare_waveforms, read_raw_file};

#[derive(Debug, Clone, Copy, ValueEnum)]
enum CliBackend {
    Rust,
    Ngspice,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum CliFormat {
    Raw,
    Csv,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum CliSolver {
    Klu,
    Markowitz,
    Dense,
}

#[derive(Parser)]
#[command(
    name = "spice-si",
    version = "0.1.0",
    about = "SISim: Rust Signal-Integrity SPICE Simulator",
    args_conflicts_with_subcommands = true
)]
struct Cli {
    #[command(subcommand)]
    command: Option<Command>,

    /// Top-level HSPICE netlist (shorthand for `spice-si run <netlist> ...`).
    netlist: Option<PathBuf>,

    /// Simulation backend.
    #[arg(long, value_enum, default_value_t = CliBackend::Rust)]
    backend: CliBackend,

    /// Output directory.
    #[arg(long, default_value = "out")]
    out: PathBuf,

    /// Waveform output format.
    #[arg(long, value_enum, default_value_t = CliFormat::Raw)]
    format: CliFormat,

    /// Linear solver for the native Rust engine.
    #[arg(long, value_enum, default_value_t = CliSolver::Klu)]
    solver: CliSolver,

    /// Optional explicit path to reference ngspice binary.
    #[arg(long)]
    ngspice_bin: Option<PathBuf>,

    /// Worker threads for parallel simulation (`0` = auto up to 16, `1` = single-threaded).
    #[arg(long = "mt", visible_alias = "threads", default_value_t = 0)]
    mt: usize,
}

#[derive(Subcommand)]
enum Command {
    /// Run a simulation netlist.
    Run {
        netlist: PathBuf,
        #[arg(long, value_enum, default_value_t = CliBackend::Rust)]
        backend: CliBackend,
        #[arg(long, default_value = "out")]
        out: PathBuf,
        #[arg(long, value_enum, default_value_t = CliFormat::Raw)]
        format: CliFormat,
        #[arg(long, value_enum, default_value_t = CliSolver::Klu)]
        solver: CliSolver,
        #[arg(long)]
        ngspice_bin: Option<PathBuf>,
        /// Worker threads for parallel simulation (`0` = auto up to 16, `1` = single-threaded).
        #[arg(long = "mt", visible_alias = "threads", default_value_t = 0)]
        mt: usize,
    },
    /// Parse and elaborate a netlist without running simulation.
    Check { netlist: PathBuf },
    /// Compare two binary raw waveform files at common physical timestamps.
    Compare {
        reference: PathBuf,
        actual: PathBuf,
        /// Maximum allowed absolute voltage difference in Volts.
        #[arg(long, default_value_t = 5e-3)]
        tol: f64,
    },
    /// Validate an IBIS-AMI `.so`/`.dll` library and `.ami` parameter file in an isolated worker.
    Amicheck {
        /// Path to the IBIS-AMI shared library (`.so` / `.dll`).
        ami_obj: PathBuf,
        /// Path to the `.ami` parameter file.
        ami_param: PathBuf,
        /// Bit time (UI) in seconds (default 156.25 ps = 6.4 Gbps).
        #[arg(long, default_value_t = 156.25e-12)]
        ui: f64,
        /// Samples per UI (default 200).
        #[arg(long, default_value_t = 200)]
        samples_per_ui: usize,
    },
    /// Assess IEEE 370-2020 passivity, reciprocity, and causality quality metrics on a Touchstone file.
    SparamQuality {
        /// Input Touchstone (.s1p/.s2p/.sNp) file.
        input: PathBuf,
        /// Optional reference impedance override (Ohms).
        #[arg(long)]
        z0: Option<f64>,
    },
    /// Convert a Touchstone (.sNp) file into a passive broadband SPICE .SUBCKT macromodel.
    SparamToSpice {
        /// Input Touchstone (.s1p/.s2p/.sNp) file.
        input: PathBuf,
        /// Output SPICE subcircuit (.sp) path.
        #[arg(long)]
        out: PathBuf,
        /// Generated .SUBCKT name.
        #[arg(long, default_value = "s_equivalent")]
        name: String,
        /// Optional uniform port reference impedance override (Ohms).
        #[arg(long)]
        z0: Option<f64>,
        /// Emit explicit per-port reference pins (p1 p1_ref p2 p2_ref ...).
        #[arg(long, default_value_t = false)]
        reference_pins: bool,
        /// Target rational pole state order.
        #[arg(long, default_value_t = 24)]
        order: usize,
        /// Worker threads for parallel fitting (`0` = auto up to 16, `1` = single-threaded).
        #[arg(long = "mt", visible_alias = "threads", default_value_t = 0)]
        mt: usize,
    },
}

fn to_backend(b: CliBackend) -> BackendKind {
    match b {
        CliBackend::Rust => BackendKind::Rust,
        CliBackend::Ngspice => BackendKind::Ngspice,
    }
}

fn to_format(f: CliFormat) -> OutputFormat {
    match f {
        CliFormat::Raw => OutputFormat::Raw,
        CliFormat::Csv => OutputFormat::Csv,
    }
}

fn to_solver(s: CliSolver) -> NativeSolver {
    match s {
        CliSolver::Klu => NativeSolver::Klu,
        CliSolver::Markowitz => NativeSolver::Markowitz,
        CliSolver::Dense => NativeSolver::Dense,
    }
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match cli.command {
        Some(Command::Check { netlist }) => match check_netlist(&netlist) {
            Ok(out) => {
                for w in &out.warnings {
                    eprint!("{}", w.render(&out.sources));
                }
                println!(
                    "OK: {} ({} job(s), {} warning(s))",
                    netlist.display(),
                    out.jobs.len(),
                    out.warnings.len()
                );
                for (i, job) in out.jobs.iter().enumerate() {
                    println!(
                        "  job[{i}]: label={:?}, nodes={}, devices={}, probes={}, analysis={:?}",
                        job.label,
                        job.circuit.nodes.num_nodes(),
                        job.circuit.devices.len(),
                        job.probes.len(),
                        match job.analysis {
                            sisim_ir::Analysis::Op => "OP",
                            sisim_ir::Analysis::Dc(_) => "DC",
                            sisim_ir::Analysis::Tran(_) => "TRAN",
                            sisim_ir::Analysis::Ac(_) => "AC",
                            sisim_ir::Analysis::StatEye(_) => "STATEYE",
                        }
                    );
                }
                ExitCode::SUCCESS
            }
            Err((sources, diags)) => {
                for d in &diags {
                    eprint!("{}", d.render(&sources));
                }
                ExitCode::FAILURE
            }
        },
        Some(Command::Compare {
            reference,
            actual,
            tol,
        }) => {
            let ref_plots = match read_raw_file(&reference) {
                Ok(p) => p,
                Err(e) => {
                    eprintln!("error reading reference '{}': {e}", reference.display());
                    return ExitCode::FAILURE;
                }
            };
            let act_plots = match read_raw_file(&actual) {
                Ok(p) => p,
                Err(e) => {
                    eprintln!("error reading actual '{}': {e}", actual.display());
                    return ExitCode::FAILURE;
                }
            };
            if ref_plots.is_empty() || act_plots.is_empty() {
                eprintln!("error: one of the raw files has no plots");
                return ExitCode::FAILURE;
            }
            let r_w = ref_plots[0].to_waveforms();
            let a_w = act_plots[0].to_waveforms();
            match compare_waveforms(&r_w, &a_w) {
                Ok(rep) => {
                    for col in &rep.columns {
                        println!(
                            "  {}: max_abs_diff={:.6e} V @ t={:.6e}s, rms={:.6e} V ({} pts)",
                            col.name,
                            col.max_abs_diff,
                            col.max_diff_time,
                            col.rms_diff,
                            col.sample_count
                        );
                    }
                    if rep.overall_max_abs_diff <= tol {
                        println!(
                            "PASS: overall max abs diff = {:.6e} V <= {:.6e} V",
                            rep.overall_max_abs_diff, tol
                        );
                        ExitCode::SUCCESS
                    } else {
                        eprintln!(
                            "FAIL: overall max abs diff = {:.6e} V > {:.6e} V",
                            rep.overall_max_abs_diff, tol
                        );
                        ExitCode::FAILURE
                    }
                }
                Err(e) => {
                    eprintln!("compare error: {e}");
                    ExitCode::FAILURE
                }
            }
        }
        Some(Command::Amicheck {
            ami_obj,
            ami_param,
            ui,
            samples_per_ui,
        }) => match check_ami_model(&ami_obj, &ami_param, ui, samples_per_ui) {
            Ok(summary) => {
                println!("{summary}");
                ExitCode::SUCCESS
            }
            Err(e) => {
                eprintln!("amicheck error: {e}");
                ExitCode::FAILURE
            }
        },
        Some(Command::SparamQuality { input, z0 }) => match assess_touchstone_quality(&input, z0) {
            Ok(rep) => {
                println!("{}", rep.format_summary());
                if rep.passivity_pass && rep.causality_pass {
                    ExitCode::SUCCESS
                } else {
                    ExitCode::FAILURE
                }
            }
            Err(e) => {
                eprintln!("sparam-quality error: {e}");
                ExitCode::FAILURE
            }
        },
        Some(Command::SparamToSpice {
            input,
            out,
            name,
            z0,
            reference_pins,
            order,
            mt,
        }) => match convert_touchstone_to_spice_with_threads(
            &input,
            &out,
            &name,
            z0,
            reference_pins,
            order,
            mt,
        ) {
            Ok(rep) => {
                println!(
                    "Synthesized {}-port SPICE subcircuit '{}' -> {} ({} pole states, RMS={:.3e}, max_sigma={:.5}, passivity_enforced={}, mt={})",
                    rep.num_ports,
                    name,
                    out.display(),
                    rep.num_poles_states,
                    rep.rms_error,
                    rep.passivity.final_max_sigma,
                    rep.passivity.enforced,
                    resolve_num_threads(mt)
                );
                ExitCode::SUCCESS
            }
            Err(e) => {
                eprintln!("sparam-to-spice error: {e}");
                ExitCode::FAILURE
            }
        },
        Some(Command::Run {
            netlist,
            backend,
            out,
            format,
            solver,
            ngspice_bin,
            mt,
        }) => do_run(netlist, backend, out, format, solver, ngspice_bin, mt),
        None => {
            if let Some(netlist) = cli.netlist {
                do_run(
                    netlist,
                    cli.backend,
                    cli.out,
                    cli.format,
                    cli.solver,
                    cli.ngspice_bin,
                    cli.mt,
                )
            } else {
                eprintln!("Usage: spice-si <netlist> [OPTIONS] or spice-si <run|check|compare>");
                ExitCode::FAILURE
            }
        }
    }
}

fn do_run(
    netlist: PathBuf,
    backend: CliBackend,
    out: PathBuf,
    format: CliFormat,
    solver: CliSolver,
    ngspice_bin: Option<PathBuf>,
    mt: usize,
) -> ExitCode {
    let eff_threads = resolve_num_threads(mt);
    let cfg = RunConfig {
        backend: to_backend(backend),
        solver: to_solver(solver),
        format: to_format(format),
        out_dir: Some(out),
        ngspice_bin,
        threads: mt,
    };
    match run_netlist(&netlist, &cfg) {
        Ok(res) => {
            for w in &res.warnings {
                eprint!("{}", w.render(&res.sources));
            }
            for (i, st) in res.stats.iter().enumerate() {
                println!(
                    "job[{i}] ({}, mt={eff_threads}): {} accepted steps, {} rejected, {} NR iters in {:.3}s",
                    st.backend_name,
                    st.accepted_steps,
                    st.rejected_steps,
                    st.nr_iterations,
                    st.elapsed_secs
                );
                if let Some(ms) = res.measurements.get(i) {
                    for m in ms {
                        match m.value {
                            Some(v) => println!("  measure {} = {:.6e}", m.name, v),
                            None => println!("  measure {} = failed", m.name),
                        }
                    }
                }
            }
            for f in &res.output_files {
                println!("wrote {}", f.display());
            }
            ExitCode::SUCCESS
        }
        Err((sources, diags)) => {
            for d in &diags {
                eprint!("{}", d.render(&sources));
            }
            ExitCode::FAILURE
        }
    }
}
