// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fs;
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use sisim_engine::{NativeBackend, SolverKind};
use sisim_ir::{Backend, RunStats, SimJob};
use sisim_ngspice::NgspiceBackend;
use sisim_source::{Diagnostic, SourceMap};
use sisim_wave::{CsvSink, MemorySink, RawSink, WaveSink, Waveforms};

pub use sisim_engine::SolverKind as NativeSolver;
pub use sisim_engine::{DEFAULT_MAX_AUTO_THREADS, install_pool, par_enabled, resolve_num_threads};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BackendKind {
    Rust,
    Ngspice,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    Raw,
    Csv,
}

#[derive(Debug, Clone)]
pub struct RunConfig {
    pub backend: BackendKind,
    pub solver: SolverKind,
    pub format: OutputFormat,
    pub out_dir: Option<PathBuf>,
    pub ngspice_bin: Option<PathBuf>,
    /// Number of worker threads (`0` = auto up to 16, `1` = single-threaded).
    pub threads: usize,
}

impl Default for RunConfig {
    fn default() -> Self {
        Self {
            backend: BackendKind::Rust,
            solver: SolverKind::Klu,
            format: OutputFormat::Raw,
            out_dir: None,
            ngspice_bin: None,
            threads: 0,
        }
    }
}

#[derive(Debug)]
pub struct CheckOutput {
    pub sources: SourceMap,
    pub jobs: Vec<SimJob>,
    pub warnings: Vec<Diagnostic>,
}

#[derive(Debug)]
pub struct RunOutput {
    pub sources: SourceMap,
    pub stats: Vec<RunStats>,
    pub output_files: Vec<PathBuf>,
    pub warnings: Vec<Diagnostic>,
}

/// Parse and elaborate an HSPICE netlist without executing simulation.
pub fn check_netlist(path: &Path) -> Result<CheckOutput, (SourceMap, Vec<Diagnostic>)> {
    let mut sources = SourceMap::new();
    let (deck, parse_diags) = sisim_netlist::parse_file(path, &mut sources);
    if parse_diags.iter().any(Diagnostic::is_error) {
        return Err((sources, parse_diags));
    }
    let top_dir = path.parent().map(|p| p.to_path_buf());
    match sisim_elab::elaborate(&deck, &sources, top_dir) {
        Ok(elab) => {
            let mut warnings = parse_diags;
            warnings.extend(elab.warnings);
            Ok(CheckOutput {
                sources,
                jobs: elab.jobs,
                warnings,
            })
        }
        Err(elab_diags) => {
            let mut all = parse_diags;
            all.extend(elab_diags);
            Err((sources, all))
        }
    }
}

/// Parse, elaborate, and run an HSPICE netlist into in-memory `Waveforms` (one per SimJob).
#[allow(clippy::type_complexity)]
pub fn run_netlist_to_memory(
    path: &Path,
    backend_kind: BackendKind,
    solver: SolverKind,
) -> Result<(Vec<Waveforms>, Vec<RunStats>), (SourceMap, Vec<Diagnostic>)> {
    run_netlist_to_memory_with_threads(path, backend_kind, solver, 0)
}

type JobMemResult = Result<(Vec<Waveforms>, RunStats), Vec<Diagnostic>>;
type JobCsvResult = Result<(PathBuf, RunStats), Vec<Diagnostic>>;

/// Parse, elaborate, and run an HSPICE netlist into in-memory `Waveforms` with explicit thread count.
#[allow(clippy::type_complexity)]
pub fn run_netlist_to_memory_with_threads(
    path: &Path,
    backend_kind: BackendKind,
    solver: SolverKind,
    threads: usize,
) -> Result<(Vec<Waveforms>, Vec<RunStats>), (SourceMap, Vec<Diagnostic>)> {
    install_pool(threads, || {
        let checked = check_netlist(path)?;
        let backend: Box<dyn Backend> = match backend_kind {
            BackendKind::Rust => Box::new(NativeBackend::with_threads(solver, threads)),
            BackendKind::Ngspice => Box::new(NgspiceBackend::new()),
        };

        if checked.jobs.len() > 1 && par_enabled() {
            let results: Vec<JobMemResult> = checked
                .jobs
                .par_iter()
                .map(|job| {
                    let mut sink = MemorySink::new();
                    let st = backend.run(job, &mut sink)?;
                    Ok((sink.into_plots(), st))
                })
                .collect();
            let mut plots = Vec::with_capacity(checked.jobs.len());
            let mut stats = Vec::with_capacity(checked.jobs.len());
            for res in results {
                match res {
                    Ok((job_plots, st)) => {
                        plots.extend(job_plots);
                        stats.push(st);
                    }
                    Err(diags) => return Err((checked.sources, diags)),
                }
            }
            return Ok((plots, stats));
        }

        let mut sink = MemorySink::new();
        let mut stats = Vec::with_capacity(checked.jobs.len());
        for job in &checked.jobs {
            match backend.run(job, &mut sink) {
                Ok(st) => stats.push(st),
                Err(diags) => return Err((checked.sources, diags)),
            }
        }
        Ok((sink.into_plots(), stats))
    })
}

/// Parse, elaborate, and run an HSPICE netlist, writing results to `config.out_dir`.
pub fn run_netlist(
    path: &Path,
    config: &RunConfig,
) -> Result<RunOutput, (SourceMap, Vec<Diagnostic>)> {
    install_pool(config.threads, || {
        let checked = check_netlist(path)?;
        let backend: Box<dyn Backend> = match config.backend {
            BackendKind::Rust => {
                Box::new(NativeBackend::with_threads(config.solver, config.threads))
            }
            BackendKind::Ngspice => Box::new(NgspiceBackend {
                binary_override: config.ngspice_bin.clone(),
            }),
        };

        // Pre-check all jobs before creating output files
        for job in &checked.jobs {
            if let Err(diags) = backend.check(job) {
                return Err((checked.sources, diags));
            }
        }

        let out_dir = config
            .out_dir
            .clone()
            .unwrap_or_else(|| PathBuf::from("out"));
        if let Err(e) = fs::create_dir_all(&out_dir) {
            return Err((
                checked.sources,
                vec![Diagnostic::error(
                    sisim_source::code::E_IO_ERROR,
                    format!("cannot create output dir '{}': {e}", out_dir.display()),
                    sisim_source::Origin::synthetic(),
                )],
            ));
        }

        let stem = path.file_stem().and_then(|s| s.to_str()).unwrap_or("sim");

        let mut stats = Vec::with_capacity(checked.jobs.len());
        let mut output_files = Vec::new();
        let run_jobs_par = checked.jobs.len() > 1 && par_enabled();

        match config.format {
            OutputFormat::Raw => {
                let out_path = out_dir.join(format!("{stem}.raw"));
                let mut sink = RawSink::create(&out_path).map_err(|e| {
                    (
                        checked.sources.clone(),
                        vec![Diagnostic::error(
                            sisim_source::code::E_IO_ERROR,
                            format!("cannot create '{}': {e}", out_path.display()),
                            sisim_source::Origin::synthetic(),
                        )],
                    )
                })?;
                if run_jobs_par {
                    let results: Vec<JobMemResult> = checked
                        .jobs
                        .par_iter()
                        .map(|job| {
                            let mut mem = MemorySink::new();
                            let st = backend.run(job, &mut mem)?;
                            Ok((mem.into_plots(), st))
                        })
                        .collect();
                    for res in results {
                        match res {
                            Ok((plots, st)) => {
                                for wf in plots {
                                    wf.replay_to(&mut sink).map_err(|e| {
                                        (
                                            checked.sources.clone(),
                                            vec![Diagnostic::error(
                                                sisim_source::code::E_IO_ERROR,
                                                format!(
                                                    "failed to write '{}': {e}",
                                                    out_path.display()
                                                ),
                                                sisim_source::Origin::synthetic(),
                                            )],
                                        )
                                    })?;
                                }
                                stats.push(st);
                            }
                            Err(diags) => return Err((checked.sources, diags)),
                        }
                    }
                } else {
                    for job in &checked.jobs {
                        match backend.run(job, &mut sink) {
                            Ok(st) => stats.push(st),
                            Err(diags) => return Err((checked.sources, diags)),
                        }
                    }
                }
                output_files.push(out_path);
            }
            OutputFormat::Csv => {
                let run_one_csv = |(idx, job): (usize, &SimJob)| -> JobCsvResult {
                    let suffix = match &job.label {
                        Some(l) if !l.is_empty() => format!("_{l}"),
                        _ if checked.jobs.len() > 1 => format!("_{idx}"),
                        _ => String::new(),
                    };
                    let out_path = out_dir.join(format!("{stem}{suffix}.csv"));
                    let mut sink = CsvSink::create(&out_path).map_err(|e| {
                        vec![Diagnostic::error(
                            sisim_source::code::E_IO_ERROR,
                            format!("cannot create '{}': {e}", out_path.display()),
                            sisim_source::Origin::synthetic(),
                        )]
                    })?;
                    let st = backend.run(job, &mut sink)?;
                    Ok((out_path, st))
                };
                if run_jobs_par {
                    let results: Vec<JobCsvResult> = checked
                        .jobs
                        .par_iter()
                        .enumerate()
                        .map(run_one_csv)
                        .collect();
                    for res in results {
                        match res {
                            Ok((p, st)) => {
                                output_files.push(p);
                                stats.push(st);
                            }
                            Err(diags) => return Err((checked.sources, diags)),
                        }
                    }
                } else {
                    for pair in checked.jobs.iter().enumerate() {
                        match run_one_csv(pair) {
                            Ok((p, st)) => {
                                output_files.push(p);
                                stats.push(st);
                            }
                            Err(diags) => return Err((checked.sources, diags)),
                        }
                    }
                }
            }
        }

        Ok(RunOutput {
            sources: checked.sources,
            stats,
            output_files,
            warnings: checked.warnings,
        })
    })
}

/// Run a single job directly into any caller-provided `WaveSink`.
pub fn run_job_with_sink(
    job: &SimJob,
    backend_kind: BackendKind,
    solver: SolverKind,
    sink: &mut dyn WaveSink,
) -> Result<RunStats, Vec<Diagnostic>> {
    let backend: Box<dyn Backend> = match backend_kind {
        BackendKind::Rust => Box::new(NativeBackend::new(solver)),
        BackendKind::Ngspice => Box::new(NgspiceBackend::new()),
    };
    backend.run(job, sink)
}

/// Fit a Touchstone `.sNp` file via Fast Relaxed Vector Fitting with passivity enforcement
/// and synthesize a standalone broadband SPICE `.SUBCKT` equivalent circuit file.
pub fn convert_touchstone_to_spice(
    input: &Path,
    out: &Path,
    subckt_name: &str,
    z0_override: Option<f64>,
    reference_pins: bool,
    order: usize,
) -> Result<sisim_fit::FitReport, String> {
    convert_touchstone_to_spice_with_threads(
        input,
        out,
        subckt_name,
        z0_override,
        reference_pins,
        order,
        0,
    )
}

/// Fit a Touchstone `.sNp` file using an explicit worker thread count (`0` = auto, `1` = single-threaded).
pub fn convert_touchstone_to_spice_with_threads(
    input: &Path,
    out: &Path,
    subckt_name: &str,
    z0_override: Option<f64>,
    reference_pins: bool,
    order: usize,
    threads: usize,
) -> Result<sisim_fit::FitReport, String> {
    install_pool(threads, || {
        let net = sisim_touchstone::parse_file(input)
            .map_err(|e| format!("failed to parse Touchstone '{}': {e}", input.display()))?;
        let cfg = sisim_fit::FitConfig {
            order,
            ..sisim_fit::FitConfig::default()
        };
        let model = sisim_fit::fit_network(&net, z0_override, &cfg)
            .map_err(|e| format!("vector fitting failed for '{}': {e}", input.display()))?;
        let spice_text = model.to_spice_subcircuit(subckt_name, reference_pins);
        if let Some(parent) = out.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)
                .map_err(|e| format!("cannot create output dir '{}': {e}", parent.display()))?;
        }
        fs::write(out, spice_text)
            .map_err(|e| format!("cannot write SPICE subcircuit '{}': {e}", out.display()))?;
        Ok(model.report)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use sisim_wave::compare_waveforms;

    #[test]
    fn parallel_and_serial_alter_foster_are_bit_identical() {
        let tmp_dir =
            std::env::temp_dir().join(format!("sisim_par_det_test_{}", std::process::id()));
        let _ = fs::create_dir_all(&tmp_dir);
        let deck_path = tmp_dir.join("alter_foster.sp");

        // Build a deck with a multi-pole Foster bank + .ALTER sweep to exercise both
        // intra-job Foster parallelism and inter-job .ALTER Rayon parallelism.
        let mut deck = String::from(
            "* Bit-identical determinism check (mt=1 vs mt=4)\n\
             .param rload=50\n\
             V1 in 0 PULSE(0 1 1n 0.2n 0.2n 2n 4n)\n\
             Rsrc in n1 25\n\
             Rload out 0 rload\n\
             C1 out 0 2p\n",
        );
        // Add 256 Foster VCCS devices (each with 260 poles => 66560 terms >= 65536 parallel threshold)
        for i in 0..256 {
            deck.push_str(&format!("Gf{i} out 0 FOSTER in 0 1e-5 0"));
            for p in 1..=260 {
                let pre = -(p as f64) * 5e8 - (i as f64) * 1e7;
                let pim = (p as f64) * 2e9;
                let rre = 1e4 / (p as f64);
                let rim = -5e3 / (p as f64);
                deck.push_str(&format!(" ({rre:.4e} {rim:.4e} {pre:.4e} {pim:.4e})"));
            }
            deck.push('\n');
        }
        deck.push_str(
            ".tran 50p 250p\n\
             .probe v(in) v(out)\n\
             .alter\n\
             .param rload=75\n\
             .alter\n\
             .param rload=100\n\
             .end\n",
        );
        fs::write(&deck_path, &deck).unwrap();

        let (plots_1, stats_1) =
            run_netlist_to_memory_with_threads(&deck_path, BackendKind::Rust, NativeSolver::Klu, 1)
                .expect("serial run should succeed");
        let (plots_4, stats_4) =
            run_netlist_to_memory_with_threads(&deck_path, BackendKind::Rust, NativeSolver::Klu, 4)
                .expect("parallel run should succeed");

        let _ = fs::remove_dir_all(&tmp_dir);

        assert_eq!(plots_1.len(), 3);
        assert_eq!(plots_4.len(), 3);
        assert_eq!(stats_1.len(), 3);
        assert_eq!(stats_4.len(), 3);

        for idx in 0..3 {
            assert_eq!(plots_1[idx].time, plots_4[idx].time);
            assert_eq!(
                plots_1[idx].data, plots_4[idx].data,
                "job[{idx}] raw waveform arrays not bit-identical between mt=1 and mt=4"
            );
            let rep = compare_waveforms(&plots_1[idx], &plots_4[idx]).unwrap();
            assert_eq!(
                rep.overall_max_abs_diff, 0.0,
                "job[{idx}] diverged between mt=1 and mt=4: max_abs_diff={}",
                rep.overall_max_abs_diff
            );
        }
    }
}
