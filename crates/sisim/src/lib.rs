// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

mod four;
pub mod measure;

use std::fs;
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use sisim_engine::{NativeBackend, SolverKind};
use sisim_ir::{Backend, MeasureDomain, RunStats, SimJob};
use sisim_ngspice::NgspiceBackend;
use sisim_source::{Diagnostic, SourceMap};
use sisim_wave::{
    CsvSink, MeasureRecord, MemorySink, RawSink, WaveSink, Waveforms, format_mt0,
    format_print_table,
};

pub use crate::measure::{evaluate_job_measures, measure_file_ext};

pub use sisim_engine::SolverKind as NativeSolver;
pub use sisim_engine::{
    DEFAULT_MAX_AUTO_THREADS, check_ami_model, install_pool, par_enabled, resolve_num_threads,
};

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
    pub measurements: Vec<Vec<MeasureRecord>>,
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

fn add_fourier_report(job: &SimJob, wf: Option<&Waveforms>, st: &mut RunStats) {
    if !job.four.is_empty()
        && let Some(w) = wf
    {
        st.extra_outputs.push(sisim_ir::ExtraOutput {
            rel_path: "*.four".into(),
            bytes: four::report(w, &job.four).into_bytes(),
        });
    }
}

type JobMemResult = Result<(Vec<Waveforms>, RunStats), Vec<Diagnostic>>;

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
                    let mut st = backend.run(job, &mut sink)?;
                    let plots = sink.into_plots();
                    add_fourier_report(job, plots.first(), &mut st);
                    if !job.measures.is_empty() {
                        st.measures = evaluate_job_measures(job, plots.first(), &st.measures);
                    }
                    Ok((plots, st))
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

        let mut plots = Vec::with_capacity(checked.jobs.len());
        let mut stats = Vec::with_capacity(checked.jobs.len());
        for job in &checked.jobs {
            let mut sink = MemorySink::new();
            match backend.run(job, &mut sink) {
                Ok(mut st) => {
                    let job_plots = sink.into_plots();
                    add_fourier_report(job, job_plots.first(), &mut st);
                    if !job.measures.is_empty() {
                        st.measures = evaluate_job_measures(job, job_plots.first(), &st.measures);
                    }
                    plots.extend(job_plots);
                    stats.push(st);
                }
                Err(diags) => return Err((checked.sources, diags)),
            }
        }
        Ok((plots, stats))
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
        let mut measurements: Vec<Vec<MeasureRecord>> = Vec::with_capacity(checked.jobs.len());
        let run_jobs_par = checked.jobs.len() > 1 && par_enabled();

        let job_needs_postproc = |job: &SimJob| -> bool {
            !job.four.is_empty()
                || !job.measures.is_empty()
                || job
                    .prints
                    .iter()
                    .any(|p| p.domain != MeasureDomain::StatEye && !p.probe_indices.is_empty())
        };

        let emit_postproc = |idx: usize,
                             job: &SimJob,
                             st: &mut RunStats,
                             wf: Option<&Waveforms>,
                             output_files: &mut Vec<PathBuf>,
                             measurements: &mut Vec<Vec<MeasureRecord>>|
         -> Result<(), Box<Diagnostic>> {
            let suffix = match &job.label {
                Some(l) if !l.is_empty() => format!("_{l}"),
                _ if checked.jobs.len() > 1 => format!("_{idx}"),
                _ => String::new(),
            };
            // Write extra outputs produced by backend (e.g. `.LIN` `.sNp` or `.STATEYE` `printSte/`)
            add_fourier_report(job, wf, st);
            for extra in &st.extra_outputs {
                let target = if let Some(ext) = extra.rel_path.strip_prefix("*.") {
                    out_dir.join(format!("{stem}{suffix}.{ext}"))
                } else {
                    out_dir.join(&extra.rel_path)
                };
                if let Some(parent) = target.parent()
                    && !parent.as_os_str().is_empty()
                {
                    fs::create_dir_all(parent).map_err(|e| {
                        Box::new(Diagnostic::error(
                            sisim_source::code::E_IO_ERROR,
                            format!("cannot create '{}': {e}", parent.display()),
                            sisim_source::Origin::synthetic(),
                        ))
                    })?;
                }
                fs::write(&target, &extra.bytes).map_err(|e| {
                    Box::new(Diagnostic::error(
                        sisim_source::code::E_IO_ERROR,
                        format!("cannot write '{}': {e}", target.display()),
                        sisim_source::Origin::synthetic(),
                    ))
                })?;
                output_files.push(target);
            }
            // Evaluate and write `.MEASURE` results
            let recs = if !job.measures.is_empty() {
                let r = evaluate_job_measures(job, wf, &st.measures);
                st.measures = r.clone();
                let ext = measure_file_ext(job);
                let mt_path = out_dir.join(format!("{stem}{suffix}.{ext}"));
                let title = job.label.as_deref().unwrap_or(&job.title);
                let txt = format_mt0(title, idx + 1, job.options.temp_c, &r);
                fs::write(&mt_path, txt).map_err(|e| {
                    Box::new(Diagnostic::error(
                        sisim_source::code::E_IO_ERROR,
                        format!("cannot write '{}': {e}", mt_path.display()),
                        sisim_source::Origin::synthetic(),
                    ))
                })?;
                output_files.push(mt_path);
                r
            } else {
                Vec::new()
            };
            measurements.push(recs);

            // Write `.PRINT` tabular files (non-STATEYE)
            if let Some(w) = wf {
                let mut print_cols: Vec<usize> = Vec::new();
                for pr in &job.prints {
                    if pr.domain != MeasureDomain::StatEye {
                        for &ci in &pr.probe_indices {
                            if !print_cols.contains(&ci) {
                                print_cols.push(ci);
                            }
                        }
                    }
                }
                if !print_cols.is_empty() {
                    let pr_path = out_dir.join(format!("{stem}{suffix}.print"));
                    let table = format_print_table(w, &print_cols);
                    fs::write(&pr_path, table).map_err(|e| {
                        Box::new(Diagnostic::error(
                            sisim_source::code::E_IO_ERROR,
                            format!("cannot write '{}': {e}", pr_path.display()),
                            sisim_source::Origin::synthetic(),
                        ))
                    })?;
                    output_files.push(pr_path);
                }
            }
            Ok(())
        };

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
                    for (idx, (job, res)) in checked.jobs.iter().zip(results).enumerate() {
                        match res {
                            Ok((plots, mut st)) => {
                                if let Err(d) = emit_postproc(
                                    idx,
                                    job,
                                    &mut st,
                                    plots.first(),
                                    &mut output_files,
                                    &mut measurements,
                                ) {
                                    return Err((checked.sources, vec![*d]));
                                }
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
                    for (idx, job) in checked.jobs.iter().enumerate() {
                        if job_needs_postproc(job) {
                            let mut mem = MemorySink::new();
                            let mut st = match backend.run(job, &mut mem) {
                                Ok(s) => s,
                                Err(diags) => return Err((checked.sources, diags)),
                            };
                            let plots = mem.into_plots();
                            if let Err(d) = emit_postproc(
                                idx,
                                job,
                                &mut st,
                                plots.first(),
                                &mut output_files,
                                &mut measurements,
                            ) {
                                return Err((checked.sources, vec![*d]));
                            }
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
                        } else {
                            let mut st = match backend.run(job, &mut sink) {
                                Ok(s) => s,
                                Err(diags) => return Err((checked.sources, diags)),
                            };
                            if let Err(d) = emit_postproc(
                                idx,
                                job,
                                &mut st,
                                None,
                                &mut output_files,
                                &mut measurements,
                            ) {
                                return Err((checked.sources, vec![*d]));
                            }
                            stats.push(st);
                        }
                    }
                }
                output_files.push(out_path);
            }
            OutputFormat::Csv => {
                type JobCsvMemResult =
                    Result<(PathBuf, RunStats, Option<Waveforms>), Vec<Diagnostic>>;
                let run_one_csv = |(idx, job): (usize, &SimJob)| -> JobCsvMemResult {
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
                    if job_needs_postproc(job) {
                        let mut mem = MemorySink::new();
                        let st = backend.run(job, &mut mem)?;
                        let plots = mem.into_plots();
                        if let Some(w) = plots.first() {
                            w.replay_to(&mut sink).map_err(|e| {
                                vec![Diagnostic::error(
                                    sisim_source::code::E_IO_ERROR,
                                    format!("failed to write '{}': {e}", out_path.display()),
                                    sisim_source::Origin::synthetic(),
                                )]
                            })?;
                        }
                        Ok((out_path, st, plots.into_iter().next()))
                    } else {
                        let st = backend.run(job, &mut sink)?;
                        Ok((out_path, st, None))
                    }
                };
                if run_jobs_par {
                    let results: Vec<JobCsvMemResult> = checked
                        .jobs
                        .par_iter()
                        .enumerate()
                        .map(run_one_csv)
                        .collect();
                    for (idx, (job, res)) in checked.jobs.iter().zip(results).enumerate() {
                        match res {
                            Ok((p, mut st, wf)) => {
                                if let Err(d) = emit_postproc(
                                    idx,
                                    job,
                                    &mut st,
                                    wf.as_ref(),
                                    &mut output_files,
                                    &mut measurements,
                                ) {
                                    return Err((checked.sources, vec![*d]));
                                }
                                output_files.push(p);
                                stats.push(st);
                            }
                            Err(diags) => return Err((checked.sources, diags)),
                        }
                    }
                } else {
                    for (idx, job) in checked.jobs.iter().enumerate() {
                        match run_one_csv((idx, job)) {
                            Ok((p, mut st, wf)) => {
                                if let Err(d) = emit_postproc(
                                    idx,
                                    job,
                                    &mut st,
                                    wf.as_ref(),
                                    &mut output_files,
                                    &mut measurements,
                                ) {
                                    return Err((checked.sources, vec![*d]));
                                }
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
            measurements,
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

/// Assess IEEE 370-2020 passivity, reciprocity, and causality quality metrics on a Touchstone file.
pub fn assess_touchstone_quality(
    input: &Path,
    z0_override: Option<f64>,
) -> Result<sisim_fit::NetworkQualityReport, String> {
    let net = sisim_touchstone::parse_file(input)
        .map_err(|e| format!("failed to parse Touchstone '{}': {e}", input.display()))?;
    sisim_fit::assess_network_quality(&net, z0_override)
        .map_err(|e| format!("quality check failed for '{}': {e}", input.display()))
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

    #[test]
    fn clock_jitter_and_slew() {
        let path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../cases/stimulus/clock_jitter.sp");
        let (_, stats) =
            run_netlist_to_memory_with_threads(&path, BackendKind::Rust, NativeSolver::Klu, 1)
                .unwrap();
        let results = &stats[0].measures;
        // The first crossing fixes the phase. The remaining offsets from
        // a 220 MHz clock are -6/11, -1/11 and -7/11 ns.
        let expected = [
            ("period_pp", 1e-9),
            ("tie_pp", 2e-9 / 3.0),
            ("ref_pp", 6e-9 / 11.0),
            ("both_pp", 38e-9 / 23.0),
            ("fall_pp", 0.0),
            ("slew", 1e9),
            ("down", -1e9),
            ("latest", 9.5e-9),
            ("second_rev", 9.5e-9),
            ("span", 8.5e-9),
        ];
        assert_eq!(results.len(), expected.len());
        for (result, (name, value)) in results.iter().zip(expected) {
            assert_eq!(result.name, name);
            let actual = result.value.unwrap();
            assert!(
                (actual - value).abs() <= 1e-18 + 1e-8 * value.abs(),
                "{name}: {actual} vs {value}"
            );
        }
    }

    #[test]
    fn measure_windows_and_invalid_jitter() {
        let path = std::env::temp_dir().join(format!("sisim_window_{}.sp", std::process::id()));
        let deck = "* Windowed measurements\nV1 a 0 PWL(0 0 1n 1 2n 0)\nR1 a 0 1k\n.tran 10p 2n\n";
        fs::write(
            &path,
            format!(
                "{deck}.meas t WHEN v(a)=0.5 FROM=1n\n\
            .meas v FIND v(a) AT=0.5n FROM=1n\n\
            .meas j PPJITTER v(a) VAL=0.5\n\
            .meas d DERIV('v(a)') FROM=1n WHEN v(a)=0.5 FALL=LAST\n\
            .meas m FIND v(a) WHEN v(a)=0.5 TO=1n FALL=1\n.end\n"
            ),
        )
        .unwrap();
        let (_, stats) =
            run_netlist_to_memory_with_threads(&path, BackendKind::Rust, NativeSolver::Klu, 1)
                .unwrap();
        let r = &stats[0].measures;
        assert_eq!(r.len(), 5);
        assert!((r[0].value.unwrap() - 1.5e-9).abs() < 1e-18);
        assert_eq!(r[1].value, None);
        assert_eq!(r[2].value, None);
        assert!((r[3].value.unwrap() + 1e9).abs() < 1.0);
        assert_eq!(r[4].value, None);
        for options in [
            "EDGE=rise",
            "VAL=0.5 TYPE=bad",
            "VAL=0.5 EDGE=bad",
            "VAL=0.5 REF_FREQ=0",
        ] {
            fs::write(
                &path,
                format!("{deck}.meas tran j PPJITTER v(a) {options}\n.end\n"),
            )
            .unwrap();
            assert!(check_netlist(&path).is_err(), "{options}");
        }
        fs::remove_file(path).unwrap();
    }

    #[test]
    fn measure_tran_and_print_end_to_end() {
        let tmp_dir = std::env::temp_dir().join(format!("sisim_meas_test_{}", std::process::id()));
        let _ = fs::create_dir_all(&tmp_dir);
        let deck_path = tmp_dir.join("rc_meas.sp");
        let out_dir = tmp_dir.join("out");

        // R=1k, C=1n => tau=1u; 10-90% rise time = tau*ln(9) = 2.1972u; 50% delay = tau*ln(2) = 0.6931u
        let deck = "* RC Step .MEASURE + .PRINT test\n\
             V1 in 0 PULSE(0 1 1u 1n 1n 10u 20u)\n\
             R1 in out 1k\n\
             C1 out 0 1n\n\
             .tran 10n 10u\n\
             .probe tran v(in) v(out)\n\
             .print tran v(in) v(out)\n\
             .measure tran t_delay TRIG v(in) VAL=0.5 RISE=1 TARG v(out) VAL=0.5 RISE=1\n\
             .measure tran trise TRIG v(out) VAL=0.1 RISE=1 TARG v(out) VAL=0.9 RISE=1\n\
             .measure tran v_peak MAX v(out) FROM=1u TO=10u\n\
             .measure tran t_half WHEN v(out)=0.5 RISE=1\n\
             .measure tran ratio PARAM='trise / t_delay'\n\
             .end\n";
        fs::write(&deck_path, deck).unwrap();

        let cfg = RunConfig {
            out_dir: Some(out_dir.clone()),
            threads: 1,
            ..RunConfig::default()
        };
        let res = run_netlist(&deck_path, &cfg).expect("measure run should succeed");
        let meas = &res.measurements[0];
        let get = |name: &str| {
            meas.iter()
                .find(|r| r.name == name)
                .and_then(|r| r.value)
                .expect(name)
        };
        let t_delay = get("t_delay");
        let trise = get("trise");
        let v_peak = get("v_peak");
        let t_half = get("t_half");
        let ratio = get("ratio");

        assert!((t_delay - 0.6931e-6).abs() < 15e-9, "t_delay={t_delay}");
        assert!((trise - 2.1972e-6).abs() < 30e-9, "trise={trise}");
        assert!((v_peak - 1.0).abs() < 5e-3, "v_peak={v_peak}");
        assert!((t_half - 1.6931e-6).abs() < 15e-9, "t_half={t_half}");
        assert!((ratio - trise / t_delay).abs() < 1e-9);
        assert!(out_dir.join("rc_meas.mt0").exists());
        assert!(out_dir.join("rc_meas.print").exists());
        let _ = fs::remove_dir_all(&tmp_dir);
    }

    #[test]
    fn ac_and_lin_sparam_extraction_matches_analytic() {
        let tmp_dir = std::env::temp_dir().join(format!("sisim_ac_test_{}", std::process::id()));
        let _ = fs::create_dir_all(&tmp_dir);
        let out_dir = tmp_dir.join("out");

        // 1. Analytic 1st-order RC low-pass filter: fc = 1/(2*pi*R*C) = 1 MHz (R=100, C=1.59155n)
        let ac_deck = tmp_dir.join("rc_ac.sp");
        fs::write(
            &ac_deck,
            "* RC AC test\n\
             V1 in 0 DC 0 AC 1 0\n\
             R1 in out 100\n\
             C1 out 0 1.59154943e-9\n\
             .ac dec 20 10k 100meg\n\
             .probe ac vdb(out) vp(out)\n\
             .measure ac f_3db WHEN vdb(out)=-3.0103 FALL=1\n\
             .end\n",
        )
        .unwrap();
        let res = run_netlist(
            &ac_deck,
            &RunConfig {
                out_dir: Some(out_dir.clone()),
                threads: 2,
                ..RunConfig::default()
            },
        )
        .expect("AC run should succeed");
        let f_3db = res.measurements[0]
            .iter()
            .find(|r| r.name == "f_3db")
            .and_then(|r| r.value)
            .expect("f_3db");
        assert!(
            (f_3db - 1.0e6).abs() / 1.0e6 < 0.02,
            "expected f_3db ~ 1 MHz, got {f_3db}"
        );

        // 2. `.LIN` 2-port series 50-Ohm resistor between Z0=50 ports:
        //    Exact S11 = S22 = 1/3, S21 = S12 = 2/3 across all frequencies!
        let lin_deck = tmp_dir.join("series_r_lin.sp");
        fs::write(
            &lin_deck,
            "* Series 50-Ohm .LIN S-parameter extraction\n\
             P1 p1 0 PORT=1 Z0=50\n\
             Rser p1 p2 50\n\
             P2 p2 0 PORT=2 Z0=50\n\
             .lin sparcalc=1 filename=series_r format=ri\n\
             .ac lin 11 100meg 10g\n\
             .end\n",
        )
        .unwrap();
        let _ = run_netlist(
            &lin_deck,
            &RunConfig {
                out_dir: Some(out_dir.clone()),
                threads: 2,
                ..RunConfig::default()
            },
        )
        .expect("LIN run should succeed");
        let s2p = out_dir.join("series_r.s2p");
        assert!(s2p.exists(), "expected exported Touchstone series_r.s2p");
        let net = sisim_touchstone::parse_file(&s2p).expect("parse exported s2p");
        assert_eq!(net.num_ports, 2);
        assert_eq!(net.freqs_hz.len(), 11);
        for fi in 0..net.freqs_hz.len() {
            let s11 = net.get(fi, 0, 0);
            let s21 = net.get(fi, 1, 0);
            assert!((s11.re - 1.0 / 3.0).abs() < 1e-6 && s11.im.abs() < 1e-6);
            assert!((s21.re - 2.0 / 3.0).abs() < 1e-6 && s21.im.abs() < 1e-6);
        }
        let _ = fs::remove_dir_all(&tmp_dir);
    }

    #[test]
    fn stateye_with_synthetic_ami_cdylib_and_builtin_ffe_dfe() {
        let tmp_dir =
            std::env::temp_dir().join(format!("sisim_stateye_ami_test_{}", std::process::id()));
        let _ = fs::create_dir_all(&tmp_dir);
        let out_dir = tmp_dir.join("out");

        // 1. Compile a tiny clean-room synthetic Rust cdylib exporting AMI_Init / AMI_GetWave / AMI_Close
        //    that acts as a 1.5x gain Rx amplifier in AMI_GetWave.
        let plugin_rs = tmp_dir.join("synth_rx_ami.rs");
        let plugin_so = tmp_dir.join(if cfg!(target_os = "macos") {
            "libsynth_rx_ami.dylib"
        } else {
            "libsynth_rx_ami.so"
        });
        fs::write(
            &plugin_rs,
            r#"
use std::ffi::{c_char, c_double, c_long, c_void};

#[unsafe(no_mangle)]
pub unsafe extern "C" fn AMI_Init(
    _impulse_matrix: *mut c_double,
    _row_size: c_long,
    _aggressors: c_long,
    _sample_interval: c_double,
    _bit_time: c_double,
    _ami_parameters_in: *const c_char,
    ami_parameters_out: *mut *mut c_char,
    ami_memory_handle: *mut *mut c_void,
    msg: *mut *mut c_char,
) -> c_long {
    static OUT: &[u8] = b"(synth_rx (Gain 1.5))\0";
    static MSG: &[u8] = b"synth_rx init ok\0";
    if !ami_parameters_out.is_null() {
        unsafe { *ami_parameters_out = OUT.as_ptr() as *mut c_char; }
    }
    if !ami_memory_handle.is_null() {
        unsafe { *ami_memory_handle = std::ptr::dangling_mut::<c_void>(); }
    }
    if !msg.is_null() {
        unsafe { *msg = MSG.as_ptr() as *mut c_char; }
    }
    1
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn AMI_GetWave(
    wave: *mut c_double,
    wave_size: c_long,
    _clock_times: *mut c_double,
    ami_parameters_out: *mut *mut c_char,
    _ami_memory: *mut c_void,
) -> c_long {
    static OUT: &[u8] = b"(synth_rx (Gain 1.5))\0";
    if !wave.is_null() && wave_size > 0 {
        let slice = unsafe { std::slice::from_raw_parts_mut(wave, wave_size as usize) };
        for x in slice {
            *x *= 1.5;
        }
    }
    if !ami_parameters_out.is_null() {
        unsafe { *ami_parameters_out = OUT.as_ptr() as *mut c_char; }
    }
    1
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn AMI_Close(_ami_memory: *mut c_void) -> c_long {
    1
}
"#,
        )
        .unwrap();
        let compile_status = std::process::Command::new("rustc")
            .args([
                "--edition=2024",
                "--crate-type=cdylib",
                "-O",
                plugin_rs.to_str().unwrap(),
                "-o",
                plugin_so.to_str().unwrap(),
            ])
            .status()
            .expect("invoke rustc for synthetic AMI cdylib");
        assert!(compile_status.success(), "rustc cdylib compile failed");

        let ami_file = tmp_dir.join("synth_rx.ami");
        fs::write(
            &ami_file,
            "(synth_rx\n\
               (Reserved_Parameters\n\
                 (AMI_Version (Usage Info) (Type String) (Value \"7.2\"))\n\
                 (Init_Returns_Impulse (Usage Info) (Type Boolean) (Value True))\n\
                 (GetWave_Exists (Usage Info) (Type Boolean) (Value True))\n\
                 (Ignore_Bits (Usage Info) (Type Integer) (Value 10))\n\
               )\n\
               (Model_Specific\n\
                 (Gain (Usage In) (Type Float) (Value 1.5))\n\
               )\n\
             )\n",
        )
        .unwrap();

        // Verify `check_ami_model` via isolated `sisim-ami-worker`
        let summary = check_ami_model(&plugin_so, &ami_file, 100e-12, 64)
            .expect("check_ami_model should pass on synthetic cdylib");
        assert!(summary.contains("AMI OK: root='synth_rx'"), "{summary}");
        assert!(summary.contains("AMI_Close(status=1)"), "{summary}");

        // 2. Run `.STATEYE` on a lossy RC channel: baseline vs synthetic Rx AMI vs built-in FFE+DFE
        let base_deck = tmp_dir.join("eye_base.sp");
        fs::write(
            &base_deck,
            "* Baseline StatEye RC channel\n\
             P1 in 0 PORT=1 Z0=50 LFSR 0 1.0 0 10p 10p 10g 80 [7,6]\n\
             R1 in out 50\n\
             C1 out 0 0.6p\n\
             P2 out 0 PORT=2 Z0=1e9\n\
             .stateye T=100p TRF=10p INCIDENT_PORT=1 PROBE_PORT=2 MAX_BITS=600 IGNORE_BITS=20 SAMPLES_PER_UI=64 V_BINS=100\n\
             .print stateye eye(2)\n\
             .measure stateye heye_base Heye 2\n\
             .measure stateye veye_base Veye 2\n\
             .end\n",
        )
        .unwrap();
        let res_base = run_netlist(
            &base_deck,
            &RunConfig {
                out_dir: Some(out_dir.join("base")),
                threads: 2,
                ..RunConfig::default()
            },
        )
        .expect("baseline stateye should succeed");
        let get_m = |res: &RunOutput, name: &str| -> f64 {
            res.measurements[0]
                .iter()
                .find(|r| r.name == name)
                .and_then(|r| r.value)
                .unwrap_or(0.0)
        };
        let heye_base = get_m(&res_base, "heye_base");
        let veye_base = get_m(&res_base, "veye_base");
        assert!(
            heye_base > 30e-12 && veye_base > 0.1,
            "base h={heye_base} v={veye_base}"
        );
        assert!(out_dir.join("base/printSte/data_map_2").exists());

        // Same channel with synthetic 1.5x Rx AMI plugin
        let ami_deck = tmp_dir.join("eye_ami.sp");
        fs::write(
            &ami_deck,
            format!(
                "* StatEye with synthetic Rx AMI cdylib\n\
                 P1 in 0 PORT=1 Z0=50 LFSR 0 1.0 0 10p 10p 10g 80 [7,6]\n\
                 R1 in out 50\n\
                 C1 out 0 0.6p\n\
                 P2 out 0 PORT=2 Z0=1e9 AMI_REMOVE_DC_OFFSET=1 AMI_OBJ='{}' AMI_PARAM='{}'\n\
                 .stateye T=100p TRF=10p INCIDENT_PORT=1 PROBE_PORT=2 MAX_BITS=600 IGNORE_BITS=20 SAMPLES_PER_UI=64 V_BINS=100\n\
                 .measure stateye heye_ami Heye 2\n\
                 .measure stateye veye_ami Veye 2\n\
                 .end\n",
                plugin_so.display(),
                ami_file.display()
            ),
        )
        .unwrap();
        let res_ami = run_netlist(
            &ami_deck,
            &RunConfig {
                out_dir: Some(out_dir.join("ami")),
                threads: 2,
                ..RunConfig::default()
            },
        )
        .expect("AMI stateye should succeed");
        let veye_ami = get_m(&res_ami, "veye_ami");
        assert!(
            veye_ami > 1.35 * veye_base,
            "expected 1.5x Rx AMI gain to enlarge veye: base={veye_base}, ami={veye_ami}"
        );

        // Same channel with built-in P-port Tx FFE + Rx DFE in pure statistical mode
        let eq_deck = tmp_dir.join("eye_eq.sp");
        fs::write(
            &eq_deck,
            "* StatEye with built-in Tx FFE and Rx DFE\n\
             P1 in 0 PORT=1 Z0=50 LFSR 0 1.0 0 10p 10p 10g 80 [7,6] FFE=\"1.0,-0.2\"\n\
             R1 in out 50\n\
             C1 out 0 0.6p\n\
             P2 out 0 PORT=2 Z0=1e9 DFE=\"0.08\"\n\
             .stateye T=100p TRF=10p INCIDENT_PORT=1 PROBE_PORT=2 STAT_ONLY=1 SAMPLES_PER_UI=64 V_BINS=100\n\
             .measure stateye heye_eq Heye 2\n\
             .measure stateye veye_eq Veye 2\n\
             .end\n",
        )
        .unwrap();
        let res_eq = run_netlist(
            &eq_deck,
            &RunConfig {
                out_dir: Some(out_dir.join("eq")),
                threads: 2,
                ..RunConfig::default()
            },
        )
        .expect("built-in FFE/DFE statistical stateye should succeed");
        let heye_eq = get_m(&res_eq, "heye_eq");
        let veye_eq = get_m(&res_eq, "veye_eq");
        assert!(
            heye_eq > 30e-12 && veye_eq > 0.1,
            "eq h={heye_eq} v={veye_eq}"
        );

        let _ = fs::remove_dir_all(&tmp_dir);
    }

    #[test]
    fn milestone3_dispersive_wline_deembed_and_power_aware_ibis() {
        let tmp_dir = std::env::temp_dir().join(format!("sisim_m3_test_{}", std::process::id()));
        let _ = fs::create_dir_all(&tmp_dir);
        let out_dir = tmp_dir.join("out");

        // 1. Dispersive W-line (Rs skin effect + Gd Djordjevic-Sarkar) in .AC and .TRAN
        let w_ac_deck = tmp_dir.join("w_disp_ac.sp");
        fs::write(
            &w_ac_deck,
            "* Dispersive W-line AC attenuation test\n\
             P1 n1 0 PORT=1 Z0=50\n\
             W1 n1 0 n2 0 N=1 L=0.1 RLGCMODEL=wmod\n\
             .model wmod W MODELTYPE=RLGC N=1 L0=250n C0=100p R0=5.0 G0=0 Rs=2e-3 Gd=1e-11\n\
             P2 n2 0 PORT=2 Z0=50\n\
             .lin sparcalc=1 filename=w_disp format=ri\n\
             .ac lin 11 100meg 10g\n\
             .end\n",
        )
        .unwrap();
        let _ = run_netlist(
            &w_ac_deck,
            &RunConfig {
                out_dir: Some(out_dir.join("w_ac")),
                threads: 2,
                ..RunConfig::default()
            },
        )
        .expect("dispersive W-line AC/.LIN should succeed");
        let w_s2p = out_dir.join("w_ac/w_disp.s2p");
        assert!(w_s2p.exists());
        let q = assess_touchstone_quality(&w_s2p, None).expect("quality assessment");
        assert!(
            q.passivity_pass && q.reciprocity_pass,
            "{}",
            q.format_summary()
        );
        let w_net = sisim_touchstone::parse_file(&w_s2p).unwrap();
        let s21_lo = w_net.get(0, 1, 0);
        let s21_hi = w_net.get(w_net.freqs_hz.len() - 1, 1, 0);
        assert!(
            s21_hi.norm() < s21_lo.norm() && s21_hi.norm() > 0.3,
            "expected frequency-dependent skin+dielectric attenuation: lo={} hi={}",
            s21_lo.norm(),
            s21_hi.norm()
        );

        // Transient step through the same dispersive W-line (uses DVF delayed passive SParamRuntime)
        let w_tran_deck = tmp_dir.join("w_disp_tran.sp");
        fs::write(
            &w_tran_deck,
            "* Dispersive W-line TRAN step test\n\
             V1 src 0 PWL(0 0 100p 0 150p 1.0 3n 1.0)\n\
             Rs src n1 50\n\
             W1 n1 0 n2 0 N=1 L=0.1 RLGCMODEL=wmod\n\
             .model wmod W MODELTYPE=RLGC N=1 L0=250n C0=100p R0=5.0 G0=0 Rs=2e-3 Gd=1e-11\n\
             Rl n2 0 50\n\
             .tran 10p 2.5n\n\
             .measure tran t_arr WHEN v(n2)=0.25 RISE=1\n\
             .measure tran v_end FIND v(n2) AT=2.4n\n\
             .end\n",
        )
        .unwrap();
        let res_wtran = run_netlist(
            &w_tran_deck,
            &RunConfig {
                out_dir: Some(out_dir.join("w_tran")),
                threads: 2,
                ..RunConfig::default()
            },
        )
        .expect("dispersive W-line TRAN should succeed");
        let t_arr = res_wtran.measurements[0]
            .iter()
            .find(|r| r.name == "t_arr")
            .and_then(|r| r.value)
            .expect("t_arr");
        let v_end = res_wtran.measurements[0]
            .iter()
            .find(|r| r.name == "v_end")
            .and_then(|r| r.value)
            .expect("v_end");
        assert!(
            (t_arr - 625e-12).abs() < 80e-12,
            "expected t_arr ~ 625 ps, got {t_arr}"
        );
        assert!(
            (v_end - 0.4975).abs() < 0.02,
            "expected v_end ~ 0.4975 V, got {v_end}"
        );

        // 2. Power-Aware IBIS 5.0+ ([ISSO PU], [ISSO PD], [Composite Current]) driving inductive VDD rail
        let ibs_path = tmp_dir.join("pa_driver.ibs");
        fs::write(
            &ibs_path,
            "[IBIS Ver] 5.1\n\
             [File Name] pa_driver.ibs\n\
             [Component] PA_CHIP\n\
             [Manufacturer] SISim\n\
             [Package]\n\
             R_pkg 0.0 0.0 0.0\n\
             L_pkg 0.0 0.0 0.0\n\
             C_pkg 0.0 0.0 0.0\n\
             [Pin] signal_name model_name\n\
             1 DQ0 PA_DRV\n\
             [Diff Pin] inv_pin vdiff tdelay_typ tdelay_min tdelay_max\n\
             1 2 0.1 0n 0n 0n\n\
             [Model] PA_DRV\n\
             Model_type Output\n\
             C_comp 1.0p 1.0p 1.0p\n\
             [Voltage Range] 1.0 1.0 1.0\n\
             [Pulldown]\n\
             -1.0 -0.040 -0.040 -0.040\n\
              0.0  0.000  0.000  0.000\n\
              1.0  0.040  0.040  0.040\n\
              2.0  0.080  0.080  0.080\n\
             [Pullup]\n\
             -1.0  0.040  0.040  0.040\n\
              0.0  0.000  0.000  0.000\n\
              1.0 -0.040 -0.040 -0.040\n\
              2.0 -0.080 -0.080 -0.080\n\
             [ISSO PU]\n\
             -0.5  0.060  0.060  0.060\n\
              0.0  0.040  0.040  0.040\n\
              0.3  0.025  0.025  0.025\n\
              0.6  0.010  0.010  0.010\n\
             [ISSO PD]\n\
             -0.5  0.060  0.060  0.060\n\
              0.0  0.040  0.040  0.040\n\
              0.3  0.025  0.025  0.025\n\
              0.6  0.010  0.010  0.010\n\
             [Rising Waveform]\n\
             R_fixture = 50\n\
             V_fixture = 0.0\n\
             0.0n  0.0  0.0  0.0\n\
             0.1n  0.33 0.33 0.33\n\
             0.2n  0.66 0.66 0.66\n\
             [Composite Current]\n\
             0.0n  0.000 0.000 0.000\n\
             0.08n 0.035 0.035 0.035\n\
             0.2n  0.014 0.014 0.014\n\
             [Falling Waveform]\n\
             R_fixture = 50\n\
             V_fixture = 1.0\n\
             0.0n  1.0  1.0  1.0\n\
             0.1n  0.67 0.67 0.67\n\
             0.2n  0.34 0.34 0.34\n\
             [Composite Current]\n\
             0.0n  0.000 0.000 0.000\n\
             0.08n 0.020 0.020 0.020\n\
             0.2n  0.000 0.000 0.000\n\
             [End]\n",
        )
        .unwrap();

        let pa_deck = tmp_dir.join("pa_ssn.sp");
        fs::write(
            &pa_deck,
            format!(
                "* Power-Aware IBIS 5.0+ SSN droop test\n\
                 Vdd_src vdd_pkg 0 DC 1.0\n\
                 Rpdn vdd_pkg vdd_mid 0.5\n\
                 Lpdn vdd_mid vdd_die 1.5n\n\
                 Cdecap vdd_die 0 20p\n\
                 Vin in 0 PWL(0 0 200p 0 220p 1.0 1.5n 1.0)\n\
                 B1 vdd_die 0 pad in file='{}' model='PA_DRV' typ=typ power=off\n\
                 Rload pad 0 50\n\
                 .tran 5p 1.2n\n\
                 .measure tran vdd_min MIN v(vdd_die)\n\
                 .measure tran vpad_hi FIND v(pad) AT=1.1n\n\
                 .end\n",
                ibs_path.display()
            ),
        )
        .unwrap();
        let res_pa = run_netlist(
            &pa_deck,
            &RunConfig {
                out_dir: Some(out_dir.join("pa")),
                threads: 1,
                ..RunConfig::default()
            },
        )
        .expect("power-aware IBIS 5.0+ run should succeed");
        let vdd_min = res_pa.measurements[0]
            .iter()
            .find(|r| r.name == "vdd_min")
            .and_then(|r| r.value)
            .expect("vdd_min");
        let vpad_hi = res_pa.measurements[0]
            .iter()
            .find(|r| r.name == "vpad_hi")
            .and_then(|r| r.value)
            .expect("vpad_hi");
        assert!(
            vdd_min < 0.96 && vdd_min > 0.60,
            "expected realistic PDN SSN droop below 0.96 V, got vdd_min={vdd_min}"
        );
        assert!(
            vpad_hi > 0.55 && vpad_hi < 0.75,
            "expected settled pad voltage ~ 0.66 V, got vpad_hi={vpad_hi}"
        );

        let _ = fs::remove_dir_all(&tmp_dir);
    }

    #[test]
    fn milestone4_field2d_solver_and_system_ibis_pkg_ebd_icm() {
        let tmp_dir = std::env::temp_dir().join(format!("sisim_m4_test_{}", std::process::id()));
        let _ = fs::create_dir_all(&tmp_dir);
        let out_dir = tmp_dir.join("out");

        // 1. 2D Field Solver (.MATERIAL / .SHAPE / .LAYERSTACK / .FSOPTIONS / W MODELTYPE=FieldSolver)
        //    50-Ohm symmetric stripline: b = 400 um, er = 4.0, w = 135 um, t = 35 um, length = 0.1 m (Td = 667 ps)
        let rlgc_out = out_dir.join("stripline_fs.rlgc");
        let _ = fs::create_dir_all(&out_dir);
        let fs_deck = tmp_dir.join("field2d_stripline.sp");
        fs::write(
            &fs_deck,
            format!(
                "* 2D FieldSolver stripline end-to-end test\n\
                 .material copper METAL CONDUCTIVITY=5.8e7 ROUGHNESS=0.4u\n\
                 .material fr4 DIELECTRIC DIELECTRIC=4.0 LOSSTANGENT=0.015\n\
                 .shape trace_rect RECTANGLE WIDTH=135u HEIGHT=35u\n\
                 .layerstack sl_stack STACK=(copper, 35u) STACK=(fr4, 400u) STACK=(copper, 35u)\n\
                 .fsoptions fs_hi ACCURACY=MEDIUM MAXFREQ=20g\n\
                 .model sl_mod W MODELTYPE=FieldSolver N=1 LAYERSTACK=sl_stack FSOPTIONS=fs_hi CONDUCTOR=(SHAPE=trace_rect, MATERIAL=copper, ORIGIN=(0, 217.5u)) RLGCFILE='{}'\n\
                 V1 src 0 PWL(0 0 100p 0 150p 1.0 3n 1.0)\n\
                 Rs src n1 50\n\
                 W1 n1 0 n2 0 N=1 L=0.1 RLGCMODEL=sl_mod\n\
                 Rl n2 0 50\n\
                 .tran 10p 2.0n\n\
                 .measure tran t_arr WHEN v(n2)=0.25 RISE=1\n\
                 .measure tran v_end FIND v(n2) AT=1.9n\n\
                 .end\n",
                rlgc_out.display()
            ),
        )
        .unwrap();
        let res_fs = run_netlist(
            &fs_deck,
            &RunConfig {
                out_dir: Some(out_dir.join("fs")),
                threads: 2,
                ..RunConfig::default()
            },
        )
        .expect("FieldSolver W-line TRAN should succeed");
        let t_arr = res_fs.measurements[0]
            .iter()
            .find(|r| r.name == "t_arr")
            .and_then(|r| r.value)
            .expect("t_arr");
        let v_end = res_fs.measurements[0]
            .iter()
            .find(|r| r.name == "v_end")
            .and_then(|r| r.value)
            .expect("v_end");
        // Expected arrival ~ 125 ps + 667 ps = 792 ps; DC voltage ~ 0.49 V
        assert!(
            (t_arr - 792e-12).abs() < 80e-12,
            "expected FieldSolver stripline t_arr ~ 792 ps, got {t_arr}"
        );
        assert!(
            v_end > 0.45 && v_end < 0.52,
            "expected matched stripline v_end ~ 0.49 V, got {v_end}"
        );
        assert!(
            rlgc_out.exists(),
            "expected RLGCFILE export from FieldSolver"
        );

        // 2. System-level .PKG, .EBD, .ICM, and .IBIS cards elaborated & simulated cleanly
        let pkg_file = tmp_dir.join("test.pkg");
        fs::write(
            &pkg_file,
            "[Define Package Model] PKG1\n\
             [Number of Pins] 1\n\
             [Pin Numbers]\n\
             A1\n\
             [Model Data]\n\
             [Resistance Matrix] Full_matrix\n\
             [Row] A1\n\
             0.2\n\
             [Inductance Matrix] Full_matrix\n\
             [Row] A1\n\
             1.0n\n\
             [Capacitance Matrix] Full_matrix\n\
             [Row] A1\n\
             0.4p\n\
             [End Model Data]\n\
             [End Package Model]\n",
        )
        .unwrap();
        let ebd_file = tmp_dir.join("test.ebd");
        fs::write(
            &ebd_file,
            "[Begin Board Description] BRD1\n\
             [Pin List] signal_name\n\
             J1 SIG0\n\
             [Path Description] SIG0_PATH\n\
             Pin J1\n\
             Len=0 R=0.5 L=0.5n C=0.2p /\n\
             Node U1.A1\n\
             [End Board Description]\n",
        )
        .unwrap();
        let icm_file = tmp_dir.join("test.icm");
        fs::write(
            &icm_file,
            "[ICM Ver] 1.1\n\
             [Begin ICM Model] CONN1\n\
             Number_of_lines = 1\n\
             Length = 0.02\n\
             [Resistance Matrix]\n\
             2.0\n\
             [Inductance Matrix]\n\
             250n\n\
             [Capacitance Matrix]\n\
             100p\n\
             [End ICM Model]\n",
        )
        .unwrap();
        let ibs_file = tmp_dir.join("sys.ibs");
        fs::write(
            &ibs_file,
            "[IBIS Ver] 5.0\n\
             [File Name] sys.ibs\n\
             [Component] U_SYS\n\
             [Manufacturer] SISim\n\
             [Package]\n\
             R_pkg 0.1 0.1 0.1\n\
             L_pkg 0.5n 0.5n 0.5n\n\
             C_pkg 0.2p 0.2p 0.2p\n\
             [Pin] signal_name model_name\n\
             P1 DQ0 RX_MOD\n\
             [Model] RX_MOD\n\
             Model_type Input\n\
             C_comp 1.0p 1.0p 1.0p\n\
             [Voltage Range] 1.0 1.0 1.0\n\
             [GND Clamp]\n\
             -1.0 -0.02 -0.02 -0.02\n\
              0.0  0.00  0.00  0.00\n\
              1.0  0.02  0.02  0.02\n\
             [End]\n",
        )
        .unwrap();

        let sys_deck = tmp_dir.join("sys_interconnect.sp");
        fs::write(
            &sys_deck,
            format!(
                "* System-level .PKG + .EBD + .ICM + .IBIS test\n\
                 .pkg pk1 FILE='{}' MODEL='PKG1'\n\
                 .ebd bd1 FILE='{}'\n\
                 .icm ic1 FILE='{}' MODEL='CONN1'\n\
                 .ibis u1 FILE='{}' COMPONENT='U_SYS'\n\
                 Vdrv pk1_die_A1 0 PWL(0 0 100p 0 150p 1.0 2n 1.0)\n\
                 Rlink1 pk1_pin_A1 bd1_J1 0.1\n\
                 Rlink2 bd1_U1_A1 ic1_in_1 0.1\n\
                 Rlink3 ic1_out_1 u1_P1 0.1\n\
                 .tran 10p 1.0n\n\
                 .measure tran v_rx FIND v(u1_P1) AT=0.95n\n\
                 .end\n",
                pkg_file.display(),
                ebd_file.display(),
                icm_file.display(),
                ibs_file.display()
            ),
        )
        .unwrap();
        let res_sys = run_netlist(
            &sys_deck,
            &RunConfig {
                out_dir: Some(out_dir.join("sys")),
                threads: 1,
                ..RunConfig::default()
            },
        )
        .expect("system .PKG/.EBD/.ICM/.IBIS netlist should succeed");
        let v_rx = res_sys.measurements[0]
            .iter()
            .find(|r| r.name == "v_rx")
            .and_then(|r| r.value)
            .expect("v_rx");
        assert!(
            v_rx > 0.90 && v_rx < 1.05,
            "expected system path to drive u1_P1 near 1.0 V, got v_rx={v_rx}"
        );

        let _ = fs::remove_dir_all(&tmp_dir);
    }
}
