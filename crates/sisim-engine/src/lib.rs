// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

pub mod ac;
pub mod ami_client;
mod basic;
mod behavior;
pub mod circuit;
pub mod foster;
pub mod ibis_buffer;
pub mod linalg;
pub mod op;
pub mod parallel;
mod report;
pub mod sparam;
pub mod stateye;
pub mod tline_ideal;
pub mod tline_w;
pub mod tran;

use sisim_ir::{Analysis, Backend, RunStats, SimJob};
use sisim_source::Diagnostic;
use sisim_source::code::E_IO_ERROR;
use sisim_wave::{RunStatus, WaveHeader, WaveSink};

use crate::ac::run_ac;
use crate::circuit::EngineCircuit;
use crate::linalg::LinearSolver;
use crate::op::solve_op;
use crate::stateye::{parse_stateye_config, run_stateye};
use crate::tran::run_tran;

pub use crate::linalg::SolverKind;
pub use crate::op::solve_job_dcop;
pub use crate::parallel::{
    DEFAULT_MAX_AUTO_THREADS, install_pool, par_enabled, resolve_num_threads,
};
pub use crate::stateye::check_ami_model;

#[derive(Debug, Clone)]
pub struct NativeBackend {
    pub solver: SolverKind,
    /// Number of worker threads (`0` = auto capped at `DEFAULT_MAX_AUTO_THREADS`, `1` = single-threaded).
    pub threads: usize,
}

impl NativeBackend {
    pub fn new(solver: SolverKind) -> Self {
        Self { solver, threads: 0 }
    }

    pub fn with_threads(solver: SolverKind, threads: usize) -> Self {
        Self { solver, threads }
    }
}

#[derive(Clone, Copy)]
enum DcTarget {
    Parameter,
    Voltage(usize),
    Current(usize),
}

impl Backend for NativeBackend {
    fn name(&self) -> &'static str {
        "rust"
    }

    fn check(&self, job: &SimJob) -> Result<(), Vec<Diagnostic>> {
        let mut diags = Vec::new();
        if let Analysis::StatEye(se) = &job.analysis
            && let Err(d) = parse_stateye_config(se, job)
        {
            diags.push(*d);
        }
        if diags.is_empty() { Ok(()) } else { Err(diags) }
    }

    fn run(&self, job: &SimJob, sink: &mut dyn WaveSink) -> Result<RunStats, Vec<Diagnostic>> {
        self.check(job)?;

        let solver_kind = self.solver;
        install_pool(self.threads, || {
            if let Analysis::StatEye(se) = &job.analysis {
                return run_stateye(job, se, solver_kind, sink);
            }
            let mut circuit = EngineCircuit::compile(job)?;
            let mut solver = LinearSolver::new(solver_kind);

            match &job.analysis {
                Analysis::Op | Analysis::Dc(_) => {
                    let t0 = std::time::Instant::now();
                    let columns = job.probes.iter().map(|p| p.column_info()).collect();
                    let mut header = WaveHeader::new(job.title.clone(), columns);
                    let sweep = if let Analysis::Dc(dc) = &job.analysis {
                        header.plotname = "DC transfer characteristic".into();
                        header.sweep_name = dc.source.clone();
                        let target = if !job.param_points.is_empty() {
                            header.sweep_kind = sisim_wave::ColumnKind::Other;
                            DcTarget::Parameter
                        } else if let Some(i) = circuit
                            .vsources
                            .iter()
                            .position(|v| v.name.eq_ignore_ascii_case(&dc.source))
                        {
                            header.sweep_kind = sisim_wave::ColumnKind::Voltage;
                            DcTarget::Voltage(i)
                        } else if let Some(&circuit::CurrentIndex::Source(i)) =
                            circuit.current_index.get(&dc.source)
                        {
                            header.sweep_kind = sisim_wave::ColumnKind::Current;
                            DcTarget::Current(i)
                        } else {
                            return Err(vec![Diagnostic::error(
                                sisim_source::code::E_UNDEF_ELEMENT,
                                format!("unknown .DC source '{}'", dc.source),
                                job.analysis_origin.clone(),
                            )]);
                        };
                        Some((dc, target))
                    } else {
                        header.plotname = "Operating Point".into();
                        None
                    };
                    header.job_label = job.label.clone();
                    sink.begin(&header).map_err(|e| {
                        vec![Diagnostic::error(
                            E_IO_ERROR,
                            format!("failed to open waveform sink: {e}"),
                            job.analysis_origin.clone(),
                        )]
                    })?;
                    let mut vals = vec![0.0_f64; job.probes.len()];
                    let points = sweep.map_or(1, |(dc, _)| dc.points);
                    let mut extra_outputs = Vec::new();
                    let mut iterations = 0;
                    for i in 0..points {
                        let mut x = 0.0;
                        if let Some((dc, target)) = sweep {
                            x = dc.value(i);
                            if matches!(target, DcTarget::Parameter) {
                                let (point, variant) = &job.param_points[i];
                                x = *point;
                                circuit = EngineCircuit::compile(variant)?;
                                solver = LinearSolver::new(solver_kind);
                                let op = solve_op(
                                    &mut circuit,
                                    &mut solver,
                                    &variant.options,
                                    true,
                                    &variant.analysis_origin,
                                )?;
                                iterations += op.iterations;
                                circuit.eval_probes(0., &variant.probes, &op.sol, &mut vals);
                                sink.push(x, &vals).map_err(|e| {
                                    vec![Diagnostic::error(
                                        E_IO_ERROR,
                                        e.to_string(),
                                        job.analysis_origin.clone(),
                                    )]
                                })?;
                                continue;
                            }
                            let (bias, wave) = match target {
                                DcTarget::Parameter => unreachable!(),
                                DcTarget::Voltage(index) => {
                                    let src = &mut circuit.vsources[index];
                                    (&mut src.dc, &mut src.waveform)
                                }
                                DcTarget::Current(index) => {
                                    let src = &mut circuit.isources[index];
                                    (&mut src.dc, &mut src.waveform)
                                }
                            };
                            *bias = x;
                            *wave = sisim_ir::Waveform::Dc(x);
                        }
                        let op = solve_op(
                            &mut circuit,
                            &mut solver,
                            &job.options,
                            true,
                            &job.analysis_origin,
                        )
                        .inspect_err(|_| {
                            let _ = sink.finish(RunStatus::Failed);
                        })?;
                        for device in &mut circuit.basic {
                            device.accept(&op.sol);
                        }
                        iterations += op.iterations;
                        if sweep.is_none() {
                            extra_outputs.push(report::operating_point(job, &circuit, &op.sol));
                            if !job.tf.is_empty() {
                                extra_outputs.push(report::transfer(
                                    job,
                                    &mut circuit,
                                    &mut solver,
                                    &op.sol,
                                )?);
                            }
                        }
                        circuit.eval_probes(0.0, &job.probes, &op.sol, &mut vals);
                        sink.push(x, &vals).map_err(|e| {
                            let _ = sink.finish(RunStatus::Failed);
                            vec![Diagnostic::error(
                                E_IO_ERROR,
                                format!("failed to write DC values: {e}"),
                                job.analysis_origin.clone(),
                            )]
                        })?;
                    }
                    sink.finish(RunStatus::Ok).map_err(|e| {
                        vec![Diagnostic::error(
                            E_IO_ERROR,
                            format!("failed to close waveform sink: {e}"),
                            job.analysis_origin.clone(),
                        )]
                    })?;
                    Ok(RunStats {
                        backend_name: "rust",
                        accepted_steps: points,
                        rejected_steps: 0,
                        nr_iterations: iterations,
                        elapsed_secs: t0.elapsed().as_secs_f64(),
                        warnings: circuit.warnings,
                        extra_outputs,
                        measures: Vec::new(),
                    })
                }
                Analysis::Tran(t) => run_tran(job, t, &mut circuit, &mut solver, sink),
                Analysis::Ac(ac) => run_ac(job, ac, &mut circuit, &mut solver, sink),
                Analysis::StatEye(_) => unreachable!("handled above"),
            }
        })
    }
}
