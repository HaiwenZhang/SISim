// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

pub mod ac;
pub mod ami_client;
pub mod circuit;
pub mod foster;
pub mod ibis_buffer;
pub mod linalg;
pub mod op;
pub mod parallel;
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
                Analysis::Op => {
                    let t0 = std::time::Instant::now();
                    let op = solve_op(
                        &mut circuit,
                        &mut solver,
                        &job.options,
                        true,
                        &job.analysis_origin,
                    )?;
                    let columns = job.probes.iter().map(|p| p.column_info()).collect();
                    let mut header = WaveHeader::new(job.title.clone(), columns);
                    header.plotname = "Operating Point".to_string();
                    header.job_label = job.label.clone();
                    sink.begin(&header).map_err(|e| {
                        vec![Diagnostic::error(
                            E_IO_ERROR,
                            format!("failed to open waveform sink: {e}"),
                            job.analysis_origin.clone(),
                        )]
                    })?;
                    let mut vals = vec![0.0_f64; job.probes.len()];
                    circuit.eval_probes(&job.probes, &op.sol, &mut vals);
                    sink.push(0.0, &vals).map_err(|e| {
                        let _ = sink.finish(RunStatus::Failed);
                        vec![Diagnostic::error(
                            E_IO_ERROR,
                            format!("failed to write OP values: {e}"),
                            job.analysis_origin.clone(),
                        )]
                    })?;
                    sink.finish(RunStatus::Ok).map_err(|e| {
                        vec![Diagnostic::error(
                            E_IO_ERROR,
                            format!("failed to close waveform sink: {e}"),
                            job.analysis_origin.clone(),
                        )]
                    })?;
                    Ok(RunStats {
                        backend_name: "rust",
                        accepted_steps: 1,
                        rejected_steps: 0,
                        nr_iterations: op.iterations,
                        elapsed_secs: t0.elapsed().as_secs_f64(),
                        warnings: circuit.warnings,
                        extra_outputs: Vec::new(),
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
