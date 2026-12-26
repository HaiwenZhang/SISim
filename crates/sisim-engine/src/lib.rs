// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

pub mod ac;
pub mod circuit;
pub mod foster;
pub mod ibis_buffer;
pub mod linalg;
pub mod op;
pub mod parallel;
pub mod sparam;
pub mod tline_ideal;
pub mod tran;

use sisim_ir::{Analysis, Backend, DeviceKind, RunStats, SimJob};
use sisim_source::Diagnostic;
use sisim_source::code::{E_CAP_AMI, E_CAP_STATEYE, E_IO_ERROR};
use sisim_wave::{RunStatus, WaveHeader, WaveSink};

use crate::ac::run_ac;
use crate::circuit::EngineCircuit;
use crate::linalg::LinearSolver;
use crate::op::solve_op;
use crate::tran::run_tran;

pub use crate::linalg::SolverKind;
pub use crate::op::solve_job_dcop;
pub use crate::parallel::{
    DEFAULT_MAX_AUTO_THREADS, install_pool, par_enabled, resolve_num_threads,
};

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
        if matches!(job.analysis, Analysis::StatEye(_)) {
            diags.push(Diagnostic::error(
                E_CAP_STATEYE,
                "statistical eye analysis (`.STATEYE`) is not supported by the M3 transient engine; requires M4 statistical-eye & AMI support",
                job.analysis_origin.clone(),
            ));
        }
        for dev in &job.circuit.devices {
            if let DeviceKind::Port(p) = &dev.kind
                && p.ami_obj.is_some()
            {
                diags.push(Diagnostic::error(
                    E_CAP_AMI,
                    format!(
                        "port '{}' references an IBIS-AMI model (`ami_obj`), which is not supported by the M3 transient engine",
                        dev.name
                    ),
                    dev.origin.clone(),
                ));
            }
        }
        if diags.is_empty() { Ok(()) } else { Err(diags) }
    }

    fn run(&self, job: &SimJob, sink: &mut dyn WaveSink) -> Result<RunStats, Vec<Diagnostic>> {
        self.check(job)?;

        let solver_kind = self.solver;
        install_pool(self.threads, || {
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
                Analysis::StatEye(_) => unreachable!("rejected in check()"),
            }
        })
    }
}
