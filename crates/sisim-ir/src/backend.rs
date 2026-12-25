// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim_source::Diagnostic;
use sisim_wave::WaveSink;

use crate::job::SimJob;

#[derive(Debug, Clone, Default)]
pub struct RunStats {
    pub backend_name: &'static str,
    pub accepted_steps: usize,
    pub rejected_steps: usize,
    pub nr_iterations: usize,
    pub elapsed_secs: f64,
    pub warnings: Vec<Diagnostic>,
}

pub trait Backend: Send + Sync {
    fn name(&self) -> &'static str;
    /// Check job compatibility before running; returns all unsupported diagnostics.
    fn check(&self, job: &SimJob) -> Result<(), Vec<Diagnostic>>;
    /// Execute simulation and stream accepted time points into `sink`.
    fn run(&self, job: &SimJob, sink: &mut dyn WaveSink) -> Result<RunStats, Vec<Diagnostic>>;
}
