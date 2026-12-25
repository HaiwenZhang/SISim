// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim_linalg::{CscMatrix, DenseLu, KluSolver, LinalgError, MarkowitzSolver, SparseLu};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SolverKind {
    Klu,
    Markowitz,
    Dense,
}

pub enum LinearSolver {
    Klu(KluSolver<f64>),
    Markowitz(MarkowitzSolver<f64>),
    Dense(DenseLu<f64>),
}

impl LinearSolver {
    pub fn new(kind: SolverKind) -> Self {
        match kind {
            SolverKind::Klu => Self::Klu(KluSolver::new()),
            SolverKind::Markowitz => Self::Markowitz(MarkowitzSolver::new()),
            SolverKind::Dense => Self::Dense(DenseLu::new()),
        }
    }

    pub fn factor_or_refactor(&mut self, csc: &CscMatrix<f64>) -> Result<(), LinalgError> {
        match self {
            Self::Klu(s) => s.refactor(csc),
            Self::Markowitz(s) => s.refactor(csc),
            Self::Dense(s) => s.factor(csc),
        }
    }

    pub fn solve(&self, rhs: &[f64], out: &mut [f64]) -> Result<(), LinalgError> {
        match self {
            Self::Klu(s) => s.solve(rhs, out),
            Self::Markowitz(s) => s.solve(rhs, out),
            Self::Dense(s) => s.solve(rhs, out),
        }
    }
}
