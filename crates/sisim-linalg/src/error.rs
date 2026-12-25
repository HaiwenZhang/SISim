// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use thiserror::Error;

#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum LinalgError {
    #[error("dimension mismatch: expected {expected}, got {got}")]
    DimensionMismatch { expected: usize, got: usize },
    #[error("matrix is structurally or numerically singular at row/col {index}")]
    Singular { index: usize },
    #[error("pivot too small during refactorization at row/col {index}")]
    SmallPivot { index: usize },
    #[error("sparse matrix structure changed; re-analysis required")]
    StructureChanged,
    #[error("solver has not been factored yet")]
    NotFactored,
    #[error("iterative eigenvalue solver did not converge")]
    EigNoConvergence,
}
