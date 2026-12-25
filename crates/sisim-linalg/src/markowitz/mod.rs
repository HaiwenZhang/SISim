// SPDX-License-Identifier: Apache-2.0 AND LicenseRef-Sparse-1.3
// Copyright 2026 The SISim Authors (modifications, Apache-2.0)
//
// Derived from ngspice-47 src/maths/sparse/spalloc.c, spbuild.c, spfactor.c, spsolve.c (Sparse 1.3)
// Copyright (c) 1985,86,87,88,89,90 by Kenneth S. Kundert and the
// University of California. See licenses/Sparse-1.3.txt

pub mod factor;
pub mod matrix;
pub mod solve;

use crate::csc::CscMatrix;
use crate::error::LinalgError;
use crate::scalar::Scalar;
use crate::traits::SparseLu;

use matrix::SparseMatrix;

/// Sparse 1.3 Markowitz-ordered LU solver with orthogonal linked-list storage,
/// relative threshold pivoting, diagonal preference, and fast pivot-order reuse.
#[derive(Debug, Clone)]
pub struct MarkowitzSolver<T: Scalar> {
    mat: Option<SparseMatrix<T>>,
    pattern_hash: u64,
    pub rel_threshold: f64,
    pub abs_threshold: f64,
}

impl<T: Scalar> Default for MarkowitzSolver<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: Scalar> MarkowitzSolver<T> {
    pub fn new() -> Self {
        Self {
            mat: None,
            pattern_hash: 0,
            rel_threshold: 1e-3,
            abs_threshold: 0.0,
        }
    }

    pub fn with_thresholds(rel_threshold: f64, abs_threshold: f64) -> Self {
        Self {
            mat: None,
            pattern_hash: 0,
            rel_threshold,
            abs_threshold,
        }
    }
}

impl<T: Scalar> SparseLu<T> for MarkowitzSolver<T> {
    fn analyze(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError> {
        let mut sm = SparseMatrix::new(csc.n, self.rel_threshold, self.abs_threshold);
        sm.load_csc(csc);
        self.pattern_hash = csc.structure_hash();
        self.mat = Some(sm);
        Ok(())
    }

    fn factor(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError> {
        let mut sm = SparseMatrix::new(csc.n, self.rel_threshold, self.abs_threshold);
        sm.load_csc(csc);
        sm.order_and_factor()?;
        self.pattern_hash = csc.structure_hash();
        self.mat = Some(sm);
        Ok(())
    }

    fn refactor(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError> {
        let h = csc.structure_hash();
        if let Some(ref mut sm) = self.mat
            && self.pattern_hash == h
            && sm.is_factored()
        {
            sm.reload_values_only(csc);
            if sm.refactor_numeric().is_ok() {
                return Ok(());
            }
        }
        // Fallback to full Markowitz re-ordering when structure changed or pivot too small
        self.factor(csc)
    }

    fn solve(&self, rhs: &[T], out: &mut [T]) -> Result<(), LinalgError> {
        let sm = self.mat.as_ref().ok_or(LinalgError::NotFactored)?;
        sm.solve(rhs, out)
    }

    fn solve_transpose(&self, rhs: &[T], out: &mut [T]) -> Result<(), LinalgError> {
        let sm = self.mat.as_ref().ok_or(LinalgError::NotFactored)?;
        sm.solve_transpose(rhs, out)
    }

    fn nnz_lu(&self) -> usize {
        self.mat.as_ref().map(|m| m.nnz()).unwrap_or(0)
    }

    fn rcond_estimate(&self) -> f64 {
        self.mat.as_ref().map(|m| m.rcond_estimate()).unwrap_or(0.0)
    }
}
