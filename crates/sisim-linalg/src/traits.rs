// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use crate::csc::CscMatrix;
use crate::error::LinalgError;
use crate::scalar::Scalar;

pub trait SparseLu<T: Scalar> {
    /// Perform symbolic analysis on the sparsity pattern of `csc`.
    fn analyze(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError>;

    /// Perform full numerical factorization (with pivoting / ordering).
    fn factor(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError>;

    /// Fast numerical refactorization reusing the existing pivot order & fill pattern.
    /// Implementations may fall back to `factor()` if a pivot drops below threshold.
    fn refactor(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError> {
        self.factor(csc)
    }

    /// Solve `A * out = rhs`.
    fn solve(&self, rhs: &[T], out: &mut [T]) -> Result<(), LinalgError>;

    /// Solve `A^T * out = rhs`.
    fn solve_transpose(&self, rhs: &[T], out: &mut [T]) -> Result<(), LinalgError>;

    /// Total number of nonzeros in L + U factors.
    fn nnz_lu(&self) -> usize;

    /// Cheap estimate of reciprocal condition number (0..=1).
    fn rcond_estimate(&self) -> f64;
}
