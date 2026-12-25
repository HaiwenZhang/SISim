// SPDX-License-Identifier: Apache-2.0 AND LicenseRef-Sparse-1.3
// Copyright 2026 The SISim Authors (modifications, Apache-2.0)
//
// Derived from ngspice-47 src/maths/sparse/spsolve.c (Sparse 1.3)
// Copyright (c) 1985,86,87,88,89,90 by Kenneth S. Kundert and the
// University of California. See licenses/Sparse-1.3.txt

use crate::error::LinalgError;
use crate::markowitz::matrix::{NIL, SparseMatrix};
use crate::scalar::Scalar;

impl<T: Scalar> SparseMatrix<T> {
    /// Solve `A * out = rhs`.
    pub fn solve(&self, rhs: &[T], out: &mut [T]) -> Result<(), LinalgError> {
        if !self.factored {
            return Err(LinalgError::NotFactored);
        }
        if rhs.len() != self.n || out.len() != self.n {
            return Err(LinalgError::DimensionMismatch {
                expected: self.n,
                got: rhs.len(),
            });
        }

        // Permute RHS into internal row order: y[int_row] = rhs[ext_row]
        let mut y = vec![T::ZERO; self.n];
        for ext_r in 0..self.n {
            y[self.ext_to_int_row[ext_r]] = rhs[ext_r];
        }

        // Forward substitution: L * z = y (L has unit diagonal, stored column-wise below diag)
        for col in 0..self.n {
            let zc = y[col];
            if zc.is_zero() {
                continue;
            }
            let d = self.diag[col];
            let mut p = self.elements[d].next_in_col;
            while p != NIL {
                y[self.elements[p].row] -= self.elements[p].val * zc;
                p = self.elements[p].next_in_col;
            }
        }

        // Backward substitution: U * x_int = z (diag stores 1 / U[i, i])
        for row in (0..self.n).rev() {
            let mut sum = y[row];
            let d = self.diag[row];
            let mut p = self.elements[d].next_in_row;
            while p != NIL {
                sum -= self.elements[p].val * y[self.elements[p].col];
                p = self.elements[p].next_in_row;
            }
            y[row] = sum * self.elements[d].val;
        }

        // Unpermute internal column order back to external order
        for int_c in 0..self.n {
            out[self.int_to_ext_col[int_c]] = y[int_c];
        }
        Ok(())
    }

    /// Solve `A^T * out = rhs`.
    pub fn solve_transpose(&self, rhs: &[T], out: &mut [T]) -> Result<(), LinalgError> {
        if !self.factored {
            return Err(LinalgError::NotFactored);
        }
        if rhs.len() != self.n || out.len() != self.n {
            return Err(LinalgError::DimensionMismatch {
                expected: self.n,
                got: rhs.len(),
            });
        }

        // Permute RHS into internal column order
        let mut y = vec![T::ZERO; self.n];
        for ext_c in 0..self.n {
            y[self.ext_to_int_col[ext_c]] = rhs[ext_c];
        }

        // Forward solve U^T * z = y (walk rows of U: row i updates col j > i)
        for row in 0..self.n {
            let d = self.diag[row];
            let z = y[row] * self.elements[d].val;
            y[row] = z;
            if z.is_zero() {
                continue;
            }
            let mut p = self.elements[d].next_in_row;
            while p != NIL {
                y[self.elements[p].col] -= self.elements[p].val * z;
                p = self.elements[p].next_in_row;
            }
        }

        // Backward solve L^T * w = z
        for col in (0..self.n).rev() {
            let mut sum = y[col];
            let d = self.diag[col];
            let mut p = self.elements[d].next_in_col;
            while p != NIL {
                sum -= self.elements[p].val * y[self.elements[p].row];
                p = self.elements[p].next_in_col;
            }
            y[col] = sum;
        }

        // Unpermute internal row order back to external order
        for int_r in 0..self.n {
            out[self.int_to_ext_row[int_r]] = y[int_r];
        }
        Ok(())
    }
}
