// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use crate::csc::CscMatrix;
use crate::error::LinalgError;
use crate::scalar::Scalar;
use crate::traits::SparseLu;

/// Row-major dense matrix.
#[derive(Debug, Clone)]
pub struct DenseMatrix<T: Scalar> {
    pub nrows: usize,
    pub ncols: usize,
    pub data: Vec<T>,
}

impl<T: Scalar> DenseMatrix<T> {
    pub fn zeros(nrows: usize, ncols: usize) -> Self {
        Self {
            nrows,
            ncols,
            data: vec![T::ZERO; nrows * ncols],
        }
    }

    pub fn from_row_major(nrows: usize, ncols: usize, data: Vec<T>) -> Self {
        assert_eq!(data.len(), nrows * ncols);
        Self { nrows, ncols, data }
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> T {
        self.data[r * self.ncols + c]
    }

    #[inline]
    pub fn set(&mut self, r: usize, c: usize, v: T) {
        self.data[r * self.ncols + c] = v;
    }

    #[inline]
    pub fn add_at(&mut self, r: usize, c: usize, v: T) {
        self.data[r * self.ncols + c] += v;
    }
}

/// Partial-pivoting dense LU factorization (baseline & reference for sparse solvers).
#[derive(Debug, Clone, Default)]
pub struct DenseLu<T: Scalar> {
    n: usize,
    lu: Vec<T>,
    piv: Vec<usize>,
    factored: bool,
    min_piv: f64,
    max_piv: f64,
}

impl<T: Scalar> DenseLu<T> {
    pub fn new() -> Self {
        Self {
            n: 0,
            lu: Vec::new(),
            piv: Vec::new(),
            factored: false,
            min_piv: 0.0,
            max_piv: 0.0,
        }
    }

    pub fn factor_dense(&mut self, mat: &DenseMatrix<T>) -> Result<(), LinalgError> {
        if mat.nrows != mat.ncols {
            return Err(LinalgError::DimensionMismatch {
                expected: mat.nrows,
                got: mat.ncols,
            });
        }
        let n = mat.nrows;
        self.n = n;
        self.lu = mat.data.clone();
        self.piv = (0..n).collect();
        self.factored = false;
        self.min_piv = f64::INFINITY;
        self.max_piv = 0.0;

        for k in 0..n {
            let mut piv_row = k;
            let mut max_abs = self.lu[k * n + k].abs();
            for r in (k + 1)..n {
                let a = self.lu[r * n + k].abs();
                if a > max_abs {
                    max_abs = a;
                    piv_row = r;
                }
            }
            if max_abs == 0.0 || !max_abs.is_finite() {
                return Err(LinalgError::Singular { index: k });
            }
            self.min_piv = self.min_piv.min(max_abs);
            self.max_piv = self.max_piv.max(max_abs);

            if piv_row != k {
                self.piv.swap(k, piv_row);
                for c in 0..n {
                    self.lu.swap(k * n + c, piv_row * n + c);
                }
            }

            let diag = self.lu[k * n + k];
            for r in (k + 1)..n {
                let mult = self.lu[r * n + k] / diag;
                self.lu[r * n + k] = mult;
                if mult.is_zero() {
                    continue;
                }
                for c in (k + 1)..n {
                    let sub = mult * self.lu[k * n + c];
                    self.lu[r * n + c] -= sub;
                }
            }
        }

        self.factored = true;
        Ok(())
    }
}

impl<T: Scalar> SparseLu<T> for DenseLu<T> {
    fn analyze(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError> {
        self.n = csc.n;
        Ok(())
    }

    fn factor(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError> {
        let dense = DenseMatrix::from_row_major(csc.n, csc.n, csc.to_dense_row_major());
        self.factor_dense(&dense)
    }

    fn solve(&self, rhs: &[T], out: &mut [T]) -> Result<(), LinalgError> {
        if !self.factored {
            return Err(LinalgError::NotFactored);
        }
        let n = self.n;
        if rhs.len() != n || out.len() != n {
            return Err(LinalgError::DimensionMismatch {
                expected: n,
                got: rhs.len(),
            });
        }
        // Apply row permutation
        for i in 0..n {
            out[i] = rhs[self.piv[i]];
        }
        // Forward solve L y = P b (unit diagonal)
        for i in 0..n {
            let mut sum = out[i];
            for j in 0..i {
                sum -= self.lu[i * n + j] * out[j];
            }
            out[i] = sum;
        }
        // Backward solve U x = y
        for i in (0..n).rev() {
            let mut sum = out[i];
            for j in (i + 1)..n {
                sum -= self.lu[i * n + j] * out[j];
            }
            out[i] = sum / self.lu[i * n + i];
        }
        Ok(())
    }

    fn solve_transpose(&self, rhs: &[T], out: &mut [T]) -> Result<(), LinalgError> {
        if !self.factored {
            return Err(LinalgError::NotFactored);
        }
        let n = self.n;
        if rhs.len() != n || out.len() != n {
            return Err(LinalgError::DimensionMismatch {
                expected: n,
                got: rhs.len(),
            });
        }
        let mut y = rhs.to_vec();
        // Forward solve U^T y = rhs
        for i in 0..n {
            let mut sum = y[i];
            for j in 0..i {
                sum -= self.lu[j * n + i] * y[j];
            }
            y[i] = sum / self.lu[i * n + i];
        }
        // Backward solve L^T z = y
        for i in (0..n).rev() {
            let mut sum = y[i];
            for j in (i + 1)..n {
                sum -= self.lu[j * n + i] * y[j];
            }
            y[i] = sum;
        }
        // Undo row permutation: A^T = U^T L^T P => x = P^T z
        for i in 0..n {
            out[self.piv[i]] = y[i];
        }
        Ok(())
    }

    fn nnz_lu(&self) -> usize {
        self.n * self.n
    }

    fn rcond_estimate(&self) -> f64 {
        if !self.factored || self.max_piv == 0.0 {
            0.0
        } else {
            (self.min_piv / self.max_piv).clamp(0.0, 1.0)
        }
    }
}
