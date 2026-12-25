// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use crate::error::LinalgError;

/// Real Householder QR factorization for `m x n` matrix (`m >= n`).
#[derive(Debug, Clone)]
pub struct HouseholderQr {
    pub m: usize,
    pub n: usize,
    /// In-place packed R (upper triangle) and Householder reflectors (below diagonal).
    qr: Vec<f64>,
    tau: Vec<f64>,
}

impl HouseholderQr {
    /// Compute Householder QR of row-major `m x n` matrix `a` (`m >= n`).
    pub fn factor(m: usize, n: usize, a: &[f64]) -> Result<Self, LinalgError> {
        if a.len() != m * n {
            return Err(LinalgError::DimensionMismatch {
                expected: m * n,
                got: a.len(),
            });
        }
        if m < n {
            return Err(LinalgError::DimensionMismatch {
                expected: n,
                got: m,
            });
        }
        let mut qr = a.to_vec();
        let mut tau = vec![0.0_f64; n];

        for k in 0..n {
            let mut norm_sq = 0.0_f64;
            for r in k..m {
                let v = qr[r * n + k];
                norm_sq += v * v;
            }
            let norm = norm_sq.sqrt();
            if norm == 0.0 {
                tau[k] = 0.0;
                continue;
            }
            let x0 = qr[k * n + k];
            let alpha = if x0 >= 0.0 { -norm } else { norm };
            let v0 = x0 - alpha;
            qr[k * n + k] = alpha;

            let mut v_norm_sq = 1.0_f64;
            for r in (k + 1)..m {
                qr[r * n + k] /= v0;
                let vr = qr[r * n + k];
                v_norm_sq += vr * vr;
            }
            let beta = 2.0 / v_norm_sq;
            tau[k] = beta;

            // Apply reflector I - beta * v * v^T to trailing columns j = k+1..n
            for j in (k + 1)..n {
                let mut dot = qr[k * n + j];
                for r in (k + 1)..m {
                    dot += qr[r * n + k] * qr[r * n + j];
                }
                let scale = beta * dot;
                qr[k * n + j] -= scale;
                for r in (k + 1)..m {
                    qr[r * n + j] -= scale * qr[r * n + k];
                }
            }
        }

        Ok(Self { m, n, qr, tau })
    }

    /// Extract the upper-triangular `n x n` factor `R` (row-major).
    pub fn r_matrix(&self) -> Vec<f64> {
        let mut r_mat = vec![0.0_f64; self.n * self.n];
        for r in 0..self.n {
            for c in r..self.n {
                r_mat[r * self.n + c] = self.qr[r * self.n + c];
            }
        }
        r_mat
    }

    /// Apply `Q^T * b` in-place to a vector `b` of length `m`.
    pub fn apply_qt_in_place(&self, b: &mut [f64]) -> Result<(), LinalgError> {
        if b.len() != self.m {
            return Err(LinalgError::DimensionMismatch {
                expected: self.m,
                got: b.len(),
            });
        }
        for k in 0..self.n {
            let beta = self.tau[k];
            if beta == 0.0 {
                continue;
            }
            let mut dot = b[k];
            for r in (k + 1)..self.m {
                dot += self.qr[r * self.n + k] * b[r];
            }
            let scale = beta * dot;
            b[k] -= scale;
            for r in (k + 1)..self.m {
                b[r] -= scale * self.qr[r * self.n + k];
            }
        }
        Ok(())
    }

    /// Solve linear least squares `min ||A x - b||_2` (rank-tolerant with relative cutoff `rcond`).
    pub fn solve_lstsq(&self, b: &[f64], rcond: f64) -> Result<Vec<f64>, LinalgError> {
        let mut qtb = b.to_vec();
        self.apply_qt_in_place(&mut qtb)?;

        let mut max_diag = 0.0_f64;
        for i in 0..self.n {
            max_diag = max_diag.max(self.qr[i * self.n + i].abs());
        }
        let tol = max_diag * rcond;

        let mut x = vec![0.0_f64; self.n];
        for i in (0..self.n).rev() {
            let diag = self.qr[i * self.n + i];
            if diag.abs() <= tol {
                x[i] = 0.0;
                continue;
            }
            let mut sum = qtb[i];
            for j in (i + 1)..self.n {
                sum -= self.qr[i * self.n + j] * x[j];
            }
            x[i] = sum / diag;
        }
        Ok(x)
    }

    /// Solve linear least squares for multiple right-hand sides stored column-major (`nrhs` vectors of length `m`).
    pub fn solve_lstsq_multi(
        &self,
        rhs_cols: &[Vec<f64>],
        rcond: f64,
    ) -> Result<Vec<Vec<f64>>, LinalgError> {
        let mut out = Vec::with_capacity(rhs_cols.len());
        for b in rhs_cols {
            out.push(self.solve_lstsq(b, rcond)?);
        }
        Ok(out)
    }
}
