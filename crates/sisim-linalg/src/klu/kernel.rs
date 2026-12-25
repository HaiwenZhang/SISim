// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors
// Algorithm: J. R. Gilbert & T. Peierls, "Sparse Partial Pivoting in Time Proportional to Arithmetic Operations", SIAM J. Sci. Stat. Comput. 9(5), 1988;
//            T. A. Davis & E. Palamadai Natarajan, "Algorithm 907: KLU", ACM TOMS 37(3), 2010.

use crate::csc::CscMatrix;
use crate::error::LinalgError;
use crate::scalar::Scalar;

const UNPIVOTED: usize = usize::MAX;

/// Factored diagonal block `P_local * A_block = L * U` stored in CSC format.
/// - `l_col_ptr`, `l_row_idx`, `l_val`: strictly lower triangular entries of `L` in pivoted row coordinates (unit diagonal implicit).
/// - `u_col_ptr`, `u_row_idx`, `u_val`: strictly upper triangular entries of `U` in pivoted row coordinates.
/// - `u_diag`: diagonal entries of `U`.
/// - `pinv[orig_row] = piv_step`: inverse of partial-pivoting row permutation.
#[derive(Debug, Clone)]
pub struct BlockLu<T: Scalar> {
    pub n: usize,
    pub l_col_ptr: Vec<usize>,
    pub l_row_idx: Vec<usize>,
    pub l_val: Vec<T>,
    pub u_col_ptr: Vec<usize>,
    pub u_row_idx: Vec<usize>,
    pub u_val: Vec<T>,
    pub u_diag: Vec<T>,
    /// `pinv[orig_row] = piv_row` (where `orig_row` was eliminated as pivot `piv_row`).
    pub pinv: Vec<usize>,
    /// `p[piv_row] = orig_row`.
    pub p: Vec<usize>,
    pub min_piv: f64,
    pub max_piv: f64,
}

impl<T: Scalar> BlockLu<T> {
    pub fn nnz(&self) -> usize {
        self.l_val.len() + self.u_val.len() + self.n
    }

    /// Solve `A_block * x = b` (`P_local * A_block = L * U`).
    pub fn solve_block(&self, b: &[T], x: &mut [T]) {
        let n = self.n;
        if n == 1 {
            x[0] = b[0] / self.u_diag[0];
            return;
        }
        // Apply local row permutation: x[k] = b[p[k]]
        for k in 0..n {
            x[k] = b[self.p[k]];
        }
        // Forward solve L y = P b (unit diagonal, column-oriented)
        for j in 0..n {
            let xj = x[j];
            if xj.is_zero() {
                continue;
            }
            for idx in self.l_col_ptr[j]..self.l_col_ptr[j + 1] {
                x[self.l_row_idx[idx]] -= self.l_val[idx] * xj;
            }
        }
        // Backward solve U x = y (column-oriented)
        for j in (0..n).rev() {
            let xj = x[j] / self.u_diag[j];
            x[j] = xj;
            if xj.is_zero() {
                continue;
            }
            for idx in self.u_col_ptr[j]..self.u_col_ptr[j + 1] {
                x[self.u_row_idx[idx]] -= self.u_val[idx] * xj;
            }
        }
    }

    /// Solve `A_block^T * x = b`.
    pub fn solve_block_transpose(&self, b: &[T], x: &mut [T]) {
        let n = self.n;
        if n == 1 {
            x[0] = b[0] / self.u_diag[0];
            return;
        }
        let mut y = b.to_vec();
        // Forward solve U^T y = b
        for j in 0..n {
            let mut sum = y[j];
            for idx in self.u_col_ptr[j]..self.u_col_ptr[j + 1] {
                sum -= self.u_val[idx] * y[self.u_row_idx[idx]];
            }
            y[j] = sum / self.u_diag[j];
        }
        // Backward solve L^T z = y
        for j in (0..n).rev() {
            let mut sum = y[j];
            for idx in self.l_col_ptr[j]..self.l_col_ptr[j + 1] {
                sum -= self.l_val[idx] * y[self.l_row_idx[idx]];
            }
            y[j] = sum;
        }
        // Unpermute: A^T = U^T L^T P => x[p[k]] = y[k]
        for k in 0..n {
            x[self.p[k]] = y[k];
        }
    }

    /// Fast fixed-pivot numerical refactorization reusing `pinv`, `l_row_idx`, and `u_row_idx`.
    /// Returns `Err(SmallPivot)` if any pivot fails numerical tolerance so caller can re-pivot.
    pub fn refactor_block(&mut self, csc: &CscMatrix<T>, tol_diag: f64) -> Result<(), LinalgError> {
        let n = self.n;
        if n == 1 {
            let val = if csc.values.is_empty() {
                T::ZERO
            } else {
                csc.values[0]
            };
            let a = val.abs();
            if a == 0.0 || !a.is_finite() {
                return Err(LinalgError::SmallPivot { index: 0 });
            }
            self.u_diag[0] = val;
            self.min_piv = a;
            self.max_piv = a;
            return Ok(());
        }

        let mut x = vec![T::ZERO; n];
        self.min_piv = f64::INFINITY;
        self.max_piv = 0.0;

        for k in 0..n {
            // Scatter column `k` of `csc` into dense workspace `x` in pivoted row coordinates
            for pos in csc.col_ptr[k]..csc.col_ptr[k + 1] {
                let piv_r = self.pinv[csc.row_idx[pos]];
                x[piv_r] += csc.values[pos];
            }

            // Sparse lower-triangular solve using known nonzeros in column `k` of U (`u_row_idx` is sorted!)
            for u_pos in self.u_col_ptr[k]..self.u_col_ptr[k + 1] {
                let j = self.u_row_idx[u_pos];
                let xj = x[j];
                self.u_val[u_pos] = xj;
                x[j] = T::ZERO;
                if xj.is_zero() {
                    continue;
                }
                for l_pos in self.l_col_ptr[j]..self.l_col_ptr[j + 1] {
                    x[self.l_row_idx[l_pos]] -= self.l_val[l_pos] * xj;
                }
            }

            // Diagonal pivot check
            let piv = x[k];
            x[k] = T::ZERO;
            let piv_abs = piv.abs();
            if piv_abs == 0.0 || !piv_abs.is_finite() {
                // Clean workspace before returning
                for l_pos in self.l_col_ptr[k]..self.l_col_ptr[k + 1] {
                    x[self.l_row_idx[l_pos]] = T::ZERO;
                }
                return Err(LinalgError::SmallPivot { index: k });
            }

            let mut max_sub = piv_abs;
            for l_pos in self.l_col_ptr[k]..self.l_col_ptr[k + 1] {
                max_sub = max_sub.max(x[self.l_row_idx[l_pos]].abs());
            }
            if piv_abs < tol_diag * max_sub {
                for l_pos in self.l_col_ptr[k]..self.l_col_ptr[k + 1] {
                    x[self.l_row_idx[l_pos]] = T::ZERO;
                }
                return Err(LinalgError::SmallPivot { index: k });
            }

            self.u_diag[k] = piv;
            self.min_piv = self.min_piv.min(piv_abs);
            self.max_piv = self.max_piv.max(piv_abs);

            // Extract column `k` of L
            for l_pos in self.l_col_ptr[k]..self.l_col_ptr[k + 1] {
                let r = self.l_row_idx[l_pos];
                self.l_val[l_pos] = x[r] / piv;
                x[r] = T::ZERO;
            }
        }

        Ok(())
    }
}

/// Gilbert-Peierls left-looking sparse LU factorization of a single diagonal block `csc`.
pub fn factor_block<T: Scalar>(
    csc: &CscMatrix<T>,
    tol_diag: f64,
) -> Result<BlockLu<T>, LinalgError> {
    let n = csc.n;
    if n == 1 {
        let val = if csc.values.is_empty() {
            T::ZERO
        } else {
            csc.values[0]
        };
        let a = val.abs();
        if a == 0.0 || !a.is_finite() {
            return Err(LinalgError::Singular { index: 0 });
        }
        return Ok(BlockLu {
            n: 1,
            l_col_ptr: vec![0, 0],
            l_row_idx: Vec::new(),
            l_val: Vec::new(),
            u_col_ptr: vec![0, 0],
            u_row_idx: Vec::new(),
            u_val: Vec::new(),
            u_diag: vec![val],
            pinv: vec![0],
            p: vec![0],
            min_piv: a,
            max_piv: a,
        });
    }

    let mut l_col_ptr = vec![0usize; n + 1];
    let mut l_row_orig: Vec<usize> = Vec::with_capacity(csc.nnz() * 2);
    let mut l_val: Vec<T> = Vec::with_capacity(csc.nnz() * 2);

    let mut u_col_ptr = vec![0usize; n + 1];
    let mut u_row_idx: Vec<usize> = Vec::with_capacity(csc.nnz() * 2);
    let mut u_val: Vec<T> = Vec::with_capacity(csc.nnz() * 2);
    let mut u_diag = vec![T::ZERO; n];

    // `pinv[orig_row] = piv_step` (UNPIVOTED if not yet chosen as pivot)
    let mut pinv = vec![UNPIVOTED; n];
    let mut p = vec![0usize; n];

    // Dense workspace indexed by `orig_row`
    let mut x = vec![T::ZERO; n];
    // Mark array for DFS reachability (stamp = k + 1)
    let mut mark = vec![0usize; n];
    // DFS explicit call stack: `(j, next_l_pos)`
    let mut dfs_stack: Vec<(usize, usize)> = Vec::with_capacity(n);
    // Topological order of reachable pivoted columns `j < k` (post-order reversed)
    let mut reach_cols: Vec<usize> = Vec::with_capacity(n);
    // Unpivoted rows touched during column `k` solve
    let mut unpiv_rows: Vec<usize> = Vec::with_capacity(n);

    let mut min_piv = f64::INFINITY;
    let mut max_piv = 0.0_f64;

    for k in 0..n {
        let stamp = k + 1;
        reach_cols.clear();
        unpiv_rows.clear();

        // 1. Symbolic DFS reachability in L's DAG from nonzeros of A[:, k]
        for pos in csc.col_ptr[k]..csc.col_ptr[k + 1] {
            let r = csc.row_idx[pos];
            x[r] += csc.values[pos];
            if mark[r] == stamp {
                continue;
            }
            let piv_step = pinv[r];
            if piv_step == UNPIVOTED {
                mark[r] = stamp;
                unpiv_rows.push(r);
                continue;
            }
            // Start iterative DFS from pivoted column `piv_step`
            mark[r] = stamp;
            dfs_stack.clear();
            dfs_stack.push((piv_step, l_col_ptr[piv_step]));

            while let Some((j, lpos)) = dfs_stack.pop() {
                let lend = l_col_ptr[j + 1];
                let mut lp = lpos;
                let mut descended = false;
                while lp < lend {
                    let nr = l_row_orig[lp];
                    lp += 1;
                    if mark[nr] == stamp {
                        continue;
                    }
                    mark[nr] = stamp;
                    let next_j = pinv[nr];
                    if next_j == UNPIVOTED {
                        unpiv_rows.push(nr);
                    } else {
                        dfs_stack.push((j, lp));
                        dfs_stack.push((next_j, l_col_ptr[next_j]));
                        descended = true;
                        break;
                    }
                }
                if !descended {
                    reach_cols.push(j);
                }
            }
        }

        // Reverse post-order gives topological order (note: for numerical solve in DAG,
        // `reach_cols.iter().rev()` visits dependencies before dependents!)
        reach_cols.reverse();

        // 2. Numeric sparse triangular solve: L * x = A[:, k]
        for &j in &reach_cols {
            let orig_r_j = p[j];
            let xj = x[orig_r_j];
            if xj.is_zero() {
                continue;
            }
            for lp in l_col_ptr[j]..l_col_ptr[j + 1] {
                let nr = l_row_orig[lp];
                x[nr] -= l_val[lp] * xj;
            }
        }

        // 3. Partial pivoting with diagonal preference over `unpiv_rows`
        let mut max_abs = 0.0_f64;
        let mut best_orig_r = UNPIVOTED;
        let mut diag_orig_r = UNPIVOTED;
        let mut diag_abs = 0.0_f64;

        for &r in &unpiv_rows {
            let a = x[r].abs();
            if r == k {
                diag_orig_r = r;
                diag_abs = a;
            }
            if a > max_abs {
                max_abs = a;
                best_orig_r = r;
            }
        }

        if best_orig_r == UNPIVOTED || max_abs == 0.0 || !max_abs.is_finite() {
            return Err(LinalgError::Singular { index: k });
        }

        // Prefer diagonal entry if it meets `tol_diag * max_abs`
        let piv_orig_r = if diag_orig_r != UNPIVOTED && diag_abs >= tol_diag * max_abs {
            diag_orig_r
        } else {
            best_orig_r
        };

        let piv_val = x[piv_orig_r];
        let piv_abs = piv_val.abs();
        min_piv = min_piv.min(piv_abs);
        max_piv = max_piv.max(piv_abs);

        pinv[piv_orig_r] = k;
        p[k] = piv_orig_r;
        u_diag[k] = piv_val;
        x[piv_orig_r] = T::ZERO;

        // 4. Store column `k` of U sorted in ascending pivoted row index `j` (crucial for fast refactor!)
        reach_cols.sort_unstable();
        for &j in &reach_cols {
            let orig_r_j = p[j];
            let val = x[orig_r_j];
            x[orig_r_j] = T::ZERO;
            u_row_idx.push(j);
            u_val.push(val);
        }
        u_col_ptr[k + 1] = u_row_idx.len();

        // 5. Store column `k` of L (still in `orig_row` coords during factorization; converted to pivoted at end)
        for &r in &unpiv_rows {
            if r == piv_orig_r {
                continue;
            }
            let val = x[r];
            x[r] = T::ZERO;
            if !val.is_zero() {
                l_row_orig.push(r);
                l_val.push(val / piv_val);
            }
        }
        l_col_ptr[k + 1] = l_row_orig.len();
    }

    // Convert L row indices from original row coordinates to final pivoted row coordinates
    let l_row_idx: Vec<usize> = l_row_orig.into_iter().map(|r| pinv[r]).collect();

    Ok(BlockLu {
        n,
        l_col_ptr,
        l_row_idx,
        l_val,
        u_col_ptr,
        u_row_idx,
        u_val,
        u_diag,
        pinv,
        p,
        min_piv,
        max_piv,
    })
}
