// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors
// Algorithm: T. A. Davis & E. Palamadai Natarajan, "Algorithm 907: KLU, A Direct Sparse Solver for Circuit Simulation Problems", ACM TOMS 37(3), 2010.

pub mod amd;
pub mod btf;
pub mod kernel;

use crate::csc::CscMatrix;
use crate::error::LinalgError;
use crate::scalar::Scalar;
use crate::traits::SparseLu;

use btf::BtfResult;
use kernel::BlockLu;

/// Clean-room KLU sparse LU solver:
/// 1. BTF (maximum transversal + Tarjan SCC) decomposes `A` into block upper-triangular form.
/// 2. Within each diagonal block, AMD orders columns/rows symmetrically.
/// 3. Each diagonal block is factored via Gilbert-Peierls left-looking sparse LU with
///    partial pivoting, diagonal preference, and row equilibration.
/// 4. Subsequent factorizations with the same sparsity pattern use fast fixed-pivot `refactor`.
#[derive(Debug, Clone)]
pub struct KluSolver<T: Scalar> {
    n: usize,
    pattern_hash: u64,
    /// Global row/col permutations combining BTF + per-block AMD:
    /// Permuted matrix `B` has `B[r, c] = A[p[r], q[c]]`.
    p: Vec<usize>,
    q: Vec<usize>,
    p_inv: Vec<usize>,
    q_inv: Vec<usize>,
    /// Block boundaries `r_bounds[b]..r_bounds[b+1]` for `b = 0..n_blocks`.
    block_bounds: Vec<usize>,
    /// Diagonal block LU factors.
    blocks: Vec<BlockLu<T>>,
    /// Off-diagonal upper-block entries stored per block `b`: `(row_in_B, col_in_B, csc_val_idx)`.
    off_diag_entries: Vec<Vec<(usize, usize, usize)>>,
    /// Cached values of off-diagonal entries for solve.
    off_diag_vals: Vec<Vec<(usize, usize, T)>>,
    /// Per-block CSC mapping: for each block `b`, `(local_csc, map_to_global_csc_val_idx)`.
    block_csc_maps: Vec<(CscMatrix<T>, Vec<usize>)>,
    /// Row scaling factors `row_scale[r]` applied to `B` (`B_scaled[r, :] = B[r, :] / row_scale[r]`).
    row_scale: Vec<f64>,
    pub tol_diag: f64,
    factored: bool,
    min_piv: f64,
    max_piv: f64,
}

impl<T: Scalar> Default for KluSolver<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: Scalar> KluSolver<T> {
    pub fn new() -> Self {
        Self {
            n: 0,
            pattern_hash: 0,
            p: Vec::new(),
            q: Vec::new(),
            p_inv: Vec::new(),
            q_inv: Vec::new(),
            block_bounds: Vec::new(),
            blocks: Vec::new(),
            off_diag_entries: Vec::new(),
            off_diag_vals: Vec::new(),
            block_csc_maps: Vec::new(),
            row_scale: Vec::new(),
            tol_diag: 1e-3,
            factored: false,
            min_piv: f64::INFINITY,
            max_piv: 0.0,
        }
    }

    fn build_symbolic(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError> {
        let n = csc.n;
        self.n = n;
        self.factored = false;

        // Step 1: BTF decomposition (max transversal + Tarjan SCC)
        let BtfResult {
            row_perm: mut p,
            col_perm: mut q,
            block_bounds,
            structural_rank,
        } = btf::compute_btf(n, &csc.col_ptr, &csc.row_idx);

        if structural_rank < n {
            return Err(LinalgError::Singular {
                index: structural_rank,
            });
        }

        // Build inverse maps for BTF permuted coordinates
        let mut p_inv = vec![0usize; n];
        let mut q_inv = vec![0usize; n];
        for i in 0..n {
            p_inv[p[i]] = i;
            q_inv[q[i]] = i;
        }

        // Step 2: Apply AMD ordering inside each diagonal block of size > 2
        let n_blocks = block_bounds.len().saturating_sub(1);
        for b in 0..n_blocks {
            let start = block_bounds[b];
            let end = block_bounds[b + 1];
            let bsize = end - start;
            if bsize <= 2 {
                continue;
            }
            // Extract local pattern of block `b`
            let mut adj: Vec<Vec<usize>> = vec![Vec::new(); bsize];
            for local_c in 0..bsize {
                let orig_c = q[start + local_c];
                for pos in csc.col_ptr[orig_c]..csc.col_ptr[orig_c + 1] {
                    let btf_r = p_inv[csc.row_idx[pos]];
                    if btf_r >= start && btf_r < end {
                        let local_r = btf_r - start;
                        if local_r != local_c {
                            adj[local_c].push(local_r);
                            adj[local_r].push(local_c);
                        }
                    }
                }
            }
            for nbrs in &mut adj {
                nbrs.sort_unstable();
                nbrs.dedup();
            }
            let amd_perm = amd::amd_order(bsize, &adj);
            let old_p = p[start..end].to_vec();
            let old_q = q[start..end].to_vec();
            for i in 0..bsize {
                p[start + i] = old_p[amd_perm[i]];
                q[start + i] = old_q[amd_perm[i]];
            }
        }

        // Recompute global inverse permutations
        for i in 0..n {
            p_inv[p[i]] = i;
            q_inv[q[i]] = i;
        }

        // Map each row/col in B to its block id
        let mut block_of = vec![0usize; n];
        for b in 0..n_blocks {
            for slot in &mut block_of[block_bounds[b]..block_bounds[b + 1]] {
                *slot = b;
            }
        }

        // Build per-block local CSC structures and off-diagonal upper-triangular lists
        let mut block_csc_maps = Vec::with_capacity(n_blocks);
        let mut off_diag_entries: Vec<Vec<(usize, usize, usize)>> = vec![Vec::new(); n_blocks];

        for b in 0..n_blocks {
            let start = block_bounds[b];
            let end = block_bounds[b + 1];
            let bsize = end - start;

            let mut col_ptr = vec![0usize; bsize + 1];
            let mut row_idx = Vec::new();
            let mut val_map = Vec::new();

            for local_c in 0..bsize {
                let b_col = start + local_c;
                let orig_c = q[b_col];
                let mut col_entries: Vec<(usize, usize)> = Vec::new();
                for pos in csc.col_ptr[orig_c]..csc.col_ptr[orig_c + 1] {
                    let b_row = p_inv[csc.row_idx[pos]];
                    let rb = block_of[b_row];
                    if rb == b {
                        col_entries.push((b_row - start, pos));
                    } else {
                        // In BTF upper-triangular form, rb < b (entries above diagonal block `b`)
                        off_diag_entries[b].push((b_row, b_col, pos));
                    }
                }
                col_entries.sort_unstable_by_key(|&(r, _)| r);
                for (lr, pos) in col_entries {
                    row_idx.push(lr);
                    val_map.push(pos);
                }
                col_ptr[local_c + 1] = row_idx.len();
            }

            let local_csc = CscMatrix {
                n: bsize,
                col_ptr,
                row_idx,
                values: vec![T::ZERO; val_map.len()],
            };
            block_csc_maps.push((local_csc, val_map));
        }

        self.p = p;
        self.q = q;
        self.p_inv = p_inv;
        self.q_inv = q_inv;
        self.block_bounds = block_bounds;
        self.blocks = Vec::with_capacity(n_blocks);
        self.off_diag_entries = off_diag_entries;
        self.off_diag_vals = vec![Vec::new(); n_blocks];
        self.block_csc_maps = block_csc_maps;
        self.row_scale = vec![1.0; n];
        self.pattern_hash = csc.structure_hash();
        Ok(())
    }

    fn compute_row_scales(&mut self, csc: &CscMatrix<T>) {
        self.row_scale.fill(0.0);
        for orig_c in 0..self.n {
            for pos in csc.col_ptr[orig_c]..csc.col_ptr[orig_c + 1] {
                let b_row = self.p_inv[csc.row_idx[pos]];
                self.row_scale[b_row] = self.row_scale[b_row].max(csc.values[pos].abs());
            }
        }
        for s in &mut self.row_scale {
            if *s == 0.0 || !s.is_finite() {
                *s = 1.0;
            }
        }
    }

    fn populate_values(&mut self, csc: &CscMatrix<T>) {
        let n_blocks = self.block_csc_maps.len();
        for b in 0..n_blocks {
            let start = self.block_bounds[b];
            let (ref mut local_csc, ref val_map) = self.block_csc_maps[b];
            for (k, &orig_pos) in val_map.iter().enumerate() {
                let b_row = start + local_csc.row_idx[k];
                local_csc.values[k] = csc.values[orig_pos].scale_f64(1.0 / self.row_scale[b_row]);
            }
            let off_v = &mut self.off_diag_vals[b];
            off_v.clear();
            off_v.reserve(self.off_diag_entries[b].len());
            for &(b_row, b_col, orig_pos) in &self.off_diag_entries[b] {
                let scaled = csc.values[orig_pos].scale_f64(1.0 / self.row_scale[b_row]);
                off_v.push((b_row, b_col, scaled));
            }
        }
    }
}

impl<T: Scalar> SparseLu<T> for KluSolver<T> {
    fn analyze(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError> {
        self.build_symbolic(csc)
    }

    fn factor(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError> {
        if self.pattern_hash != csc.structure_hash() || self.block_csc_maps.is_empty() {
            self.build_symbolic(csc)?;
        }
        self.compute_row_scales(csc);
        self.populate_values(csc);

        self.blocks.clear();
        self.min_piv = f64::INFINITY;
        self.max_piv = 0.0;

        let n_blocks = self.block_csc_maps.len();
        for b in 0..n_blocks {
            let start = self.block_bounds[b];
            let local_csc = &self.block_csc_maps[b].0;
            let blu = kernel::factor_block(local_csc, self.tol_diag).map_err(|e| match e {
                LinalgError::Singular { index } => LinalgError::Singular {
                    index: self.p[start + index],
                },
                other => other,
            })?;
            self.min_piv = self.min_piv.min(blu.min_piv);
            self.max_piv = self.max_piv.max(blu.max_piv);
            self.blocks.push(blu);
        }

        self.factored = true;
        Ok(())
    }

    fn refactor(&mut self, csc: &CscMatrix<T>) -> Result<(), LinalgError> {
        if !self.factored || self.pattern_hash != csc.structure_hash() {
            return self.factor(csc);
        }
        self.compute_row_scales(csc);
        self.populate_values(csc);

        self.min_piv = f64::INFINITY;
        self.max_piv = 0.0;

        let n_blocks = self.block_csc_maps.len();
        for b in 0..n_blocks {
            let local_csc = &self.block_csc_maps[b].0;
            if self.blocks[b]
                .refactor_block(local_csc, self.tol_diag)
                .is_err()
            {
                // Pivot dropped below tolerance -> re-factor this block with full pivoting
                let start = self.block_bounds[b];
                self.blocks[b] =
                    kernel::factor_block(local_csc, self.tol_diag).map_err(|e| match e {
                        LinalgError::Singular { index } => LinalgError::Singular {
                            index: self.p[start + index],
                        },
                        other => other,
                    })?;
            }
            self.min_piv = self.min_piv.min(self.blocks[b].min_piv);
            self.max_piv = self.max_piv.max(self.blocks[b].max_piv);
        }
        Ok(())
    }

    fn solve(&self, rhs: &[T], out: &mut [T]) -> Result<(), LinalgError> {
        if !self.factored {
            return Err(LinalgError::NotFactored);
        }
        if rhs.len() != self.n || out.len() != self.n {
            return Err(LinalgError::DimensionMismatch {
                expected: self.n,
                got: rhs.len(),
            });
        }

        // Permute & scale RHS: y[b_row] = rhs[p[b_row]] / row_scale[b_row]
        let mut y = vec![T::ZERO; self.n];
        for b_row in 0..self.n {
            y[b_row] = rhs[self.p[b_row]].scale_f64(1.0 / self.row_scale[b_row]);
        }

        // Block back-substitution from last block down to block 0
        let n_blocks = self.blocks.len();
        let mut x_b = vec![T::ZERO; self.n];
        for b in (0..n_blocks).rev() {
            let start = self.block_bounds[b];
            let end = self.block_bounds[b + 1];
            self.blocks[b].solve_block(&y[start..end], &mut x_b[start..end]);

            // Subtract off-diagonal upper-block contributions from earlier blocks' RHS
            for &(b_row, b_col, val) in &self.off_diag_vals[b] {
                y[b_row] -= val * x_b[b_col];
            }
        }

        // Unpermute columns: out[q[b_col]] = x_b[b_col]
        for b_col in 0..self.n {
            out[self.q[b_col]] = x_b[b_col];
        }
        Ok(())
    }

    fn solve_transpose(&self, rhs: &[T], out: &mut [T]) -> Result<(), LinalgError> {
        if !self.factored {
            return Err(LinalgError::NotFactored);
        }
        if rhs.len() != self.n || out.len() != self.n {
            return Err(LinalgError::DimensionMismatch {
                expected: self.n,
                got: rhs.len(),
            });
        }

        // A = P^T * R * B * Q^T  =>  A^T = Q * B^T * R * P
        // 1. z = Q^T * rhs -> z[b_col] = rhs[q[b_col]]
        let mut z = vec![T::ZERO; self.n];
        for b_col in 0..self.n {
            z[b_col] = rhs[self.q[b_col]];
        }

        // 2. Forward block solve B^T * w = z (block 0 up to last block)
        let n_blocks = self.blocks.len();
        let mut w = vec![T::ZERO; self.n];
        for b in 0..n_blocks {
            let start = self.block_bounds[b];
            let end = self.block_bounds[b + 1];
            // Subtract transpose of off-diagonal entries: for (b_row, b_col, val) with b_row < start,
            // B^T[b_col, b_row] = val, so z[b_col] -= val * w[b_row]
            for &(b_row, b_col, val) in &self.off_diag_vals[b] {
                z[b_col] -= val * w[b_row];
            }
            self.blocks[b].solve_block_transpose(&z[start..end], &mut w[start..end]);
        }

        // 3. Unscale & unpermute rows: out[p[b_row]] = w[b_row] / row_scale[b_row]
        for b_row in 0..self.n {
            out[self.p[b_row]] = w[b_row].scale_f64(1.0 / self.row_scale[b_row]);
        }
        Ok(())
    }

    fn nnz_lu(&self) -> usize {
        self.blocks.iter().map(BlockLu::nnz).sum()
    }

    fn rcond_estimate(&self) -> f64 {
        if !self.factored || self.max_piv == 0.0 || !self.min_piv.is_finite() {
            0.0
        } else {
            (self.min_piv / self.max_piv).clamp(0.0, 1.0)
        }
    }
}
