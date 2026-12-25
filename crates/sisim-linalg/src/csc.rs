// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::hash::{Hash, Hasher};

use crate::scalar::Scalar;

/// Compressed Sparse Column (CSC) matrix of dimension `n x n`.
#[derive(Debug, Clone)]
pub struct CscMatrix<T: Scalar> {
    pub n: usize,
    pub col_ptr: Vec<usize>,
    pub row_idx: Vec<usize>,
    pub values: Vec<T>,
}

impl<T: Scalar> CscMatrix<T> {
    pub fn empty(n: usize) -> Self {
        Self {
            n,
            col_ptr: vec![0; n + 1],
            row_idx: Vec::new(),
            values: Vec::new(),
        }
    }

    pub fn nnz(&self) -> usize {
        self.values.len()
    }

    /// Hash of the sparsity pattern `(n, col_ptr, row_idx)` for fast refactor eligibility checks.
    pub fn structure_hash(&self) -> u64 {
        let mut h = std::collections::hash_map::DefaultHasher::new();
        self.n.hash(&mut h);
        self.col_ptr.hash(&mut h);
        self.row_idx.hash(&mut h);
        h.finish()
    }

    pub fn matvec(&self, x: &[T], y: &mut [T]) {
        y.fill(T::ZERO);
        for (j, &xj) in x.iter().enumerate().take(self.n) {
            if xj.is_zero() {
                continue;
            }
            for idx in self.col_ptr[j]..self.col_ptr[j + 1] {
                y[self.row_idx[idx]] += self.values[idx] * xj;
            }
        }
    }

    pub fn matvec_transpose(&self, x: &[T], y: &mut [T]) {
        for (j, yj) in y.iter_mut().enumerate().take(self.n) {
            let mut sum = T::ZERO;
            for idx in self.col_ptr[j]..self.col_ptr[j + 1] {
                sum += self.values[idx] * x[self.row_idx[idx]];
            }
            *yj = sum;
        }
    }

    pub fn to_dense_row_major(&self) -> Vec<T> {
        let mut out = vec![T::ZERO; self.n * self.n];
        for j in 0..self.n {
            for idx in self.col_ptr[j]..self.col_ptr[j + 1] {
                out[self.row_idx[idx] * self.n + j] += self.values[idx];
            }
        }
        out
    }
}

/// Reusable triplet accumulator for building `CscMatrix<T>`.
/// Supports both stateless `build_csc` and pattern-cached `build_csc_cached`
/// (which skips `O(NNZ log NNZ)` sorting when the emitted `(col, row)` sequence matches
/// the previous Newton-Raphson iteration, falling back cleanly on any topology change).
#[derive(Debug, Clone, Default)]
pub struct TripletBuilder<T: Scalar> {
    pub n: usize,
    entries: Vec<(usize, usize, T)>,
    last_coords: Vec<(usize, usize)>,
    entry_to_csc: Vec<usize>,
    cached_col_ptr: Vec<usize>,
    cached_row_idx: Vec<usize>,
    cached_nnz: usize,
}

impl<T: Scalar> TripletBuilder<T> {
    pub fn new(n: usize) -> Self {
        Self {
            n,
            entries: Vec::new(),
            last_coords: Vec::new(),
            entry_to_csc: Vec::new(),
            cached_col_ptr: Vec::new(),
            cached_row_idx: Vec::new(),
            cached_nnz: 0,
        }
    }

    pub fn with_capacity(n: usize, cap: usize) -> Self {
        Self {
            n,
            entries: Vec::with_capacity(cap),
            last_coords: Vec::new(),
            entry_to_csc: Vec::new(),
            cached_col_ptr: Vec::new(),
            cached_row_idx: Vec::new(),
            cached_nnz: 0,
        }
    }

    pub fn clear(&mut self) {
        self.entries.clear();
    }

    #[inline]
    pub fn add(&mut self, row: usize, col: usize, val: T) {
        debug_assert!(row < self.n && col < self.n);
        self.entries.push((col, row, val));
    }

    /// Build a sorted CSC matrix using cached `(col, row)` coordinate mapping when unchanged.
    /// Both the fast path and initial/rebuild path sum duplicates in exact ascending insertion
    /// order `0..entries.len()`, guaranteeing bit-identical `values`.
    pub fn build_csc_cached(&mut self) -> CscMatrix<T> {
        let len = self.entries.len();
        let pattern_matches = !self.cached_col_ptr.is_empty()
            && self.cached_col_ptr.len() == self.n + 1
            && len == self.last_coords.len()
            && self
                .entries
                .iter()
                .zip(self.last_coords.iter())
                .all(|(&(c, r, _), &lc)| (c, r) == lc);

        if pattern_matches {
            let mut values = vec![T::ZERO; self.cached_nnz];
            for (k, &(_, _, val)) in self.entries.iter().enumerate() {
                values[self.entry_to_csc[k]] += val;
            }
            return CscMatrix {
                n: self.n,
                col_ptr: self.cached_col_ptr.clone(),
                row_idx: self.cached_row_idx.clone(),
                values,
            };
        }

        // Rebuild coordinate cache using stable sort by `(col, row)` so duplicate insertion order is preserved.
        self.last_coords.clear();
        self.last_coords.reserve(len);
        for &(c, r, _) in &self.entries {
            self.last_coords.push((c, r));
        }

        let mut perm: Vec<usize> = (0..len).collect();
        perm.sort_by_key(|&k| (self.entries[k].0, self.entries[k].1));

        let mut col_ptr = vec![0usize; self.n + 1];
        let mut row_idx = Vec::with_capacity(len);
        let mut values = Vec::with_capacity(len);
        self.entry_to_csc.resize(len, 0);

        let mut cur_col = 0usize;
        let mut i = 0usize;
        while i < len {
            let k0 = perm[i];
            let (col, row, mut val) = self.entries[k0];
            while cur_col < col {
                cur_col += 1;
                col_ptr[cur_col] = row_idx.len();
            }
            let csc_idx = row_idx.len();
            self.entry_to_csc[k0] = csc_idx;
            i += 1;
            while i < len {
                let ki = perm[i];
                let (nc, nr, nv) = self.entries[ki];
                if nc == col && nr == row {
                    val += nv;
                    self.entry_to_csc[ki] = csc_idx;
                    i += 1;
                } else {
                    break;
                }
            }
            row_idx.push(row);
            values.push(val);
        }
        while cur_col < self.n {
            cur_col += 1;
            col_ptr[cur_col] = row_idx.len();
        }

        self.cached_nnz = values.len();
        self.cached_col_ptr = col_ptr.clone();
        self.cached_row_idx = row_idx.clone();

        CscMatrix {
            n: self.n,
            col_ptr,
            row_idx,
            values,
        }
    }

    /// Sort by `(col, row)`, sum duplicate entries, and construct a sorted CSC matrix.
    pub fn build_csc(&self) -> CscMatrix<T> {
        let mut sorted = self.entries.clone();
        sorted.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

        let mut col_ptr = vec![0usize; self.n + 1];
        let mut row_idx = Vec::with_capacity(sorted.len());
        let mut values = Vec::with_capacity(sorted.len());

        let mut cur_col = 0usize;
        let mut iter = sorted.into_iter().peekable();
        while let Some((col, row, mut val)) = iter.next() {
            while let Some(&(nc, nr, nv)) = iter.peek() {
                if nc == col && nr == row {
                    val += nv;
                    iter.next();
                } else {
                    break;
                }
            }
            while cur_col < col {
                cur_col += 1;
                col_ptr[cur_col] = row_idx.len();
            }
            row_idx.push(row);
            values.push(val);
        }
        while cur_col < self.n {
            cur_col += 1;
            col_ptr[cur_col] = row_idx.len();
        }

        CscMatrix {
            n: self.n,
            col_ptr,
            row_idx,
            values,
        }
    }
}
