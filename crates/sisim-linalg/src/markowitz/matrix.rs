// SPDX-License-Identifier: Apache-2.0 AND LicenseRef-Sparse-1.3
// Copyright 2026 The SISim Authors (modifications, Apache-2.0)
//
// Derived from ngspice-47 src/maths/sparse/spalloc.c, spbuild.c, spdefs.h (Sparse 1.3)
// Copyright (c) 1985,86,87,88,89,90 by Kenneth S. Kundert and the
// University of California. See licenses/Sparse-1.3.txt

use crate::csc::CscMatrix;
use crate::scalar::Scalar;

pub const NIL: usize = usize::MAX;

#[derive(Debug, Clone)]
pub struct Element<T: Scalar> {
    pub row: usize,
    pub col: usize,
    pub val: T,
    pub next_in_row: usize,
    pub next_in_col: usize,
}

/// Arena-backed orthogonal linked-list sparse matrix (Sparse 1.3 data structure, safe Rust).
#[derive(Debug, Clone)]
pub struct SparseMatrix<T: Scalar> {
    pub n: usize,
    pub elements: Vec<Element<T>>,
    pub first_in_row: Vec<usize>,
    pub first_in_col: Vec<usize>,
    pub diag: Vec<usize>,

    /// Mapping from external index to internal (pivoted) index and vice-versa.
    pub ext_to_int_row: Vec<usize>,
    pub int_to_ext_row: Vec<usize>,
    pub ext_to_int_col: Vec<usize>,
    pub int_to_ext_col: Vec<usize>,

    /// Markowitz counts for active submatrix (`number of off-diagonal elements in row/col`).
    pub markowitz_row: Vec<usize>,
    pub markowitz_col: Vec<usize>,

    /// Cached element indices matching the input CSC values for O(nnz) refactor reload.
    pub csc_handles: Vec<usize>,

    pub rel_threshold: f64,
    pub abs_threshold: f64,
    pub factored: bool,
    pub min_piv: f64,
    pub max_piv: f64,
}

impl<T: Scalar> SparseMatrix<T> {
    pub fn new(n: usize, rel_threshold: f64, abs_threshold: f64) -> Self {
        Self {
            n,
            elements: Vec::new(),
            first_in_row: vec![NIL; n],
            first_in_col: vec![NIL; n],
            diag: vec![NIL; n],
            ext_to_int_row: (0..n).collect(),
            int_to_ext_row: (0..n).collect(),
            ext_to_int_col: (0..n).collect(),
            int_to_ext_col: (0..n).collect(),
            markowitz_row: vec![0; n],
            markowitz_col: vec![0; n],
            csc_handles: Vec::new(),
            rel_threshold,
            abs_threshold,
            factored: false,
            min_piv: f64::INFINITY,
            max_piv: 0.0,
        }
    }

    pub fn is_factored(&self) -> bool {
        self.factored
    }

    pub fn nnz(&self) -> usize {
        self.elements.len()
    }

    pub fn rcond_estimate(&self) -> f64 {
        if !self.factored || self.max_piv == 0.0 || !self.min_piv.is_finite() {
            0.0
        } else {
            (self.min_piv / self.max_piv).clamp(0.0, 1.0)
        }
    }

    /// Find or create an element at internal `(row, col)` keeping row and column lists sorted.
    pub fn get_or_create_element(&mut self, row: usize, col: usize) -> (usize, bool) {
        // Fast check on diagonal
        if row == col && self.diag[row] != NIL {
            return (self.diag[row], false);
        }

        // Search column list (sorted by `row`)
        let mut prev_c = NIL;
        let mut cur_c = self.first_in_col[col];
        while cur_c != NIL && self.elements[cur_c].row < row {
            prev_c = cur_c;
            cur_c = self.elements[cur_c].next_in_col;
        }
        if cur_c != NIL && self.elements[cur_c].row == row {
            return (cur_c, false);
        }

        // Search row list (sorted by `col`)
        let mut prev_r = NIL;
        let mut cur_r = self.first_in_row[row];
        while cur_r != NIL && self.elements[cur_r].col < col {
            prev_r = cur_r;
            cur_r = self.elements[cur_r].next_in_row;
        }

        let idx = self.elements.len();
        self.elements.push(Element {
            row,
            col,
            val: T::ZERO,
            next_in_row: cur_r,
            next_in_col: cur_c,
        });

        if prev_c == NIL {
            self.first_in_col[col] = idx;
        } else {
            self.elements[prev_c].next_in_col = idx;
        }
        if prev_r == NIL {
            self.first_in_row[row] = idx;
        } else {
            self.elements[prev_r].next_in_row = idx;
        }

        if row == col {
            self.diag[row] = idx;
        }
        (idx, true)
    }

    pub fn load_csc(&mut self, csc: &CscMatrix<T>) {
        self.csc_handles.clear();
        self.csc_handles.reserve(csc.values.len());
        for j in 0..csc.n {
            for pos in csc.col_ptr[j]..csc.col_ptr[j + 1] {
                let r = csc.row_idx[pos];
                let (h, _) = self.get_or_create_element(r, j);
                self.elements[h].val += csc.values[pos];
                self.csc_handles.push(h);
            }
        }
    }

    pub fn reload_values_only(&mut self, csc: &CscMatrix<T>) {
        for elem in &mut self.elements {
            elem.val = T::ZERO;
        }
        for (&h, &v) in self.csc_handles.iter().zip(csc.values.iter()) {
            self.elements[h].val += v;
        }
    }

    /// Swap two internal rows `r1` and `r2` (`r1 < r2`) and update all column-list links and permutations.
    pub fn exchange_rows(&mut self, r1: usize, r2: usize) {
        if r1 == r2 {
            return;
        }
        let (lo, hi) = if r1 < r2 { (r1, r2) } else { (r2, r1) };

        // Swap row head pointers & Markowitz row counts
        self.first_in_row.swap(lo, hi);
        self.markowitz_row.swap(lo, hi);

        // Update permutation maps
        let ext_lo = self.int_to_ext_row[lo];
        let ext_hi = self.int_to_ext_row[hi];
        self.int_to_ext_row[lo] = ext_hi;
        self.int_to_ext_row[hi] = ext_lo;
        self.ext_to_int_row[ext_lo] = hi;
        self.ext_to_int_row[ext_hi] = lo;

        // Collect all columns touched by either row so we can keep column lists sorted by `row`
        let mut touched_cols = Vec::new();
        let mut p = self.first_in_row[lo];
        while p != NIL {
            self.elements[p].row = lo;
            touched_cols.push(self.elements[p].col);
            p = self.elements[p].next_in_row;
        }
        let mut p = self.first_in_row[hi];
        while p != NIL {
            self.elements[p].row = hi;
            touched_cols.push(self.elements[p].col);
            p = self.elements[p].next_in_row;
        }
        touched_cols.sort_unstable();
        touched_cols.dedup();

        // Re-sort each touched column list (simple extract & re-link in sorted row order)
        for col in touched_cols {
            self.resort_col(col);
        }

        // Refresh diag pointers for `lo` and `hi`
        self.diag[lo] = self.find_in_col(lo, lo);
        self.diag[hi] = self.find_in_col(hi, hi);
    }

    /// Swap two internal columns `c1` and `c2` and update all row-list links and permutations.
    pub fn exchange_cols(&mut self, c1: usize, c2: usize) {
        if c1 == c2 {
            return;
        }
        let (lo, hi) = if c1 < c2 { (c1, c2) } else { (c2, c1) };

        self.first_in_col.swap(lo, hi);
        self.markowitz_col.swap(lo, hi);

        let ext_lo = self.int_to_ext_col[lo];
        let ext_hi = self.int_to_ext_col[hi];
        self.int_to_ext_col[lo] = ext_hi;
        self.int_to_ext_col[hi] = ext_lo;
        self.ext_to_int_col[ext_lo] = hi;
        self.ext_to_int_col[ext_hi] = lo;

        let mut touched_rows = Vec::new();
        let mut p = self.first_in_col[lo];
        while p != NIL {
            self.elements[p].col = lo;
            touched_rows.push(self.elements[p].row);
            p = self.elements[p].next_in_col;
        }
        let mut p = self.first_in_col[hi];
        while p != NIL {
            self.elements[p].col = hi;
            touched_rows.push(self.elements[p].row);
            p = self.elements[p].next_in_col;
        }
        touched_rows.sort_unstable();
        touched_rows.dedup();

        for row in touched_rows {
            self.resort_row(row);
        }

        self.diag[lo] = self.find_in_col(lo, lo);
        self.diag[hi] = self.find_in_col(hi, hi);
    }

    fn find_in_col(&self, row: usize, col: usize) -> usize {
        let mut p = self.first_in_col[col];
        while p != NIL && self.elements[p].row < row {
            p = self.elements[p].next_in_col;
        }
        if p != NIL && self.elements[p].row == row {
            p
        } else {
            NIL
        }
    }

    fn resort_col(&mut self, col: usize) {
        let mut items = Vec::new();
        let mut p = self.first_in_col[col];
        while p != NIL {
            items.push((self.elements[p].row, p));
            p = self.elements[p].next_in_col;
        }
        items.sort_unstable_by_key(|&(r, _)| r);
        let mut head = NIL;
        for &(_, idx) in items.iter().rev() {
            self.elements[idx].next_in_col = head;
            head = idx;
        }
        self.first_in_col[col] = head;
    }

    fn resort_row(&mut self, row: usize) {
        let mut items = Vec::new();
        let mut p = self.first_in_row[row];
        while p != NIL {
            items.push((self.elements[p].col, p));
            p = self.elements[p].next_in_row;
        }
        items.sort_unstable_by_key(|&(c, _)| c);
        let mut head = NIL;
        for &(_, idx) in items.iter().rev() {
            self.elements[idx].next_in_row = head;
            head = idx;
        }
        self.first_in_row[row] = head;
    }
}
