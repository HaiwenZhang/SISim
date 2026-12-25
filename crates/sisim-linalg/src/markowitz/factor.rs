// SPDX-License-Identifier: Apache-2.0 AND LicenseRef-Sparse-1.3
// Copyright 2026 The SISim Authors (modifications, Apache-2.0)
//
// Derived from ngspice-47 src/maths/sparse/spfactor.c (Sparse 1.3)
// Copyright (c) 1985,86,87,88,89,90 by Kenneth S. Kundert and the
// University of California. See licenses/Sparse-1.3.txt

use crate::error::LinalgError;
use crate::markowitz::matrix::{NIL, SparseMatrix};
use crate::scalar::Scalar;

impl<T: Scalar> SparseMatrix<T> {
    /// Count active elements in each row and column for Markowitz heuristic.
    fn init_markowitz_counts(&mut self) {
        self.markowitz_row.fill(0);
        self.markowitz_col.fill(0);
        for elem in &self.elements {
            self.markowitz_row[elem.row] += 1;
            self.markowitz_col[elem.col] += 1;
        }
        for i in 0..self.n {
            self.markowitz_row[i] = self.markowitz_row[i].saturating_sub(1);
            self.markowitz_col[i] = self.markowitz_col[i].saturating_sub(1);
        }
    }

    /// Maximum element magnitude in active portion (`row >= step`) of column `col`.
    fn max_in_active_col(&self, col: usize, step: usize) -> f64 {
        let mut max_v = 0.0_f64;
        let mut p = self.first_in_col[col];
        while p != NIL {
            if self.elements[p].row >= step {
                max_v = max_v.max(self.elements[p].val.abs1());
            }
            p = self.elements[p].next_in_col;
        }
        max_v
    }

    /// Search for best Markowitz pivot at elimination `step`:
    /// 1. Prefer diagonal pivots satisfying relative/absolute threshold with smallest Markowitz product.
    /// 2. Fall back to full active submatrix Markowitz search (essential for MNA voltage-source zero diagonals).
    fn select_pivot(&self, step: usize) -> Option<(usize, usize)> {
        let mut best_diag: Option<(usize, usize, f64)> = None; // (idx, product, mag)

        // Pass 1: diagonal search (Sparse 1.3 SearchDiagonal)
        for i in step..self.n {
            let d = self.diag[i];
            if d == NIL {
                continue;
            }
            let mag = self.elements[d].val.abs1();
            if mag <= self.abs_threshold || mag == 0.0 {
                continue;
            }
            let col_max = self.max_in_active_col(i, step);
            if mag >= self.rel_threshold * col_max {
                let prod = self.markowitz_row[i].saturating_mul(self.markowitz_col[i]);
                let better = match best_diag {
                    None => true,
                    Some((_, bp, bm)) => prod < bp || (prod == bp && mag > bm),
                };
                if better {
                    best_diag = Some((i, prod, mag));
                    if prod == 0 {
                        break;
                    }
                }
            }
        }
        if let Some((i, _, _)) = best_diag {
            return Some((i, i));
        }

        // Pass 2: full active submatrix search (Sparse 1.3 SearchEntireMatrix)
        let mut best: Option<(usize, usize, usize, f64)> = None; // (row, col, prod, mag)
        for col in step..self.n {
            let col_max = self.max_in_active_col(col, step);
            if col_max <= self.abs_threshold || col_max == 0.0 {
                continue;
            }
            let thresh = (self.rel_threshold * col_max).max(self.abs_threshold);
            let mut p = self.first_in_col[col];
            while p != NIL {
                let r = self.elements[p].row;
                if r >= step {
                    let mag = self.elements[p].val.abs1();
                    if mag >= thresh && mag > 0.0 {
                        let prod = self.markowitz_row[r].saturating_mul(self.markowitz_col[col]);
                        let better = match best {
                            None => true,
                            Some((_, _, bp, bm)) => prod < bp || (prod == bp && mag > bm),
                        };
                        if better {
                            best = Some((r, col, prod, mag));
                            if prod == 0 {
                                return Some((r, col));
                            }
                        }
                    }
                }
                p = self.elements[p].next_in_col;
            }
        }

        best.map(|(r, c, _, _)| (r, c))
    }

    /// Perform full Markowitz-ordered LU factorization (`order_and_factor`).
    pub fn order_and_factor(&mut self) -> Result<(), LinalgError> {
        self.factored = false;
        self.min_piv = f64::INFINITY;
        self.max_piv = 0.0;
        self.init_markowitz_counts();

        for step in 0..self.n {
            let Some((piv_r, piv_c)) = self.select_pivot(step) else {
                return Err(LinalgError::Singular {
                    index: self.int_to_ext_row[step],
                });
            };

            if piv_r != step {
                self.exchange_rows(step, piv_r);
            }
            if piv_c != step {
                self.exchange_cols(step, piv_c);
            }

            let diag_idx = self.diag[step];
            if diag_idx == NIL {
                return Err(LinalgError::Singular {
                    index: self.int_to_ext_row[step],
                });
            }
            let piv_val = self.elements[diag_idx].val;
            let piv_abs = piv_val.abs();
            if piv_abs == 0.0 || !piv_abs.is_finite() {
                return Err(LinalgError::Singular {
                    index: self.int_to_ext_row[step],
                });
            }
            self.min_piv = self.min_piv.min(piv_abs);
            self.max_piv = self.max_piv.max(piv_abs);

            // Store reciprocal on diagonal (Sparse 1.3 convention: diag holds 1/u_kk)
            let inv_piv = T::ONE / piv_val;
            self.elements[diag_idx].val = inv_piv;

            // Collect active row elements (col > step) and active col elements (row > step)
            let mut u_entries: Vec<(usize, T)> = Vec::new();
            let mut pr = self.elements[diag_idx].next_in_row;
            while pr != NIL {
                u_entries.push((self.elements[pr].col, self.elements[pr].val));
                self.markowitz_col[self.elements[pr].col] =
                    self.markowitz_col[self.elements[pr].col].saturating_sub(1);
                pr = self.elements[pr].next_in_row;
            }

            let mut l_entries: Vec<(usize, T)> = Vec::new();
            let mut pc = self.elements[diag_idx].next_in_col;
            while pc != NIL {
                let mult = self.elements[pc].val * inv_piv;
                self.elements[pc].val = mult;
                let row = self.elements[pc].row;
                l_entries.push((row, mult));
                self.markowitz_row[row] = self.markowitz_row[row].saturating_sub(1);
                pc = self.elements[pc].next_in_col;
            }

            // Rank-1 Schur complement update: A[r, c] -= L[r, step] * U[step, c]
            for &(row, mult) in &l_entries {
                if mult.is_zero() {
                    continue;
                }
                for &(col, uval) in &u_entries {
                    if uval.is_zero() {
                        continue;
                    }
                    let (idx, created) = self.get_or_create_element(row, col);
                    self.elements[idx].val -= mult * uval;
                    if created {
                        self.markowitz_row[row] += 1;
                        self.markowitz_col[col] += 1;
                    }
                }
            }
        }

        self.factored = true;
        Ok(())
    }

    /// Fast numerical-only factorization reusing the existing pivot order and fill-in structure.
    pub fn refactor_numeric(&mut self) -> Result<(), LinalgError> {
        self.min_piv = f64::INFINITY;
        self.max_piv = 0.0;

        for step in 0..self.n {
            let diag_idx = self.diag[step];
            if diag_idx == NIL {
                return Err(LinalgError::SmallPivot { index: step });
            }
            let piv_val = self.elements[diag_idx].val;
            let piv_abs = piv_val.abs();
            let col_max = self.max_in_active_col(step, step);
            if piv_abs == 0.0
                || !piv_abs.is_finite()
                || (col_max > 0.0 && piv_val.abs1() < self.rel_threshold * col_max)
            {
                return Err(LinalgError::SmallPivot { index: step });
            }
            self.min_piv = self.min_piv.min(piv_abs);
            self.max_piv = self.max_piv.max(piv_abs);

            let inv_piv = T::ONE / piv_val;
            self.elements[diag_idx].val = inv_piv;

            let mut u_entries: Vec<(usize, T)> = Vec::new();
            let mut pr = self.elements[diag_idx].next_in_row;
            while pr != NIL {
                u_entries.push((self.elements[pr].col, self.elements[pr].val));
                pr = self.elements[pr].next_in_row;
            }

            let mut pc = self.elements[diag_idx].next_in_col;
            while pc != NIL {
                let mult = self.elements[pc].val * inv_piv;
                self.elements[pc].val = mult;
                let row = self.elements[pc].row;
                if !mult.is_zero() {
                    // Walk row `row` in tandem with sorted `u_entries`
                    let mut p_row = self.first_in_row[row];
                    for &(col, uval) in &u_entries {
                        while p_row != NIL && self.elements[p_row].col < col {
                            p_row = self.elements[p_row].next_in_row;
                        }
                        if p_row != NIL && self.elements[p_row].col == col {
                            self.elements[p_row].val -= mult * uval;
                        } else {
                            return Err(LinalgError::StructureChanged);
                        }
                    }
                }
                pc = self.elements[pc].next_in_col;
            }
        }

        self.factored = true;
        Ok(())
    }
}
