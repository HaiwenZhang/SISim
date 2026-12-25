// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors
// Algorithm: I. S. Duff, "Algorithm 575: Permutations for a Zero-Free Diagonal", ACM TOMS 7(3), 1981;
//            R. E. Tarjan, "Depth-First Search and Linear Graph Algorithms", SIAM J. Comput. 1(2), 1972;
//            A. Pothen & C.-J. Fan, "Computing the Block Triangular Form of a Sparse Matrix", ACM TOMS 16(4), 1990.

const UNMATCHED: usize = usize::MAX;

#[derive(Debug, Clone)]
pub struct BtfResult {
    /// Row permutation: permuted row `i` is original row `row_perm[i]`.
    pub row_perm: Vec<usize>,
    /// Column permutation: permuted col `j` is original col `col_perm[j]`.
    pub col_perm: Vec<usize>,
    /// Block boundaries: block `b` spans `block_bounds[b]..block_bounds[b+1]`.
    pub block_bounds: Vec<usize>,
    /// Number of matched rows (structural rank).
    pub structural_rank: usize,
}

/// Compute maximum transversal (zero-free diagonal matching) via augmenting paths (Duff MC21).
/// Returns `col_match[row] = col` (or `UNMATCHED`) and `row_match[col] = row`.
pub fn max_transversal(
    n: usize,
    col_ptr: &[usize],
    row_idx: &[usize],
) -> (Vec<usize>, Vec<usize>, usize) {
    let mut row_to_col = vec![UNMATCHED; n];
    let mut col_to_row = vec![UNMATCHED; n];
    let mut visited = vec![0usize; n];
    let mut cursor = vec![0usize; n];
    let mut matched = 0usize;

    // Cheap greedy initial pass: prefer existing diagonal entry if present
    for col in 0..n {
        let mut diag_found = false;
        for &r in &row_idx[col_ptr[col]..col_ptr[col + 1]] {
            if r == col && row_to_col[r] == UNMATCHED {
                row_to_col[r] = col;
                col_to_row[col] = r;
                matched += 1;
                diag_found = true;
                break;
            }
        }
        if !diag_found {
            for &r in &row_idx[col_ptr[col]..col_ptr[col + 1]] {
                if row_to_col[r] == UNMATCHED {
                    row_to_col[r] = col;
                    col_to_row[col] = r;
                    matched += 1;
                    break;
                }
            }
        }
    }

    // Iterative DFS augmenting-path search for remaining unmatched columns
    let mut stack: Vec<(usize, usize)> = Vec::new(); // (col, next_pos_in_col)
    let mut parent_row = vec![UNMATCHED; n];

    for start_col in 0..n {
        if col_to_row[start_col] != UNMATCHED {
            continue;
        }
        let stamp = start_col + 1;
        stack.clear();
        // Quick lookahead for immediate free row in `start_col`
        let mut found_row = UNMATCHED;
        for &r in &row_idx[col_ptr[start_col]..col_ptr[start_col + 1]] {
            if row_to_col[r] == UNMATCHED {
                row_to_col[r] = start_col;
                col_to_row[start_col] = r;
                matched += 1;
                found_row = r;
                break;
            }
        }
        if found_row != UNMATCHED {
            continue;
        }

        cursor[start_col] = col_ptr[start_col];
        stack.push((start_col, col_ptr[start_col]));

        'dfs: while let Some((c, pos)) = stack.pop() {
            let end = col_ptr[c + 1];
            let mut p = pos;
            while p < end {
                let r = row_idx[p];
                p += 1;
                if visited[r] == stamp {
                    continue;
                }
                visited[r] = stamp;
                let owner_c = row_to_col[r];
                if owner_c == UNMATCHED {
                    // Augment along the path back to `start_col`
                    let mut cur_r = r;
                    let mut cur_c = c;
                    loop {
                        let prev_r = col_to_row[cur_c];
                        row_to_col[cur_r] = cur_c;
                        col_to_row[cur_c] = cur_r;
                        if cur_c == start_col {
                            break;
                        }
                        cur_r = prev_r;
                        cur_c = parent_row[cur_r];
                    }
                    matched += 1;
                    break 'dfs;
                }
                // Check cheap lookahead in `owner_c`
                let mut free_in_owner = UNMATCHED;
                for &nr in &row_idx[col_ptr[owner_c]..col_ptr[owner_c + 1]] {
                    if row_to_col[nr] == UNMATCHED {
                        free_in_owner = nr;
                        break;
                    }
                }
                if free_in_owner != UNMATCHED {
                    parent_row[r] = c;
                    let mut cur_r = free_in_owner;
                    let mut cur_c = owner_c;
                    loop {
                        let prev_r = col_to_row[cur_c];
                        row_to_col[cur_r] = cur_c;
                        col_to_row[cur_c] = cur_r;
                        if cur_c == start_col {
                            break;
                        }
                        cur_r = prev_r;
                        cur_c = parent_row[cur_r];
                    }
                    matched += 1;
                    break 'dfs;
                }

                // Push current frame back and descend into `owner_c`
                parent_row[r] = c;
                stack.push((c, p));
                stack.push((owner_c, col_ptr[owner_c]));
                continue 'dfs;
            }
        }
    }

    (row_to_col, col_to_row, matched)
}

/// Compute Block Upper Triangular Form (BTF):
/// 1. Find maximum transversal `col_to_row` so `A[col_to_row[j], j] != 0`.
/// 2. Run iterative Tarjan SCC on directed graph `j -> row_to_col[r]` for each nonzero `(r, j)`.
///    Because edges go `j -> u` when column `j` has nonzero in row matched to `u`,
///    Tarjan outputs SCCs in reverse topological order of outgoing edges:
///    if `j` has a nonzero in row of `u` (`u` precedes `j` in block upper-triangular form!),
///    then `u` appears BEFORE `j` in Tarjan's emission order!
pub fn compute_btf(n: usize, col_ptr: &[usize], row_idx: &[usize]) -> BtfResult {
    let (row_to_col, col_to_row, rank) = max_transversal(n, col_ptr, row_idx);
    if rank < n {
        return BtfResult {
            row_perm: (0..n).collect(),
            col_perm: (0..n).collect(),
            block_bounds: vec![0, n],
            structural_rank: rank,
        };
    }

    // Iterative Tarjan's SCC algorithm
    let mut index = vec![0usize; n];
    let mut lowlink = vec![0usize; n];
    let mut on_stack = vec![false; n];
    let mut tarjan_stack: Vec<usize> = Vec::with_capacity(n);
    let mut call_stack: Vec<(usize, usize)> = Vec::with_capacity(n);
    let mut next_index = 1usize;

    let mut col_perm = Vec::with_capacity(n);
    let mut block_bounds = vec![0usize];

    for start in 0..n {
        if index[start] != 0 {
            continue;
        }
        index[start] = next_index;
        lowlink[start] = next_index;
        next_index += 1;
        tarjan_stack.push(start);
        on_stack[start] = true;
        call_stack.push((start, col_ptr[start]));

        while let Some((v, pos)) = call_stack.pop() {
            let end = col_ptr[v + 1];
            let mut p = pos;
            let mut descended = false;
            while p < end {
                let r = row_idx[p];
                p += 1;
                let w = row_to_col[r];
                if w == v {
                    continue;
                }
                if index[w] == 0 {
                    // Save resume point for `v` and descend into `w`
                    call_stack.push((v, p));
                    index[w] = next_index;
                    lowlink[w] = next_index;
                    next_index += 1;
                    tarjan_stack.push(w);
                    on_stack[w] = true;
                    call_stack.push((w, col_ptr[w]));
                    descended = true;
                    break;
                } else if on_stack[w] {
                    lowlink[v] = lowlink[v].min(index[w]);
                }
            }
            if descended {
                continue;
            }
            // All neighbors of `v` processed
            if lowlink[v] == index[v] {
                loop {
                    let w = tarjan_stack.pop().unwrap();
                    on_stack[w] = false;
                    col_perm.push(w);
                    if w == v {
                        break;
                    }
                }
                block_bounds.push(col_perm.len());
            }
            // Propagate lowlink to caller frame
            if let Some(&(parent, _)) = call_stack.last() {
                lowlink[parent] = lowlink[parent].min(lowlink[v]);
            }
        }
    }

    let row_perm: Vec<usize> = col_perm.iter().map(|&c| col_to_row[c]).collect();
    BtfResult {
        row_perm,
        col_perm,
        block_bounds,
        structural_rank: rank,
    }
}
