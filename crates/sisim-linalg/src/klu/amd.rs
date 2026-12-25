// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors
// Algorithm: P. R. Amestoy, T. A. Davis & I. S. Duff, "Algorithm 837: AMD, An Approximate Minimum Degree Ordering Algorithm", ACM TOMS 30(3), 2004.

use std::collections::BTreeSet;

/// Approximate Minimum Degree (AMD) symmetric fill-reducing ordering for an undirected graph
/// represented by symmetric adjacency lists `adj[0..n]` (no self-loops).
/// Returns permutation `perm` of `0..n`.
pub fn amd_order(n: usize, adj: &[Vec<usize>]) -> Vec<usize> {
    if n <= 2 {
        return (0..n).collect();
    }

    // Quotient-graph representation using explicit neighbor sets + dense-node deferral
    let dense_thresh = ((10.0 * (n as f64).sqrt()) as usize).max(16);
    let mut dense_nodes = Vec::new();
    let mut alive = vec![true; n];
    let mut neighbors: Vec<BTreeSet<usize>> = Vec::with_capacity(n);

    for (u, list) in adj.iter().enumerate() {
        if list.len() > dense_thresh {
            dense_nodes.push(u);
            alive[u] = false;
            neighbors.push(BTreeSet::new());
        } else {
            let mut s = BTreeSet::new();
            for &v in list {
                if v != u {
                    s.insert(v);
                }
            }
            neighbors.push(s);
        }
    }

    // Remove dense nodes from remaining adjacency sets
    if !dense_nodes.is_empty() {
        for s in &mut neighbors {
            for &d in &dense_nodes {
                s.remove(&d);
            }
        }
    }

    // Degree buckets for O(1) amortized minimum-degree selection
    let mut degree = vec![0usize; n];
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); n + 1];
    let mut min_deg = n;
    for u in 0..n {
        if alive[u] {
            let d = neighbors[u].len();
            degree[u] = d;
            buckets[d].push(u);
            min_deg = min_deg.min(d);
        }
    }

    let mut perm = Vec::with_capacity(n);
    let target_alive = n - dense_nodes.len();

    while perm.len() < target_alive {
        // Find next alive vertex with minimum current degree
        while min_deg <= n && buckets[min_deg].is_empty() {
            min_deg += 1;
        }
        if min_deg > n {
            break;
        }
        let u = buckets[min_deg].pop().unwrap();
        if !alive[u] || degree[u] != min_deg {
            continue;
        }

        alive[u] = false;
        perm.push(u);

        let clique: Vec<usize> = neighbors[u].iter().copied().collect();
        neighbors[u].clear();

        // Eliminate `u`: form clique among its neighbors
        for (idx_a, &a) in clique.iter().enumerate() {
            if !alive[a] {
                continue;
            }
            neighbors[a].remove(&u);
            for &b in &clique[(idx_a + 1)..] {
                if alive[b] {
                    neighbors[a].insert(b);
                    neighbors[b].insert(a);
                }
            }
        }

        // Update degrees and push into buckets
        for &a in &clique {
            if !alive[a] {
                continue;
            }
            let new_d = neighbors[a].len().min(n);
            if new_d != degree[a] {
                degree[a] = new_d;
                buckets[new_d].push(a);
                if new_d < min_deg {
                    min_deg = new_d;
                }
            }
        }
    }

    // Append deferred dense nodes at the end
    perm.extend_from_slice(&dense_nodes);
    perm
}
