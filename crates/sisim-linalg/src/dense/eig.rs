// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use crate::complex::Complex64;
use crate::error::LinalgError;

/// Reduce real `n x n` matrix `h` (row-major) to upper Hessenberg form in-place via Householder similarity.
fn reduce_to_hessenberg(n: usize, h: &mut [f64]) {
    if n <= 2 {
        return;
    }
    let mut v = vec![0.0_f64; n];
    for k in 0..(n - 2) {
        let mut norm_sq = 0.0_f64;
        for r in (k + 1)..n {
            let val = h[r * n + k];
            norm_sq += val * val;
        }
        let norm = norm_sq.sqrt();
        if norm == 0.0 {
            continue;
        }
        let x0 = h[(k + 1) * n + k];
        let alpha = if x0 >= 0.0 { -norm } else { norm };
        let v0 = x0 - alpha;

        v[k + 1] = 1.0;
        let mut v_norm_sq = 1.0_f64;
        for r in (k + 2)..n {
            v[r] = h[r * n + k] / v0;
            v_norm_sq += v[r] * v[r];
        }
        let beta = 2.0 / v_norm_sq;

        // Left multiply: H := (I - beta v v^T) H on rows (k+1..n), cols (k..n)
        for j in k..n {
            let mut dot = 0.0;
            for r in (k + 1)..n {
                dot += v[r] * h[r * n + j];
            }
            let s = beta * dot;
            for r in (k + 1)..n {
                h[r * n + j] -= s * v[r];
            }
        }
        // Clean numerical noise below subdiagonal
        for r in (k + 2)..n {
            h[r * n + k] = 0.0;
        }

        // Right multiply: H := H (I - beta v v^T) on rows (0..n), cols (k+1..n)
        for r in 0..n {
            let mut dot = 0.0;
            for c in (k + 1)..n {
                dot += h[r * n + c] * v[c];
            }
            let s = beta * dot;
            for c in (k + 1)..n {
                h[r * n + c] -= s * v[c];
            }
        }
    }
}

/// Balance real `n x n` matrix by diagonal similarity scaling to improve eigenvalue accuracy.
fn balance(n: usize, a: &mut [f64]) {
    let radix = 2.0_f64;
    let sqrdx = radix * radix;
    let mut converged = false;
    while !converged {
        converged = true;
        for i in 0..n {
            let mut r = 0.0_f64;
            let mut c = 0.0_f64;
            for j in 0..n {
                if j != i {
                    c += a[j * n + i].abs();
                    r += a[i * n + j].abs();
                }
            }
            if c > 0.0 && r > 0.0 {
                let mut g = r / radix;
                let mut f = 1.0_f64;
                let s = c + r;
                while c < g {
                    f *= radix;
                    c *= sqrdx;
                }
                g = r * radix;
                while c > g {
                    f /= radix;
                    c /= sqrdx;
                }
                if (c + r) / f < 0.95 * s {
                    converged = false;
                    let inv_f = 1.0 / f;
                    for j in 0..n {
                        a[i * n + j] *= inv_f;
                    }
                    for j in 0..n {
                        a[j * n + i] *= f;
                    }
                }
            }
        }
    }
}

/// Compute all eigenvalues (real & complex) of a general real `n x n` matrix (row-major)
/// via balancing + Householder Hessenberg reduction + Francis implicit double-shift QR.
pub fn real_eigenvalues(n: usize, a: &[f64]) -> Result<Vec<Complex64>, LinalgError> {
    if a.len() != n * n {
        return Err(LinalgError::DimensionMismatch {
            expected: n * n,
            got: a.len(),
        });
    }
    if n == 0 {
        return Ok(Vec::new());
    }
    if n == 1 {
        return Ok(vec![Complex64::new(a[0], 0.0)]);
    }

    let mut h = a.to_vec();
    balance(n, &mut h);
    reduce_to_hessenberg(n, &mut h);

    let eps = f64::EPSILON;
    let mut eigs = Vec::with_capacity(n);
    let mut nn = n; // active submatrix size 0..nn
    let mut total_iter = 0usize;
    let max_total_iter = 60 * n;

    while nn > 0 {
        let mut iter = 0usize;
        let m_idx = nn - 1;

        loop {
            // Find smallest index `l` in 0..=m_idx where subdiagonal h[l, l-1] is negligible
            let mut l = m_idx;
            while l > 0 {
                let s = h[(l - 1) * n + (l - 1)].abs() + h[l * n + l].abs();
                let thresh = eps * if s == 0.0 { 1.0 } else { s };
                if h[l * n + (l - 1)].abs() <= thresh {
                    h[l * n + (l - 1)] = 0.0;
                    break;
                }
                l -= 1;
            }

            if l == m_idx {
                // 1x1 block converged
                eigs.push(Complex64::new(h[m_idx * n + m_idx], 0.0));
                nn -= 1;
                break;
            }

            if l == m_idx - 1 {
                // 2x2 block converged
                let a11 = h[l * n + l];
                let a12 = h[l * n + m_idx];
                let a21 = h[m_idx * n + l];
                let a22 = h[m_idx * n + m_idx];
                let tr = 0.5 * (a11 + a22);
                let d = 0.5 * (a11 - a22);
                let disc = d * d + a12 * a21;
                if disc >= 0.0 {
                    let s = disc.sqrt();
                    eigs.push(Complex64::new(tr + s, 0.0));
                    eigs.push(Complex64::new(tr - s, 0.0));
                } else {
                    let s = (-disc).sqrt();
                    eigs.push(Complex64::new(tr, s));
                    eigs.push(Complex64::new(tr, -s));
                }
                nn -= 2;
                break;
            }

            iter += 1;
            total_iter += 1;
            if total_iter > max_total_iter {
                return Err(LinalgError::EigNoConvergence);
            }

            // Compute Francis double shift (or exceptional shift every 10 iters)
            let (s_shift, t_shift) = if iter.is_multiple_of(10) {
                let s_val =
                    h[m_idx * n + (m_idx - 1)].abs() + h[(m_idx - 1) * n + (m_idx - 2)].abs();
                let x = 0.75 * s_val + h[m_idx * n + m_idx];
                let y = -0.4375 * s_val * s_val;
                (2.0 * x, x * x - y)
            } else {
                let a11 = h[(m_idx - 1) * n + (m_idx - 1)];
                let a12 = h[(m_idx - 1) * n + m_idx];
                let a21 = h[m_idx * n + (m_idx - 1)];
                let a22 = h[m_idx * n + m_idx];
                (a11 + a22, a11 * a22 - a12 * a21)
            };

            // Find starting row `m` for bulge chase
            let mut m = m_idx - 2;
            let mut p = 0.0_f64;
            let mut q = 0.0_f64;
            let mut r = 0.0_f64;
            while m >= l {
                let h_mm = h[m * n + m];
                let h_m1m = h[(m + 1) * n + m];
                let h_mm1 = h[m * n + (m + 1)];
                let h_m1m1 = h[(m + 1) * n + (m + 1)];
                let h_m2m1 = h[(m + 2) * n + (m + 1)];

                p = h_mm * h_mm - s_shift * h_mm + t_shift + h_mm1 * h_m1m;
                q = h_m1m * (h_mm + h_m1m1 - s_shift);
                r = h_m1m * h_m2m1;
                let sc = p.abs() + q.abs() + r.abs();
                if sc > 0.0 {
                    p /= sc;
                    q /= sc;
                    r /= sc;
                }
                if m == l {
                    break;
                }
                let lhs = h[m * n + (m - 1)].abs() * (q.abs() + r.abs());
                let rhs =
                    eps * p.abs() * (h[(m - 1) * n + (m - 1)].abs() + h_mm.abs() + h_m1m1.abs());
                if lhs <= rhs {
                    break;
                }
                m -= 1;
            }

            // Implicit QR bulge chase from `m` to `m_idx - 1`
            for k in m..m_idx {
                let not_last = k != m_idx - 1;
                if k != m {
                    p = h[k * n + (k - 1)];
                    q = h[(k + 1) * n + (k - 1)];
                    r = if not_last {
                        h[(k + 2) * n + (k - 1)]
                    } else {
                        0.0
                    };
                    let sc = p.abs() + q.abs() + r.abs();
                    if sc == 0.0 {
                        continue;
                    }
                    p /= sc;
                    q /= sc;
                    r /= sc;
                }
                let mut s = (p * p + q * q + r * r).sqrt();
                if s == 0.0 {
                    continue;
                }
                if p < 0.0 {
                    s = -s;
                }
                if k != m {
                    // Restore scaled subdiagonal
                    let orig_sc = h[k * n + (k - 1)].abs()
                        + h[(k + 1) * n + (k - 1)].abs()
                        + if not_last {
                            h[(k + 2) * n + (k - 1)].abs()
                        } else {
                            0.0
                        };
                    h[k * n + (k - 1)] = -s * orig_sc;
                    h[(k + 1) * n + (k - 1)] = 0.0;
                    if not_last {
                        h[(k + 2) * n + (k - 1)] = 0.0;
                    }
                } else if l != m {
                    h[k * n + (k - 1)] = -h[k * n + (k - 1)];
                }

                p += s;
                let x = p / s;
                let y = q / s;
                let z = r / s;
                let q_div_p = q / p;
                let r_div_p = r / p;

                // Row modification (cols k..nn)
                for j in k..nn {
                    let mut tmp = h[k * n + j] + q_div_p * h[(k + 1) * n + j];
                    if not_last {
                        tmp += r_div_p * h[(k + 2) * n + j];
                        h[(k + 2) * n + j] -= tmp * z;
                    }
                    h[(k + 1) * n + j] -= tmp * y;
                    h[k * n + j] -= tmp * x;
                }

                // Column modification (rows l..=min(m_idx, k+3))
                let row_end = m_idx.min(k + 3);
                for i in l..=row_end {
                    let mut tmp = x * h[i * n + k] + y * h[i * n + (k + 1)];
                    if not_last {
                        tmp += z * h[i * n + (k + 2)];
                        h[i * n + (k + 2)] -= tmp * r_div_p;
                    }
                    h[i * n + (k + 1)] -= tmp * q_div_p;
                    h[i * n + k] -= tmp;
                }
            }
        }
    }

    Ok(eigs)
}

/// Cyclic Jacobi eigensolver for real symmetric `n x n` matrices.
/// Returns `(eigenvalues, eigenvectors_row_major)` where column `j` of `V` is eigenvector `j`.
pub fn sym_eigen(n: usize, a: &[f64]) -> Result<(Vec<f64>, Vec<f64>), LinalgError> {
    if a.len() != n * n {
        return Err(LinalgError::DimensionMismatch {
            expected: n * n,
            got: a.len(),
        });
    }
    let mut m = a.to_vec();
    let mut v = vec![0.0_f64; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }

    let max_sweeps = 100;
    for _ in 0..max_sweeps {
        let mut max_off = 0.0_f64;
        for p in 0..n {
            for q in (p + 1)..n {
                max_off = max_off.max(m[p * n + q].abs());
            }
        }
        if max_off <= 1e-14 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = m[p * n + q];
                if apq.abs() <= 1e-15 {
                    continue;
                }
                let app = m[p * n + p];
                let aqq = m[q * n + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                m[p * n + p] = app - t * apq;
                m[q * n + q] = aqq + t * apq;
                m[p * n + q] = 0.0;
                m[q * n + p] = 0.0;

                for r in 0..n {
                    if r != p && r != q {
                        let arp = m[r * n + p];
                        let arq = m[r * n + q];
                        let nrp = c * arp - s * arq;
                        let nrq = s * arp + c * arq;
                        m[r * n + p] = nrp;
                        m[p * n + r] = nrp;
                        m[r * n + q] = nrq;
                        m[q * n + r] = nrq;
                    }
                    let vrp = v[r * n + p];
                    let vrq = v[r * n + q];
                    v[r * n + p] = c * vrp - s * vrq;
                    v[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
    }

    let vals = (0..n).map(|i| m[i * n + i]).collect();
    Ok((vals, v))
}
