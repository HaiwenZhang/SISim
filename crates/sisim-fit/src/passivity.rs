// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors
// Algorithms:
//   B. Gustavsen & A. Semlyen, "Fast Passivity Assessment for S-Parameter Rational Models Via a Half-Size Test Matrix", IEEE TMTT 56(12), 2008.
//   T. Dhaene, D. Deschrijver & N. Stevens, "Efficient Algorithm for Passivity Enforcement of S-Parameter-Based Macromodels", IEEE TMTT 57(2), 2009.
//   D. Deschrijver & T. Dhaene, "DC-Preserving Passivity Enforcement for S-Parameter Based Macromodels", IEEE TMTT 58(4), 2010.

use std::f64::consts::PI;

use rayon::prelude::*;
use sisim_linalg::{
    Complex64, DenseLu, DenseMatrix, HouseholderQr, Scalar, SparseLu, real_eigenvalues, sym_eigen,
};

use crate::vector_fit::{Pole, RationalModel, eval_basis_at, total_state_dim};

#[derive(Debug, Clone, Default)]
pub struct PassivityReport {
    pub initial_max_sigma: f64,
    pub final_max_sigma: f64,
    pub enforced: bool,
    pub perturbation_iters: usize,
    pub scale_applied: f64,
    /// Frequency intervals `(f_start_hz, f_stop_hz)` where half-size test detected violations
    /// (empty when strictly passive across all frequencies).
    pub violation_bands: Vec<(f64, f64)>,
}

/// Compute the largest singular value `sigma_max(S)` of an `n x n` complex matrix.
/// Uses exact Jacobi eigenvalues of the `2n x 2n` real Hermitian representation for `n <= 8`,
/// and power iteration on `S^H * S` for `n > 8` (fast O(n^2) for 22-port and 33-port networks).
pub fn max_singular_value(n: usize, s: &[Complex64]) -> f64 {
    if n == 0 {
        return 0.0;
    }
    if n == 1 {
        return s[0].abs();
    }

    let mut h = vec![Complex64::ZERO; n * n];
    for r in 0..n {
        for c in r..n {
            let mut sum = Complex64::ZERO;
            for k in 0..n {
                sum += s[k * n + r].conj() * s[k * n + c];
            }
            h[r * n + c] = sum;
            h[c * n + r] = sum.conj();
        }
    }

    if n <= 8 {
        let m = 2 * n;
        let mut sym = vec![0.0_f64; m * m];
        for r in 0..n {
            for c in 0..n {
                let v = h[r * n + c];
                sym[r * m + c] = v.re;
                sym[r * m + (n + c)] = -v.im;
                sym[(n + r) * m + c] = v.im;
                sym[(n + r) * m + (n + c)] = v.re;
            }
        }
        if let Ok((eigs, _)) = sym_eigen(m, &sym) {
            let max_lam = eigs.into_iter().fold(0.0_f64, f64::max);
            return max_lam.max(0.0).sqrt();
        }
    }

    let mut v = vec![Complex64::ZERO; n];
    let mut best_col = 0;
    let mut best_norm = 0.0_f64;
    for c in 0..n {
        let norm: f64 = (0..n).map(|r| s[r * n + c].norm_sqr()).sum();
        if norm > best_norm {
            best_norm = norm;
            best_col = c;
        }
    }
    if best_norm == 0.0 {
        return 0.0;
    }
    for (i, vi) in v.iter_mut().enumerate() {
        *vi = if i == best_col {
            Complex64::ONE
        } else {
            Complex64::new(0.05 / n as f64, 0.0)
        };
    }

    let mut w = vec![Complex64::ZERO; n];
    let mut lam = 0.0_f64;
    for _ in 0..35 {
        for r in 0..n {
            let mut sum = Complex64::ZERO;
            for c in 0..n {
                sum += h[r * n + c] * v[c];
            }
            w[r] = sum;
        }
        let norm = w.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        if norm == 0.0 {
            return 0.0;
        }
        lam = norm;
        let inv = 1.0 / norm;
        for i in 0..n {
            v[i] = w[i].scale_f64(inv);
        }
    }
    lam.max(0.0).sqrt()
}

/// Compute the singular-value excess matrix `S_viol = sum_{sigma_k > delta} (sigma_k - delta) * u_k * v_k^H`
/// for complex matrices up to `n <= 36` ports using exact Hermitian eigendecomposition of `S^H * S`.
fn singular_value_excess(n: usize, s: &[Complex64], delta: f64) -> Option<Vec<Complex64>> {
    if n == 0 || n > 36 {
        return None;
    }
    let mut h = vec![Complex64::ZERO; n * n];
    for r in 0..n {
        for c in r..n {
            let mut sum = Complex64::ZERO;
            for k in 0..n {
                sum += s[k * n + r].conj() * s[k * n + c];
            }
            h[r * n + c] = sum;
            h[c * n + r] = sum.conj();
        }
    }

    let m = 2 * n;
    let mut sym = vec![0.0_f64; m * m];
    for r in 0..n {
        for c in 0..n {
            let v = h[r * n + c];
            sym[r * m + c] = v.re;
            sym[r * m + (n + c)] = -v.im;
            sym[(n + r) * m + c] = v.im;
            sym[(n + r) * m + (n + c)] = v.re;
        }
    }
    let (eigs, vecs) = sym_eigen(m, &sym).ok()?;

    // Each Hermitian eigenvalue of `H` appears twice in `sym` with orthogonal eigenvectors `v` and `i*v`.
    // Deduplicate by keeping an orthonormal complex basis of right singular vectors with `sigma > delta`.
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| eigs[b].total_cmp(&eigs[a]));

    let mut chosen_v: Vec<(f64, Vec<Complex64>)> = Vec::new();
    for idx in order {
        let lam = eigs[idx];
        if lam <= delta * delta {
            break;
        }
        let sigma = lam.sqrt();
        // Extract complex vector `v` from column `idx` of `vecs`
        let mut vc = vec![Complex64::ZERO; n];
        for r in 0..n {
            vc[r] = Complex64::new(vecs[r * m + idx], vecs[(n + r) * m + idx]);
        }
        // Orthogonalize against previously accepted eigenvectors (discards the duplicate `i*v` copy)
        for (_, prev) in &chosen_v {
            let mut dot = Complex64::ZERO;
            for r in 0..n {
                dot += prev[r].conj() * vc[r];
            }
            for r in 0..n {
                vc[r] -= prev[r] * dot;
            }
        }
        let norm = vc.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        if norm > 0.25 {
            let inv = 1.0 / norm;
            for z in &mut vc {
                *z = z.scale_f64(inv);
            }
            chosen_v.push((sigma, vc));
            if chosen_v.len() >= n {
                break;
            }
        }
    }

    if chosen_v.is_empty() {
        return None;
    }

    let mut s_viol = vec![Complex64::ZERO; n * n];
    for (sigma, vc) in chosen_v {
        let excess = sigma - delta;
        // `u = (S * v) / sigma`
        let mut uc = vec![Complex64::ZERO; n];
        for r in 0..n {
            let mut sum = Complex64::ZERO;
            for c in 0..n {
                sum += s[r * n + c] * vc[c];
            }
            uc[r] = sum.scale_f64(1.0 / sigma);
        }
        // Add `excess * u * v^H`
        for r in 0..n {
            for c in 0..n {
                s_viol[r * n + c] += (uc[r] * vc[c].conj()).scale_f64(excess);
            }
        }
    }

    Some(s_viol)
}

fn invert_dense_real(n: usize, mat: &[f64]) -> Option<Vec<f64>> {
    let mut lu = DenseLu::new();
    lu.factor_dense(&DenseMatrix::from_row_major(n, n, mat.to_vec()))
        .ok()?;
    let mut inv = vec![0.0_f64; n * n];
    let mut rhs = vec![0.0_f64; n];
    let mut col = vec![0.0_f64; n];
    for j in 0..n {
        rhs.fill(0.0);
        rhs[j] = 1.0;
        lu.solve(&rhs, &mut col).ok()?;
        for i in 0..n {
            inv[i * n + j] = col[i];
        }
    }
    Some(inv)
}

/// Exact Gustavsen-Semlyen half-size passivity test matrix:
/// `P = (A - B*(D - I)^-1*C) * (A - B*(D + I)^-1*C)` (when `dim_a <= 80` and `I +/- D` nonsingular).
/// Purely negative real eigenvalues `lam < 0` identify exact crossover frequencies `f = sqrt(-lam) / (2*pi)`.
pub fn passivity_violation_bands(model: &RationalModel) -> Option<Vec<(f64, f64)>> {
    let p = model.num_ports;
    let dim_a = p * model.state_dim_per_port();
    if dim_a == 0 || dim_a > 80 {
        return None;
    }

    let (a, b, c, d) = model.state_space_abcd();
    let mut d_minus_i = d.clone();
    let mut d_plus_i = d;
    for i in 0..p {
        d_minus_i[i * p + i] -= 1.0;
        d_plus_i[i * p + i] += 1.0;
    }
    let inv_neg = invert_dense_real(p, &d_minus_i)?;
    let inv_pos = invert_dense_real(p, &d_plus_i)?;

    // Build `M_neg = A - B * inv_neg * C` and `M_pos = A - B * inv_pos * C`
    let build_m = |inv_mat: &[f64]| -> Vec<f64> {
        // tmp = inv_mat * C (p x dim_a)
        let mut tmp = vec![0.0_f64; p * dim_a];
        for i in 0..p {
            for k in 0..p {
                let dik = inv_mat[i * p + k];
                if dik == 0.0 {
                    continue;
                }
                for col in 0..dim_a {
                    tmp[i * dim_a + col] += dik * c[k * dim_a + col];
                }
            }
        }
        // M = A - B * tmp
        let mut m_mat = a.clone();
        for r in 0..dim_a {
            for k in 0..p {
                let brk = b[r * p + k];
                if brk == 0.0 {
                    continue;
                }
                for col in 0..dim_a {
                    m_mat[r * dim_a + col] -= brk * tmp[k * dim_a + col];
                }
            }
        }
        m_mat
    };

    let m_neg = build_m(&inv_neg);
    let m_pos = build_m(&inv_pos);

    // P = M_neg * M_pos
    let mut p_mat = vec![0.0_f64; dim_a * dim_a];
    for r in 0..dim_a {
        for k in 0..dim_a {
            let val = m_neg[r * dim_a + k];
            if val == 0.0 {
                continue;
            }
            for col in 0..dim_a {
                p_mat[r * dim_a + col] += val * m_pos[k * dim_a + col];
            }
        }
    }

    let eigs = real_eigenvalues(dim_a, &p_mat).ok()?;
    let mut crossovers = vec![0.0_f64];
    for e in eigs {
        if e.re < -1e-12 && e.im.abs() <= 1e-6 * e.re.abs() {
            let f_hz = (-e.re).sqrt() / (2.0 * PI);
            if f_hz.is_finite() && f_hz > 0.0 {
                crossovers.push(f_hz);
            }
        }
    }
    crossovers.sort_by(|x, y| x.total_cmp(y));
    crossovers.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * b.abs().max(1.0));

    let mut bands = Vec::new();
    for i in 0..crossovers.len() {
        let f_start = crossovers[i];
        let (f_stop, f_mid) = if i + 1 < crossovers.len() {
            let stop = crossovers[i + 1];
            (stop, 0.5 * (f_start + stop))
        } else {
            (f64::INFINITY, (f_start * 1.1).max(1e6))
        };
        let s_mid = model.eval_at(Complex64::new(0.0, 2.0 * PI * f_mid));
        if max_singular_value(p, &s_mid) > 1.0 + 1e-9 {
            bands.push((f_start, f_stop));
        }
    }
    Some(bands)
}

fn scan_max_sigma(model: &RationalModel, freqs_hz: &[f64], extra_freqs: &[f64]) -> f64 {
    let n = model.num_ports;
    let mut max_sig = 0.0_f64;
    let f_max = freqs_hz.last().copied().unwrap_or(1e9).max(1.0);

    let mut check_freqs = Vec::with_capacity(freqs_hz.len() + extra_freqs.len() + 16);
    check_freqs.push(0.0);
    let step = (freqs_hz.len() / 80).max(1);
    for (i, &f) in freqs_hz.iter().enumerate() {
        if i % step == 0 || i + 1 == freqs_hz.len() {
            check_freqs.push(f);
        }
    }
    for &mult in &[1.2, 1.5, 2.0, 5.0, 20.0, 100.0] {
        check_freqs.push(f_max * mult);
    }
    for &f in extra_freqs {
        if f.is_finite() && f >= 0.0 {
            check_freqs.push(f);
        }
    }

    if crate::par_enabled() && check_freqs.len() >= 16 && n >= 4 {
        let par_max = check_freqs
            .par_iter()
            .map(|&f| {
                let s = model.eval_at(Complex64::new(0.0, 2.0 * PI * f));
                max_singular_value(n, &s)
            })
            .reduce(|| 0.0_f64, f64::max);
        max_sig = max_sig.max(par_max);
    } else {
        for f in check_freqs {
            let s = model.eval_at(Complex64::new(0.0, 2.0 * PI * f));
            max_sig = max_sig.max(max_singular_value(n, &s));
        }
    }
    let d_c: Vec<Complex64> = model.d.iter().map(|&v| Complex64::new(v, 0.0)).collect();
    max_sig = max_sig.max(max_singular_value(n, &d_c));
    max_sig
}

/// Perform one DC-preserving singular-value residue perturbation step (Dhaene/Deschrijver)
/// for small-port (`num_ports <= 6`) models. Returns `true` if residues were updated.
fn perturb_residues_once(
    model: &mut RationalModel,
    eval_freqs_hz: &[f64],
    delta: f64,
    preserve_dc: bool,
) -> bool {
    let n_ports = model.num_ports;
    let n_f = eval_freqs_hz.len();
    let m_dim = total_state_dim(&model.poles);
    if n_ports == 0 || n_ports > 6 || m_dim == 0 || n_f < m_dim + 2 {
        return false;
    }

    let eval_viol = |(fi, &f_hz): (usize, &f64)| -> (bool, Vec<Complex64>) {
        if preserve_dc && fi == 0 && f_hz == 0.0 {
            return (false, vec![Complex64::ZERO; n_ports * n_ports]);
        }
        let s_mat = model.eval_at(Complex64::new(0.0, 2.0 * PI * f_hz));
        if let Some(sv) = singular_value_excess(n_ports, &s_mat, delta) {
            (true, sv)
        } else {
            (false, vec![Complex64::ZERO; n_ports * n_ports])
        }
    };
    let viol_results: Vec<(bool, Vec<Complex64>)> =
        if crate::par_enabled() && n_ports >= 3 && n_f >= 8 {
            eval_freqs_hz
                .par_iter()
                .enumerate()
                .map(eval_viol)
                .collect()
        } else {
            eval_freqs_hz.iter().enumerate().map(eval_viol).collect()
        };
    let any_viol = viol_results.iter().any(|(v, _)| *v);
    if !any_viol {
        return false;
    }
    let viol_mats: Vec<Vec<Complex64>> = viol_results.into_iter().map(|(_, m)| m).collect();

    let w_scale = (2.0 * PI * eval_freqs_hz.last().copied().unwrap_or(1.0)).max(1.0);
    let scaled_poles: Vec<Pole> = model
        .poles
        .iter()
        .map(|&p| match p {
            Pole::Real(re) => Pole::Real(re / w_scale),
            Pole::ConjPair { re, im } => Pole::ConjPair {
                re: re / w_scale,
                im: im / w_scale,
            },
        })
        .collect();

    // Fit violation residues with Tikhonov ridge regularization (minimum-norm smooth perturbation,
    // keeping D untouched, cf. scikit-rf passivity_enforce)
    let start_fi = if preserve_dc && eval_freqs_hz[0] == 0.0 {
        1
    } else {
        0
    };
    let n_rows = 2 * (n_f - start_fi);
    let total_rows = n_rows + m_dim;
    let mut a_mat = vec![0.0_f64; total_rows * m_dim];
    let mut basis_row = vec![Complex64::ZERO; m_dim];
    for (fi, &f_hz) in eval_freqs_hz.iter().enumerate().take(n_f).skip(start_fi) {
        let w = 2.0 * PI * f_hz / w_scale;
        eval_basis_at(&scaled_poles, w, &mut basis_row);
        let r_re = 2 * (fi - start_fi);
        let r_im = r_re + 1;
        for c in 0..m_dim {
            a_mat[r_re * m_dim + c] = basis_row[c].re;
            a_mat[r_im * m_dim + c] = basis_row[c].im;
        }
    }
    let reg_weight = 1e-2;
    for c in 0..m_dim {
        a_mat[(n_rows + c) * m_dim + c] = reg_weight;
    }
    let Ok(qr) = HouseholderQr::factor(total_rows, m_dim, &a_mat) else {
        return false;
    };

    let n_entries = n_ports * n_ports;
    let solve_perturb = |entry: usize| -> Option<Vec<f64>> {
        let mut rhs = vec![0.0_f64; total_rows];
        for (fi, vmat) in viol_mats.iter().enumerate().take(n_f).skip(start_fi) {
            let r_re = 2 * (fi - start_fi);
            rhs[r_re] = vmat[entry].re;
            rhs[r_re + 1] = vmat[entry].im;
        }
        qr.solve_lstsq(&rhs, 1e-8).ok()
    };
    let coeffs: Vec<Option<Vec<f64>>> = if crate::par_enabled() && n_entries >= 16 {
        (0..n_entries).into_par_iter().map(solve_perturb).collect()
    } else {
        (0..n_entries).map(solve_perturb).collect()
    };
    for (entry, coeff_opt) in coeffs.into_iter().enumerate() {
        let Some(coeff) = coeff_opt else {
            continue;
        };
        let mut c = 0;
        for (p_idx, &pole) in model.poles.iter().enumerate() {
            match pole {
                Pole::Real(_) => {
                    model.residues[p_idx][entry].re -= coeff[c] * w_scale;
                    c += 1;
                }
                Pole::ConjPair { .. } => {
                    model.residues[p_idx][entry].re -= coeff[c] * w_scale;
                    model.residues[p_idx][entry].im -= coeff[c + 1] * w_scale;
                    c += 2;
                }
            }
        }
    }

    true
}

/// Check passivity (`sigma_max(S(jw)) <= 1`) across the frequency spectrum (combining
/// Gustavsen-Semlyen half-size matrix test when `dim_a <= 80` and dense frequency + asymptotic scans)
/// and enforce strict passivity if requested so transient recursive convolution is guaranteed stable.
pub fn check_and_enforce_passivity(
    model: &mut RationalModel,
    freqs_hz: &[f64],
    enforce: bool,
) -> PassivityReport {
    let initial_bands = passivity_violation_bands(model).unwrap_or_default();
    let band_mids: Vec<f64> = initial_bands
        .iter()
        .map(|&(a, b)| {
            if b.is_finite() {
                0.5 * (a + b)
            } else {
                (a * 1.1).max(1e6)
            }
        })
        .collect();
    let initial = scan_max_sigma(model, freqs_hz, &band_mids);

    if !enforce || (initial <= 1.0 && initial_bands.is_empty()) {
        return PassivityReport {
            initial_max_sigma: initial,
            final_max_sigma: initial,
            enforced: false,
            perturbation_iters: 0,
            scale_applied: 1.0,
            violation_bands: initial_bands,
        };
    }

    // Step 0: Asymptotic passivity clamp on D only (cf. scikit-rf passivity_enforce):
    // Prevents an out-of-band asymptotic overshoot in D (e.g. shunt-C pi-network S11 -> -1)
    // from forcing a global scale reduction across DC and in-band frequencies.
    let d_c: Vec<Complex64> = model.d.iter().map(|&v| Complex64::new(v, 0.0)).collect();
    let sigma_d = max_singular_value(model.num_ports, &d_c);
    if sigma_d > 1.0 {
        let d_scale = 0.999 / sigma_d;
        for d in &mut model.d {
            *d *= d_scale;
        }
    }

    // Step 1: Iterative DC-preserving singular-value residue perturbation (up to 36-port models)
    let mut perturb_iters = 0usize;
    if model.num_ports <= 36 {
        let s0 = model.eval_at(Complex64::ZERO);
        let preserve_dc = max_singular_value(model.num_ports, &s0) <= 1.0;

        let f_data_max = freqs_hz.last().copied().unwrap_or(1e9).max(1.0);
        let f_band_max = initial_bands
            .iter()
            .map(|&(a, b)| if b.is_finite() { b } else { a * 1.5 })
            .fold(0.0_f64, f64::max);
        let f_eval_max = 1.2 * f_data_max.max(f_band_max);
        let n_eval = if model.num_ports > 8 {
            60usize
        } else {
            120usize
        };
        let mut eval_freqs: Vec<f64> = (0..n_eval)
            .map(|i| f_eval_max * (i as f64) / ((n_eval - 1) as f64))
            .collect();
        eval_freqs.extend(&band_mids);
        eval_freqs.sort_by(|a, b| a.total_cmp(b));
        eval_freqs.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * b.abs().max(1.0));

        let mut prev_sig = initial;
        for _ in 0..8 {
            let cur_bands = passivity_violation_bands(model).unwrap_or_default();
            let cur_mids: Vec<f64> = cur_bands
                .iter()
                .map(|&(a, b)| {
                    if b.is_finite() {
                        0.5 * (a + b)
                    } else {
                        (a * 1.1).max(1e6)
                    }
                })
                .collect();
            let cur_sig = scan_max_sigma(model, freqs_hz, &cur_mids);
            if cur_sig <= 1.0 && cur_bands.is_empty() {
                break;
            }
            let saved_residues = model.residues.clone();
            if !perturb_residues_once(model, &eval_freqs, 0.9998, preserve_dc) {
                break;
            }
            let new_bands = passivity_violation_bands(model).unwrap_or_default();
            let new_mids: Vec<f64> = new_bands
                .iter()
                .map(|&(a, b)| {
                    if b.is_finite() {
                        0.5 * (a + b)
                    } else {
                        (a * 1.1).max(1e6)
                    }
                })
                .collect();
            let new_sig = scan_max_sigma(model, freqs_hz, &new_mids);
            if new_sig < prev_sig - 1e-7 {
                prev_sig = new_sig;
                perturb_iters += 1;
            } else {
                model.residues = saved_residues;
                break;
            }
        }
    }

    // Step 2: Final safety check & strict clamp if any violation remains (or for large 22/33-port models)
    let post_bands = passivity_violation_bands(model).unwrap_or_default();
    let post_mids: Vec<f64> = post_bands
        .iter()
        .map(|&(a, b)| {
            if b.is_finite() {
                0.5 * (a + b)
            } else {
                (a * 1.1).max(1e6)
            }
        })
        .collect();
    let mut cur_sig = scan_max_sigma(model, freqs_hz, &post_mids);
    let mut scale_applied = 1.0_f64;

    if cur_sig > 1.0 || !post_bands.is_empty() {
        let scale = 0.9999 / cur_sig.max(1.0001);
        for d in &mut model.d {
            *d *= scale;
        }
        for res_mat in &mut model.residues {
            for r in res_mat {
                *r = r.scale_f64(scale);
            }
        }
        scale_applied = scale;
        cur_sig = scan_max_sigma(model, freqs_hz, &post_mids);
    }

    let final_bands = passivity_violation_bands(model).unwrap_or_default();

    PassivityReport {
        initial_max_sigma: initial,
        final_max_sigma: cur_sig,
        enforced: true,
        perturbation_iters: perturb_iters,
        scale_applied,
        violation_bands: final_bands,
    }
}

#[cfg(test)]
mod tests {
    use sisim_linalg::Scalar;
    use sisim_touchstone::{C64, Network, ParamKind, TouchstoneVersion};

    use crate::{
        FitConfig, check_and_enforce_passivity, fit_network, passivity_violation_bands,
        synthesize_spice_subcircuit,
    };

    fn make_analytic_rlc_network() -> Network {
        let z0 = 50.0;
        let r = 10.0;
        let l = 2e-9;
        let c = 1e-12;
        let n_f = 101;
        let mut freqs = Vec::with_capacity(n_f);
        let mut mats = Vec::with_capacity(n_f);

        for i in 0..n_f {
            let f = (i as f64) * 1e8; // 0 to 10 GHz
            let w = 2.0 * std::f64::consts::PI * f;
            let zs = C64::new(r, w * l);
            let yp = C64::new(0.0, w * c);
            let a = C64::ONE + zs * yp;
            let b = zs;
            let cc = yp;
            let d = C64::ONE;
            let z0c = C64::new(z0, 0.0);
            let denom = a + b / z0c + cc * z0c + d;
            let s11 = (a + b / z0c - cc * z0c - d) / denom;
            let s12 = (C64::new(2.0, 0.0) * (a * d - b * cc)) / denom;
            let s21 = C64::new(2.0, 0.0) / denom;
            let s22 = (C64::ZERO - a + b / z0c - cc * z0c + d) / denom;
            freqs.push(f);
            mats.push(vec![s11, s12, s21, s22]);
        }

        Network {
            version: TouchstoneVersion::V1,
            num_ports: 2,
            kind: ParamKind::S,
            z_ref: vec![z0, z0],
            freqs_hz: freqs,
            matrices: mats,
            mixed_mode_order: Vec::new(),
            noise_data: Vec::new(),
        }
    }

    #[test]
    fn vector_fit_analytic_rc_two_port_and_passivity() {
        let net = make_analytic_rlc_network();
        let model = fit_network(&net, None, &FitConfig::default()).unwrap();
        assert!(
            model.report.rms_error < 1e-3,
            "RMS fit error too large: {}",
            model.report.rms_error
        );
        assert!(
            model.report.passivity.final_max_sigma <= 1.0 + 1e-6,
            "passivity violated: {}",
            model.report.passivity.final_max_sigma
        );
        // Verify DC accuracy on S(0)
        let s_dc = model.eval_dc();
        assert!((s_dc[0] - net.matrices[0][0].re).abs() < 5e-4);
        assert!((s_dc[2] - net.matrices[0][2].re).abs() < 5e-4);

        // Verify half-size passivity test finds zero violation bands
        let bands = passivity_violation_bands(&model).unwrap();
        assert!(
            bands.is_empty(),
            "expected passive model, got bands: {bands:?}"
        );

        // Verify SPICE subcircuit synthesis emits well-formed .SUBCKT / .ENDS with ports and state networks
        let sub = synthesize_spice_subcircuit(&model, "rlc_macro", true);
        assert!(sub.contains(".SUBCKT rlc_macro p1 p1_ref p2 p2_ref"));
        assert!(sub.contains("V_sense_1 p1 s1 0"));
        assert!(sub.contains("R_ref_1 s1 p1_ref"));
        assert!(sub.contains(".ENDS rlc_macro"));
    }

    #[test]
    fn passivity_enforcement_fixes_non_passive_perturbation() {
        let net = make_analytic_rlc_network();
        let mut model = fit_network(&net, None, &FitConfig::default()).unwrap();
        // Deliberately push S slightly above 1.0 (+3%) to trigger passivity violation
        for d in &mut model.d {
            *d *= 1.03;
        }
        for rmat in &mut model.residues {
            for r in rmat {
                *r = r.scale_f64(1.03);
            }
        }
        let rep = check_and_enforce_passivity(&mut model, &net.freqs_hz, true);
        assert!(rep.enforced);
        assert!(rep.initial_max_sigma > 1.01);
        assert!(
            rep.final_max_sigma <= 1.0 + 1e-6,
            "passivity not enforced: {}",
            rep.final_max_sigma
        );
    }
}
