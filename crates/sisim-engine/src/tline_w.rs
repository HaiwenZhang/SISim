// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! Exact frequency-domain multiconductor dispersive `W`-element transmission line engine:
//! - Causal skin effect `R_s * (1 + j*sgn(w)) * sqrt(f)` (Kramers-Kronig internal inductance)
//! - Causal wideband Djordjevic-Sarkar dielectric dispersion from `(C0, G0, Gd, fgd)`
//! - Tabulated frequency-dependent `MODELTYPE=TABLE` / `FieldSolver` RLGC interpolation
//! - Unconditionally passive, singularity-free Redheffer symmetric doubling for exact `2N x 2N` `S_W(jw)`

use std::f64::consts::PI;

use sisim_ir::{RlgcLineDev, RlgcTablePoint};
use sisim_linalg::{Complex64, Scalar};
use sisim_touchstone::{C64, Network, ParamKind, TouchstoneVersion};

/// Returns `true` when a `W`-line requires dispersive/frequency-dependent synthesis
/// (skin effect `Rs`, dielectric loss `Gd`, or tabulated `MODELTYPE=TABLE`/`FieldSolver` RLGC).
pub fn is_dispersive_wline(w: &RlgcLineDev) -> bool {
    if w.table.as_ref().is_some_and(|t| !t.is_empty()) {
        return true;
    }
    if w.rs
        .as_ref()
        .is_some_and(|m| m.iter().any(|&v| v.abs() > 1e-18))
    {
        return true;
    }
    if w.gd
        .as_ref()
        .is_some_and(|m| m.iter().any(|&v| v.abs() > 1e-24))
    {
        return true;
    }
    false
}

/// Evaluate per-unit-length complex symmetric `N x N` impedance `Z(w)` and admittance `Y(w)`
/// at frequency `freq_hz >= 0.0`.
pub fn eval_rlgc_at(w: &RlgcLineDev, freq_hz: f64) -> (Vec<Complex64>, Vec<Complex64>) {
    let n = w.n_lines;
    let nn = n * n;
    let f = freq_hz.max(0.0);
    let omega = 2.0 * PI * f;

    if let Some(ref tbl) = w.table
        && !tbl.is_empty()
    {
        let (r, l, g, c) = interp_rlgc_table(tbl, f);
        let mut z = vec![Complex64::ZERO; nn];
        let mut y = vec![Complex64::ZERO; nn];
        for k in 0..nn {
            z[k] = Complex64::new(r[k], omega * l[k]);
            y[k] = Complex64::new(g[k], omega * c[k]);
        }
        return (z, y);
    }

    let mut z = vec![Complex64::ZERO; nn];
    let mut y = vec![Complex64::ZERO; nn];

    // 1. Causal skin-effect impedance: Z(w) = R0 + j*w*L0 + Rs * (1 + j) * sqrt(f)
    let sqrt_f = f.sqrt();
    for k in 0..nn {
        let mut re = w.r0[k];
        let mut im = omega * w.l0[k];
        if let Some(ref rs) = w.rs {
            let skin = rs[k] * sqrt_f;
            re += skin;
            im += skin;
        }
        z[k] = Complex64::new(re, im);
    }

    // 2. Causal Djordjevic-Sarkar wideband dielectric dispersion for `Gd`:
    //    Y(w) = G0 + j*w*C_inf + j*w*K * ln((w2 + j*w) / (w1 + j*w))
    //    where K = Gd / (pi/2) gives Re{Y(w)} - G0 ~= Gd * f in the flat tan-delta band [f1, f2],
    //    anchored so Im{Y(w_gd)} / w_gd == C0 at f_gd = w.fgd.unwrap_or(1 GHz).
    if let Some(ref gd) = w.gd
        && gd.iter().any(|&v| v.abs() > 1e-24)
    {
        let f1 = 1.0e3_f64;
        let f2 = 1.0e12_f64;
        let f_gd = w.fgd.unwrap_or(1.0e9).clamp(1e5, 1e11);
        let w1 = 2.0 * PI * f1;
        let w2 = 2.0 * PI * f2;
        let w_gd = 2.0 * PI * f_gd;

        // Complex log `ln((w2 + j*w) / (w1 + j*w))`
        let log_ratio = |om: f64| -> Complex64 {
            let num = Complex64::new(w2, om);
            let den = Complex64::new(w1, om);
            let r = num / den;
            Complex64::new(r.abs().ln(), r.im.atan2(r.re))
        };
        let ln_gd_re = log_ratio(w_gd).re;
        let ln_cur = log_ratio(omega);
        let jw = Complex64::new(0.0, omega);
        let inv_half_pi = 2.0 / PI;

        for k in 0..nn {
            let gd_k = gd[k];
            if gd_k.abs() > 1e-24 {
                // K * (pi/2) * (2*pi*f) = Gd * f  =>  K = Gd / (pi^2)
                let k_ds = gd_k / (PI * PI);
                // Verify: Im(ln((w2 + jw)/(w1 + jw))) ~= -pi/2 for w1 << w << w2,
                // so Re(j*w * K * (-j*pi/2)) = +w * K * (pi/2) = (2*pi*f) * (Gd / pi^2) * (pi/2) = Gd * f!
                let c_inf = w.c0[k] - k_ds * ln_gd_re;
                let y_k = Complex64::new(w.g0[k], omega * c_inf) + jw * ln_cur.scale_f64(k_ds);
                // Guard tiny numerical rounding at DC
                let _ = inv_half_pi;
                y[k] = if omega == 0.0 {
                    Complex64::new(w.g0[k], 0.0)
                } else {
                    y_k
                };
            } else {
                y[k] = Complex64::new(w.g0[k], omega * w.c0[k]);
            }
        }
    } else {
        for k in 0..nn {
            y[k] = Complex64::new(w.g0[k], omega * w.c0[k]);
        }
    }

    (z, y)
}

fn interp_rlgc_table(
    tbl: &[RlgcTablePoint],
    freq_hz: f64,
) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    if tbl.len() == 1 || freq_hz <= tbl[0].freq_hz {
        let p = &tbl[0];
        return (p.r.clone(), p.l.clone(), p.g.clone(), p.c.clone());
    }
    let last = tbl.len() - 1;
    if freq_hz >= tbl[last].freq_hz {
        let p = &tbl[last];
        return (p.r.clone(), p.l.clone(), p.g.clone(), p.c.clone());
    }
    let idx = tbl.partition_point(|pt| pt.freq_hz < freq_hz);
    let p0 = &tbl[idx - 1];
    let p1 = &tbl[idx];
    let df = p1.freq_hz - p0.freq_hz;
    let t = if df.abs() > 1e-30 {
        (freq_hz - p0.freq_hz) / df
    } else {
        0.0
    };
    let lerp = |a: &[f64], b: &[f64]| -> Vec<f64> {
        a.iter()
            .zip(b.iter())
            .map(|(&x, &y)| x + t * (y - x))
            .collect()
    };
    (
        lerp(&p0.r, &p1.r),
        lerp(&p0.l, &p1.l),
        lerp(&p0.g, &p1.g),
        lerp(&p0.c, &p1.c),
    )
}

/// Dense `n x n` complex matrix multiply `C = A * B`.
fn cmat_mul(a: &[Complex64], b: &[Complex64], n: usize) -> Vec<Complex64> {
    let mut c = vec![Complex64::ZERO; n * n];
    for i in 0..n {
        for k in 0..n {
            let aik = a[i * n + k];
            if aik.re == 0.0 && aik.im == 0.0 {
                continue;
            }
            for j in 0..n {
                c[i * n + j] += aik * b[k * n + j];
            }
        }
    }
    c
}

/// Solve `A * X = B` for `n x n` complex matrices via Gaussian elimination with partial pivoting.
fn cmat_solve(a: &[Complex64], b: &[Complex64], n: usize) -> Vec<Complex64> {
    let mut m = a.to_vec();
    let mut x = b.to_vec();
    for col in 0..n {
        let mut piv = col;
        let mut max_v = m[col * n + col].abs();
        for row in (col + 1)..n {
            let v = m[row * n + col].abs();
            if v > max_v {
                max_v = v;
                piv = row;
            }
        }
        if piv != col {
            for j in 0..n {
                m.swap(col * n + j, piv * n + j);
                x.swap(col * n + j, piv * n + j);
            }
        }
        let diag = m[col * n + col];
        let inv_diag = if diag.abs() > 1e-30 {
            Complex64::ONE / diag
        } else {
            Complex64::ZERO
        };
        for j in 0..n {
            m[col * n + j] = m[col * n + j] * inv_diag;
            x[col * n + j] = x[col * n + j] * inv_diag;
        }
        for row in 0..n {
            if row == col {
                continue;
            }
            let f = m[row * n + col];
            if f.re == 0.0 && f.im == 0.0 {
                continue;
            }
            for j in 0..n {
                let mc = m[col * n + j];
                let xc = x[col * n + j];
                m[row * n + j] -= f * mc;
                x[row * n + j] -= f * xc;
            }
        }
    }
    x
}

/// Exact `2N x 2N` scattering matrix `S_W(jw)` (left ports `0..N`, right ports `N..2N`, ref `z0`)
/// computed via unconditionally passive, singularity-free Redheffer symmetric doubling.
pub fn eval_wline_sparam(w: &RlgcLineDev, freq_hz: f64, z0: f64) -> Vec<Complex64> {
    let n = w.n_lines;
    let p = 2 * n;
    let (z_pul, y_pul) = eval_rlgc_at(w, freq_hz);

    // Choose subdivision exponent K in [8, 16] so base segment `dx = length / 2^K` is electrically tiny
    let z_norm = z_pul.iter().map(|c| c.abs()).sum::<f64>() / z0.max(1e-6);
    let y_norm = y_pul.iter().map(|c| c.abs()).sum::<f64>() * z0.max(1e-6);
    let elec_len = (z_norm + y_norm) * w.length.abs();
    let mut k_exp = 8u32;
    while k_exp < 16 && elec_len / ((1u64 << k_exp) as f64) > 2e-3 {
        k_exp += 1;
    }
    let dx = w.length / ((1u64 << k_exp) as f64);

    let inv_z0 = 1.0 / z0;
    let zt: Vec<Complex64> = z_pul.iter().map(|c| c.scale_f64(dx * inv_z0)).collect();
    let yt: Vec<Complex64> = y_pul.iter().map(|c| c.scale_f64(dx * z0)).collect();
    let yz = cmat_mul(&yt, &zt, n);

    // Symmetric T-section base reflection/transmission blocks:
    //   Gamma_e = (2I + Yt + 0.5*Yt*Zt)^-1 * (2I - Yt + 0.5*Yt*Zt)
    //   Gamma_o = -(I + 0.5*Zt)^-1 * (I - 0.5*Zt)
    let mut ae = vec![Complex64::ZERO; n * n];
    let mut be = vec![Complex64::ZERO; n * n];
    let mut ao = vec![Complex64::ZERO; n * n];
    let mut bo = vec![Complex64::ZERO; n * n];
    for i in 0..n {
        for j in 0..n {
            let idx = i * n + j;
            let eye = if i == j {
                Complex64::ONE
            } else {
                Complex64::ZERO
            };
            let half_yz = yz[idx].scale_f64(0.5);
            let half_z = zt[idx].scale_f64(0.5);
            ae[idx] = eye.scale_f64(2.0) + yt[idx] + half_yz;
            be[idx] = eye.scale_f64(2.0) - yt[idx] + half_yz;
            ao[idx] = eye + half_z;
            bo[idx] = -(eye - half_z);
        }
    }
    let gamma_e = cmat_solve(&ae, &be, n);
    let gamma_o = cmat_solve(&ao, &bo, n);

    let mut r_blk = vec![Complex64::ZERO; n * n];
    let mut t_blk = vec![Complex64::ZERO; n * n];
    for k in 0..(n * n) {
        r_blk[k] = (gamma_e[k] + gamma_o[k]).scale_f64(0.5);
        t_blk[k] = (gamma_e[k] - gamma_o[k]).scale_f64(0.5);
    }

    // Redheffer symmetric doubling K times:
    //   D = (I - R^2)^-1 * T;  R_new = R + T * R * D;  T_new = T * D
    for _ in 0..k_exp {
        let r2 = cmat_mul(&r_blk, &r_blk, n);
        let mut eye_m_r2 = vec![Complex64::ZERO; n * n];
        for i in 0..n {
            for j in 0..n {
                let idx = i * n + j;
                eye_m_r2[idx] = if i == j {
                    Complex64::ONE - r2[idx]
                } else {
                    -r2[idx]
                };
            }
        }
        let d = cmat_solve(&eye_m_r2, &t_blk, n);
        let tr = cmat_mul(&t_blk, &r_blk, n);
        let trd = cmat_mul(&tr, &d, n);
        let td = cmat_mul(&t_blk, &d, n);
        for k in 0..(n * n) {
            r_blk[k] += trd[k];
        }
        t_blk = td;
    }

    // Assemble full 2N x 2N scattering matrix [[R, T], [T, R]]
    let mut s = vec![Complex64::ZERO; p * p];
    for i in 0..n {
        for j in 0..n {
            let rv = r_blk[i * n + j];
            let tv = t_blk[i * n + j];
            s[i * p + j] = rv;
            s[i * p + (n + j)] = tv;
            s[(n + i) * p + j] = tv;
            s[(n + i) * p + (n + j)] = rv;
        }
    }
    s
}

/// Sample `eval_wline_sparam` over an adaptive wideband grid into a Touchstone `Network`
/// ready for Delayed Vector Fitting (`SParamRuntime::build_from_network`).
pub fn synthesize_wline_network(w: &RlgcLineDev, z0: f64, tstep_hint: Option<f64>) -> Network {
    let n = w.n_lines;
    let p = 2 * n;

    // Determine upper frequency from `table`, `tstep_hint`, or line delay (typically 25–50 GHz)
    let mut f_max = tstep_hint
        .map(|dt| (0.5 / dt.max(1e-13)).clamp(10e9, 50e9))
        .unwrap_or(25e9);
    if let Some(ref tbl) = w.table
        && let Some(last) = tbl.last()
        && last.freq_hz > 1e6
    {
        f_max = f_max.max(last.freq_hz).min(100e9);
    }

    // Combine DC + log-spaced low-frequency skin-effect knee + linear high-frequency grid
    // (uniform linear spacing in high band guarantees clean unwrapped phase for DVF delay extraction)
    let mut freqs = Vec::with_capacity(200);
    freqs.push(0.0);
    let f_log_start = 1.0e5_f64;
    let f_log_end = (0.02 * f_max).max(1.0e8);
    let n_log = 32usize;
    for k in 0..n_log {
        let frac = (k as f64) / ((n_log - 1) as f64);
        freqs.push(f_log_start * (f_log_end / f_log_start).powf(frac));
    }
    let n_lin = 160usize;
    for k in 1..=n_lin {
        let frac = (k as f64) / (n_lin as f64);
        freqs.push(f_log_end + frac * (f_max - f_log_end));
    }

    let matrices: Vec<Vec<C64>> = freqs
        .iter()
        .map(|&f| {
            eval_wline_sparam(w, f, z0)
                .into_iter()
                .map(|c| C64::new(c.re, c.im))
                .collect()
        })
        .collect();

    Network {
        version: TouchstoneVersion::V1,
        num_ports: p,
        kind: ParamKind::S,
        z_ref: vec![z0; p],
        freqs_hz: freqs,
        matrices,
        mixed_mode_order: Vec::new(),
        noise_data: Vec::new(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use sisim_ir::NodeId;

    #[test]
    fn redheffer_wline_matches_analytic_lossy_and_skin_effect_propagation() {
        // 1-conductor 50-Ohm line: L0 = 250 nH/m, C0 = 100 pF/m => Z0 = 50 Ohm, Td = 5 ns/m
        let len = 0.2; // 1.0 ns delay
        let w = RlgcLineDev {
            n_lines: 1,
            left_nodes: vec![NodeId(1)],
            left_ref: NodeId::GROUND,
            right_nodes: vec![NodeId(2)],
            right_ref: NodeId::GROUND,
            length: len,
            r0: vec![2.0],
            l0: vec![250e-9],
            g0: vec![0.0],
            c0: vec![100e-12],
            rs: Some(vec![1.5e-3]), // skin effect Ohm/(m*sqrt(Hz))
            gd: Some(vec![5e-12]),  // dielectric loss S/(m*Hz)
            table: None,
            fgd: Some(1e9),
        };

        // Check DC: S11 = R*len / (R*len + 2*Z0), S21 = 2*Z0 / (R*len + 2*Z0)
        let s_dc = eval_wline_sparam(&w, 0.0, 50.0);
        let r_tot = 2.0 * len;
        let expected_s21_dc = 100.0 / (100.0 + r_tot);
        assert!((s_dc[2].re - expected_s21_dc).abs() < 1e-10 && s_dc[2].im.abs() < 1e-12);

        // Check at 5 GHz against exact scalar closed-form propagation constant gamma = sqrt(Z*Y)
        let f = 5.0e9;
        let (z_v, y_v) = eval_rlgc_at(&w, f);
        let z = z_v[0];
        let y = y_v[0];
        let zy = z * y;
        let mag = zy.abs().sqrt();
        let ang = 0.5 * zy.im.atan2(zy.re);
        let gamma = Complex64::new(mag * ang.cos(), mag * ang.sin());
        let zc = z / y;
        let zc_mag = zc.abs().sqrt();
        let zc_ang = 0.5 * zc.im.atan2(zc.re);
        let zc_sqrt = Complex64::new(zc_mag * zc_ang.cos(), zc_mag * zc_ang.sin());
        let gl = gamma.scale_f64(len);
        // sinh(gl) = (e^gl - e^-gl)/2, cosh(gl) = (e^gl + e^-gl)/2
        let e_pos = Complex64::new(gl.re.exp() * gl.im.cos(), gl.re.exp() * gl.im.sin());
        let e_neg = Complex64::ONE / e_pos;
        let cosh_gl = (e_pos + e_neg).scale_f64(0.5);
        let sinh_gl = (e_pos - e_neg).scale_f64(0.5);
        let z0 = Complex64::from_f64(50.0);
        let denom = cosh_gl.scale_f64(2.0) + (zc_sqrt / z0 + z0 / zc_sqrt) * sinh_gl;
        let s21_exact = Complex64::from_f64(2.0) / denom;
        let s11_exact = ((zc_sqrt / z0 - z0 / zc_sqrt) * sinh_gl) / denom;

        let s_5g = eval_wline_sparam(&w, f, 50.0);
        assert!(
            (s_5g[2] - s21_exact).abs() < 1e-6,
            "S21 mismatch: got {:?}, exact {:?}",
            s_5g[2],
            s21_exact
        );
        assert!(
            (s_5g[0] - s11_exact).abs() < 1e-6,
            "S11 mismatch: got {:?}, exact {:?}",
            s_5g[0],
            s11_exact
        );
    }
}
