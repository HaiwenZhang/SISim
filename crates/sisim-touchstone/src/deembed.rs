// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! 2-port and `2N`-port wave-cascade / T-matrix fixture de-embedding (`STAMP=DEEMBED`).

use crate::network::{C64, Network};

/// Dense `n x n` complex matrix multiply `C = A * B` (row-major).
fn mat_mul(a: &[C64], b: &[C64], n: usize) -> Vec<C64> {
    let mut c = vec![C64::ZERO; n * n];
    for i in 0..n {
        for k in 0..n {
            let aik = a[i * n + k];
            if aik.re == 0.0 && aik.im == 0.0 {
                continue;
            }
            for j in 0..n {
                c[i * n + j] = c[i * n + j] + aik * b[k * n + j];
            }
        }
    }
    c
}

/// Invert a dense `n x n` complex matrix via Gaussian elimination with partial pivoting.
fn mat_inv(a: &[C64], n: usize) -> Result<Vec<C64>, String> {
    let mut m = a.to_vec();
    let mut inv = vec![C64::ZERO; n * n];
    for i in 0..n {
        inv[i * n + i] = C64::ONE;
    }

    for col in 0..n {
        let mut piv = col;
        let mut max_v = m[col * n + col].norm();
        for row in (col + 1)..n {
            let v = m[row * n + col].norm();
            if v > max_v {
                max_v = v;
                piv = row;
            }
        }
        if max_v < 1e-18 {
            return Err(format!("singular matrix during de-embedding (pivot {col})"));
        }
        if piv != col {
            for j in 0..n {
                m.swap(col * n + j, piv * n + j);
                inv.swap(col * n + j, piv * n + j);
            }
        }
        let diag = m[col * n + col];
        let inv_diag = C64::ONE / diag;
        for j in 0..n {
            m[col * n + j] = m[col * n + j] * inv_diag;
            inv[col * n + j] = inv[col * n + j] * inv_diag;
        }
        for row in 0..n {
            if row == col {
                continue;
            }
            let factor = m[row * n + col];
            if factor.re == 0.0 && factor.im == 0.0 {
                continue;
            }
            for j in 0..n {
                m[row * n + j] = m[row * n + j] - factor * m[col * n + j];
                inv[row * n + j] = inv[row * n + j] - factor * inv[col * n + j];
            }
        }
    }
    Ok(inv)
}

/// Convert a `2N x 2N` scattering matrix `S` (left ports `0..N`, right ports `N..2N`)
/// into its wave-cascade transfer matrix `T`:
/// `[b_L; a_L] = T * [a_R; b_R]`.
pub fn sparam_to_tmatrix(s: &[C64], n_half: usize) -> Result<Vec<C64>, String> {
    let p = 2 * n_half;
    let mut s11 = vec![C64::ZERO; n_half * n_half];
    let mut s12 = vec![C64::ZERO; n_half * n_half];
    let mut s21 = vec![C64::ZERO; n_half * n_half];
    let mut s22 = vec![C64::ZERO; n_half * n_half];

    for i in 0..n_half {
        for j in 0..n_half {
            s11[i * n_half + j] = s[i * p + j];
            s12[i * n_half + j] = s[i * p + (n_half + j)];
            s21[i * n_half + j] = s[(n_half + i) * p + j];
            s22[i * n_half + j] = s[(n_half + i) * p + (n_half + j)];
        }
    }

    let t22 = mat_inv(&s21, n_half)?; // S21^-1
    let t12 = mat_mul(&s11, &t22, n_half); // S11 * S21^-1
    let s21_inv_s22 = mat_mul(&t22, &s22, n_half);
    let t21: Vec<C64> = s21_inv_s22.iter().map(|&x| -x).collect(); // -S21^-1 * S22
    let t12_s22 = mat_mul(&t12, &s22, n_half);
    let t11: Vec<C64> = s12
        .iter()
        .zip(t12_s22.iter())
        .map(|(&a, &b)| a - b)
        .collect(); // S12 - S11 * S21^-1 * S22

    let mut t = vec![C64::ZERO; p * p];
    for i in 0..n_half {
        for j in 0..n_half {
            t[i * p + j] = t11[i * n_half + j];
            t[i * p + (n_half + j)] = t12[i * n_half + j];
            t[(n_half + i) * p + j] = t21[i * n_half + j];
            t[(n_half + i) * p + (n_half + j)] = t22[i * n_half + j];
        }
    }
    Ok(t)
}

/// Convert a `2N x 2N` wave-cascade transfer matrix `T` back to scattering matrix `S`.
pub fn tmatrix_to_sparam(t: &[C64], n_half: usize) -> Result<Vec<C64>, String> {
    let p = 2 * n_half;
    let mut t11 = vec![C64::ZERO; n_half * n_half];
    let mut t12 = vec![C64::ZERO; n_half * n_half];
    let mut t21 = vec![C64::ZERO; n_half * n_half];
    let mut t22 = vec![C64::ZERO; n_half * n_half];

    for i in 0..n_half {
        for j in 0..n_half {
            t11[i * n_half + j] = t[i * p + j];
            t12[i * n_half + j] = t[i * p + (n_half + j)];
            t21[i * n_half + j] = t[(n_half + i) * p + j];
            t22[i * n_half + j] = t[(n_half + i) * p + (n_half + j)];
        }
    }

    let s21 = mat_inv(&t22, n_half)?; // T22^-1
    let s11 = mat_mul(&t12, &s21, n_half); // T12 * T22^-1
    let t22_inv_t21 = mat_mul(&s21, &t21, n_half);
    let s22: Vec<C64> = t22_inv_t21.iter().map(|&x| -x).collect(); // -T22^-1 * T21
    let s11_t21 = mat_mul(&s11, &t21, n_half);
    let s12: Vec<C64> = t11
        .iter()
        .zip(s11_t21.iter())
        .map(|(&a, &b)| a - b)
        .collect(); // T11 - T12 * T22^-1 * T21

    let mut s = vec![C64::ZERO; p * p];
    for i in 0..n_half {
        for j in 0..n_half {
            s[i * p + j] = s11[i * n_half + j];
            s[i * p + (n_half + j)] = s12[i * n_half + j];
            s[(n_half + i) * p + j] = s21[i * n_half + j];
            s[(n_half + i) * p + (n_half + j)] = s22[i * n_half + j];
        }
    }
    Ok(s)
}

/// Sample a network's S-matrix at arbitrary frequency `f` via linear interpolation (clamped at ends).
fn sample_s_matrix(net: &Network, freq_hz: f64) -> Vec<C64> {
    let nf = net.freqs_hz.len();
    let p = net.num_ports;
    if nf == 0 {
        return vec![C64::ZERO; p * p];
    }
    if freq_hz <= net.freqs_hz[0] || nf == 1 {
        return net.matrices[0].clone();
    }
    if freq_hz >= net.freqs_hz[nf - 1] {
        return net.matrices[nf - 1].clone();
    }
    let idx = net.freqs_hz.partition_point(|&f| f < freq_hz);
    let f0 = net.freqs_hz[idx - 1];
    let f1 = net.freqs_hz[idx];
    let t = if (f1 - f0).abs() > 1e-30 {
        (freq_hz - f0) / (f1 - f0)
    } else {
        0.0
    };
    let m0 = &net.matrices[idx - 1];
    let m1 = &net.matrices[idx];
    m0.iter()
        .zip(m1.iter())
        .map(|(&a, &b)| a.scale(1.0 - t) + b.scale(t))
        .collect()
}

/// Cascade two `2N`-port networks (`left` followed by `right`) in wave-transfer space (`T = T_L * T_R`).
pub fn cascade_2n(left: &Network, right: &Network) -> Result<Network, String> {
    if left.num_ports != right.num_ports || !left.num_ports.is_multiple_of(2) || left.num_ports == 0
    {
        return Err(format!(
            "cascade requires matching even port counts (got {} and {})",
            left.num_ports, right.num_ports
        ));
    }
    let sl = left.to_sparam(None).map_err(|e| e.to_string())?;
    let sr = right
        .to_sparam(Some(sl.z_ref[0]))
        .map_err(|e| e.to_string())?;
    let p = sl.num_ports;
    let n_half = p / 2;

    let mut out_mats = Vec::with_capacity(sl.freqs_hz.len());
    for (fi, &f) in sl.freqs_hz.iter().enumerate() {
        let tl = sparam_to_tmatrix(&sl.matrices[fi], n_half)?;
        let sr_f = sample_s_matrix(&sr, f);
        let tr = sparam_to_tmatrix(&sr_f, n_half)?;
        let t_tot = mat_mul(&tl, &tr, p);
        out_mats.push(tmatrix_to_sparam(&t_tot, n_half)?);
    }

    Ok(Network {
        matrices: out_mats,
        ..sl
    })
}

/// De-embed optional left fixture `fix_left` and/or right fixture `fix_right` from a `2N`-port
/// measured network (`T_dut = T_L^-1 * T_meas * T_R^-1`).
pub fn deembed_2n(
    measured: &Network,
    fix_left: Option<&Network>,
    fix_right: Option<&Network>,
) -> Result<Network, String> {
    let p = measured.num_ports;
    if p == 0 || !p.is_multiple_of(2) {
        return Err(format!(
            "de-embedding requires an even port count (got {p})"
        ));
    }
    let sm = measured.to_sparam(None).map_err(|e| e.to_string())?;
    let z0 = sm.z_ref[0];
    let sl = match fix_left {
        Some(f) => {
            if f.num_ports != p {
                return Err(format!(
                    "left fixture port count ({}) != measured ({p})",
                    f.num_ports
                ));
            }
            Some(f.to_sparam(Some(z0)).map_err(|e| e.to_string())?)
        }
        None => None,
    };
    let sr = match fix_right {
        Some(f) => {
            if f.num_ports != p {
                return Err(format!(
                    "right fixture port count ({}) != measured ({p})",
                    f.num_ports
                ));
            }
            Some(f.to_sparam(Some(z0)).map_err(|e| e.to_string())?)
        }
        None => None,
    };

    let n_half = p / 2;
    let mut out_mats = Vec::with_capacity(sm.freqs_hz.len());
    for (fi, &f) in sm.freqs_hz.iter().enumerate() {
        let mut t = sparam_to_tmatrix(&sm.matrices[fi], n_half)?;
        if let Some(ref left_net) = sl {
            let s_l = sample_s_matrix(left_net, f);
            let t_l = sparam_to_tmatrix(&s_l, n_half)?;
            let t_l_inv = mat_inv(&t_l, p)?;
            t = mat_mul(&t_l_inv, &t, p);
        }
        if let Some(ref right_net) = sr {
            let s_r = sample_s_matrix(right_net, f);
            let t_r = sparam_to_tmatrix(&s_r, n_half)?;
            let t_r_inv = mat_inv(&t_r, p)?;
            t = mat_mul(&t, &t_r_inv, p);
        }
        out_mats.push(tmatrix_to_sparam(&t, n_half)?);
    }

    Ok(Network {
        matrices: out_mats,
        ..sm
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::network::{ParamKind, TouchstoneVersion};
    use std::f64::consts::PI;

    fn make_series_r_2port(r: f64, freqs: &[f64]) -> Network {
        let z0 = 50.0;
        let s11 = C64::new(r / (r + 2.0 * z0), 0.0);
        let s21 = C64::new(2.0 * z0 / (r + 2.0 * z0), 0.0);
        Network {
            version: TouchstoneVersion::V1,
            num_ports: 2,
            kind: ParamKind::S,
            z_ref: vec![z0, z0],
            freqs_hz: freqs.to_vec(),
            matrices: vec![vec![s11, s21, s21, s11]; freqs.len()],
            mixed_mode_order: Vec::new(),
            noise_data: Vec::new(),
        }
    }

    fn make_delay_2port(td: f64, freqs: &[f64]) -> Network {
        let z0 = 50.0;
        let mats = freqs
            .iter()
            .map(|&f| {
                let ph = -2.0 * PI * f * td;
                let e = C64::new(ph.cos(), ph.sin());
                vec![C64::ZERO, e, e, C64::ZERO]
            })
            .collect();
        Network {
            version: TouchstoneVersion::V1,
            num_ports: 2,
            kind: ParamKind::S,
            z_ref: vec![z0, z0],
            freqs_hz: freqs.to_vec(),
            matrices: mats,
            mixed_mode_order: Vec::new(),
            noise_data: Vec::new(),
        }
    }

    #[test]
    fn cascade_and_deembed_round_trip_recovers_dut_to_machine_precision() {
        let freqs: Vec<f64> = (1..=20).map(|k| (k as f64) * 500e6).collect();
        let fix_l = make_delay_2port(120e-12, &freqs);
        let dut = make_series_r_2port(35.0, &freqs);
        let fix_r = make_delay_2port(85e-12, &freqs);

        let left_dut = cascade_2n(&fix_l, &dut).expect("cascade L*DUT");
        let full = cascade_2n(&left_dut, &fix_r).expect("cascade (L*DUT)*R");
        let recovered =
            deembed_2n(&full, Some(&fix_l), Some(&fix_r)).expect("deembed L and R fixtures");

        for fi in 0..freqs.len() {
            for k in 0..4 {
                let err = (recovered.matrices[fi][k] - dut.matrices[fi][k]).norm();
                assert!(err < 1e-12, "freq idx {fi} entry {k} err={err}");
            }
        }
    }
}
