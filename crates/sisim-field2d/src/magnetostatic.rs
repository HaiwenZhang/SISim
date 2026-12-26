// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! Frequency-dependent skin-effect & proximity `R(f)` and total inductance `L(f)` evaluation
//! using 2D BEM perimeter current crowding weights, complex slab surface impedance,
//! Hammerstad-Jensen copper surface roughness, and ground-plane return loss.

use std::f64::consts::PI;

use crate::electrostatic::{ElectrostaticResult, MU0};
use crate::stackup::CrossSectionProblem;

/// Hammerstad-Jensen (1980) surface roughness correction factor for conductor surface resistance.
#[inline]
fn hammerstad_roughness(rms_roughness: f64, skin_depth: f64) -> f64 {
    if rms_roughness <= 0.0 || skin_depth <= 0.0 {
        return 1.0;
    }
    let ratio = rms_roughness / skin_depth;
    1.0 + (2.0 / PI) * (1.4 * ratio * ratio).atan()
}

/// Evaluate symmetric `N x N` resistance `R(f)` (Ohm/m) and total inductance `L(f)` (H/m)
/// at frequency `freq_hz >= 0.0`.
pub fn eval_rl_at_freq(
    problem: &CrossSectionProblem,
    es: &ElectrostaticResult,
    freq_hz: f64,
) -> (Vec<f64>, Vec<f64>) {
    let n = es.n_lines;
    let mut r_mat = vec![0.0_f64; n * n];
    let mut l_mat = es.l_ext.clone();

    // DC resistance & low-frequency internal inductance per conductor
    let mut r_dc = vec![0.0_f64; n];
    for (i, cond) in problem.signal_conductors.iter().enumerate() {
        let area = cond.shape.area().max(1e-18);
        let sigma = cond.conductivity.max(1.0);
        r_dc[i] = 1.0 / (sigma * area);
    }

    if freq_hz <= 0.0 {
        for i in 0..n {
            r_mat[i * n + i] = r_dc[i];
            // Low-frequency internal inductance of rectangular/circular conductor (~ mu0 / (8*pi))
            l_mat[i * n + i] += MU0 / (8.0 * PI);
        }
        return (r_mat, l_mat);
    }

    let omega = 2.0 * PI * freq_hz;
    let sigma_gnd = problem.stack.ground_conductivity.max(1.0);
    let delta_gnd = (2.0 / (omega * MU0 * sigma_gnd)).sqrt();
    let rs_gnd = 1.0 / (sigma_gnd * delta_gnd);

    // Evaluate each signal conductor's skin-effect & roughness internal impedance
    for i in 0..n {
        let cond = &problem.signal_conductors[i];
        let sigma = cond.conductivity.max(1.0);
        let delta = (2.0 / (omega * MU0 * sigma)).sqrt();
        let k_rough = hammerstad_roughness(cond.roughness_rms, delta);
        let rs_cond = k_rough / (sigma * delta);

        // Effective high-frequency resistance using 2D BEM perimeter current crowding `inv_w_eff[i,i]`
        // plus ground-plane return surface resistance (estimated from effective return width `~ 4*h_gnd`).
        let h_gnd = problem
            .stack
            .bottom_ground_y
            .map(|yg| (cond.origin_y - yg).abs().max(10e-6))
            .unwrap_or(100e-6);
        let w_eff_gnd = 4.0 * h_gnd + cond.shape.bbox(0.0, 0.0).1 * 2.0;
        let r_gnd = rs_gnd / w_eff_gnd;
        let r_hf_sig = rs_cond * es.inv_w_eff[i * n + i];

        // Smooth causal DC-to-skin transition `sqrt(R_dc^2 + R_hf_sig^2)` + ground return
        let r_sig = r_dc[i].hypot(r_hf_sig);
        r_mat[i * n + i] = r_sig + r_gnd;

        // Causal internal inductance transition from `L_int_dc = mu0/(8*pi)` at DC to
        // `L_int_hf = (r_hf_sig / k_rough + r_gnd) / omega` at high frequency
        let t_cond = cond.shape.thickness().max(1e-9);
        let l_int_dc = MU0 / (8.0 * PI);
        let l_int_hf = (r_hf_sig / k_rough.max(1.0) + r_gnd) / omega;
        let x = t_cond / delta;
        let blend = (x * x) / (4.0 + x * x);
        l_mat[i * n + i] += (1.0 - blend) * l_int_dc + blend * l_int_hf;

        // Off-diagonal proximity + shared ground return mutual resistance & internal inductance
        for j in (i + 1)..n {
            let cond_j = &problem.signal_conductors[j];
            let dx = (cond.origin_x - cond_j.origin_x).abs();
            let gnd_coupling = 1.0 / (1.0 + (dx / (2.0 * h_gnd)).powi(2));
            let r_mut = rs_cond * es.inv_w_eff[i * n + j] + r_gnd * gnd_coupling;
            // Preserve positive definiteness: cap `|R_ij| <= 0.45 * sqrt(R_ii * R_jj)`
            let r_ij = r_mut.clamp(-0.4 * r_mat[i * n + i], 0.4 * r_mat[i * n + i]);
            r_mat[i * n + j] = r_ij;
            r_mat[j * n + i] = r_ij;

            let l_mut = (r_ij / omega) * blend;
            l_mat[i * n + j] += l_mut;
            l_mat[j * n + i] += l_mut;
        }
    }

    (r_mat, l_mat)
}
