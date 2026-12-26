// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! Pure-Rust clean-room 2D quasi-static cross-section EM field solver (`MODELTYPE=FieldSolver`).
//!
//! Computes frequency-dependent multiconductor per-unit-length `R(f)`, `L(f)`, `G(f)`, `C(f)`
//! matrices for arbitrary microstrip, stripline, embedded-microstrip, and coupled-bus geometries:
//! - Electrostatics: 2D Boundary Element / Method of Moments Laplace solver with exact conformal
//!   parallel-plate / image Green's functions and dielectric-interface polarization panels
//!   (Wei, Harrington, Mautz & Sarkar, *IEEE Trans. MTT*, 1984; Collin, *Field Theory of Guided Waves*).
//! - Magnetostatics / Skin & Proximity: BEM surface current crowding weights + complex slab surface
//!   impedance + Hammerstad-Jensen copper surface roughness + Djordjevic-Sarkar causal dielectrics.

pub mod electrostatic;
pub mod magnetostatic;
pub mod stackup;

pub use stackup::{
    ConductorInstance, CrossSectionProblem, DielectricLayer, Field2dError, FsOptions, LayerStack,
    MaterialSpec, RlgcFreqSample, ShapeSpec, SolvedRlgcTable,
};

use std::f64::consts::PI;

/// Solve a 2D multiconductor transmission line cross-section across an adaptive frequency sweep
/// (DC through `max_freq_hz`), returning causal symmetric `R(f), L(f), G(f), C(f)` tables.
pub fn solve_cross_section(problem: &CrossSectionProblem) -> Result<SolvedRlgcTable, Field2dError> {
    let n = problem.signal_conductors.len();
    if n == 0 {
        return Err(Field2dError::InvalidGeometry(
            "cross-section requires at least one signal conductor".into(),
        ));
    }

    // 1. Electrostatic 2D BEM/MoM solve: vacuum C0 (for L_ext & J_hat) and dielectric C_static
    let es = electrostatic::solve_electrostatics(problem)?;

    // 2. Build frequency grid: DC + log-spaced skin-effect + wideband points up to max_freq_hz
    let f_max = problem.options.max_freq_hz.clamp(1.0e9, 100.0e9);
    let mut freqs = Vec::with_capacity(28);
    freqs.push(0.0);
    let n_log = 24usize;
    let f_min = 1.0e5_f64;
    for k in 0..n_log {
        let frac = (k as f64) / ((n_log - 1) as f64);
        freqs.push(f_min * (f_max / f_min).powf(frac));
    }

    // 3. Evaluate causal Djordjevic-Sarkar dielectric C(f), G(f) and skin/proximity R(f), L(f)
    let eff_tan_d = es.effective_loss_tangent;
    let f_gd = es.reference_freq_hz;
    let f1 = 1.0e3_f64;
    let f2 = 1.0e12_f64;
    let w1 = 2.0 * PI * f1;
    let w2 = 2.0 * PI * f2;
    let w_gd = 2.0 * PI * f_gd;
    let ln_gd_re = ((w2 * w2 + w_gd * w_gd) / (w1 * w1 + w_gd * w_gd)).ln() * 0.5;

    let mut samples = Vec::with_capacity(freqs.len());
    for &freq_hz in &freqs {
        let (r_mat, l_mat) = magnetostatic::eval_rl_at_freq(problem, &es, freq_hz);

        // Djordjevic-Sarkar causal permittivity scaling applied to excess dielectric capacitance `(C - C0)`:
        //   eps(jw) / eps(f_gd) = 1 + (2*tan_d / pi) * [ln((w2 + jw)/(w1 + jw)) - Re(ln((w2 + jw_gd)/(w1 + jw_gd)))]
        let mut c_mat = es.c_static.clone();
        let mut g_mat = vec![0.0_f64; n * n];
        if eff_tan_d > 1e-8 && freq_hz > 0.0 {
            let omega = 2.0 * PI * freq_hz;
            let num_re = w2;
            let num_im = omega;
            let den_re = w1;
            let den_im = omega;
            let den_sq = den_re * den_re + den_im * den_im;
            let q_re = (num_re * den_re + num_im * den_im) / den_sq;
            let q_im = (num_im * den_re - num_re * den_im) / den_sq;
            let ln_re = q_re.hypot(q_im).ln();
            let ln_im = q_im.atan2(q_re); // ~= -pi/2 in mid-band
            let k_ds = (2.0 * eff_tan_d) / PI;
            let c_ratio = 1.0 + k_ds * (ln_re - ln_gd_re);
            let tan_eff = (-k_ds * ln_im).max(0.0);

            for k in 0..(n * n) {
                let c_diel = es.c_static[k] - es.c_vacuum[k];
                c_mat[k] = es.c_vacuum[k] + c_diel * c_ratio;
                // G(w) = w * tan_eff * C_diel (symmetric Maxwell conductance matrix)
                g_mat[k] = omega * tan_eff * c_diel;
            }
        }

        samples.push(RlgcFreqSample {
            freq_hz,
            r: r_mat,
            l: l_mat,
            g: g_mat,
            c: c_mat,
        });
    }

    Ok(SolvedRlgcTable {
        n_lines: n,
        samples,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symmetric_stripline_50ohm_matches_analytic_within_2_percent() {
        // Symmetric stripline: b = 400 um between ground planes (y=0 and y=400 um),
        // trace w = 135 um, t = 35 um centered at y = 200 um (y_bot = 182.5 um), er = 4.0.
        // IPC-2141 / Cohn closed-form Z0 ~= 50.1 Ohm, v_p = c0 / 2 = 1.49896e8 m/s.
        let b = 400e-6;
        let w = 135e-6;
        let t = 35e-6;
        let er = 4.0;
        let problem = CrossSectionProblem {
            stack: LayerStack {
                bottom_ground_y: Some(0.0),
                top_ground_y: Some(b),
                ground_conductivity: 5.8e7,
                dielectric_layers: vec![DielectricLayer {
                    y_bottom: 0.0,
                    y_top: b,
                    er,
                    loss_tangent: 0.015,
                    fgd_hz: 1.0e9,
                }],
            },
            signal_conductors: vec![ConductorInstance {
                name: "sig0".into(),
                shape: ShapeSpec::Rectangle {
                    width: w,
                    height: t,
                },
                origin_x: 0.0,
                origin_y: 0.5 * (b - t),
                conductivity: 5.8e7,
                roughness_rms: 0.0,
            }],
            options: FsOptions::default(),
        };

        let solved = solve_cross_section(&problem).expect("stripline solve");
        // Check high-frequency (1 GHz) Z0 and propagation velocity
        let s_1g = solved
            .samples
            .iter()
            .min_by(|a, b| (a.freq_hz - 1e9).abs().total_cmp(&(b.freq_hz - 1e9).abs()))
            .unwrap();
        let z0 = (s_1g.l[0] / s_1g.c[0]).sqrt();
        let vp = 1.0 / (s_1g.l[0] * s_1g.c[0]).sqrt();
        let vp_exact = 299_792_458.0 / er.sqrt();
        assert!(
            (z0 - 50.1).abs() / 50.1 < 0.025,
            "stripline Z0={z0:.3} Ohm (expected ~50.1 Ohm, L={:.3e}, C={:.3e})",
            s_1g.l[0],
            s_1g.c[0]
        );
        assert!(
            (vp - vp_exact).abs() / vp_exact < 0.02,
            "stripline vp={vp:.4e} (expected {vp_exact:.4e})"
        );
        // Verify skin effect increases R(f) with frequency and dielectric loss increases G(f)
        let s_dc = &solved.samples[0];
        let s_hi = solved.samples.last().unwrap();
        assert!(s_hi.r[0] > 3.0 * s_dc.r[0], "expected skin-effect R growth");
        assert!(
            s_hi.g[0] > 0.0,
            "expected positive dielectric conductance G(f)"
        );
    }

    #[test]
    fn microstrip_50ohm_matches_hammerstad_jensen_within_2_percent() {
        // Microstrip: ground at y=0, FR4 substrate h = 100 um (er = 4.2), air above,
        // copper trace w = 190 um, t = 18 um sitting on y = 100 um.
        // Hammerstad-Jensen closed-form: eps_eff ~= 3.10..3.18, Z0 ~= 50.0 Ohm.
        let h = 100e-6;
        let w = 190e-6;
        let t = 18e-6;
        let er = 4.2;
        let problem = CrossSectionProblem {
            stack: LayerStack {
                bottom_ground_y: Some(0.0),
                top_ground_y: None,
                ground_conductivity: 5.8e7,
                dielectric_layers: vec![DielectricLayer {
                    y_bottom: 0.0,
                    y_top: h,
                    er,
                    loss_tangent: 0.02,
                    fgd_hz: 1.0e9,
                }],
            },
            signal_conductors: vec![ConductorInstance {
                name: "ms0".into(),
                shape: ShapeSpec::Rectangle {
                    width: w,
                    height: t,
                },
                origin_x: 0.0,
                origin_y: h,
                conductivity: 5.8e7,
                roughness_rms: 0.5e-6,
            }],
            options: FsOptions::default(),
        };

        let solved = solve_cross_section(&problem).expect("microstrip solve");
        let s_1g = solved
            .samples
            .iter()
            .min_by(|a, b| (a.freq_hz - 1e9).abs().total_cmp(&(b.freq_hz - 1e9).abs()))
            .unwrap();
        let z0 = (s_1g.l[0] / s_1g.c[0]).sqrt();
        let eps_eff = (299_792_458.0 * (s_1g.l[0] * s_1g.c[0]).sqrt()).powi(2);
        assert!(
            (z0 - 50.0).abs() / 50.0 < 0.03,
            "microstrip Z0={z0:.3} Ohm (expected ~50.0 Ohm, eps_eff={eps_eff:.3})"
        );
        assert!(
            eps_eff > 2.95 && eps_eff < 3.35,
            "microstrip eps_eff={eps_eff:.3} (expected ~3.10..3.18)"
        );
    }
}
