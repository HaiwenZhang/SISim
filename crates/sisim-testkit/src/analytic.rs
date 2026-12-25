// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

/// Exact RC capacitor voltage response to a linear ramp from `v_init` to `v_final`
/// over `[t_start, t_start + tr]` with time constant `tau = R * C`.
pub fn rc_ramp_step(t: f64, v_init: f64, v_final: f64, tau: f64, t_start: f64, tr: f64) -> f64 {
    if t <= t_start {
        return v_init;
    }
    let dt = t - t_start;
    let dv = v_final - v_init;
    if tr <= 1e-18 {
        return v_init + dv * (1.0 - (-dt / tau).exp());
    }
    let ramp_resp = |u: f64| -> f64 {
        if u <= 0.0 {
            0.0
        } else {
            u - tau * (1.0 - (-u / tau).exp())
        }
    };
    let slope = dv / tr;
    v_init + slope * (ramp_resp(dt) - ramp_resp(dt - tr))
}

/// Exact RL inductor voltage response `V_L(t)` to a linear ramp `0 -> v_step`
/// over `[t_start, t_start + tr]` with time constant `tau = L / R`.
pub fn rl_inductor_voltage(t: f64, v_step: f64, tau: f64, t_start: f64, tr: f64) -> f64 {
    if t <= t_start {
        return 0.0;
    }
    let dt = t - t_start;
    if tr <= 1e-18 {
        return v_step * (-dt / tau).exp();
    }
    let f = |u: f64| -> f64 {
        if u <= 0.0 {
            0.0
        } else {
            tau * (1.0 - (-u / tau).exp())
        }
    };
    (v_step / tr) * (f(dt) - f(dt - tr))
}

/// Exact series RLC capacitor voltage response to an ideal step `0 -> v_final` at `t_start`.
fn rlc_ideal_step(dt: f64, v_final: f64, r: f64, l: f64, c: f64) -> f64 {
    if dt <= 0.0 {
        return 0.0;
    }
    let alpha = r / (2.0 * l);
    let w0_sq = 1.0 / (l * c);
    let disc = alpha * alpha - w0_sq;
    if disc < -1e-12 * w0_sq {
        // Underdamped
        let wd = (-disc).sqrt();
        let e = (-alpha * dt).exp();
        v_final * (1.0 - e * ((wd * dt).cos() + (alpha / wd) * (wd * dt).sin()))
    } else if disc > 1e-12 * w0_sq {
        // Overdamped
        let s = disc.sqrt();
        let s1 = -alpha + s;
        let s2 = -alpha - s;
        v_final * (1.0 + (s2 * (s1 * dt).exp() - s1 * (s2 * dt).exp()) / (s1 - s2))
    } else {
        // Critically damped
        let e = (-alpha * dt).exp();
        v_final * (1.0 - e * (1.0 + alpha * dt))
    }
}

/// Series RLC capacitor voltage response to a ramp-step `[t_start, t_start + tr]`
/// (exact ideal step if `tr == 0`, or 16-point Gauss/Simpson convolution over the ramp if `tr > 0`).
pub fn rlc_ramp_step(t: f64, v_final: f64, r: f64, l: f64, c: f64, t_start: f64, tr: f64) -> f64 {
    if t <= t_start {
        return 0.0;
    }
    let dt = t - t_start;
    if tr <= 1e-18 {
        return rlc_ideal_step(dt, v_final, r, l, c);
    }
    let u_max = dt.min(tr);
    let n = 32usize;
    let du = u_max / (n as f64);
    let mut sum = 0.0;
    for k in 0..=n {
        let u = (k as f64) * du;
        let w = if k == 0 || k == n {
            1.0
        } else if k % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += w * rlc_ideal_step(dt - u, v_final, r, l, c);
    }
    (sum * du / 3.0) / tr
}
