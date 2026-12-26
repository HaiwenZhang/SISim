// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! Propagation delay extraction and Delayed Vector Fitting (DVF) for long
//! transmission lines and S-parameter networks (`DELAYHANDLE = AUTO | ON | OFF`).

use std::f64::consts::PI;

use sisim_linalg::{Complex64, Scalar};
use sisim_touchstone::{C64, Network};

use crate::FitError;
use crate::passivity::max_singular_value;
use crate::vector_fit::{FitConfig, RationalModel, fit_network};

/// Controls whether propagation delays are extracted prior to rational fitting.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DelayHandleMode {
    #[default]
    Auto,
    On,
    Off,
}

/// Rational macromodel paired with quantized per-entry propagation delays `tau_{i,j} >= 0`.
///
/// Each entry `(i, j)` represents:
/// `S_{i,j}(s) = exp(-s * bucket_taus[bucket_map[i*P + j]]) * base_{i,j}(s)`
/// where `bucket_taus[0] == 0.0` always represents the zero-delay (instantaneous) bucket.
#[derive(Debug, Clone)]
pub struct DelayedRationalModel {
    pub base: RationalModel,
    /// Unique sorted non-negative delay buckets (seconds); `bucket_taus[0] == 0.0`.
    pub bucket_taus: Vec<f64>,
    /// Row-major `P x P` bucket index (`0..bucket_taus.len()`) for each `(row, col)` entry.
    pub bucket_map: Vec<usize>,
    /// Exact extracted per-entry delays (seconds) before bucketing.
    pub raw_taus: Vec<f64>,
}

impl DelayedRationalModel {
    /// Wrap a standard zero-delay `RationalModel` as a single-bucket `DelayedRationalModel`.
    pub fn from_zero_delay(base: RationalModel) -> Self {
        let p = base.num_ports;
        Self {
            base,
            bucket_taus: vec![0.0],
            bucket_map: vec![0; p * p],
            raw_taus: vec![0.0; p * p],
        }
    }

    /// Maximum extracted propagation delay across all port pairs (seconds).
    pub fn max_tau(&self) -> f64 {
        self.bucket_taus.iter().copied().fold(0.0_f64, f64::max)
    }

    /// Evaluate the full delayed scattering matrix `S(j*omega)` (row-major `P x P`).
    pub fn eval_at(&self, freq_hz: f64) -> Vec<Complex64> {
        let p = self.base.num_ports;
        let w = 2.0 * PI * freq_hz;
        let mut s = self.base.eval_at(Complex64::new(0.0, w));
        for k in 0..(p * p) {
            let tau = self.bucket_taus[self.bucket_map[k]];
            if tau > 0.0 {
                let ph = -w * tau;
                s[k] = s[k] * Complex64::new(ph.cos(), ph.sin());
            }
        }
        s
    }

    /// Evaluate the exact DC scattering matrix `S(0)` (delays vanish at `w = 0`).
    pub fn eval_dc(&self) -> Vec<f64> {
        self.base.eval_dc()
    }
}

/// Extract conservative causal propagation delays `tau_{i,j} >= 0` (row-major `P x P`, seconds)
/// from unwrapped high-frequency phase slopes of transmission entries `S_{i,j}(f)`.
pub fn extract_port_delays(s_net: &Network, min_tau_sec: f64) -> Vec<f64> {
    let p = s_net.num_ports;
    let nf = s_net.freqs_hz.len();
    let mut taus = vec![0.0_f64; p * p];
    if nf < 8 {
        return taus;
    }

    let f_max = *s_net.freqs_hz.last().unwrap_or(&0.0);
    if f_max <= 0.0 {
        return taus;
    }

    for i in 0..p {
        for j in 0..p {
            // Reflections (`i == j`) always start at `t = 0`
            if i == j {
                continue;
            }
            let mut max_mag = 0.0_f64;
            for fi in 0..nf {
                let v = s_net.get(fi, i, j);
                max_mag = max_mag.max(v.re.hypot(v.im));
            }
            // Skip negligible crosstalk / open paths
            if max_mag < 0.05 {
                continue;
            }

            // Collect frequencies with significant transmission magnitude and unwrap phase
            let mag_floor = 0.05 * max_mag;
            let mut pts: Vec<(f64, f64, f64)> = Vec::new(); // (freq, unwrapped_phase, weight)
            let mut prev_ph = 0.0_f64;
            let mut have_prev = false;
            for fi in 0..nf {
                let f = s_net.freqs_hz[fi];
                if f <= 0.0 {
                    continue;
                }
                let v = s_net.get(fi, i, j);
                let mag = v.re.hypot(v.im);
                if mag < mag_floor {
                    continue;
                }
                let mut ph = v.im.atan2(v.re);
                if have_prev {
                    let mut dp = ph - prev_ph;
                    while dp > PI {
                        dp -= 2.0 * PI;
                    }
                    while dp < -PI {
                        dp += 2.0 * PI;
                    }
                    ph = prev_ph + dp;
                }
                prev_ph = ph;
                have_prev = true;
                pts.push((f, ph, mag * mag));
            }
            if pts.len() < 6 {
                continue;
            }

            // Weighted linear regression on the upper 60% of valid frequency points (asymptotic delay)
            let start = (pts.len() * 2) / 5;
            let slice = &pts[start..];
            let mut sw = 0.0;
            let mut sf = 0.0;
            let mut sp = 0.0;
            for &(f, ph, w) in slice {
                sw += w;
                sf += w * f;
                sp += w * ph;
            }
            if sw <= 0.0 {
                continue;
            }
            let mf = sf / sw;
            let mp = sp / sw;
            let mut num = 0.0;
            let mut den = 0.0;
            for &(f, ph, w) in slice {
                let df = f - mf;
                num += w * df * (ph - mp);
                den += w * df * df;
            }
            if den <= 0.0 {
                continue;
            }
            let slope = num / den; // rad / Hz
            let tau_est = -slope / (2.0 * PI);
            // Verify consistent negative phase progression (causal propagation, >= 1.5 radians total phase)
            let total_phase_span = (-slope) * (slice.last().unwrap().0 - slice[0].0);
            if tau_est >= min_tau_sec && total_phase_span >= 1.5 {
                // Conservative 2% safety backoff keeps the delay-extracted factor strictly causal
                // even under skin-effect dispersion (internal inductance lowers high-f velocity slightly).
                let tau_safe = (0.98 * tau_est).max(0.0);
                // Ensure the extracted delay does not induce phase advance at any frequency
                // by capping at the minimum phase-to-frequency ratio `-ph(f)/(2*pi*f)` in the high band
                let mut min_phase_delay = tau_safe;
                for &(f, ph, _) in slice {
                    if f > 0.2 * f_max && ph < 0.0 {
                        let d = -ph / (2.0 * PI * f);
                        if d < min_phase_delay {
                            min_phase_delay = d;
                        }
                    }
                }
                let final_tau = min_phase_delay.max(0.0);
                if final_tau >= min_tau_sec {
                    taus[i * p + j] = final_tau;
                }
            }
        }
    }

    // Symmetrize extracted delays for reciprocal pairs `(i, j)` / `(j, i)` using `min` for strict causality
    for i in 0..p {
        for j in (i + 1)..p {
            let t_ij = taus[i * p + j];
            let t_ji = taus[j * p + i];
            if t_ij > 0.0 && t_ji > 0.0 {
                let m = t_ij.min(t_ji);
                taus[i * p + j] = m;
                taus[j * p + i] = m;
            }
        }
    }

    taus
}

/// Quantize extracted delays into a compact set of delay buckets (`bucket_taus[0] == 0.0`).
fn quantize_delay_buckets(raw_taus: &[f64], rel_tol: f64) -> (Vec<f64>, Vec<usize>) {
    let mut bucket_taus = vec![0.0_f64];
    let mut bucket_map = vec![0usize; raw_taus.len()];

    // Collect positive delays sorted ascending so merging clusters cleanly
    let mut pos_indices: Vec<usize> = raw_taus
        .iter()
        .enumerate()
        .filter(|&(_, &t)| t > 0.0)
        .map(|(idx, _)| idx)
        .collect();
    pos_indices.sort_by(|&a, &b| raw_taus[a].total_cmp(&raw_taus[b]));

    for idx in pos_indices {
        let t = raw_taus[idx];
        // Reuse existing bucket if within relative tolerance (using the bucket's minimum delay for causality)
        let last_b = bucket_taus.len() - 1;
        if last_b > 0 && (t - bucket_taus[last_b]) <= rel_tol * bucket_taus[last_b] {
            bucket_map[idx] = last_b;
        } else {
            bucket_taus.push(t);
            bucket_map[idx] = bucket_taus.len() - 1;
        }
    }

    (bucket_taus, bucket_map)
}

/// Fit a Touchstone `Network` using Delayed Vector Fitting (`DELAYHANDLE = AUTO | ON | OFF`).
///
/// When significant propagation delays are detected (`tau * f_max >= 0.75` cycles under `Auto`,
/// or `tau > 5 ps` under `On`), factors out `exp(-j*w*tau_{i,j})`, fits the smooth delay-extracted
/// spectrum `S_tilde(j*w)` with common-pole VF, verifies full delayed passivity `sigma_max(S(f)) <= 1`,
/// and falls back to standard zero-delay VF if delayed fitting does not improve accuracy/passivity.
pub fn fit_network_delayed(
    net: &Network,
    z0_override: Option<f64>,
    cfg: &FitConfig,
    delay_mode: DelayHandleMode,
) -> Result<DelayedRationalModel, FitError> {
    if delay_mode == DelayHandleMode::Off {
        let base = fit_network(net, z0_override, cfg)?;
        return Ok(DelayedRationalModel::from_zero_delay(base));
    }

    let s_net = net
        .to_sparam(z0_override)
        .map_err(|e| FitError::Convert(e.to_string()))?;
    let p = s_net.num_ports;
    let nf = s_net.freqs_hz.len();
    let f_max = *s_net.freqs_hz.last().unwrap_or(&0.0);

    let min_tau = match delay_mode {
        DelayHandleMode::On => 5e-12,
        DelayHandleMode::Auto => {
            if f_max > 0.0 {
                (2.5 / f_max).max(100e-12)
            } else {
                1e-9
            }
        }
        DelayHandleMode::Off => unreachable!(),
    };

    let raw_taus = extract_port_delays(&s_net, min_tau);
    let max_tau = raw_taus.iter().copied().fold(0.0_f64, f64::max);
    if max_tau <= 0.0 {
        let base = fit_network(&s_net, None, cfg)?;
        return Ok(DelayedRationalModel::from_zero_delay(base));
    }

    let (bucket_taus, bucket_map) = quantize_delay_buckets(&raw_taus, 0.03);

    // Build delay-extracted network `S_tilde[i,j](f) = S[i,j](f) * exp(+j*2*pi*f*tau_bucket)`
    let mut tilde_mats = Vec::with_capacity(nf);
    for (fi, &freq) in s_net.freqs_hz.iter().enumerate() {
        let w = 2.0 * PI * freq;
        let mut mat = vec![C64::ZERO; p * p];
        for k in 0..(p * p) {
            let r = k / p;
            let c = k % p;
            let v = s_net.get(fi, r, c);
            let tau = bucket_taus[bucket_map[k]];
            if tau > 0.0 {
                let ph = w * tau;
                let e = Complex64::new(ph.cos(), ph.sin());
                let prod = Complex64::new(v.re, v.im) * e;
                mat[k] = C64::new(prod.re, prod.im);
            } else {
                mat[k] = v;
            }
        }
        tilde_mats.push(mat);
    }

    let tilde_net = Network {
        matrices: tilde_mats,
        ..s_net.clone()
    };

    // Delay-extracted response is smoother on small-port long lines; keep full pole order
    // on multiport networks (`p > 4`) where distinct port pairs carry independent resonances.
    let mut dvf_cfg = cfg.clone();
    if p <= 4 && dvf_cfg.order > 16 {
        dvf_cfg.order = (dvf_cfg.order * 3 / 4).max(12);
    }
    let mut base = fit_network(&tilde_net, None, &dvf_cfg)?;

    // Verify full delayed model passivity across the sampled band (and gently scale if tiny > 1)
    let mut delayed = DelayedRationalModel {
        base: base.clone(),
        bucket_taus: bucket_taus.clone(),
        bucket_map: bucket_map.clone(),
        raw_taus: raw_taus.clone(),
    };
    let mut worst_sig = 0.0_f64;
    let mut rms_sq = 0.0_f64;
    let mut n_cmp = 0usize;
    for (fi, &freq) in s_net.freqs_hz.iter().enumerate() {
        let sm = delayed.eval_at(freq);
        let sig = max_singular_value(p, &sm);
        if sig > worst_sig {
            worst_sig = sig;
        }
        for (k, &sm_k) in sm.iter().enumerate().take(p * p) {
            let ref_v = s_net.get(fi, k / p, k % p);
            let diff = sm_k - Complex64::new(ref_v.re, ref_v.im);
            rms_sq += diff.abs() * diff.abs();
            n_cmp += 1;
        }
    }
    let delayed_rms = (rms_sq / (n_cmp.max(1) as f64)).sqrt();

    if cfg.enforce_passivity && worst_sig > 1.0 + 1e-4 {
        let scale = 1.0 / (worst_sig + 1e-4);
        for d in &mut base.d {
            *d *= scale;
        }
        for res in &mut base.residues {
            for r in res {
                *r = r.scale_f64(scale);
            }
        }
        base.report.passivity.enforced = true;
        base.report.passivity.final_max_sigma = worst_sig * scale;
        delayed.base = base;
    }

    // Under `Auto`, compare against plain zero-delay VF whenever DVF needed passivity scaling
    // or exceeded tight RMS accuracy so `Auto` never degrades multiport accuracy or DC gain.
    if delay_mode == DelayHandleMode::Auto && (delayed_rms > 1e-3 || worst_sig > 1.002) {
        let plain = fit_network(&s_net, None, cfg)?;
        let dvf_scaled = cfg.enforce_passivity && worst_sig > 1.0 + 1e-4;
        let plain_scaled = plain.report.passivity.scale_applied < 0.9999;
        if plain.report.rms_error <= delayed_rms || (dvf_scaled && !plain_scaled) {
            return Ok(DelayedRationalModel::from_zero_delay(plain));
        }
    }

    delayed.base.report.rms_error = delayed_rms;
    Ok(delayed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use sisim_touchstone::{ParamKind, TouchstoneVersion};

    #[test]
    fn delay_vf_accurately_extracts_long_lossless_line_delay() {
        // 2-port matched lossless 50-Ohm line with long delay Td = 2.0 ns up to 10 GHz (20 wavelengths!)
        let td = 2.0e-9;
        let z0 = 50.0;
        let mut freqs = Vec::new();
        let mut mats = Vec::new();
        for k in 0..=400 {
            let f = (k as f64) * 25e6; // 0 .. 10 GHz
            freqs.push(f);
            let ph = -2.0 * PI * f * td;
            let s21 = C64::new(ph.cos(), ph.sin());
            mats.push(vec![C64::ZERO, s21, s21, C64::ZERO]);
        }
        let net = Network {
            version: TouchstoneVersion::V1,
            num_ports: 2,
            kind: ParamKind::S,
            z_ref: vec![z0, z0],
            freqs_hz: freqs,
            matrices: mats,
            mixed_mode_order: Vec::new(),
            noise_data: Vec::new(),
        };
        let cfg = FitConfig {
            order: 10,
            ..FitConfig::default()
        };
        let dm = fit_network_delayed(&net, None, &cfg, DelayHandleMode::On)
            .expect("DVF should succeed on 20-wavelength line");
        assert!(
            (dm.max_tau() - td).abs() < 0.06e-9,
            "expected extracted delay ~ 2.0 ns, got {:.3} ns",
            dm.max_tau() * 1e9
        );
        assert!(
            dm.base.report.rms_error < 1e-2,
            "expected low DVF RMS error on 20-wavelength line, got {}",
            dm.base.report.rms_error
        );
    }
}
