// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! IEEE 370-2020 S-parameter network quality assessment:
//! Passivity Quality Metric (PQM), Reciprocity Quality Metric (RQM), and
//! Generalized Discrete Hilbert Transform Causality Quality Metric (CQM).

use std::f64::consts::PI;

use sisim_linalg::{Complex64, Scalar};
use sisim_touchstone::Network;

use crate::FitError;
use crate::passivity::max_singular_value;

/// IEEE 370-style S-parameter network quality summary.
#[derive(Debug, Clone)]
pub struct NetworkQualityReport {
    pub num_ports: usize,
    pub num_freqs: usize,
    pub f_min_hz: f64,
    pub f_max_hz: f64,
    /// Maximum singular value `max_f sigma_max(S(f))` across all sampled frequencies.
    pub max_sigma: f64,
    /// Frequency (Hz) at which `max_sigma` occurs.
    pub worst_passivity_freq_hz: f64,
    /// Passivity Quality Metric in `[0, 100]` (`100` = strictly passive within `1e-4`).
    pub pqm: f64,
    pub passivity_pass: bool,
    /// Maximum reciprocity violation `max_{f, i<j} |S_ij(f) - S_ji(f)|`.
    pub max_reciprocity_err: f64,
    /// Reciprocity Quality Metric in `[0, 100]` (`100` = strictly reciprocal).
    pub rqm: f64,
    pub reciprocity_pass: bool,
    /// RMS anti-causal energy fraction across all `(i, j)` entries via discrete Hilbert/IFFT test.
    pub causality_rms_err: f64,
    /// Causality Quality Metric in `[0, 100]` (`100` = strictly causal).
    pub cqm: f64,
    pub causality_pass: bool,
}

impl NetworkQualityReport {
    pub fn format_summary(&self) -> String {
        format!(
            "S-Parameter Quality (IEEE 370): {} ports, {} freqs [{:.3e} .. {:.3e} Hz]\n\
             - Passivity   : PQM={:.1}/100 ({})  max_sigma={:.6} @ {:.3e} Hz\n\
             - Reciprocity : RQM={:.1}/100 ({})  max|Sij-Sji|={:.3e}\n\
             - Causality   : CQM={:.1}/100 ({})  anti_causal_rms={:.3e}",
            self.num_ports,
            self.num_freqs,
            self.f_min_hz,
            self.f_max_hz,
            self.pqm,
            if self.passivity_pass { "PASS" } else { "FAIL" },
            self.max_sigma,
            self.worst_passivity_freq_hz,
            self.rqm,
            if self.reciprocity_pass {
                "PASS"
            } else {
                "FAIL"
            },
            self.max_reciprocity_err,
            self.cqm,
            if self.causality_pass { "PASS" } else { "FAIL" },
            self.causality_rms_err,
        )
    }
}

fn fft_radix2_inplace(buf: &mut [Complex64], inverse: bool) {
    let n = buf.len();
    debug_assert!(n.is_power_of_two());
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while (j & bit) != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            buf.swap(i, j);
        }
    }
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let ang = sign * 2.0 * PI / (len as f64);
        let wlen = Complex64::new(ang.cos(), ang.sin());
        let mut i = 0;
        while i < n {
            let mut w = Complex64::ONE;
            for k in 0..half {
                let u = buf[i + k];
                let v = buf[i + k + half] * w;
                buf[i + k] = u + v;
                buf[i + k + half] = u - v;
                w = w * wlen;
            }
            i += len;
        }
        len <<= 1;
    }
    if inverse {
        let inv_n = 1.0 / (n as f64);
        for c in buf.iter_mut() {
            *c = c.scale_f64(inv_n);
        }
    }
}

/// Linearly interpolate a complex response `ys(freqs)` at target frequency `f`.
fn interp_complex(freqs: &[f64], ys: &[Complex64], f: f64) -> Complex64 {
    if freqs.is_empty() {
        return Complex64::ZERO;
    }
    if f <= freqs[0] {
        // Real DC extrapolation when `f == 0`
        return if f == 0.0 {
            Complex64::new(ys[0].re, 0.0)
        } else {
            ys[0]
        };
    }
    let last = freqs.len() - 1;
    if f >= freqs[last] {
        return ys[last];
    }
    let idx = freqs.partition_point(|&x| x < f);
    if idx == 0 {
        return ys[0];
    }
    let f0 = freqs[idx - 1];
    let f1 = freqs[idx];
    let t = if (f1 - f0).abs() > 1e-30 {
        (f - f0) / (f1 - f0)
    } else {
        0.0
    };
    ys[idx - 1].scale_f64(1.0 - t) + ys[idx].scale_f64(t)
}

/// Evaluate passivity, reciprocity, and Hilbert-transform causality quality metrics on a Touchstone `Network`.
pub fn assess_network_quality(
    net: &Network,
    z0_override: Option<f64>,
) -> Result<NetworkQualityReport, FitError> {
    let nf = net.freqs_hz.len();
    if nf < 2 {
        return Err(FitError::TooFewFrequencies(nf));
    }
    let s_net = net
        .to_sparam(z0_override)
        .map_err(|e| FitError::Convert(e.to_string()))?;
    let p = s_net.num_ports;

    // 1. Passivity & Reciprocity sweep
    let mut max_sigma = 0.0_f64;
    let mut worst_passivity_freq_hz = s_net.freqs_hz[0];
    let mut max_reciprocity_err = 0.0_f64;
    let mut s_buf = vec![Complex64::ZERO; p * p];

    for (fi, &freq) in s_net.freqs_hz.iter().enumerate() {
        for r in 0..p {
            for c in 0..p {
                let v = s_net.get(fi, r, c);
                s_buf[r * p + c] = Complex64::new(v.re, v.im);
            }
        }
        let sig = max_singular_value(p, &s_buf);
        if sig > max_sigma {
            max_sigma = sig;
            worst_passivity_freq_hz = freq;
        }
        for r in 0..p {
            for c in (r + 1)..p {
                let diff = (s_buf[r * p + c] - s_buf[c * p + r]).abs();
                if diff > max_reciprocity_err {
                    max_reciprocity_err = diff;
                }
            }
        }
    }

    // 2. Causality via conjugate-symmetric Hann-windowed IFFT anti-causal energy check
    //    For a causal passive network `S(f)`, its impulse response `h[n]` vanishes for `t < 0`
    //    (upper half of the circular IFFT `n in [N/2 + guard .. N - guard)`).
    let f_max = *s_net.freqs_hz.last().unwrap_or(&1.0);
    let n_pos = (nf.next_power_of_two()).clamp(64, 1024);
    let n_fft = 2 * n_pos;
    let df = f_max / (n_pos as f64);
    let guard = 3usize;
    let f_c = 0.35 * f_max;

    let mut entry_vals = vec![Complex64::ZERO; nf];
    let mut spec = vec![Complex64::ZERO; n_fft];
    let mut ac_err_sq_sum = 0.0_f64;
    let mut entry_count = 0usize;

    for r in 0..p {
        for c in 0..p {
            for (fi, slot) in entry_vals.iter_mut().enumerate().take(nf) {
                let v = s_net.get(fi, r, c);
                *slot = Complex64::new(v.re, v.im);
            }
            // Subtract real high-frequency instantaneous feedthrough `S_inf` and apply a strictly
            // causal minimum-phase 4th-order low-pass filter `F(jf) = 1 / (1 + j*f/f_c)^4` so that
            // band-edge truncation creates zero anti-causal pre-ringing on truly causal networks.
            let s_hf = Complex64::new(entry_vals[nf - 1].re, 0.0);
            let s_dc = interp_complex(&s_net.freqs_hz, &entry_vals, 0.0) - s_hf;
            spec.fill(Complex64::ZERO);
            spec[0] = Complex64::new(s_dc.re, 0.0);
            for k in 1..n_pos {
                let f = (k as f64) * df;
                let denom = Complex64::new(1.0, f / f_c);
                let d2 = denom * denom;
                let filt = Complex64::ONE / (d2 * d2);
                let val = (interp_complex(&s_net.freqs_hz, &entry_vals, f) - s_hf) * filt;
                spec[k] = val;
                spec[n_fft - k] = val.conj();
            }
            spec[n_pos] = Complex64::ZERO;

            fft_radix2_inplace(&mut spec, true);

            let mut total_e = 0.0_f64;
            let mut anticausal_e = 0.0_f64;
            for (n, &h) in spec.iter().enumerate() {
                let e = h.re * h.re;
                total_e += e;
                if n >= n_pos + guard && n < n_fft - guard {
                    anticausal_e += e;
                }
            }
            if total_e > 1e-18 {
                ac_err_sq_sum += anticausal_e / total_e;
                entry_count += 1;
            }
        }
    }

    let causality_rms_err = if entry_count > 0 {
        (ac_err_sq_sum / (entry_count as f64)).sqrt()
    } else {
        0.0
    };

    let pass_excess = (max_sigma - 1.0 - 1e-4).max(0.0);
    let pqm = 100.0 * (1.0 - pass_excess / 0.05).clamp(0.0, 1.0);
    let passivity_pass = max_sigma <= 1.0 + 1e-3;

    let recip_excess = (max_reciprocity_err - 1e-4).max(0.0);
    let rqm = 100.0 * (1.0 - recip_excess / 0.05).clamp(0.0, 1.0);
    let reciprocity_pass = max_reciprocity_err <= 1e-2;

    let caus_excess = (causality_rms_err - 2e-3).max(0.0);
    let cqm = 100.0 * (1.0 - caus_excess / 0.05).clamp(0.0, 1.0);
    let causality_pass = causality_rms_err <= 2e-2;

    Ok(NetworkQualityReport {
        num_ports: p,
        num_freqs: nf,
        f_min_hz: s_net.freqs_hz[0],
        f_max_hz: f_max,
        max_sigma,
        worst_passivity_freq_hz,
        pqm,
        passivity_pass,
        max_reciprocity_err,
        rqm,
        reciprocity_pass,
        causality_rms_err,
        cqm,
        causality_pass,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use sisim_touchstone::{C64, ParamKind, TouchstoneVersion};

    #[test]
    fn analytic_causal_rc_two_port_passes_ieee370_quality_and_noncausal_fails() {
        let mut freqs = Vec::new();
        let mut mats = Vec::new();
        let z0 = 50.0;
        let r_ser = 25.0;
        let c_shunt = 2e-12;
        for k in 0..=200 {
            let f = (k as f64) * 50e6; // 0 .. 10 GHz
            freqs.push(f);
            let w = 2.0 * PI * f;
            // Causal passive RC 2-port: series R then shunt C
            let z_s = Complex64::new(r_ser, 0.0);
            let y_c = Complex64::new(0.0, w * c_shunt);
            let a = Complex64::ONE + z_s * y_c;
            let b = z_s;
            let c = y_c;
            let d = Complex64::ONE;
            let denom = a + b.scale_f64(1.0 / z0) + c.scale_f64(z0) + d;
            let s11 = (a + b.scale_f64(1.0 / z0) - c.scale_f64(z0) - d) / denom;
            let s21 = Complex64::new(2.0, 0.0) / denom;
            let s12 = s21;
            let s22 = (-a + b.scale_f64(1.0 / z0) - c.scale_f64(z0) + d) / denom;
            mats.push(vec![
                C64::new(s11.re, s11.im),
                C64::new(s12.re, s12.im),
                C64::new(s21.re, s21.im),
                C64::new(s22.re, s22.im),
            ]);
        }
        let net = Network {
            version: TouchstoneVersion::V1,
            num_ports: 2,
            kind: ParamKind::S,
            z_ref: vec![z0, z0],
            freqs_hz: freqs.clone(),
            matrices: mats.clone(),
            mixed_mode_order: Vec::new(),
            noise_data: Vec::new(),
        };
        let q = assess_network_quality(&net, None).expect("quality check");
        assert!(q.passivity_pass && q.pqm > 99.0, "pqm={}", q.pqm);
        assert!(q.reciprocity_pass && q.rqm > 99.0, "rqm={}", q.rqm);
        assert!(
            q.causality_pass && q.cqm > 95.0,
            "cqm={} err={}",
            q.cqm,
            q.causality_rms_err
        );

        // Inject a non-causal time-advance `exp(+j*w*tau)` into S21 and verify CQM drops sharply
        let tau = 400e-12;
        let mut bad_mats = mats;
        for (fi, &f) in freqs.iter().enumerate() {
            let ph = 2.0 * PI * f * tau;
            let adv = Complex64::new(ph.cos(), ph.sin());
            let s21 = Complex64::new(bad_mats[fi][2].re, bad_mats[fi][2].im) * adv;
            bad_mats[fi][2] = C64::new(s21.re, s21.im);
        }
        let bad_net = Network {
            matrices: bad_mats,
            ..net
        };
        let q_bad = assess_network_quality(&bad_net, None).expect("bad quality check");
        assert!(
            !q_bad.causality_pass && q_bad.causality_rms_err > 0.1,
            "expected non-causal advance to fail CQM, got err={}",
            q_bad.causality_rms_err
        );
    }
}
