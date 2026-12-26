// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! Pure statistical and empirical 2D eye diagram, jitter convolution, BER contour,
//! and `Heye` / `Veye` measurement engine (L0, zero `sisim-*` dependencies).

use std::f64::consts::PI;
use std::fmt::Write as _;

/// 2D Eye PDF & BER contour map over `[0, 2*UI)` (`2 * n_t_ui` columns) x `n_v` voltage bins.
#[derive(Debug, Clone)]
pub struct EyeMap {
    pub port_num: usize,
    pub ui: f64,
    pub n_t_ui: usize,
    pub n_v: usize,
    pub v_min: f64,
    pub v_max: f64,
    /// Normalized 1-UI PDF (`pdf_1ui[t_idx * n_v + v_idx]`, each time column sums to 1.0).
    pub pdf_1ui: Vec<f64>,
    /// Bidirectional vertical BER contour (`berc_1ui[t_idx * n_v + v_idx]` in `[0, 0.5]`).
    pub berc_1ui: Vec<f64>,
    /// Phase shift (in bins `0..n_t_ui`) applied to center the eye opening.
    pub center_shift_bins: usize,
}

impl EyeMap {
    #[inline]
    pub fn dv(&self) -> f64 {
        (self.v_max - self.v_min) / (self.n_v.saturating_sub(1).max(1) as f64)
    }

    #[inline]
    pub fn dt(&self) -> f64 {
        self.ui / (self.n_t_ui.max(1) as f64)
    }

    #[inline]
    pub fn v_at(&self, v_idx: usize) -> f64 {
        self.v_min + (v_idx as f64) * self.dv()
    }

    /// Build a 2D `EyeMap` from a time-domain bit-stream waveform sampled at `n_t_ui` points per UI.
    /// Discards `ignore_bits` initial bits, anchors the 1-UI window cleanly between transition
    /// crossings (preventing adjacent-bit wraparound artifacts), applies horizontal Dual-Dirac
    /// `dj_ui` and Gaussian `rj_ui` jitter convolution, and computes exact conditional BER contours
    /// (`BER(t,v) = p0 * P(v_0 >= v) + p1 * P(v_1 <= v)`) floored at HSPICE's `1e-20` threshold.
    #[allow(clippy::too_many_arguments)]
    pub fn from_bitstream(
        port_num: usize,
        wave: &[f64],
        ui: f64,
        n_t_ui: usize,
        n_v: usize,
        ignore_bits: usize,
        align_center: bool,
        dj_ui: f64,
        rj_ui: f64,
    ) -> Self {
        Self::from_bitstream_synced(
            port_num,
            wave,
            ui,
            n_t_ui,
            n_v,
            ignore_bits,
            align_center,
            dj_ui,
            rj_ui,
            None,
        )
    }

    /// Build a 2D `EyeMap` from a time-domain bit-stream waveform, optionally synchronized to
    /// external clock or Rx CDR trigger instants `clock_triggers_samples` (monotonically increasing
    /// sample positions in the full `wave` array, spaced ~`n_t_ui` apart).
    #[allow(clippy::too_many_arguments)]
    pub fn from_bitstream_synced(
        port_num: usize,
        wave: &[f64],
        ui: f64,
        n_t_ui: usize,
        n_v: usize,
        ignore_bits: usize,
        align_center: bool,
        dj_ui: f64,
        rj_ui: f64,
        clock_triggers_samples: Option<&[f64]>,
    ) -> Self {
        let start_samp = (ignore_bits * n_t_ui).min(wave.len());
        let active = &wave[start_samp..];
        let n_bits = active.len() / n_t_ui;

        let mut v_lo = f64::INFINITY;
        let mut v_hi = f64::NEG_INFINITY;
        for &v in active.iter().take(n_bits * n_t_ui) {
            if v.is_finite() {
                v_lo = v_lo.min(v);
                v_hi = v_hi.max(v);
            }
        }
        if !v_lo.is_finite() || !v_hi.is_finite() || (v_hi - v_lo).abs() < 1e-12 {
            v_lo = -0.5;
            v_hi = 0.5;
        }
        let v_mid = 0.5 * (v_lo + v_hi);
        let margin = 0.05 * (v_hi - v_lo);
        let v_min = v_lo - margin;
        let v_max = v_hi + margin;
        let inv_dv = ((n_v - 1) as f64) / (v_max - v_min).max(1e-12);

        // Helper for fractional-sample linear interpolation on `wave`
        let sample_wave = |pos: f64| -> f64 {
            let max_i = wave.len().saturating_sub(1);
            if pos <= 0.0 {
                return wave.first().copied().unwrap_or(0.0);
            }
            let i0 = (pos.floor() as usize).min(max_i);
            let i1 = (i0 + 1).min(max_i);
            let frac = (pos - (i0 as f64)).clamp(0.0, 1.0);
            wave[i0] + (wave[i1] - wave[i0]) * frac
        };

        // Build per-bit base start positions (in full `wave` sample units)
        let bit_bases: Vec<f64> = if let Some(trigs) = clock_triggers_samples {
            let min_pos = (start_samp + n_t_ui) as f64;
            let max_pos = wave.len().saturating_sub(2 * n_t_ui) as f64;
            trigs
                .iter()
                .copied()
                .filter(|&p| p >= min_pos && p <= max_pos)
                .collect()
        } else if n_bits >= 3 {
            (1..(n_bits - 1))
                .map(|b| (start_samp + b * n_t_ui) as f64)
                .collect()
        } else {
            Vec::new()
        };

        // Locate:
        //  - `t_center`: circular midpoint of the horizontal eye opening (diametrically opposite
        //    transition crossings so `[t_center - 0.5*UI, t_center + 0.5*UI)` never wraps past a
        //    crossing into an adjacent bit).
        //  - `t_sample`: peak vertical opening phase inside the open eye (for clean 0/1 decision).
        let mut t_center = n_t_ui / 2;
        let mut t_sample = n_t_ui / 2;
        let mut v_thresh = v_mid;
        let use_interp = clock_triggers_samples.is_some();

        if !bit_bases.is_empty() {
            let mut gaps = vec![f64::NEG_INFINITY; n_t_ui];
            let mut seps = vec![f64::NEG_INFINITY; n_t_ui];
            let mut threshs = vec![v_mid; n_t_ui];
            let mut best_gap = f64::NEG_INFINITY;
            let mut best_sep = f64::NEG_INFINITY;
            let mut best_gap_ti = n_t_ui / 2;
            let mut best_sep_ti = n_t_ui / 2;

            // Subsample up to 4096 bits with an ODD stride so alternating 0101 clocks visit both polarities
            let stride = (bit_bases.len() / 4096).max(1) | 1;
            for ti in 0..n_t_ui {
                let mut hi_min = f64::INFINITY;
                let mut lo_max = f64::NEG_INFINITY;
                let mut hi_sum = 0.0;
                let mut lo_sum = 0.0;
                let mut hi_cnt = 0usize;
                let mut lo_cnt = 0usize;
                let tf = ti as f64;
                let mut idx = 0usize;
                while idx < bit_bases.len() {
                    let v = if use_interp {
                        sample_wave(bit_bases[idx] + tf)
                    } else {
                        wave[bit_bases[idx] as usize + ti]
                    };
                    if v >= v_mid {
                        hi_min = hi_min.min(v);
                        hi_sum += v;
                        hi_cnt += 1;
                    } else {
                        lo_max = lo_max.max(v);
                        lo_sum += v;
                        lo_cnt += 1;
                    }
                    idx += stride;
                }
                if hi_cnt > 0 && lo_cnt > 0 {
                    let gap = hi_min - lo_max;
                    let sep = (hi_sum / hi_cnt as f64) - (lo_sum / lo_cnt as f64);
                    gaps[ti] = gap;
                    seps[ti] = sep;
                    threshs[ti] = if gap > 0.0 {
                        0.5 * (hi_min + lo_max)
                    } else {
                        0.5 * ((hi_sum / hi_cnt as f64) + (lo_sum / lo_cnt as f64))
                    };
                    if gap > best_gap {
                        best_gap = gap;
                        best_gap_ti = ti;
                    }
                    if sep > best_sep {
                        best_sep = sep;
                        best_sep_ti = ti;
                    }
                }
            }

            // Anchor `t_center` at the circular midpoint of the ENTIRE open horizontal eye
            // (`gap > 0`), or the midpoint of the top-half separation run if the eye is closed.
            let is_open = |ti: usize| -> bool {
                if best_gap > 0.0 {
                    gaps[ti] > 0.0
                } else {
                    seps[ti].is_finite() && seps[ti] >= 0.5 * best_sep
                }
            };
            let mut best_run_start = 0usize;
            let mut best_run_len = 0usize;
            let mut cur_start = 0usize;
            let mut cur_len = 0usize;
            for step in 0..(2 * n_t_ui) {
                let ti = step % n_t_ui;
                if is_open(ti) {
                    if cur_len == 0 {
                        cur_start = step;
                    }
                    cur_len += 1;
                    if cur_len > best_run_len && cur_len <= n_t_ui {
                        best_run_len = cur_len;
                        best_run_start = cur_start;
                    }
                } else {
                    cur_len = 0;
                }
            }
            if best_run_len > 0 {
                t_center = (best_run_start + best_run_len / 2) % n_t_ui;
                t_sample = if best_gap > 0.0 {
                    best_gap_ti
                } else {
                    best_sep_ti
                };
                v_thresh = threshs[t_sample];
            }
        }

        // Signed offset of `t_sample` relative to `t_center` within `[-n_t_ui/2, +n_t_ui/2)`
        let mut sample_rel = (t_sample as isize) - (t_center as isize);
        let half_ui_i = (n_t_ui / 2) as isize;
        let n_ui_i = n_t_ui as isize;
        while sample_rel >= half_ui_i {
            sample_rel -= n_ui_i;
        }
        while sample_rel < -half_ui_i {
            sample_rel += n_ui_i;
        }

        // Accumulate 2-UI conditional histograms centered at `t_center` (index `n_t_ui` == `t_center`)
        let n_2ui = 2 * n_t_ui;
        let mut pdf0_2ui = vec![0.0_f64; n_2ui * n_v];
        let mut pdf1_2ui = vec![0.0_f64; n_2ui * n_v];
        let mut n_zeros = 0usize;
        let mut n_ones = 0usize;

        for &base in &bit_bases {
            let center_pos = base + (t_center as f64);
            if center_pos < (n_t_ui as f64) || center_pos + (n_t_ui as f64) >= (wave.len() as f64) {
                continue;
            }
            let sample_pos = center_pos + (sample_rel as f64);
            let v_dec = if use_interp {
                sample_wave(sample_pos)
            } else {
                wave[sample_pos.round() as usize]
            };
            let is_one = v_dec >= v_thresh;
            let dst = if is_one {
                n_ones += 1;
                &mut pdf1_2ui
            } else {
                n_zeros += 1;
                &mut pdf0_2ui
            };
            if use_interp {
                let win_start = center_pos - (n_t_ui as f64);
                for k in 0..n_2ui {
                    let v = sample_wave(win_start + (k as f64));
                    let vi = ((v - v_min) * inv_dv).round().clamp(0.0, (n_v - 1) as f64) as usize;
                    dst[k * n_v + vi] += 1.0;
                }
            } else {
                let win_start = (center_pos as usize) - n_t_ui;
                for k in 0..n_2ui {
                    let v = wave[win_start + k];
                    let vi = ((v - v_min) * inv_dv).round().clamp(0.0, (n_v - 1) as f64) as usize;
                    dst[k * n_v + vi] += 1.0;
                }
            }
        }

        let total = (n_zeros + n_ones) as f64;
        let (p0, p1) = if total > 0.0 {
            if n_zeros > 0 {
                let inv0 = 1.0 / (n_zeros as f64);
                for x in &mut pdf0_2ui {
                    *x *= inv0;
                }
            }
            if n_ones > 0 {
                let inv1 = 1.0 / (n_ones as f64);
                for x in &mut pdf1_2ui {
                    *x *= inv1;
                }
            }
            ((n_zeros as f64) / total, (n_ones as f64) / total)
        } else {
            (0.5, 0.5)
        };

        Self::finalize_2ui(
            port_num,
            ui,
            n_t_ui,
            n_v,
            v_min,
            v_max,
            pdf0_2ui,
            pdf1_2ui,
            p0,
            p1,
            align_center,
            dj_ui,
            rj_ui,
        )
    }

    /// Build a pure statistical `EyeMap` via exact discrete ISI PDF convolution (Casper 2002)
    /// from single-bit pulse responses `main_pulse` + `aggressor_pulses` (sampled at `n_t_ui` pts/UI)
    /// around midpoint `v_mid` (plus optional built-in Rx DFE post-cursor tap cancellation).
    #[allow(clippy::too_many_arguments)]
    pub fn from_statistical_pulses(
        port_num: usize,
        main_pulse: &[f64],
        aggressor_pulses: &[Vec<f64>],
        v_mid: f64,
        ui: f64,
        n_t_ui: usize,
        n_v: usize,
        dfe_taps: Option<&[f64]>,
        align_center: bool,
        dj_ui: f64,
        rj_ui: f64,
    ) -> Self {
        // Locate centroid of the peak cursor plateau so flat-topped pulses center cleanly
        let max_abs = main_pulse.iter().fold(0.0_f64, |acc, &v| acc.max(v.abs()));
        let peak_idx = if max_abs > 0.0 {
            let thresh = 0.9 * max_abs;
            let first = main_pulse
                .iter()
                .position(|&v| v.abs() >= thresh)
                .unwrap_or(0);
            let last = main_pulse
                .iter()
                .rposition(|&v| v.abs() >= thresh)
                .unwrap_or(first);
            (first + last) / 2
        } else {
            0
        };

        let mut max_amp = 0.0_f64;
        for ti in 0..n_t_ui {
            let mut s = 0.0_f64;
            let mut k = ti;
            while k < main_pulse.len() {
                s += main_pulse[k].abs();
                k += n_t_ui;
            }
            for agg in aggressor_pulses {
                let mut ka = ti;
                while ka < agg.len() {
                    s += agg[ka].abs();
                    ka += n_t_ui;
                }
            }
            max_amp = max_amp.max(s);
        }
        let half_span = (max_amp * 0.55).max(0.05);
        let v_min = v_mid - half_span;
        let v_max = v_mid + half_span;
        let dv = (v_max - v_min) / ((n_v - 1) as f64);

        // Compute 2-UI conditional PDFs centered at `peak_idx` (`offset = n_t_ui` == `peak_idx`)
        let n_2ui = 2 * n_t_ui;
        let mut pdf0_2ui = vec![0.0_f64; n_2ui * n_v];
        let mut pdf1_2ui = vec![0.0_f64; n_2ui * n_v];
        let mut cur = vec![0.0_f64; n_v];
        let mut next = vec![0.0_f64; n_v];

        let max_m = ((main_pulse.len() / n_t_ui) + 2) as isize;
        let agg_max_m = aggressor_pulses
            .iter()
            .map(|a| ((a.len() / n_t_ui) + 2) as isize)
            .max()
            .unwrap_or(0);

        for offset in 0..n_2ui {
            let t_abs = (peak_idx as isize) + (offset as isize) - (n_t_ui as isize);
            let a_main = if t_abs >= 0 && (t_abs as usize) < main_pulse.len() {
                0.5 * main_pulse[t_abs as usize]
            } else {
                0.0
            };

            // Start ISI PDF from delta at `v_mid`
            cur.fill(0.0);
            let mid_pos = (v_mid - v_min) / dv;
            let m0 = mid_pos.floor().clamp(0.0, (n_v - 1) as f64) as usize;
            let m1 = (m0 + 1).min(n_v - 1);
            let mf = (mid_pos - mid_pos.floor()).clamp(0.0, 1.0);
            cur[m0] += 1.0 - mf;
            cur[m1] += mf;

            // Collect all non-main random ISI cursors (`m != 0`) and aggressor crosstalk cursors
            let mut cursors: Vec<f64> = Vec::new();
            for m in -max_m..=max_m {
                if m == 0 {
                    continue;
                }
                let k = t_abs + m * (n_t_ui as isize);
                if k >= 0 && (k as usize) < main_pulse.len() {
                    let mut val = main_pulse[k as usize];
                    // Post-cursor `m > 0`: earlier bit `b_{-m}` cancelled by `dfe_taps[m - 1]`
                    if let Some(taps) = dfe_taps
                        && m > 0
                    {
                        let post = (m - 1) as usize;
                        if post < taps.len() {
                            val -= taps[post];
                        }
                    }
                    let half = 0.5 * val;
                    if half.abs() > 0.25 * dv {
                        cursors.push(half);
                    }
                }
            }
            for agg in aggressor_pulses {
                for m in -agg_max_m..=agg_max_m {
                    let ka = t_abs + m * (n_t_ui as isize);
                    if ka >= 0 && (ka as usize) < agg.len() {
                        let half = 0.5 * agg[ka as usize];
                        if half.abs() > 0.25 * dv {
                            cursors.push(half);
                        }
                    }
                }
            }

            // Convolve random ±a ISI & crosstalk cursors
            for a in cursors {
                next.fill(0.0);
                let shift = a / dv;
                let sh_f = shift.floor();
                let frac = shift - sh_f;
                let sh_i = sh_f as isize;
                let m_shift = -shift;
                let mf = m_shift.floor();
                let mfrac = m_shift - mf;
                let mi = mf as isize;
                for (vi, &p) in cur.iter().enumerate() {
                    if p <= 0.0 {
                        continue;
                    }
                    let half_p = 0.5 * p;
                    let p0 = (vi as isize + sh_i).clamp(0, (n_v - 1) as isize) as usize;
                    let p1 = (vi as isize + sh_i + 1).clamp(0, (n_v - 1) as isize) as usize;
                    next[p0] += half_p * (1.0 - frac);
                    next[p1] += half_p * frac;

                    let q0 = (vi as isize + mi).clamp(0, (n_v - 1) as isize) as usize;
                    let q1 = (vi as isize + mi + 1).clamp(0, (n_v - 1) as isize) as usize;
                    next[q0] += half_p * (1.0 - mfrac);
                    next[q1] += half_p * mfrac;
                }
                std::mem::swap(&mut cur, &mut next);
            }

            // Split conditional PDFs by main bit: `0` -> shift by `-a_main`, `1` -> shift by `+a_main`
            let shift_into = |src: &[f64], shift_v: f64, dst: &mut [f64]| {
                let shift = shift_v / dv;
                let sh_f = shift.floor();
                let frac = shift - sh_f;
                let sh_i = sh_f as isize;
                for (vi, &p) in src.iter().enumerate() {
                    if p <= 0.0 {
                        continue;
                    }
                    let p0 = (vi as isize + sh_i).clamp(0, (n_v - 1) as isize) as usize;
                    let p1 = (vi as isize + sh_i + 1).clamp(0, (n_v - 1) as isize) as usize;
                    dst[p0] += p * (1.0 - frac);
                    dst[p1] += p * frac;
                }
            };
            shift_into(
                &cur,
                -a_main,
                &mut pdf0_2ui[offset * n_v..(offset + 1) * n_v],
            );
            shift_into(
                &cur,
                a_main,
                &mut pdf1_2ui[offset * n_v..(offset + 1) * n_v],
            );
        }

        Self::finalize_2ui(
            port_num,
            ui,
            n_t_ui,
            n_v,
            v_min,
            v_max,
            pdf0_2ui,
            pdf1_2ui,
            0.5,
            0.5,
            align_center,
            dj_ui,
            rj_ui,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn finalize_2ui(
        port_num: usize,
        ui: f64,
        n_t_ui: usize,
        n_v: usize,
        v_min: f64,
        v_max: f64,
        pdf0_2ui: Vec<f64>,
        pdf1_2ui: Vec<f64>,
        p0: f64,
        p1: f64,
        align_center: bool,
        dj_ui: f64,
        rj_ui: f64,
    ) -> Self {
        let half_ui = n_t_ui / 2;
        let n_2ui = 2 * n_t_ui;

        // 1. Apply non-wrapping horizontal jitter convolution (Dual-Dirac DJ + Gaussian RJ)
        // from 2-UI conditional PDFs into the central 1-UI window `[half_ui .. half_ui + n_t_ui)`.
        let mut pdf0_1ui = vec![0.0_f64; n_t_ui * n_v];
        let mut pdf1_1ui = vec![0.0_f64; n_t_ui * n_v];

        if dj_ui > 1e-9 || rj_ui > 1e-9 {
            let max_lag = half_ui as isize;
            let dj_bins = 0.5 * dj_ui * (n_t_ui as f64);
            let rj_bins = (rj_ui * (n_t_ui as f64)).max(1e-6);
            let mut taps: Vec<(isize, f64)> = Vec::new();
            if rj_ui > 1e-9 {
                let norm = 1.0 / ((2.0 * PI).sqrt() * rj_bins);
                for lag in -max_lag..=max_lag {
                    let dk = lag as f64;
                    let g1 = (-0.5 * ((dk - dj_bins) / rj_bins).powi(2)).exp();
                    let g2 = (-0.5 * ((dk + dj_bins) / rj_bins).powi(2)).exp();
                    let w = 0.5 * norm * (g1 + g2);
                    if w > 1e-22 {
                        taps.push((lag, w));
                    }
                }
            } else {
                // Pure Dual-Dirac DJ with fractional-bin linear interpolation
                let mut add_delta = |pos: f64| {
                    let clamped = pos.clamp(-(max_lag as f64), (max_lag as f64) - 1e-6);
                    let f = clamped.floor();
                    let frac = clamped - f;
                    let i0 = f as isize;
                    let i1 = (i0 + 1).min(max_lag);
                    taps.push((i0, 0.5 * (1.0 - frac)));
                    if frac > 0.0 {
                        taps.push((i1, 0.5 * frac));
                    }
                };
                add_delta(dj_bins);
                add_delta(-dj_bins);
            }
            let ksum: f64 = taps.iter().map(|&(_, w)| w).sum();
            if ksum > 0.0 {
                for (_, w) in &mut taps {
                    *w /= ksum;
                }
            }

            for ti in 0..n_t_ui {
                let center = (half_ui + ti) as isize;
                let dst_off = ti * n_v;
                for &(lag, w) in &taps {
                    let src_t = (center - lag).clamp(0, (n_2ui - 1) as isize) as usize;
                    let src_off = src_t * n_v;
                    for vi in 0..n_v {
                        pdf0_1ui[dst_off + vi] += w * pdf0_2ui[src_off + vi];
                        pdf1_1ui[dst_off + vi] += w * pdf1_2ui[src_off + vi];
                    }
                }
            }
        } else {
            for ti in 0..n_t_ui {
                let src_t = half_ui + ti;
                pdf0_1ui[ti * n_v..(ti + 1) * n_v]
                    .copy_from_slice(&pdf0_2ui[src_t * n_v..(src_t + 1) * n_v]);
                pdf1_1ui[ti * n_v..(ti + 1) * n_v]
                    .copy_from_slice(&pdf1_2ui[src_t * n_v..(src_t + 1) * n_v]);
            }
        }

        // Normalize each conditional column & combine total PDF
        let mut pdf_1ui = vec![0.0_f64; n_t_ui * n_v];
        let mut berc_1ui = vec![0.0_f64; n_t_ui * n_v];
        for ti in 0..n_t_ui {
            let off = ti * n_v;
            let s0: f64 = pdf0_1ui[off..off + n_v].iter().sum();
            if s0 > 0.0 {
                for x in &mut pdf0_1ui[off..off + n_v] {
                    *x /= s0;
                }
            }
            let s1: f64 = pdf1_1ui[off..off + n_v].iter().sum();
            if s1 > 0.0 {
                for x in &mut pdf1_1ui[off..off + n_v] {
                    *x /= s1;
                }
            }
            // Total PDF = p0 * P0 + p1 * P1
            for vi in 0..n_v {
                pdf_1ui[off + vi] = p0 * pdf0_1ui[off + vi] + p1 * pdf1_1ui[off + vi];
            }

            // Exact conditional BER contour:
            // BER(t, v) = p0 * P(v_0 >= v) + p1 * P(v_1 <= v)
            let mut cdf1_le = vec![0.0_f64; n_v];
            let mut acc1 = 0.0;
            for vi in 0..n_v {
                acc1 += pdf1_1ui[off + vi];
                cdf1_le[vi] = acc1;
            }
            let mut acc0 = 0.0;
            for vi in (0..n_v).rev() {
                acc0 += pdf0_1ui[off + vi];
                let ber = (p0 * acc0 + p1 * cdf1_le[vi]).clamp(0.0, 0.5);
                // Match PrimeSim HSPICE open-eye BER contour floor (`1e-20`)
                berc_1ui[off + vi] = if ber <= 1e-20 { 0.0 } else { ber };
            }
        }

        // 3. Optional eye centering (`ALIGN_EYE = SYNC`): shift so peak vertical opening is at 0.5 UI
        let mut center_shift_bins = 0usize;
        if align_center && n_t_ui > 1 {
            let mut best_t = n_t_ui / 2;
            let mut best_open = 0usize;
            for ti in 0..n_t_ui {
                let open = Self::column_max_open_bins(&berc_1ui[ti * n_v..(ti + 1) * n_v], 1e-12);
                if open > best_open {
                    best_open = open;
                    best_t = ti;
                }
            }
            let target = n_t_ui / 2;
            center_shift_bins = (best_t + n_t_ui - target) % n_t_ui;
            if center_shift_bins > 0 {
                let mut shifted_pdf = vec![0.0_f64; n_t_ui * n_v];
                let mut shifted_berc = vec![0.0_f64; n_t_ui * n_v];
                for ti in 0..n_t_ui {
                    let src_t = (ti + center_shift_bins) % n_t_ui;
                    shifted_pdf[ti * n_v..(ti + 1) * n_v]
                        .copy_from_slice(&pdf_1ui[src_t * n_v..(src_t + 1) * n_v]);
                    shifted_berc[ti * n_v..(ti + 1) * n_v]
                        .copy_from_slice(&berc_1ui[src_t * n_v..(src_t + 1) * n_v]);
                }
                pdf_1ui = shifted_pdf;
                berc_1ui = shifted_berc;
            }
        }

        Self {
            port_num,
            ui,
            n_t_ui,
            n_v,
            v_min,
            v_max,
            pdf_1ui,
            berc_1ui,
            center_shift_bins,
        }
    }

    fn column_max_open_bins(col_berc: &[f64], tol: f64) -> usize {
        let mut best = 0usize;
        let mut cur = 0usize;
        for &b in col_berc {
            if b <= tol {
                cur += 1;
                if cur > best {
                    best = cur;
                }
            } else {
                cur = 0;
            }
        }
        best
    }

    /// Maximum vertical eye opening `Veye` (Volts) at the optimal sampling phase for BER threshold `tol`.
    pub fn measure_veye(&self, tol: f64) -> f64 {
        let mut best_bins = 0usize;
        for ti in 0..self.n_t_ui {
            let col = &self.berc_1ui[ti * self.n_v..(ti + 1) * self.n_v];
            let open = Self::column_max_open_bins(col, tol);
            if open > best_bins {
                best_bins = open;
            }
        }
        (best_bins as f64) * self.dv()
    }

    /// Maximum horizontal eye opening `Heye` (seconds) within 1 UI at the optimal voltage slice for BER threshold `tol`.
    pub fn measure_heye(&self, tol: f64) -> f64 {
        let mut best_bins = 0usize;
        for vi in 0..self.n_v {
            let mut cur = 0usize;
            let mut row_best = 0usize;
            for step in 0..(2 * self.n_t_ui) {
                let ti = step % self.n_t_ui;
                if self.berc_1ui[ti * self.n_v + vi] <= tol {
                    cur += 1;
                    if cur > row_best {
                        row_best = cur;
                    }
                } else {
                    cur = 0;
                }
            }
            best_bins = best_bins.max(row_best.min(self.n_t_ui));
        }
        (best_bins as f64) * self.dt()
    }

    /// Vertical eye opening profile `Veye(t)` at each phase bin `0..n_t_ui` (used for `.raw` summary waveform).
    pub fn veye_profile(&self, tol: f64) -> Vec<f64> {
        (0..self.n_t_ui)
            .map(|ti| {
                let col = &self.berc_1ui[ti * self.n_v..(ti + 1) * self.n_v];
                (Self::column_max_open_bins(col, tol) as f64) * self.dv()
            })
            .collect()
    }

    /// Format HSPICE-compatible `printSte/data_map_<port>` 4-column ASCII map (`t  v  pdf  log10_berc`) over 2 UI.
    pub fn format_data_map(&self) -> String {
        let mut out = String::with_capacity(self.n_t_ui * 2 * self.n_v * 40);
        let dt = self.dt();
        for vi in 0..self.n_v {
            let v = self.v_at(vi);
            for step in 0..(2 * self.n_t_ui) {
                let t = (step as f64) * dt;
                let ti = step % self.n_t_ui;
                let p = self.pdf_1ui[ti * self.n_v + vi];
                let b = self.berc_1ui[ti * self.n_v + vi];
                let log_b = if b > 1e-30 { b.log10() } else { -30.0 };
                let _ = writeln!(out, "{t:.6e} {v:.6e} {p:.6e} {log_b:.6e}");
            }
            out.push('\n');
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn statistical_and_bitstream_eye_metrics_agree_on_clean_nrz() {
        let ui = 100e-12;
        let n_t = 100;
        // Clean 1 V NRZ single-bit pulse of width 1 UI
        let mut pulse = vec![0.0_f64; 3 * n_t];
        for slot in &mut pulse[n_t..2 * n_t] {
            *slot = 1.0;
        }
        let eye_stat = EyeMap::from_statistical_pulses(
            1,
            &pulse,
            &[],
            0.5,
            ui,
            n_t,
            100,
            None,
            true,
            0.1,
            0.0,
        );
        let veye = eye_stat.measure_veye(1e-12);
        let heye = eye_stat.measure_heye(1e-12);
        assert!(veye > 0.90 && veye <= 1.02, "veye={veye}");
        assert!(
            (heye - 0.9 * ui).abs() < 3.0 * (ui / n_t as f64),
            "expected heye ~ 90 ps after 0.1 UI DJ, got {heye}"
        );

        // Bit-stream eye on alternating + PRBS-like clean NRZ waveform with same 0.1 UI DJ
        let mut wave = Vec::with_capacity(64 * n_t);
        for b in 0..64 {
            let v = if ((b * 7 + b / 3) & 1) == 1 { 1.0 } else { 0.0 };
            for _ in 0..n_t {
                wave.push(v);
            }
        }
        let eye_bs = EyeMap::from_bitstream(1, &wave, ui, n_t, 100, 2, true, 0.1, 0.0);
        let veye_bs = eye_bs.measure_veye(1e-12);
        let heye_bs = eye_bs.measure_heye(1e-12);
        assert!(veye_bs > 0.90 && veye_bs <= 1.02, "veye_bs={veye_bs}");
        assert!(
            (heye_bs - 0.9 * ui).abs() < 3.0 * (ui / n_t as f64),
            "expected heye_bs ~ 90 ps after 0.1 UI DJ, got {heye_bs}"
        );
    }
}
