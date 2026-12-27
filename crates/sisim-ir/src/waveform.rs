// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WaveSample {
    pub value: f64,
    pub high_z: bool,
}

impl WaveSample {
    pub const fn voltage(value: f64) -> Self {
        Self {
            value,
            high_z: false,
        }
    }

    pub const fn high_z(last_value: f64) -> Self {
        Self {
            value: last_value,
            high_z: true,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PatSymbol {
    Zero,
    One,
    Mid,
    HighZ,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RepeatCount {
    Infinite,
    /// `0` = single-shot (no repeat); `k > 0` = repeat slice `k` additional times.
    Times(u64),
}

#[derive(Debug, Clone)]
pub struct LfsrWave {
    pub vlow: f64,
    pub vhigh: f64,
    pub td: f64,
    pub tr: f64,
    pub tf: f64,
    pub rate: f64,
    pub seed: u64,
    pub taps: Vec<u32>,
    pub order: u32,
    pub rout: f64,
    /// Precomputed bit sequence for one maximal period (or bounded cache for very large orders).
    period_bits: Vec<u8>,
}

impl LfsrWave {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        vlow: f64,
        vhigh: f64,
        td: f64,
        tr: f64,
        tf: f64,
        rate: f64,
        seed: u64,
        taps: Vec<u32>,
        rout: f64,
    ) -> Result<Self, String> {
        if rate <= 0.0 || !rate.is_finite() {
            return Err("LFSR rate must be positive".into());
        }
        if taps.is_empty() {
            return Err("LFSR taps cannot be empty".into());
        }
        let order = *taps.iter().max().unwrap();
        if order == 0 || order > 63 {
            return Err(format!("LFSR order {order} out of range 1..=63"));
        }
        for &t in &taps {
            if t == 0 || t > order {
                return Err(format!("LFSR tap {t} out of range 1..={order}"));
            }
        }
        let mask = (1u64 << order) - 1;
        let init = seed & mask;
        if init == 0 {
            return Err("LFSR seed must be non-zero within register width".into());
        }

        // Precompute period bits (cap at 131_072 for large-order LFSRs; PRBS7 = 127, PRBS15 = 32767).
        // PrimeSim HSPICE LFSR recurrence: Fibonacci right-shift with 1-based tap `t` reading
        // bit `order - t`, output = LSB (`reg & 1`), feedback entering MSB (`order - 1`).
        let max_len = ((1u64 << order.min(17)) - 1) as usize;
        let mut reg = init;
        let mut bits = Vec::with_capacity(max_len);
        loop {
            bits.push((reg & 1) as u8);
            let mut fb = 0u64;
            for &t in &taps {
                fb ^= (reg >> (order - t)) & 1;
            }
            reg = (reg >> 1) | (fb << (order - 1));
            if reg == init || bits.len() >= max_len {
                break;
            }
        }

        Ok(Self {
            vlow,
            vhigh,
            td,
            tr: tr.max(0.0),
            tf: tf.max(0.0),
            rate,
            seed: init,
            taps,
            order,
            rout: rout.max(0.0),
            period_bits: bits,
        })
    }

    pub fn period_len(&self) -> usize {
        self.period_bits.len()
    }

    pub fn period_bits(&self) -> &[u8] {
        &self.period_bits
    }

    pub fn bit_period(&self) -> f64 {
        1.0 / self.rate
    }

    pub fn bit_at(&self, index: u64) -> u8 {
        let len = self.period_bits.len() as u64;
        self.period_bits[(index % len) as usize]
    }

    pub fn level_for_bit(&self, b: u8) -> f64 {
        if b != 0 { self.vhigh } else { self.vlow }
    }

    pub fn eval(&self, t: f64) -> WaveSample {
        let ui = self.bit_period();
        if t <= self.td {
            return WaveSample::voltage(self.level_for_bit(self.bit_at(0)));
        }
        // PrimeSim HSPICE LFSR transition `k >= 1` (bit k-1 -> bit k) ramps over
        // `[td + k*ui - ramp, td + k*ui]`. Since `ramp <= ui`, it lies strictly inside
        // interval `m = k - 1`: `[td + m*ui, td + (m+1)*ui)`.
        let rel = t - self.td;
        let m = (rel / ui).floor() as u64;
        let v_cur = self.level_for_bit(self.bit_at(m));
        let v_next = self.level_for_bit(self.bit_at(m + 1));
        if (v_next - v_cur).abs() == 0.0 {
            return WaveSample::voltage(v_cur);
        }
        let ramp = if v_next > v_cur { self.tr } else { self.tf }.min(ui);
        let t_next = self.td + ((m + 1) as f64) * ui;
        let t_start = (t_next - ramp).max(0.0);
        if ramp <= 0.0 || t <= t_start {
            WaveSample::voltage(v_cur)
        } else {
            let span = t_next - t_start;
            if span <= 0.0 {
                WaveSample::voltage(v_next)
            } else {
                WaveSample::voltage(v_cur + (v_next - v_cur) * ((t - t_start) / span))
            }
        }
    }

    pub fn collect_breakpoints(&self, t0: f64, t1: f64, out: &mut Vec<f64>) {
        if t1 < self.td {
            return;
        }
        let ui = self.bit_period();
        let k_start = if t0 <= self.td {
            1u64
        } else {
            ((t0 - self.td) / ui).floor().max(1.0) as u64
        };
        let k_end = (((t1 - self.td) / ui).ceil().max(0.0) as u64) + 2;
        for k in k_start..=k_end {
            let b_prev = self.bit_at(k - 1);
            let b_cur = self.bit_at(k);
            if b_prev != b_cur {
                let t_end = self.td + (k as f64) * ui;
                let ramp = if self.level_for_bit(b_cur) > self.level_for_bit(b_prev) {
                    self.tr
                } else {
                    self.tf
                }
                .min(ui);
                let t_start = (t_end - ramp).max(0.0);
                if t_start >= t0 && t_start <= t1 {
                    out.push(t_start);
                }
                if ramp > 0.0 && t_end >= t0 && t_end <= t1 {
                    out.push(t_end);
                }
            }
        }
    }

    pub fn to_pwl(&self, t_stop: f64) -> Vec<(f64, f64)> {
        let ui = self.bit_period();
        let mut pts = Vec::new();
        let v0 = self.level_for_bit(self.bit_at(0));
        pts.push((0.0, v0));
        if t_stop <= self.td {
            if t_stop > 0.0 {
                pts.push((t_stop, v0));
            }
            return pts;
        }
        let k_max = (((t_stop - self.td) / ui).ceil().max(0.0) as u64) + 2;
        for k in 1..=k_max {
            let b_prev = self.bit_at(k - 1);
            let b_cur = self.bit_at(k);
            if b_prev == b_cur {
                continue;
            }
            let v_prev = self.level_for_bit(b_prev);
            let v_cur = self.level_for_bit(b_cur);
            let ramp = if v_cur > v_prev { self.tr } else { self.tf }.min(ui);
            let t_end = self.td + (k as f64) * ui;
            let t_start = (t_end - ramp).max(0.0);
            if t_start > t_stop {
                break;
            }
            if pts.last().map(|p| p.0).unwrap_or(-1.0) < t_start {
                pts.push((t_start, v_prev));
            }
            if ramp > 0.0 {
                if t_end <= t_stop {
                    pts.push((t_end, v_cur));
                } else {
                    pts.push((t_stop, self.eval(t_stop).value));
                    break;
                }
            } else {
                // Near-instant step for ngspice PWL
                let t_step = (t_start + 1e-15).min(t_stop);
                pts.push((t_step, v_cur));
            }
        }
        let last_t = pts.last().map(|p| p.0).unwrap_or(0.0);
        if last_t < t_stop {
            pts.push((t_stop, self.eval(t_stop).value));
        }
        pts
    }
}

#[derive(Debug, Clone)]
pub struct PatWave {
    pub vhi: f64,
    pub vlo: f64,
    pub td: f64,
    pub tr: f64,
    pub tf: f64,
    pub tsample: f64,
    pub symbols: Vec<PatSymbol>,
    pub repeat: RepeatCount,
    /// 0-based index corresponding to HSPICE 1-based `RB`.
    pub rb_zero_based: usize,
}

impl PatWave {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        vhi: f64,
        vlo: f64,
        td: f64,
        tr: f64,
        tf: f64,
        tsample: f64,
        symbols: Vec<PatSymbol>,
        repeat: RepeatCount,
        rb_1based: usize,
    ) -> Result<Self, String> {
        if tsample <= 0.0 || !tsample.is_finite() {
            return Err("PAT bit period (tsample) must be positive".into());
        }
        if symbols.is_empty() {
            return Err("PAT bit sequence cannot be empty".into());
        }
        if rb_1based < 1 || rb_1based > symbols.len() {
            return Err(format!(
                "PAT RB={rb_1based} out of range 1..={}",
                symbols.len()
            ));
        }
        Ok(Self {
            vhi,
            vlo,
            td,
            tr: tr.max(0.0),
            tf: tf.max(0.0),
            tsample,
            symbols,
            repeat,
            rb_zero_based: rb_1based - 1,
        })
    }

    pub fn has_high_z(&self) -> bool {
        self.symbols.contains(&PatSymbol::HighZ)
    }

    pub fn symbol_at(&self, index: u64) -> PatSymbol {
        let n = self.symbols.len() as u64;
        if index < n {
            return self.symbols[index as usize];
        }
        let rb = self.rb_zero_based as u64;
        let rep_len = n - rb;
        match self.repeat {
            RepeatCount::Infinite => {
                let offset = (index - n) % rep_len;
                self.symbols[(rb + offset) as usize]
            }
            RepeatCount::Times(0) => *self.symbols.last().unwrap(),
            RepeatCount::Times(k) => {
                let total_extra = k.saturating_mul(rep_len);
                if index - n < total_extra {
                    let offset = (index - n) % rep_len;
                    self.symbols[(rb + offset) as usize]
                } else {
                    *self.symbols.last().unwrap()
                }
            }
        }
    }

    pub fn voltage_for_symbol(&self, sym: PatSymbol) -> Option<f64> {
        match sym {
            PatSymbol::Zero => Some(self.vlo),
            PatSymbol::One => Some(self.vhi),
            PatSymbol::Mid => Some(0.5 * (self.vhi + self.vlo)),
            PatSymbol::HighZ => None,
        }
    }

    pub fn eval(&self, t: f64) -> WaveSample {
        let ui = self.tsample;
        // PrimeSim HSPICE PAT transition `k >= 1` is centered at `t_k = td + k * ui`,
        // ramping over `[t_k - ramp/2, t_k + ramp/2]` for driven-to-driven transitions.
        let u = (t - self.td) / ui;
        if u >= 0.5 {
            let k = u.round() as u64;
            let s_prev = self.symbol_at(k - 1);
            let s_cur = self.symbol_at(k);
            if s_prev != s_cur
                && let (Some(vp), Some(vc)) = (
                    self.voltage_for_symbol(s_prev),
                    self.voltage_for_symbol(s_cur),
                )
                && (vc - vp).abs() > 0.0
            {
                let ramp = if vc > vp { self.tr } else { self.tf }.min(ui);
                if ramp > 0.0 {
                    let t_k = self.td + (k as f64) * ui;
                    let t_start = (t_k - 0.5 * ramp).max(0.0);
                    let t_end = t_k + 0.5 * ramp;
                    let span = t_end - t_start;
                    if t >= t_start && t <= t_end && span > 0.0 {
                        return WaveSample::voltage(vp + (vc - vp) * ((t - t_start) / span));
                    }
                }
            }
        }
        let idx = if t < self.td {
            0u64
        } else {
            ((t - self.td) / ui).floor() as u64
        };
        match self.voltage_for_symbol(self.symbol_at(idx)) {
            Some(v) => WaveSample::voltage(v),
            None => WaveSample::high_z(0.5 * (self.vhi + self.vlo)),
        }
    }

    pub fn collect_breakpoints(&self, t0: f64, t1: f64, out: &mut Vec<f64>) {
        let ui = self.tsample;
        let max_half = 0.5 * self.tr.max(self.tf).min(ui);
        if t1 < (self.td + ui - max_half).max(0.0) {
            return;
        }
        let k_start = if t0 <= self.td {
            1u64
        } else {
            ((t0 - self.td) / ui).floor().max(1.0) as u64
        };
        let k_end = (((t1 - self.td) / ui).ceil().max(0.0) as u64) + 2;
        for k in k_start..=k_end {
            let s_prev = self.symbol_at(k - 1);
            let s_cur = self.symbol_at(k);
            if s_prev != s_cur {
                let t_k = self.td + (k as f64) * ui;
                if let (Some(vp), Some(vc)) = (
                    self.voltage_for_symbol(s_prev),
                    self.voltage_for_symbol(s_cur),
                ) {
                    let ramp = if vc > vp { self.tr } else { self.tf }.min(ui);
                    if ramp > 0.0 {
                        let t_start = (t_k - 0.5 * ramp).max(0.0);
                        let t_end = t_k + 0.5 * ramp;
                        if t_start >= t0 && t_start <= t1 {
                            out.push(t_start);
                        }
                        if t_end >= t0 && t_end <= t1 {
                            out.push(t_end);
                        }
                    } else if t_k >= t0 && t_k <= t1 {
                        out.push(t_k);
                    }
                } else if t_k >= t0 && t_k <= t1 {
                    out.push(t_k);
                }
            }
        }
    }

    pub fn to_pwl(&self, t_stop: f64) -> Result<Vec<(f64, f64)>, String> {
        if self.has_high_z() {
            return Err(
                "PAT waveform contains High-Z ('Z') state which cannot be lowered to PWL".into(),
            );
        }
        let ui = self.tsample;
        let mut pts = Vec::new();
        let v0 = self.voltage_for_symbol(self.symbol_at(0)).unwrap();
        pts.push((0.0, v0));
        let k_max = (((t_stop - self.td) / ui).ceil().max(0.0) as u64) + 2;
        for k in 1..=k_max {
            let s_prev = self.symbol_at(k - 1);
            let s_cur = self.symbol_at(k);
            if s_prev == s_cur {
                continue;
            }
            let v_prev = self.voltage_for_symbol(s_prev).unwrap();
            let v_cur = self.voltage_for_symbol(s_cur).unwrap();
            let ramp = if v_cur > v_prev { self.tr } else { self.tf }.min(ui);
            let t_k = self.td + (k as f64) * ui;
            let t_start = (t_k - 0.5 * ramp).max(0.0);
            let t_end = t_k + 0.5 * ramp;
            if t_start > t_stop {
                break;
            }
            if pts.last().map(|p| p.0).unwrap_or(-1.0) < t_start {
                pts.push((t_start, v_prev));
            }
            if ramp > 0.0 {
                if t_end <= t_stop {
                    pts.push((t_end, v_cur));
                } else {
                    pts.push((t_stop, self.eval(t_stop).value));
                    break;
                }
            } else {
                let t_step = (t_k + 1e-15).min(t_stop);
                pts.push((t_step, v_cur));
            }
        }
        let last_t = pts.last().map(|p| p.0).unwrap_or(0.0);
        if last_t < t_stop {
            pts.push((t_stop, self.eval(t_stop).value));
        }
        Ok(pts)
    }
}

#[derive(Debug, Clone)]
pub enum Waveform {
    Timed {
        wave: Box<Waveform>,
        repeat: Option<(f64, f64)>,
        stop: Option<f64>,
        hold: f64,
    },
    Dc(f64),
    Pulse {
        v1: f64,
        v2: f64,
        td: f64,
        tr: f64,
        tf: f64,
        pw: f64,
        per: f64,
    },
    Pwl(Vec<(f64, f64)>),
    Sin {
        vo: f64,
        va: f64,
        freq: f64,
        td: f64,
        theta: f64,
        phi_deg: f64,
    },
    Exp {
        v1: f64,
        v2: f64,
        td1: f64,
        tau1: f64,
        td2: f64,
        tau2: f64,
    },
    Lfsr(LfsrWave),
    Pat(PatWave),
}

impl Waveform {
    pub fn dc_value(&self) -> f64 {
        self.eval(0.0).value
    }

    pub fn eval(&self, t: f64) -> WaveSample {
        match self {
            Waveform::Timed {
                wave,
                repeat,
                stop,
                hold,
            } => {
                if stop.is_some_and(|end| t >= end) {
                    return WaveSample::voltage(*hold);
                }
                let x = match repeat {
                    Some((from, period)) if t >= from + period => {
                        from + (t - from).rem_euclid(*period)
                    }
                    _ => t,
                };
                wave.eval(x)
            }
            Waveform::Dc(v) => WaveSample::voltage(*v),
            Waveform::Pulse {
                v1,
                v2,
                td,
                tr,
                tf,
                pw,
                per,
            } => {
                if t <= *td {
                    return WaveSample::voltage(*v1);
                }
                let mut rel = t - td;
                if *per > 0.0 {
                    rel %= per;
                }
                let tr = tr.max(0.0);
                let tf = tf.max(0.0);
                let pw = pw.max(0.0);
                if rel < tr {
                    WaveSample::voltage(v1 + (v2 - v1) * (rel / tr))
                } else if rel < tr + pw {
                    WaveSample::voltage(*v2)
                } else if rel < tr + pw + tf {
                    WaveSample::voltage(v2 + (v1 - v2) * ((rel - tr - pw) / tf))
                } else {
                    WaveSample::voltage(*v1)
                }
            }
            Waveform::Pwl(pts) => {
                if pts.is_empty() {
                    return WaveSample::voltage(0.0);
                }
                if t <= pts[0].0 {
                    return WaveSample::voltage(pts[0].1);
                }
                let last = *pts.last().unwrap();
                if t >= last.0 {
                    return WaveSample::voltage(last.1);
                }
                let idx = pts.partition_point(|p| p.0 < t);
                let (t0, v0) = pts[idx - 1];
                let (t1, v1) = pts[idx];
                if (t1 - t0).abs() == 0.0 {
                    WaveSample::voltage(v1)
                } else {
                    WaveSample::voltage(v0 + (v1 - v0) * ((t - t0) / (t1 - t0)))
                }
            }
            Waveform::Sin {
                vo,
                va,
                freq,
                td,
                theta,
                phi_deg,
            } => {
                let phi = phi_deg.to_radians();
                if t <= *td {
                    WaveSample::voltage(vo + va * phi.sin())
                } else {
                    let dt = t - td;
                    WaveSample::voltage(
                        vo + va
                            * (-theta * dt).exp()
                            * (2.0 * std::f64::consts::PI * freq * dt + phi).sin(),
                    )
                }
            }
            Waveform::Exp {
                v1,
                v2,
                td1,
                tau1,
                td2,
                tau2,
            } => {
                if t <= *td1 {
                    WaveSample::voltage(*v1)
                } else if t <= *td2 {
                    WaveSample::voltage(v1 + (v2 - v1) * (1.0 - (-(t - td1) / tau1).exp()))
                } else {
                    WaveSample::voltage(
                        v1 + (v2 - v1) * (1.0 - (-(t - td1) / tau1).exp())
                            + (v1 - v2) * (1.0 - (-(t - td2) / tau2).exp()),
                    )
                }
            }
            Waveform::Lfsr(l) => l.eval(t),
            Waveform::Pat(p) => p.eval(t),
        }
    }

    pub fn collect_breakpoints(&self, t0: f64, t1: f64, out: &mut Vec<f64>) {
        match self {
            Waveform::Timed {
                wave, repeat, stop, ..
            } => {
                let end = stop.unwrap_or(t1).min(t1);
                if let Some(s) = stop
                    && *s >= t0
                    && *s <= t1
                {
                    out.push(*s);
                }
                if let Some((from, period)) = repeat {
                    let mut pts = Vec::new();
                    wave.collect_breakpoints(0., from + period, &mut pts);
                    for t in pts {
                        if t >= t0 && t <= end {
                            out.push(t);
                        }
                        if t >= *from && end > t {
                            let first = ((t0 - t) / period).ceil().max(1.) as usize;
                            for k in first..=((end - t) / period).floor() as usize {
                                out.push(t + k as f64 * period);
                            }
                        }
                    }
                } else {
                    wave.collect_breakpoints(t0, end, out);
                }
            }
            Waveform::Sin { td, .. } => {
                if *td >= t0 && *td <= t1 {
                    out.push(*td);
                }
            }
            Waveform::Dc(_) => {}
            Waveform::Pulse {
                td,
                tr,
                tf,
                pw,
                per,
                ..
            } => {
                if t1 < *td {
                    return;
                }
                let tr = tr.max(0.0);
                let tf = tf.max(0.0);
                let pw = pw.max(0.0);
                let period = if *per > 0.0 { *per } else { f64::INFINITY };
                let k_start = if period.is_finite() && t0 > *td {
                    ((t0 - td) / period).floor() as u64
                } else {
                    0
                };
                let mut k = k_start;
                loop {
                    let base = td + (k as f64) * if period.is_finite() { period } else { 0.0 };
                    if base > t1 {
                        break;
                    }
                    for &pt in &[base, base + tr, base + tr + pw, base + tr + pw + tf] {
                        if pt >= t0 && pt <= t1 {
                            out.push(pt);
                        }
                    }
                    if !period.is_finite() {
                        break;
                    }
                    k += 1;
                }
            }
            Waveform::Pwl(pts) => {
                for &(t, _) in pts {
                    if t >= t0 && t <= t1 {
                        out.push(t);
                    }
                }
            }
            Waveform::Exp { td1, td2, .. } => {
                if *td1 >= t0 && *td1 <= t1 {
                    out.push(*td1);
                }
                if *td2 >= t0 && *td2 <= t1 {
                    out.push(*td2);
                }
            }
            Waveform::Lfsr(l) => l.collect_breakpoints(t0, t1, out),
            Waveform::Pat(p) => p.collect_breakpoints(t0, t1, out),
        }
    }

    pub fn rout(&self) -> f64 {
        match self {
            Waveform::Lfsr(l) => l.rout,
            _ => 0.0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prbs7_period_and_seed_lsb() {
        // Verified against PrimeSim HSPICE X-2025.06 PinToPinSim.ic0
        let l1 =
            LfsrWave::new(0.0, 1.0, 1e-9, 100e-12, 100e-12, 1e9, 127, vec![7, 6], 0.0).unwrap();
        assert_eq!(l1.period_len(), 127);
        assert_eq!(l1.bit_at(0), 1);

        let l_seed33 =
            LfsrWave::new(0.0, 1.0, 1e-9, 18e-12, 18e-12, 5.5e9, 33, vec![7, 6], 0.0).unwrap();
        assert_eq!(l_seed33.bit_at(0), 1); // 33 is odd -> 1.0 in ic0
        let l_seed88 =
            LfsrWave::new(0.0, 1.0, 1e-9, 18e-12, 18e-12, 5.5e9, 88, vec![7, 6], 0.0).unwrap();
        assert_eq!(l_seed88.bit_at(0), 0); // 88 is even -> 0.0 in ic0

        // Verified against PrimeSim HSPICE X-2025.06 .tr0 for taps=[7,4], seed=34
        let l_74 =
            LfsrWave::new(0.0, 1.0, 0.5e-9, 10e-12, 10e-12, 5e9, 34, vec![7, 4], 0.0).unwrap();
        let first16: Vec<u8> = (0..16).map(|k| l_74.bit_at(k)).collect();
        assert_eq!(
            first16,
            vec![0, 1, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 1, 0, 1]
        );

        // Under HSPICE semantics: LFSR ramps over [td + k*ui - tr, td + k*ui] while
        // PAT ramps over [td_pat + k*ui - tr/2, td_pat + k*ui + tr/2], so td_pat = td - tr/2
        // produces the exact identical waveform to LFSR.
        let syms: Vec<PatSymbol> = l1
            .period_bits()
            .iter()
            .map(|&b| {
                if b != 0 {
                    PatSymbol::One
                } else {
                    PatSymbol::Zero
                }
            })
            .collect();
        let pat = PatWave::new(
            1.0,
            0.0,
            0.95e-9,
            100e-12,
            100e-12,
            1e-9,
            syms,
            RepeatCount::Infinite,
            1,
        )
        .unwrap();
        for i in 0..500 {
            let t = i as f64 * 0.23e-9;
            assert!(
                (l1.eval(t).value - pat.eval(t).value).abs() < 1e-12,
                "mismatch at t={t}: lfsr={} pat={}",
                l1.eval(t).value,
                pat.eval(t).value
            );
        }
    }

    #[test]
    fn pat_repeat_and_single_shot() {
        let syms = vec![
            PatSymbol::Zero,
            PatSymbol::Zero,
            PatSymbol::One,
            PatSymbol::One,
        ];
        let cyclic = PatWave::new(
            1.0,
            0.0,
            1e-9,
            100e-12,
            100e-12,
            1e-9,
            syms.clone(),
            RepeatCount::Infinite,
            1,
        )
        .unwrap();
        assert_eq!(cyclic.symbol_at(3), PatSymbol::One);
        assert_eq!(cyclic.symbol_at(4), PatSymbol::Zero); // 4th -> 5th bit falling edge centered at 5.0ns
        assert!((cyclic.eval(5.0e-9).value - 0.5).abs() < 1e-12);

        let single = PatWave::new(
            1.0,
            0.0,
            1e-9,
            100e-12,
            100e-12,
            1e-9,
            syms,
            RepeatCount::Times(0),
            1,
        )
        .unwrap();
        assert_eq!(single.symbol_at(4), PatSymbol::One); // no wrap
        assert_eq!(single.eval(5.5e-9).value, 1.0);
    }
}
