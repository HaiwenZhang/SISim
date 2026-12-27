// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntegrationMethod {
    Trap,
    Gear,
    BackwardEuler,
}

#[derive(Debug, Clone)]
pub struct Options {
    pub reltol: f64,
    pub vntol: f64,
    pub abstol: f64,
    pub gmin: f64,
    pub gshunt: f64,
    pub temp_c: f64,
    pub tnom_c: f64,
    pub method: IntegrationMethod,
    pub redefsub: bool,
    pub post_binary: bool,
    pub probe_only: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            reltol: 1e-3,
            vntol: 1e-6,
            abstol: 1e-12,
            gmin: 1e-12,
            gshunt: 0.0,
            temp_c: 25.0,
            tnom_c: 25.0,
            method: IntegrationMethod::Trap,
            redefsub: false,
            post_binary: true,
            probe_only: false,
        }
    }
}

#[derive(Debug, Clone)]
pub struct TranAnalysis {
    pub simstart: f64,
    /// (end time, maximum step) for each HSPICE interval.
    pub segments: Vec<(f64, f64)>,
    pub tstep: f64,
    pub tstop: f64,
    pub tstart: f64,
    pub tmax: Option<f64>,
    pub uic: bool,
}

impl TranAnalysis {
    pub fn effective_tmax(&self) -> f64 {
        match self.tmax {
            Some(tm) if tm > 0.0 => tm.min(self.tstep),
            _ => self.tstep,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AcSweepKind {
    Dec,
    Oct,
    Lin,
}

#[derive(Debug, Clone)]
pub struct LinConfig {
    pub sparcalc: bool,
    pub filename: Option<String>,
    pub format: String,
    pub gdcalc: bool,
    pub mixed_mode: bool,
}

impl Default for LinConfig {
    fn default() -> Self {
        Self {
            sparcalc: true,
            filename: None,
            format: "ri".to_string(),
            gdcalc: false,
            mixed_mode: false,
        }
    }
}

#[derive(Debug, Clone)]
pub struct AcAnalysis {
    pub sweep: AcSweepKind,
    pub npts: usize,
    pub fstart: f64,
    pub fstop: f64,
    pub lin: Option<LinConfig>,
}

impl AcAnalysis {
    pub fn frequencies(&self) -> Vec<f64> {
        let f0 = self.fstart.max(1e-9);
        let f1 = self.fstop.max(f0);
        let n = self.npts.max(1);
        match self.sweep {
            AcSweepKind::Lin => {
                if n == 1 || (f1 - f0).abs() <= 1e-30 {
                    vec![f0]
                } else {
                    (0..n)
                        .map(|k| f0 + (f1 - f0) * (k as f64 / (n - 1) as f64))
                        .collect()
                }
            }
            AcSweepKind::Dec => {
                let decades = (f1 / f0).log10().max(0.0);
                let total = (decades * n as f64).round().max(1.0) as usize;
                let mut freqs = Vec::with_capacity(total + 1);
                for k in 0..=total {
                    let f = f0 * 10.0_f64.powf(k as f64 / n as f64);
                    if f <= f1 * (1.0 + 1e-9) {
                        freqs.push(f.min(f1));
                    }
                }
                if freqs
                    .last()
                    .map(|&x| (x - f1).abs() > 1e-6 * f1)
                    .unwrap_or(true)
                {
                    freqs.push(f1);
                }
                freqs
            }
            AcSweepKind::Oct => {
                let octaves = (f1 / f0).log2().max(0.0);
                let total = (octaves * n as f64).round().max(1.0) as usize;
                let mut freqs = Vec::with_capacity(total + 1);
                for k in 0..=total {
                    let f = f0 * 2.0_f64.powf(k as f64 / n as f64);
                    if f <= f1 * (1.0 + 1e-9) {
                        freqs.push(f.min(f1));
                    }
                }
                if freqs
                    .last()
                    .map(|&x| (x - f1).abs() > 1e-6 * f1)
                    .unwrap_or(true)
                {
                    freqs.push(f1);
                }
                freqs
            }
        }
    }
}

#[derive(Debug, Clone)]
pub struct StatEyeConfig {
    pub ui: Option<f64>,
    pub trf: Option<f64>,
    pub params: Vec<(String, String)>,
}

#[derive(Debug, Clone)]
pub struct DcAnalysis {
    pub source: String,
    pub start: f64,
    pub stop: f64,
    pub step: f64,
    pub points: usize,
}

impl DcAnalysis {
    pub fn value(&self, i: usize) -> f64 {
        let v = self.step.mul_add(i as f64, self.start);
        // Snap a reachable endpoint without adding an extra partial step.
        if i + 1 == self.points
            && i > 0
            && (v - self.stop).abs() <= 8.0 * f64::EPSILON * self.start.abs().max(self.stop.abs())
        {
            self.stop
        } else {
            v
        }
    }
}

#[derive(Debug, Clone)]
pub enum Analysis {
    Dc(DcAnalysis),
    Op,
    Tran(TranAnalysis),
    Ac(AcAnalysis),
    StatEye(StatEyeConfig),
}
