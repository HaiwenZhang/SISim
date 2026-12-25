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
            method: IntegrationMethod::Trap,
            redefsub: false,
            post_binary: true,
            probe_only: false,
        }
    }
}

#[derive(Debug, Clone)]
pub struct TranAnalysis {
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

#[derive(Debug, Clone)]
pub struct StatEyeConfig {
    pub ui: Option<f64>,
    pub trf: Option<f64>,
    pub params: Vec<(String, String)>,
}

#[derive(Debug, Clone)]
pub enum Analysis {
    Op,
    Tran(TranAnalysis),
    StatEye(StatEyeConfig),
}
