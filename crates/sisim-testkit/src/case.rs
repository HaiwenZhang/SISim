// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use serde::Deserialize;

#[derive(Debug, Clone, Deserialize)]
pub struct CaseSpec {
    /// Netlist path relative to the `case.toml` directory.
    pub netlist: String,
    /// Expected outcome: `"pass"` (default) or `"error"`.
    #[serde(default = "default_expect")]
    pub expect: String,
    /// Optional expected diagnostic code (e.g. `"E0307"`) when `expect = "error"`.
    pub error_code: Option<String>,
    /// Backend to run (`"rust"` default or `"ngspice"`).
    #[serde(default = "default_backend")]
    pub backend: String,
    /// Optional description for test output.
    pub description: Option<String>,
    /// List of post-run verification checks.
    #[serde(default)]
    pub checks: Vec<CheckSpec>,
}

fn default_expect() -> String {
    "pass".to_string()
}

fn default_backend() -> String {
    "rust".to_string()
}

#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum CheckSpec {
    /// Verify DC / steady-state value of `probe` equals `expected` within `tol`.
    AnalyticDc {
        probe: String,
        expected: f64,
        tol: f64,
    },
    /// Verify RC response to a linear-ramp step from `v_init` to `v_final` over `[t_start, t_start + tr]`.
    AnalyticRcStep {
        probe: String,
        v_init: f64,
        v_final: f64,
        tau: f64,
        t_start: f64,
        #[serde(default)]
        tr: f64,
        tol: f64,
    },
    /// Verify RL inductor voltage response to a ramp-step `v_step` over `[t_start, t_start + tr]`.
    AnalyticRlStep {
        probe: String,
        v_step: f64,
        tau: f64,
        t_start: f64,
        #[serde(default)]
        tr: f64,
        tol: f64,
    },
    /// Verify series RLC capacitor voltage step response from 0 to `v_final` starting at `t_start`.
    AnalyticRlcStep {
        probe: String,
        v_final: f64,
        r: f64,
        l: f64,
        c: f64,
        t_start: f64,
        #[serde(default)]
        tr: f64,
        tol: f64,
    },
    /// Verify matched lossless T-line: `tx = 0.5*src(t)`, `rx = 0.5*src(t - td)`, and edge delay `td`.
    AnalyticTlineMatched {
        src_probe: String,
        tx_probe: String,
        rx_probe: String,
        td: f64,
        tol_v: f64,
        tol_t: f64,
    },
    /// Run both native Rust and reference ngspice backends and compare all probes at common timestamps.
    DualBackend { tol_v: f64 },
    /// Run native Rust on `fine_netlist` (relative to case dir) and verify convergence vs main `netlist`.
    StepHalving { fine_netlist: String, tol_v: f64 },
    /// Run native Rust on `other_netlist` and verify exact probe equivalence (e.g. LFSR == PAT).
    FileEquivalence { other_netlist: String, tol_v: f64 },
    /// Verify `col(diff) == col(pos) - col(neg)` at every accepted time point.
    DiffIdentity {
        pos: String,
        neg: String,
        diff: String,
        tol_v: f64,
    },
    /// Verify interpolated probe value at time `t` equals `expected` within `tol`.
    AtTime {
        probe: String,
        t: f64,
        expected: f64,
        tol: f64,
    },
    /// Verify probe stays within `[min, max]` across the entire simulation.
    Bounds { probe: String, min: f64, max: f64 },
    /// Verify probe crosses `threshold` (rising or falling) after `t_start` within `[t_expected - tol_t, t_expected + tol_t]`.
    EdgeTime {
        probe: String,
        threshold: f64,
        t_start: f64,
        rising: bool,
        t_expected: f64,
        tol_t: f64,
    },
    /// Verify probe achieves at least `min_swing` peak-to-peak amplitude (non-trivial switching).
    MinSwing { probe: String, min_swing: f64 },
    /// Write binary `.raw`, read back via `sisim_wave::read_raw_file`, and load in reference `ngspice -p -n`.
    NgspiceRawLoad,
    /// Verify running the netlist on a specific backend fails with `code` (e.g. PAT 'Z' on ngspice -> E0504).
    BackendError { backend: String, code: String },
}
