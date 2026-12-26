// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::HashSet;

use sisim_ibis::{EnablePolarity, IbisModel, Polarity, SubmodelMode};
use sisim_ir::{IbisBufferDev, IbisBufferKind, NodeId};
use sisim_linalg::TripletBuilder;

/// Piecewise-linear I-V lookup table with passive linear extrapolation.
#[derive(Debug, Clone, Default)]
struct PwlIv {
    /// Sorted `(v, i)` points.
    pts: Vec<(f64, f64)>,
    /// `true` for Pulldown / GND Clamp (dI/dV >= 0), `false` for Pullup / POWER Clamp (dI/dV <= 0).
    increasing: bool,
}

impl PwlIv {
    fn new(pts: Vec<(f64, f64)>, increasing: bool) -> Self {
        Self { pts, increasing }
    }

    fn is_empty(&self) -> bool {
        self.pts.is_empty()
    }

    /// Evaluate `(current, dI/dV_table)` at table voltage `v`.
    /// Note: for `increasing == false` (Pullup/POWER Clamp), `dI/dV_table <= 0`,
    /// so `dI/dV_pad = -dI/dV_table >= 0`!
    fn eval(&self, v: f64) -> (f64, f64) {
        if self.pts.is_empty() {
            return (0.0, 0.0);
        }
        if self.pts.len() == 1 {
            return (self.pts[0].1, 0.0);
        }
        let n = self.pts.len();
        let (v0, i0, v1, i1) = if v <= self.pts[0].0 {
            (self.pts[0].0, self.pts[0].1, self.pts[1].0, self.pts[1].1)
        } else if v >= self.pts[n - 1].0 {
            (
                self.pts[n - 2].0,
                self.pts[n - 2].1,
                self.pts[n - 1].0,
                self.pts[n - 1].1,
            )
        } else {
            let idx = self.pts.partition_point(|&(pv, _)| pv < v).clamp(1, n - 1);
            (
                self.pts[idx - 1].0,
                self.pts[idx - 1].1,
                self.pts[idx].0,
                self.pts[idx].1,
            )
        };
        let dv = v1 - v0;
        let raw_slope = if dv.abs() > 1e-18 {
            (i1 - i0) / dv
        } else {
            0.0
        };
        let i_val = if v <= self.pts[0].0 {
            // Extrapolate with passive-clamped slope below lower endpoint
            let s = if self.increasing {
                raw_slope.max(0.0)
            } else {
                raw_slope.min(0.0)
            };
            self.pts[0].1 + s * (v - self.pts[0].0)
        } else if v >= self.pts[n - 1].0 {
            let s = if self.increasing {
                raw_slope.max(0.0)
            } else {
                raw_slope.min(0.0)
            };
            self.pts[n - 1].1 + s * (v - self.pts[n - 1].0)
        } else {
            i0 + raw_slope * (v - v0)
        };

        // Clamp Jacobian slope sign to preserve NR stability on mildly non-monotonic vendor I-V tables
        let jac_slope = if self.increasing {
            raw_slope.max(1e-12)
        } else {
            raw_slope.min(-1e-12)
        };
        (i_val, jac_slope)
    }
}

/// Time-varying switching coefficients `(t, Ku(t), Kd(t))`.
#[derive(Debug, Clone)]
struct SwitchTable {
    pts: Vec<(f64, f64, f64)>,
}

impl SwitchTable {
    fn eval(&self, tau: f64) -> (f64, f64) {
        if self.pts.is_empty() {
            return (1.0, 0.0);
        }
        if tau <= self.pts[0].0 {
            return (self.pts[0].1, self.pts[0].2);
        }
        let last = *self.pts.last().unwrap();
        if tau >= last.0 {
            return (last.1, last.2);
        }
        let idx = self.pts.partition_point(|&(t, _, _)| t < tau);
        let (t0, ku0, kd0) = self.pts[idx - 1];
        let (t1, ku1, kd1) = self.pts[idx];
        let a = if (t1 - t0).abs() > 1e-30 {
            (tau - t0) / (t1 - t0)
        } else {
            1.0
        };
        (ku0 + a * (ku1 - ku0), kd0 + a * (kd1 - kd0))
    }

    fn t_end(&self) -> f64 {
        self.pts.last().map(|p| p.0).unwrap_or(0.0)
    }

    /// Shift the switching table left by `dly` and trim flat trailing tail at `active_end`.
    /// Returns `(applied_dly, trimmed_table)`.
    fn trim_window(&self, dly: f64, active_end: Option<f64>, rising: bool) -> (f64, SwitchTable) {
        let raw_end = self.t_end();
        if self.pts.len() < 2 || raw_end <= 1e-15 {
            return (0.0, self.clone());
        }
        let applied_dly = if dly > 1e-15 && dly < raw_end - 1e-13 {
            dly
        } else {
            0.0
        };
        let t_cut = active_end
            .unwrap_or(raw_end)
            .clamp(applied_dly + 2e-12, raw_end);
        let (ku0, kd0) = self.eval(applied_dly);
        let (ku_end, kd_end) = if rising { (1.0, 0.0) } else { (0.0, 1.0) };
        let mut trimmed = Vec::with_capacity(self.pts.len());
        trimmed.push((0.0, ku0, kd0));
        for &(t, ku, kd) in &self.pts {
            if t > applied_dly + 1e-15 && t < t_cut - 1e-15 {
                trimmed.push((t - applied_dly, ku, kd));
            }
        }
        trimmed.push((t_cut - applied_dly, ku_end, kd_end));
        (applied_dly, SwitchTable { pts: trimmed })
    }
}

/// Compute PrimeSim HSPICE default initial non-switching V-T lead-in delay (`rm_dly_rwf/fwf=default`):
/// for each V-T waveform, find the first time where `|V(t) - V(0)| > 0.2% * |V(end) - V(0)|`,
/// then select the minimum delay across all waveforms in `wfs`.
fn compute_vt_initial_delay(wfs: &[sisim_ibis::VtWaveform], corner: sisim_ibis::Corner) -> f64 {
    if wfs.is_empty() {
        return 0.0;
    }
    let mut min_dly = f64::INFINITY;
    let mut found = false;
    for wf in wfs {
        let pts = wf.corner_pairs(corner);
        if pts.len() < 2 {
            continue;
        }
        let v0 = pts[0].1;
        let v_end = pts.last().unwrap().1;
        let swing = (v_end - v0).abs();
        if swing <= 1e-9 {
            continue;
        }
        let thresh = 0.002 * swing;
        let mut dly = 0.0_f64;
        for i in 1..pts.len() {
            let dv_cur = (pts[i].1 - v0).abs();
            if dv_cur > thresh {
                let dv_prev = (pts[i - 1].1 - v0).abs();
                let dt = pts[i].0 - pts[i - 1].0;
                let frac = if dv_cur > dv_prev && dt > 0.0 {
                    ((thresh - dv_prev) / (dv_cur - dv_prev)).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                dly = (pts[i - 1].0 + frac * dt).max(0.0);
                break;
            }
        }
        min_dly = min_dly.min(dly);
        found = true;
    }
    if found && min_dly.is_finite() {
        min_dly
    } else {
        0.0
    }
}

/// Compute PrimeSim HSPICE default trailing V-T flat-tail cutoff (`rm_tail_rwf/fwf=default`):
/// for each V-T waveform, find the last time where `|V(t) - V(end)| > 0.2% * |V(end) - V(0)|`,
/// advance one sample to include settling, and select the maximum across all waveforms in `wfs`.
fn compute_vt_active_end(
    wfs: &[sisim_ibis::VtWaveform],
    corner: sisim_ibis::Corner,
) -> Option<f64> {
    if wfs.is_empty() {
        return None;
    }
    let mut max_settle = 0.0_f64;
    let mut found = false;
    for wf in wfs {
        let pts = wf.corner_pairs(corner);
        if pts.len() < 2 {
            continue;
        }
        let v0 = pts[0].1;
        let v_end = pts.last().unwrap().1;
        let swing = (v_end - v0).abs();
        if swing <= 1e-9 {
            continue;
        }
        let thresh = 0.002 * swing;
        let last_idx = pts.iter().rposition(|&(_, v)| (v - v_end).abs() > thresh);
        let t_settle = match last_idx {
            Some(i) => pts[(i + 1).min(pts.len() - 1)].0,
            None => pts.last().unwrap().0,
        };
        max_settle = max_settle.max(t_settle);
        found = true;
    }
    if found { Some(max_settle) } else { None }
}

fn interp_vt(pts: &[(f64, f64)], t: f64) -> (f64, f64) {
    if pts.is_empty() {
        return (0.0, 0.0);
    }
    if t < pts[0].0 {
        return (pts[0].1, 0.0);
    }
    if t == pts[0].0 {
        if pts.len() >= 2 {
            let dt = pts[1].0 - pts[0].0;
            if dt > 1e-30 {
                return (pts[0].1, (pts[1].1 - pts[0].1) / dt);
            }
        }
        return (pts[0].1, 0.0);
    }
    let last = *pts.last().unwrap();
    if t >= last.0 {
        return (last.1, 0.0);
    }
    let idx = pts.partition_point(|&(pt, _)| pt < t);
    let (t0, v0) = pts[idx - 1];
    let (t1, v1) = pts[idx];
    let dt = t1 - t0;
    if dt <= 1e-30 {
        return (v1, 0.0);
    }
    let dvdt = (v1 - v0) / dt;
    (v0 + dvdt * (t - t0), dvdt)
}

#[derive(Debug, Clone)]
struct RuntimeSubmodel {
    mode: SubmodelMode,
    pullup: PwlIv,
    pulldown: PwlIv,
    power_clamp: PwlIv,
    gnd_clamp: PwlIv,
}

/// Extract `(Ku(t), Kd(t))` switching table from IBIS `[Rising/Falling Waveform]` or `[Ramp]`.
#[allow(clippy::too_many_arguments)]
fn extract_switch_table(
    rising: bool,
    model: &IbisModel,
    corner: sisim_ibis::Corner,
    pullup: &PwlIv,
    pulldown: &PwlIv,
    power_clamp: &PwlIv,
    gnd_clamp: &PwlIv,
    submodels: &[RuntimeSubmodel],
    v_pu: f64,
    v_pd: f64,
    v_pc: f64,
    v_gc: f64,
    c_comp: f64,
) -> SwitchTable {
    let wfs = if rising {
        &model.rising_waveforms
    } else {
        &model.falling_waveforms
    };

    // Case 1: Two V/T waveforms with distinct V_fixture -> solve 2x2 system for (Ku(t), Kd(t))
    if wfs.len() >= 2 && !pullup.is_empty() && !pulldown.is_empty() {
        let mut pair_idx: Option<(usize, usize)> = None;
        for i in 0..wfs.len() {
            for j in (i + 1)..wfs.len() {
                let vf1 = wfs[i].v_fixture.get(corner).unwrap_or(0.0);
                let vf2 = wfs[j].v_fixture.get(corner).unwrap_or(0.0);
                if (vf1 - vf2).abs() > 0.05 && wfs[i].r_fixture > 0.0 && wfs[j].r_fixture > 0.0 {
                    pair_idx = Some((i, j));
                    break;
                }
            }
            if pair_idx.is_some() {
                break;
            }
        }

        if let Some((i1, i2)) = pair_idx {
            let wf1 = &wfs[i1];
            let wf2 = &wfs[i2];
            let pts1 = wf1.corner_pairs(corner);
            let pts2 = wf2.corner_pairs(corner);
            let vf1 = wf1.v_fixture.get(corner).unwrap_or(0.0);
            let vf2 = wf2.v_fixture.get(corner).unwrap_or(0.0);
            let rf1 = wf1.r_fixture;
            let rf2 = wf2.r_fixture;

            if pts1.len() >= 2 && pts2.len() >= 2 {
                let t_end = pts1.last().unwrap().0.max(pts2.last().unwrap().0);
                // Build sorted union of native V-T timestamps to preserve 1 ps curvature
                let mut raw_ts: Vec<f64> = Vec::with_capacity(pts1.len() + pts2.len() + 2);
                raw_ts.push(0.0);
                for &(t, _) in &pts1 {
                    if t >= 0.0 && t <= t_end {
                        raw_ts.push(t);
                    }
                }
                for &(t, _) in &pts2 {
                    if t >= 0.0 && t <= t_end {
                        raw_ts.push(t);
                    }
                }
                raw_ts.push(t_end);
                raw_ts.sort_by(|a, b| a.total_cmp(b));
                let mut grid: Vec<f64> = Vec::with_capacity(raw_ts.len());
                for t in raw_ts {
                    if grid.last().map(|&prev| t - prev > 0.25e-12).unwrap_or(true) {
                        grid.push(t);
                    }
                }
                if grid.last().copied().unwrap_or(0.0) < t_end - 1e-18 {
                    grid.push(t_end);
                }
                if grid.len() < 32 && t_end > 0.0 {
                    let n_grid = 200usize;
                    grid = (0..=n_grid)
                        .map(|k| t_end * (k as f64 / n_grid as f64))
                        .collect();
                }

                let mut table = Vec::with_capacity(grid.len());
                let (ku_start, kd_start) = if rising { (0.0, 1.0) } else { (1.0, 0.0) };
                let (ku_end, kd_end) = if rising { (1.0, 0.0) } else { (0.0, 1.0) };
                let last_idx = grid.len() - 1;
                let mut prev_ku = ku_start;
                let mut prev_kd = kd_start;

                for (k, &tau) in grid.iter().enumerate() {
                    if k == last_idx {
                        table.push((t_end, ku_end, kd_end));
                        continue;
                    }
                    let (v1, dv1) = interp_vt(&pts1, tau);
                    let (v2, dv2) = interp_vt(&pts2, tau);

                    let ipu1 = pullup.eval(v_pu - v1).0;
                    let ipd1 = pulldown.eval(v1 - v_pd).0;
                    let mut ic1 = power_clamp.eval(v_pc - v1).0 + gnd_clamp.eval(v1 - v_gc).0;
                    for sm in submodels {
                        if matches!(sm.mode, SubmodelMode::Driving | SubmodelMode::All) {
                            ic1 +=
                                sm.power_clamp.eval(v_pc - v1).0 + sm.gnd_clamp.eval(v1 - v_gc).0;
                        }
                    }
                    let rhs1 = -(c_comp * dv1 + (v1 - vf1) / rf1 + ic1);

                    let ipu2 = pullup.eval(v_pu - v2).0;
                    let ipd2 = pulldown.eval(v2 - v_pd).0;
                    let mut ic2 = power_clamp.eval(v_pc - v2).0 + gnd_clamp.eval(v2 - v_gc).0;
                    for sm in submodels {
                        if matches!(sm.mode, SubmodelMode::Driving | SubmodelMode::All) {
                            ic2 +=
                                sm.power_clamp.eval(v_pc - v2).0 + sm.gnd_clamp.eval(v2 - v_gc).0;
                        }
                    }
                    let rhs2 = -(c_comp * dv2 + (v2 - vf2) / rf2 + ic2);

                    let det = ipu1 * ipd2 - ipu2 * ipd1;
                    let (ku, kd) = if det.abs() > 1e-10 {
                        let ku_raw = (rhs1 * ipd2 - rhs2 * ipd1) / det;
                        let kd_raw = (ipu1 * rhs2 - ipu2 * rhs1) / det;
                        let ku_c = ku_raw.clamp(-1.5, 4.0);
                        let kd_c = kd_raw.clamp(-1.5, 4.0);
                        prev_ku = ku_c;
                        prev_kd = kd_c;
                        (ku_c, kd_c)
                    } else {
                        // Hold last valid (Ku, Kd) across singular pre-driver dead-time / flat tail
                        (prev_ku, prev_kd)
                    };
                    table.push((tau, ku, kd));
                }
                return SwitchTable { pts: table };
            }
        }
    }

    // Case 2: Single V/T waveform -> extract normalized transition profile s(t) in [0, 1]
    if let Some(wf) = wfs.first() {
        let pts = wf.corner_pairs(corner);
        if pts.len() >= 2 {
            let v_init = pts[0].1;
            let v_final = pts.last().unwrap().1;
            let span = v_final - v_init;
            if span.abs() > 1e-6 {
                let mut table = Vec::with_capacity(pts.len());
                for &(t, v) in &pts {
                    let s = ((v - v_init) / span).clamp(0.0, 1.0);
                    let (ku, kd) = if rising { (s, 1.0 - s) } else { (1.0 - s, s) };
                    table.push((t, ku, kd));
                }
                return SwitchTable { pts: table };
            }
        }
    }

    // Case 3: `[Ramp]` fallback (20%-80% time -> full 0-100% ramp = dt / 0.6)
    let t_ramp = model
        .ramp
        .and_then(|r| {
            let dt = if rising {
                r.dt_r.get(corner)
            } else {
                r.dt_f.get(corner)
            };
            dt.map(|d| (d / 0.6).max(1e-12))
        })
        .unwrap_or(50e-12);
    let (ku0, kd0, ku1, kd1) = if rising {
        (0.0, 1.0, 1.0, 0.0)
    } else {
        (1.0, 0.0, 0.0, 1.0)
    };
    SwitchTable {
        pts: vec![(0.0, ku0, kd0), (t_ramp, ku1, kd1)],
    }
}

/// Normalized IBIS 5.0+ `[ISSO PU]` / `[ISSO PD]` gate-modulation lookup `K_sso(v_table)`
/// returning `(factor, dFactor/dv_table)` with `K_sso(0) == 1.0`.
#[derive(Debug, Clone, Default)]
struct IssoModTable {
    pts: Vec<(f64, f64)>,
}

impl IssoModTable {
    fn from_raw(raw: Vec<(f64, f64)>) -> Self {
        if raw.len() < 2 {
            return Self::default();
        }
        let i0 = interp_vt(&raw, 0.0).0;
        if i0.abs() < 1e-9 {
            return Self::default();
        }
        let pts: Vec<(f64, f64)> = raw
            .into_iter()
            .map(|(v, i)| (v, (i / i0).clamp(0.05, 3.0)))
            .collect();
        Self { pts }
    }

    fn is_empty(&self) -> bool {
        self.pts.is_empty()
    }

    fn eval(&self, v_table: f64) -> (f64, f64) {
        if self.pts.is_empty() {
            return (1.0, 0.0);
        }
        if v_table <= self.pts[0].0 {
            return (self.pts[0].1, 0.0);
        }
        let last = *self.pts.last().unwrap();
        if v_table >= last.0 {
            return (last.1, 0.0);
        }
        let idx = self.pts.partition_point(|&(v, _)| v < v_table);
        let (v0, k0) = self.pts[idx - 1];
        let (v1, k1) = self.pts[idx];
        let dv = v1 - v0;
        let slope = if dv.abs() > 1e-18 {
            (k1 - k0) / dv
        } else {
            0.0
        };
        (k0 + slope * (v_table - v0), slope)
    }
}

/// Extract net internal bypass/pre-driver supply current `(tau, i_bypass)` from IBIS 5.0+
/// `[Composite Current]` (subtracting pad-bound pullup current during fixture transition).
fn extract_bypass_current_table(
    wfs: &[sisim_ibis::VtWaveform],
    corner: sisim_ibis::Corner,
    sw: &SwitchTable,
    dly: f64,
    pullup: &PwlIv,
    v_pu_ref: f64,
) -> Vec<(f64, f64)> {
    for wf in wfs {
        let cc = wf.composite_current_pairs(corner);
        if cc.len() < 2 {
            continue;
        }
        let vt = wf.corner_pairs(corner);
        let mut out = Vec::with_capacity(cc.len());
        for (t_raw, i_comp) in cc {
            let tau = (t_raw - dly).max(0.0);
            let (ku, _) = sw.eval(tau);
            let i_pu_pad = if !vt.is_empty() && !pullup.is_empty() {
                let (v_pad, _) = interp_vt(&vt, t_raw);
                ku * (-pullup.eval(v_pu_ref - v_pad).0).max(0.0)
            } else {
                0.0
            };
            let i_byp = (i_comp - i_pu_pad).max(0.0);
            if let Some(&(prev_tau, _)) = out.last()
                && tau <= prev_tau + 1e-16
            {
                if let Some(last) = out.last_mut() {
                    last.1 = i_byp;
                }
                continue;
            }
            out.push((tau, i_byp));
        }
        if out.len() >= 2 {
            return out;
        }
    }
    Vec::new()
}

/// Runtime state for one IBIS `B` buffer element.
#[derive(Debug, Clone)]
pub struct IbisRuntime {
    pub name: String,
    pub kind: IbisBufferKind,
    pub nd_pu: Option<NodeId>,
    pub nd_pd: Option<NodeId>,
    pub nd_pc: Option<NodeId>,
    pub nd_gc: Option<NodeId>,
    pub nd_pad: NodeId,
    pub nd_in: Option<NodeId>,
    pub nd_en: Option<NodeId>,
    pub nd_out_of_in: Option<NodeId>,
    /// Internal power supply reference voltages (active when `power_on` and node is not ground / externally V-driven).
    pub sup_pu: Option<(NodeId, f64)>,
    pub sup_pd: Option<(NodeId, f64)>,
    pub sup_pc: Option<(NodeId, f64)>,
    pub sup_gc: Option<(NodeId, f64)>,
    pub v_pu_ref: f64,
    pub v_pd_ref: f64,
    pub v_pc_ref: f64,
    pub v_gc_ref: f64,
    pub vinl: f64,
    pub vinh: f64,
    pub polarity: Polarity,
    pub enable_pol: EnablePolarity,
    pub has_pullup: bool,
    pub has_pulldown: bool,
    pullup: PwlIv,
    pulldown: PwlIv,
    power_clamp: PwlIv,
    gnd_clamp: PwlIv,
    isso_pu: IssoModTable,
    isso_pd: IssoModTable,
    rising_bypass_i: Vec<(f64, f64)>,
    falling_bypass_i: Vec<(f64, f64)>,
    submodels: Vec<RuntimeSubmodel>,
    rising_sw: SwitchTable,
    falling_sw: SwitchTable,
    /// Pre-driver lead-in transport delays extracted from V-T tables (0.2% swing rule).
    rising_dly: f64,
    falling_dly: f64,
    /// Dynamic switching trigger tracking + FIFO transport delay queue (committed at accepted steps).
    committed_t: f64,
    committed_vin: f64,
    committed_raw_high: bool,
    committed_in_high: bool,
    committed_queue: Vec<(f64, bool)>,
    committed_out_high: bool,
    committed_trig_time: f64,
    committed_in_transition: bool,
    committed_rising: bool,
    committed_ku_start: f64,
    committed_kd_start: f64,
    /// Trial step switching state (recomputed freshly from committed state during trial step, committed on accept).
    trial_t: f64,
    trial_vin: f64,
    trial_raw_high: bool,
    trial_in_high: bool,
    trial_queue: Vec<(f64, bool)>,
    trial_out_high: bool,
    trial_trig_time: f64,
    trial_in_transition: bool,
    trial_rising: bool,
    trial_ku_start: f64,
    trial_kd_start: f64,
}

impl IbisRuntime {
    pub fn build(name: String, dev: &IbisBufferDev, externally_v_driven: &HashSet<NodeId>) -> Self {
        let corner = dev.corner;
        let model = &dev.model;
        let v_pu_ref = model.effective_pullup_ref(corner);
        let v_pd_ref = model.effective_pulldown_ref(corner);
        let v_pc_ref = model.effective_power_clamp_ref(corner);
        let v_gc_ref = model.effective_gnd_clamp_ref(corner);

        let pullup = PwlIv::new(model.pullup.corner_pairs(corner), false);
        let pulldown = PwlIv::new(model.pulldown.corner_pairs(corner), true);
        let power_clamp = PwlIv::new(model.power_clamp.corner_pairs(corner), false);
        let gnd_clamp = PwlIv::new(model.gnd_clamp.corner_pairs(corner), true);
        let isso_pu = IssoModTable::from_raw(model.isso_pu.corner_pairs(corner));
        let isso_pd = IssoModTable::from_raw(model.isso_pd.corner_pairs(corner));
        let submodels: Vec<RuntimeSubmodel> = model
            .submodels
            .iter()
            .map(|r| RuntimeSubmodel {
                mode: r.mode,
                pullup: PwlIv::new(r.submodel.pullup.corner_pairs(corner), false),
                pulldown: PwlIv::new(r.submodel.pulldown.corner_pairs(corner), true),
                power_clamp: PwlIv::new(r.submodel.power_clamp.corner_pairs(corner), false),
                gnd_clamp: PwlIv::new(r.submodel.gnd_clamp.corner_pairs(corner), true),
            })
            .collect();
        let c_comp = model.total_c_comp(corner);

        let raw_rising_sw = extract_switch_table(
            true,
            model,
            corner,
            &pullup,
            &pulldown,
            &power_clamp,
            &gnd_clamp,
            &submodels,
            v_pu_ref,
            v_pd_ref,
            v_pc_ref,
            v_gc_ref,
            c_comp,
        );
        let raw_falling_sw = extract_switch_table(
            false,
            model,
            corner,
            &pullup,
            &pulldown,
            &power_clamp,
            &gnd_clamp,
            &submodels,
            v_pu_ref,
            v_pd_ref,
            v_pc_ref,
            v_gc_ref,
            c_comp,
        );
        let dly_r_est = dev
            .rm_dly_rwf
            .unwrap_or_else(|| compute_vt_initial_delay(&model.rising_waveforms, corner));
        let dly_f_est = dev
            .rm_dly_fwf
            .unwrap_or_else(|| compute_vt_initial_delay(&model.falling_waveforms, corner));
        let active_end_r = dev
            .rm_tail_rwf
            .map(|rt| (raw_rising_sw.t_end() - rt).max(dly_r_est + 2e-12))
            .or_else(|| compute_vt_active_end(&model.rising_waveforms, corner));
        let active_end_f = dev
            .rm_tail_fwf
            .map(|rt| (raw_falling_sw.t_end() - rt).max(dly_f_est + 2e-12))
            .or_else(|| compute_vt_active_end(&model.falling_waveforms, corner));
        let (rising_dly, rising_sw) = raw_rising_sw.trim_window(dly_r_est, active_end_r, true);
        let (falling_dly, falling_sw) = raw_falling_sw.trim_window(dly_f_est, active_end_f, false);
        let rising_bypass_i = extract_bypass_current_table(
            &model.rising_waveforms,
            corner,
            &rising_sw,
            rising_dly,
            &pullup,
            v_pu_ref,
        );
        let falling_bypass_i = extract_bypass_current_table(
            &model.falling_waveforms,
            corner,
            &falling_sw,
            falling_dly,
            &pullup,
            v_pu_ref,
        );

        let need_sup = |opt: Option<NodeId>, vref: f64| -> Option<(NodeId, f64)> {
            if !dev.power_on {
                return None;
            }
            let nid = opt?;
            if nid.is_ground() || externally_v_driven.contains(&nid) {
                None
            } else {
                Some((nid, vref))
            }
        };

        let t = &dev.terminals;
        let sup_pu = need_sup(t.nd_pu, v_pu_ref);
        let sup_pd = need_sup(t.nd_pd, v_pd_ref);
        let sup_pc = if t.nd_pc == t.nd_pu {
            None
        } else {
            need_sup(t.nd_pc, v_pc_ref)
        };
        let sup_gc = if t.nd_gc == t.nd_pd {
            None
        } else {
            need_sup(t.nd_gc, v_gc_ref)
        };

        let has_pullup = matches!(
            dev.kind,
            IbisBufferKind::Output
                | IbisBufferKind::Io
                | IbisBufferKind::ThreeState
                | IbisBufferKind::OpenSource
        ) && !pullup.is_empty();
        let has_pulldown = matches!(
            dev.kind,
            IbisBufferKind::Output
                | IbisBufferKind::Io
                | IbisBufferKind::ThreeState
                | IbisBufferKind::OpenDrain
        ) && !pulldown.is_empty();

        let vinl = model.vinl.unwrap_or(0.3 * v_pc_ref);
        let vinh = model.vinh.unwrap_or(0.7 * v_pc_ref);

        Self {
            name,
            kind: dev.kind,
            nd_pu: t.nd_pu,
            nd_pd: t.nd_pd,
            nd_pc: t.nd_pc,
            nd_gc: t.nd_gc,
            nd_pad: t.nd_pad,
            nd_in: t.nd_in,
            nd_en: t.nd_en,
            nd_out_of_in: t.nd_out_of_in,
            sup_pu,
            sup_pd,
            sup_pc,
            sup_gc,
            v_pu_ref,
            v_pd_ref,
            v_pc_ref,
            v_gc_ref,
            vinl,
            vinh,
            polarity: model.polarity,
            enable_pol: model.enable,
            has_pullup,
            has_pulldown,
            pullup,
            pulldown,
            power_clamp,
            gnd_clamp,
            isso_pu,
            isso_pd,
            rising_bypass_i,
            falling_bypass_i,
            submodels,
            rising_sw,
            falling_sw,
            rising_dly,
            falling_dly,
            committed_t: 0.0,
            committed_vin: 0.0,
            committed_raw_high: false,
            committed_in_high: false,
            committed_queue: Vec::new(),
            committed_out_high: false,
            committed_trig_time: 0.0,
            committed_in_transition: false,
            committed_rising: false,
            committed_ku_start: 0.0,
            committed_kd_start: 1.0,
            trial_t: 0.0,
            trial_vin: 0.0,
            trial_raw_high: false,
            trial_in_high: false,
            trial_queue: Vec::new(),
            trial_out_high: false,
            trial_trig_time: 0.0,
            trial_in_transition: false,
            trial_rising: false,
            trial_ku_start: 0.0,
            trial_kd_start: 1.0,
        }
    }

    #[inline]
    fn node_v(sol: &[f64], nid: NodeId) -> f64 {
        if nid.is_ground() {
            0.0
        } else {
            sol[nid.index() - 1]
        }
    }

    fn is_enabled(&self, sol: &[f64]) -> bool {
        if matches!(
            self.kind,
            IbisBufferKind::Input | IbisBufferKind::Terminator
        ) {
            return false;
        }
        let Some(en_node) = self.nd_en else {
            return true;
        };
        let ven = Self::node_v(sol, en_node);
        match self.enable_pol {
            EnablePolarity::ActiveHigh => ven >= 0.5,
            EnablePolarity::ActiveLow => ven < 0.5,
        }
    }

    fn input_voltage(&self, sol: &[f64]) -> f64 {
        self.nd_in.map(|n| Self::node_v(sol, n)).unwrap_or(0.0)
    }

    fn apply_polarity(&self, raw_high: bool) -> bool {
        match self.polarity {
            Polarity::NonInverting => raw_high,
            Polarity::Inverting => !raw_high,
        }
    }

    fn eval_transition_ku_kd(
        &self,
        rising: bool,
        trig_time: f64,
        ku_start: f64,
        kd_start: f64,
        t: f64,
    ) -> (f64, f64) {
        let sw = if rising {
            &self.rising_sw
        } else {
            &self.falling_sw
        };
        let tau = (t - trig_time).max(0.0);
        let t_dur = sw.t_end();
        if tau >= t_dur {
            return if rising { (1.0, 0.0) } else { (0.0, 1.0) };
        }
        let (ku_tab, kd_tab) = sw.eval(tau);
        let (ku_ideal0, kd_ideal0) = if rising { (0.0, 1.0) } else { (1.0, 0.0) };
        let t_blend = t_dur.clamp(1e-15, 40e-12);
        let decay = (1.0 - tau / t_blend).clamp(0.0, 1.0);
        let ku = (ku_tab + (ku_start - ku_ideal0) * decay).clamp(-1.5, 4.0);
        let kd = (kd_tab + (kd_start - kd_ideal0) * decay).clamp(-1.5, 4.0);
        (ku, kd)
    }

    /// Small-signal static pad conductance `dI_pad/dV_pad` around DC operating point `sol` (for `.AC`/`.LIN`).
    pub fn small_signal_pad_conductance(&self, sol: &[f64]) -> f64 {
        let v_pad = Self::node_v(sol, self.nd_pad);
        let v_pu = self
            .nd_pu
            .map(|n| Self::node_v(sol, n))
            .unwrap_or(self.v_pu_ref);
        let v_pd = self
            .nd_pd
            .map(|n| Self::node_v(sol, n))
            .unwrap_or(self.v_pd_ref);
        let v_pc = self
            .nd_pc
            .map(|n| Self::node_v(sol, n))
            .unwrap_or(self.v_pc_ref);
        let v_gc = self
            .nd_gc
            .map(|n| Self::node_v(sol, n))
            .unwrap_or(self.v_gc_ref);

        let mut g_total = 0.0;
        let driving = self.is_enabled(sol);
        if driving {
            let high = self.apply_polarity(self.input_voltage(sol) >= 0.5);
            if high && self.has_pullup {
                g_total += (-self.pullup.eval(v_pu - v_pad).1).max(0.0);
            } else if !high && self.has_pulldown {
                g_total += self.pulldown.eval(v_pad - v_pd).1.max(0.0);
            }
        }
        if !self.gnd_clamp.is_empty() {
            g_total += self.gnd_clamp.eval(v_pad - v_gc).1.max(0.0);
        }
        if !self.power_clamp.is_empty() {
            g_total += (-self.power_clamp.eval(v_pc - v_pad).1).max(0.0);
        }
        for sub in &self.submodels {
            let active = match sub.mode {
                SubmodelMode::All => true,
                SubmodelMode::Driving => driving,
                SubmodelMode::NonDriving => !driving,
            };
            if active {
                if !sub.gnd_clamp.is_empty() {
                    g_total += sub.gnd_clamp.eval(v_pad - v_gc).1.max(0.0);
                }
                if !sub.power_clamp.is_empty() {
                    g_total += (-sub.power_clamp.eval(v_pc - v_pad).1).max(0.0);
                }
            }
        }
        g_total
    }

    pub fn init_from_dc(&mut self, sol: &[f64]) {
        let vin = self.input_voltage(sol);
        let raw_high = vin >= 0.5;
        let high = self.apply_polarity(raw_high);
        let (ku0, kd0) = if high { (1.0, 0.0) } else { (0.0, 1.0) };
        self.committed_t = 0.0;
        self.committed_vin = vin;
        self.committed_raw_high = raw_high;
        self.committed_in_high = high;
        self.committed_queue.clear();
        self.committed_out_high = high;
        self.committed_in_transition = false;
        self.committed_trig_time = 0.0;
        self.committed_rising = high;
        self.committed_ku_start = ku0;
        self.committed_kd_start = kd0;

        self.trial_t = 0.0;
        self.trial_vin = vin;
        self.trial_raw_high = raw_high;
        self.trial_in_high = high;
        self.trial_queue.clear();
        self.trial_out_high = high;
        self.trial_in_transition = false;
        self.trial_trig_time = 0.0;
        self.trial_rising = high;
        self.trial_ku_start = ku0;
        self.trial_kd_start = kd0;
    }

    /// Earliest pending pre-driver output-stage trigger event strictly after `after_t`.
    pub fn next_pending_event(&self, after_t: f64) -> Option<f64> {
        self.committed_queue
            .iter()
            .map(|&(te, _)| te)
            .find(|&te| te > after_t)
    }

    /// Compute `(Ku, Kd)` at current Newton iterate `sol` and time `t` (`is_dc = true` at DCOP).
    fn compute_ku_kd(&mut self, sol: &[f64], t: f64, is_dc: bool) -> (f64, f64) {
        let vin = self.input_voltage(sol);
        self.trial_t = t;
        self.trial_vin = vin;

        if is_dc {
            if !self.is_enabled(sol) {
                return (0.0, 0.0);
            }
            let high = self.apply_polarity(vin >= 0.5);
            let ku = if high && self.has_pullup { 1.0 } else { 0.0 };
            let kd = if !high && self.has_pulldown { 1.0 } else { 0.0 };
            return (ku, kd);
        }

        // PrimeSim HSPICE B-element input hysteresis: 0.8 V rising, 0.2 V falling
        let raw_high = if self.committed_raw_high {
            vin > 0.2
        } else {
            vin >= 0.8
        };
        let high = self.apply_polarity(raw_high);

        if !self.is_enabled(sol) {
            self.trial_raw_high = raw_high;
            self.trial_in_high = high;
            self.trial_queue.clear();
            self.trial_out_high = high;
            self.trial_in_transition = false;
            self.trial_trig_time = t;
            self.trial_rising = high;
            let (ku0, kd0) = if high { (1.0, 0.0) } else { (0.0, 1.0) };
            self.trial_ku_start = ku0;
            self.trial_kd_start = kd0;
            return (0.0, 0.0);
        }

        // Start trial state cleanly from committed state (safe across NR iterations and rejected steps)
        self.trial_raw_high = self.committed_raw_high;
        self.trial_in_high = self.committed_in_high;
        self.trial_queue.clear();
        self.trial_queue.extend_from_slice(&self.committed_queue);
        self.trial_out_high = self.committed_out_high;
        self.trial_in_transition = self.committed_in_transition;
        self.trial_rising = self.committed_rising;
        self.trial_trig_time = self.committed_trig_time;
        self.trial_ku_start = self.committed_ku_start;
        self.trial_kd_start = self.committed_kd_start;

        // 1. Detect logic edge at buffer input and enqueue delayed output-stage trigger in FIFO
        if high != self.committed_in_high {
            let v_th = if raw_high { 0.8 } else { 0.2 };
            let dv = vin - self.committed_vin;
            let frac = if dv.abs() > 1e-18 {
                ((v_th - self.committed_vin) / dv).clamp(0.0, 1.0)
            } else {
                1.0
            };
            let t_cross = self.committed_t + frac * (t - self.committed_t);
            let dly = if high {
                self.rising_dly
            } else {
                self.falling_dly
            };
            let mut t_eff = t_cross + dly;
            if let Some(&(last_teff, _)) = self.trial_queue.last()
                && t_eff <= last_teff
            {
                t_eff = last_teff + 1e-13;
            }
            self.trial_raw_high = raw_high;
            self.trial_in_high = high;
            self.trial_queue.push((t_eff, high));
        }

        // 2. Fire any scheduled output-stage events with `t_eff <= t` in FIFO order
        let mut drain_cnt = 0usize;
        for &(t_eff, target_high) in &self.trial_queue {
            if t_eff > t {
                break;
            }
            drain_cnt += 1;
            if target_high != self.trial_out_high {
                let (ku_prev, kd_prev) = if self.trial_in_transition {
                    self.eval_transition_ku_kd(
                        self.trial_rising,
                        self.trial_trig_time,
                        self.trial_ku_start,
                        self.trial_kd_start,
                        t_eff,
                    )
                } else if self.trial_out_high {
                    (1.0, 0.0)
                } else {
                    (0.0, 1.0)
                };
                self.trial_out_high = target_high;
                self.trial_in_transition = true;
                self.trial_rising = target_high;
                self.trial_trig_time = t_eff;
                self.trial_ku_start = ku_prev;
                self.trial_kd_start = kd_prev;
            }
        }
        if drain_cnt > 0 {
            self.trial_queue.drain(0..drain_cnt);
        }

        if !self.trial_in_transition {
            let ku = if self.trial_out_high && self.has_pullup {
                1.0
            } else {
                0.0
            };
            let kd = if !self.trial_out_high && self.has_pulldown {
                1.0
            } else {
                0.0
            };
            return (ku, kd);
        }

        let (ku_raw, kd_raw) = self.eval_transition_ku_kd(
            self.trial_rising,
            self.trial_trig_time,
            self.trial_ku_start,
            self.trial_kd_start,
            t,
        );
        let sw_dur = if self.trial_rising {
            self.rising_sw.t_end()
        } else {
            self.falling_sw.t_end()
        };
        if t - self.trial_trig_time >= sw_dur {
            self.trial_in_transition = false;
        }
        let ku = if self.has_pullup { ku_raw } else { 0.0 };
        let kd = if self.has_pulldown { kd_raw } else { 0.0 };
        (ku, kd)
    }

    pub fn accept_step(&mut self) {
        self.committed_t = self.trial_t;
        self.committed_vin = self.trial_vin;
        self.committed_raw_high = self.trial_raw_high;
        self.committed_in_high = self.trial_in_high;
        self.committed_queue.clear();
        self.committed_queue.extend_from_slice(&self.trial_queue);
        self.committed_out_high = self.trial_out_high;
        self.committed_trig_time = self.trial_trig_time;
        self.committed_in_transition = self.trial_in_transition;
        self.committed_rising = self.trial_rising;
        self.committed_ku_start = self.trial_ku_start;
        self.committed_kd_start = self.trial_kd_start;
    }

    /// Stamp linearized Norton equivalent of a nonlinear two-terminal current `i_into_a` flowing from `a` to `b`,
    /// where `i_into_a(v) ≈ i0 + g * (v - v0)` and `g = d(i_into_a)/d(V_a - V_b) >= 0`.
    fn stamp_nonlinear_branch(
        tb: &mut TripletBuilder<f64>,
        rhs: &mut [f64],
        a: NodeId,
        b: NodeId,
        v_ab: f64,
        i_ab: f64,
        g: f64,
    ) {
        let g_jac = g.max(0.0);
        let i_eq = i_ab - g_jac * v_ab;
        if !a.is_ground() {
            let ia = a.index() - 1;
            tb.add(ia, ia, g_jac);
            if !b.is_ground() {
                tb.add(ia, b.index() - 1, -g_jac);
            }
            rhs[ia] -= i_eq;
        }
        if !b.is_ground() {
            let ib = b.index() - 1;
            tb.add(ib, ib, g_jac);
            if !a.is_ground() {
                tb.add(ib, a.index() - 1, -g_jac);
            }
            rhs[ib] += i_eq;
        }
    }

    /// Stamp IBIS buffer internal power supplies, nonlinear I-V tables, and receiver digital output.
    pub fn stamp(
        &mut self,
        sol: &[f64],
        t: f64,
        is_dc: bool,
        src_scale: f64,
        tb: &mut TripletBuilder<f64>,
        rhs: &mut [f64],
    ) {
        // 1. Internal power supply Norton equivalents (`G_sup = 1e12 S`, matching HSPICE `POWER=ON`)
        const G_SUP: f64 = 1e12;
        for sup in [self.sup_pu, self.sup_pd, self.sup_pc, self.sup_gc]
            .into_iter()
            .flatten()
        {
            let (nid, vref) = sup;
            if !nid.is_ground() {
                let idx = nid.index() - 1;
                tb.add(idx, idx, G_SUP);
                rhs[idx] += G_SUP * (vref * src_scale);
            }
        }

        let v_pad = Self::node_v(sol, self.nd_pad);
        let nd_pu = self.nd_pu.unwrap_or(NodeId::GROUND);
        let nd_pd = self.nd_pd.unwrap_or(NodeId::GROUND);
        let nd_pc = self.nd_pc.unwrap_or(nd_pu);
        let nd_gc = self.nd_gc.unwrap_or(nd_pd);

        let v_pu = if self.nd_pu.is_some() {
            Self::node_v(sol, nd_pu)
        } else {
            self.v_pu_ref * src_scale
        };
        let v_pd = if self.nd_pd.is_some() {
            Self::node_v(sol, nd_pd)
        } else {
            self.v_pd_ref * src_scale
        };
        let v_pc = if self.nd_pc.is_some() {
            Self::node_v(sol, nd_pc)
        } else {
            self.v_pc_ref * src_scale
        };
        let v_gc = if self.nd_gc.is_some() {
            Self::node_v(sol, nd_gc)
        } else {
            self.v_gc_ref * src_scale
        };

        let (ku, kd) = self.compute_ku_kd(sol, t, is_dc);

        // IBIS 5.0+ power-aware gate modulation `[ISSO PU]` / `[ISSO PD]`
        let (k_sso_pu, dk_sso_pu_dvpu) = if !self.isso_pu.is_empty() && self.sup_pu.is_none() {
            let (k, dk_dvtab) = self.isso_pu.eval(self.v_pu_ref * src_scale - v_pu);
            (k, -dk_dvtab)
        } else {
            (1.0, 0.0)
        };
        let (k_sso_pd, dk_sso_pd_dvpd) = if !self.isso_pd.is_empty() && self.sup_pd.is_none() {
            let (k, dk_dvtab) = self.isso_pd.eval(v_pd - self.v_pd_ref * src_scale);
            (k, dk_dvtab)
        } else {
            (1.0, 0.0)
        };

        // 2. Pulldown: I_into_pad = K_sso_pd(V_pd) * Kd * I_pd(V_pad - V_pd), flows pad -> nd_pd
        if kd.abs() > 1e-12 && !self.pulldown.is_empty() {
            let v_tab = v_pad - v_pd;
            let (i_raw, g_raw) = self.pulldown.eval(v_tab);
            let kd_eff = kd * k_sso_pd;
            Self::stamp_nonlinear_branch(
                tb,
                rhs,
                self.nd_pad,
                nd_pd,
                v_tab,
                kd_eff * i_raw,
                kd_eff * g_raw,
            );
            if dk_sso_pd_dvpd.abs() > 1e-18 && !nd_pd.is_ground() {
                let gm_rail = dk_sso_pd_dvpd * kd * i_raw;
                let i_pd = nd_pd.index() - 1;
                if !self.nd_pad.is_ground() {
                    let i_pad = self.nd_pad.index() - 1;
                    tb.add(i_pad, i_pd, gm_rail);
                    rhs[i_pad] += gm_rail * v_pd;
                }
                tb.add(i_pd, i_pd, -gm_rail);
                rhs[i_pd] -= gm_rail * v_pd;
            }
        }

        // 3. Pullup: I_into_pad = K_sso_pu(V_pu) * Ku * I_pu(V_pu - V_pad), flows pad -> nd_pu;
        if ku.abs() > 1e-12 && !self.pullup.is_empty() {
            let v_tab = v_pu - v_pad;
            let (i_raw, g_raw) = self.pullup.eval(v_tab);
            let ku_eff = ku * k_sso_pu;
            Self::stamp_nonlinear_branch(
                tb,
                rhs,
                self.nd_pad,
                nd_pu,
                v_pad - v_pu,
                ku_eff * i_raw,
                -ku_eff * g_raw,
            );
            if dk_sso_pu_dvpu.abs() > 1e-18 && !nd_pu.is_ground() {
                let gm_rail = dk_sso_pu_dvpu * ku * i_raw;
                let i_pu = nd_pu.index() - 1;
                if !self.nd_pad.is_ground() {
                    let i_pad = self.nd_pad.index() - 1;
                    tb.add(i_pad, i_pu, gm_rail);
                    rhs[i_pad] += gm_rail * v_pu;
                }
                tb.add(i_pu, i_pu, -gm_rail);
                rhs[i_pu] -= gm_rail * v_pu;
            }
        }

        // 3b. IBIS 5.0+ `[Composite Current]` net internal bypass/pre-driver supply current
        if !is_dc && self.trial_in_transition && nd_pu != nd_pd && self.sup_pu.is_none() {
            let tbl = if self.trial_rising {
                &self.rising_bypass_i
            } else {
                &self.falling_bypass_i
            };
            if !tbl.is_empty() {
                let tau = (t - self.trial_trig_time).max(0.0);
                let i_byp = interp_vt(tbl, tau).0 * k_sso_pu;
                if i_byp.abs() > 1e-15 {
                    if !nd_pu.is_ground() {
                        rhs[nd_pu.index() - 1] -= i_byp;
                    }
                    if !nd_pd.is_ground() {
                        rhs[nd_pd.index() - 1] += i_byp;
                    }
                }
            }
        }

        // 4. GND Clamp: always active, flows pad -> nd_gc
        if !self.gnd_clamp.is_empty() {
            let v_tab = v_pad - v_gc;
            let (i_raw, g_raw) = self.gnd_clamp.eval(v_tab);
            Self::stamp_nonlinear_branch(tb, rhs, self.nd_pad, nd_gc, v_tab, i_raw, g_raw);
        }

        // 5. POWER Clamp: always active, flows pad -> nd_pc
        if !self.power_clamp.is_empty() {
            let v_tab = v_pc - v_pad;
            let (i_raw, g_raw) = self.power_clamp.eval(v_tab);
            Self::stamp_nonlinear_branch(tb, rhs, self.nd_pad, nd_pc, v_pad - v_pc, i_raw, -g_raw);
        }

        // 5b. Attached IBIS [Submodel] instances (e.g. Dynamic_clamp ODT in Non-Driving mode)
        if !self.submodels.is_empty() {
            let driving = self.is_enabled(sol);
            for sub in &self.submodels {
                let active = match sub.mode {
                    SubmodelMode::All => true,
                    SubmodelMode::Driving => driving,
                    SubmodelMode::NonDriving => !driving,
                };
                if !active {
                    continue;
                }
                if !sub.gnd_clamp.is_empty() {
                    let v_tab = v_pad - v_gc;
                    let (i_raw, g_raw) = sub.gnd_clamp.eval(v_tab);
                    Self::stamp_nonlinear_branch(tb, rhs, self.nd_pad, nd_gc, v_tab, i_raw, g_raw);
                }
                if !sub.power_clamp.is_empty() {
                    let v_tab = v_pc - v_pad;
                    let (i_raw, g_raw) = sub.power_clamp.eval(v_tab);
                    Self::stamp_nonlinear_branch(
                        tb,
                        rhs,
                        self.nd_pad,
                        nd_pc,
                        v_pad - v_pc,
                        i_raw,
                        -g_raw,
                    );
                }
                if !sub.pulldown.is_empty() {
                    let w = if driving { kd } else { 1.0 };
                    if w.abs() > 1e-12 {
                        let v_tab = v_pad - v_pd;
                        let (i_raw, g_raw) = sub.pulldown.eval(v_tab);
                        Self::stamp_nonlinear_branch(
                            tb,
                            rhs,
                            self.nd_pad,
                            nd_pd,
                            v_tab,
                            w * i_raw,
                            w * g_raw,
                        );
                    }
                }
                if !sub.pullup.is_empty() {
                    let w = if driving { ku } else { 1.0 };
                    if w.abs() > 1e-12 {
                        let v_tab = v_pu - v_pad;
                        let (i_raw, g_raw) = sub.pullup.eval(v_tab);
                        Self::stamp_nonlinear_branch(
                            tb,
                            rhs,
                            self.nd_pad,
                            nd_pu,
                            v_pad - v_pu,
                            w * i_raw,
                            -w * g_raw,
                        );
                    }
                }
            }
        }

        // 6. Receiver digital threshold output `nd_out_of_in` (isolated 1 Ohm buffer, does not load pad)
        if let Some(dig_node) = self.nd_out_of_in
            && !dig_node.is_ground()
        {
            let v_high = self.v_pc_ref.max(self.v_pu_ref) * src_scale;
            let v_dig = if v_pad >= self.vinh {
                v_high
            } else if v_pad <= self.vinl {
                0.0
            } else {
                0.5 * v_high
            };
            let idx = dig_node.index() - 1;
            tb.add(idx, idx, 1.0);
            rhs[idx] += v_dig;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use sisim_ibis::{Corner, CornerTriple, VtPoint, VtWaveform};

    fn make_wf(r_fixture: f64, v_fixture: f64, pts: &[(f64, f64)]) -> VtWaveform {
        VtWaveform {
            r_fixture,
            v_fixture: CornerTriple {
                typ: Some(v_fixture),
                min: Some(v_fixture),
                max: Some(v_fixture),
            },
            points: pts
                .iter()
                .map(|&(t, v)| VtPoint {
                    time: t,
                    voltage: CornerTriple {
                        typ: Some(v),
                        min: Some(v),
                        max: Some(v),
                    },
                })
                .collect(),
            ..Default::default()
        }
    }

    #[test]
    fn vt_delay_active_end_and_high_c_comp_ku_unclipped() {
        // Synthetic fast rising driver with 1.0 ns dead-time, 25 ps active edge, and 8.9 ns flat tail
        let mut pts_gnd = Vec::new();
        let mut pts_vdd = Vec::new();
        for k in 0..=10 {
            let t = k as f64 * 0.1e-9;
            pts_gnd.push((t, 0.0));
            pts_vdd.push((t, 0.50));
        }
        for k in 1..=25 {
            let t = 1.0e-9 + k as f64 * 1.0e-12;
            let s = k as f64 / 25.0;
            pts_gnd.push((t, 0.50 * s));
            pts_vdd.push((t, 0.50 + 0.50 * s));
        }
        for k in 1..=10 {
            let t = 1.025e-9 + k as f64 * 0.9e-9;
            pts_gnd.push((t, 0.50));
            pts_vdd.push((t, 1.00));
        }
        let wf1 = make_wf(50.0, 0.0, &pts_gnd);
        let wf2 = make_wf(50.0, 1.0, &pts_vdd);
        let wfs = vec![wf1.clone(), wf2.clone()];

        let dly = compute_vt_initial_delay(&wfs, Corner::Typ);
        assert!(
            (dly - 1.0e-9).abs() < 2e-12,
            "expected ~1.0 ns initial delay, got {dly}"
        );

        let active_end = compute_vt_active_end(&wfs, Corner::Typ).expect("active end");
        assert!(
            (1.024e-9..=1.06e-9).contains(&active_end),
            "expected active end near 1.025 ns, got {active_end}"
        );

        // Linear 50 Ohm pullup / pulldown on 1.0 V rail with large C_comp = 1.6 pF
        let mut model = IbisModel::new("fast_high_ccomp".into(), 1);
        model.rising_waveforms = wfs;
        let pullup = PwlIv::new(vec![(-1.0, 0.02), (0.0, 0.0), (1.0, -0.02)], false);
        let pulldown = PwlIv::new(vec![(-1.0, -0.02), (0.0, 0.0), (1.0, 0.02)], true);
        let empty = PwlIv::default();

        let raw_sw = extract_switch_table(
            true,
            &model,
            Corner::Typ,
            &pullup,
            &pulldown,
            &empty,
            &empty,
            &[],
            1.0,
            0.0,
            1.0,
            0.0,
            1.6e-12,
        );
        let max_ku = raw_sw
            .pts
            .iter()
            .map(|&(_, ku, _)| ku)
            .fold(0.0_f64, f64::max);
        assert!(
            max_ku > 1.2 && max_ku <= 4.0,
            "expected high-C_comp fast edge to require Ku > 1.2 (unclipped up to 4.0), got {max_ku}"
        );

        let (applied_dly, trimmed) = raw_sw.trim_window(dly, Some(active_end), true);
        assert!((applied_dly - dly).abs() < 1e-15);
        assert!(
            trimmed.t_end() < 0.1e-9,
            "expected flat tail trimmed to < 100 ps, got {}",
            trimmed.t_end()
        );
        assert_eq!(trimmed.eval(trimmed.t_end()), (1.0, 0.0));
    }
}
