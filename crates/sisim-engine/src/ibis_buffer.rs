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
}

fn interp_vt(pts: &[(f64, f64)], t: f64) -> (f64, f64) {
    if pts.is_empty() {
        return (0.0, 0.0);
    }
    if t <= pts[0].0 {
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
                    if k == 0 {
                        table.push((0.0, ku_start, kd_start));
                        continue;
                    }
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
                        let ku_c = ku_raw.clamp(0.0, 1.0);
                        let kd_c = kd_raw.clamp(0.0, 1.0);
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
    submodels: Vec<RuntimeSubmodel>,
    rising_sw: SwitchTable,
    falling_sw: SwitchTable,
    /// Dynamic switching trigger tracking (committed at accepted steps).
    committed_t: f64,
    committed_vin: f64,
    committed_raw_high: bool,
    committed_high: bool,
    committed_trig_time: f64,
    committed_in_transition: bool,
    committed_rising: bool,
    committed_ku_start: f64,
    committed_kd_start: f64,
    /// Trial step switching state (computed during transient step, committed on accept).
    trial_t: f64,
    trial_vin: f64,
    trial_raw_high: bool,
    trial_high: bool,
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

        let rising_sw = extract_switch_table(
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
        let falling_sw = extract_switch_table(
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
            submodels,
            rising_sw,
            falling_sw,
            committed_t: 0.0,
            committed_vin: 0.0,
            committed_raw_high: false,
            committed_high: false,
            committed_trig_time: 0.0,
            committed_in_transition: false,
            committed_rising: false,
            committed_ku_start: 0.0,
            committed_kd_start: 1.0,
            trial_t: 0.0,
            trial_vin: 0.0,
            trial_raw_high: false,
            trial_high: false,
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
        let tau = (t - trig_time).max(0.0);
        let (ku_tab, kd_tab) = if rising {
            self.rising_sw.eval(tau)
        } else {
            self.falling_sw.eval(tau)
        };
        if rising {
            (ku_start + (1.0 - ku_start) * ku_tab, kd_start * kd_tab)
        } else {
            (ku_start * ku_tab, kd_start + (1.0 - kd_start) * kd_tab)
        }
    }

    pub fn init_from_dc(&mut self, sol: &[f64]) {
        let vin = self.input_voltage(sol);
        let raw_high = vin >= 0.5;
        let high = self.apply_polarity(raw_high);
        let (ku0, kd0) = if high { (1.0, 0.0) } else { (0.0, 1.0) };
        self.committed_t = 0.0;
        self.committed_vin = vin;
        self.committed_raw_high = raw_high;
        self.committed_high = high;
        self.committed_in_transition = false;
        self.committed_trig_time = 0.0;
        self.committed_rising = high;
        self.committed_ku_start = ku0;
        self.committed_kd_start = kd0;

        self.trial_t = 0.0;
        self.trial_vin = vin;
        self.trial_raw_high = raw_high;
        self.trial_high = high;
        self.trial_in_transition = false;
        self.trial_trig_time = 0.0;
        self.trial_rising = high;
        self.trial_ku_start = ku0;
        self.trial_kd_start = kd0;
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
            self.trial_high = high;
            self.trial_in_transition = false;
            self.trial_trig_time = t;
            self.trial_rising = high;
            let (ku0, kd0) = if high { (1.0, 0.0) } else { (0.0, 1.0) };
            self.trial_ku_start = ku0;
            self.trial_kd_start = kd0;
            return (0.0, 0.0);
        }

        // Detect logic edge relative to committed state with sub-step crossing interpolation
        if high != self.committed_high {
            let v_th = if raw_high { 0.8 } else { 0.2 };
            let dv = vin - self.committed_vin;
            let frac = if dv.abs() > 1e-18 {
                ((v_th - self.committed_vin) / dv).clamp(0.0, 1.0)
            } else {
                1.0
            };
            let t_cross = self.committed_t + frac * (t - self.committed_t);
            let (ku_prev, kd_prev) = if self.committed_in_transition {
                self.eval_transition_ku_kd(
                    self.committed_rising,
                    self.committed_trig_time,
                    self.committed_ku_start,
                    self.committed_kd_start,
                    t_cross,
                )
            } else if self.committed_high {
                (1.0, 0.0)
            } else {
                (0.0, 1.0)
            };

            self.trial_raw_high = raw_high;
            self.trial_high = high;
            self.trial_in_transition = true;
            self.trial_rising = high;
            self.trial_trig_time = t_cross;
            self.trial_ku_start = ku_prev;
            self.trial_kd_start = kd_prev;
        } else {
            self.trial_raw_high = self.committed_raw_high;
            self.trial_high = self.committed_high;
            self.trial_in_transition = self.committed_in_transition;
            self.trial_rising = self.committed_rising;
            self.trial_trig_time = self.committed_trig_time;
            self.trial_ku_start = self.committed_ku_start;
            self.trial_kd_start = self.committed_kd_start;
        }

        if !self.trial_in_transition {
            let ku = if self.trial_high && self.has_pullup {
                1.0
            } else {
                0.0
            };
            let kd = if !self.trial_high && self.has_pulldown {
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
        let ku = if self.has_pullup { ku_raw } else { 0.0 };
        let kd = if self.has_pulldown { kd_raw } else { 0.0 };
        (ku, kd)
    }

    pub fn accept_step(&mut self) {
        self.committed_t = self.trial_t;
        self.committed_vin = self.trial_vin;
        self.committed_raw_high = self.trial_raw_high;
        self.committed_high = self.trial_high;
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
        let i_eq = i_ab - g * v_ab;
        if !a.is_ground() {
            let ia = a.index() - 1;
            tb.add(ia, ia, g);
            if !b.is_ground() {
                tb.add(ia, b.index() - 1, -g);
            }
            rhs[ia] -= i_eq;
        }
        if !b.is_ground() {
            let ib = b.index() - 1;
            tb.add(ib, ib, g);
            if !a.is_ground() {
                tb.add(ib, a.index() - 1, -g);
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

        // 2. Pulldown: I_into_pad = Kd * I_pd(V_pad - V_pd), flows pad -> nd_pd
        if kd > 0.0 && !self.pulldown.is_empty() {
            let v_tab = v_pad - v_pd;
            let (i_raw, g_raw) = self.pulldown.eval(v_tab);
            Self::stamp_nonlinear_branch(
                tb,
                rhs,
                self.nd_pad,
                nd_pd,
                v_tab,
                kd * i_raw,
                kd * g_raw,
            );
        }

        // 3. Pullup: I_into_pad = Ku * I_pu(V_pu - V_pad), flows pad -> nd_pu;
        //    d(I_into_pad)/d(V_pad - V_pu) = -Ku * dI_pu/dV_table >= 0
        if ku > 0.0 && !self.pullup.is_empty() {
            let v_tab = v_pu - v_pad;
            let (i_raw, g_raw) = self.pullup.eval(v_tab);
            Self::stamp_nonlinear_branch(
                tb,
                rhs,
                self.nd_pad,
                nd_pu,
                v_pad - v_pu,
                ku * i_raw,
                -ku * g_raw,
            );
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
                    if w > 0.0 {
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
                    if w > 0.0 {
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
