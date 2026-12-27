// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::{HashMap, HashSet};

use rayon::prelude::*;
use sisim_ir::{
    DeviceKind, IbisBufferDev, NodeId, ProbeExpr, ProbeSpec, RlgcLineDev, SParamDev, SimJob,
    WaveSample, Waveform,
};
use sisim_linalg::{CscMatrix, TripletBuilder};
use sisim_source::code::{E_FIT_FAILED, W_PASSIVITY_ENFORCED};
use sisim_source::{Diagnostic, Origin};

use crate::foster::FosterBank;
use crate::ibis_buffer::IbisRuntime;
use crate::parallel::par_enabled;
use crate::sparam::SParamRuntime;
use crate::tline_ideal::IdealTLineRuntime;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StepMethod {
    BackwardEuler { h: f64 },
    Trapezoidal { h: f64 },
    Gear2 { h: f64, h_prev: f64 },
}

impl StepMethod {
    pub fn h(self) -> f64 {
        match self {
            Self::BackwardEuler { h } | Self::Trapezoidal { h } | Self::Gear2 { h, .. } => h,
        }
    }

    /// Derivative operator coefficients `dy/dt|_{n+1} = a0 * y_{n+1} + b_hist`.
    /// For Trap: `y'_{n+1} = (2/h)*(y_{n+1} - y_n) - y'_n`.
    /// For BE:   `y'_{n+1} = (1/h)*(y_{n+1} - y_n)`.
    /// For Gear2 (variable step `r = h / h_prev`):
    ///   `y'_{n+1} = a0 * y_{n+1} + a1 * y_n + a2 * y_{n-1}`.
    #[inline]
    pub fn deriv_coeffs(self, y_n: f64, y_nm1: f64, dy_n: f64) -> (f64, f64) {
        match self {
            Self::BackwardEuler { h } => {
                let a0 = 1.0 / h;
                (a0, -a0 * y_n)
            }
            Self::Trapezoidal { h } => {
                let a0 = 2.0 / h;
                (a0, -a0 * y_n - dy_n)
            }
            Self::Gear2 { h, h_prev } => {
                let r = (h / h_prev.max(1e-30)).clamp(0.05, 20.0);
                let inv = 1.0 / (h * (1.0 + r));
                let a0 = (1.0 + 2.0 * r) * inv;
                let a1 = -(1.0 + r) / h;
                let a2 = (r * r) * inv;
                (a0, a1 * y_n + a2 * y_nm1)
            }
        }
    }
}

#[derive(Debug, Clone)]
pub struct ResistorElem {
    pub n1: NodeId,
    pub n2: NodeId,
    pub g: f64,
}

#[derive(Debug, Clone)]
pub struct CapacitorElem {
    pub n1: NodeId,
    pub n2: NodeId,
    pub c: f64,
    pub ic: Option<f64>,
    pub v_n: f64,
    pub v_nm1: f64,
    pub i_n: f64,
    pub v_hist_h: f64,
}

#[derive(Debug, Clone)]
pub struct InductorElem {
    pub name: String,
    pub n1: NodeId,
    pub n2: NodeId,
    pub l: f64,
    pub ic: Option<f64>,
    pub br: usize,
    pub phi_n: f64,
    pub phi_nm1: f64,
    pub v_n: f64,
}

#[derive(Debug, Clone)]
pub struct VSourceElem {
    pub name: String,
    pub n_pos: NodeId,
    pub n_neg: NodeId,
    pub dc: f64,
    pub waveform: Waveform,
    pub rout: f64,
    pub br: usize,
    pub scale: f64,
}

#[derive(Debug, Clone)]
pub struct ISourceElem {
    pub n_pos: NodeId,
    pub n_neg: NodeId,
    pub dc: f64,
    pub waveform: Waveform,
}

#[derive(Debug, Clone)]
pub struct VcvsElem {
    pub n_pos: NodeId,
    pub n_neg: NodeId,
    pub nc_pos: NodeId,
    pub nc_neg: NodeId,
    pub gain: f64,
    pub br: usize,
}

#[derive(Debug, Clone)]
pub struct VccsElem {
    pub n_pos: NodeId,
    pub n_neg: NodeId,
    pub nc_pos: NodeId,
    pub nc_neg: NodeId,
    pub gm: f64,
}

#[derive(Debug, Clone)]
pub struct CccsElem {
    pub n_pos: NodeId,
    pub n_neg: NodeId,
    pub ctrl_br: usize,
    pub gain: f64,
}

#[derive(Debug, Clone)]
pub struct CcvsElem {
    pub n_pos: NodeId,
    pub n_neg: NodeId,
    pub ctrl_br: usize,
    pub rm: f64,
    pub br: usize,
}

#[derive(Debug, Clone)]
pub struct RlgcSeriesSection {
    pub n_lines: usize,
    pub left_nodes: Vec<NodeId>,
    pub right_nodes: Vec<NodeId>,
    pub branch_vars: Vec<usize>,
    /// Segment resistance `R0 * dz` (N x N row-major).
    pub r_seg: Vec<f64>,
    /// Segment inductance `L0 * dz` (N x N row-major).
    pub l_seg: Vec<f64>,
    pub phi_n: Vec<f64>,
    pub phi_nm1: Vec<f64>,
    pub v_n: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct RlgcShuntGroup {
    pub n_lines: usize,
    pub nodes: Vec<NodeId>,
    pub ref_node: NodeId,
    /// Segment shunt conductance `w * G0` (N x N row-major).
    pub g_seg: Vec<f64>,
    /// Segment shunt Maxwell capacitance `w * C0` (N x N row-major).
    pub c_seg: Vec<f64>,
    pub q_n: Vec<f64>,
    pub q_nm1: Vec<f64>,
    pub i_n: Vec<f64>,
}

/// Elements whose currents are computed without an MNA branch variable.
#[derive(Clone, Copy)]
pub(crate) enum CurrentIndex {
    Nonlinear(usize),
    Resistor(usize),
    Capacitor(usize),
    Source(usize),
    Vccs(usize),
    Cccs(usize),
}

/// Complete compiled MNA circuit representation ready for DCOP and Transient solvers.
pub struct EngineCircuit {
    pub(crate) behavior: Vec<crate::behavior::Source>,
    pub bias_time: f64,
    pub(crate) basic: Vec<crate::basic::Runtime>,
    pub num_nodes: usize,
    pub num_vars: usize,
    pub var_names: Vec<String>,
    pub branch_by_name: HashMap<String, usize>,
    pub(crate) current_index: HashMap<String, CurrentIndex>,
    pub resistors: Vec<ResistorElem>,
    pub capacitors: Vec<CapacitorElem>,
    pub inductors: Vec<InductorElem>,
    /// Mutual inductance pairs `(ind_idx_1, ind_idx_2, M_12)`.
    pub mutuals: Vec<(usize, usize, f64)>,
    pub vsources: Vec<VSourceElem>,
    pub isources: Vec<ISourceElem>,
    pub vcvss: Vec<VcvsElem>,
    pub vccss: Vec<VccsElem>,
    pub cccss: Vec<CccsElem>,
    pub ccvss: Vec<CcvsElem>,
    pub foster: FosterBank,
    pub ideal_tlines: Vec<IdealTLineRuntime>,
    pub sparams: Vec<SParamRuntime>,
    pub rlgc_series: Vec<RlgcSeriesSection>,
    pub rlgc_shunts: Vec<RlgcShuntGroup>,
    pub ibis: Vec<IbisRuntime>,
    pub ic: Vec<(NodeId, f64)>,
    pub nodeset: Vec<(NodeId, f64)>,
    pub gshunt: f64,
    pub has_nonlinear: bool,
    pub has_high_z_source: bool,
    pub ibis_pad_vars: Vec<usize>,
    pub warnings: Vec<Diagnostic>,
    tran_tb: TripletBuilder<f64>,
}

impl EngineCircuit {
    pub fn compile(job: &SimJob) -> Result<Self, Vec<Diagnostic>> {
        let mut node_names: Vec<String> = (1..job.circuit.nodes.num_nodes())
            .map(|i| job.circuit.nodes.name(NodeId(i as u32)).to_string())
            .collect();
        let mut next_node_id: u32 = job.circuit.nodes.num_nodes() as u32;

        let mut alloc_node = |label: String| -> NodeId {
            let id = NodeId(next_node_id);
            next_node_id += 1;
            node_names.push(label);
            id
        };

        // Pass 1: Identify externally voltage-driven nodes (for IBIS POWER=ON detection)
        let mut externally_v_driven: HashSet<NodeId> = HashSet::new();
        for dev in &job.circuit.devices {
            match &dev.kind {
                DeviceKind::VSource { n_pos, n_neg, .. }
                | DeviceKind::Vcvs { n_pos, n_neg, .. }
                | DeviceKind::Ccvs { n_pos, n_neg, .. } => {
                    if !n_pos.is_ground() {
                        externally_v_driven.insert(*n_pos);
                    }
                    if !n_neg.is_ground() {
                        externally_v_driven.insert(*n_neg);
                    }
                }
                _ => {}
            }
        }

        // First allocate any extra internal nodes required by W-lines and IBIS package_rlc
        let mut rlgc_plans: Vec<(String, RlgcLineDev, usize, Vec<Vec<NodeId>>)> = Vec::new();
        #[allow(clippy::type_complexity)]
        let mut ibis_plans: Vec<(
            String,
            IbisBufferDev,
            Option<(NodeId, Option<NodeId>, f64, f64, f64)>,
        )> = Vec::new();

        let tstep_hint = match &job.analysis {
            sisim_ir::Analysis::Tran(t) => Some(t.effective_tmax()),
            _ => None,
        };

        for dev in &job.circuit.devices {
            match &dev.kind {
                DeviceKind::RlgcLine(w) => {
                    if crate::tline_w::is_dispersive_wline(w) {
                        continue;
                    }
                    let max_lc = (0..w.n_lines)
                        .map(|i| {
                            let lii = w.l0[i * w.n_lines + i].max(0.0);
                            let cii = w.c0[i * w.n_lines + i].max(0.0);
                            (lii * cii).sqrt()
                        })
                        .fold(0.0_f64, f64::max);
                    let td = w.length * max_lc;
                    let n_sec = if let Some(ts) = tstep_hint {
                        let est = (td / (ts * 0.5).max(1e-15)).ceil() as usize;
                        est.clamp(16, 48)
                    } else {
                        32
                    };
                    let mut chain: Vec<Vec<NodeId>> = Vec::with_capacity(n_sec + 1);
                    chain.push(w.left_nodes.clone());
                    for s in 1..n_sec {
                        let mut sec_nodes = Vec::with_capacity(w.n_lines);
                        for line in 0..w.n_lines {
                            sec_nodes.push(alloc_node(format!("{}_s{}_l{}", dev.name, s, line)));
                        }
                        chain.push(sec_nodes);
                    }
                    chain.push(w.right_nodes.clone());
                    rlgc_plans.push((dev.name.clone(), w.clone(), n_sec, chain));
                }
                DeviceKind::IbisBuffer(ib) => {
                    if let Some((r_pkg, l_pkg, c_pkg)) = ib.package_rlc {
                        let die_node = alloc_node(format!("{}_die", dev.name));
                        let pkg_mid = if r_pkg > 0.0 && l_pkg > 0.0 {
                            Some(alloc_node(format!("{}_pkg_mid", dev.name)))
                        } else {
                            None
                        };
                        let mut mod_ib = ib.clone();
                        let ext_pad = ib.terminals.nd_pad;
                        mod_ib.terminals.nd_pad = die_node;
                        ibis_plans.push((
                            dev.name.clone(),
                            mod_ib,
                            Some((ext_pad, pkg_mid, r_pkg, l_pkg, c_pkg)),
                        ));
                    } else {
                        ibis_plans.push((dev.name.clone(), ib.clone(), None));
                    }
                }
                _ => {}
            }
        }

        let num_nodes = node_names.len();
        let mut var_names = node_names;
        let mut alloc_branch = |label: String| -> usize {
            let idx = var_names.len();
            var_names.push(label);
            idx
        };

        let mut resistors = Vec::new();
        let mut capacitors = Vec::new();
        let mut inductors = Vec::new();
        let mut ind_by_name: HashMap<String, usize> = HashMap::new();
        let mut pending_mutuals: Vec<(String, String, f64)> = Vec::new();
        let mut vsources = Vec::new();
        let mut isources = Vec::new();
        let mut vcvss = Vec::new();
        let mut vccss = Vec::new();
        let mut pending_cccs: Vec<(String, NodeId, NodeId, String, f64)> = Vec::new();
        let mut pending_ccvs: Vec<(NodeId, NodeId, String, f64, usize)> = Vec::new();
        let mut foster = FosterBank::new();
        let mut ideal_tlines = Vec::new();
        let mut sp_plans: Vec<(String, Origin, &SParamDev, usize)> = Vec::new();
        type WSpPlan<'a> = (
            String,
            Origin,
            Vec<(NodeId, NodeId)>,
            &'a RlgcLineDev,
            usize,
        );
        let mut w_sp_plans: Vec<WSpPlan<'_>> = Vec::new();
        let mut basic = Vec::new();
        let mut behavior = Vec::new();
        let mut current_index = HashMap::new();
        let mut branch_by_name: HashMap<String, usize> = HashMap::new();
        let mut warnings = Vec::new();
        let mut errors = Vec::new();
        let mut has_high_z_source = false;

        // Pass 2: Compile standard devices
        for dev in &job.circuit.devices {
            match &dev.kind {
                DeviceKind::Behavioral {
                    pos,
                    neg,
                    voltage,
                    formula,
                } => {
                    let branch = alloc_branch(format!("i({})", dev.name));
                    branch_by_name.insert(dev.name.clone(), branch);
                    behavior.push(crate::behavior::Source {
                        pos: *pos,
                        neg: *neg,
                        voltage: *voltage,
                        branch,
                        formula: formula.clone(),
                    });
                }
                DeviceKind::Nonlinear(device) => {
                    current_index.insert(
                        dev.name.to_ascii_lowercase(),
                        CurrentIndex::Nonlinear(basic.len()),
                    );
                    basic.push(crate::basic::Runtime::new(*device, job.options.gmin));
                }
                DeviceKind::Resistor { n1, n2, resistance } => {
                    let r = if resistance.abs() < 1e-12 {
                        1e-12_f64.copysign(*resistance)
                    } else {
                        *resistance
                    };
                    current_index.insert(
                        dev.name.to_ascii_lowercase(),
                        CurrentIndex::Resistor(resistors.len()),
                    );
                    resistors.push(ResistorElem {
                        n1: *n1,
                        n2: *n2,
                        g: 1.0 / r,
                    });
                }
                DeviceKind::Capacitor {
                    n1,
                    n2,
                    capacitance,
                    ic,
                } => {
                    current_index.insert(
                        dev.name.to_ascii_lowercase(),
                        CurrentIndex::Capacitor(capacitors.len()),
                    );
                    capacitors.push(CapacitorElem {
                        n1: *n1,
                        n2: *n2,
                        c: *capacitance,
                        ic: *ic,
                        v_n: 0.0,
                        v_nm1: 0.0,
                        i_n: 0.0,
                        v_hist_h: 0.0,
                    });
                }
                DeviceKind::Inductor {
                    n1,
                    n2,
                    inductance,
                    ic,
                } => {
                    let br = alloc_branch(format!("i({})", dev.name));
                    let idx = inductors.len();
                    let lname = dev.name.to_ascii_lowercase();
                    ind_by_name.insert(lname.clone(), idx);
                    branch_by_name.insert(lname, br);
                    inductors.push(InductorElem {
                        name: dev.name.clone(),
                        n1: *n1,
                        n2: *n2,
                        l: *inductance,
                        ic: *ic,
                        br,
                        phi_n: 0.0,
                        phi_nm1: 0.0,
                        v_n: 0.0,
                    });
                }
                DeviceKind::Mutual {
                    l1_name,
                    l2_name,
                    k,
                } => {
                    pending_mutuals.push((
                        l1_name.to_ascii_lowercase(),
                        l2_name.to_ascii_lowercase(),
                        *k,
                    ));
                }
                DeviceKind::VSource {
                    n_pos,
                    n_neg,
                    dc,
                    waveform,
                    rout,
                    ..
                } => {
                    if let Waveform::Pat(p) = waveform
                        && p.has_high_z()
                    {
                        has_high_z_source = true;
                    }
                    let br = alloc_branch(format!("i({})", dev.name));
                    branch_by_name.insert(dev.name.to_ascii_lowercase(), br);
                    vsources.push(VSourceElem {
                        name: dev.name.clone(),
                        n_pos: *n_pos,
                        n_neg: *n_neg,
                        dc: *dc,
                        waveform: waveform.clone(),
                        rout: *rout,
                        br,
                        scale: 1.0,
                    });
                }
                DeviceKind::ISource {
                    n_pos,
                    n_neg,
                    dc,
                    waveform,
                    ..
                } => {
                    current_index.insert(
                        dev.name.to_ascii_lowercase(),
                        CurrentIndex::Source(isources.len()),
                    );
                    isources.push(ISourceElem {
                        n_pos: *n_pos,
                        n_neg: *n_neg,
                        dc: *dc,
                        waveform: waveform.clone(),
                    });
                }
                DeviceKind::Vcvs {
                    n_pos,
                    n_neg,
                    nc_pos,
                    nc_neg,
                    gain,
                } => {
                    let br = alloc_branch(format!("i({})", dev.name));
                    branch_by_name.insert(dev.name.to_ascii_lowercase(), br);
                    vcvss.push(VcvsElem {
                        n_pos: *n_pos,
                        n_neg: *n_neg,
                        nc_pos: *nc_pos,
                        nc_neg: *nc_neg,
                        gain: *gain,
                        br,
                    });
                }
                DeviceKind::Vccs {
                    n_pos,
                    n_neg,
                    nc_pos,
                    nc_neg,
                    gm,
                } => {
                    current_index.insert(
                        dev.name.to_ascii_lowercase(),
                        CurrentIndex::Vccs(vccss.len()),
                    );
                    vccss.push(VccsElem {
                        n_pos: *n_pos,
                        n_neg: *n_neg,
                        nc_pos: *nc_pos,
                        nc_neg: *nc_neg,
                        gm: *gm,
                    });
                }
                DeviceKind::FosterVccs {
                    n_pos,
                    n_neg,
                    nc_pos,
                    nc_neg,
                    k0,
                    k1,
                    terms,
                } => {
                    foster.add_device(*n_pos, *n_neg, *nc_pos, *nc_neg, *k0, *k1, terms);
                }
                DeviceKind::Cccs {
                    n_pos,
                    n_neg,
                    vsource_name,
                    gain,
                } => {
                    pending_cccs.push((
                        dev.name.to_ascii_lowercase(),
                        *n_pos,
                        *n_neg,
                        vsource_name.to_ascii_lowercase(),
                        *gain,
                    ));
                }
                DeviceKind::Ccvs {
                    n_pos,
                    n_neg,
                    vsource_name,
                    rm,
                } => {
                    let br = alloc_branch(format!("i({})", dev.name));
                    branch_by_name.insert(dev.name.to_ascii_lowercase(), br);
                    pending_ccvs.push((*n_pos, *n_neg, vsource_name.to_ascii_lowercase(), *rm, br));
                }
                DeviceKind::IdealTLine {
                    n1_pos,
                    n1_neg,
                    n2_pos,
                    n2_neg,
                    z0,
                    td,
                } => {
                    let br1 = alloc_branch(format!("i({}:1)", dev.name));
                    let br2 = alloc_branch(format!("i({}:2)", dev.name));
                    ideal_tlines.push(IdealTLineRuntime::new(
                        *n1_pos, *n1_neg, *n2_pos, *n2_neg, *z0, *td, br1, br2,
                    ));
                }
                DeviceKind::SParam(sp) => {
                    let mut first_br = 0usize;
                    for k in 0..sp.ports.len() {
                        let br = alloc_branch(format!("i({}:p{})", dev.name, k + 1));
                        if k == 0 {
                            first_br = br;
                        }
                    }
                    sp_plans.push((dev.name.clone(), dev.origin.clone(), sp, first_br));
                }
                DeviceKind::Port(p) => {
                    if let Some(wf) = &p.waveform {
                        if let Waveform::Pat(pat) = wf
                            && pat.has_high_z()
                        {
                            has_high_z_source = true;
                        }
                        if let Some(n_com) = p.n_com {
                            let br_p = alloc_branch(format!("i({}:p)", dev.name));
                            let br_n = alloc_branch(format!("i({}:n)", dev.name));
                            branch_by_name.insert(dev.name.to_ascii_lowercase(), br_p);
                            vsources.push(VSourceElem {
                                name: format!("{}_p", dev.name),
                                n_pos: p.n_pos,
                                n_neg: n_com,
                                dc: wf.dc_value(),
                                waveform: wf.clone(),
                                rout: 0.5 * p.z0,
                                br: br_p,
                                scale: 0.5,
                            });
                            vsources.push(VSourceElem {
                                name: format!("{}_n", dev.name),
                                n_pos: p.n_neg,
                                n_neg: n_com,
                                dc: wf.dc_value(),
                                waveform: wf.clone(),
                                rout: 0.5 * p.z0,
                                br: br_n,
                                scale: -0.5,
                            });
                        } else {
                            let br = alloc_branch(format!("i({})", dev.name));
                            branch_by_name.insert(dev.name.to_ascii_lowercase(), br);
                            vsources.push(VSourceElem {
                                name: dev.name.clone(),
                                n_pos: p.n_pos,
                                n_neg: p.n_neg,
                                dc: wf.dc_value(),
                                waveform: wf.clone(),
                                rout: p.z0,
                                br,
                                scale: 1.0,
                            });
                        }
                    } else if let Some(n_com) = p.n_com {
                        let g = 2.0 / p.z0.max(1e-12);
                        resistors.push(ResistorElem {
                            n1: p.n_pos,
                            n2: n_com,
                            g,
                        });
                        resistors.push(ResistorElem {
                            n1: p.n_neg,
                            n2: n_com,
                            g,
                        });
                    } else {
                        resistors.push(ResistorElem {
                            n1: p.n_pos,
                            n2: p.n_neg,
                            g: 1.0 / p.z0.max(1e-12),
                        });
                    }
                }
                DeviceKind::RlgcLine(w) => {
                    if crate::tline_w::is_dispersive_wline(w) {
                        let mut ports = Vec::with_capacity(2 * w.n_lines);
                        for &nl in &w.left_nodes {
                            ports.push((nl, w.left_ref));
                        }
                        for &nr in &w.right_nodes {
                            ports.push((nr, w.right_ref));
                        }
                        let mut first_br = 0usize;
                        for k in 0..ports.len() {
                            let br = alloc_branch(format!("i({}:p{})", dev.name, k + 1));
                            if k == 0 {
                                first_br = br;
                            }
                        }
                        w_sp_plans.push((dev.name.clone(), dev.origin.clone(), ports, w, first_br));
                    }
                }
                DeviceKind::IbisBuffer(_) => {}
            }
        }

        // Fit all S-parameter blocks (in parallel when running inside a multi-threaded Rayon pool)
        let sp_results: Vec<Result<SParamRuntime, String>> = if par_enabled() && sp_plans.len() > 1
        {
            sp_plans
                .par_iter()
                .map(|(name, _, sp, first_br)| SParamRuntime::build(name.clone(), sp, *first_br))
                .collect()
        } else {
            sp_plans
                .iter()
                .map(|(name, _, sp, first_br)| SParamRuntime::build(name.clone(), sp, *first_br))
                .collect()
        };
        let mut sparams = Vec::with_capacity(sp_results.len() + w_sp_plans.len());
        for ((name, origin, _, _), res) in sp_plans.into_iter().zip(sp_results) {
            match res {
                Ok(rt) => {
                    if rt.delayed.base.report.passivity.enforced {
                        warnings.push(Diagnostic::warning(
                            W_PASSIVITY_ENFORCED,
                            format!(
                                "S-parameter '{}' rational model passivity enforced (max singular value {:.4} -> {:.4}, fit RMS {:.2e})",
                                name,
                                rt.delayed.base.report.passivity.initial_max_sigma,
                                rt.delayed.base.report.passivity.final_max_sigma,
                                rt.delayed.base.report.rms_error
                            ),
                            origin,
                        ));
                    }
                    sparams.push(rt);
                }
                Err(msg) => {
                    errors.push(Diagnostic::error(E_FIT_FAILED, msg, origin));
                }
            }
        }

        // Compile dispersive W-lines into exact causal delayed passive SParamRuntime macromodels
        let w_sp_results: Vec<Result<SParamRuntime, String>> =
            if par_enabled() && w_sp_plans.len() > 1 {
                w_sp_plans
                    .par_iter()
                    .map(|(name, _, ports, w, first_br)| {
                        let net = crate::tline_w::synthesize_wline_network(w, 50.0, tstep_hint);
                        SParamRuntime::build_from_network(
                            name.clone(),
                            ports,
                            &net,
                            None,
                            sisim_fit::DelayHandleMode::On,
                            *first_br,
                        )
                    })
                    .collect()
            } else {
                w_sp_plans
                    .iter()
                    .map(|(name, _, ports, w, first_br)| {
                        let net = crate::tline_w::synthesize_wline_network(w, 50.0, tstep_hint);
                        SParamRuntime::build_from_network(
                            name.clone(),
                            ports,
                            &net,
                            None,
                            sisim_fit::DelayHandleMode::On,
                            *first_br,
                        )
                    })
                    .collect()
            };
        for ((name, origin, _, _, _), res) in w_sp_plans.into_iter().zip(w_sp_results) {
            match res {
                Ok(rt) => {
                    if rt.delayed.base.report.passivity.enforced {
                        warnings.push(Diagnostic::warning(
                            W_PASSIVITY_ENFORCED,
                            format!(
                                "Dispersive W-line '{}' passivity enforced (max sigma {:.4} -> {:.4}, fit RMS {:.2e})",
                                name,
                                rt.delayed.base.report.passivity.initial_max_sigma,
                                rt.delayed.base.report.passivity.final_max_sigma,
                                rt.delayed.base.report.rms_error
                            ),
                            origin,
                        ));
                    }
                    sparams.push(rt);
                }
                Err(msg) => {
                    errors.push(Diagnostic::error(E_FIT_FAILED, msg, origin));
                }
            }
        }

        for source in &behavior {
            for input in &source.formula.inputs {
                if let sisim_ir::Input::Current(name) = input
                    && !branch_by_name.contains_key(name)
                {
                    errors.push(Diagnostic::error(
                        sisim_source::code::E_UNDEF_ELEMENT,
                        format!(
                            "behavioral current control {name} requires a voltage-sensing branch"
                        ),
                        job.analysis_origin.clone(),
                    ));
                }
            }
        }
        if !errors.is_empty() {
            return Err(errors);
        }

        // Resolve mutual inductances
        let mut mutuals = Vec::new();
        for (l1, l2, k) in pending_mutuals {
            if let (Some(&i1), Some(&i2)) = (ind_by_name.get(&l1), ind_by_name.get(&l2)) {
                let m = k * (inductors[i1].l * inductors[i2].l).abs().sqrt();
                mutuals.push((i1, i2, m));
            }
        }

        // Resolve CCCS / CCVS controlling branches
        let mut cccss = Vec::new();
        for (name, np, nn, vname, gain) in pending_cccs {
            if let Some(&ctrl_br) = branch_by_name.get(&vname) {
                current_index.insert(name, CurrentIndex::Cccs(cccss.len()));
                cccss.push(CccsElem {
                    n_pos: np,
                    n_neg: nn,
                    ctrl_br,
                    gain,
                });
            }
        }
        let mut ccvss = Vec::new();
        for (np, nn, vname, rm, br) in pending_ccvs {
            if let Some(&ctrl_br) = branch_by_name.get(&vname) {
                ccvss.push(CcvsElem {
                    n_pos: np,
                    n_neg: nn,
                    ctrl_br,
                    rm,
                    br,
                });
            }
        }

        // Pass 3: Lower W-lines into coupled cascaded pi-sections
        let mut rlgc_series = Vec::new();
        let mut rlgc_shunts = Vec::new();
        for (name, w, n_sec, chain) in rlgc_plans {
            let dz = w.length / (n_sec as f64);
            let n = w.n_lines;

            // Optional high-frequency skin effect estimate added smoothly if Rs is provided
            let r_seg: Vec<f64> = w.r0.iter().map(|&r| r * dz).collect();
            let l_seg: Vec<f64> = w.l0.iter().map(|&l| l * dz).collect();

            for s in 0..n_sec {
                let mut branch_vars = Vec::with_capacity(n);
                for line in 0..n {
                    branch_vars.push(alloc_branch(format!("i({}_s{}_l{})", name, s, line)));
                }
                rlgc_series.push(RlgcSeriesSection {
                    n_lines: n,
                    left_nodes: chain[s].clone(),
                    right_nodes: chain[s + 1].clone(),
                    branch_vars,
                    r_seg: r_seg.clone(),
                    l_seg: l_seg.clone(),
                    phi_n: vec![0.0; n],
                    phi_nm1: vec![0.0; n],
                    v_n: vec![0.0; n],
                });
            }

            // Shunt groups at each node plane 0..=n_sec (weight 0.5 at ends, 1.0 interior)
            for (plane_idx, plane_nodes) in chain.iter().enumerate() {
                let weight = if plane_idx == 0 || plane_idx == n_sec {
                    0.5 * dz
                } else {
                    dz
                };
                let ref_node = if plane_idx == n_sec {
                    w.right_ref
                } else {
                    w.left_ref
                };
                rlgc_shunts.push(RlgcShuntGroup {
                    n_lines: n,
                    nodes: plane_nodes.clone(),
                    ref_node,
                    g_seg: w.g0.iter().map(|&g| g * weight).collect(),
                    c_seg: w.c0.iter().map(|&c| c * weight).collect(),
                    q_n: vec![0.0; n],
                    q_nm1: vec![0.0; n],
                    i_n: vec![0.0; n],
                });
            }
        }

        // Pass 4: Compile IBIS buffers + C_comp + optional package RLC
        let mut ibis_pad_vars = Vec::new();
        let mut ibis_build_inputs: Vec<(String, IbisBufferDev)> =
            Vec::with_capacity(ibis_plans.len());
        for (name, ib_dev, pkg) in ibis_plans {
            let die_node = ib_dev.terminals.nd_pad;
            let corner = ib_dev.corner;
            let model = &ib_dev.model;

            // Optional package RLC between external pad and internal die node
            if let Some((ext_pad, pkg_mid, r_pkg, l_pkg, c_pkg)) = pkg {
                let ref_gnd = ib_dev
                    .terminals
                    .nd_gc
                    .or(ib_dev.terminals.nd_pd)
                    .unwrap_or(NodeId::GROUND);
                if c_pkg > 0.0 {
                    capacitors.push(CapacitorElem {
                        n1: ext_pad,
                        n2: ref_gnd,
                        c: c_pkg,
                        ic: None,
                        v_n: 0.0,
                        v_nm1: 0.0,
                        i_n: 0.0,
                        v_hist_h: 0.0,
                    });
                }
                if let Some(mid) = pkg_mid {
                    resistors.push(ResistorElem {
                        n1: ext_pad,
                        n2: mid,
                        g: 1.0 / r_pkg,
                    });
                    let br = alloc_branch(format!("i({}_lpkg)", name));
                    inductors.push(InductorElem {
                        name: format!("{}_lpkg", name),
                        n1: mid,
                        n2: die_node,
                        l: l_pkg,
                        ic: None,
                        br,
                        phi_n: 0.0,
                        phi_nm1: 0.0,
                        v_n: 0.0,
                    });
                } else if r_pkg > 0.0 {
                    resistors.push(ResistorElem {
                        n1: ext_pad,
                        n2: die_node,
                        g: 1.0 / r_pkg,
                    });
                } else if l_pkg > 0.0 {
                    let br = alloc_branch(format!("i({}_lpkg)", name));
                    inductors.push(InductorElem {
                        name: format!("{}_lpkg", name),
                        n1: ext_pad,
                        n2: die_node,
                        l: l_pkg,
                        ic: None,
                        br,
                        phi_n: 0.0,
                        phi_nm1: 0.0,
                        v_n: 0.0,
                    });
                } else {
                    resistors.push(ResistorElem {
                        n1: ext_pad,
                        n2: die_node,
                        g: 1e9,
                    });
                }
            }

            // Instantiate C_comp (split rails if specified, otherwise total C_comp to GND clamp/pulldown ref)
            let (c_pu, c_pd, c_pc, c_gc) = model.split_c_comp(corner);
            let has_split = (c_pu + c_pd + c_pc + c_gc) > 0.0;
            if has_split {
                let rails = [
                    (c_pu, ib_dev.terminals.nd_pu.unwrap_or(NodeId::GROUND)),
                    (c_pd, ib_dev.terminals.nd_pd.unwrap_or(NodeId::GROUND)),
                    (
                        c_pc,
                        ib_dev
                            .terminals
                            .nd_pc
                            .or(ib_dev.terminals.nd_pu)
                            .unwrap_or(NodeId::GROUND),
                    ),
                    (
                        c_gc,
                        ib_dev
                            .terminals
                            .nd_gc
                            .or(ib_dev.terminals.nd_pd)
                            .unwrap_or(NodeId::GROUND),
                    ),
                ];
                for (cval, rail) in rails {
                    if cval > 0.0 {
                        capacitors.push(CapacitorElem {
                            n1: die_node,
                            n2: rail,
                            c: cval,
                            ic: None,
                            v_n: 0.0,
                            v_nm1: 0.0,
                            i_n: 0.0,
                            v_hist_h: 0.0,
                        });
                    }
                }
            } else {
                let c_tot = model.total_c_comp(corner);
                if c_tot > 0.0 {
                    let rail = ib_dev
                        .terminals
                        .nd_gc
                        .or(ib_dev.terminals.nd_pd)
                        .unwrap_or(NodeId::GROUND);
                    capacitors.push(CapacitorElem {
                        n1: die_node,
                        n2: rail,
                        c: c_tot,
                        ic: None,
                        v_n: 0.0,
                        v_nm1: 0.0,
                        i_n: 0.0,
                        v_hist_h: 0.0,
                    });
                }
            }

            if !die_node.is_ground() {
                ibis_pad_vars.push(die_node.index() - 1);
            }
            ibis_build_inputs.push((name, ib_dev));
        }

        let ibis: Vec<IbisRuntime> = if par_enabled() && ibis_build_inputs.len() >= 8 {
            ibis_build_inputs
                .into_par_iter()
                .map(|(name, ib_dev)| IbisRuntime::build(name, &ib_dev, &externally_v_driven))
                .collect()
        } else {
            ibis_build_inputs
                .into_iter()
                .map(|(name, ib_dev)| IbisRuntime::build(name, &ib_dev, &externally_v_driven))
                .collect()
        };

        let num_vars = var_names.len();
        let has_nonlinear = !behavior.is_empty() || !ibis.is_empty() || !basic.is_empty();
        let tran_tb = TripletBuilder::with_capacity(num_vars, num_vars * 8);

        Ok(Self {
            num_nodes,
            num_vars,
            var_names,
            branch_by_name,
            current_index,
            resistors,
            capacitors,
            inductors,
            mutuals,
            vsources,
            isources,
            vcvss,
            vccss,
            cccss,
            ccvss,
            foster,
            ideal_tlines,
            sparams,
            rlgc_series,
            rlgc_shunts,
            ibis,
            ic: job.circuit.ic.clone(),
            nodeset: job.circuit.nodeset.clone(),
            gshunt: job.options.gshunt,
            bias_time: match &job.analysis {
                sisim_ir::Analysis::Tran(t) => t.simstart,
                _ => 0.,
            },
            has_nonlinear,
            basic,
            behavior,
            has_high_z_source,
            ibis_pad_vars,
            warnings,
            tran_tb,
        })
    }

    #[inline]
    pub fn node_v(sol: &[f64], nid: NodeId) -> f64 {
        if nid.is_ground() {
            0.0
        } else {
            sol[nid.index() - 1]
        }
    }

    #[inline]
    fn stamp_conductance(tb: &mut TripletBuilder<f64>, n1: NodeId, n2: NodeId, g: f64) {
        if g == 0.0 {
            return;
        }
        if !n1.is_ground() {
            let i1 = n1.index() - 1;
            tb.add(i1, i1, g);
            if !n2.is_ground() {
                tb.add(i1, n2.index() - 1, -g);
            }
        }
        if !n2.is_ground() {
            let i2 = n2.index() - 1;
            tb.add(i2, i2, g);
            if !n1.is_ground() {
                tb.add(i2, n1.index() - 1, -g);
            }
        }
    }

    fn stamp_static_linear(&self, tb: &mut TripletBuilder<f64>, extra_gmin: f64) {
        for r in &self.resistors {
            Self::stamp_conductance(tb, r.n1, r.n2, r.g);
        }
        for g in &self.vccss {
            if !g.n_pos.is_ground() {
                let rp = g.n_pos.index() - 1;
                if !g.nc_pos.is_ground() {
                    tb.add(rp, g.nc_pos.index() - 1, g.gm);
                }
                if !g.nc_neg.is_ground() {
                    tb.add(rp, g.nc_neg.index() - 1, -g.gm);
                }
            }
            if !g.n_neg.is_ground() {
                let rn = g.n_neg.index() - 1;
                if !g.nc_pos.is_ground() {
                    tb.add(rn, g.nc_pos.index() - 1, -g.gm);
                }
                if !g.nc_neg.is_ground() {
                    tb.add(rn, g.nc_neg.index() - 1, g.gm);
                }
            }
        }
        for e in &self.vcvss {
            if !e.n_pos.is_ground() {
                tb.add(e.n_pos.index() - 1, e.br, 1.0);
                tb.add(e.br, e.n_pos.index() - 1, 1.0);
            }
            if !e.n_neg.is_ground() {
                tb.add(e.n_neg.index() - 1, e.br, -1.0);
                tb.add(e.br, e.n_neg.index() - 1, -1.0);
            }
            if !e.nc_pos.is_ground() {
                tb.add(e.br, e.nc_pos.index() - 1, -e.gain);
            }
            if !e.nc_neg.is_ground() {
                tb.add(e.br, e.nc_neg.index() - 1, e.gain);
            }
        }
        for f in &self.cccss {
            if !f.n_pos.is_ground() {
                tb.add(f.n_pos.index() - 1, f.ctrl_br, f.gain);
            }
            if !f.n_neg.is_ground() {
                tb.add(f.n_neg.index() - 1, f.ctrl_br, -f.gain);
            }
        }
        for h in &self.ccvss {
            if !h.n_pos.is_ground() {
                tb.add(h.n_pos.index() - 1, h.br, 1.0);
                tb.add(h.br, h.n_pos.index() - 1, 1.0);
            }
            if !h.n_neg.is_ground() {
                tb.add(h.n_neg.index() - 1, h.br, -1.0);
                tb.add(h.br, h.n_neg.index() - 1, -1.0);
            }
            tb.add(h.br, h.ctrl_br, -h.rm);
        }

        let g_diag = self.gshunt + extra_gmin;
        if g_diag > 0.0 {
            for i in 0..self.num_nodes {
                tb.add(i, i, g_diag);
            }
        }
    }

    fn stamp_sources(
        &self,
        t: f64,
        is_dc: bool,
        src_scale: f64,
        tb: &mut TripletBuilder<f64>,
        rhs: &mut [f64],
    ) {
        for v in &self.vsources {
            let sample: WaveSample = if is_dc {
                let s = v.waveform.eval(self.bias_time);
                if matches!(v.waveform, Waveform::Dc(_)) {
                    WaveSample::voltage(v.dc)
                } else {
                    s
                }
            } else {
                v.waveform.eval(t)
            };

            if !v.n_pos.is_ground() {
                tb.add(v.n_pos.index() - 1, v.br, 1.0);
            }
            if !v.n_neg.is_ground() {
                tb.add(v.n_neg.index() - 1, v.br, -1.0);
            }

            if sample.high_z {
                // High-Z state (PAT 'Z'): open circuit I_br = 0
                tb.add(v.br, v.br, 1.0);
            } else {
                if !v.n_pos.is_ground() {
                    tb.add(v.br, v.n_pos.index() - 1, 1.0);
                }
                if !v.n_neg.is_ground() {
                    tb.add(v.br, v.n_neg.index() - 1, -1.0);
                }
                if v.rout > 0.0 {
                    tb.add(v.br, v.br, -v.rout);
                }
                rhs[v.br] += sample.value * v.scale * src_scale;
            }
        }

        for isrc in &self.isources {
            let val = if is_dc {
                if matches!(isrc.waveform, Waveform::Dc(_)) {
                    isrc.dc
                } else {
                    isrc.waveform.eval(self.bias_time).value
                }
            } else {
                isrc.waveform.eval(t).value
            } * src_scale;
            if !isrc.n_pos.is_ground() {
                rhs[isrc.n_pos.index() - 1] -= val;
            }
            if !isrc.n_neg.is_ground() {
                rhs[isrc.n_neg.index() - 1] += val;
            }
        }
    }

    /// Assemble full DC operating point MNA system `A * x = rhs` at Newton iterate `sol`.
    pub fn assemble_dc(
        &mut self,
        sol: &[f64],
        src_scale: f64,
        extra_gmin: f64,
        apply_ic: bool,
    ) -> (CscMatrix<f64>, Vec<f64>) {
        let mut tb = TripletBuilder::with_capacity(self.num_vars, self.num_vars * 8);
        let mut rhs = vec![0.0_f64; self.num_vars];

        for device in &self.basic {
            device.stamp(sol, &mut tb, &mut rhs, None);
        }
        for source in &self.behavior {
            let (slopes, offset) = source.linearize(sol, self.bias_time, &self.branch_by_name);
            source.stamp(source.branch, &slopes, &self.branch_by_name, &mut tb);
            rhs[source.branch] += offset;
        }
        self.stamp_static_linear(&mut tb, extra_gmin);
        self.stamp_sources(0.0, true, src_scale, &mut tb, &mut rhs);

        // Inductors are DC shorts: V(n1) - V(n2) = 0
        for ind in &self.inductors {
            if !ind.n1.is_ground() {
                tb.add(ind.n1.index() - 1, ind.br, 1.0);
                tb.add(ind.br, ind.n1.index() - 1, 1.0);
            }
            if !ind.n2.is_ground() {
                tb.add(ind.n2.index() - 1, ind.br, -1.0);
                tb.add(ind.br, ind.n2.index() - 1, -1.0);
            }
        }

        // RLGC W-line DC: series R_seg (or short if lossless) + shunt G_seg
        for sec in &self.rlgc_series {
            let n = sec.n_lines;
            for i in 0..n {
                let br = sec.branch_vars[i];
                let nl = sec.left_nodes[i];
                let nr = sec.right_nodes[i];
                if !nl.is_ground() {
                    tb.add(nl.index() - 1, br, 1.0);
                    tb.add(br, nl.index() - 1, 1.0);
                }
                if !nr.is_ground() {
                    tb.add(nr.index() - 1, br, -1.0);
                    tb.add(br, nr.index() - 1, -1.0);
                }
                for j in 0..n {
                    let rij = sec.r_seg[i * n + j];
                    if rij != 0.0 {
                        tb.add(br, sec.branch_vars[j], -rij);
                    }
                }
            }
        }
        for sh in &self.rlgc_shunts {
            let n = sh.n_lines;
            for i in 0..n {
                let ni = sh.nodes[i];
                for j in 0..n {
                    let gij = sh.g_seg[i * n + j];
                    if gij == 0.0 {
                        continue;
                    }
                    let nj = sh.nodes[j];
                    Self::stamp_shunt_entry(&mut tb, ni, nj, sh.ref_node, gij);
                }
            }
        }

        self.foster.stamp_dc(&mut tb);
        for tl in &self.ideal_tlines {
            tl.stamp_dc(&mut tb);
        }
        for sp in &self.sparams {
            sp.stamp_dc(&mut tb, &mut rhs);
        }
        for ib in &mut self.ibis {
            ib.stamp(sol, 0.0, true, src_scale, &mut tb, &mut rhs);
        }

        if apply_ic {
            const G_IC: f64 = 1e6;
            for &(nid, val) in &self.ic {
                if !nid.is_ground() {
                    let idx = nid.index() - 1;
                    tb.add(idx, idx, G_IC);
                    rhs[idx] += G_IC * val * src_scale;
                }
            }
        }

        (tb.build_csc(), rhs)
    }

    #[inline]
    fn stamp_shunt_entry(
        tb: &mut TripletBuilder<f64>,
        ni: NodeId,
        nj: NodeId,
        nref: NodeId,
        val: f64,
    ) {
        // Current `val * (V_j - V_ref)` leaves `ni` and enters `nref`
        if !ni.is_ground() {
            let ri = ni.index() - 1;
            if !nj.is_ground() {
                tb.add(ri, nj.index() - 1, val);
            }
            if !nref.is_ground() {
                tb.add(ri, nref.index() - 1, -val);
            }
        }
        if !nref.is_ground() {
            let rr = nref.index() - 1;
            if !nj.is_ground() {
                tb.add(rr, nj.index() - 1, -val);
            }
            if !nref.is_ground() {
                tb.add(rr, nref.index() - 1, val);
            }
        }
    }

    /// Initialize all dynamic element states from DC operating point `sol` (or `uic`).
    pub fn init_from_dc(&mut self, sol: &[f64], uic: bool) {
        for device in &mut self.basic {
            device.init(sol);
        }
        for c in &mut self.capacitors {
            let v0 = if uic {
                c.ic.unwrap_or_else(|| Self::node_v(sol, c.n1) - Self::node_v(sol, c.n2))
            } else {
                Self::node_v(sol, c.n1) - Self::node_v(sol, c.n2)
            };
            c.v_n = v0;
            c.v_nm1 = v0;
            c.i_n = 0.0;
        }
        // Compute initial inductor fluxes `phi_i = L_i * I_i + sum M_ij * I_j`
        let n_ind = self.inductors.len();
        let mut init_i = vec![0.0_f64; n_ind];
        for (idx, ind) in self.inductors.iter().enumerate() {
            init_i[idx] = if uic {
                ind.ic.unwrap_or(sol[ind.br])
            } else {
                sol[ind.br]
            };
        }
        for (idx, ind) in self.inductors.iter_mut().enumerate() {
            ind.phi_n = ind.l * init_i[idx];
            ind.v_n = 0.0;
        }
        for &(i1, i2, m) in &self.mutuals {
            self.inductors[i1].phi_n += m * init_i[i2];
            self.inductors[i2].phi_n += m * init_i[i1];
        }
        for ind in &mut self.inductors {
            ind.phi_nm1 = ind.phi_n;
        }

        // RLGC sections
        for sec in &mut self.rlgc_series {
            let n = sec.n_lines;
            for i in 0..n {
                let mut phi = 0.0;
                for j in 0..n {
                    phi += sec.l_seg[i * n + j] * sol[sec.branch_vars[j]];
                }
                sec.phi_n[i] = phi;
                sec.phi_nm1[i] = phi;
                sec.v_n[i] = 0.0;
            }
        }
        for sh in &mut self.rlgc_shunts {
            let n = sh.n_lines;
            let vref = Self::node_v(sol, sh.ref_node);
            for i in 0..n {
                let mut q = 0.0;
                for j in 0..n {
                    q += sh.c_seg[i * n + j] * (Self::node_v(sol, sh.nodes[j]) - vref);
                }
                sh.q_n[i] = q;
                sh.q_nm1[i] = q;
                sh.i_n[i] = 0.0;
            }
        }

        self.foster.init_from_dc(sol);
        for tl in &mut self.ideal_tlines {
            tl.init_from_dc(sol);
        }
        for sp in &mut self.sparams {
            sp.init_from_dc(sol);
        }
        for ib in &mut self.ibis {
            ib.init_from_dc(sol);
        }
    }

    /// Precompute step-size-dependent history quantities once per trial time step `(t_next, h)`.
    pub fn prepare_tran_step(&mut self, t_next: f64, h: f64) {
        if par_enabled() && !self.foster.is_empty() && !self.sparams.is_empty() {
            let foster = &mut self.foster;
            let sparams = &mut self.sparams;
            rayon::join(
                || foster.prepare_step(h),
                || {
                    for sp in sparams {
                        sp.prepare_step(t_next, h);
                    }
                },
            );
        } else {
            self.foster.prepare_step(h);
            for sp in &mut self.sparams {
                sp.prepare_step(t_next, h);
            }
        }
    }

    /// Assemble transient MNA system `A * x = rhs` at `t_next` for Newton iterate `sol`.
    pub fn assemble_tran(
        &mut self,
        t_next: f64,
        method: StepMethod,
        sol: &[f64],
    ) -> (CscMatrix<f64>, Vec<f64>) {
        let h = method.h();
        let mut tb = std::mem::take(&mut self.tran_tb);
        tb.n = self.num_vars;
        tb.clear();
        let mut rhs = vec![0.0_f64; self.num_vars];

        for device in &self.basic {
            device.stamp(sol, &mut tb, &mut rhs, Some(method));
        }
        for source in &self.behavior {
            let (slopes, offset) = source.linearize(sol, t_next, &self.branch_by_name);
            source.stamp(source.branch, &slopes, &self.branch_by_name, &mut tb);
            rhs[source.branch] += offset;
        }
        self.stamp_static_linear(&mut tb, 0.0);
        self.stamp_sources(t_next, false, 1.0, &mut tb, &mut rhs);

        // Capacitors: i_{n+1} = C * (a0 * v_{n+1} + b_hist)
        for c in &self.capacitors {
            let (a0, b_hist) = method.deriv_coeffs(c.v_n, c.v_nm1, c.i_n / c.c.max(1e-30));
            let g_eq = c.c * a0;
            let i_hist = c.c * b_hist;
            Self::stamp_conductance(&mut tb, c.n1, c.n2, g_eq);
            if !c.n1.is_ground() {
                rhs[c.n1.index() - 1] -= i_hist;
            }
            if !c.n2.is_ground() {
                rhs[c.n2.index() - 1] += i_hist;
            }
        }

        // Inductors + Mutuals: V(n1) - V(n2) - a0 * Phi_{n+1} = b_hist
        for ind in &self.inductors {
            let (a0, b_hist) = method.deriv_coeffs(ind.phi_n, ind.phi_nm1, ind.v_n);
            if !ind.n1.is_ground() {
                tb.add(ind.n1.index() - 1, ind.br, 1.0);
                tb.add(ind.br, ind.n1.index() - 1, 1.0);
            }
            if !ind.n2.is_ground() {
                tb.add(ind.n2.index() - 1, ind.br, -1.0);
                tb.add(ind.br, ind.n2.index() - 1, -1.0);
            }
            tb.add(ind.br, ind.br, -a0 * ind.l);
            rhs[ind.br] += b_hist;
        }
        if !self.mutuals.is_empty() {
            let (a0, _) = method.deriv_coeffs(0.0, 0.0, 0.0);
            for &(i1, i2, m) in &self.mutuals {
                let br1 = self.inductors[i1].br;
                let br2 = self.inductors[i2].br;
                tb.add(br1, br2, -a0 * m);
                tb.add(br2, br1, -a0 * m);
            }
        }

        // RLGC W-line series & shunt companion stamps
        for sec in &self.rlgc_series {
            let n = sec.n_lines;
            for i in 0..n {
                let br = sec.branch_vars[i];
                let nl = sec.left_nodes[i];
                let nr = sec.right_nodes[i];
                let (a0, b_hist) = method.deriv_coeffs(sec.phi_n[i], sec.phi_nm1[i], sec.v_n[i]);
                if !nl.is_ground() {
                    tb.add(nl.index() - 1, br, 1.0);
                    tb.add(br, nl.index() - 1, 1.0);
                }
                if !nr.is_ground() {
                    tb.add(nr.index() - 1, br, -1.0);
                    tb.add(br, nr.index() - 1, -1.0);
                }
                for j in 0..n {
                    let z = sec.r_seg[i * n + j] + a0 * sec.l_seg[i * n + j];
                    if z != 0.0 {
                        tb.add(br, sec.branch_vars[j], -z);
                    }
                }
                rhs[br] += b_hist;
            }
        }
        for sh in &self.rlgc_shunts {
            let n = sh.n_lines;
            for i in 0..n {
                let ni = sh.nodes[i];
                let (a0, b_hist) = method.deriv_coeffs(sh.q_n[i], sh.q_nm1[i], sh.i_n[i]);
                for j in 0..n {
                    let y = sh.g_seg[i * n + j] + a0 * sh.c_seg[i * n + j];
                    if y != 0.0 {
                        Self::stamp_shunt_entry(&mut tb, ni, sh.nodes[j], sh.ref_node, y);
                    }
                }
                if !ni.is_ground() {
                    rhs[ni.index() - 1] -= b_hist;
                }
                if !sh.ref_node.is_ground() {
                    rhs[sh.ref_node.index() - 1] += b_hist;
                }
            }
        }

        self.foster.stamp_tran(h, &mut tb, &mut rhs);
        for tl in &self.ideal_tlines {
            tl.stamp_tran(t_next, &mut tb, &mut rhs);
        }
        for sp in &self.sparams {
            sp.stamp_tran(&mut tb, &mut rhs);
        }
        for ib in &mut self.ibis {
            ib.stamp(sol, t_next, false, 1.0, &mut tb, &mut rhs);
        }

        let csc = tb.build_csc_cached();
        self.tran_tb = tb;
        (csc, rhs)
    }

    /// Estimate normalized local truncation error `err_ratio` (<= 1.0 means acceptable)
    /// across capacitors and inductors using Milne / second-difference predictor-corrector.
    pub fn estimate_lte_ratio(
        &self,
        sol_new: &[f64],
        method: StepMethod,
        reltol: f64,
        vntol: f64,
        abstol: f64,
        has_prev_step: bool,
    ) -> f64 {
        if !has_prev_step {
            return 0.0;
        }
        let h = method.h();
        let lte_coeff = match method {
            StepMethod::BackwardEuler { .. } => 0.5,
            StepMethod::Trapezoidal { .. } => 1.0 / 12.0,
            StepMethod::Gear2 { .. } => 2.0 / 9.0,
        };
        let mut max_ratio = 0.0_f64;

        for c in &self.capacitors {
            let v_new = Self::node_v(sol_new, c.n1) - Self::node_v(sol_new, c.n2);
            let (a0, b_hist) = method.deriv_coeffs(c.v_n, c.v_nm1, c.i_n / c.c.max(1e-30));
            let dv_new = a0 * v_new + b_hist;
            let dv_old = c.i_n / c.c.max(1e-30);
            // Approximate local voltage error `C * |ddv| * h^2 * coeff` compared to charge tolerance
            let d2v_h2 = (dv_new - dv_old).abs() * h;
            let err_v = lte_coeff * d2v_h2;
            let tol_v = reltol * v_new.abs().max(c.v_n.abs()) + vntol;
            // Relax slightly for tiny parasitic caps (`< 1e-16`)
            let scale = if c.c > 1e-16 { 1.0 } else { 0.0 };
            let r = scale * err_v / (7.0 * tol_v);
            if r > max_ratio {
                max_ratio = r;
            }
        }

        for ind in &self.inductors {
            let i_new = sol_new[ind.br];
            let v_new = Self::node_v(sol_new, ind.n1) - Self::node_v(sol_new, ind.n2);
            let d2phi_h2 = (v_new - ind.v_n).abs() * h;
            let err_i = lte_coeff * d2phi_h2 / ind.l.max(1e-30);
            let tol_i = reltol * i_new.abs() + abstol * 1e6;
            let r = err_i / (7.0 * tol_i);
            if r > max_ratio {
                max_ratio = r;
            }
        }

        max_ratio
    }

    /// Commit accepted transient step `(t_new, sol_new)` across all stateful devices.
    pub fn accept_tran_step(&mut self, t_new: f64, method: StepMethod, sol_new: &[f64]) {
        for device in &mut self.basic {
            device.commit(sol_new, method);
        }
        for c in &mut self.capacitors {
            let v_new = Self::node_v(sol_new, c.n1) - Self::node_v(sol_new, c.n2);
            let (a0, b_hist) = method.deriv_coeffs(c.v_n, c.v_nm1, c.i_n / c.c.max(1e-30));
            let i_new = c.c * (a0 * v_new + b_hist);
            c.v_nm1 = c.v_n;
            c.v_n = v_new;
            c.i_n = i_new;
            c.v_hist_h = method.h();
        }

        let n_ind = self.inductors.len();
        let mut phi_new = vec![0.0_f64; n_ind];
        for (idx, ind) in self.inductors.iter().enumerate() {
            phi_new[idx] = ind.l * sol_new[ind.br];
        }
        for &(i1, i2, m) in &self.mutuals {
            phi_new[i1] += m * sol_new[self.inductors[i2].br];
            phi_new[i2] += m * sol_new[self.inductors[i1].br];
        }
        for (idx, ind) in self.inductors.iter_mut().enumerate() {
            let (a0, b_hist) = method.deriv_coeffs(ind.phi_n, ind.phi_nm1, ind.v_n);
            let v_new = a0 * phi_new[idx] + b_hist;
            ind.phi_nm1 = ind.phi_n;
            ind.phi_n = phi_new[idx];
            ind.v_n = v_new;
        }

        for sec in &mut self.rlgc_series {
            let n = sec.n_lines;
            for i in 0..n {
                let mut phi = 0.0;
                for j in 0..n {
                    phi += sec.l_seg[i * n + j] * sol_new[sec.branch_vars[j]];
                }
                let (a0, b_hist) = method.deriv_coeffs(sec.phi_n[i], sec.phi_nm1[i], sec.v_n[i]);
                let v_new = a0 * phi + b_hist;
                sec.phi_nm1[i] = sec.phi_n[i];
                sec.phi_n[i] = phi;
                sec.v_n[i] = v_new;
            }
        }
        for sh in &mut self.rlgc_shunts {
            let n = sh.n_lines;
            let vref = Self::node_v(sol_new, sh.ref_node);
            for i in 0..n {
                let mut q = 0.0;
                for j in 0..n {
                    q += sh.c_seg[i * n + j] * (Self::node_v(sol_new, sh.nodes[j]) - vref);
                }
                let (a0, b_hist) = method.deriv_coeffs(sh.q_n[i], sh.q_nm1[i], sh.i_n[i]);
                let i_new = a0 * q + b_hist;
                sh.q_nm1[i] = sh.q_n[i];
                sh.q_n[i] = q;
                sh.i_n[i] = i_new;
            }
        }

        self.foster.accept_step(sol_new);
        for tl in &mut self.ideal_tlines {
            tl.accept_step(t_new, sol_new);
        }
        for sp in &mut self.sparams {
            sp.accept_step(t_new, sol_new);
        }
        for ib in &mut self.ibis {
            ib.accept_step();
        }
    }

    /// Collect all source breakpoints in `[t0, t1]` plus delayed ideal transmission-line echoes.
    pub fn collect_breakpoints(&self, t0: f64, t1: f64) -> Vec<f64> {
        let mut raw = Vec::new();
        for v in &self.vsources {
            v.waveform.collect_breakpoints(t0, t1, &mut raw);
        }
        for i in &self.isources {
            i.waveform.collect_breakpoints(t0, t1, &mut raw);
        }
        raw.push(t1);

        // Propagate breakpoints through ideal transmission lines (up to 3 reflections)
        if !self.ideal_tlines.is_empty() && !raw.is_empty() {
            let mut extra = Vec::new();
            let base = raw.clone();
            for tl in &self.ideal_tlines {
                if tl.td <= 0.0 {
                    continue;
                }
                for &bp in &base {
                    for mult in 1..=3 {
                        let echoed = bp + (mult as f64) * tl.td;
                        if echoed > t0 && echoed <= t1 {
                            extra.push(echoed);
                        }
                    }
                }
            }
            raw.extend(extra);
        }

        raw.retain(|t| t.is_finite() && *t > t0 && *t <= t1);
        raw.sort_by(|a, b| a.total_cmp(b));
        // Deduplicate points closer than `1e-15 * t1.max(1e-9)`
        let eps = 1e-14 * t1.abs().max(1e-9);
        let mut dedup: Vec<f64> = Vec::with_capacity(raw.len());
        for t in raw {
            if dedup.last().map(|&prev| (t - prev) > eps).unwrap_or(true) {
                dedup.push(t);
            }
        }
        dedup
    }

    /// Earliest pending dynamic breakpoint strictly after `after_t` (e.g. queued IBIS pre-driver edges).
    pub fn next_dynamic_breakpoint(&self, after_t: f64) -> Option<f64> {
        self.ibis
            .iter()
            .filter_map(|ib| ib.next_pending_event(after_t))
            .fold(None, |acc, t| Some(acc.map_or(t, |cur: f64| cur.min(t))))
    }

    /// Evaluate all probe expressions against solution vector `sol`.
    pub fn eval_probes(&self, t: f64, probes: &[ProbeSpec], sol: &[f64], out: &mut [f64]) {
        let current = |name: &str| match self.current_index.get(name) {
            Some(&CurrentIndex::Nonlinear(i)) => self.basic[i].sample(sol).current[0],
            Some(&CurrentIndex::Resistor(i)) => {
                let r = &self.resistors[i];
                (Self::node_v(sol, r.n1) - Self::node_v(sol, r.n2)) * r.g
            }
            Some(&CurrentIndex::Capacitor(i)) => self.capacitors[i].i_n,
            Some(&CurrentIndex::Vccs(i)) => {
                let g = &self.vccss[i];
                (Self::node_v(sol, g.nc_pos) - Self::node_v(sol, g.nc_neg)) * g.gm
            }
            Some(&CurrentIndex::Cccs(i)) => {
                let f = &self.cccss[i];
                sol[f.ctrl_br] * f.gain
            }
            Some(&CurrentIndex::Source(i)) => self.isources[i].waveform.eval(t).value,
            None => self
                .branch_by_name
                .get(name)
                .map(|&br| sol[br])
                .unwrap_or(0.0),
        };
        for (idx, p) in probes.iter().enumerate() {
            out[idx] = match &p.expr {
                ProbeExpr::NodeVoltage(nid) => Self::node_v(sol, *nid),
                ProbeExpr::DiffVoltage(np, nn) => Self::node_v(sol, *np) - Self::node_v(sol, *nn),
                ProbeExpr::LinearVoltage { terms, offset } => {
                    let mut sum = *offset;
                    for &(coeff, nid) in terms {
                        sum += coeff * Self::node_v(sol, nid);
                    }
                    sum
                }
                ProbeExpr::Formula(f) => f.evaluate(&f.sample(
                    t,
                    |a, b| Self::node_v(sol, a) - Self::node_v(sol, b),
                    current,
                )),
                ProbeExpr::BranchCurrent(name) => current(name),
                ProbeExpr::Power { device, pos, neg } => {
                    if let Some(&CurrentIndex::Nonlinear(i)) = self.current_index.get(device) {
                        let lin = self.basic[i].sample(sol);
                        lin.pins
                            .iter()
                            .zip(lin.current)
                            .map(|(&n, i)| Self::node_v(sol, n) * i)
                            .sum()
                    } else {
                        (Self::node_v(sol, *pos) - Self::node_v(sol, *neg)) * current(device)
                    }
                }
                ProbeExpr::AcVoltage { pos, neg, .. } => match neg {
                    Some(nn) => Self::node_v(sol, *pos) - Self::node_v(sol, *nn),
                    None => Self::node_v(sol, *pos),
                },
                ProbeExpr::AcCurrent { device, .. } => self
                    .branch_by_name
                    .get(&device.to_ascii_lowercase())
                    .map(|&br| sol[br])
                    .unwrap_or(0.0),
            };
        }
    }

    /// Check if any source's high-Z flag changed between `t_prev` and `t_next`.
    pub fn high_z_changed(&self, t_prev: f64, t_next: f64) -> bool {
        if !self.has_high_z_source {
            return false;
        }
        self.vsources
            .iter()
            .any(|v| v.waveform.eval(t_prev).high_z != v.waveform.eval(t_next).high_z)
    }

    pub fn describe_var(&self, index: usize) -> &str {
        self.var_names
            .get(index)
            .map(|s| s.as_str())
            .unwrap_or("<unknown>")
    }

    pub fn singular_diag(&self, index: usize, origin: &Origin) -> Diagnostic {
        Diagnostic::error(
            sisim_source::code::E_SINGULAR_MATRIX,
            format!(
                "singular circuit matrix at unknown #{} ('{}'): check for floating nodes or voltage source loops",
                index,
                self.describe_var(index)
            ),
            origin.clone(),
        )
    }
}
