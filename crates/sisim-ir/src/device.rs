// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::sync::Arc;

use sisim_ibis::{Corner, IbisModel};
use sisim_source::Origin;
use sisim_touchstone::Network;

use crate::node::NodeId;
use crate::waveform::Waveform;

#[derive(Debug, Clone)]
pub struct Device {
    pub name: String,
    pub kind: DeviceKind,
    pub origin: Origin,
}

#[derive(Debug, Clone, Copy)]
pub struct FosterTerm {
    pub res_re: f64,
    pub res_im: f64,
    pub pole_re: f64,
    pub pole_im: f64,
}

/// One frequency sample of tabulated multiconductor RLGC matrices (`MODELTYPE=TABLE` / `FieldSolver`).
#[derive(Debug, Clone)]
pub struct RlgcTablePoint {
    pub freq_hz: f64,
    /// Per-unit-length symmetric `N x N` matrices (row-major).
    pub r: Vec<f64>,
    pub l: Vec<f64>,
    pub g: Vec<f64>,
    pub c: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct RlgcLineDev {
    pub n_lines: usize,
    pub left_nodes: Vec<NodeId>,
    pub left_ref: NodeId,
    pub right_nodes: Vec<NodeId>,
    pub right_ref: NodeId,
    pub length: f64,
    /// Per-unit-length symmetric N x N matrices (row-major).
    pub r0: Vec<f64>,
    pub l0: Vec<f64>,
    pub g0: Vec<f64>,
    pub c0: Vec<f64>,
    /// Optional frequency-dependent skin-effect `Rs` (Ohm/(m*sqrt(Hz))) and dielectric `Gd` (S/(m*Hz)).
    pub rs: Option<Vec<f64>>,
    pub gd: Option<Vec<f64>>,
    /// Optional frequency-tabulated RLGC matrices (`MODELTYPE=TABLE` or `MODELTYPE=FieldSolver`).
    pub table: Option<Vec<RlgcTablePoint>>,
    /// Reference frequency `f_gd` (Hz) for causal Djordjevic-Sarkar dielectric dispersion (default 1 GHz).
    pub fgd: Option<f64>,
}

/// Propagation delay handling mode for S-parameter macromodel fitting (`DELAYHANDLE=AUTO|ON|OFF`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SParamDelayMode {
    #[default]
    Auto,
    On,
    Off,
}

#[derive(Debug, Clone)]
pub struct SParamDev {
    /// `(port_pos, port_neg)` for each port `0..network.num_ports`.
    pub ports: Vec<(NodeId, NodeId)>,
    pub network: Arc<Network>,
    pub z0_override: Option<f64>,
    pub delay_mode: SParamDelayMode,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IbisBufferKind {
    Input,
    Output,
    Io,
    ThreeState,
    OpenDrain,
    OpenSource,
    Terminator,
}

#[derive(Debug, Clone)]
pub struct IbisTerminals {
    pub nd_pu: Option<NodeId>,
    pub nd_pd: Option<NodeId>,
    pub nd_pc: Option<NodeId>,
    pub nd_gc: Option<NodeId>,
    pub nd_pad: NodeId,
    pub nd_in: Option<NodeId>,
    pub nd_en: Option<NodeId>,
    pub nd_out_of_in: Option<NodeId>,
}

#[derive(Debug, Clone)]
pub struct IbisBufferDev {
    pub kind: IbisBufferKind,
    pub terminals: IbisTerminals,
    pub model: Arc<IbisModel>,
    pub corner: Corner,
    /// HSPICE `POWER=ON` (default true) connects internal reference supplies to power nodes
    /// unless externally driven or ground.
    pub power_on: bool,
    /// Optional package RLC (R, L, C) if requested via `PACKAGE=ON`.
    pub package_rlc: Option<(f64, f64, f64)>,
    /// Explicit V-T initial delay / flat-tail trimming overrides (`rm_dly_rwf/fwf`, `rm_tail_rwf/fwf`).
    pub rm_dly_rwf: Option<f64>,
    pub rm_dly_fwf: Option<f64>,
    pub rm_tail_rwf: Option<f64>,
    pub rm_tail_fwf: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct PortDev {
    pub port_num: usize,
    pub n_pos: NodeId,
    pub n_neg: NodeId,
    pub n_com: Option<NodeId>,
    pub z0: f64,
    pub ac: Option<(f64, f64)>,
    pub waveform: Option<Waveform>,
    pub ami_obj: Option<String>,
    pub ami_param: Option<String>,
    pub ami_remove_dc_offset: bool,
    pub ami_overrides: Vec<(String, String)>,
    pub tx_ffe_taps: Option<Vec<f64>>,
    pub rx_dfe_taps: Option<Vec<f64>>,
}

#[derive(Debug, Clone)]
pub enum DeviceKind {
    Behavioral {
        pos: NodeId,
        neg: NodeId,
        voltage: bool,
        formula: crate::Formula,
    },
    Nonlinear(NonlinearDevice),
    Resistor {
        n1: NodeId,
        n2: NodeId,
        resistance: f64,
    },
    Capacitor {
        n1: NodeId,
        n2: NodeId,
        capacitance: f64,
        ic: Option<f64>,
    },
    Inductor {
        n1: NodeId,
        n2: NodeId,
        inductance: f64,
        ic: Option<f64>,
    },
    Mutual {
        l1_name: String,
        l2_name: String,
        k: f64,
    },
    VSource {
        n_pos: NodeId,
        n_neg: NodeId,
        dc: f64,
        ac: Option<(f64, f64)>,
        waveform: Waveform,
        rout: f64,
    },
    ISource {
        n_pos: NodeId,
        n_neg: NodeId,
        dc: f64,
        ac: Option<(f64, f64)>,
        waveform: Waveform,
    },
    Vcvs {
        n_pos: NodeId,
        n_neg: NodeId,
        nc_pos: NodeId,
        nc_neg: NodeId,
        gain: f64,
    },
    Cccs {
        n_pos: NodeId,
        n_neg: NodeId,
        vsource_name: String,
        gain: f64,
    },
    Vccs {
        n_pos: NodeId,
        n_neg: NodeId,
        nc_pos: NodeId,
        nc_neg: NodeId,
        gm: f64,
    },
    FosterVccs {
        n_pos: NodeId,
        n_neg: NodeId,
        nc_pos: NodeId,
        nc_neg: NodeId,
        k0: f64,
        k1: f64,
        terms: Vec<FosterTerm>,
    },
    Ccvs {
        n_pos: NodeId,
        n_neg: NodeId,
        vsource_name: String,
        rm: f64,
    },
    IdealTLine {
        n1_pos: NodeId,
        n1_neg: NodeId,
        n2_pos: NodeId,
        n2_neg: NodeId,
        z0: f64,
        td: f64,
    },
    RlgcLine(RlgcLineDev),
    SParam(SParamDev),
    IbisBuffer(IbisBufferDev),
    Port(PortDev),
}

/// Pins are in netlist order, with unused positions grounded.
#[derive(Debug, Clone, Copy)]
pub struct NonlinearDevice {
    pub pins: [NodeId; 4],
    pub model: BasicModel,
}

#[derive(Debug, Clone, Copy)]
pub enum BasicModel {
    Diode {
        saturation: f64,
        emission_voltage: f64,
        bv: f64,
        ibv: f64,
        cjo: f64,
        tt: f64,
    },
    Switch {
        ron: f64,
        roff: f64,
        vt: f64,
        vh: f64,
        initial: bool,
        smooth: f64,
    },
    Mos {
        polarity: f64,
        beta: f64,
        threshold: f64,
        lambda: f64,
        gamma: f64,
        phi: f64,
        body_is: f64,
        thermal: f64,
        cgs: f64,
        cgd: f64,
    },
    Bjt {
        polarity: f64,
        saturation: f64,
        vf: f64,
        vr: f64,
        bf: f64,
        br: f64,
        inv_vaf: f64,
        cje: f64,
        cjc: f64,
        tf: f64,
    },
}

impl Device {
    pub fn output_pair(&self) -> Option<(NodeId, NodeId)> {
        match &self.kind {
            DeviceKind::Resistor { n1, n2, .. }
            | DeviceKind::Inductor { n1, n2, .. }
            | DeviceKind::Capacitor { n1, n2, .. } => Some((*n1, *n2)),
            DeviceKind::VSource { n_pos, n_neg, .. }
            | DeviceKind::ISource { n_pos, n_neg, .. }
            | DeviceKind::Vcvs { n_pos, n_neg, .. }
            | DeviceKind::Vccs { n_pos, n_neg, .. }
            | DeviceKind::Ccvs { n_pos, n_neg, .. }
            | DeviceKind::Cccs { n_pos, n_neg, .. } => Some((*n_pos, *n_neg)),
            DeviceKind::Behavioral { pos, neg, .. } => Some((*pos, *neg)),
            DeviceKind::Nonlinear(d) => Some((d.pins[0], d.pins[1])),
            _ => None,
        }
    }
}
