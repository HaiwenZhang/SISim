// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim_source::Origin;
use sisim_wave::{ColumnInfo, ColumnKind, EdgeSpec, JitterKind, StatKind};

use crate::analysis::{Analysis, Options};
use crate::device::Device;
use crate::node::{NodeId, NodeTable};

#[derive(Debug, Clone)]
pub struct Circuit {
    pub nodes: NodeTable,
    pub devices: Vec<Device>,
    pub ic: Vec<(NodeId, f64)>,
    pub nodeset: Vec<(NodeId, f64)>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AcPart {
    Mag,
    Db,
    PhaseDeg,
    Real,
    Imag,
}

#[derive(Debug, Clone)]
pub enum ProbeExpr {
    Formula(crate::Formula),
    NodeVoltage(NodeId),
    DiffVoltage(NodeId, NodeId),
    /// Linear combination `const_offset + sum(coeff * V(node))` (covers `par('v(a) - v(b)')`, etc.)
    LinearVoltage {
        terms: Vec<(f64, NodeId)>,
        offset: f64,
    },
    BranchCurrent(String),
    Power {
        device: String,
        pos: NodeId,
        neg: NodeId,
    },
    AcVoltage {
        pos: NodeId,
        neg: Option<NodeId>,
        part: AcPart,
    },
    AcCurrent {
        device: String,
        part: AcPart,
    },
}

#[derive(Debug, Clone)]
pub struct ProbeSpec {
    /// Normalized raw/CSV column label (e.g. `v(rx)`, `v(rx_p,rx_n)`, `vdb(out)`, `v_dqs`).
    pub label: String,
    pub expr: ProbeExpr,
    pub origin: Origin,
}

impl ProbeSpec {
    pub fn column_info(&self) -> ColumnInfo {
        match &self.expr {
            ProbeExpr::BranchCurrent(_) | ProbeExpr::AcCurrent { .. } => {
                ColumnInfo::current(self.label.clone())
            }
            ProbeExpr::Power { .. } => ColumnInfo {
                name: self.label.clone(),
                kind: ColumnKind::Power,
            },
            ProbeExpr::AcVoltage {
                part: AcPart::Db | AcPart::PhaseDeg,
                ..
            } => ColumnInfo {
                name: self.label.clone(),
                kind: ColumnKind::Other,
            },
            _ => ColumnInfo::voltage(self.label.clone()),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeasureDomain {
    Dc,
    Tran,
    Ac,
    StatEye,
    Op,
}

#[derive(Debug, Clone)]
pub enum WhenRhs {
    Const(f64),
    Probe(usize),
}

#[derive(Debug, Clone)]
pub enum MeasureOp {
    TrigTarg {
        trig_probe: usize,
        trig_val: f64,
        trig_edge: EdgeSpec,
        targ_probe: usize,
        targ_val: f64,
        targ_edge: EdgeSpec,
    },
    PpJitter {
        probe: usize,
        val: f64,
        edge: EdgeSpec,
        kind: JitterKind,
    },
    When {
        derivative: bool,
        find_probe: Option<usize>,
        lhs_probe: usize,
        rhs: WhenRhs,
        edge: EdgeSpec,
    },
    FindAt {
        derivative: bool,
        from: Option<f64>,
        to: Option<f64>,
        probe: usize,
        at: f64,
    },
    Stat {
        kind: StatKind,
        probe: usize,
        from: Option<f64>,
        to: Option<f64>,
    },
    Param {
        expr: String,
    },
    StatEye {
        is_veye: bool,
        port_num: usize,
        tol: Option<f64>,
    },
}

#[derive(Debug, Clone)]
pub struct MeasureSpec {
    pub name: String,
    pub domain: MeasureDomain,
    pub op: MeasureOp,
    pub origin: Origin,
}

#[derive(Debug, Clone)]
pub struct PrintSpec {
    pub domain: MeasureDomain,
    pub probe_indices: Vec<usize>,
    pub raw_items: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct SimJob {
    pub param_points: Vec<(f64, SimJob)>,
    pub four: Vec<(f64, Vec<usize>)>,
    pub tf: Vec<(usize, String)>,
    pub title: String,
    pub label: Option<String>,
    pub circuit: Circuit,
    pub analysis: Analysis,
    pub options: Options,
    pub probes: Vec<ProbeSpec>,
    pub measures: Vec<MeasureSpec>,
    pub prints: Vec<PrintSpec>,
    pub params_snapshot: Vec<(String, f64)>,
    pub analysis_origin: Origin,
}
