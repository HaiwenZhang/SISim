// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim_source::Origin;
use sisim_wave::ColumnInfo;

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

#[derive(Debug, Clone)]
pub enum ProbeExpr {
    NodeVoltage(NodeId),
    DiffVoltage(NodeId, NodeId),
    /// Linear combination `const_offset + sum(coeff * V(node))` (covers `par('v(a) - v(b)')`, etc.)
    LinearVoltage {
        terms: Vec<(f64, NodeId)>,
        offset: f64,
    },
    BranchCurrent(String),
}

#[derive(Debug, Clone)]
pub struct ProbeSpec {
    /// Normalized raw/CSV column label (e.g. `v(rx)`, `v(rx_p,rx_n)`, `v(xlink.n1)`, `v_dqs`).
    pub label: String,
    pub expr: ProbeExpr,
    pub origin: Origin,
}

impl ProbeSpec {
    pub fn column_info(&self) -> ColumnInfo {
        match self.expr {
            ProbeExpr::BranchCurrent(_) => ColumnInfo::current(self.label.clone()),
            _ => ColumnInfo::voltage(self.label.clone()),
        }
    }
}

#[derive(Debug, Clone)]
pub struct SimJob {
    pub title: String,
    pub label: Option<String>,
    pub circuit: Circuit,
    pub analysis: Analysis,
    pub options: Options,
    pub probes: Vec<ProbeSpec>,
    pub analysis_origin: Origin,
}
