// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

pub mod reader;
pub mod writer;

use crate::header::{ColumnInfo, ColumnKind};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawVariable {
    pub index: usize,
    pub name: String,
    pub kind: ColumnKind,
}

#[derive(Debug, Clone)]
pub struct RawPlot {
    pub title: String,
    pub date: String,
    pub plotname: String,
    pub flags: String,
    pub variables: Vec<RawVariable>,
    pub num_points: usize,
    /// Column-major real data (`values[var_idx][point_idx]`).
    pub values: Vec<Vec<f64>>,
}

impl RawPlot {
    pub fn to_waveforms(&self) -> crate::memory::Waveforms {
        let time = self.values.first().cloned().unwrap_or_default();
        let columns: Vec<ColumnInfo> = self
            .variables
            .iter()
            .skip(1)
            .map(|v| ColumnInfo {
                name: v.name.clone(),
                kind: v.kind,
            })
            .collect();
        let data = if self.values.len() > 1 {
            self.values[1..].to_vec()
        } else {
            Vec::new()
        };
        let (sweep_name, sweep_kind) = self
            .variables
            .first()
            .map(|v| (v.name.clone(), v.kind))
            .unwrap_or_else(|| ("time".to_string(), ColumnKind::Time));
        crate::memory::Waveforms {
            title: self.title.clone(),
            plotname: self.plotname.clone(),
            raw_plotname: self.plotname.clone(),
            job_label: None,
            sweep_name,
            sweep_kind,
            time,
            columns,
            data,
            status: crate::header::RunStatus::Ok,
        }
    }
}

pub use reader::read_raw_file;
pub use writer::RawSink;
