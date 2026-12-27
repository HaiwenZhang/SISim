// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ColumnKind {
    Time,
    Frequency,
    Voltage,
    Current,
    Power,
    Other,
}

impl ColumnKind {
    pub fn as_raw_type(self) -> &'static str {
        match self {
            ColumnKind::Time => "time",
            ColumnKind::Frequency => "frequency",
            ColumnKind::Voltage => "voltage",
            ColumnKind::Power => "power",
            ColumnKind::Current => "current",
            ColumnKind::Other => "notype",
        }
    }

    pub fn from_raw_type(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "time" => ColumnKind::Time,
            "frequency" => ColumnKind::Frequency,
            "voltage" => ColumnKind::Voltage,
            "power" => ColumnKind::Power,
            "current" => ColumnKind::Current,
            _ => ColumnKind::Other,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ColumnInfo {
    pub name: String,
    pub kind: ColumnKind,
}

impl ColumnInfo {
    pub fn voltage(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            kind: ColumnKind::Voltage,
        }
    }

    pub fn current(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            kind: ColumnKind::Current,
        }
    }
}

#[derive(Debug, Clone)]
pub struct WaveHeader {
    pub title: String,
    pub plotname: String,
    pub job_label: Option<String>,
    /// Independent sweep variable name (default `"time"`, or `"frequency"` for `.AC`).
    pub sweep_name: String,
    /// Independent sweep variable kind.
    pub sweep_kind: ColumnKind,
    /// Probe columns (excluding the implicit column 0 sweep variable).
    pub columns: Vec<ColumnInfo>,
}

impl WaveHeader {
    pub fn new(title: impl Into<String>, columns: Vec<ColumnInfo>) -> Self {
        Self {
            title: title.into(),
            plotname: "Transient Analysis".to_string(),
            job_label: None,
            sweep_name: "time".to_string(),
            sweep_kind: ColumnKind::Time,
            columns,
        }
    }

    pub fn full_plotname(&self) -> String {
        match &self.job_label {
            Some(label) if !label.is_empty() => format!("{} [{}]", self.plotname, label),
            _ => self.plotname.clone(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RunStatus {
    Ok,
    Failed,
}
