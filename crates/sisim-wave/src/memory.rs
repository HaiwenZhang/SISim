// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::io;

use crate::header::{ColumnInfo, ColumnKind, RunStatus, WaveHeader};
use crate::sink::WaveSink;

#[derive(Debug, Clone)]
pub struct Waveforms {
    pub title: String,
    pub plotname: String,
    pub raw_plotname: String,
    pub job_label: Option<String>,
    pub sweep_name: String,
    pub sweep_kind: ColumnKind,
    pub time: Vec<f64>,
    pub columns: Vec<ColumnInfo>,
    pub data: Vec<Vec<f64>>,
    pub status: RunStatus,
}

impl Waveforms {
    pub fn empty() -> Self {
        Self {
            title: String::new(),
            plotname: "Transient Analysis".to_string(),
            raw_plotname: "Transient Analysis".to_string(),
            job_label: None,
            sweep_name: "time".to_string(),
            sweep_kind: ColumnKind::Time,
            time: Vec::new(),
            columns: Vec::new(),
            data: Vec::new(),
            status: RunStatus::Ok,
        }
    }

    /// Replay this in-memory waveform plot into any `WaveSink` without double-applying `job_label`.
    pub fn replay_to(&self, sink: &mut dyn WaveSink) -> io::Result<()> {
        let header = WaveHeader {
            title: self.title.clone(),
            plotname: self.raw_plotname.clone(),
            job_label: self.job_label.clone(),
            sweep_name: self.sweep_name.clone(),
            sweep_kind: self.sweep_kind,
            columns: self.columns.clone(),
        };
        sink.begin(&header)?;
        let n_cols = self.columns.len();
        let mut row = vec![0.0_f64; n_cols];
        for (i, &t) in self.time.iter().enumerate() {
            for (c, slot) in row.iter_mut().enumerate() {
                *slot = self.data[c][i];
            }
            sink.push(t, &row)?;
        }
        sink.finish(self.status)
    }

    pub fn num_points(&self) -> usize {
        self.time.len()
    }

    pub fn num_probes(&self) -> usize {
        self.columns.len()
    }

    pub fn column_by_name(&self, name: &str) -> Option<&[f64]> {
        let lower = name.to_ascii_lowercase();
        self.columns
            .iter()
            .position(|c| c.name.to_ascii_lowercase() == lower)
            .map(|idx| self.data[idx].as_slice())
    }
}

#[derive(Debug, Default)]
pub struct MemorySink {
    plots: Vec<Waveforms>,
    current: Option<Waveforms>,
}

impl MemorySink {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn plots(&self) -> &[Waveforms] {
        &self.plots
    }

    pub fn into_plots(self) -> Vec<Waveforms> {
        self.plots
    }

    pub fn into_single(mut self) -> Option<Waveforms> {
        if self.plots.is_empty() {
            None
        } else {
            Some(self.plots.remove(0))
        }
    }
}

impl WaveSink for MemorySink {
    fn begin(&mut self, header: &WaveHeader) -> io::Result<()> {
        let data = vec![Vec::new(); header.columns.len()];
        self.current = Some(Waveforms {
            title: header.title.clone(),
            plotname: header.full_plotname(),
            raw_plotname: header.plotname.clone(),
            job_label: header.job_label.clone(),
            sweep_name: header.sweep_name.clone(),
            sweep_kind: header.sweep_kind,
            time: Vec::new(),
            columns: header.columns.clone(),
            data,
            status: RunStatus::Failed,
        });
        Ok(())
    }

    fn push(&mut self, time: f64, values: &[f64]) -> io::Result<()> {
        let cur = self
            .current
            .as_mut()
            .ok_or_else(|| io::Error::other("MemorySink::push called before begin"))?;
        if values.len() != cur.columns.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "expected {} probe values, got {}",
                    cur.columns.len(),
                    values.len()
                ),
            ));
        }
        cur.time.push(time);
        for (col, &v) in cur.data.iter_mut().zip(values.iter()) {
            col.push(v);
        }
        Ok(())
    }

    fn finish(&mut self, status: RunStatus) -> io::Result<()> {
        if let Some(mut cur) = self.current.take() {
            cur.status = status;
            self.plots.push(cur);
        }
        Ok(())
    }
}
