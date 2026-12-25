// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::io;

use crate::header::{RunStatus, WaveHeader};

pub trait WaveSink: Send {
    fn begin(&mut self, header: &WaveHeader) -> io::Result<()>;
    /// Push one accepted time step. `values.len()` must equal `header.columns.len()`.
    fn push(&mut self, time: f64, values: &[f64]) -> io::Result<()>;
    fn finish(&mut self, status: RunStatus) -> io::Result<()>;
}
