// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::io;

use crate::header::{RunStatus, WaveHeader};
use crate::memory::Waveforms;
use crate::sink::WaveSink;

/// A chunked sink that batches points into fixed-size chunks and forwards them to a callback,
/// keeping peak memory O(chunk_size * num_probes) for long bitstreams.
pub struct ChunkedSink<F> {
    chunk_size: usize,
    header: Option<WaveHeader>,
    time_buf: Vec<f64>,
    col_bufs: Vec<Vec<f64>>,
    on_chunk: F,
}

impl<F> ChunkedSink<F>
where
    F: FnMut(&WaveHeader, &[f64], &[Vec<f64>]) -> io::Result<()>,
{
    pub fn new(chunk_size: usize, on_chunk: F) -> Self {
        Self {
            chunk_size: chunk_size.max(1),
            header: None,
            time_buf: Vec::new(),
            col_bufs: Vec::new(),
            on_chunk,
        }
    }

    fn flush_chunk(&mut self) -> io::Result<()> {
        if self.time_buf.is_empty() {
            return Ok(());
        }
        if let Some(ref hdr) = self.header {
            (self.on_chunk)(hdr, &self.time_buf, &self.col_bufs)?;
        }
        self.time_buf.clear();
        for c in &mut self.col_bufs {
            c.clear();
        }
        Ok(())
    }
}

impl<F> WaveSink for ChunkedSink<F>
where
    F: FnMut(&WaveHeader, &[f64], &[Vec<f64>]) -> io::Result<()> + Send,
{
    fn begin(&mut self, header: &WaveHeader) -> io::Result<()> {
        self.header = Some(header.clone());
        self.time_buf = Vec::with_capacity(self.chunk_size);
        self.col_bufs = (0..header.columns.len())
            .map(|_| Vec::with_capacity(self.chunk_size))
            .collect();
        Ok(())
    }

    fn push(&mut self, time: f64, values: &[f64]) -> io::Result<()> {
        if values.len() != self.col_bufs.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "column length mismatch in ChunkedSink",
            ));
        }
        self.time_buf.push(time);
        for (buf, &v) in self.col_bufs.iter_mut().zip(values.iter()) {
            buf.push(v);
        }
        if self.time_buf.len() >= self.chunk_size {
            self.flush_chunk()?;
        }
        Ok(())
    }

    fn finish(&mut self, _status: RunStatus) -> io::Result<()> {
        self.flush_chunk()
    }
}

/// Concatenate chunks back into a single `Waveforms` (useful for tests verifying chunk boundaries).
pub fn collect_chunks(chunks: Vec<(Vec<f64>, Vec<Vec<f64>>)>, header: &WaveHeader) -> Waveforms {
    let mut time = Vec::new();
    let mut data: Vec<Vec<f64>> = vec![Vec::new(); header.columns.len()];
    for (t_chunk, cols_chunk) in chunks {
        time.extend_from_slice(&t_chunk);
        for (dst, src) in data.iter_mut().zip(cols_chunk.iter()) {
            dst.extend_from_slice(src);
        }
    }
    Waveforms {
        title: header.title.clone(),
        plotname: header.full_plotname(),
        raw_plotname: header.plotname.clone(),
        job_label: header.job_label.clone(),
        sweep_name: header.sweep_name.clone(),
        sweep_kind: header.sweep_kind,
        time,
        columns: header.columns.clone(),
        data,
        status: RunStatus::Ok,
    }
}
