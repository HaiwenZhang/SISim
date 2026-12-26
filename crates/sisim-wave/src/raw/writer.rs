// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fs::{File, OpenOptions};
use std::io::{self, BufWriter, Seek, SeekFrom, Write};
use std::path::Path;

use crate::header::{RunStatus, WaveHeader};
use crate::sink::WaveSink;

const POINTS_FIELD_WIDTH: usize = 20;

/// Streaming SPICE3 / ngspice-47 compatible binary raw file writer.
///
/// Supports multiple concatenated plots (e.g. `.ALTER` or parameter sweeps).
/// Reserves a fixed-width `No. Points:` field in each plot header and seeks back
/// to backfill the exact number of accepted points on `finish()`.
pub struct RawSink<W: Write + Seek> {
    writer: BufWriter<W>,
    points_offset: Option<u64>,
    point_count: usize,
    n_probes: usize,
    in_plot: bool,
}

impl RawSink<File> {
    pub fn create(path: &Path) -> io::Result<Self> {
        let file = OpenOptions::new()
            .create(true)
            .write(true)
            .truncate(true)
            .open(path)?;
        Ok(Self::new(file))
    }
}

impl<W: Write + Seek> RawSink<W> {
    pub fn new(writer: W) -> Self {
        Self {
            writer: BufWriter::new(writer),
            points_offset: None,
            point_count: 0,
            n_probes: 0,
            in_plot: false,
        }
    }

    pub fn into_inner(mut self) -> io::Result<W> {
        self.writer.flush()?;
        self.writer.into_inner().map_err(|e| e.into_error())
    }
}

impl<W: Write + Seek + Send> WaveSink for RawSink<W> {
    fn begin(&mut self, header: &WaveHeader) -> io::Result<()> {
        if self.in_plot {
            self.finish(RunStatus::Failed)?;
        }
        self.writer.flush()?;
        self.writer.seek(SeekFrom::End(0))?;

        let n_vars = 1 + header.columns.len();
        self.n_probes = header.columns.len();
        self.point_count = 0;

        let title = header.title.replace(['\r', '\n'], " ");
        let plotname = header.full_plotname().replace(['\r', '\n'], " ");

        writeln!(self.writer, "Title: {title}")?;
        writeln!(self.writer, "Date: Thu Jan  1 00:00:00 2026")?;
        writeln!(self.writer, "Plotname: {plotname}")?;
        writeln!(self.writer, "Flags: real")?;
        writeln!(self.writer, "No. Variables: {n_vars}")?;
        write!(self.writer, "No. Points: ")?;
        self.writer.flush()?;
        let offset = self.writer.stream_position()?;
        self.points_offset = Some(offset);
        writeln!(
            self.writer,
            "{:<width$}",
            0usize,
            width = POINTS_FIELD_WIDTH
        )?;
        writeln!(self.writer, "Variables:")?;
        writeln!(
            self.writer,
            "\t0\t{}\t{}",
            header.sweep_name,
            header.sweep_kind.as_raw_type()
        )?;
        for (i, col) in header.columns.iter().enumerate() {
            writeln!(
                self.writer,
                "\t{}\t{}\t{}",
                i + 1,
                col.name,
                col.kind.as_raw_type()
            )?;
        }
        writeln!(self.writer, "Binary:")?;
        self.in_plot = true;
        Ok(())
    }

    fn push(&mut self, time: f64, values: &[f64]) -> io::Result<()> {
        if !self.in_plot {
            return Err(io::Error::other("RawSink::push called before begin"));
        }
        if values.len() != self.n_probes {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "expected {} probe values, got {}",
                    self.n_probes,
                    values.len()
                ),
            ));
        }
        self.writer.write_all(&time.to_le_bytes())?;
        for &v in values {
            self.writer.write_all(&v.to_le_bytes())?;
        }
        self.point_count += 1;
        Ok(())
    }

    fn finish(&mut self, _status: RunStatus) -> io::Result<()> {
        if !self.in_plot {
            return Ok(());
        }
        self.writer.flush()?;
        if let Some(offset) = self.points_offset.take() {
            let end_pos = self.writer.stream_position()?;
            self.writer.seek(SeekFrom::Start(offset))?;
            let formatted = format!("{:<width$}", self.point_count, width = POINTS_FIELD_WIDTH);
            if formatted.len() > POINTS_FIELD_WIDTH {
                return Err(io::Error::other("point count exceeds fixed header width"));
            }
            self.writer.write_all(formatted.as_bytes())?;
            self.writer.flush()?;
            self.writer.seek(SeekFrom::Start(end_pos))?;
        }
        self.in_plot = false;
        Ok(())
    }
}
