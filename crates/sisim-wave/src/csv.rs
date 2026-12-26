// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::header::{RunStatus, WaveHeader};
use crate::sink::WaveSink;

fn escape_csv_field(field: &str) -> String {
    if field.contains([',', '"', '\n', '\r']) {
        format!("\"{}\"", field.replace('"', "\"\""))
    } else {
        field.to_string()
    }
}

pub struct CsvSink<W: Write> {
    writer: BufWriter<W>,
    n_cols: usize,
}

impl CsvSink<File> {
    pub fn create(path: &Path) -> io::Result<Self> {
        let file = File::create(path)?;
        Ok(Self::new(file))
    }
}

impl<W: Write> CsvSink<W> {
    pub fn new(writer: W) -> Self {
        Self {
            writer: BufWriter::new(writer),
            n_cols: 0,
        }
    }
}

impl<W: Write + Send> WaveSink for CsvSink<W> {
    fn begin(&mut self, header: &WaveHeader) -> io::Result<()> {
        self.n_cols = header.columns.len();
        write!(self.writer, "{}", escape_csv_field(&header.sweep_name))?;
        for col in &header.columns {
            write!(self.writer, ",{}", escape_csv_field(&col.name))?;
        }
        writeln!(self.writer)?;
        Ok(())
    }

    fn push(&mut self, time: f64, values: &[f64]) -> io::Result<()> {
        if values.len() != self.n_cols {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("expected {} values, got {}", self.n_cols, values.len()),
            ));
        }
        write!(self.writer, "{time:.15e}")?;
        for &v in values {
            write!(self.writer, ",{v:.15e}")?;
        }
        writeln!(self.writer)?;
        Ok(())
    }

    fn finish(&mut self, _status: RunStatus) -> io::Result<()> {
        self.writer.flush()
    }
}
