// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fs;
use std::io;
use std::path::Path;

use crate::header::ColumnKind;
use crate::raw::{RawPlot, RawVariable};

fn read_line_bytes(buf: &[u8], pos: &mut usize) -> Option<String> {
    if *pos >= buf.len() {
        return None;
    }
    let start = *pos;
    while *pos < buf.len() && buf[*pos] != b'\n' {
        *pos += 1;
    }
    let end = *pos;
    if *pos < buf.len() && buf[*pos] == b'\n' {
        *pos += 1;
    }
    let slice = &buf[start..end];
    let s = String::from_utf8_lossy(slice)
        .trim_end_matches('\r')
        .to_string();
    Some(s)
}

pub fn read_raw_bytes(buf: &[u8]) -> io::Result<Vec<RawPlot>> {
    let mut plots = Vec::new();
    let mut pos = 0usize;

    while pos < buf.len() {
        // Skip leading blank lines between plots
        while pos < buf.len() && matches!(buf[pos], b'\n' | b'\r' | b' ' | b'\t') {
            pos += 1;
        }
        if pos >= buf.len() {
            break;
        }

        let mut title = String::new();
        let mut date = String::new();
        let mut plotname = String::new();
        let mut flags = String::from("real");
        let mut num_vars: Option<usize> = None;
        let mut num_points: Option<usize> = None;
        let mut variables: Vec<RawVariable> = Vec::new();
        let mut is_binary: Option<bool> = None;

        while let Some(line) = read_line_bytes(buf, &mut pos) {
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            if let Some(rest) = trimmed.strip_prefix("Title:") {
                title = rest.trim().to_string();
            } else if let Some(rest) = trimmed.strip_prefix("Date:") {
                date = rest.trim().to_string();
            } else if let Some(rest) = trimmed.strip_prefix("Plotname:") {
                plotname = rest.trim().to_string();
            } else if let Some(rest) = trimmed.strip_prefix("Flags:") {
                flags = rest.trim().to_string();
            } else if let Some(rest) = trimmed.strip_prefix("No. Variables:") {
                num_vars = Some(rest.trim().parse::<usize>().map_err(|e| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("bad No. Variables: {e}"),
                    )
                })?);
            } else if let Some(rest) = trimmed.strip_prefix("No. Points:") {
                num_points = Some(rest.trim().parse::<usize>().map_err(|e| {
                    io::Error::new(io::ErrorKind::InvalidData, format!("bad No. Points: {e}"))
                })?);
            } else if trimmed == "Variables:" {
                let expected = num_vars.ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "Variables: appeared before No. Variables:",
                    )
                })?;
                for _ in 0..expected {
                    let vline = read_line_bytes(buf, &mut pos).ok_or_else(|| {
                        io::Error::new(io::ErrorKind::UnexpectedEof, "truncated Variables block")
                    })?;
                    let parts: Vec<&str> = vline.split_whitespace().collect();
                    if parts.len() < 3 {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("malformed variable line: {vline}"),
                        ));
                    }
                    let index = parts[0].parse::<usize>().map_err(|e| {
                        io::Error::new(io::ErrorKind::InvalidData, format!("bad var index: {e}"))
                    })?;
                    let name = parts[1].to_string();
                    let kind = ColumnKind::from_raw_type(parts[2]);
                    variables.push(RawVariable { index, name, kind });
                }
            } else if trimmed == "Binary:" {
                is_binary = Some(true);
                break;
            } else if trimmed == "Values:" {
                is_binary = Some(false);
                break;
            }
            // Other headers (Command:, Option:, Dimensions:) are allowed and skipped.
        }

        let is_binary = is_binary.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "missing Binary: or Values: marker",
            )
        })?;
        let n_vars = num_vars
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing No. Variables:"))?;
        let n_pts = num_points
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing No. Points:"))?;
        if variables.len() != n_vars {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("expected {n_vars} variables, found {}", variables.len()),
            ));
        }

        let is_complex = flags.to_ascii_lowercase().contains("complex");
        let mut values: Vec<Vec<f64>> = (0..n_vars).map(|_| Vec::with_capacity(n_pts)).collect();

        if is_binary {
            let stride_bytes = if is_complex { 16 } else { 8 };
            let total_bytes = n_pts
                .checked_mul(n_vars)
                .and_then(|v| v.checked_mul(stride_bytes))
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "raw size overflow"))?;
            if pos + total_bytes > buf.len() {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!(
                        "truncated binary raw payload: need {total_bytes} bytes at offset {pos}, file has {} bytes",
                        buf.len()
                    ),
                ));
            }
            for _ in 0..n_pts {
                for col in values.iter_mut().take(n_vars) {
                    let bytes: [u8; 8] = buf[pos..pos + 8].try_into().unwrap();
                    let val = f64::from_le_bytes(bytes);
                    col.push(val);
                    pos += stride_bytes;
                }
            }
        } else {
            for pt in 0..n_pts {
                for (v_idx, col_vals) in values.iter_mut().enumerate().take(n_vars) {
                    let line = loop {
                        let l = read_line_bytes(buf, &mut pos).ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::UnexpectedEof,
                                format!("truncated ASCII Values at point {pt} var {v_idx}"),
                            )
                        })?;
                        if !l.trim().is_empty() {
                            break l;
                        }
                    };
                    let token = if v_idx == 0 {
                        line.split_whitespace()
                            .nth(1)
                            .unwrap_or_else(|| line.trim())
                    } else {
                        line.split_whitespace().next().unwrap_or("")
                    };
                    let real_tok = token.split(',').next().unwrap_or(token);
                    let val = real_tok.parse::<f64>().map_err(|e| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("bad ASCII raw number '{real_tok}': {e}"),
                        )
                    })?;
                    col_vals.push(val);
                }
            }
        }

        plots.push(RawPlot {
            title,
            date,
            plotname,
            flags,
            variables,
            num_points: n_pts,
            values,
        });
    }

    Ok(plots)
}

pub fn read_raw_file(path: &Path) -> io::Result<Vec<RawPlot>> {
    let bytes = fs::read(path)?;
    read_raw_bytes(&bytes)
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;
    use crate::header::{ColumnInfo, RunStatus, WaveHeader};
    use crate::raw::writer::RawSink;
    use crate::sink::WaveSink;

    #[test]
    fn round_trip_multiplot_binary_raw() {
        let mut cursor = Cursor::new(Vec::new());
        {
            let mut sink = RawSink::new(&mut cursor);
            let h1 = WaveHeader::new(
                "PRBS7 test",
                vec![
                    ColumnInfo::voltage("v(src)"),
                    ColumnInfo::voltage("v(rx_p,rx_n)"),
                ],
            );
            sink.begin(&h1).unwrap();
            sink.push(0.0, &[0.0, 0.0]).unwrap();
            sink.push(1e-9, &[1.0, 0.5]).unwrap();
            sink.push(2e-9, &[0.0, -0.5]).unwrap();
            sink.finish(RunStatus::Ok).unwrap();

            let mut h2 = WaveHeader::new("PRBS7 test", vec![ColumnInfo::voltage("v(rx)")]);
            h2.job_label = Some("alter_1".into());
            sink.begin(&h2).unwrap();
            sink.push(0.0, &[0.1]).unwrap();
            sink.push(5e-10, &[0.2]).unwrap();
            sink.finish(RunStatus::Ok).unwrap();
        }

        let buf = cursor.into_inner();
        let plots = read_raw_bytes(&buf).unwrap();
        assert_eq!(plots.len(), 2);
        assert_eq!(plots[0].num_points, 3);
        assert_eq!(plots[0].variables.len(), 3);
        assert_eq!(plots[0].variables[0].name, "time");
        assert_eq!(plots[0].variables[2].name, "v(rx_p,rx_n)");
        assert_eq!(plots[0].values[0], vec![0.0, 1e-9, 2e-9]);
        assert_eq!(plots[0].values[2], vec![0.0, 0.5, -0.5]);

        assert_eq!(plots[1].num_points, 2);
        assert!(plots[1].plotname.contains("alter_1"));
        assert_eq!(plots[1].values[1], vec![0.1, 0.2]);
    }
}
