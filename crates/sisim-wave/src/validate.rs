// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use thiserror::Error;

use crate::header::RunStatus;
use crate::memory::Waveforms;

#[derive(Debug, Error, Clone, PartialEq)]
pub enum ValidationError {
    #[error("simulation ended with failed status")]
    RunFailed,
    #[error("waveform contains no time points")]
    Empty,
    #[error("column {col} length {got} does not match time length {expected}")]
    ColumnLengthMismatch {
        col: usize,
        expected: usize,
        got: usize,
    },
    #[error("non-finite time value at index {index}")]
    NonFiniteTime { index: usize },
    #[error("time decreased or stalled at index {index}: {prev} -> {curr}")]
    NonMonotonicTime { index: usize, prev: f64, curr: f64 },
    #[error("non-finite value in column '{col}' at index {index}")]
    NonFiniteValue { col: String, index: usize },
    #[error("waveform ended early at {actual_end}s, expected >= {expected_end}s")]
    TruncatedTimeRange { actual_end: f64, expected_end: f64 },
}

pub fn validate_waveforms(
    wave: &Waveforms,
    expected_tstop: Option<f64>,
) -> Result<(), ValidationError> {
    if wave.status != RunStatus::Ok {
        return Err(ValidationError::RunFailed);
    }
    if wave.time.is_empty() {
        return Err(ValidationError::Empty);
    }
    if wave.data.len() != wave.columns.len() {
        return Err(ValidationError::ColumnLengthMismatch {
            col: 0,
            expected: wave.columns.len(),
            got: wave.data.len(),
        });
    }
    let n = wave.time.len();
    let descending = matches!(
        wave.sweep_kind,
        crate::ColumnKind::Voltage | crate::ColumnKind::Current
    ) && wave.time[0] > wave.time[n - 1];
    for (i, &t) in wave.time.iter().enumerate() {
        if !t.is_finite() {
            return Err(ValidationError::NonFiniteTime { index: i });
        }
        if i > 0
            && (if descending {
                t >= wave.time[i - 1]
            } else {
                t <= wave.time[i - 1]
            })
        {
            return Err(ValidationError::NonMonotonicTime {
                index: i,
                prev: wave.time[i - 1],
                curr: t,
            });
        }
    }
    for (c_idx, col) in wave.data.iter().enumerate() {
        if col.len() != n {
            return Err(ValidationError::ColumnLengthMismatch {
                col: c_idx,
                expected: n,
                got: col.len(),
            });
        }
        let col_name = wave
            .columns
            .get(c_idx)
            .map(|c| c.name.as_str())
            .unwrap_or("?");
        for (i, &v) in col.iter().enumerate() {
            if !v.is_finite() {
                return Err(ValidationError::NonFiniteValue {
                    col: col_name.to_string(),
                    index: i,
                });
            }
        }
    }
    if let Some(tstop) = expected_tstop {
        let actual_end = *wave.time.last().unwrap();
        if actual_end < tstop * (1.0 - 1e-6) - 1e-15 {
            return Err(ValidationError::TruncatedTimeRange {
                actual_end,
                expected_end: tstop,
            });
        }
    }
    Ok(())
}
