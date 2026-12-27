// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

pub mod chunked;
pub mod compare;
pub mod csv;
pub mod header;
pub mod measure;
pub mod memory;
pub mod raw;
pub mod sink;
pub mod stateye;
pub mod validate;

pub use compare::{
    CompareReport, canonical_signal_name, compare_waveforms, edge_crossing_time, interpolate_at,
};
pub use csv::CsvSink;
pub use header::{ColumnInfo, ColumnKind, RunStatus, WaveHeader};
pub use measure::{
    EdgeCount, EdgeDir, EdgeSpec, JitterKind, MeasureRecord, StatKind, derivative_at, eval_at,
    eval_stat, find_crossing, find_signal_crossing, format_mt0, format_print_table, pp_jitter,
};
pub use memory::{MemorySink, Waveforms};
pub use raw::{RawPlot, RawSink, read_raw_file};
pub use sink::WaveSink;
pub use stateye::EyeMap;
pub use validate::{ValidationError, validate_waveforms};
