// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::HashMap;

use crate::memory::Waveforms;

/// Canonicalize a SPICE signal name for cross-simulator comparison (e.g. HSPICE `.tr0` vs SPICE3 `.raw`).
///
/// Lowercases the name and strips an outer `v(...)` or HSPICE-style `v(...` (without closing `)`)
/// voltage wrapper so `v(nd_dq0)` and `v(nd_dq0` both match `nd_dq0`, while keeping current probes
/// such as `i(v1)` distinct from voltage nodes.
pub fn canonical_signal_name(name: &str) -> String {
    let trimmed = name.trim().to_ascii_lowercase();
    if let Some(rest) = trimmed.strip_prefix("v(") {
        let inner = rest.strip_suffix(')').unwrap_or(rest);
        inner.trim().to_string()
    } else {
        trimmed
    }
}

/// Linearly interpolate `y(t)` on a strictly monotonic grid `ts`.
pub fn interpolate_at(ts: &[f64], ys: &[f64], t: f64) -> Option<f64> {
    if ts.is_empty() || ts.len() != ys.len() {
        return None;
    }
    let last = *ts.last()?;
    let t = t.clamp(ts[0].min(last), ts[0].max(last));
    let idx = if ts[0] <= last {
        ts.partition_point(|&x| x < t)
    } else {
        ts.partition_point(|&x| x > t)
    };
    if idx == 0 || ts[idx] == t {
        return Some(ys[idx]);
    }
    let t0 = ts[idx - 1];
    let t1 = ts[idx];
    let y0 = ys[idx - 1];
    let y1 = ys[idx];
    if (t1 - t0).abs() == 0.0 {
        return Some(y1);
    }
    let alpha = (t - t0) / (t1 - t0);
    Some(y0 + alpha * (y1 - y0))
}

/// Find the first time >= `t_start` where waveform crosses `threshold` in the requested direction
/// (`rising = true` for low->high, `rising = false` for high->low).
pub fn edge_crossing_time(
    ts: &[f64],
    ys: &[f64],
    threshold: f64,
    t_start: f64,
    rising: bool,
) -> Option<f64> {
    if ts.len() < 2 || ts.len() != ys.len() {
        return None;
    }
    for i in 1..ts.len() {
        if ts[i] < t_start {
            continue;
        }
        let y0 = ys[i - 1];
        let y1 = ys[i];
        let crossed = if rising {
            y0 < threshold && y1 >= threshold
        } else {
            y0 > threshold && y1 <= threshold
        };
        if crossed {
            let denom = y1 - y0;
            if denom.abs() < 1e-30 {
                return Some(ts[i]);
            }
            let frac = (threshold - y0) / denom;
            return Some(ts[i - 1] + frac * (ts[i] - ts[i - 1]));
        }
    }
    None
}

#[derive(Debug, Clone)]
pub struct ColumnDiff {
    pub name: String,
    pub max_abs_diff: f64,
    pub max_diff_time: f64,
    pub rms_diff: f64,
    pub sample_count: usize,
}

#[derive(Debug, Clone)]
pub struct CompareReport {
    pub columns: Vec<ColumnDiff>,
    pub overall_max_abs_diff: f64,
}

/// Compare two waveforms at every common physical timestamp (evaluating `actual` at `reference.time`
/// within the overlapping time range). Does NOT shift waveforms in time.
///
/// When `reference` and `actual` have identical column counts and matching canonical names in order,
/// columns are compared positionally; otherwise columns are paired by canonical signal name
/// (`v(node)` matches `node`, case-insensitively).
pub fn compare_waveforms(
    reference: &Waveforms,
    actual: &Waveforms,
) -> Result<CompareReport, String> {
    if reference.time.is_empty() || actual.time.is_empty() {
        return Err("cannot compare empty waveforms".into());
    }

    let same_layout = reference.columns.len() == actual.columns.len()
        && reference
            .columns
            .iter()
            .zip(actual.columns.iter())
            .all(|(r, a)| canonical_signal_name(&r.name) == canonical_signal_name(&a.name));

    let pairs: Vec<(usize, usize)> = if same_layout {
        (0..reference.columns.len()).map(|i| (i, i)).collect()
    } else {
        let mut act_by_name: HashMap<String, usize> = HashMap::with_capacity(actual.columns.len());
        for (a_idx, col) in actual.columns.iter().enumerate() {
            act_by_name
                .entry(canonical_signal_name(&col.name))
                .or_insert(a_idx);
        }
        let matched: Vec<(usize, usize)> = reference
            .columns
            .iter()
            .enumerate()
            .filter_map(|(r_idx, col)| {
                act_by_name
                    .get(&canonical_signal_name(&col.name))
                    .map(|&a_idx| (r_idx, a_idx))
            })
            .collect();
        if matched.is_empty() {
            return Err(format!(
                "no common signal names between reference ({} cols) and actual ({} cols)",
                reference.columns.len(),
                actual.columns.len()
            ));
        }
        matched
    };

    let bounds = |axis: &[f64]| {
        let (a, b) = (axis[0], axis[axis.len() - 1]);
        (a.min(b), a.max(b))
    };
    let (rmin, rmax) = bounds(&reference.time);
    let (amin, amax) = bounds(&actual.time);
    let t_min = rmin.max(amin);
    let t_max = rmax.min(amax);
    if t_max < t_min {
        return Err("waveforms have no overlapping time interval".into());
    }

    let mut cols = Vec::with_capacity(pairs.len());
    let mut overall_max = 0.0_f64;

    for (r_idx, a_idx) in pairs {
        let col_info = &reference.columns[r_idx];
        let ref_y = &reference.data[r_idx];
        let act_y = &actual.data[a_idx];

        let mut max_abs = 0.0_f64;
        let mut max_t = 0.0_f64;
        let mut sum_sq = 0.0_f64;
        let mut count = 0usize;

        for (i, &t) in reference.time.iter().enumerate() {
            if t < t_min || t > t_max {
                continue;
            }
            if let Some(av) = interpolate_at(&actual.time, act_y, t) {
                let d = (ref_y[i] - av).abs();
                if d > max_abs {
                    max_abs = d;
                    max_t = t;
                }
                sum_sq += d * d;
                count += 1;
            }
        }
        let rms = if count > 0 {
            (sum_sq / count as f64).sqrt()
        } else {
            0.0
        };
        overall_max = overall_max.max(max_abs);
        cols.push(ColumnDiff {
            name: col_info.name.clone(),
            max_abs_diff: max_abs,
            max_diff_time: max_t,
            rms_diff: rms,
            sample_count: count,
        });
    }

    Ok(CompareReport {
        columns: cols,
        overall_max_abs_diff: overall_max,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::header::{ColumnInfo, ColumnKind};

    fn make_wave(names: &[&str], ts: Vec<f64>, cols: Vec<Vec<f64>>) -> Waveforms {
        let columns = names
            .iter()
            .map(|&n| ColumnInfo {
                name: n.to_string(),
                kind: ColumnKind::Voltage,
            })
            .collect();
        let mut wf = Waveforms::empty();
        wf.time = ts;
        wf.columns = columns;
        wf.data = cols;
        wf
    }

    #[test]
    fn matches_canonical_voltage_names_across_reordered_columns() {
        let r = make_wave(
            &["nd_rx", "v(nd_tx)", "extra_ref"],
            vec![0.0, 1e-9, 2e-9],
            vec![
                vec![0.0, 0.5, 1.0],
                vec![1.0, 0.5, 0.0],
                vec![0.2, 0.2, 0.2],
            ],
        );
        let a = make_wave(
            &["V(ND_TX)", "v(nd_rx)"],
            vec![0.0, 1e-9, 2e-9],
            vec![vec![1.0, 0.5, 0.0], vec![0.0, 0.501, 1.0]],
        );
        let rep = compare_waveforms(&r, &a).expect("should match common names");
        assert_eq!(rep.columns.len(), 2);
        assert_eq!(rep.columns[0].name, "nd_rx");
        assert!((rep.columns[0].max_abs_diff - 1e-3).abs() < 1e-12);
        assert_eq!(rep.columns[1].name, "v(nd_tx)");
        assert!(rep.columns[1].max_abs_diff < 1e-12);
    }

    #[test]
    fn canonical_name_keeps_currents_distinct() {
        assert_eq!(canonical_signal_name("V(ND_DQ0)"), "nd_dq0");
        assert_eq!(canonical_signal_name("v(nd_dq0"), "nd_dq0");
        assert_eq!(canonical_signal_name("nd_dq0"), "nd_dq0");
        assert_eq!(canonical_signal_name("I(V1)"), "i(v1)");
    }
}
