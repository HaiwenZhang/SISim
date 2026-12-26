// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fmt::Write as _;

use crate::memory::Waveforms;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EdgeDir {
    Rise,
    Fall,
    Cross,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EdgeCount {
    Nth(usize),
    Last,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeSpec {
    pub dir: EdgeDir,
    pub count: EdgeCount,
    pub td: f64,
}

impl Default for EdgeSpec {
    fn default() -> Self {
        Self {
            dir: EdgeDir::Cross,
            count: EdgeCount::Nth(1),
            td: 0.0,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StatKind {
    Max,
    Min,
    Pp,
    Avg,
    Rms,
    Integ,
}

#[derive(Debug, Clone, PartialEq)]
pub struct MeasureRecord {
    pub name: String,
    pub value: Option<f64>,
}

/// Linearly interpolate `y(x)` at `x_target` over a monotonic sweep axis `xs`.
pub fn eval_at(xs: &[f64], ys: &[f64], x_target: f64) -> Option<f64> {
    if xs.is_empty() || xs.len() != ys.len() {
        return None;
    }
    if x_target < xs[0] || x_target > *xs.last()? {
        return None;
    }
    let idx = xs.partition_point(|&x| x < x_target);
    if idx == 0 {
        return Some(ys[0]);
    }
    if idx >= xs.len() {
        return Some(*ys.last()?);
    }
    if (xs[idx] - x_target).abs() <= 1e-30 {
        return Some(ys[idx]);
    }
    let x0 = xs[idx - 1];
    let x1 = xs[idx];
    let dx = x1 - x0;
    if dx.abs() <= 1e-30 {
        return Some(ys[idx]);
    }
    let a = (x_target - x0) / dx;
    Some(ys[idx - 1] + a * (ys[idx] - ys[idx - 1]))
}

/// Find the crossing sweep coordinate where `y(x)` crosses `val` according to `spec`.
pub fn find_crossing(xs: &[f64], ys: &[f64], val: f64, spec: EdgeSpec) -> Option<f64> {
    if xs.len() < 2 || xs.len() != ys.len() {
        return None;
    }
    let mut hits = 0usize;
    let mut last_hit: Option<f64> = None;

    for i in 1..xs.len() {
        let x0 = xs[i - 1];
        let x1 = xs[i];
        if x1 < spec.td {
            continue;
        }
        let d0 = ys[i - 1] - val;
        let d1 = ys[i] - val;
        let rising = d0 <= 0.0 && d1 > 0.0;
        let falling = d0 >= 0.0 && d1 < 0.0;
        let matched = match spec.dir {
            EdgeDir::Rise => rising,
            EdgeDir::Fall => falling,
            EdgeDir::Cross => rising || falling,
        };
        if !matched {
            continue;
        }
        let denom = d1 - d0;
        let frac = if denom.abs() > 1e-30 {
            (-d0 / denom).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let x_cross = x0 + frac * (x1 - x0);
        if x_cross < spec.td {
            continue;
        }
        hits += 1;
        last_hit = Some(x_cross);
        if let EdgeCount::Nth(n) = spec.count
            && hits == n
        {
            return Some(x_cross);
        }
    }

    match spec.count {
        EdgeCount::Last => last_hit,
        EdgeCount::Nth(_) => None,
    }
}

/// Find the crossing sweep coordinate where `y1(x) - y2(x)` crosses zero according to `spec`.
pub fn find_signal_crossing(xs: &[f64], y1: &[f64], y2: &[f64], spec: EdgeSpec) -> Option<f64> {
    if xs.len() < 2 || xs.len() != y1.len() || xs.len() != y2.len() {
        return None;
    }
    let diff: Vec<f64> = y1.iter().zip(y2.iter()).map(|(a, b)| a - b).collect();
    find_crossing(xs, &diff, 0.0, spec)
}

/// Evaluate a range statistic (`MAX`, `MIN`, `PP`, `AVG`, `RMS`, `INTEG`) over `[from, to]`.
pub fn eval_stat(
    xs: &[f64],
    ys: &[f64],
    kind: StatKind,
    from: Option<f64>,
    to: Option<f64>,
) -> Option<f64> {
    if xs.is_empty() || xs.len() != ys.len() {
        return None;
    }
    let x_min = xs[0];
    let x_max = *xs.last()?;
    let a = from.unwrap_or(x_min).max(x_min);
    let b = to.unwrap_or(x_max).min(x_max);
    if b < a {
        return None;
    }

    // Build exact windowed polyline including interpolated endpoints [a, ..., b]
    let mut wx = Vec::new();
    let mut wy = Vec::new();
    let ya = eval_at(xs, ys, a)?;
    wx.push(a);
    wy.push(ya);
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        if x > a && x < b {
            wx.push(x);
            wy.push(y);
        }
    }
    if b > a {
        let yb = eval_at(xs, ys, b)?;
        wx.push(b);
        wy.push(yb);
    }

    match kind {
        StatKind::Max => wy.iter().copied().reduce(f64::max),
        StatKind::Min => wy.iter().copied().reduce(f64::min),
        StatKind::Pp => {
            let mx = wy.iter().copied().reduce(f64::max)?;
            let mn = wy.iter().copied().reduce(f64::min)?;
            Some(mx - mn)
        }
        StatKind::Integ => {
            let mut sum = 0.0;
            for i in 1..wx.len() {
                let dx = wx[i] - wx[i - 1];
                sum += 0.5 * (wy[i - 1] + wy[i]) * dx;
            }
            Some(sum)
        }
        StatKind::Avg => {
            let span = b - a;
            if span <= 1e-30 {
                return Some(wy[0]);
            }
            let mut sum = 0.0;
            for i in 1..wx.len() {
                let dx = wx[i] - wx[i - 1];
                sum += 0.5 * (wy[i - 1] + wy[i]) * dx;
            }
            Some(sum / span)
        }
        StatKind::Rms => {
            let span = b - a;
            if span <= 1e-30 {
                return Some(wy[0].abs());
            }
            let mut sum_sq = 0.0;
            for i in 1..wx.len() {
                let dx = wx[i] - wx[i - 1];
                let y0 = wy[i - 1];
                let y1 = wy[i];
                // Exact integral of linear segment squared: (y0^2 + y0*y1 + y1^2) * dx / 3
                sum_sq += (y0 * y0 + y0 * y1 + y1 * y1) * dx / 3.0;
            }
            Some((sum_sq / span).max(0.0).sqrt())
        }
    }
}

/// Format measurement results in PrimeSim HSPICE `$DATA1` `.mt0` / `.ma0` / `.ms0` ASCII format.
pub fn format_mt0(title: &str, alter_idx: usize, temp_c: f64, records: &[MeasureRecord]) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "$DATA1 SOURCE='SISim' VERSION='0.1.0' PARAM_COUNT=0");
    let _ = writeln!(out, ".TITLE '{}'", title.replace('\'', " "));

    let mut names: Vec<String> = records.iter().map(|r| r.name.clone()).collect();
    names.push("temper".to_string());
    names.push("alter#".to_string());

    let mut vals: Vec<String> = records
        .iter()
        .map(|r| match r.value {
            Some(v) if v.is_finite() => format!("{v:15.6e}"),
            _ => format!("{:>15}", "failed"),
        })
        .collect();
    vals.push(format!("{temp_c:15.4}"));
    vals.push(format!("{alter_idx:15}"));

    for chunk in names.chunks(4) {
        for n in chunk {
            let _ = write!(out, " {n:<16}");
        }
        out.push('\n');
    }
    for chunk in vals.chunks(4) {
        for v in chunk {
            let _ = write!(out, " {v:>16}");
        }
        out.push('\n');
    }
    out
}

/// Format `.PRINT` selected waveform columns as clean whitespace-aligned tabular text.
pub fn format_print_table(wf: &Waveforms, col_indices: &[usize]) -> String {
    let mut out = String::new();
    let _ = write!(out, "{:>18}", wf.sweep_name);
    for &idx in col_indices {
        if let Some(col) = wf.columns.get(idx) {
            let _ = write!(out, " {:>18}", col.name);
        }
    }
    out.push('\n');
    for (row, &x) in wf.time.iter().enumerate() {
        let _ = write!(out, "{x:18.8e}");
        for &idx in col_indices {
            if let Some(col_data) = wf.data.get(idx) {
                let v = col_data.get(row).copied().unwrap_or(0.0);
                let _ = write!(out, " {v:18.8e}");
            }
        }
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crossing_and_stats_match_analytic() {
        // 1 ns ramp 0 -> 1 V over [0, 1n], then flat 1 V over [1n, 2n], then ramp 1 -> 0 over [2n, 3n]
        let t = vec![0.0, 0.5e-9, 1.0e-9, 2.0e-9, 2.5e-9, 3.0e-9];
        let y = vec![0.0, 0.5, 1.0, 1.0, 0.5, 0.0];

        let t_rise = find_crossing(
            &t,
            &y,
            0.5,
            EdgeSpec {
                dir: EdgeDir::Rise,
                count: EdgeCount::Nth(1),
                td: 0.0,
            },
        )
        .unwrap();
        assert!((t_rise - 0.5e-9).abs() < 1e-18);

        let t_fall = find_crossing(
            &t,
            &y,
            0.5,
            EdgeSpec {
                dir: EdgeDir::Fall,
                count: EdgeCount::Nth(1),
                td: 0.0,
            },
        )
        .unwrap();
        assert!((t_fall - 2.5e-9).abs() < 1e-18);

        let t_last = find_crossing(
            &t,
            &y,
            0.25,
            EdgeSpec {
                dir: EdgeDir::Cross,
                count: EdgeCount::Last,
                td: 0.0,
            },
        )
        .unwrap();
        assert!((t_last - 2.75e-9).abs() < 1e-18);

        // Area under trapezoid = 0.5*1n + 1n + 0.5*1n = 2n V*s, avg = 2/3 V
        let integ = eval_stat(&t, &y, StatKind::Integ, None, None).unwrap();
        assert!((integ - 2.0e-9).abs() < 1e-21);
        let avg = eval_stat(&t, &y, StatKind::Avg, None, None).unwrap();
        assert!((avg - 2.0 / 3.0).abs() < 1e-12);
        // Integral of y^2: 1/3*1n + 1n + 1/3*1n = 5/3 n -> rms = sqrt(5/9)
        let rms = eval_stat(&t, &y, StatKind::Rms, None, None).unwrap();
        assert!((rms - (5.0_f64 / 9.0).sqrt()).abs() < 1e-12);
        let pp = eval_stat(&t, &y, StatKind::Pp, Some(0.25e-9), Some(2.0e-9)).unwrap();
        assert!((pp - 0.75).abs() < 1e-12);
    }
}
