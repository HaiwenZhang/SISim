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
    pub to: Option<f64>,
    pub reverse: bool,
}

impl Default for EdgeSpec {
    fn default() -> Self {
        Self {
            dir: EdgeDir::Cross,
            count: EdgeCount::Nth(1),
            td: f64::NEG_INFINITY,
            to: None,
            reverse: false,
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

// DC sweeps can run in either direction.
fn sweep_index(xs: &[f64], target: f64) -> Option<usize> {
    let (first, last) = (*xs.first()?, *xs.last()?);
    if !(first.min(last)..=first.max(last)).contains(&target) {
        return None;
    }
    Some(if first <= last {
        xs.partition_point(|&x| x < target)
    } else {
        xs.partition_point(|&x| x > target)
    })
}

/// Linearly interpolate `y(x)` at `x_target` over a monotonic sweep axis `xs`.
pub fn eval_at(xs: &[f64], ys: &[f64], x_target: f64) -> Option<f64> {
    if xs.is_empty() || xs.len() != ys.len() {
        return None;
    }
    let idx = sweep_index(xs, x_target)?;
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

/// Segment slope on the recorded grid. At a knot use the incoming segment.
pub fn derivative_at(xs: &[f64], ys: &[f64], at: f64) -> Option<f64> {
    if xs.len() < 2 || xs.len() != ys.len() {
        return None;
    }
    let i = sweep_index(xs, at)?.max(1);
    let slope = (ys[i] - ys[i - 1]) / (xs[i] - xs[i - 1]);
    slope.is_finite().then_some(slope)
}

// Keep edge polarity in forward time even when consuming the iterator backwards.
fn crossings(
    xs: &[f64],
    delta: impl Fn(usize) -> f64,
    spec: EdgeSpec,
) -> impl DoubleEndedIterator<Item = f64> {
    (1..xs.len()).filter_map(move |i| {
        let (x0, x1) = (xs[i - 1], xs[i]);
        if x0.max(x1) < spec.td || spec.to.is_some_and(|to| x0.min(x1) > to) {
            return None;
        }
        let (d0, d1) = (delta(i - 1), delta(i));
        let rising = d0 <= 0.0 && d1 > 0.0;
        let falling = d0 >= 0.0 && d1 < 0.0;
        let matched = match spec.dir {
            EdgeDir::Rise => rising,
            EdgeDir::Fall => falling,
            EdgeDir::Cross => rising || falling,
        };
        if !matched {
            return None;
        }
        let x = x0 + (-d0 / (d1 - d0)) * (x1 - x0);
        (x >= spec.td && spec.to.is_none_or(|to| x <= to)).then_some(x)
    })
}

fn select_edge(mut hits: impl DoubleEndedIterator<Item = f64>, spec: EdgeSpec) -> Option<f64> {
    match (spec.reverse, spec.count) {
        (false, EdgeCount::Nth(n)) => hits.nth(n.checked_sub(1)?),
        (true, EdgeCount::Nth(n)) => hits.nth_back(n.checked_sub(1)?),
        (false, EdgeCount::Last) => hits.next_back(),
        (true, EdgeCount::Last) => hits.next(),
    }
}

pub fn find_crossing(xs: &[f64], ys: &[f64], val: f64, spec: EdgeSpec) -> Option<f64> {
    if xs.len() != ys.len() {
        return None;
    }
    select_edge(crossings(xs, |i| ys[i] - val, spec), spec)
}

pub fn find_signal_crossing(xs: &[f64], y1: &[f64], y2: &[f64], spec: EdgeSpec) -> Option<f64> {
    if xs.len() != y1.len() || xs.len() != y2.len() {
        return None;
    }
    select_edge(crossings(xs, |i| y1[i] - y2[i], spec), spec)
}

#[derive(Debug, Clone, Copy)]
pub enum JitterKind {
    Period,
    Edge { ref_freq: Option<f64> },
}

/// Peak-to-peak period variation or timing error, in seconds.
pub fn pp_jitter(
    xs: &[f64],
    ys: &[f64],
    val: f64,
    spec: EdgeSpec,
    kind: JitterKind,
) -> Option<f64> {
    if xs.len() != ys.len() {
        return None;
    }
    let events = || crossings(xs, |i| ys[i] - val, spec);
    let mut hits = events();
    let first = hits.next()?;
    let second = hits.next()?;
    let reference = match kind {
        JitterKind::Period => None,
        JitterKind::Edge { ref_freq } => {
            let period = match ref_freq {
                Some(freq) => freq.recip(),
                None => {
                    let (n, last) = events()
                        .skip(2)
                        .fold((1usize, second), |(n, _), t| (n + 1, t));
                    (last - first) / n as f64
                }
            };
            if !period.is_finite() || period <= 0.0 {
                return None;
            }
            Some(period)
        }
    };
    let mut prev = first;
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    let mut intervals = 0;
    for time in std::iter::once(second).chain(hits) {
        intervals += 1;
        let error = if let Some(period) = reference {
            // The first event sets phase. Match subsequent events to the nearest ideal edge.
            let elapsed = time - first;
            let cycles = elapsed / period;
            // Stabilize half-period ties against interpolation roundoff.
            let half = cycles.floor() + 0.5;
            let nearest = if (cycles - half).abs() <= 4.0 * f64::EPSILON * cycles {
                half.round_ties_even()
            } else {
                cycles.round()
            };
            elapsed - nearest * period
        } else {
            time - prev
        };
        low = low.min(error);
        high = high.max(error);
        prev = time;
    }
    // With just one interval HSPICE reports its signed timing error.
    let result = if reference.is_some() && intervals == 1 {
        low
    } else {
        high - low
    };
    result.is_finite().then_some(result)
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
    let x_min = xs[0].min(*xs.last()?);
    let x_max = xs[0].max(*xs.last()?);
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
    let descending = xs[0] > *xs.last()?;
    for i in 0..xs.len() {
        let j = if descending { xs.len() - 1 - i } else { i };
        if xs[j] > a && xs[j] < b {
            wx.push(xs[j]);
            wy.push(ys[j]);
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
    fn slope_on_nonuniform_grid() {
        let xs = [0., 1., 4.];
        let ys = [0., 2., -1.];
        for (x, expected) in [(0., 2.), (1., 2.), (2., -1.), (4., -1.)] {
            assert_eq!(derivative_at(&xs, &ys, x), Some(expected));
        }
        assert_eq!(derivative_at(&xs, &ys, 5.), None);
        assert_eq!(derivative_at(&[0.], &[1.], 0.), None);
    }

    #[test]
    fn jitter_reference_and_window_boundaries() {
        // Crossings at 0.5, 3.5, 5.5. Relative to a 2 s clock these
        // are 0, 1.5 and 2.5 cycles. Ties round to the even cycle.
        let xs = [0., 1., 3., 4., 5., 6.];
        let ys = [0., 1., 1., 0., 0., 1.];
        let mut spec = EdgeSpec {
            td: 0.5,
            to: Some(5.5),
            ..EdgeSpec::default()
        };
        let kind = JitterKind::Edge {
            ref_freq: Some(0.5),
        };
        assert_eq!(pp_jitter(&xs, &ys, 0.5, spec, kind), Some(2.));
        spec.to = Some(5.49);
        assert_eq!(pp_jitter(&xs, &ys, 0.5, spec, kind), Some(-1.));
        spec.td = 0.51;
        assert_eq!(pp_jitter(&xs, &ys, 0.5, spec, kind), None);
    }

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
                ..EdgeSpec::default()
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
                ..EdgeSpec::default()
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
                ..EdgeSpec::default()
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
