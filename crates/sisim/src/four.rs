// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors
use sisim_wave::Waveforms;
use std::f64::consts::TAU;
use std::fmt::Write;

// Integrate each linear segment over the last complete period. The midpoint
// form avoids cancellation on the short intervals of an adaptive grid.
pub fn report(w: &Waveforms, requests: &[(f64, Vec<usize>)]) -> String {
    let mut text = String::new();
    let end = w.time[w.time.len() - 1];
    for (freq, cols) in requests {
        let start = end - 1. / freq;
        for &col in cols {
            let y = &w.data[col];
            writeln!(
                text,
                "{} fundamental_Hz {freq:.10e}\nharmonic frequency_Hz amplitude phase_deg",
                w.columns[col].name
            )
            .unwrap();
            let mut amps = [0.; 10];
            for (k, amp) in amps.iter_mut().enumerate() {
                let (mut re, mut im) = (0., 0.);
                for j in w.time.partition_point(|&t| t <= start).max(1)..w.time.len() {
                    let a = w.time[j - 1].max(start);
                    let b = w.time[j];
                    let left =
                        y[j - 1] + (y[j] - y[j - 1]) * (a - w.time[j - 1]) / (b - w.time[j - 1]);
                    let width = (b - a) * freq;
                    let z = TAU * k as f64 * width * 0.5;
                    let phase = TAU * k as f64 * ((a - start) * freq + 0.5 * width);
                    let (s, c) = phase.sin_cos();
                    let (sinc, odd) = if z.abs() < 1e-5 {
                        (1. - z * z / 6., z / 3.)
                    } else {
                        (z.sin() / z, (z.sin() / z - z.cos()) / z)
                    };
                    let even = width * (left + y[j]) * 0.5 * sinc;
                    let odd = width * (y[j] - left) * 0.5 * odd;
                    re += even * c - odd * s;
                    im += even * s + odd * c;
                }
                *amp = if k == 0 { re } else { 2. * re.hypot(im) };
                let phase = if k == 0 {
                    0.
                } else {
                    re.atan2(im).to_degrees()
                };
                writeln!(text, "{k} {:.10e} {amp:.10e} {phase:.8}", k as f64 * freq).unwrap();
            }
            let thd = amps[2..].iter().map(|x| x * x).sum::<f64>().sqrt() / amps[1] * 100.;
            writeln!(text, "THD_percent {thd:.8e}\n").unwrap();
        }
    }
    text
}
