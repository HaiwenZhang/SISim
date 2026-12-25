// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fmt::Write as _;

use crate::network::{C64, DataFormat, FreqUnit, Network};

fn format_pair(v: C64, fmt: DataFormat) -> (f64, f64) {
    match fmt {
        DataFormat::RI => (v.re, v.im),
        DataFormat::MA => (v.abs(), v.arg_deg()),
        DataFormat::DB => (20.0 * v.abs().max(1e-300).log10(), v.arg_deg()),
    }
}

pub fn write_v1(net: &Network, unit: FreqUnit, fmt: DataFormat) -> String {
    let mut out = String::new();
    let z0 = net.z_ref.first().copied().unwrap_or(50.0);
    let _ = writeln!(
        out,
        "# {} {} {} R {:.6}",
        unit.as_str(),
        net.kind.as_str(),
        fmt.as_str(),
        z0
    );
    let scale = unit.scale_hz();
    let n = net.num_ports;
    for (fi, &f_hz) in net.freqs_hz.iter().enumerate() {
        let _ = write!(out, "{:.12e}", f_hz / scale);
        if n == 2 {
            // S11 S21 S12 S22
            for &(r, c) in &[(0, 0), (1, 0), (0, 1), (1, 1)] {
                let (a, b) = format_pair(net.get(fi, r, c), fmt);
                let _ = write!(out, " {a:.12e} {b:.12e}");
            }
            out.push('\n');
        } else {
            for r in 0..n {
                if r > 0 {
                    out.push_str("    ");
                }
                for c in 0..n {
                    let (a, b) = format_pair(net.get(fi, r, c), fmt);
                    let _ = write!(out, " {a:.12e} {b:.12e}");
                }
                out.push('\n');
            }
        }
    }
    out
}

pub fn write_v2(net: &Network, unit: FreqUnit, fmt: DataFormat) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "[Version] 2.0");
    let _ = writeln!(
        out,
        "# {} {} {} R {:.6}",
        unit.as_str(),
        net.kind.as_str(),
        fmt.as_str(),
        net.z_ref.first().copied().unwrap_or(50.0)
    );
    let _ = writeln!(out, "[Number of Ports] {}", net.num_ports);
    if net.num_ports == 2 {
        let _ = writeln!(out, "[Two-Port Data Order] 12_21");
    }
    let _ = writeln!(out, "[Number of Frequencies] {}", net.freqs_hz.len());
    let _ = write!(out, "[Reference]");
    for &z in &net.z_ref {
        let _ = write!(out, " {z:.6}");
    }
    out.push('\n');
    let _ = writeln!(out, "[Matrix Format] Full");
    let _ = writeln!(out, "[Network Data]");
    let scale = unit.scale_hz();
    let n = net.num_ports;
    for (fi, &f_hz) in net.freqs_hz.iter().enumerate() {
        let _ = write!(out, "{:.12e}", f_hz / scale);
        for r in 0..n {
            if r > 0 {
                out.push_str("    ");
            }
            for c in 0..n {
                let (a, b) = format_pair(net.get(fi, r, c), fmt);
                let _ = write!(out, " {a:.12e} {b:.12e}");
            }
            out.push('\n');
        }
    }
    let _ = writeln!(out, "[End]");
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::convert::to_s_parameters;
    use crate::parser::parse_str;

    #[test]
    fn non_reciprocal_two_port_order_preserved() {
        // S11 = 0.1+0j, S21 = 0.8+0.1j, S12 = 0.2-0.05j, S22 = 0.15+0j
        let s2p = "\
! Non-reciprocal 2-port
# GHz S RI R 50
1.0  0.1 0.0  0.8 0.1  0.2 -0.05  0.15 0.0
";
        let net = parse_str(s2p, Some(2)).unwrap();
        assert_eq!(net.num_ports, 2);
        assert!((net.get(0, 0, 0).re - 0.1).abs() < 1e-12);
        assert!((net.get(0, 1, 0).re - 0.8).abs() < 1e-12); // S21
        assert!((net.get(0, 0, 1).re - 0.2).abs() < 1e-12); // S12
        assert!((net.get(0, 1, 1).re - 0.15).abs() < 1e-12);

        // Round-trip v1 and v2
        let txt_v1 = write_v1(&net, FreqUnit::GHz, DataFormat::MA);
        let net_v1 = parse_str(&txt_v1, Some(2)).unwrap();
        assert!((net_v1.get(0, 1, 0).re - 0.8).abs() < 1e-9);
        assert!((net_v1.get(0, 0, 1).re - 0.2).abs() < 1e-9);

        let txt_v2 = write_v2(&net, FreqUnit::GHz, DataFormat::RI);
        let net_v2 = parse_str(&txt_v2, None).unwrap();
        assert!((net_v2.get(0, 1, 0).re - 0.8).abs() < 1e-12);
        assert!((net_v2.get(0, 0, 1).re - 0.2).abs() < 1e-12);

        // Renormalize to 75 Ohm and back to 50 Ohm
        let s75 = to_s_parameters(&net, &[75.0, 75.0]).unwrap();
        let s50 = to_s_parameters(&s75, &[50.0, 50.0]).unwrap();
        assert!((s50.get(0, 1, 0).re - 0.8).abs() < 1e-10);
        assert!((s50.get(0, 0, 1).re - 0.2).abs() < 1e-10);
    }
}
