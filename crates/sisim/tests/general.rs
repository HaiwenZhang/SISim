// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim::{
    BackendKind, NativeSolver, RunConfig, run_netlist, run_netlist_to_memory_with_threads,
};
use sisim_wave::Waveforms;
use std::{
    fs,
    path::{Path, PathBuf},
};

fn example(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("../../cases/general/{name}.sp"))
}
fn run(path: &Path) -> Vec<Waveforms> {
    run_netlist_to_memory_with_threads(path, BackendKind::Rust, NativeSolver::Klu, 1)
        .unwrap()
        .0
}
fn simulate(id: &str, text: &str) -> Vec<Waveforms> {
    let path = std::env::temp_dir().join(format!("sisim_general_{}_{id}.sp", std::process::id()));
    fs::write(&path, format!("* {id}\n{text}\n.end\n")).unwrap();
    let waves = run(&path);
    fs::remove_file(path).unwrap();
    waves
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} vs {b} (+/- {tol})");
}

#[test]
fn analyses_and_reports() {
    let dir = std::env::temp_dir().join(format!("sisim_reports_{}", std::process::id()));
    let cfg = RunConfig {
        out_dir: Some(dir.clone()),
        threads: 1,
        ..Default::default()
    };
    let res = run_netlist(&example("multi"), &cfg).unwrap();
    assert_eq!(res.measurements.len(), 6);
    close(res.measurements[1][0].value.unwrap(), 1. / 3., 1e-9);
    let read = |name: &str| fs::read_to_string(dir.join(name)).unwrap();
    let tf = read("multi_op_1.tf");
    let values: Vec<f64> = tf
        .lines()
        .nth(1)
        .unwrap()
        .split_whitespace()
        .skip(2)
        .map(|v| v.parse().unwrap())
        .collect();
    assert_eq!(values, [0.5, 2000., 500.]);
    let op = read("multi_op_1.op");
    assert!(op.contains("delivered_W 5.0000000000e-4"));
    run_netlist(&example("behavior"), &cfg).unwrap();
    let report = read("behavior.four");
    close(
        report
            .split("THD_percent ")
            .nth(1)
            .unwrap()
            .lines()
            .next()
            .unwrap()
            .parse()
            .unwrap(),
        10.,
        0.001,
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn sweep_and_segment_boundaries() {
    let w = run(&example("multi"));
    assert_eq!(w.len(), 6);
    assert_eq!(w[1].time, [1000., 2000., 3000.]);
    for (i, x) in [0.5, 1. / 3.].into_iter().enumerate() {
        let t = &w[4 + i].time;
        close(t[0], 1e-8, 1e-17);
        assert!(t.iter().any(|v| (v - 5e-8).abs() < 1e-16));
        for pair in t.windows(2) {
            assert!(
                pair[1] - pair[0]
                    <= if pair[1] < 5.001e-8 {
                        1.001e-9
                    } else {
                        5.001e-9
                    }
            );
        }
        close(w[4 + i].column_by_name("v(out)").unwrap()[0], x, 1e-8);
    }
    let r = simulate(
        "resistor",
        "V1 in 0 1\nR1 in 0 1k\n.dc r1 1k 2k 1k\n.probe dc i(r1)",
    );
    close(r[0].column_by_name("i(r1)").unwrap()[1], 0.0005, 1e-12);
}

#[test]
fn stimuli_and_switch_timing() {
    let s = run(&example("switch"));
    let w = &s[0];
    let i = w
        .column_by_name("v(out)")
        .unwrap()
        .iter()
        .position(|v| *v > 0.5)
        .unwrap();
    close(w.time[i], 370e-9, 1e-15);
    let s = run(&example("stimulus"));
    let w = &s[0];
    close(w.time[0], 1e-6, 1e-15);
    for (n, x) in [("v(a)", 1.), ("v(b)", 0.), ("v(c)", 0.)] {
        close(*w.column_by_name(n).unwrap().last().unwrap(), x, 1e-9);
    }
}

#[test]
fn behavioral_feedback_and_table() {
    let s = run(&example("behavior"));
    let w = &s[0];
    for (i, &x) in w
        .column_by_name("v(a)")
        .unwrap()
        .iter()
        .enumerate()
        .step_by(27)
    {
        for (name, y) in [
            ("v(sq)", x * x),
            ("v(clip)", x / 2.),
            ("v(b)", (2. * x).clamp(-1., 1.)),
            ("v(out)", x),
        ] {
            close(w.column_by_name(name).unwrap()[i], y, 1e-8);
        }
    }
    let w = simulate(
        "feedback",
        "V1 a 0 2\nR1 a 0 1k\nB1 b 0 V='i(r1)*500'\nB2 0 c I='v(b)*2m'\nR2 c 0 1k\n.op\n.probe v(b) v(c) par('v(b)*v(c)')",
    );
    close(w[0].column_by_name("v(c)").unwrap()[0], 2., 1e-9);
    let w = run(&example("opamp"));
    close(w[0].column_by_name("v(out)").unwrap()[0], 2., 1e-4);
}

#[test]
fn diode_charge_and_breakdown() {
    let w = simulate(
        "charge",
        "V1 a 0 AC 1 PWL(0 0 1u -0.1)\nD1 a 0 dm\n.model dm D(CJO=1n)\n.ac lin 2 1k 2k\n.probe ac im(d1)\n.tran 10n 1u\n.probe tran i(d1)",
    );
    close(
        w[0].column_by_name("im(d1)").unwrap()[0],
        std::f64::consts::TAU * 1e-6,
        1e-11,
    );
    close(w[1].column_by_name("i(d1)").unwrap()[10], -1e-4, 1e-10);
    let w = simulate(
        "breakdown",
        "V1 a 0 6\nR1 a b 1k\nD1 0 b dm\n.model dm D(BV=5 IBV=1m)\n.op\n.probe v(b)",
    );
    close(w[0].column_by_name("v(b)").unwrap()[0], 5., 1e-6);
}

#[test]
fn initial_conditions_and_parasitics() {
    let w = simulate(
        "init",
        "C1 a 0 1n IC=1 RLEAK=1k\nL1 b 0 1m IC=1m ESR=1\nR1 b 0 100\n.tran 1n 1u uic\n.probe v(a) i(l1)",
    );
    close(w[0].column_by_name("i(l1)").unwrap()[0], 1e-3, 1e-12);
    close(
        *w[0].column_by_name("v(a)").unwrap().last().unwrap(),
        (-1f64).exp(),
        1e-4,
    );
}

#[test]
fn table_rows_conditionals_and_parameter_functions() {
    let w = simulate(
        "rows",
        r#"
.param mode=0 twice(x)='2*x'
V1 a 0 1
.if (mode<1)
B1 b 0 V='twice(v(a))'
.elseif (mode<2)
B1 b 0 V='v(a)'
.else
B1 b 0 V='-v(a)'
.endif
.data modes mode
0
1
2
.enddata
.tran 1n 10n sweep data=modes
.print tran v(b) par('v(b)*v(b)')
.meas tran sq MAX par('v(b)*v(b)')
"#,
    );
    assert_eq!(w.len(), 3);
    for (wave, x) in w.iter().zip([2., 1., -1.]) {
        close(wave.column_by_name("v(b)").unwrap()[0], x, 1e-10);
        close(
            wave.column_by_name("par('v(b)*v(b)')").unwrap()[0],
            x * x,
            1e-10,
        );
    }
}

#[test]
fn transistors_and_switch_small_signal() {
    let w = simulate(
        "small_signal",
        r#"
Vg g 0 AC 1
Vb b 0 AC 1
M1 0 g 0 0 nm W=10u L=1u
.model nm NMOS (CGSO=1u CGDO=2u RD=1 RS=1)
Q1 0 b 0 np
.model np NPN (CJE=10p CJC=20p RB=1 RC=1 RE=1 TF=1n)
V1 a 0 1
Vc ctrl 0 1
S1 a 0 ctrl 0 sw1
.model sw1 SW(VT=1 RON=1k ROFF=1meg SMOOTH=0.1)
.op
.probe op i(s1)
.ac lin 2 1k 2k
.probe ac im(vg) im(vb)
"#,
    );
    close(w[0].column_by_name("i(s1)").unwrap()[0], 0.0005005, 1e-10);
    for name in ["im(vg)", "im(vb)"] {
        close(
            w[1].column_by_name(name).unwrap()[0],
            std::f64::consts::TAU * 3e-8,
            1e-11,
        );
    }
}

#[test]
fn invalid_controls_and_rows() {
    let path = std::env::temp_dir().join(format!("sisim_invalid_{}.sp", std::process::id()));
    for line in [
        ".four 1k v(a)",
        ".ic v(missing)=1",
        ".nodeset v(missing)=2",
        "B1 b 0 V='i(missing)'",
        "B1 b 0 V='unknown(v(a))'",
        ".if (1)",
        ".data tbl x y\n1\n.enddata",
        ".probe par('i(missing)*v(a)')",
        ".four 10k v(a)\n.tran 1n 1u",
    ] {
        fs::write(
            &path,
            format!("* invalid\nV1 a 0 1\nR1 a 0 1k\n.op\n{line}\n.end\n"),
        )
        .unwrap();
        assert!(sisim::check_netlist(&path).is_err(), "{line}");
    }
    fs::remove_file(path).unwrap();
}
