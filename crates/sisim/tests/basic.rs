// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim::{
    BackendKind, NativeSolver, RunConfig, check_netlist, run_netlist,
    run_netlist_to_memory_with_threads,
};
use sisim_wave::{ColumnKind, Waveforms, validate_waveforms};
use std::{fs, path::Path};

fn near(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() < 1e-12 + 1e-8 * expected.abs(),
        "{actual} != {expected}"
    );
}

fn simulate(id: &str, deck: &str) -> Waveforms {
    let path = std::env::temp_dir().join(format!("sisim_basic_{}_{id}.sp", std::process::id()));
    fs::write(&path, format!("* basic test\n{deck}\n.end\n")).unwrap();
    let (mut waves, _) =
        run_netlist_to_memory_with_threads(&path, BackendKind::Rust, NativeSolver::Klu, 1).unwrap();
    fs::remove_file(path).unwrap();
    let w = waves.pop().unwrap();
    validate_waveforms(&w, None).unwrap();
    w
}

#[test]
fn source_sweeps_and_measurements() {
    let dir = std::env::temp_dir().join(format!("sisim_sweep_{}", std::process::id()));
    let cfg = RunConfig {
        out_dir: Some(dir.clone()),
        threads: 1,
        ..Default::default()
    };
    for (stem, axis, kind, n, expected) in [
        (
            "dc_voltage_sweep",
            "vsrc",
            ColumnKind::Voltage,
            21,
            &[-0.5, 0.000375, 0.5][..],
        ),
        (
            "dc_current_sweep",
            "iin",
            ColumnKind::Current,
            6,
            &[0.5, 1000., -1., -0.0005][..],
        ),
    ] {
        let path =
            Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("../../cases/basic/{stem}.sp"));
        let res = run_netlist(&path, &cfg).unwrap();
        assert_eq!(res.measurements[0].len(), expected.len());
        for (r, &x) in res.measurements[0].iter().zip(expected) {
            near(r.value.unwrap(), x);
        }
        assert!(dir.join(format!("{stem}.ms0")).exists());
        assert!(
            fs::read_to_string(dir.join(format!("{stem}.print")))
                .unwrap()
                .trim_start()
                .starts_with(axis)
        );
        let w =
            sisim_wave::read_raw_file(&dir.join(format!("{stem}.raw"))).unwrap()[0].to_waveforms();
        validate_waveforms(&w, None).unwrap();
        near(
            sisim_wave::compare_waveforms(&w, &w)
                .unwrap()
                .overall_max_abs_diff,
            0.,
        );
        assert_eq!(w.sweep_kind, kind);
        assert_eq!(w.sweep_name, axis);
        assert_eq!(w.time.len(), n);
        for (i, &x) in w.time.iter().enumerate() {
            let sample = |name| w.column_by_name(name).unwrap()[i];
            if kind == ColumnKind::Voltage {
                near(sample("v(out)"), x / 2.);
                near(sample("i(rtop)"), x / 2000.);
                near(sample("i(vsrc)"), -x / 2000.);
            } else {
                near(sample("v(out)"), x * 1000.);
                near(sample("i(iin)"), x);
                near(sample("i(rout)"), x);
            }
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn op_and_dc_default_outputs() {
    let w = simulate("op", "V1 a 0 2\nR1 a b 1k\nR2 b 0 1k\n.op");
    near(w.column_by_name("v(b)").unwrap()[0], 1.);
    let w = simulate(
        "step",
        "V1 a 0 PULSE(0 1 1n 1n 1n 2n 10n)\nR1 a 0 1k\n.dc V1 0 1 0.3",
    );
    assert_eq!(w.time.len(), 4);
    near(w.column_by_name("v(a)").unwrap()[3], 0.9);
    let w = simulate("single", "V1 a 0 0\nR1 a 0 1k\n.dc V1 1 1 1");
    assert_eq!(w.time, vec![1.]);
}

#[test]
fn reject_invalid_sweeps() {
    let path = std::env::temp_dir().join(format!("sisim_bad_dc_{}.sp", std::process::id()));
    for cmd in [
        "V1 0 1 0",
        "V1 1 0 1",
        "R1 0 1 -1",
        "missing 0 1 1",
        "V1 0 1",
        "V1 START=0 STEP=1 STEP=2",
        "V1 0 1 1\n.tran -1n 10n",
    ] {
        fs::write(
            &path,
            format!("* bad sweep\nV1 a 0 0\nR1 a 0 1k\n.dc {cmd}\n.end\n"),
        )
        .unwrap();
        assert!(check_netlist(&path).is_err(), "{cmd}");
    }
    fs::remove_file(path).unwrap();
}

#[test]
fn transient_currents_follow_accepted_steps() {
    let w = simulate(
        "tran",
        "V1 a 0 PWL(0 0 1u 1)\nC1 a 0 1n\nI1 0 b PWL(0 0 1u 1m)\nR1 b 0 1k\n.tran 10n 1u\n.probe tran i(c1) i(v1) i(r1) i(i1)",
    );
    for (i, &t) in w.time.iter().enumerate().skip(1) {
        let sample = |name| w.column_by_name(name).unwrap()[i];
        near(sample("i(c1)"), 1e-3);
        near(sample("i(v1)"), -1e-3);
        near(sample("i(i1)"), t * 1e3);
        near(sample("i(r1)"), t * 1e3);
    }
}

#[test]
fn ac_and_controlled_currents() {
    let deck = "V1 a 0 DC 1 AC 1\nR1 a 0 1k\nC1 a 0 1n\nI1 0 b DC 3m AC 3m\nR2 b 0 1k\nG1 b 0 a 0 2m\nF1 b 0 V1 2";
    let w = simulate(
        "controlled",
        &format!("{deck}\n.op\n.print op i(g1) i(f1) i(c1)"),
    );
    near(w.data[0][0], 2e-3);
    near(w.data[1][0], -2e-3);
    near(w.data[2][0], 0.);
    let w = simulate(
        "ac",
        &format!("{deck}\n.ac lin 2 1k 2k\n.print ac ir(g1) ir(f1) im(c1) ip(c1) im(i1) ir(r1)"),
    );
    for (i, &freq) in w.time.iter().enumerate() {
        for (col, expected) in w.data.iter().zip([
            2e-3,
            -2e-3,
            std::f64::consts::TAU * freq * 1e-9,
            90.,
            3e-3,
            1e-3,
        ]) {
            near(col[i], expected);
        }
    }
}

fn example(name: &str) -> Vec<Waveforms> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("../../cases/basic/{name}.sp"));
    let (waves, _) =
        run_netlist_to_memory_with_threads(&path, BackendKind::Rust, NativeSolver::Klu, 2).unwrap();
    for w in &waves {
        validate_waveforms(w, None).unwrap();
    }
    waves
}

#[test]
fn rectifier_and_diode_bias() {
    let w = &example("diode_rectifier")[0];
    let output = w.column_by_name("v(out)").unwrap();
    let current = w.column_by_name("i(d1)").unwrap();
    let peak = output.iter().copied().fold(0.0, f64::max);
    assert!((peak - 4.3032).abs() < 0.0002);
    assert!(output.iter().all(|&v| v > -1e-8));
    let i = output.iter().position(|&v| v == peak).unwrap();
    assert!((current[i] - peak / 1000.).abs() < 1e-8);
    let w = simulate(
        "diode",
        "V1 in 0 5\nR1 in out 1k\nD1 out 0 dm area=2\n.model dm D(IS=1e-14 N=1)\n.op\n.probe v(out) i(d1) i(r1) p(*)",
    );
    let v = w.data[0][0];
    assert!((0.65..0.70).contains(&v));
    let expected = 2e-14 * (v / (8.617333262145e-5 * 298.15)).exp_m1() + v * 1e-12;
    near(w.data[1][0], expected);
    assert!((w.data[2][0] - expected).abs() < 1e-7);
    assert!(w.data[3..].iter().map(|col| col[0]).sum::<f64>().abs() < 1e-7);
}

#[test]
fn hysteresis_retains_last_accepted_state() {
    let w = &example("switch_hysteresis")[0];
    let out = w.column_by_name("v(out)").unwrap();
    for (time, ron) in [(2e-6, 1e9), (3e-6, 1.), (6e-6, 1.), (7e-6, 1e9)] {
        near(
            sisim_wave::eval_at(&w.time, out, time).unwrap(),
            5. * 1000. / (1000. + ron),
        );
    }
    let w = simulate(
        "switch",
        "V1 a 0 1\nVc ctrl 0 2\nS1 a b ctrl 0 sw1 ON\nR1 b 0 10\n.model sw1 SW (VT=2 VH=0.1 RON=10 ROFF=1meg)\n.op\n.print op v(b) p(s1)",
    );
    near(w.data[0][0], 0.5);
    near(w.data[1][0], 0.025);
}

#[test]
fn inverter_and_mos_regions() {
    let w = &example("cmos_inverter")[0];
    let out = w.column_by_name("v(out)").unwrap();
    assert!(out.windows(2).all(|x| x[1] <= x[0] + 1e-9));
    near(out[0], 3.3);
    near(out[33], 1.65);
    assert!(out[66].abs() < 1e-8);
    near(
        w.column_by_name("i(mn)").unwrap()[33],
        -w.column_by_name("i(mp)").unwrap()[33],
    );
    let w = simulate(
        "mos",
        "Vg g 0 2\nVd d 0 0\nM1 d g 0 0 n1 W=2u L=1u\n.model n1 NMOS(LEVEL=1 KP=1m VTO=1)\n.dc Vd 0 2 0.5\n.probe dc i(m1)",
    );
    near(w.data[0][1], 0.00075 + 0.5e-12);
    near(w.data[0][4], 0.001 + 2e-12);
}

#[test]
fn bipolar_polarity_and_gain() {
    let w = &example("bjt_amplifier")[0];
    let gain = w.column_by_name("vr(out)").unwrap()[0];
    assert!((gain + 18.3788).abs() < 0.02);
    near(gain, -4700. * w.column_by_name("ir(q1)").unwrap()[0]);
    let w = simulate(
        "bjt",
        "V1 a 0 2\nV2 b 0 0.65\nV3 c 0 -2\nV4 d 0 -0.65\nQn a b 0 np\nQp c d 0 pn\n.model np NPN(IS=1e-15 BF=100)\n.model pn PNP(IS=1e-15 BF=100)\n.op\n.probe i(q*) p(q*)",
    );
    assert!(w.data[0][0] > 9e-5);
    near(w.data[0][0], -w.data[1][0]);
    near(w.data[2][0], w.data[3][0]);
}

#[test]
fn temperature_sweep_and_power() {
    let waves = example("resistor_temperature");
    assert_eq!(waves.len(), 3);
    for (w, r) in waves.iter().zip([1000., 1312.5, 1750.]) {
        assert_eq!(w.columns[2].kind, ColumnKind::Power);
        near(w.column_by_name("i(rload)").unwrap()[0], 1. / r);
        near(w.column_by_name("p(rload)").unwrap()[0], 1. / r);
        near(w.column_by_name("p(vdc)").unwrap()[0], -1. / r);
    }
    let w = simulate(
        "tc",
        "V1 a 0 1\nR1 a 0 1k 0.01 0.0001 DTEMP=10\n.option tnom=20\n.temp 35\n.op\n.probe i(*)",
    );
    near(w.column_by_name("i(r1)").unwrap()[0], 1. / 1312.5);
    let w = simulate(
        "pac",
        "V1 a 0 AC 2\nR1 a 0 1k\n.ac lin 2 100 200\n.probe ac p(*)",
    );
    near(w.column_by_name("p(r1)").unwrap()[0], 0.002);
    near(w.column_by_name("p(v1)").unwrap()[0], -0.002);
}

#[test]
fn wildcard_hierarchy_and_measured_power() {
    let path = std::env::temp_dir().join(format!("sisim_power_{}.sp", std::process::id()));
    fs::write(&path,"* hierarchical\n.subckt div in\nR1 in mid 1k\nR2 mid 0 1k\n.ends\nV1 rail 0 2\nX1 rail div\n.tran 1n 3n\n.probe tran v(*) i(X*.r*) p(X1.*2)\n.meas tran watts AVG p(V1)\n.end\n").unwrap();
    let (waves, stats) =
        run_netlist_to_memory_with_threads(&path, BackendKind::Rust, NativeSolver::Klu, 1).unwrap();
    fs::remove_file(path).unwrap();
    let w = &waves[0];
    near(w.column_by_name("v(x1.mid)").unwrap()[0], 1.);
    near(w.column_by_name("i(x1.r1)").unwrap()[0], 1e-3);
    near(w.column_by_name("p(x1.r2)").unwrap()[0], 1e-3);
    near(stats[0].measures[0].value.unwrap(), -2e-3);
}

#[test]
fn invalid_basic_models_and_selectors_are_diagnosed() {
    let path = std::env::temp_dir().join(format!("sisim_bad_models_{}.sp", std::process::id()));
    for line in [
        "D1 a 0 missing",
        "D1 a 0 dx\n.model dx D(N=0)",
        "M1 a a 0 0 n\n.model n NMOS(LEVEL=3)",
        "Q1 a a 0 np\n.model np NPN(BF=-1)",
        "S1 a 0 a 0 s\n.model s SW(RON=0)",
        ".probe v(xyz*)",
        ".print op p(missing)",
        ".temp -300",
    ] {
        fs::write(&path, format!("* invalid\nV1 a 0 0\n{line}\n.op\n.end\n")).unwrap();
        assert!(check_netlist(&path).is_err(), "{line}");
    }
    fs::remove_file(path).unwrap();
}

#[test]
fn local_models_and_overlapping_probes() {
    let w = simulate(
        "models",
        "V1 a 0 0.5\n.model dref D(IS=1e-14)\n.subckt cell in\nD1 in 0 dref\n.model dref D(IS=2e-14)\n.ends\nX1 a cell\nD2 a 0 dref\n.op\n.probe v(*) v(a) i(*) i(d2)",
    );
    assert_eq!(w.num_probes(), 4);
    let local = w.column_by_name("i(x1.d1)").unwrap()[0];
    let global = w.column_by_name("i(d2)").unwrap()[0];
    near(local - 0.5e-12, 2. * (global - 0.5e-12));
}

#[test]
fn diode_ac_uses_bias_conductance() {
    let w = simulate(
        "diode_ac",
        "V1 a 0 DC 0.55 AC 1\nD1 a 0 dmod\n.model dmod D(Is=1e-14 N=1.2)\n.ac lin 2 10 100\n.print ac ir(d1)",
    );
    let nvt = 1.2 * 298.15 * 8.617333262145e-5_f64;
    near(w.data[0][0], 1e-14 * (0.55 / nvt).exp() / nvt + 1e-12);
}
