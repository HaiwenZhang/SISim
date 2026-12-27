// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors
use crate::{circuit::EngineCircuit, linalg::LinearSolver};
use sisim_ir::{DeviceKind, ExtraOutput, NodeId, ProbeExpr, ProbeSpec, SimJob};
use sisim_source::{Diagnostic, code::E_SYNTAX};
use std::fmt::Write;

fn artifact(ext: &str, text: String) -> ExtraOutput {
    ExtraOutput {
        rel_path: format!("*.{ext}"),
        bytes: text.into_bytes(),
    }
}

pub fn operating_point(job: &SimJob, circuit: &EngineCircuit, sol: &[f64]) -> ExtraOutput {
    let mut text = format!(
        "Operating point at {} C\nnode voltage_V\n",
        job.options.temp_c
    );
    for i in 1..job.circuit.nodes.num_nodes() {
        let n = NodeId(i as u32);
        writeln!(
            text,
            "{} {:.10e}",
            job.circuit.nodes.name(n),
            EngineCircuit::node_v(sol, n)
        )
        .unwrap();
    }
    text.push_str("\nelement current_A absorbed_W\n");
    let (mut absorbed, mut delivered) = (0., 0.);
    for dev in &job.circuit.devices {
        let Some((pos, neg)) = dev.output_pair() else {
            continue;
        };
        let probes = [
            ProbeExpr::BranchCurrent(dev.name.clone()),
            ProbeExpr::Power {
                device: dev.name.clone(),
                pos,
                neg,
            },
        ]
        .map(|expr| ProbeSpec {
            label: String::new(),
            origin: dev.origin.clone(),
            expr,
        });
        let mut vals = [0.; 2];
        circuit.eval_probes(0., &probes, sol, &mut vals);
        let [current, power] = vals;
        absorbed += power.max(0.);
        delivered += (-power).max(0.);
        writeln!(text, "{} {current:.10e} {power:.10e}", dev.name).unwrap();
    }
    writeln!(
        text,
        "\nabsorbed_W {absorbed:.10e}\ndelivered_W {delivered:.10e}\nbalance_W {:.10e}",
        absorbed - delivered
    )
    .unwrap();
    artifact("op", text)
}

fn inject(rhs: &mut [f64], a: NodeId, b: NodeId) {
    if !a.is_ground() {
        rhs[a.index() - 1] += 1.;
    }
    if !b.is_ground() {
        rhs[b.index() - 1] -= 1.;
    }
}

pub fn transfer(
    job: &SimJob,
    circuit: &mut EngineCircuit,
    solver: &mut LinearSolver,
    op: &[f64],
) -> Result<ExtraOutput, Vec<Diagnostic>> {
    let error = |s: String| {
        vec![Diagnostic::error(
            E_SYNTAX,
            format!(".TF: {s}"),
            job.analysis_origin.clone(),
        )]
    };
    // Remove independent excitations and use the same DC Jacobian for both port tests.
    let (a, _) = circuit.assemble_dc(op, 1., 0., false);
    solver
        .factor_or_refactor(&a)
        .map_err(|e| error(e.to_string()))?;
    let mut text = String::from("output input gain rin_ohm rout_ohm\n");
    let v = |x: &[f64], a, b| EngineCircuit::node_v(x, a) - EngineCircuit::node_v(x, b);
    for (idx, src) in &job.tf {
        let mut rhs = vec![0.; circuit.num_vars];
        let mut sol = rhs.clone();
        let solve =
            |rhs: &[f64], x: &mut [f64]| solver.solve(rhs, x).map_err(|e| error(e.to_string()));
        let dev = job
            .circuit
            .devices
            .iter()
            .find(|d| d.name == *src)
            .ok_or_else(|| error(src.clone()))?;
        let rin = match dev.kind {
            DeviceKind::VSource { .. } => {
                let br = circuit.branch_by_name[src];
                rhs[br] = 1.;
                solve(&rhs, &mut sol)?;
                -1. / sol[br]
            }
            DeviceKind::ISource { n_pos, n_neg, .. } => {
                inject(&mut rhs, n_neg, n_pos);
                solve(&rhs, &mut sol)?;
                v(&sol, n_neg, n_pos)
            }
            _ => return Err(error("expected independent source".into())),
        };
        let probe = &job.probes[*idx];
        rhs.fill(0.);
        let (gain, rout) = match &probe.expr {
            ProbeExpr::NodeVoltage(a) | ProbeExpr::DiffVoltage(a, _) => {
                let b = match probe.expr {
                    ProbeExpr::DiffVoltage(_, b) => b,
                    _ => NodeId::GROUND,
                };
                let gain = v(&sol, *a, b);
                inject(&mut rhs, *a, b);
                solve(&rhs, &mut sol)?;
                (gain, v(&sol, *a, b))
            }
            ProbeExpr::BranchCurrent(n) => {
                let br = *circuit
                    .branch_by_name
                    .get(n)
                    .ok_or_else(|| error("use I(Vsense) for current output".into()))?;
                let gain = sol[br];
                rhs[br] = 1.;
                solve(&rhs, &mut sol)?;
                (gain, -1. / sol[br])
            }
            _ => return Err(error("expected voltage or voltage-source current".into())),
        };
        writeln!(
            text,
            "{} {src} {gain:.10e} {rin:.10e} {rout:.10e}",
            probe.label
        )
        .unwrap();
    }
    Ok(artifact("tf", text))
}
