// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fmt::Write as _;

use sisim_ir::{Analysis, DeviceKind, NodeId, SimJob, Waveform};

pub fn ng_node_name(nid: NodeId) -> String {
    if nid.is_ground() {
        "0".to_string()
    } else {
        format!("n{}", nid.0)
    }
}

pub fn ng_dev_name(name: &str) -> String {
    name.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' {
                c.to_ascii_lowercase()
            } else {
                '_'
            }
        })
        .collect()
}

fn emit_waveform(wf: &Waveform, tstop: f64) -> Result<String, String> {
    match wf {
        Waveform::Dc(v) => Ok(format!("DC {v:.15e}")),
        Waveform::Pulse {
            v1,
            v2,
            td,
            tr,
            tf,
            pw,
            per,
        } => Ok(format!(
            "PULSE({v1:.15e} {v2:.15e} {td:.15e} {tr:.15e} {tf:.15e} {pw:.15e} {per:.15e})"
        )),
        Waveform::Timed { .. } => Err("extended stimuli require native backend".into()),
        Waveform::Pwl(pts) => {
            let mut s = String::from("PWL(");
            for (t, v) in pts {
                let _ = write!(s, " {t:.15e} {v:.15e}");
            }
            s.push(')');
            Ok(s)
        }
        Waveform::Sin {
            vo,
            va,
            freq,
            td,
            theta,
            phi_deg,
        } => Ok(format!(
            "SIN({vo:.15e} {va:.15e} {freq:.15e} {td:.15e} {theta:.15e} {phi_deg:.15e})"
        )),
        Waveform::Exp {
            v1,
            v2,
            td1,
            tau1,
            td2,
            tau2,
        } => Ok(format!(
            "EXP({v1:.15e} {v2:.15e} {td1:.15e} {tau1:.15e} {td2:.15e} {tau2:.15e})"
        )),
        Waveform::Lfsr(l) => {
            let pts = l.to_pwl(tstop);
            let mut s = String::from("PWL(");
            for (t, v) in pts {
                let _ = write!(s, " {t:.15e} {v:.15e}");
            }
            s.push(')');
            Ok(s)
        }
        Waveform::Pat(p) => {
            let pts = p.to_pwl(tstop)?;
            let mut s = String::from("PWL(");
            for (t, v) in pts {
                let _ = write!(s, " {t:.15e} {v:.15e}");
            }
            s.push(')');
            Ok(s)
        }
    }
}

pub fn emit_ngspice_deck(job: &SimJob) -> Result<String, String> {
    let mut out = String::new();
    let title = if job.title.is_empty() {
        "SISim ngspice reference deck"
    } else {
        &job.title
    };
    let _ = writeln!(out, "{title}");

    let tstop = match &job.analysis {
        Analysis::Tran(tr) => tr.tstop,
        Analysis::Dc(_) => return Err("use the native backend for .DC".into()),
        Analysis::Op => 0.0,
        Analysis::Ac(_) => return Err("ngspice adapter does not support .AC/.LIN".into()),
        Analysis::StatEye(_) => return Err("ngspice does not support .STATEYE".into()),
    };

    let mut aux_counter = 0usize;
    let mut sparam_counter = 0usize;
    let mut subckt_defs = String::new();
    let mut body = String::new();
    for dev in &job.circuit.devices {
        let name = ng_dev_name(&dev.name);
        match &dev.kind {
            DeviceKind::Resistor { n1, n2, resistance } => {
                let _ = writeln!(
                    body,
                    "r_{name} {} {} {:.15e}",
                    ng_node_name(*n1),
                    ng_node_name(*n2),
                    resistance
                );
            }
            DeviceKind::Capacitor {
                n1,
                n2,
                capacitance,
                ic,
            } => {
                if let Some(v0) = ic {
                    let _ = writeln!(
                        body,
                        "c_{name} {} {} {:.15e} IC={v0:.15e}",
                        ng_node_name(*n1),
                        ng_node_name(*n2),
                        capacitance
                    );
                } else {
                    let _ = writeln!(
                        body,
                        "c_{name} {} {} {:.15e}",
                        ng_node_name(*n1),
                        ng_node_name(*n2),
                        capacitance
                    );
                }
            }
            DeviceKind::Inductor {
                n1,
                n2,
                inductance,
                ic,
            } => {
                if let Some(i0) = ic {
                    let _ = writeln!(
                        body,
                        "l_{name} {} {} {:.15e} IC={i0:.15e}",
                        ng_node_name(*n1),
                        ng_node_name(*n2),
                        inductance
                    );
                } else {
                    let _ = writeln!(
                        body,
                        "l_{name} {} {} {:.15e}",
                        ng_node_name(*n1),
                        ng_node_name(*n2),
                        inductance
                    );
                }
            }
            DeviceKind::Mutual {
                l1_name,
                l2_name,
                k,
            } => {
                let _ = writeln!(
                    body,
                    "k_{name} l_{} l_{} {:.15e}",
                    ng_dev_name(l1_name),
                    ng_dev_name(l2_name),
                    k
                );
            }
            DeviceKind::VSource {
                n_pos,
                n_neg,
                waveform,
                rout,
                ..
            } => {
                let wf_str = emit_waveform(waveform, tstop)?;
                if *rout > 0.0 {
                    aux_counter += 1;
                    let int_node = format!("n_aux_vsrc_{aux_counter}");
                    let _ = writeln!(
                        body,
                        "v_{name} {int_node} {} {wf_str}",
                        ng_node_name(*n_neg)
                    );
                    let _ = writeln!(
                        body,
                        "r_aux_vsrc_{aux_counter} {int_node} {} {rout:.15e}",
                        ng_node_name(*n_pos)
                    );
                } else {
                    let _ = writeln!(
                        body,
                        "v_{name} {} {} {wf_str}",
                        ng_node_name(*n_pos),
                        ng_node_name(*n_neg)
                    );
                }
            }
            DeviceKind::ISource {
                n_pos,
                n_neg,
                waveform,
                ..
            } => {
                let wf_str = emit_waveform(waveform, tstop)?;
                let _ = writeln!(
                    body,
                    "i_{name} {} {} {wf_str}",
                    ng_node_name(*n_pos),
                    ng_node_name(*n_neg)
                );
            }
            DeviceKind::Vcvs {
                n_pos,
                n_neg,
                nc_pos,
                nc_neg,
                gain,
            } => {
                let _ = writeln!(
                    body,
                    "e_{name} {} {} {} {} {gain:.15e}",
                    ng_node_name(*n_pos),
                    ng_node_name(*n_neg),
                    ng_node_name(*nc_pos),
                    ng_node_name(*nc_neg)
                );
            }
            DeviceKind::Cccs {
                n_pos,
                n_neg,
                vsource_name,
                gain,
            } => {
                let _ = writeln!(
                    body,
                    "f_{name} {} {} v_{} {gain:.15e}",
                    ng_node_name(*n_pos),
                    ng_node_name(*n_neg),
                    ng_dev_name(vsource_name)
                );
            }
            DeviceKind::Vccs {
                n_pos,
                n_neg,
                nc_pos,
                nc_neg,
                gm,
            } => {
                let _ = writeln!(
                    body,
                    "g_{name} {} {} {} {} {gm:.15e}",
                    ng_node_name(*n_pos),
                    ng_node_name(*n_neg),
                    ng_node_name(*nc_pos),
                    ng_node_name(*nc_neg)
                );
            }
            DeviceKind::Ccvs {
                n_pos,
                n_neg,
                vsource_name,
                rm,
            } => {
                let _ = writeln!(
                    body,
                    "h_{name} {} {} v_{} {rm:.15e}",
                    ng_node_name(*n_pos),
                    ng_node_name(*n_neg),
                    ng_dev_name(vsource_name)
                );
            }
            DeviceKind::IdealTLine {
                n1_pos,
                n1_neg,
                n2_pos,
                n2_neg,
                z0,
                td,
            } => {
                let _ = writeln!(
                    body,
                    "t_{name} {} {} {} {} Z0={z0:.15e} TD={td:.15e}",
                    ng_node_name(*n1_pos),
                    ng_node_name(*n1_neg),
                    ng_node_name(*n2_pos),
                    ng_node_name(*n2_neg)
                );
            }
            DeviceKind::SParam(sp) => {
                sparam_counter += 1;
                let sub_name = format!("sparam_macro_{sparam_counter}");
                let cfg = sisim_fit::FitConfig {
                    order: if sp.ports.len() >= 16 { 20 } else { 24 },
                    ..sisim_fit::FitConfig::default()
                };
                let model =
                    sisim_fit::fit_network(&sp.network, sp.z0_override, &cfg).map_err(|e| {
                        format!(
                            "failed to synthesize SPICE macromodel for '{}': {e}",
                            dev.name
                        )
                    })?;
                subckt_defs.push_str(&sisim_fit::synthesize_spice_subcircuit(
                    &model, &sub_name, true,
                ));
                subckt_defs.push('\n');

                let _ = write!(body, "x_{name}");
                for &(np, nn) in &sp.ports {
                    let _ = write!(body, " {} {}", ng_node_name(np), ng_node_name(nn));
                }
                let _ = writeln!(body, " {sub_name}");
            }
            other => {
                return Err(format!("unsupported device in ngspice emit: {other:?}"));
            }
        }
    }
    out.push_str(&subckt_defs);
    out.push_str(&body);

    if job.options.gshunt > 0.0 {
        let _ = writeln!(out, ".option rshunt={:.15e}", 1.0 / job.options.gshunt);
    }
    let _ = writeln!(
        out,
        ".option reltol={:.15e} abstol={:.15e} vntol={:.15e} gmin={:.15e}",
        job.options.reltol, job.options.abstol, job.options.vntol, job.options.gmin
    );

    if !job.circuit.ic.is_empty() {
        let _ = write!(out, ".ic");
        for &(nid, val) in &job.circuit.ic {
            if !nid.is_ground() {
                let _ = write!(out, " v({})={val:.15e}", ng_node_name(nid));
            }
        }
        out.push('\n');
    }

    match &job.analysis {
        Analysis::Tran(tr) => {
            let tmax = tr.effective_tmax();
            let uic = if tr.uic { " uic" } else { "" };
            let _ = writeln!(
                out,
                ".tran {:.15e} {:.15e} {:.15e} {:.15e}{uic}",
                tr.tstep, tr.tstop, tr.tstart, tmax
            );
        }
        Analysis::Dc(_) => return Err("use the native backend for .DC".into()),
        Analysis::Op => {
            let _ = writeln!(out, ".op");
        }
        Analysis::Ac(_) => return Err("unsupported .AC/.LIN".into()),
        Analysis::StatEye(_) => return Err("unsupported .STATEYE".into()),
    }

    let _ = writeln!(out, ".end");
    Ok(out)
}
