// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

pub mod emit;
pub mod runner;

use std::path::PathBuf;
use std::time::Instant;

use sisim_ir::{Analysis, Backend, DeviceKind, ProbeExpr, RunStats, SimJob, Waveform};
use sisim_source::Diagnostic;
use sisim_source::code::*;
use sisim_wave::{RunStatus, WaveHeader, WaveSink, read_raw_file};

#[derive(Debug, Clone, Default)]
pub struct NgspiceBackend {
    pub binary_override: Option<PathBuf>,
}

impl NgspiceBackend {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_binary(path: PathBuf) -> Self {
        Self {
            binary_override: Some(path),
        }
    }
}

impl Backend for NgspiceBackend {
    fn name(&self) -> &'static str {
        "ngspice"
    }

    fn check(&self, job: &SimJob) -> Result<(), Vec<Diagnostic>> {
        let mut errs = Vec::new();
        if !job.tf.is_empty()
            || matches!(&job.analysis, Analysis::Tran(tr) if tr.simstart!=0. || tr.segments.len()>1)
        {
            errs.push(Diagnostic::error(
                E_CAP_UNSUPPORTED,
                "use the native backend for .TF, SIMSTART or segmented .TRAN",
                job.analysis_origin.clone(),
            ));
        }
        match &job.analysis {
            Analysis::Tran(_) | Analysis::Op => {}
            Analysis::Dc(_) => errs.push(Diagnostic::error(
                E_CAP_UNSUPPORTED,
                "use the native backend for .DC",
                job.analysis_origin.clone(),
            )),
            Analysis::Ac(_) => {
                errs.push(Diagnostic::error(
                    E_CAP_UNSUPPORTED,
                    "ngspice backend adapter does not support .AC/.LIN analysis; use --backend rust",
                    job.analysis_origin.clone(),
                ));
            }
            Analysis::StatEye(_) => {
                errs.push(Diagnostic::error(
                    E_CAP_STATEYE,
                    "ngspice backend does not support .STATEYE analysis",
                    job.analysis_origin.clone(),
                ));
            }
        }
        for dev in &job.circuit.devices {
            match &dev.kind {
                DeviceKind::Behavioral { .. } | DeviceKind::Nonlinear(_) => {
                    errs.push(Diagnostic::error(
                        E_CAP_UNSUPPORTED,
                        "basic nonlinear models require the native backend",
                        dev.origin.clone(),
                    ))
                }
                DeviceKind::Resistor { .. }
                | DeviceKind::Capacitor { .. }
                | DeviceKind::Inductor { .. }
                | DeviceKind::Mutual { .. }
                | DeviceKind::Vcvs { .. }
                | DeviceKind::Cccs { .. }
                | DeviceKind::Vccs { .. }
                | DeviceKind::Ccvs { .. }
                | DeviceKind::IdealTLine { .. }
                | DeviceKind::SParam(_) => {}
                DeviceKind::VSource { waveform, .. } | DeviceKind::ISource { waveform, .. } => {
                    if let Waveform::Pat(p) = waveform
                        && p.has_high_z()
                    {
                        errs.push(Diagnostic::error(
                            E_CAP_PAT_HIGHZ,
                            format!(
                                "source '{}' uses PAT High-Z ('Z') state which ngspice PWL adapter cannot represent",
                                dev.name
                            ),
                            dev.origin.clone(),
                        ));
                    }
                }
                DeviceKind::FosterVccs { .. } => {
                    errs.push(Diagnostic::error(
                        E_CAP_UNSUPPORTED,
                        format!(
                            "ngspice backend does not support G... FOSTER element '{}'",
                            dev.name
                        ),
                        dev.origin.clone(),
                    ));
                }
                DeviceKind::RlgcLine(_) => {
                    errs.push(Diagnostic::error(
                        E_CAP_UNSUPPORTED,
                        format!("ngspice backend does not support W-line '{}'", dev.name),
                        dev.origin.clone(),
                    ));
                }
                DeviceKind::IbisBuffer(_) => {
                    errs.push(Diagnostic::error(
                        E_CAP_UNSUPPORTED,
                        format!(
                            "ngspice backend does not support IBIS B element '{}'",
                            dev.name
                        ),
                        dev.origin.clone(),
                    ));
                }
                DeviceKind::Port(_) => {
                    errs.push(Diagnostic::error(
                        E_CAP_UNSUPPORTED,
                        format!(
                            "ngspice backend does not support P port element '{}'",
                            dev.name
                        ),
                        dev.origin.clone(),
                    ));
                }
            }
        }
        if errs.is_empty() { Ok(()) } else { Err(errs) }
    }

    fn run(&self, job: &SimJob, sink: &mut dyn WaveSink) -> Result<RunStats, Vec<Diagnostic>> {
        self.check(job)?;
        let t0 = Instant::now();
        let bin = runner::locate_ngspice(self.binary_override.as_deref()).map_err(|msg| {
            vec![Diagnostic::error(
                E_NGSPICE_FAILED,
                msg,
                job.analysis_origin.clone(),
            )]
        })?;

        let deck_text = emit::emit_ngspice_deck(job).map_err(|msg| {
            vec![Diagnostic::error(
                E_NGSPICE_FAILED,
                msg,
                job.analysis_origin.clone(),
            )]
        })?;

        let raw_path = runner::run_ngspice_batch(&bin, &deck_text).map_err(|msg| {
            vec![Diagnostic::error(
                E_NGSPICE_FAILED,
                msg,
                job.analysis_origin.clone(),
            )]
        })?;

        let plots = read_raw_file(&raw_path).map_err(|e| {
            let _ = std::fs::remove_file(&raw_path);
            vec![Diagnostic::error(
                E_NGSPICE_FAILED,
                format!("failed to read ngspice raw output: {e}"),
                job.analysis_origin.clone(),
            )]
        })?;
        let _ = std::fs::remove_file(&raw_path);

        let plot = plots.into_iter().next().ok_or_else(|| {
            vec![Diagnostic::error(
                E_NGSPICE_FAILED,
                "ngspice raw output contained no plots",
                job.analysis_origin.clone(),
            )]
        })?;

        let mut header = WaveHeader::new(
            job.title.clone(),
            job.probes.iter().map(|p| p.column_info()).collect(),
        );
        header.job_label = job.label.clone();

        sink.begin(&header).map_err(|e| {
            vec![Diagnostic::error(
                E_NGSPICE_FAILED,
                format!("WaveSink::begin failed: {e}"),
                job.analysis_origin.clone(),
            )]
        })?;

        // Build lookup from ngspice raw variable names to column index
        let find_node_col = |nid: sisim_ir::NodeId| -> Option<usize> {
            if nid.is_ground() {
                return None;
            }
            let target_flat = emit::ng_node_name(nid);
            let target_v = format!("v({target_flat})");
            plot.variables.iter().position(|v| {
                let ln = v.name.to_ascii_lowercase();
                ln == target_flat || ln == target_v
            })
        };

        let mut probe_sources: Vec<Result<ProbeEvalSource, String>> =
            Vec::with_capacity(job.probes.len());
        for probe in &job.probes {
            let src: Result<ProbeEvalSource, String> = (|| match &probe.expr {
                ProbeExpr::NodeVoltage(n)
                | ProbeExpr::AcVoltage {
                    pos: n, neg: None, ..
                } => {
                    if n.is_ground() {
                        Ok(ProbeEvalSource::Const(0.0))
                    } else {
                        find_node_col(*n).map(ProbeEvalSource::Col).ok_or_else(|| {
                            format!("ngspice raw missing node for probe '{}'", probe.label)
                        })
                    }
                }
                ProbeExpr::DiffVoltage(np, nn)
                | ProbeExpr::AcVoltage {
                    pos: np,
                    neg: Some(nn),
                    ..
                } => {
                    let cp = if np.is_ground() {
                        None
                    } else {
                        Some(find_node_col(*np).ok_or_else(|| {
                            format!("ngspice raw missing +node for probe '{}'", probe.label)
                        })?)
                    };
                    let cn = if nn.is_ground() {
                        None
                    } else {
                        Some(find_node_col(*nn).ok_or_else(|| {
                            format!("ngspice raw missing -node for probe '{}'", probe.label)
                        })?)
                    };
                    Ok(ProbeEvalSource::Diff(cp, cn))
                }
                ProbeExpr::LinearVoltage { terms, offset } => {
                    let mut cols = Vec::new();
                    for &(coeff, nid) in terms {
                        if !nid.is_ground() {
                            let c = find_node_col(nid).ok_or_else(|| {
                                format!("ngspice raw missing node for probe '{}'", probe.label)
                            })?;
                            cols.push((coeff, c));
                        }
                    }
                    Ok(ProbeEvalSource::Linear(cols, *offset))
                }
                ProbeExpr::Formula(_) | ProbeExpr::Power { .. } => {
                    Err("formula and power probes require the native backend".into())
                }
                ProbeExpr::BranchCurrent(dev_name)
                | ProbeExpr::AcCurrent {
                    device: dev_name, ..
                } => {
                    let flat = emit::ng_dev_name(dev_name);
                    let candidates = [
                        format!("i({flat})"),
                        format!("{flat}#branch"),
                        format!("i(v_{flat})"),
                        format!("v_{flat}#branch"),
                        format!("i(l_{flat})"),
                        format!("l_{flat}#branch"),
                    ];
                    plot.variables
                        .iter()
                        .position(|v| {
                            let ln = v.name.to_ascii_lowercase();
                            candidates.iter().any(|c| c == &ln)
                        })
                        .map(ProbeEvalSource::Col)
                        .ok_or_else(|| {
                            format!("ngspice raw missing branch current for '{}'", probe.label)
                        })
                }
            })();
            probe_sources.push(src);
        }

        let mut eval_srcs = Vec::with_capacity(probe_sources.len());
        for ps in probe_sources {
            match ps {
                Ok(s) => eval_srcs.push(s),
                Err(msg) => {
                    let _ = sink.finish(RunStatus::Failed);
                    return Err(vec![Diagnostic::error(
                        E_NGSPICE_FAILED,
                        msg,
                        job.analysis_origin.clone(),
                    )]);
                }
            }
        }

        let time_col = &plot.values[0];
        let mut row_vals = vec![0.0_f64; eval_srcs.len()];
        let tstart = match &job.analysis {
            Analysis::Tran(tr) => tr.tstart,
            _ => 0.0,
        };
        let mut pushed = 0usize;
        for (pt_idx, &t) in time_col.iter().enumerate() {
            if t + 1e-18 < tstart {
                continue;
            }
            for (k, src) in eval_srcs.iter().enumerate() {
                row_vals[k] = match src {
                    ProbeEvalSource::Const(c) => *c,
                    ProbeEvalSource::Col(c) => plot.values[*c][pt_idx],
                    ProbeEvalSource::Diff(cp, cn) => {
                        let vp = cp.map(|c| plot.values[c][pt_idx]).unwrap_or(0.0);
                        let vn = cn.map(|c| plot.values[c][pt_idx]).unwrap_or(0.0);
                        vp - vn
                    }
                    ProbeEvalSource::Linear(terms, off) => {
                        let mut acc = *off;
                        for &(w, c) in terms {
                            acc += w * plot.values[c][pt_idx];
                        }
                        acc
                    }
                };
            }
            sink.push(t, &row_vals).map_err(|e| {
                let _ = sink.finish(RunStatus::Failed);
                vec![Diagnostic::error(
                    E_NGSPICE_FAILED,
                    format!("WaveSink::push failed: {e}"),
                    job.analysis_origin.clone(),
                )]
            })?;
            pushed += 1;
        }

        sink.finish(RunStatus::Ok).map_err(|e| {
            vec![Diagnostic::error(
                E_NGSPICE_FAILED,
                format!("WaveSink::finish failed: {e}"),
                job.analysis_origin.clone(),
            )]
        })?;

        Ok(RunStats {
            backend_name: "ngspice",
            accepted_steps: pushed,
            rejected_steps: 0,
            nr_iterations: 0,
            elapsed_secs: t0.elapsed().as_secs_f64(),
            warnings: Vec::new(),
            extra_outputs: Vec::new(),
            measures: Vec::new(),
        })
    }
}

enum ProbeEvalSource {
    Const(f64),
    Col(usize),
    Diff(Option<usize>, Option<usize>),
    Linear(Vec<(f64, usize)>, f64),
}
