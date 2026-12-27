// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::HashMap;

use sisim_expr::{EvalContext, EvalError, eval_expr, parse_expr};
use sisim_ir::{MeasureDomain, MeasureOp, SimJob, WhenRhs};
use sisim_wave::{
    MeasureRecord, Waveforms, derivative_at, eval_at, eval_stat, find_crossing,
    find_signal_crossing, pp_jitter,
};

struct MeasureEvalCtx {
    vars: HashMap<String, f64>,
}

impl EvalContext for MeasureEvalCtx {
    fn get_var(&self, name_lower: &str) -> Option<f64> {
        self.vars.get(name_lower).copied()
    }

    fn call_user_fn(&self, _name_lower: &str, _args: &[f64]) -> Option<Result<f64, EvalError>> {
        None
    }
}

/// Evaluate all `.MEASURE` directives for `job` against its recorded `Waveforms`
/// (and any precomputed engine measurements such as `.STATEYE` `Heye`/`Veye`).
pub fn evaluate_job_measures(
    job: &SimJob,
    wf: Option<&Waveforms>,
    engine_measures: &[MeasureRecord],
) -> Vec<MeasureRecord> {
    let mut ctx = MeasureEvalCtx {
        vars: job.params_snapshot.iter().cloned().collect(),
    };
    let engine_map: HashMap<String, Option<f64>> = engine_measures
        .iter()
        .map(|r| (r.name.to_ascii_lowercase(), r.value))
        .collect();

    let mut out = Vec::with_capacity(job.measures.len());
    for m in &job.measures {
        let val = match &m.op {
            MeasureOp::StatEye { .. } => engine_map
                .get(&m.name.to_ascii_lowercase())
                .copied()
                .flatten(),
            MeasureOp::Param { expr } => parse_expr(expr)
                .ok()
                .and_then(|ast| eval_expr(&ast, &ctx).ok())
                .filter(|v| v.is_finite()),
            MeasureOp::TrigTarg {
                trig_probe,
                trig_val,
                trig_edge,
                targ_probe,
                targ_val,
                targ_edge,
            } => wf.and_then(|w| {
                let y_tr = w.data.get(*trig_probe)?;
                let y_tg = w.data.get(*targ_probe)?;
                let t1 = find_crossing(&w.time, y_tr, *trig_val, *trig_edge)?;
                let t2 = find_crossing(&w.time, y_tg, *targ_val, *targ_edge)?;
                Some(t2 - t1)
            }),
            MeasureOp::PpJitter {
                probe,
                val,
                edge,
                kind,
            } => wf.and_then(|w| pp_jitter(&w.time, w.data.get(*probe)?, *val, *edge, *kind)),
            MeasureOp::When {
                derivative,
                find_probe,
                lhs_probe,
                rhs,
                edge,
            } => wf.and_then(|w| {
                let y_lhs = w.data.get(*lhs_probe)?;
                let x_cross = match rhs {
                    WhenRhs::Const(c) => find_crossing(&w.time, y_lhs, *c, *edge)?,
                    WhenRhs::Probe(rp) => {
                        let y_rhs = w.data.get(*rp)?;
                        find_signal_crossing(&w.time, y_lhs, y_rhs, *edge)?
                    }
                };
                match find_probe {
                    Some(fp) => {
                        let y_f = w.data.get(*fp)?;
                        if *derivative {
                            derivative_at(&w.time, y_f, x_cross)
                        } else {
                            eval_at(&w.time, y_f, x_cross)
                        }
                    }
                    None => Some(x_cross),
                }
            }),
            MeasureOp::FindAt {
                probe,
                at,
                derivative,
                from,
                to,
            } => wf.and_then(|w| {
                if from.is_some_and(|x| *at < x) || to.is_some_and(|x| *at > x) {
                    return None;
                }
                let y = w.data.get(*probe)?;
                if *derivative {
                    derivative_at(&w.time, y, *at)
                } else {
                    eval_at(&w.time, y, *at)
                }
            }),
            MeasureOp::Stat {
                kind,
                probe,
                from,
                to,
            } => wf.and_then(|w| {
                let y = w.data.get(*probe)?;
                eval_stat(&w.time, y, *kind, *from, *to)
            }),
        };

        if let Some(v) = val {
            ctx.vars.insert(m.name.to_ascii_lowercase(), v);
        }
        out.push(MeasureRecord {
            name: m.name.clone(),
            value: val,
        });
    }
    out
}

/// Extension for `.MEASURE` output file based on analysis domain.
pub fn measure_file_ext(job: &SimJob) -> &'static str {
    let first_dom = job.measures.first().map(|m| m.domain);
    match first_dom {
        Some(MeasureDomain::Dc) => "ms0",
        Some(MeasureDomain::Ac) => "ma0",
        Some(MeasureDomain::StatEye) => "mste0",
        _ => match job.analysis {
            sisim_ir::Analysis::Dc(_) => "ms0",
            sisim_ir::Analysis::Ac(_) => "ma0",
            sisim_ir::Analysis::StatEye(_) => "mste0",
            _ => "mt0",
        },
    }
}
