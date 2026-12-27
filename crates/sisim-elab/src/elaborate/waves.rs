// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use super::*;

pub(super) fn source(
    ast: &SourceFnAst,
    params: &[(String, String)],
    scope: &ParamScope,
    origin: &Origin,
    ctx: &mut ExpandCtx<'_>,
) -> Option<Waveform> {
    let mut wave = elaborate_waveform(ast, scope, ctx.pat_defs, origin, ctx.diags)?;
    let mut repeat = None;
    let mut stop = None;
    let mut hold = 0.;
    let error = |msg: &str| Diagnostic::error(E_BAD_WAVEFORM, msg, origin.clone());
    if let Waveform::Pwl(points) = &mut wave {
        if let Some(file) = find_kv(params, "file") {
            let file = scope.resolve_str(file);
            let Some(path) =
                ExternalCache::resolve_existing_file(&file, origin, ctx.sources, ctx.search)
            else {
                ctx.diags
                    .push(error(&format!("PWL file '{file}' not found")));
                return None;
            };
            let text = std::fs::read_to_string(&path)
                .map_err(|e| ctx.diags.push(error(&format!("PWL {file}: {e}"))))
                .ok()?;
            for (idx, line) in text.lines().enumerate() {
                let line = line.split(['#', '$', ';']).next()?.trim();
                if line.is_empty() || line.starts_with('*') {
                    continue;
                }
                let fields = line
                    .split(|c: char| c.is_whitespace() || c == ',')
                    .filter(|s| !s.is_empty())
                    .collect::<Vec<_>>();
                if fields.len() != 2 {
                    ctx.diags.push(error(&format!(
                        "expected time and value in {file}:{}",
                        idx + 1
                    )));
                    return None;
                }
                if points.is_empty() && fields[0].eq_ignore_ascii_case("time") {
                    continue;
                }
                points.push((
                    scope.eval_str(fields[0], origin, ctx.diags)?,
                    scope.eval_str(fields[1], origin, ctx.diags)?,
                ));
            }
        }
        if points.is_empty() || points[0].0 < 0. || points.windows(2).any(|p| p[0].0 > p[1].0) {
            ctx.diags
                .push(error("PWL requires nonnegative, ordered times"));
            return None;
        }
        let mut eval = |k: &str, default: f64| match find_kv(params, k) {
            Some(x) => scope.eval_str(x, origin, ctx.diags),
            None => Some(default),
        };
        let delay = eval("td", 0.)?;
        let end = points.last()?.0;
        if params
            .iter()
            .any(|(k, _)| matches!(k.as_str(), "r" | "period" | "per"))
        {
            let from = eval("r", 0.)?;
            let per = eval("per", end - from)?;
            let period = eval("period", per)?;
            if from < 0. || from >= end || period < end - from || !period.is_finite() {
                ctx.diags.push(error("invalid PWL repeat interval"));
                return None;
            }
            repeat = Some((from + delay, period));
        }
        if find_kv(params, "rstop").is_some() {
            stop = Some(eval("rstop", 0.)?);
            hold = eval("stopvalue", points.last()?.1)?;
        }
        for p in points {
            p.0 += delay;
        }
    } else if let Some(raw) = find_kv(params, "cycles").or_else(|| find_kv(params, "ncycles")) {
        let n = scope.eval_str(raw, origin, ctx.diags)?;
        let (td, per, v) = match &wave {
            Waveform::Pulse { td, per, v1, .. } => (*td, *per, *v1),
            Waveform::Sin { td, freq, vo, .. } => (*td, freq.recip(), *vo),
            _ => {
                ctx.diags.push(error("cycles requires PULSE or SIN"));
                return None;
            }
        };
        if n <= 0. || n.fract() != 0. || per <= 0. || !per.is_finite() {
            ctx.diags
                .push(error("invalid stimulus period or cycle count"));
            return None;
        }
        stop = Some(td + n * per);
        hold = v;
    }
    if repeat.is_some() || stop.is_some() {
        Some(Waveform::Timed {
            wave: Box::new(wave),
            repeat,
            stop,
            hold,
        })
    } else {
        Some(wave)
    }
}
