// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use super::*;
type Row = Vec<(String, f64)>;

fn category(kind: &StmtKind) -> Option<&'static str> {
    Some(match kind {
        StmtKind::Sweep(k, _) => category(k)?,
        StmtKind::Op => "op",
        StmtKind::Tran(_) => "tran",
        StmtKind::Dc { .. } => "dc",
        StmtKind::Ac(_) => "ac",
        StmtKind::StatEye(_) => "stateye",
        _ => return None,
    })
}

fn override_params(stmts: &mut Vec<Stmt>, row: &Row, origin: &Origin) {
    let mut depth = 0;
    for s in stmts.iter_mut() {
        match &mut s.kind {
            StmtKind::Subckt(_) => depth += 1,
            StmtKind::Ends(_) => depth -= 1,
            StmtKind::Param(defs) if depth == 0 => {
                defs.retain(|d| match d {
                    ParamDef::Var { name, .. } => {
                        !row.iter().any(|(k, _)| name.eq_ignore_ascii_case(k))
                    }
                    _ => true,
                });
            }
            StmtKind::Element(e) if depth == 0 => {
                let Some((_, x)) = row.iter().find(|(k, _)| e.name.eq_ignore_ascii_case(k)) else {
                    continue;
                };
                match &mut e.kind {
                    ElementKind::Resistor { value, .. }
                    | ElementKind::Capacitor { value, .. }
                    | ElementKind::Inductor { value, .. } => *value = x.to_string(),
                    ElementKind::VSource { dc, waveform, .. }
                    | ElementKind::ISource { dc, waveform, .. } => {
                        *dc = Some(x.to_string());
                        *waveform = None;
                    }
                    _ => {}
                }
            }
            _ => {}
        }
    }
    if !row.is_empty() {
        let defs = row
            .iter()
            .map(|(name, x)| ParamDef::Var {
                name: name.clone(),
                expr: x.to_string(),
            })
            .collect();
        stmts.insert(
            0,
            Stmt {
                kind: StmtKind::Param(defs),
                origin: origin.clone(),
                raw: "".into(),
            },
        );
    }
}

fn active(stmts: &[Stmt], diags: &mut Vec<Diagnostic>) -> Option<Vec<Stmt>> {
    if !stmts
        .iter()
        .any(|s| matches!(s.kind, StmtKind::Conditional(..)))
    {
        return Some(stmts.to_vec());
    }
    let mut stack = Vec::new();
    let mut out = Vec::new();
    let mut enabled = true;
    let mut defs = Vec::new();
    let mut depth = 0;
    for s in stmts {
        if let StmtKind::Conditional(cmd, expr) = &s.kind {
            let mut test = || {
                let mut scope = ParamScope::new();
                scope.define_batch(&defs, diags);
                scope
                    .eval_str(expr, &s.origin, diags)
                    .is_some_and(|v| v != 0.)
            };
            if cmd == ".if" {
                let parent = enabled;
                enabled = parent && test();
                stack.push((parent, enabled, false));
            } else if let Some((parent, taken, otherwise)) = stack.last_mut() {
                if cmd == ".endif" {
                    enabled = *parent;
                    stack.pop();
                } else if *otherwise {
                    diags.push(Diagnostic::error(
                        E_SYNTAX,
                        "unexpected branch after .ELSE",
                        s.origin.clone(),
                    ));
                    return None;
                } else {
                    *otherwise = cmd == ".else";
                    enabled = *parent && !*taken && (*otherwise || test());
                    *taken |= enabled;
                }
            } else {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    "unmatched conditional",
                    s.origin.clone(),
                ));
                return None;
            }
        } else if enabled {
            match &s.kind {
                StmtKind::Subckt(_) => depth += 1,
                StmtKind::Ends(_) => depth -= 1,
                StmtKind::Param(d) if depth == 0 => {
                    defs.extend(d.iter().map(|p| (p.clone(), s.origin.clone())))
                }
                _ => {}
            }
            out.push(s.clone());
        }
    }
    if !stack.is_empty() {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            "missing .ENDIF",
            stmts.last()?.origin.clone(),
        ));
        return None;
    }
    Some(out)
}

fn rows(
    spec: &[String],
    stmts: &[Stmt],
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<Vec<Row>> {
    let mut scope = ParamScope::new();
    let mut defs = Vec::new();
    let mut depth = 0;
    for s in stmts {
        match &s.kind {
            StmtKind::Subckt(_) => depth += 1,
            StmtKind::Ends(_) => depth -= 1,
            StmtKind::Param(d) if depth == 0 => {
                defs.extend(d.iter().map(|p| (p.clone(), s.origin.clone())))
            }
            _ => {}
        }
    }
    scope.define_batch(&defs, diags);
    let mut eval = |x: &str| scope.eval_str(x.trim_matches(['[', ']', '"']), origin, diags);
    let key = spec.first()?.to_ascii_lowercase();
    if let Some(id) = key.strip_prefix("data=") {
        let (names, values) = stmts.iter().find_map(|s| match &s.kind {
            StmtKind::Data(n, k, v) if n == id => Some((k, v)),
            _ => None,
        })?;
        return values
            .chunks_exact(names.len())
            .map(|chunk| {
                names
                    .iter()
                    .zip(chunk)
                    .map(|(k, x)| Some((k.clone(), eval(x)?)))
                    .collect()
            })
            .collect();
    }
    let mut out = Vec::new();
    let mut push = |v: f64| out.push(vec![(key.clone(), v)]);
    if spec.len() == 4 && !spec[1].eq_ignore_ascii_case("poi") {
        let arg = |k: &str, i: usize| {
            spec.iter()
                .find_map(|s| s.strip_prefix(k))
                .unwrap_or(&spec[i])
        };
        let (start, stop, step) = (
            eval(arg("start=", 1))?,
            eval(arg("stop=", 2))?,
            eval(arg("step=", 3))?,
        );
        let n = (stop - start) / step;
        if !step.is_finite() || !(0.0..1e6).contains(&n) {
            return None;
        }
        for i in 0..=(n + 4. * f64::EPSILON * n).floor() as usize {
            push(step.mul_add(i as f64, start));
        }
    } else if spec.len() >= 4 && spec[1].eq_ignore_ascii_case("poi") {
        if eval(&spec[2])? != (spec.len() - 3) as f64 {
            return None;
        }
        for s in &spec[3..] {
            push(eval(s)?);
        }
    } else if spec.len() == 5 {
        let kind = spec[1].to_ascii_lowercase();
        let (n, start, stop) = (eval(&spec[2])?, eval(&spec[3])?, eval(&spec[4])?);
        if !(1.0..=1e6).contains(&n) || n.fract() != 0. {
            return None;
        }
        if kind == "lin" {
            for k in 0..n as usize {
                push(start + (stop - start) * k as f64 / (n - 1.).max(1.));
            }
        } else {
            let base: f64 = match kind.as_str() {
                "dec" => 10.,
                "oct" => 2.,
                _ => return None,
            };
            if start <= 0. || stop < start {
                return None;
            }
            let count = (stop / start).log(base) * n;
            if count > 1e6 {
                return None;
            }
            for k in 0..=(count + 1e-12) as usize {
                push(start * base.powf(k as f64 / n));
            }
        }
    } else {
        return None;
    }
    Some(out)
}

pub(super) struct Plan {
    pub label: Option<String>,
    pub variants: Vec<(f64, Vec<Stmt>)>,
    pub axis: Option<String>,
}

pub(super) fn build(
    stmts: &[Stmt],
    label: Option<String>,
    diags: &mut Vec<Diagnostic>,
) -> Vec<Plan> {
    let mut plans = Vec::new();
    let mut analyses: Vec<_> = stmts
        .iter()
        .enumerate()
        .filter_map(|(i, s)| category(&s.kind).map(|k| (i, k)))
        .collect();
    if !analyses.iter().any(|(_, k)| *k == "tran")
        && let Some(s) = stmts.iter().find(|s| matches!(s.kind, StmtKind::Four(..)))
    {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            ".FOUR requires a .TRAN analysis",
            s.origin.clone(),
        ));
    }
    if !analyses.iter().any(|(_, k)| *k == "ac")
        && let Some(i) = stmts
            .iter()
            .position(|s| matches!(s.kind, StmtKind::Lin(_)))
    {
        analyses.push((i, "ac"));
    }
    if !analyses.iter().any(|(_, k)| *k == "op")
        && let Some(i) = stmts
            .iter()
            .position(|s| matches!(s.kind, StmtKind::Tf(..)))
    {
        analyses.push((i, "op"));
    }
    if analyses.is_empty() {
        analyses.push((usize::MAX, ""));
    }
    for (ordinal, &(id, domain)) in analyses.iter().enumerate() {
        let mut axis = None;
        let mut spec = None;
        let mut selected = Vec::new();
        for (i, s) in stmts.iter().enumerate() {
            if category(&s.kind).is_some() && i != id {
                continue;
            }
            let mut s = s.clone();
            if let StmtKind::Sweep(inner, args) = s.kind {
                spec = Some(args);
                s.kind = *inner;
            }
            match &s.kind {
                StmtKind::Dc {
                    source,
                    start,
                    stop,
                    step,
                } if spec.is_none() => {
                    let mut parameter = false;
                    let mut independent = false;
                    for item in stmts {
                        match &item.kind{
                            StmtKind::Param(d)=>parameter|=d.iter().any(|p|matches!(p,ParamDef::Var{name,..} if name.eq_ignore_ascii_case(source))),
                            StmtKind::Element(e) if e.name.eq_ignore_ascii_case(source)=>{
                                independent|=matches!(e.kind,ElementKind::VSource{..}|ElementKind::ISource{..});
                                parameter|=matches!(e.kind,ElementKind::Resistor{..}|ElementKind::Capacitor{..}|ElementKind::Inductor{..});
                            }
                            _=>{}
                        }
                    }
                    if parameter && !independent {
                        spec = Some(vec![
                            source.clone(),
                            start.clone(),
                            stop.clone(),
                            step.clone(),
                        ]);
                        axis = Some(source.clone());
                        s.kind = StmtKind::Op;
                    }
                }
                StmtKind::Tf(..) if domain != "op" => continue,
                StmtKind::Four(..) if domain != "tran" => continue,
                StmtKind::Lin(_) if domain != "ac" => continue,
                StmtKind::Data(..) => continue,
                _ => {}
            }
            let target = match &s.kind {
                StmtKind::Print(c) => c.analysis.as_deref(),
                StmtKind::Probe(c) => c.analysis.as_deref(),
                StmtKind::Measure(c) if !c.analysis.is_empty() => Some(c.analysis.as_str()),
                _ => None,
            };
            if let Some(t) = target
                && t != domain
                && analyses.len() > 1
            {
                continue;
            }
            selected.push(s);
        }
        let origin = stmts
            .get(id)
            .map(|s| s.origin.clone())
            .unwrap_or_else(Origin::synthetic);
        let values = if let Some(args) = spec {
            let Some(v) = rows(&args, stmts, &origin, diags) else {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    format!("invalid sweep {}", args.join(" ")),
                    origin,
                ));
                continue;
            };
            v
        } else {
            vec![vec![]]
        };
        let mut group = Vec::new();
        let suffix = |extra: &str| {
            Some(format!(
                "{}{}",
                label.as_ref().map_or(String::new(), |s| format!("{s}_")),
                extra
            ))
        };
        let base = if analyses.len() > 1 {
            suffix(&format!("{domain}_{}", ordinal + 1))
        } else {
            label.clone()
        };
        let multiple = values.len() > 1;
        for (j, row) in values.iter().enumerate() {
            let mut variant = selected.clone();
            override_params(&mut variant, row, &origin);
            let Some(v) = active(&variant, diags) else {
                continue;
            };
            if id != usize::MAX
                && !v.iter().any(|s| {
                    category(&s.kind).is_some()
                        || matches!(s.kind, StmtKind::Tf(..) | StmtKind::Lin(_))
                })
            {
                continue;
            }
            if axis.is_some() {
                group.push((row[0].1, v));
            } else {
                let label = if multiple {
                    suffix(&format!("{domain}_{}_sweep_{}", ordinal + 1, j + 1))
                } else {
                    base.clone()
                };
                plans.push(Plan {
                    label,
                    variants: vec![(0., v)],
                    axis: None,
                });
            }
        }
        if axis.is_some() {
            plans.push(Plan {
                label: base,
                variants: group,
                axis,
            });
        }
    }
    plans
}
