// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors
use super::*;

pub(super) fn bind(
    raw: &str,
    scope: &ParamScope,
    hier: &str,
    mut node: impl FnMut(&str) -> Option<NodeId>,
) -> Result<Formula, String> {
    let mut expr =
        parse_expr(raw.trim().trim_matches(['\'', '"', '{', '}'])).map_err(|e| e.to_string())?;
    expand_functions(&mut expr, scope, &[], 0)?;
    let mut inputs = Vec::new();
    let mut stack = vec![&mut expr];
    while let Some(term) = stack.pop() {
        let input = match term {
            Expr::Number(_) => continue,
            Expr::Ident(name) if matches!(name.as_str(), "time" | "freq" | "frequency") => {
                Input::Axis
            }
            Expr::Ident(name) => {
                if let Some(v) = scope.values.get(name) {
                    *term = Expr::Number(*v);
                } else if !matches!(name.as_str(), "pi" | "e") {
                    return Err(format!("undefined parameter '{name}'"));
                }
                continue;
            }
            Expr::Call { name, args } if name == "v" || name == "i" => {
                let arg = |i| match args.get(i) {
                    Some(Expr::Ident(n)) => Ok(n.clone()),
                    Some(Expr::Number(n)) => Ok(n.to_string()),
                    _ => Err(format!("invalid terminal in {raw}")),
                };
                if name == "i" && args.len() == 1 {
                    Input::Current(qualify_name(hier, &arg(0)?))
                } else if name == "v" && (1..=2).contains(&args.len()) {
                    let mut pin = |i| {
                        let n = arg(i)?;
                        node(&n).ok_or_else(|| format!("undefined node {n}"))
                    };
                    Input::Voltage(
                        pin(0)?,
                        if args.len() == 2 {
                            pin(1)?
                        } else {
                            NodeId::GROUND
                        },
                    )
                } else {
                    return Err(format!("invalid probe in {raw}"));
                }
            }
            Expr::Call { args, .. } => {
                stack.extend(args.iter_mut());
                continue;
            }
            Expr::Unary { expr, .. } => {
                stack.push(expr);
                continue;
            }
            Expr::Binary { lhs, rhs, .. } => {
                stack.push(lhs);
                stack.push(rhs);
                continue;
            }
            Expr::Ternary {
                cond,
                then_expr,
                else_expr,
            } => {
                stack.push(cond);
                stack.push(then_expr);
                stack.push(else_expr);
                continue;
            }
        };
        *term = Expr::Ident(format!("__signal{}", inputs.len()));
        inputs.push(input);
    }
    Ok(Formula { expr, inputs })
}

// Substitute user functions while keeping node and device references symbolic.
fn expand_functions(
    expr: &mut Expr,
    scope: &ParamScope,
    bindings: &[(&str, Expr)],
    depth: usize,
) -> Result<(), String> {
    if depth > 64 {
        return Err("expression nesting or function recursion exceeds 64 levels".into());
    }
    let visit = |arg: &mut Expr| expand_functions(arg, scope, bindings, depth + 1);
    match expr {
        Expr::Ident(key) => {
            if let Some((_, v)) = bindings.iter().find(|(k, _)| *k == key) {
                *expr = v.clone();
            }
        }
        Expr::Call { name, args } if name != "v" && name != "i" => {
            for arg in args.iter_mut() {
                visit(arg)?;
            }
            if let Some(f) = scope.funcs.get(name) {
                if f.args.len() != args.len() {
                    return Err(format!("wrong argument count for {name}"));
                }
                let vars = f
                    .args
                    .iter()
                    .map(String::as_str)
                    .zip(std::mem::take(args))
                    .collect::<Vec<_>>();
                *expr = f.body.clone();
                expand_functions(expr, scope, &vars, depth + 1)?;
            } else if let Err(
                e @ (sisim_expr::EvalError::UnknownFunction(_)
                | sisim_expr::EvalError::ArityMismatch { .. }),
            ) = sisim_expr::eval::eval_builtin(name, &vec![1.; args.len()])
            {
                return Err(e.to_string());
            }
        }
        Expr::Unary { expr, .. } => visit(expr)?,
        Expr::Binary { lhs, rhs, .. } => {
            visit(lhs)?;
            visit(rhs)?;
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
        } => {
            visit(cond)?;
            visit(then_expr)?;
            visit(else_expr)?;
        }
        _ => {}
    }
    Ok(())
}

// A zero-volt sensor exposes a branch unknown for current feedback through
// components that would otherwise only contribute nodal equations.
pub(super) fn sense_currents(
    devices: &mut Vec<Device>,
    nodes: &mut NodeTable,
    diags: &mut Vec<Diagnostic>,
) {
    let mut controls = HashSet::new();
    for dev in devices.iter() {
        match &dev.kind {
            DeviceKind::Behavioral { formula, .. } => {
                for input in &formula.inputs {
                    if let Input::Current(name) = input {
                        controls.insert(name.clone());
                    }
                }
            }
            DeviceKind::Ccvs { vsource_name, .. } | DeviceKind::Cccs { vsource_name, .. } => {
                controls.insert(vsource_name.clone());
            }
            _ => {}
        }
    }
    if controls.is_empty() {
        return;
    }
    let mut sensors = HashMap::new();
    let mut extra = Vec::new();
    for dev in devices.iter_mut() {
        if !controls.remove(&dev.name) {
            continue;
        }
        let pin = match &mut dev.kind {
            DeviceKind::Resistor { n1, .. } | DeviceKind::Capacitor { n1, .. } => n1,
            DeviceKind::ISource { n_pos, .. }
            | DeviceKind::Vccs { n_pos, .. }
            | DeviceKind::Cccs { n_pos, .. } => n_pos,
            DeviceKind::Nonlinear(d) => &mut d.pins[0],
            _ => continue,
        };
        let name = format!("{}#isense", dev.name);
        let inner = nodes.intern(&name);
        extra.push(Device {
            name: name.clone(),
            origin: dev.origin.clone(),
            kind: DeviceKind::VSource {
                n_pos: *pin,
                n_neg: inner,
                dc: 0.,
                ac: None,
                waveform: Waveform::Dc(0.),
                rout: 0.,
            },
        });
        *pin = inner;
        sensors.insert(dev.name.clone(), name);
    }
    for dev in devices.iter_mut() {
        let mut bind = |name: &mut String| {
            if let Some(sensor) = sensors.get(name) {
                name.clone_from(sensor);
            } else if controls.contains(name) {
                diags.push(Diagnostic::error(
                    E_UNDEF_ELEMENT,
                    format!("undefined current control '{name}'"),
                    dev.origin.clone(),
                ));
            }
        };
        match &mut dev.kind {
            DeviceKind::Behavioral { formula, .. } => {
                for input in &mut formula.inputs {
                    if let Input::Current(name) = input {
                        bind(name);
                    }
                }
            }
            DeviceKind::Ccvs { vsource_name, .. } | DeviceKind::Cccs { vsource_name, .. } => {
                bind(vsource_name)
            }
            _ => {}
        }
    }
    devices.extend(extra);
}
