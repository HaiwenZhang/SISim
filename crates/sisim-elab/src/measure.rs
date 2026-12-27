// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim_ir::{
    AcPart, Device, MeasureDomain, MeasureOp, MeasureSpec, NodeId, NodeTable, PrintSpec, ProbeExpr,
    ProbeSpec, WhenRhs,
};
use sisim_netlist::{MeasureCmd, PrintCmd};
use sisim_source::code::W_OPTION_IGNORED;
use sisim_source::{Diagnostic, Origin};
use sisim_wave::{EdgeCount, EdgeDir, EdgeSpec, JitterKind, StatKind};

use crate::params::ParamScope;

pub fn parse_domain(s: Option<&str>, fallback: MeasureDomain) -> MeasureDomain {
    match s.map(|x| x.to_ascii_lowercase()).as_deref() {
        Some("tran") => MeasureDomain::Tran,
        Some("ac") => MeasureDomain::Ac,
        Some("stateye") => MeasureDomain::StatEye,
        Some("op") => MeasureDomain::Op,
        Some("dc") => MeasureDomain::Dc,
        _ => fallback,
    }
}

fn matches_pattern(pattern: &str, name: &str) -> bool {
    let mut parts = pattern.split('*');
    let Some(rest) = name.strip_prefix(parts.next().unwrap()) else {
        return false;
    };
    let Some(end) = parts.next_back() else {
        return rest.is_empty();
    };
    let Some(mut middle) = rest.strip_suffix(end) else {
        return false;
    };
    for part in parts {
        let Some((_, suffix)) = middle.split_once(part) else {
            return false;
        };
        middle = suffix;
    }
    true
}

/// Expand a single-node or device selector against flattened instance names.
pub fn expand_output(
    raw: &str,
    is_ac: bool,
    nodes: &NodeTable,
    devices: &[Device],
    probes: &mut Vec<ProbeSpec>,
    origin: &Origin,
) -> Vec<usize> {
    if !raw.contains('*') || raw.to_ascii_lowercase().starts_with("par(") {
        return intern_probe_token(raw, is_ac, nodes, devices, probes, origin)
            .into_iter()
            .collect();
    }
    let lower = raw.to_ascii_lowercase();
    let Some((func, pattern)) = lower.strip_suffix(')').and_then(|v| v.split_once('(')) else {
        return vec![];
    };
    // Reuse the probe parser with one candidate at a time, avoiding a full
    // device/probe scan for every match in large wildcard selections.
    let mut existing: std::collections::HashMap<_, _> = probes
        .iter()
        .enumerate()
        .map(|(i, p)| (p.label.clone(), i))
        .collect();
    let mut out = Vec::new();
    let mut candidate = Vec::with_capacity(1);
    let mut add = |name: &str, device: Option<&Device>| {
        if !matches_pattern(pattern.trim(), name) {
            return;
        }
        let token = format!("{func}({name})");
        let devices = device.map_or(&[][..], std::slice::from_ref);
        if intern_probe_token(&token, is_ac, nodes, devices, &mut candidate, origin).is_some() {
            let probe = candidate.pop().unwrap();
            let index = *existing.entry(probe.label.clone()).or_insert_with(|| {
                probes.push(probe);
                probes.len() - 1
            });
            out.push(index);
        }
    };
    if func.starts_with('v') {
        for i in 1..nodes.num_nodes() {
            add(nodes.name(NodeId(i as u32)), None);
        }
    } else {
        for device in devices {
            if device.output_pair().is_some() {
                add(&device.name, Some(device));
            }
        }
    }
    out
}

/// Parse a probe token such as `v(out)`, `v(a,b)`, `vdb(out)`, `vp(out)`, `i(v1)`
/// and intern it into `probes` (returning its column index).
pub fn intern_probe_token(
    raw: &str,
    is_ac: bool,
    nodes: &NodeTable,
    devices: &[Device],
    probes: &mut Vec<ProbeSpec>,
    origin: &Origin,
) -> Option<usize> {
    let trimmed = raw.trim();
    let lower = trimmed.to_ascii_lowercase();

    // First check if an existing probe already matches by exact label (e.g. par alias)
    if let Some(idx) = probes.iter().position(|p| p.label == lower) {
        return Some(idx);
    }

    let lp = lower.find('(')?;
    if !trimmed.ends_with(')') {
        return None;
    }
    let func = &lower[..lp];
    let inner = &trimmed[lp + 1..trimmed.len() - 1];

    let (label, expr) = match func {
        "v" | "vm" | "vdb" | "vp" | "vr" | "vi" => {
            let parts: Vec<&str> = inner.split(',').map(|s| s.trim()).collect();
            let np = nodes.lookup(parts[0])?;
            let nn = if parts.len() == 2 {
                Some(nodes.lookup(parts[1])?)
            } else if parts.len() == 1 {
                None
            } else {
                return None;
            };
            let lbl = if let Some(neg) = parts.get(1) {
                format!(
                    "{func}({},{})",
                    parts[0].to_ascii_lowercase(),
                    neg.to_ascii_lowercase()
                )
            } else {
                format!("{func}({})", parts[0].to_ascii_lowercase())
            };
            let ac_part = match func {
                "vdb" => Some(AcPart::Db),
                "vm" => Some(AcPart::Mag),
                "vp" => Some(AcPart::PhaseDeg),
                "vr" => Some(AcPart::Real),
                "vi" => Some(AcPart::Imag),
                _ if is_ac => Some(AcPart::Mag),
                _ => None,
            };
            let expr = if let Some(part) = ac_part {
                ProbeExpr::AcVoltage {
                    pos: np,
                    neg: nn,
                    part,
                }
            } else if let Some(n_id) = nn {
                ProbeExpr::DiffVoltage(np, n_id)
            } else {
                ProbeExpr::NodeVoltage(np)
            };
            (lbl, expr)
        }
        "p" => {
            let device = inner.trim().to_ascii_lowercase();
            let (pos, neg) = devices
                .iter()
                .find(|d| d.name.eq_ignore_ascii_case(&device))?
                .output_pair()?;
            (
                format!("p({device})"),
                ProbeExpr::Power { device, pos, neg },
            )
        }
        "i" | "im" | "idb" | "ip" | "ir" | "ii" => {
            let dev_lower = inner.trim().to_ascii_lowercase();
            if !devices
                .iter()
                .any(|d| d.name.eq_ignore_ascii_case(&dev_lower))
            {
                return None;
            }
            let lbl = format!("{func}({dev_lower})");
            let ac_part = match func {
                "idb" => Some(AcPart::Db),
                "im" => Some(AcPart::Mag),
                "ip" => Some(AcPart::PhaseDeg),
                "ir" => Some(AcPart::Real),
                "ii" => Some(AcPart::Imag),
                _ if is_ac => Some(AcPart::Mag),
                _ => None,
            };
            let expr = if let Some(part) = ac_part {
                ProbeExpr::AcCurrent {
                    device: dev_lower,
                    part,
                }
            } else {
                ProbeExpr::BranchCurrent(dev_lower)
            };
            (lbl, expr)
        }
        _ => return None,
    };

    if let Some(idx) = probes.iter().position(|p| p.label == label) {
        return Some(idx);
    }
    let idx = probes.len();
    probes.push(ProbeSpec {
        label,
        expr,
        origin: origin.clone(),
    });
    Some(idx)
}

fn split_kv(tok: &str) -> Option<(&str, &str)> {
    // Only split on '=' that is outside parentheses and quotes
    let bytes = tok.as_bytes();
    let mut depth = 0i32;
    let mut quote: Option<u8> = None;
    for (i, &b) in bytes.iter().enumerate() {
        if let Some(q) = quote {
            if b == q {
                quote = None;
            }
            continue;
        }
        match b {
            b'\'' | b'"' => quote = Some(b),
            b'(' => depth += 1,
            b')' => depth -= 1,
            b'=' if depth == 0 => {
                return Some((tok[..i].trim(), tok[i + 1..].trim()));
            }
            _ => {}
        }
    }
    None
}

fn parse_edge_count(
    val: &str,
    scope: &ParamScope,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> EdgeCount {
    if val.eq_ignore_ascii_case("last") {
        EdgeCount::Last
    } else if let Some(n) = scope.eval_str(val, origin, diags) {
        EdgeCount::Nth(n.round().max(1.0) as usize)
    } else {
        EdgeCount::Nth(1)
    }
}

fn eval_strip_quotes(
    s: &str,
    scope: &ParamScope,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<f64> {
    let cleaned = s.trim().trim_matches(|c| c == '\'' || c == '"');
    scope.eval_str(cleaned, origin, diags)
}

/// Elaborate a `.MEASURE` statement into a `MeasureSpec`, interning referenced probes.
#[allow(clippy::too_many_arguments)]
pub fn elaborate_measure(
    cmd: &MeasureCmd,
    default_domain: MeasureDomain,
    scope: &ParamScope,
    nodes: &NodeTable,
    devices: &[Device],
    probes: &mut Vec<ProbeSpec>,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<MeasureSpec> {
    let domain = parse_domain(Some(&cmd.analysis), default_domain);
    let is_ac = domain == MeasureDomain::Ac;
    let args = &cmd.raw_args;
    if args.is_empty() {
        return None;
    }

    // 1. `.MEASURE STATEYE <name> Heye|Veye <port> [tol=<val>]`
    if domain == MeasureDomain::StatEye {
        let kw = args[0].to_ascii_lowercase();
        let is_veye = match kw.as_str() {
            "veye" => true,
            "heye" => false,
            _ => {
                diags.push(Diagnostic::warning(
                    W_OPTION_IGNORED,
                    format!(
                        "unsupported .MEASURE STATEYE metric '{}' in '{}'",
                        args[0], cmd.name
                    ),
                    origin.clone(),
                ));
                return None;
            }
        };
        let port_num = args
            .get(1)
            .and_then(|s| eval_strip_quotes(s, scope, origin, diags))
            .map(|v| v.round() as usize)?;
        let mut tol = None;
        for tok in args.iter().skip(2) {
            if let Some((k, v)) = split_kv(tok)
                && k.eq_ignore_ascii_case("tol")
            {
                tol = eval_strip_quotes(v, scope, origin, diags);
            }
        }
        return Some(MeasureSpec {
            name: cmd.name.to_ascii_lowercase(),
            domain,
            op: MeasureOp::StatEye {
                is_veye,
                port_num,
                tol,
            },
            origin: origin.clone(),
        });
    }

    // 2. `.MEASURE <dom> <name> PARAM='expr'`
    if let Some((k, v)) = split_kv(&args[0])
        && k.eq_ignore_ascii_case("param")
    {
        let expr = v.trim().trim_matches(|c| c == '\'' || c == '"').to_string();
        return Some(MeasureSpec {
            name: cmd.name.to_ascii_lowercase(),
            domain,
            op: MeasureOp::Param { expr },
            origin: origin.clone(),
        });
    }

    let first_kw = args[0].to_ascii_lowercase();

    // 3. `.MEASURE <dom> <name> TRIG ... TARG ...`
    if first_kw == "trig" {
        let targ_pos = args.iter().position(|a| a.eq_ignore_ascii_case("targ"))?;
        let trig_slice = &args[1..targ_pos];
        let targ_slice = &args[targ_pos + 1..];
        let (trig_probe, trig_val, trig_edge) = parse_trig_or_targ_clause(
            trig_slice, is_ac, scope, nodes, devices, probes, origin, diags,
        )?;
        let (targ_probe, targ_val, targ_edge) = parse_trig_or_targ_clause(
            targ_slice, is_ac, scope, nodes, devices, probes, origin, diags,
        )?;
        return Some(MeasureSpec {
            name: cmd.name.to_ascii_lowercase(),
            domain,
            op: MeasureOp::TrigTarg {
                trig_probe,
                trig_val,
                trig_edge,
                targ_probe,
                targ_val,
                targ_edge,
            },
            origin: origin.clone(),
        });
    }

    let spec = |op| MeasureSpec {
        name: cmd.name.to_ascii_lowercase(),
        domain,
        op,
        origin: origin.clone(),
    };
    let mut from = None;
    let mut to = None;
    for (key, value) in args.iter().skip(1).filter_map(|s| split_kv(s)) {
        match key.to_ascii_lowercase().as_str() {
            "from" => from = Some(eval_strip_quotes(value, scope, origin, diags)?),
            "to" => to = Some(eval_strip_quotes(value, scope, origin, diags)?),
            _ => {}
        }
    }
    if first_kw == "ppjitter" {
        let mut val = None;
        let mut dir = EdgeDir::Rise;
        let mut ref_freq = None;
        let mut edge_jitter = false;
        if domain != MeasureDomain::Tran || default_domain != MeasureDomain::Tran {
            return None;
        }
        let probe = intern_probe_token(args.get(1)?, false, nodes, devices, probes, origin)?;
        for tok in &args[2..] {
            let (k, v) = split_kv(tok)?;
            match k.to_ascii_lowercase().as_str() {
                "val" => val = Some(eval_strip_quotes(v, scope, origin, diags)?),
                "edge" => {
                    dir = match v.to_ascii_lowercase().as_str() {
                        "rise" => EdgeDir::Rise,
                        "fall" => EdgeDir::Fall,
                        "cross" => EdgeDir::Cross,
                        _ => return None,
                    }
                }
                "type" => {
                    edge_jitter = match v.to_ascii_lowercase().as_str() {
                        "period" => false,
                        "edge" => true,
                        _ => return None,
                    }
                }
                "ref_freq" => {
                    let freq = eval_strip_quotes(v, scope, origin, diags)?;
                    if !freq.is_finite() || freq <= 0.0 {
                        return None;
                    }
                    ref_freq = Some(freq);
                }
                "from" | "to" => {}
                _ => return None,
            }
        }
        let edge = EdgeSpec {
            dir,
            td: from.unwrap_or(0.0),
            to,
            ..EdgeSpec::default()
        };
        let kind = if edge_jitter {
            JitterKind::Edge { ref_freq }
        } else {
            JitterKind::Period
        };
        return Some(spec(MeasureOp::PpJitter {
            probe,
            val: val?,
            edge,
            kind,
        }));
    }

    // FIND and DERIV share the same AT and WHEN selectors.
    let derivative = matches!(first_kw.as_str(), "deriv" | "derivative");
    if derivative || first_kw == "find" || first_kw == "when" {
        let find_probe = if first_kw == "when" {
            None
        } else {
            let raw = args.get(1)?.trim();
            let signal = raw
                .strip_prefix('(')
                .and_then(|v| v.strip_suffix(')'))
                .unwrap_or(raw)
                .trim()
                .trim_matches(['\'', '"']);
            Some(intern_probe_token(
                signal, is_ac, nodes, devices, probes, origin,
            )?)
        };
        if let Some(pos) = args.iter().position(|s| s.eq_ignore_ascii_case("when")) {
            let (lhs_probe, rhs, mut edge) = parse_when_clause(
                &args[pos + 1..],
                is_ac,
                scope,
                nodes,
                devices,
                probes,
                origin,
                diags,
            )?;
            if let Some(start) = from {
                edge.td = edge.td.max(start);
            }
            edge.to = to;
            edge.reverse = args[pos + 1..]
                .iter()
                .any(|s| s.eq_ignore_ascii_case("reverse"));
            return Some(spec(MeasureOp::When {
                derivative,
                find_probe,
                lhs_probe,
                rhs,
                edge,
            }));
        }
        let (_, v) = args
            .iter()
            .skip(2)
            .filter_map(|s| split_kv(s))
            .find(|(k, _)| k.eq_ignore_ascii_case("at"))?;
        let at = eval_strip_quotes(v, scope, origin, diags)?;
        return Some(spec(MeasureOp::FindAt {
            probe: find_probe?,
            derivative,
            at,
            from,
            to,
        }));
    }

    // 6. `.MEASURE <dom> <name> (MAX|MIN|PP|AVG|RMS|INTEG) <sig> [FROM=...] [TO=...]`
    let stat_kind = match first_kw.as_str() {
        "max" => Some(StatKind::Max),
        "min" => Some(StatKind::Min),
        "pp" => Some(StatKind::Pp),
        "avg" => Some(StatKind::Avg),
        "rms" => Some(StatKind::Rms),
        "integ" | "integral" => Some(StatKind::Integ),
        _ => None,
    };
    if let Some(kind) = stat_kind
        && args.len() >= 2
    {
        let probe = intern_probe_token(&args[1], is_ac, nodes, devices, probes, origin)?;
        return Some(MeasureSpec {
            name: cmd.name.to_ascii_lowercase(),
            domain,
            op: MeasureOp::Stat {
                kind,
                probe,
                from,
                to,
            },
            origin: origin.clone(),
        });
    }

    diags.push(Diagnostic::warning(
        W_OPTION_IGNORED,
        format!("unsupported .MEASURE syntax for '{}': {:?}", cmd.name, args),
        origin.clone(),
    ));
    None
}

#[allow(clippy::too_many_arguments)]
fn parse_trig_or_targ_clause(
    clause: &[String],
    is_ac: bool,
    scope: &ParamScope,
    nodes: &NodeTable,
    devices: &[Device],
    probes: &mut Vec<ProbeSpec>,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<(usize, f64, EdgeSpec)> {
    if clause.is_empty() {
        return None;
    }
    let probe = intern_probe_token(&clause[0], is_ac, nodes, devices, probes, origin)?;
    let mut val = 0.0;
    let mut edge = EdgeSpec::default();
    for tok in clause.iter().skip(1) {
        if let Some((k, v)) = split_kv(tok) {
            match k.to_ascii_lowercase().as_str() {
                "val" => {
                    val = eval_strip_quotes(v, scope, origin, diags)?;
                }
                "td" => {
                    edge.td = eval_strip_quotes(v, scope, origin, diags).unwrap_or(0.0);
                }
                "rise" => {
                    edge.dir = EdgeDir::Rise;
                    edge.count = parse_edge_count(v, scope, origin, diags);
                }
                "fall" => {
                    edge.dir = EdgeDir::Fall;
                    edge.count = parse_edge_count(v, scope, origin, diags);
                }
                "cross" => {
                    edge.dir = EdgeDir::Cross;
                    edge.count = parse_edge_count(v, scope, origin, diags);
                }
                _ => {}
            }
        }
    }
    Some((probe, val, edge))
}

#[allow(clippy::too_many_arguments)]
fn parse_when_clause(
    clause: &[String],
    is_ac: bool,
    scope: &ParamScope,
    nodes: &NodeTable,
    devices: &[Device],
    probes: &mut Vec<ProbeSpec>,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<(usize, WhenRhs, EdgeSpec)> {
    if clause.is_empty() {
        return None;
    }
    let (lhs_str, rhs_str) = split_kv(&clause[0])?;
    let lhs_probe = intern_probe_token(lhs_str, is_ac, nodes, devices, probes, origin)?;
    let rhs =
        if let Some(p_rhs) = intern_probe_token(rhs_str, is_ac, nodes, devices, probes, origin) {
            WhenRhs::Probe(p_rhs)
        } else {
            let v = eval_strip_quotes(rhs_str, scope, origin, diags)?;
            WhenRhs::Const(v)
        };
    let mut edge = EdgeSpec::default();
    for tok in clause.iter().skip(1) {
        if let Some((k, v)) = split_kv(tok) {
            match k.to_ascii_lowercase().as_str() {
                "td" => {
                    edge.td = eval_strip_quotes(v, scope, origin, diags).unwrap_or(0.0);
                }
                "rise" => {
                    edge.dir = EdgeDir::Rise;
                    edge.count = parse_edge_count(v, scope, origin, diags);
                }
                "fall" => {
                    edge.dir = EdgeDir::Fall;
                    edge.count = parse_edge_count(v, scope, origin, diags);
                }
                "cross" => {
                    edge.dir = EdgeDir::Cross;
                    edge.count = parse_edge_count(v, scope, origin, diags);
                }
                _ => {}
            }
        }
    }
    Some((lhs_probe, rhs, edge))
}

/// Elaborate a `.PRINT` statement, interning referenced probes.
pub fn elaborate_print(
    cmd: &PrintCmd,
    default_domain: MeasureDomain,
    nodes: &NodeTable,
    devices: &[Device],
    probes: &mut Vec<ProbeSpec>,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> PrintSpec {
    let domain = parse_domain(cmd.analysis.as_deref(), default_domain);
    let is_ac = domain == MeasureDomain::Ac;
    let mut probe_indices = Vec::new();
    if domain != MeasureDomain::StatEye {
        for item in &cmd.items {
            let indices = expand_output(item, is_ac, nodes, devices, probes, origin);
            if indices.is_empty()
                && (item.contains('*') || item.to_ascii_lowercase().starts_with("p("))
            {
                diags.push(Diagnostic::error(
                    sisim_source::code::E_SYNTAX,
                    format!("no supported output matches '{item}'"),
                    origin.clone(),
                ));
            }
            probe_indices.extend(indices);
        }
    }
    PrintSpec {
        domain,
        probe_indices,
        raw_items: cmd.items.clone(),
    }
}
