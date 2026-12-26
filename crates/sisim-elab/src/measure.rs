// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim_ir::{
    AcPart, Device, MeasureDomain, MeasureOp, MeasureSpec, NodeTable, PrintSpec, ProbeExpr,
    ProbeSpec, WhenRhs,
};
use sisim_netlist::{MeasureCmd, PrintCmd};
use sisim_source::code::W_OPTION_IGNORED;
use sisim_source::{Diagnostic, Origin};
use sisim_wave::{EdgeCount, EdgeDir, EdgeSpec, StatKind};

use crate::params::ParamScope;

pub fn parse_domain(s: Option<&str>, fallback: MeasureDomain) -> MeasureDomain {
    match s.map(|x| x.to_ascii_lowercase()).as_deref() {
        Some("tran") => MeasureDomain::Tran,
        Some("ac") => MeasureDomain::Ac,
        Some("stateye") => MeasureDomain::StatEye,
        Some("op" | "dc") => MeasureDomain::Op,
        _ => fallback,
    }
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

    // 4. `.MEASURE <dom> <name> FIND <sig> AT=<val>` OR `FIND <sig> WHEN ...`
    if first_kw == "find" && args.len() >= 3 {
        let find_probe = intern_probe_token(&args[1], is_ac, nodes, devices, probes, origin)?;
        if let Some((k, v)) = split_kv(&args[2])
            && k.eq_ignore_ascii_case("at")
        {
            let at = eval_strip_quotes(v, scope, origin, diags)?;
            return Some(MeasureSpec {
                name: cmd.name.to_ascii_lowercase(),
                domain,
                op: MeasureOp::FindAt {
                    probe: find_probe,
                    at,
                },
                origin: origin.clone(),
            });
        }
        if args[2].eq_ignore_ascii_case("when") {
            let (lhs_probe, rhs, edge) = parse_when_clause(
                &args[3..],
                is_ac,
                scope,
                nodes,
                devices,
                probes,
                origin,
                diags,
            )?;
            return Some(MeasureSpec {
                name: cmd.name.to_ascii_lowercase(),
                domain,
                op: MeasureOp::When {
                    find_probe: Some(find_probe),
                    lhs_probe,
                    rhs,
                    edge,
                },
                origin: origin.clone(),
            });
        }
    }

    // 5. `.MEASURE <dom> <name> WHEN <sig>=<val|sig2> [TD=...] [RISE/FALL/CROSS=...]`
    if first_kw == "when" {
        let (lhs_probe, rhs, edge) = parse_when_clause(
            &args[1..],
            is_ac,
            scope,
            nodes,
            devices,
            probes,
            origin,
            diags,
        )?;
        return Some(MeasureSpec {
            name: cmd.name.to_ascii_lowercase(),
            domain,
            op: MeasureOp::When {
                find_probe: None,
                lhs_probe,
                rhs,
                edge,
            },
            origin: origin.clone(),
        });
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
        let mut from = None;
        let mut to = None;
        for tok in args.iter().skip(2) {
            if let Some((k, v)) = split_kv(tok) {
                if k.eq_ignore_ascii_case("from") {
                    from = eval_strip_quotes(v, scope, origin, diags);
                } else if k.eq_ignore_ascii_case("to") {
                    to = eval_strip_quotes(v, scope, origin, diags);
                }
            }
        }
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
) -> PrintSpec {
    let domain = parse_domain(cmd.analysis.as_deref(), default_domain);
    let is_ac = domain == MeasureDomain::Ac;
    let mut probe_indices = Vec::new();
    if domain != MeasureDomain::StatEye {
        for item in &cmd.items {
            if let Some(idx) = intern_probe_token(item, is_ac, nodes, devices, probes, origin) {
                probe_indices.push(idx);
            }
        }
    }
    PrintSpec {
        domain,
        probe_indices,
        raw_items: cmd.items.clone(),
    }
}
