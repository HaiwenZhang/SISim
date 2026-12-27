// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

mod basic;
mod formula;
mod plan;
mod waves;
use std::collections::{HashMap, HashSet};
use std::path::PathBuf;
use std::sync::Arc;

use sisim_expr::{BinOp, Expr, UnaryOp, parse_expr};
use sisim_ibis::{Corner, ModelType};
use sisim_ir::analysis::IntegrationMethod;
use sisim_ir::*;
use sisim_netlist::*;
use sisim_source::code::*;
use sisim_source::{Diagnostic, Origin, SearchPath, SourceMap};

use crate::external::ExternalCache;
use crate::measure::{elaborate_measure, elaborate_print};
use crate::params::ParamScope;
use crate::stimulus::elaborate_waveform;

#[derive(Debug)]
pub struct ElabOutput {
    pub jobs: Vec<SimJob>,
    pub warnings: Vec<Diagnostic>,
}

#[derive(Debug, Clone)]
struct SubcktDef {
    header: SubcktHeader,
    body: Vec<Stmt>,
    origin: Origin,
}

pub fn elaborate(
    deck: &Deck,
    sources: &SourceMap,
    top_dir: Option<PathBuf>,
) -> Result<ElabOutput, Vec<Diagnostic>> {
    // Partition statements into base deck + `.ALTER` variants
    let mut base_stmts: Vec<Stmt> = Vec::new();
    let mut alters: Vec<(Option<String>, Vec<Stmt>)> = Vec::new();
    let mut in_alter = false;

    for stmt in &deck.stmts {
        match &stmt.kind {
            StmtKind::Alter(label) => {
                in_alter = true;
                alters.push((label.clone(), Vec::new()));
            }
            StmtKind::End => break,
            _ => {
                if in_alter {
                    alters.last_mut().unwrap().1.push(stmt.clone());
                } else {
                    base_stmts.push(stmt.clone());
                }
            }
        }
    }

    let base_has_analysis = base_stmts.iter().any(|s| {
        matches!(
            s.kind,
            StmtKind::Tran(_)
                | StmtKind::Ac(_)
                | StmtKind::Lin(_)
                | StmtKind::Dc { .. }
                | StmtKind::Sweep(..)
                | StmtKind::Tf(..)
                | StmtKind::Op
                | StmtKind::StatEye(_)
        )
    });

    let mut variant_runs: Vec<(Option<String>, Vec<Stmt>)> = Vec::new();
    if base_has_analysis || alters.is_empty() {
        variant_runs.push((None, base_stmts.clone()));
    }
    for (idx, (label, extra)) in alters.into_iter().enumerate() {
        let mut combined = base_stmts.clone();
        combined.extend(extra);
        let run_label = label.or_else(|| Some(format!("alter_{}", idx + 1)));
        variant_runs.push((run_label, combined));
    }

    let mut ext_cache = ExternalCache::default();
    let mut jobs = Vec::new();
    let mut all_diags = Vec::new();

    for (label, mut stmts) in variant_runs {
        // Each temperature needs its own parameter evaluation and device expansion.
        let temp = stmts
            .iter()
            .enumerate()
            .rev()
            .find_map(|(i, s)| match &s.kind {
                StmtKind::Temp(list) => Some((i, list.clone())),
                _ => None,
            });
        let count = temp.as_ref().map_or(1, |(_, list)| list.len());
        for idx in 0..count {
            let mut label = label.clone();
            if let Some((i, list)) = &temp {
                stmts[*i].kind = StmtKind::Temp(vec![list[idx].clone()]);
                if count > 1 {
                    label = Some(format!(
                        "{}temp_{}",
                        label.map_or(String::new(), |l| format!("{l}_")),
                        idx + 1
                    ));
                }
            }
            for plan in plan::build(&stmts, label, &mut all_diags) {
                let mut points = Vec::new();
                for (x, variant) in plan.variants {
                    let mut search = SearchPath::new(top_dir.clone());
                    if let Some(job) = elaborate_variant(
                        &deck.title,
                        plan.label.clone(),
                        &variant,
                        sources,
                        &mut search,
                        &mut ext_cache,
                        &mut all_diags,
                    ) {
                        if plan.axis.is_some() {
                            points.push((x, job));
                        } else {
                            jobs.push(job);
                        }
                    }
                }
                if let Some(source) = plan.axis
                    && let Some((start, first)) = points.first()
                {
                    if points.iter().any(|(_, job)| {
                        !job.probes
                            .iter()
                            .map(|p| &p.label)
                            .eq(first.probes.iter().map(|p| &p.label))
                    }) {
                        all_diags.push(Diagnostic::error(
                            E_SYNTAX,
                            ".DC parameter sweep changed output columns",
                            first.analysis_origin.clone(),
                        ));
                        continue;
                    }
                    let mut job = first.clone();
                    job.analysis = Analysis::Dc(DcAnalysis {
                        source,
                        start: *start,
                        stop: points.last().unwrap().0,
                        step: points.get(1).map_or(1., |(x, _)| x - start),
                        points: points.len(),
                    });
                    job.param_points = points;
                    jobs.push(job);
                }
            }
        }
    }

    if jobs.is_empty() && !all_diags.iter().any(Diagnostic::is_error) {
        all_diags.push(Diagnostic::error(
            E_NO_ANALYSIS,
            "no analysis is active after conditional selection",
            Origin::synthetic(),
        ));
    }
    let has_errors = all_diags.iter().any(Diagnostic::is_error);
    if has_errors {
        Err(all_diags)
    } else {
        Ok(ElabOutput {
            jobs,
            warnings: all_diags,
        })
    }
}

fn elaborate_variant(
    title: &str,
    label: Option<String>,
    stmts: &[Stmt],
    sources: &SourceMap,
    search: &mut SearchPath,
    ext_cache: &mut ExternalCache,
    diags: &mut Vec<Diagnostic>,
) -> Option<SimJob> {
    // 1. Collect options, globals, subckts, models, pats, params, and top-level body statements
    let mut options = Options::default();
    let mut globals: HashSet<String> = HashSet::new();
    globals.insert("0".into());
    globals.insert("gnd".into());
    globals.insert("gnd!".into());

    let mut subckts: HashMap<String, SubcktDef> = HashMap::new();
    let mut models: HashMap<String, (ModelCard, Origin)> = HashMap::new();
    let mut pat_defs: HashMap<String, String> = HashMap::new();
    let mut temperature = None;
    let mut top_params: Vec<(ParamDef, Origin)> = Vec::new();
    let mut top_elements: Vec<Stmt> = Vec::new();
    let mut top_probes: Vec<(ProbeCmd, Origin)> = Vec::new();
    let mut top_measures: Vec<(MeasureCmd, Origin)> = Vec::new();
    let mut top_prints: Vec<(PrintCmd, Origin)> = Vec::new();
    let mut ic_cmds: Vec<(Vec<(String, String)>, Origin)> = Vec::new();
    let mut nodeset_cmds: Vec<(Vec<(String, String)>, Origin)> = Vec::new();
    let mut tran_cmd: Option<(TranCmd, Origin)> = None;
    let mut ac_cmd: Option<(AcCmd, Origin)> = None;
    let mut lin_cmd: Option<(LinCmd, Origin)> = None;
    let mut dc_cmd = None;
    let mut op_origin: Option<Origin> = None;
    let mut stateye_cmd: Option<(Vec<(String, String)>, Origin)> = None;
    let mut ibis_cards: Vec<(sisim_netlist::DotBlockCmd, Origin)> = Vec::new();
    let mut pkg_cards: Vec<(sisim_netlist::DotBlockCmd, Origin)> = Vec::new();
    let mut ebd_cards: Vec<(sisim_netlist::DotBlockCmd, Origin)> = Vec::new();
    let mut icm_cards: Vec<(sisim_netlist::DotBlockCmd, Origin)> = Vec::new();
    let mut fs_env = crate::system_ibis::FieldSolverEnv::default();

    // First scan `.OPTION` for `redefsub` & `search`
    for stmt in stmts {
        if let StmtKind::Option(items) = &stmt.kind {
            apply_options(items, &mut options, search, sources, &stmt.origin);
        }
    }

    // Pre-parse distinct Touchstone / IBIS files in parallel when running in a multi-thread pool
    ext_cache.preload_deck_files(stmts, sources, search);

    let mut subckt_stack: Vec<(SubcktHeader, Vec<Stmt>, Origin)> = Vec::new();

    for stmt in stmts {
        if let StmtKind::Subckt(hdr) = &stmt.kind {
            subckt_stack.push((hdr.clone(), Vec::new(), stmt.origin.clone()));
            continue;
        }
        if let StmtKind::Ends(_) = &stmt.kind {
            if let Some((hdr, body, origin)) = subckt_stack.pop() {
                let key = hdr.name.to_ascii_lowercase();
                if subckts.contains_key(&key) {
                    if options.redefsub {
                        diags.push(Diagnostic::warning(
                            W_SUBCKT_REDEF,
                            format!("redefining subcircuit '{}'", hdr.name),
                            origin.clone(),
                        ));
                    } else {
                        diags.push(Diagnostic::error(
                            E_DUPLICATE_SUBCKT,
                            format!(
                                "duplicate .SUBCKT '{}' (use .OPTION REDEFSUB=1 to allow redefinition)",
                                hdr.name
                            ),
                            origin.clone(),
                        ));
                    }
                }
                subckts.insert(
                    key,
                    SubcktDef {
                        header: hdr,
                        body,
                        origin,
                    },
                );
            } else {
                diags.push(Diagnostic::error(
                    E_UNMATCHED_ENDS,
                    "unmatched .ENDS outside any .SUBCKT",
                    stmt.origin.clone(),
                ));
            }
            continue;
        }

        if let Some((_, body, _)) = subckt_stack.last_mut() {
            body.push(stmt.clone());
            continue;
        }

        match &stmt.kind {
            StmtKind::Element(_) => top_elements.push(stmt.clone()),
            StmtKind::Param(defs) => {
                for d in defs {
                    top_params.push((d.clone(), stmt.origin.clone()));
                }
            }
            StmtKind::Model(mc) => {
                models.insert(
                    mc.name.to_ascii_lowercase(),
                    (mc.clone(), stmt.origin.clone()),
                );
            }
            StmtKind::Pat(pd) => {
                pat_defs.insert(pd.name.to_ascii_lowercase(), pd.data.clone());
            }
            StmtKind::Global(nodes) => {
                for n in nodes {
                    globals.insert(n.to_ascii_lowercase());
                }
            }
            StmtKind::Temp(t) => temperature = Some((&t[0], &stmt.origin)),
            StmtKind::Tran(tc) => tran_cmd = Some((tc.clone(), stmt.origin.clone())),
            StmtKind::Ac(ac) => ac_cmd = Some((ac.clone(), stmt.origin.clone())),
            StmtKind::Lin(lin) => lin_cmd = Some((lin.clone(), stmt.origin.clone())),
            StmtKind::Dc {
                source,
                start,
                stop,
                step,
            } => {
                if dc_cmd.is_some() {
                    diags.push(Diagnostic::error(
                        E_SYNTAX,
                        "only one .DC sweep per job is supported",
                        stmt.origin.clone(),
                    ));
                }
                dc_cmd = Some((source, start, stop, step, stmt.origin.clone()));
            }
            StmtKind::Tf(..) | StmtKind::Op => op_origin = Some(stmt.origin.clone()),
            StmtKind::StatEye(params) => stateye_cmd = Some((params.clone(), stmt.origin.clone())),
            StmtKind::Probe(pc) => top_probes.push((pc.clone(), stmt.origin.clone())),
            StmtKind::Print(pc) => top_prints.push((pc.clone(), stmt.origin.clone())),
            StmtKind::Measure(mc) => top_measures.push((mc.clone(), stmt.origin.clone())),
            StmtKind::Ic(pairs) => ic_cmds.push((pairs.clone(), stmt.origin.clone())),
            StmtKind::Nodeset(pairs) => nodeset_cmds.push((pairs.clone(), stmt.origin.clone())),
            StmtKind::IbisCard(c) => ibis_cards.push((c.clone(), stmt.origin.clone())),
            StmtKind::PkgCard(c) => pkg_cards.push((c.clone(), stmt.origin.clone())),
            StmtKind::EbdCard(c) => ebd_cards.push((c.clone(), stmt.origin.clone())),
            StmtKind::IcmCard(c) => icm_cards.push((c.clone(), stmt.origin.clone())),
            StmtKind::Material(c) => fs_env.register_material(c),
            StmtKind::Shape(c) => fs_env.register_shape(c),
            StmtKind::LayerStack(c) => fs_env.register_layerstack(c),
            StmtKind::FsOptions(c) => fs_env.register_fsoptions(c),
            StmtKind::Sweep(..)
            | StmtKind::Conditional(..)
            | StmtKind::Data(..)
            | StmtKind::Four(..)
            | StmtKind::Option(_)
            | StmtKind::End
            | StmtKind::Alter(_)
            | StmtKind::Subckt(_)
            | StmtKind::Ends(_) => {}
            StmtKind::Unknown(cmd) => {
                diags.push(Diagnostic::error(
                    E_UNKNOWN_DOT,
                    format!("unsupported dot command '{cmd}'"),
                    stmt.origin.clone(),
                ));
            }
        }
    }

    if let Some((hdr, _, origin)) = subckt_stack.pop() {
        diags.push(Diagnostic::error(
            E_UNCLOSED_SUBCKT,
            format!("unclosed .SUBCKT '{}' missing .ENDS", hdr.name),
            origin,
        ));
    }

    // 2. Resolve top-level parameters
    let mut top_scope = ParamScope::new();
    top_scope.define_batch(&top_params, diags);
    if let Some((t, origin)) = temperature {
        options.temp_c = top_scope.eval_str(t, origin, diags)?;
        if !options.temp_c.is_finite() || options.temp_c <= -273.15 {
            diags.push(Diagnostic::error(E_SYNTAX, "invalid .TEMP", origin.clone()));
            return None;
        }
    }

    // 3. Expand elements recursively into flat IR Circuit
    let mut nodes = NodeTable::new();
    let mut devices = Vec::new();
    let mut ctx = ExpandCtx {
        options: &options,
        nodes: &mut nodes,
        devices: &mut devices,
        subckts: &subckts,
        models: &mut models,
        pat_defs: &pat_defs,
        globals: &globals,
        fs_env: &fs_env,
        sources,
        search,
        ext_cache,
        diags,
    };

    for stmt in &top_elements {
        if let StmtKind::Element(card) = &stmt.kind {
            expand_element(card, "", None, &top_scope, &stmt.origin, 0, &mut ctx);
        }
    }

    // Lower system-level .PKG / .EBD / .ICM / .IBIS component cards
    for (card, origin) in &pkg_cards {
        crate::system_ibis::lower_pkg_card(
            card,
            origin,
            ctx.nodes,
            ctx.devices,
            ctx.sources,
            ctx.search,
            ctx.diags,
        );
    }
    for (card, origin) in &ebd_cards {
        crate::system_ibis::lower_ebd_card(
            card,
            origin,
            ctx.nodes,
            ctx.devices,
            ctx.sources,
            ctx.search,
            ctx.diags,
        );
    }
    for (card, origin) in &icm_cards {
        crate::system_ibis::lower_icm_card(
            card,
            origin,
            ctx.nodes,
            ctx.devices,
            ctx.ext_cache,
            ctx.sources,
            ctx.search,
            ctx.diags,
        );
    }
    for (card, origin) in &ibis_cards {
        crate::system_ibis::lower_ibis_component_card(
            card,
            origin,
            ctx.nodes,
            ctx.devices,
            ctx.ext_cache,
            ctx.sources,
            ctx.search,
            ctx.diags,
        );
    }

    formula::sense_currents(&mut devices, &mut nodes, diags);
    // 4. Elaborate initial conditions and operating point hints.
    let mut ic = Vec::new();
    let mut nodeset = Vec::new();
    for (cmds, dest) in [(&ic_cmds, &mut ic), (&nodeset_cmds, &mut nodeset)] {
        for (pairs, origin) in cmds {
            for (node_name, val_str) in pairs {
                let Some(nid) = nodes.lookup(node_name) else {
                    diags.push(Diagnostic::error(
                        E_SYNTAX,
                        format!("unknown initial condition node '{node_name}'"),
                        origin.clone(),
                    ));
                    continue;
                };
                if let Some(v) = top_scope.eval_str(val_str, origin, diags) {
                    dest.push((nid, v));
                }
            }
        }
    }

    // 5. Elaborate analysis
    let lin_cfg = lin_cmd.as_ref().map(|(lc, _)| {
        let mut cfg = LinConfig::default();
        for (k, v) in &lc.params {
            match k.as_str() {
                "sparcalc" => cfg.sparcalc = v != "0" && !v.eq_ignore_ascii_case("no"),
                "filename" | "file" => {
                    cfg.filename = Some(v.trim_matches(|c| c == '\'' || c == '"').to_string());
                }
                "format" | "dataformat" => {
                    cfg.format = v
                        .trim_matches(|c| c == '\'' || c == '"')
                        .to_ascii_lowercase();
                }
                "gdcalc" => cfg.gdcalc = v != "0" && !v.eq_ignore_ascii_case("no"),
                "mixedmode2port" | "mixedmode" => cfg.mixed_mode = true,
                _ => {}
            }
        }
        cfg
    });

    let (analysis, analysis_origin) = if let Some((source, start, stop, step, origin)) = dc_cmd {
        if tran_cmd.is_some() || ac_cmd.is_some() || stateye_cmd.is_some() || lin_cmd.is_some() {
            diags.push(Diagnostic::error(
                E_SYNTAX,
                ".DC cannot share a job with .TRAN, .AC, .LIN or .STATEYE",
                origin,
            ));
            return None;
        }
        if !devices.iter().any(|dev| {
            dev.name.eq_ignore_ascii_case(source)
                && matches!(
                    dev.kind,
                    DeviceKind::VSource { .. } | DeviceKind::ISource { .. }
                )
        }) {
            diags.push(Diagnostic::error(
                E_UNDEF_ELEMENT,
                format!(".DC requires an independent voltage or current source, got '{source}'"),
                origin,
            ));
            return None;
        }
        let mut eval = |raw: &str| {
            top_scope.eval_str(
                raw.trim_matches(['\'', '"', '[', ']', '{', '}']),
                &origin,
                diags,
            )
        };
        let (start, stop, step) = (eval(start)?, eval(stop)?, eval(step)?);
        let intervals = (stop - start) / step;
        if !step.is_finite()
            || !intervals.is_finite()
            || intervals < 0.0
            || intervals >= usize::MAX as f64
            || (start != stop && start + step == start)
        {
            diags.push(Diagnostic::error(
                E_SYNTAX,
                "invalid .DC range: use finite values and a nonzero step toward STOP",
                origin,
            ));
            return None;
        }
        let points = (intervals + 4.0 * f64::EPSILON * intervals).floor() as usize;
        let Some(points) = points.checked_add(1) else {
            diags.push(Diagnostic::error(E_SYNTAX, "too many .DC points", origin));
            return None;
        };
        (
            Analysis::Dc(DcAnalysis {
                source: source.clone(),
                start,
                stop,
                step,
                points,
            }),
            origin,
        )
    } else if let Some((se_params, origin)) = stateye_cmd {
        let ui = se_params
            .iter()
            .find(|(k, _)| k == "t" || k == "ui")
            .and_then(|(_, v)| top_scope.eval_str(v, &origin, diags));
        let trf = se_params
            .iter()
            .find(|(k, _)| k == "trf")
            .and_then(|(_, v)| top_scope.eval_str(v, &origin, diags));
        (
            Analysis::StatEye(StatEyeConfig {
                ui,
                trf,
                params: se_params,
            }),
            origin,
        )
    } else if let Some((ac, origin)) = ac_cmd {
        let sweep = match ac.sweep.as_str() {
            "dec" => AcSweepKind::Dec,
            "oct" => AcSweepKind::Oct,
            _ => AcSweepKind::Lin,
        };
        let npts = top_scope
            .eval_str(&ac.npts, &origin, diags)?
            .round()
            .max(1.0) as usize;
        let fstart = top_scope.eval_str(&ac.fstart, &origin, diags)?;
        let fstop = top_scope.eval_str(&ac.fstop, &origin, diags)?;
        (
            Analysis::Ac(AcAnalysis {
                sweep,
                npts,
                fstart,
                fstop,
                lin: lin_cfg,
            }),
            origin,
        )
    } else if let Some((_, origin)) = lin_cmd {
        (
            Analysis::Ac(AcAnalysis {
                sweep: AcSweepKind::Lin,
                npts: 101,
                fstart: 1e6,
                fstop: 20e9,
                lin: lin_cfg,
            }),
            origin,
        )
    } else if let Some((tc, origin)) = tran_cmd {
        let tstep = top_scope.eval_str(&tc.tstep, &origin, diags)?;
        let mut tstop = top_scope.eval_str(&tc.tstop, &origin, diags)?;
        let mut tstart = match &tc.tstart {
            Some(s) => top_scope.eval_str(s, &origin, diags)?,
            None => 0.0,
        };
        let mut tmax = match &tc.tmax {
            Some(s) => Some(top_scope.eval_str(s, &origin, diags)?),
            None => None,
        };
        let simstart = match &tc.simstart {
            Some(v) => top_scope.eval_str(v, &origin, diags)?,
            None => 0.,
        };
        let mut segments = vec![(tstop, tstep)];
        for (step, end) in &tc.segments {
            let h = top_scope.eval_str(step, &origin, diags)?;
            let until = top_scope.eval_str(end, &origin, diags)?;
            if until <= tstop && tc.segments.len() == 1 && tc.tstart.is_none() && tc.tmax.is_none()
            {
                tstart = h;
                tmax = Some(until);
                break;
            }
            if h <= 0. || until <= tstop {
                diags.push(Diagnostic::error(E_SYNTAX, "invalid .TRAN segment", origin));
                return None;
            }
            segments.push((until, h));
            tstop = until;
        }
        if tstep <= 0.
            || simstart < 0.
            || simstart >= tstop
            || tstart > tstop
            || tstart < 0.
            || tmax.is_some_and(|m| m <= 0.)
        {
            diags.push(Diagnostic::error(E_SYNTAX, "invalid .TRAN times", origin));
            return None;
        }
        (
            Analysis::Tran(TranAnalysis {
                simstart,
                segments,
                tstep,
                tstop,
                tstart,
                tmax,
                uic: tc.uic,
            }),
            origin,
        )
    } else if let Some(origin) = op_origin {
        (Analysis::Op, origin)
    } else {
        diags.push(Diagnostic::error(
            E_NO_ANALYSIS,
            "no analysis command (.DC, .TRAN, .AC, .LIN, .OP, or .STATEYE) specified in netlist",
            Origin::synthetic(),
        ));
        return None;
    };

    let is_ac_analysis = matches!(analysis, Analysis::Ac(_));

    // 6. Bind probes (strict: unknown node MUST error, never zero-fill!)
    let mut probes = Vec::new();
    for (pc, origin) in &top_probes {
        let is_stateye_probe = pc.analysis.as_deref() == Some("stateye");
        if is_stateye_probe {
            continue;
        }
        let probe_is_ac = is_ac_analysis || pc.analysis.as_deref() == Some("ac");
        for item in &pc.items {
            match item {
                ProbeItemAst::Pattern(raw) => {
                    if crate::measure::expand_output(
                        raw,
                        probe_is_ac,
                        &nodes,
                        &devices,
                        &mut probes,
                        origin,
                    )
                    .is_empty()
                    {
                        diags.push(Diagnostic::error(
                            E_UNDEF_ELEMENT,
                            format!("no supported output matches '{raw}'"),
                            origin.clone(),
                        ));
                    }
                }
                ProbeItemAst::Voltage {
                    node_pos,
                    node_neg,
                    modifier,
                    raw,
                } => {
                    let Some(np) = nodes.lookup(node_pos) else {
                        diags.push(Diagnostic::error(
                            E_UNDEF_PROBE_NODE,
                            format!("probe '{raw}' references undefined node '{node_pos}'"),
                            origin.clone(),
                        ));
                        continue;
                    };
                    let nn = if let Some(neg_name) = node_neg {
                        let Some(id) = nodes.lookup(neg_name) else {
                            diags.push(Diagnostic::error(
                                E_UNDEF_PROBE_NODE,
                                format!("probe '{raw}' references undefined node '{neg_name}'"),
                                origin.clone(),
                            ));
                            continue;
                        };
                        Some(id)
                    } else {
                        None
                    };
                    let prefix = modifier.as_deref().unwrap_or("v");
                    let label = if let Some(neg_name) = node_neg {
                        format!(
                            "{prefix}({},{})",
                            node_pos.to_ascii_lowercase(),
                            neg_name.to_ascii_lowercase()
                        )
                    } else {
                        format!("{prefix}({})", node_pos.to_ascii_lowercase())
                    };
                    let ac_part = match modifier.as_deref() {
                        Some("vdb") => Some(AcPart::Db),
                        Some("vm") => Some(AcPart::Mag),
                        Some("vp") => Some(AcPart::PhaseDeg),
                        Some("vr") => Some(AcPart::Real),
                        Some("vi") => Some(AcPart::Imag),
                        _ if probe_is_ac => Some(AcPart::Mag),
                        _ => None,
                    };
                    let expr = if let Some(part) = ac_part {
                        ProbeExpr::AcVoltage {
                            pos: np,
                            neg: nn,
                            part,
                        }
                    } else if let Some(nn_id) = nn {
                        ProbeExpr::DiffVoltage(np, nn_id)
                    } else {
                        ProbeExpr::NodeVoltage(np)
                    };
                    probes.push(ProbeSpec {
                        label,
                        expr,
                        origin: origin.clone(),
                    });
                }
                ProbeItemAst::Current {
                    device,
                    modifier,
                    raw,
                } => {
                    let dev_lower = device.to_ascii_lowercase();
                    if !devices
                        .iter()
                        .any(|d| d.name.eq_ignore_ascii_case(&dev_lower))
                    {
                        diags.push(Diagnostic::error(
                            E_UNDEF_ELEMENT,
                            format!("probe '{raw}' references undefined device '{device}'"),
                            origin.clone(),
                        ));
                        continue;
                    }
                    let prefix = modifier.as_deref().unwrap_or("i");
                    let ac_part = match modifier.as_deref() {
                        Some("idb") => Some(AcPart::Db),
                        Some("im") => Some(AcPart::Mag),
                        Some("ip") => Some(AcPart::PhaseDeg),
                        Some("ir") => Some(AcPart::Real),
                        Some("ii") => Some(AcPart::Imag),
                        _ if probe_is_ac => Some(AcPart::Mag),
                        _ => None,
                    };
                    let expr = if let Some(part) = ac_part {
                        ProbeExpr::AcCurrent {
                            device: dev_lower.clone(),
                            part,
                        }
                    } else {
                        ProbeExpr::BranchCurrent(dev_lower.clone())
                    };
                    probes.push(ProbeSpec {
                        label: format!("{prefix}({dev_lower})"),
                        expr,
                        origin: origin.clone(),
                    });
                }
                ProbeItemAst::ParExpr { alias, expr, raw } => {
                    let bound = bind_par_probe_expr(expr, &nodes, origin, raw, &mut vec![])
                        .or_else(|| {
                            match formula::bind(expr, &top_scope, "", |n| nodes.lookup(n)) {
                                Ok(f) => Some(ProbeExpr::Formula(f)),
                                Err(e) => {
                                    diags.push(Diagnostic::error(E_EXPR_SYNTAX, e, origin.clone()));
                                    None
                                }
                            }
                        });
                    if let Some(pexpr) = bound {
                        probes.push(ProbeSpec {
                            label: alias.to_ascii_lowercase(),
                            expr: pexpr,
                            origin: origin.clone(),
                        });
                    }
                }
                ProbeItemAst::StatEye { .. } => {}
            }
        }
    }

    // Intern inline PAR expressions before resolving PRINT and MEASURE column references.
    for (items, origin) in top_prints
        .iter()
        .map(|(p, o)| (&p.items, o))
        .chain(top_measures.iter().map(|(m, o)| (&m.raw_args, o)))
    {
        for item in items {
            let label = item.to_ascii_lowercase();
            if label.starts_with("par(") && label.ends_with(')') {
                match formula::bind(&item[4..item.len() - 1], &top_scope, "", |n| {
                    nodes.lookup(n)
                }) {
                    Ok(f) => probes.push(ProbeSpec {
                        label,
                        expr: ProbeExpr::Formula(f),
                        origin: origin.clone(),
                    }),
                    Err(e) => diags.push(Diagnostic::error(E_EXPR_SYNTAX, e, origin.clone())),
                }
            }
        }
    }
    for p in &probes {
        if let ProbeExpr::Formula(f) = &p.expr {
            for input in &f.inputs {
                if let Input::Current(name) = input
                    && !devices.iter().any(|d| d.name == *name)
                {
                    diags.push(Diagnostic::error(
                        E_UNDEF_ELEMENT,
                        format!("unknown current probe '{name}'"),
                        p.origin.clone(),
                    ));
                }
            }
        }
    }

    // An explicit output may also be selected by one or more wildcards.
    let mut labels = HashSet::new();
    probes.retain(|p| labels.insert(p.label.clone()));

    // 7. Elaborate `.MEASURE` and `.PRINT` (auto-interning referenced probes)
    let default_domain = match &analysis {
        Analysis::Tran(_) => MeasureDomain::Tran,
        Analysis::Ac(_) => MeasureDomain::Ac,
        Analysis::StatEye(_) => MeasureDomain::StatEye,
        Analysis::Dc(_) => MeasureDomain::Dc,
        Analysis::Op => MeasureDomain::Op,
    };
    let mut measures = Vec::new();
    for (mc, origin) in &top_measures {
        let before = diags.len();
        if let Some(spec) = elaborate_measure(
            mc,
            default_domain,
            &top_scope,
            &nodes,
            &devices,
            &mut probes,
            origin,
            diags,
        ) {
            measures.push(spec);
        } else if diags.len() == before {
            diags.push(Diagnostic::error(
                E_SYNTAX,
                format!(
                    "invalid .MEASURE '{}' or unresolved probe: {}",
                    mc.name,
                    mc.raw_args.join(" ")
                ),
                origin.clone(),
            ));
        }
    }
    let mut prints = Vec::new();
    for (pc, origin) in &top_prints {
        prints.push(elaborate_print(
            pc,
            default_domain,
            &nodes,
            &devices,
            &mut probes,
            origin,
            diags,
        ));
    }

    let mut tf = Vec::new();
    let mut four = Vec::new();
    for stmt in stmts {
        match &stmt.kind {
            StmtKind::Tf(output, source) => {
                if let Some(idx) = crate::measure::intern_probe_token(
                    output,
                    false,
                    &nodes,
                    &devices,
                    &mut probes,
                    &stmt.origin,
                ) && devices.iter().any(|d| {
                    d.name.eq_ignore_ascii_case(source)
                        && matches!(
                            d.kind,
                            DeviceKind::VSource { .. } | DeviceKind::ISource { .. }
                        )
                }) {
                    tf.push((idx, source.clone()));
                } else {
                    diags.push(Diagnostic::error(
                        E_SYNTAX,
                        "invalid .TF output or input source",
                        stmt.origin.clone(),
                    ));
                }
            }
            StmtKind::Four(freq, outputs) => {
                let f = top_scope.eval_str(freq, &stmt.origin, diags)?;
                let cols = outputs
                    .iter()
                    .flat_map(|o| {
                        crate::measure::expand_output(
                            o,
                            false,
                            &nodes,
                            &devices,
                            &mut probes,
                            &stmt.origin,
                        )
                    })
                    .collect::<Vec<_>>();
                if f <= 0.
                    || cols.is_empty()
                    || !matches!(&analysis,Analysis::Tran(t) if t.tstop-t.tstart.max(t.simstart)>=1./f*(1.-1e-12))
                {
                    diags.push(Diagnostic::error(
                        E_SYNTAX,
                        ".FOUR requires valid probes and a full period of transient output",
                        stmt.origin.clone(),
                    ));
                }
                four.push((f, cols));
            }
            _ => {}
        }
    }
    // If an electrical analysis has no explicit probes and `.option probe` is not set, probe all non-ground nodes
    if probes.is_empty() && !matches!(analysis, Analysis::StatEye(_)) && !options.probe_only {
        for idx in 1..nodes.num_nodes() {
            let nid = NodeId(idx as u32);
            let name = nodes.name(nid).to_string();
            let expr = if is_ac_analysis {
                ProbeExpr::AcVoltage {
                    pos: nid,
                    neg: None,
                    part: AcPart::Mag,
                }
            } else {
                ProbeExpr::NodeVoltage(nid)
            };
            probes.push(ProbeSpec {
                label: format!("v({name})"),
                expr,
                origin: analysis_origin.clone(),
            });
        }
    }

    for (f, origin) in devices
        .iter()
        .filter_map(|d| match &d.kind {
            DeviceKind::Behavioral { formula, .. } => Some((formula, &d.origin)),
            _ => None,
        })
        .chain(probes.iter().filter_map(|p| match &p.expr {
            ProbeExpr::Formula(f) => Some((f, &p.origin)),
            _ => None,
        }))
    {
        for input in &f.inputs {
            if let Input::Current(name) = input
                && !devices.iter().any(|d| d.name == *name)
            {
                diags.push(Diagnostic::error(
                    E_UNDEF_ELEMENT,
                    format!("undefined current {name}"),
                    origin.clone(),
                ));
            }
        }
    }
    let mut params_snapshot: Vec<(String, f64)> = top_scope
        .values
        .iter()
        .map(|(k, &v)| (k.clone(), v))
        .collect();
    params_snapshot.sort_by(|a, b| a.0.cmp(&b.0));

    Some(SimJob {
        tf,
        four,
        param_points: Vec::new(),
        title: title.to_string(),
        label,
        circuit: Circuit {
            nodes,
            devices,
            ic,
            nodeset,
        },
        analysis,
        options,
        probes,
        measures,
        prints,
        params_snapshot,
        analysis_origin,
    })
}

fn bind_par_probe_expr(
    expr_str: &str,
    nodes: &NodeTable,
    origin: &Origin,
    raw: &str,
    diags: &mut Vec<Diagnostic>,
) -> Option<ProbeExpr> {
    let ast = match parse_expr(expr_str) {
        Ok(e) => e,
        Err(err) => {
            diags.push(Diagnostic::error(
                E_EXPR_SYNTAX,
                format!("cannot parse probe expression '{raw}': {err}"),
                origin.clone(),
            ));
            return None;
        }
    };
    let mut terms: Vec<(f64, NodeId)> = Vec::new();
    let mut offset = 0.0_f64;
    if !extract_linear_voltage(
        &ast,
        1.0,
        nodes,
        &mut terms,
        &mut offset,
        origin,
        raw,
        diags,
    ) {
        return None;
    }
    Some(ProbeExpr::LinearVoltage { terms, offset })
}

#[allow(clippy::too_many_arguments)]
fn extract_linear_voltage(
    expr: &Expr,
    scale: f64,
    nodes: &NodeTable,
    terms: &mut Vec<(f64, NodeId)>,
    offset: &mut f64,
    origin: &Origin,
    raw: &str,
    diags: &mut Vec<Diagnostic>,
) -> bool {
    match expr {
        Expr::Number(v) => {
            *offset += scale * v;
            true
        }
        Expr::Unary {
            op: UnaryOp::Pos,
            expr,
        } => extract_linear_voltage(expr, scale, nodes, terms, offset, origin, raw, diags),
        Expr::Unary {
            op: UnaryOp::Neg,
            expr,
        } => extract_linear_voltage(expr, -scale, nodes, terms, offset, origin, raw, diags),
        Expr::Binary {
            op: BinOp::Add,
            lhs,
            rhs,
        } => {
            extract_linear_voltage(lhs, scale, nodes, terms, offset, origin, raw, diags)
                && extract_linear_voltage(rhs, scale, nodes, terms, offset, origin, raw, diags)
        }
        Expr::Binary {
            op: BinOp::Sub,
            lhs,
            rhs,
        } => {
            extract_linear_voltage(lhs, scale, nodes, terms, offset, origin, raw, diags)
                && extract_linear_voltage(rhs, -scale, nodes, terms, offset, origin, raw, diags)
        }
        Expr::Binary {
            op: BinOp::Mul,
            lhs,
            rhs,
        } => match (lhs.as_ref(), rhs.as_ref()) {
            (Expr::Number(k), other) | (other, Expr::Number(k)) => {
                extract_linear_voltage(other, scale * k, nodes, terms, offset, origin, raw, diags)
            }
            _ => {
                diags.push(Diagnostic::error(
                    E_EXPR_EVAL,
                    format!("nonlinear multiplication in probe '{raw}' is not supported"),
                    origin.clone(),
                ));
                false
            }
        },
        Expr::Binary {
            op: BinOp::Div,
            lhs,
            rhs,
        } => {
            if let Expr::Number(k) = rhs.as_ref()
                && *k != 0.0
            {
                extract_linear_voltage(lhs, scale / k, nodes, terms, offset, origin, raw, diags)
            } else {
                diags.push(Diagnostic::error(
                    E_EXPR_EVAL,
                    format!("unsupported division in probe '{raw}'"),
                    origin.clone(),
                ));
                false
            }
        }
        Expr::Call { name, args } if name == "v" => {
            if args.is_empty() || args.len() > 2 {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    format!("invalid v(...) call in probe '{raw}'"),
                    origin.clone(),
                ));
                return false;
            }
            let Expr::Ident(n1) = &args[0] else {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    format!("expected node name in v(...) of probe '{raw}'"),
                    origin.clone(),
                ));
                return false;
            };
            let Some(id1) = nodes.lookup(n1) else {
                diags.push(Diagnostic::error(
                    E_UNDEF_PROBE_NODE,
                    format!("probe '{raw}' references undefined node '{n1}'"),
                    origin.clone(),
                ));
                return false;
            };
            terms.push((scale, id1));
            if let Some(arg2) = args.get(1) {
                let Expr::Ident(n2) = arg2 else {
                    return false;
                };
                let Some(id2) = nodes.lookup(n2) else {
                    diags.push(Diagnostic::error(
                        E_UNDEF_PROBE_NODE,
                        format!("probe '{raw}' references undefined node '{n2}'"),
                        origin.clone(),
                    ));
                    return false;
                };
                terms.push((-scale, id2));
            }
            true
        }
        _ => {
            diags.push(Diagnostic::error(
                E_EXPR_EVAL,
                format!("unsupported expression form in probe '{raw}'"),
                origin.clone(),
            ));
            false
        }
    }
}

fn apply_options(
    items: &[OptionItem],
    opts: &mut Options,
    search: &mut SearchPath,
    sources: &SourceMap,
    origin: &Origin,
) {
    for item in items {
        let val = item.value.as_deref();
        match item.name.as_str() {
            "reltol" => {
                if let Some(v) = val.and_then(|s| sisim_expr::parse_number(s).ok()) {
                    opts.reltol = v;
                }
            }
            "vntol" | "absv" => {
                if let Some(v) = val.and_then(|s| sisim_expr::parse_number(s).ok()) {
                    opts.vntol = v;
                }
            }
            "abstol" | "absi" => {
                if let Some(v) = val.and_then(|s| sisim_expr::parse_number(s).ok()) {
                    opts.abstol = v;
                }
            }
            "gmin" | "gmindc" => {
                if let Some(v) = val.and_then(|s| sisim_expr::parse_number(s).ok()) {
                    opts.gmin = v;
                }
            }
            "tnom" | "temp" => {
                if let Some(v) = val.and_then(|v| sisim_expr::parse_number(v).ok()) {
                    if item.name == "tnom" {
                        opts.tnom_c = v;
                    } else {
                        opts.temp_c = v;
                    }
                }
            }
            "gshunt" => {
                if let Some(v) = val.and_then(|s| sisim_expr::parse_number(s).ok()) {
                    opts.gshunt = v;
                }
            }
            "method" => {
                if let Some(m) = val {
                    match m.to_ascii_lowercase().as_str() {
                        "trap" | "trapezoidal" => opts.method = IntegrationMethod::Trap,
                        "gear" => opts.method = IntegrationMethod::Gear,
                        "be" | "bdf1" => opts.method = IntegrationMethod::BackwardEuler,
                        _ => {}
                    }
                }
            }
            "redefsub" => {
                opts.redefsub = val.map(|v| v != "0").unwrap_or(true);
            }
            "post" => {
                opts.post_binary = val
                    .map(|v| !v.eq_ignore_ascii_case("ascii"))
                    .unwrap_or(true);
            }
            "probe" => {
                opts.probe_only = val.map(|v| v != "0").unwrap_or(true);
            }
            "search" => {
                if let Some(dir_s) = val {
                    let cleaned = dir_s.trim_matches(|c| c == '\'' || c == '"');
                    let p = PathBuf::from(cleaned);
                    let resolved = if p.is_absolute() {
                        p
                    } else if let Some(cur) =
                        sources.get(origin.span.file).and_then(|f| f.path.parent())
                    {
                        cur.join(p)
                    } else {
                        p
                    };
                    search.add_search_dir(resolved);
                }
            }
            // Known benign HSPICE output/listing options (accepted cleanly)
            "post_version" | "lis_new" | "ingold" | "numdgt" | "measdgt" | "nomod" | "nopage"
            | "node" | "brief" | "acct" | "accurate" | "runlvl" | "kcltest" => {}
            _ => {}
        }
    }
}

struct ExpandCtx<'a> {
    options: &'a Options,
    nodes: &'a mut NodeTable,
    devices: &'a mut Vec<Device>,
    subckts: &'a HashMap<String, SubcktDef>,
    models: &'a mut HashMap<String, (ModelCard, Origin)>,
    pat_defs: &'a HashMap<String, String>,
    globals: &'a HashSet<String>,
    fs_env: &'a crate::system_ibis::FieldSolverEnv,
    sources: &'a SourceMap,
    search: &'a SearchPath,
    ext_cache: &'a mut ExternalCache,
    diags: &'a mut Vec<Diagnostic>,
}

fn qualify_name(hier: &str, name: &str) -> String {
    let lower = name.to_ascii_lowercase();
    if hier.is_empty() {
        lower
    } else {
        format!("{hier}.{lower}")
    }
}

fn map_node(
    raw_node: &str,
    hier: &str,
    port_map: Option<&HashMap<String, NodeId>>,
    ctx: &mut ExpandCtx<'_>,
) -> NodeId {
    let lower = raw_node.to_ascii_lowercase();
    if lower == "0" || lower == "gnd" || lower == "gnd!" {
        return NodeId::GROUND;
    }
    if let Some(pm) = port_map
        && let Some(&nid) = pm.get(&lower)
    {
        return nid;
    }
    if ctx.globals.contains(&lower) {
        return ctx.nodes.intern(&lower);
    }
    let full = qualify_name(hier, &lower);
    ctx.nodes.intern(&full)
}

fn find_kv<'a>(params: &'a [(String, String)], key: &str) -> Option<&'a str> {
    params
        .iter()
        .rev()
        .find(|(k, _)| k.eq_ignore_ascii_case(key))
        .map(|(_, v)| v.as_str())
}

#[allow(clippy::too_many_arguments)]
fn expand_element(
    card: &ElementCard,
    hier: &str,
    port_map: Option<&HashMap<String, NodeId>>,
    scope: &ParamScope,
    origin: &Origin,
    depth: usize,
    ctx: &mut ExpandCtx<'_>,
) {
    let dev_origin = origin.clone().with_hier(hier);
    let dev_name = qualify_name(hier, &card.name);

    match &card.kind {
        ElementKind::Semiconductor { fields, params } => basic::expand(
            &dev_name,
            card.name.chars().next().unwrap().to_ascii_uppercase(),
            fields,
            params,
            hier,
            port_map,
            scope,
            &dev_origin,
            ctx,
        ),
        ElementKind::Resistor {
            n1,
            n2,
            value,
            params,
        }
        | ElementKind::Inductor {
            n1,
            n2,
            value,
            params,
        }
        | ElementKind::Capacitor {
            n1,
            n2,
            value,
            params,
        } => {
            let n1 = map_node(n1, hier, port_map, ctx);
            let n2 = map_node(n2, hier, port_map, ctx);
            let mut value_of = |keys: &[&str], default: f64| {
                keys.iter()
                    .find_map(|k| find_kv(params, k))
                    .and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                    .unwrap_or(default)
            };
            let rs = value_of(&["esr", "rser", "rs"], 0.);
            let rp = value_of(&["rpar", "rp", "rleak"], f64::INFINITY);
            let cp = value_of(&["cpar", "cp"], 0.);
            let dt = ctx.options.temp_c + value_of(&["dtemp"], 0.) - ctx.options.tnom_c;
            let factor = value_of(&["scale"], 1.)
                * (1. + dt * (value_of(&["tc1", "tc"], 0.) + dt * value_of(&["tc2"], 0.)));
            if rs < 0. || rp <= 0. || cp < 0. || factor <= 0. {
                ctx.diags.push(Diagnostic::error(
                    E_SYNTAX,
                    "invalid passive parasitic or temperature scale",
                    dev_origin,
                ));
                return;
            }
            if rp.is_finite() {
                ctx.devices.push(Device {
                    name: format!("{dev_name}#rp"),
                    origin: dev_origin.clone(),
                    kind: DeviceKind::Resistor {
                        n1,
                        n2,
                        resistance: rp,
                    },
                });
            }
            if cp > 0. {
                ctx.devices.push(Device {
                    name: format!("{dev_name}#cp"),
                    origin: dev_origin.clone(),
                    kind: DeviceKind::Capacitor {
                        n1,
                        n2,
                        capacitance: cp,
                        ic: None,
                    },
                });
            }
            let n1 = if rs > 0. {
                basic::series_node(&dev_name, "rs", n1, rs, &dev_origin, ctx)
            } else {
                n1
            };
            let ic = find_kv(params, "ic").and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags));
            let mult = find_kv(params, "m")
                .and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                .filter(|&m| m > 0.0)
                .unwrap_or(1.0);
            if let Some(x) = scope.eval_str(value, &dev_origin, ctx.diags) {
                let kind = match &card.kind {
                    ElementKind::Capacitor { .. } => DeviceKind::Capacitor {
                        n1,
                        n2,
                        capacitance: x * factor * mult,
                        ic,
                    },
                    ElementKind::Inductor { .. } => DeviceKind::Inductor {
                        n1,
                        n2,
                        inductance: x * factor / mult,
                        ic,
                    },
                    _ => DeviceKind::Resistor {
                        n1,
                        n2,
                        resistance: x * factor / mult,
                    },
                };
                ctx.devices.push(Device {
                    name: dev_name,
                    kind,
                    origin: dev_origin,
                });
            }
        }
        ElementKind::Mutual { l1, l2, k } => {
            if let Some(k_val) = scope.eval_str(k, &dev_origin, ctx.diags) {
                ctx.devices.push(Device {
                    name: dev_name,
                    kind: DeviceKind::Mutual {
                        l1_name: qualify_name(hier, l1),
                        l2_name: qualify_name(hier, l2),
                        k: k_val,
                    },
                    origin: dev_origin,
                });
            }
        }
        ElementKind::VSource {
            n_pos,
            n_neg,
            dc,
            waveform,
            params,
        } => {
            let np = map_node(n_pos, hier, port_map, ctx);
            let nn = map_node(n_neg, hier, port_map, ctx);
            let wf = if let Some(wf_ast) = waveform {
                match waves::source(wf_ast, params, scope, &dev_origin, ctx) {
                    Some(w) => w,
                    None => return,
                }
            } else {
                let dcv = match dc {
                    Some(s) => match scope.eval_str(s, &dev_origin, ctx.diags) {
                        Some(v) => v,
                        None => return,
                    },
                    None => 0.0,
                };
                Waveform::Dc(dcv)
            };
            let dc_val = match dc {
                Some(s) => scope
                    .eval_str(s, &dev_origin, ctx.diags)
                    .unwrap_or_else(|| wf.dc_value()),
                None => wf.dc_value(),
            };
            let rout = find_kv(params, "rout")
                .and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                .unwrap_or_else(|| wf.rout());
            let ac = find_kv(params, "ac_mag")
                .or_else(|| find_kv(params, "ac"))
                .and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                .map(|mag| {
                    let phase = find_kv(params, "ac_phase")
                        .and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                        .unwrap_or(0.0);
                    (mag, phase)
                });
            ctx.devices.push(Device {
                name: dev_name,
                kind: DeviceKind::VSource {
                    n_pos: np,
                    n_neg: nn,
                    dc: dc_val,
                    ac,
                    waveform: wf,
                    rout,
                },
                origin: dev_origin,
            });
        }
        ElementKind::ISource {
            n_pos,
            n_neg,
            dc,
            waveform,
            params,
        } => {
            let np = map_node(n_pos, hier, port_map, ctx);
            let nn = map_node(n_neg, hier, port_map, ctx);
            let wf = if let Some(wf_ast) = waveform {
                match waves::source(wf_ast, params, scope, &dev_origin, ctx) {
                    Some(w) => w,
                    None => return,
                }
            } else {
                let dcv = match dc {
                    Some(s) => match scope.eval_str(s, &dev_origin, ctx.diags) {
                        Some(v) => v,
                        None => return,
                    },
                    None => 0.0,
                };
                Waveform::Dc(dcv)
            };
            let dc_val = match dc {
                Some(s) => scope
                    .eval_str(s, &dev_origin, ctx.diags)
                    .unwrap_or_else(|| wf.dc_value()),
                None => wf.dc_value(),
            };
            let ac = find_kv(params, "ac_mag")
                .or_else(|| find_kv(params, "ac"))
                .and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                .map(|mag| {
                    let phase = find_kv(params, "ac_phase")
                        .and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                        .unwrap_or(0.0);
                    (mag, phase)
                });
            ctx.devices.push(Device {
                name: dev_name,
                kind: DeviceKind::ISource {
                    n_pos: np,
                    n_neg: nn,
                    dc: dc_val,
                    ac,
                    waveform: wf,
                },
                origin: dev_origin,
            });
        }
        ElementKind::Vcvs {
            n_pos,
            n_neg,
            nc_pos,
            nc_neg,
            gain,
        } => {
            let np = map_node(n_pos, hier, port_map, ctx);
            let nn = map_node(n_neg, hier, port_map, ctx);
            let ncp = map_node(nc_pos, hier, port_map, ctx);
            let ncn = map_node(nc_neg, hier, port_map, ctx);
            if let Some(g) = scope.eval_str(gain, &dev_origin, ctx.diags) {
                ctx.devices.push(Device {
                    name: dev_name,
                    kind: DeviceKind::Vcvs {
                        n_pos: np,
                        n_neg: nn,
                        nc_pos: ncp,
                        nc_neg: ncn,
                        gain: g,
                    },
                    origin: dev_origin,
                });
            }
        }
        ElementKind::Cccs {
            n_pos,
            n_neg,
            vname,
            gain,
        } => {
            let np = map_node(n_pos, hier, port_map, ctx);
            let nn = map_node(n_neg, hier, port_map, ctx);
            if let Some(g) = scope.eval_str(gain, &dev_origin, ctx.diags) {
                ctx.devices.push(Device {
                    name: dev_name,
                    kind: DeviceKind::Cccs {
                        n_pos: np,
                        n_neg: nn,
                        vsource_name: qualify_name(hier, vname),
                        gain: g,
                    },
                    origin: dev_origin,
                });
            }
        }
        ElementKind::Vccs {
            n_pos,
            n_neg,
            nc_pos,
            nc_neg,
            gm,
        } => {
            let np = map_node(n_pos, hier, port_map, ctx);
            let nn = map_node(n_neg, hier, port_map, ctx);
            let ncp = map_node(nc_pos, hier, port_map, ctx);
            let ncn = map_node(nc_neg, hier, port_map, ctx);
            if let Some(g) = scope.eval_str(gm, &dev_origin, ctx.diags) {
                ctx.devices.push(Device {
                    name: dev_name,
                    kind: DeviceKind::Vccs {
                        n_pos: np,
                        n_neg: nn,
                        nc_pos: ncp,
                        nc_neg: ncn,
                        gm: g,
                    },
                    origin: dev_origin,
                });
            }
        }
        ElementKind::FosterVccs {
            n_pos,
            n_neg,
            nc_pos,
            nc_neg,
            k0,
            k1,
            pairs,
        } => {
            let np = map_node(n_pos, hier, port_map, ctx);
            let nn = map_node(n_neg, hier, port_map, ctx);
            let ncp = map_node(nc_pos, hier, port_map, ctx);
            let ncn = map_node(nc_neg, hier, port_map, ctx);
            let terms = pairs
                .iter()
                .map(|p| FosterTerm {
                    res_re: p.res_re,
                    res_im: p.res_im,
                    pole_re: p.pole_re,
                    pole_im: p.pole_im,
                })
                .collect();
            ctx.devices.push(Device {
                name: dev_name,
                kind: DeviceKind::FosterVccs {
                    n_pos: np,
                    n_neg: nn,
                    nc_pos: ncp,
                    nc_neg: ncn,
                    k0: *k0,
                    k1: *k1,
                    terms,
                },
                origin: dev_origin,
            });
        }
        ElementKind::Ccvs {
            n_pos,
            n_neg,
            vname,
            rm,
        } => {
            let np = map_node(n_pos, hier, port_map, ctx);
            let nn = map_node(n_neg, hier, port_map, ctx);
            if let Some(r) = scope.eval_str(rm, &dev_origin, ctx.diags) {
                ctx.devices.push(Device {
                    name: dev_name,
                    kind: DeviceKind::Ccvs {
                        n_pos: np,
                        n_neg: nn,
                        vsource_name: qualify_name(hier, vname),
                        rm: r,
                    },
                    origin: dev_origin,
                });
            }
        }
        ElementKind::TLine {
            n1_pos,
            n1_neg,
            n2_pos,
            n2_neg,
            params,
        } => {
            let n1p = map_node(n1_pos, hier, port_map, ctx);
            let n1n = map_node(n1_neg, hier, port_map, ctx);
            let n2p = map_node(n2_pos, hier, port_map, ctx);
            let n2n = map_node(n2_neg, hier, port_map, ctx);
            let z0 = match find_kv(params, "z0").or_else(|| find_kv(params, "zo")) {
                Some(s) => match scope.eval_str(s, &dev_origin, ctx.diags) {
                    Some(v) => v,
                    None => return,
                },
                None => {
                    ctx.diags.push(Diagnostic::error(
                        E_SYNTAX,
                        format!("T-line '{}' requires Z0=<value>", card.name),
                        dev_origin,
                    ));
                    return;
                }
            };
            let td = match find_kv(params, "td") {
                Some(s) => match scope.eval_str(s, &dev_origin, ctx.diags) {
                    Some(v) => v,
                    None => return,
                },
                None => {
                    // Fallback: F and NL
                    if let (Some(fs), Some(nls)) = (find_kv(params, "f"), find_kv(params, "nl")) {
                        let f = scope.eval_str(fs, &dev_origin, ctx.diags).unwrap_or(1e9);
                        let nl = scope.eval_str(nls, &dev_origin, ctx.diags).unwrap_or(0.25);
                        nl / f
                    } else {
                        ctx.diags.push(Diagnostic::error(
                            E_SYNTAX,
                            format!("T-line '{}' requires TD=<value>", card.name),
                            dev_origin,
                        ));
                        return;
                    }
                }
            };
            ctx.devices.push(Device {
                name: dev_name,
                kind: DeviceKind::IdealTLine {
                    n1_pos: n1p,
                    n1_neg: n1n,
                    n2_pos: n2p,
                    n2_neg: n2n,
                    z0,
                    td,
                },
                origin: dev_origin,
            });
        }
        ElementKind::WLine { nodes, params }
            if nodes
                .get(3)
                .and_then(|n| ctx.models.get(&n.to_ascii_lowercase()))
                .is_some_and(|(m, _)| m.model_type == "csw") =>
        {
            basic::expand(
                &dev_name,
                'W',
                nodes,
                params,
                hier,
                port_map,
                scope,
                &dev_origin,
                ctx,
            );
        }
        ElementKind::WLine { nodes, params } => {
            elaborate_wline(
                &dev_name,
                nodes,
                params,
                hier,
                port_map,
                scope,
                &dev_origin,
                ctx,
            );
        }
        ElementKind::SParam { nodes, params }
            if nodes
                .get(4)
                .and_then(|n| ctx.models.get(&n.to_ascii_lowercase()))
                .is_some_and(|(m, _)| m.model_type == "sw") =>
        {
            basic::expand(
                &dev_name,
                'S',
                nodes,
                params,
                hier,
                port_map,
                scope,
                &dev_origin,
                ctx,
            );
        }
        ElementKind::SParam { nodes, params } => {
            elaborate_sparam(
                &dev_name,
                nodes,
                params,
                hier,
                port_map,
                scope,
                &dev_origin,
                ctx,
            );
        }
        ElementKind::Ibis { nodes, params } => {
            elaborate_ibis(
                &dev_name,
                nodes,
                params,
                hier,
                port_map,
                scope,
                &dev_origin,
                ctx,
            );
        }
        ElementKind::Behavioral {
            n_pos,
            n_neg,
            voltage,
            expr,
        } => {
            let pos = map_node(n_pos, hier, port_map, ctx);
            let neg = map_node(n_neg, hier, port_map, ctx);
            match formula::bind(expr, scope, hier, |n| {
                Some(map_node(n, hier, port_map, ctx))
            }) {
                Ok(formula) => ctx.devices.push(Device {
                    name: dev_name,
                    origin: dev_origin,
                    kind: DeviceKind::Behavioral {
                        pos,
                        neg,
                        voltage: *voltage,
                        formula,
                    },
                }),
                Err(e) => ctx
                    .diags
                    .push(Diagnostic::error(E_EXPR_SYNTAX, e, dev_origin)),
            }
        }
        ElementKind::Port {
            nodes,
            params,
            waveform,
        } => {
            let n_pos = map_node(&nodes[0], hier, port_map, ctx);
            let n_neg = map_node(&nodes[1], hier, port_map, ctx);
            let n_com = nodes.get(2).map(|n| map_node(n, hier, port_map, ctx));
            let port_num = find_kv(params, "port")
                .and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                .map(|v| v.round() as usize)
                .unwrap_or(1);
            let z0 = find_kv(params, "z0")
                .or_else(|| find_kv(params, "zo"))
                .and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                .unwrap_or(50.0);
            let wf = match waveform {
                Some(wf_ast) => waves::source(wf_ast, params, scope, &dev_origin, ctx),
                None => None,
            };
            let ac = find_kv(params, "ac_mag")
                .or_else(|| find_kv(params, "ac"))
                .and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                .map(|mag| {
                    let phase = find_kv(params, "ac_phase")
                        .and_then(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                        .unwrap_or(0.0);
                    (mag, phase)
                });
            let ami_obj = find_kv(params, "ami_obj")
                .map(|s| s.trim_matches(|c| c == '\'' || c == '"').to_string());
            let ami_param = find_kv(params, "ami_param")
                .map(|s| s.trim_matches(|c| c == '\'' || c == '"').to_string());
            let ami_remove_dc_offset = find_kv(params, "ami_remove_dc_offset")
                .map(|s| {
                    s != "0" && !s.eq_ignore_ascii_case("no") && !s.eq_ignore_ascii_case("false")
                })
                .unwrap_or(false);
            let ami_overrides: Vec<(String, String)> = params
                .iter()
                .filter(|(k, _)| k.starts_with("ami_param_") || k.starts_with("ami_override_"))
                .cloned()
                .collect();
            let mut parse_taps = |key: &str| -> Option<Vec<f64>> {
                let raw = find_kv(params, key)?;
                let cleaned = raw.trim().trim_matches(|c| {
                    c == '(' || c == ')' || c == '[' || c == ']' || c == '\'' || c == '"'
                });
                let vals: Vec<f64> = cleaned
                    .split(|c: char| c.is_ascii_whitespace() || c == ',')
                    .filter(|s| !s.is_empty())
                    .filter_map(|s| scope.eval_str(s, &dev_origin, ctx.diags))
                    .collect();
                if vals.is_empty() { None } else { Some(vals) }
            };
            let tx_ffe_taps = parse_taps("emphasis").or_else(|| parse_taps("ffe"));
            let rx_dfe_taps = parse_taps("dfe").or_else(|| parse_taps("dfe_taps"));
            // Resolve AMI files to absolute paths if specified
            let resolved_ami_obj = if let Some(ref obj) = ami_obj {
                match ExternalCache::resolve_existing_file(
                    obj,
                    &dev_origin,
                    ctx.sources,
                    ctx.search,
                ) {
                    Some(p) => Some(p.to_string_lossy().to_string()),
                    None => {
                        ctx.diags.push(Diagnostic::error(
                            E_FILE_NOT_FOUND,
                            format!("AMI shared library '{obj}' not found"),
                            dev_origin.clone(),
                        ));
                        Some(obj.clone())
                    }
                }
            } else {
                None
            };
            let resolved_ami_param = if let Some(ref pfile) = ami_param {
                match ExternalCache::resolve_existing_file(
                    pfile,
                    &dev_origin,
                    ctx.sources,
                    ctx.search,
                ) {
                    Some(p) => Some(p.to_string_lossy().to_string()),
                    None => {
                        ctx.diags.push(Diagnostic::error(
                            E_FILE_NOT_FOUND,
                            format!("AMI parameter file '{pfile}' not found"),
                            dev_origin.clone(),
                        ));
                        Some(pfile.clone())
                    }
                }
            } else {
                None
            };
            ctx.devices.push(Device {
                name: dev_name,
                kind: DeviceKind::Port(PortDev {
                    port_num,
                    n_pos,
                    n_neg,
                    n_com,
                    z0,
                    ac,
                    waveform: wf,
                    ami_obj: resolved_ami_obj,
                    ami_param: resolved_ami_param,
                    ami_remove_dc_offset,
                    ami_overrides,
                    tx_ffe_taps,
                    rx_dfe_taps,
                }),
                origin: dev_origin,
            });
        }
        ElementKind::SubcktInst {
            nodes,
            subckt,
            params,
        } => {
            if depth > 32 {
                ctx.diags.push(Diagnostic::error(
                    E_UNDEF_SUBCKT,
                    format!("subcircuit nesting depth exceeded at '{}'", card.name),
                    dev_origin,
                ));
                return;
            }
            let sub_key = subckt.to_ascii_lowercase();
            let Some(def) = ctx.subckts.get(&sub_key).cloned() else {
                ctx.diags.push(Diagnostic::error(
                    E_UNDEF_SUBCKT,
                    format!(
                        "undefined subcircuit '{subckt}' instantiated by '{}'",
                        card.name
                    ),
                    dev_origin,
                ));
                return;
            };
            if nodes.len() != def.header.ports.len() {
                ctx.diags.push(Diagnostic::error(
                    E_PORT_MISMATCH,
                    format!(
                        "subcircuit '{}' expects {} port(s), instance '{}' passed {}",
                        def.header.name,
                        def.header.ports.len(),
                        card.name,
                        nodes.len()
                    ),
                    dev_origin,
                ));
                return;
            }
            let child_hier = qualify_name(hier, &card.name);
            let mut child_port_map = HashMap::with_capacity(nodes.len());
            for (formal, actual) in def.header.ports.iter().zip(nodes.iter()) {
                let actual_id = map_node(actual, hier, port_map, ctx);
                let formal_lower = formal.to_ascii_lowercase();
                child_port_map.insert(formal_lower.clone(), actual_id);
                ctx.nodes
                    .add_alias(&format!("{child_hier}.{formal_lower}"), actual_id);
            }

            // Build child parameter scope: parent -> subckt header defaults -> body .PARAM -> instance overrides
            let mut child_scope = scope.child();
            let mut sub_defs: Vec<(ParamDef, Origin)> = def
                .header
                .params
                .iter()
                .map(|(k, v)| {
                    (
                        ParamDef::Var {
                            name: k.clone(),
                            expr: v.clone(),
                        },
                        def.origin.clone(),
                    )
                })
                .collect();
            for s in &def.body {
                if let StmtKind::Param(pdefs) = &s.kind {
                    for pd in pdefs {
                        sub_defs.push((pd.clone(), s.origin.clone()));
                    }
                }
            }
            for (k, v) in params {
                // Evaluate instance overrides in caller scope first when possible
                if let Some(val) = scope.eval_str(v, &dev_origin, ctx.diags) {
                    child_scope.insert_val(k, val);
                } else {
                    sub_defs.push((
                        ParamDef::Var {
                            name: k.clone(),
                            expr: v.clone(),
                        },
                        dev_origin.clone(),
                    ));
                }
            }
            // Filter out defaults overridden by instance
            let inst_keys: HashSet<String> =
                params.iter().map(|(k, _)| k.to_ascii_lowercase()).collect();
            sub_defs.retain(|(pd, _)| match pd {
                ParamDef::Var { name, .. } => !inst_keys.contains(&name.to_ascii_lowercase()),
                ParamDef::Func { .. } => true,
            });
            child_scope.define_batch(&sub_defs, ctx.diags);

            // Models declared in this instance can shadow a parent model, including
            // when the declaration appears after the element that references it.
            let mut shadowed = Vec::new();
            for s in &def.body {
                if let StmtKind::Model(model) = &s.kind {
                    let key = model.name.to_ascii_lowercase();
                    let old = ctx
                        .models
                        .insert(key.clone(), (model.clone(), s.origin.clone()));
                    shadowed.push((key, old));
                }
            }
            for s in &def.body {
                if let StmtKind::Element(child_card) = &s.kind {
                    expand_element(
                        child_card,
                        &child_hier,
                        Some(&child_port_map),
                        &child_scope,
                        &s.origin,
                        depth + 1,
                        ctx,
                    );
                }
            }
            for (key, old) in shadowed.into_iter().rev() {
                if let Some(model) = old {
                    ctx.models.insert(key, model);
                } else {
                    ctx.models.remove(&key);
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn elaborate_sparam(
    dev_name: &str,
    nodes: &[String],
    params: &[(String, String)],
    hier: &str,
    port_map: Option<&HashMap<String, NodeId>>,
    scope: &ParamScope,
    origin: &Origin,
    ctx: &mut ExpandCtx<'_>,
) {
    // Merge model params with instance params (instance overrides model)
    let mut merged: Vec<(String, String)> = Vec::new();
    if let Some(mname) = find_kv(params, "mname") {
        let mkey = mname
            .trim_matches(|c| c == '\'' || c == '"')
            .to_ascii_lowercase();
        if let Some((mcard, _)) = ctx.models.get(&mkey) {
            merged.extend(mcard.params.clone());
        } else {
            ctx.diags.push(Diagnostic::error(
                E_UNDEF_MODEL,
                format!("S element '{dev_name}' references undefined .MODEL '{mname}'"),
                origin.clone(),
            ));
            return;
        }
    }
    merged.extend(params.iter().cloned());

    let Some(ts_file) = find_kv(&merged, "tstonefile") else {
        ctx.diags.push(Diagnostic::error(
            E_SYNTAX,
            format!("S element '{dev_name}' requires TSTONEFILE=<path> (directly or via MNAME)"),
            origin.clone(),
        ));
        return;
    };

    let Some(network) =
        ctx.ext_cache
            .load_touchstone(ts_file, origin, ctx.sources, ctx.search, ctx.diags)
    else {
        return;
    };

    // Optional fixture de-embedding (`DEEMBED_FILE`, `DEEMBED_LEFT`, `DEEMBED_RIGHT`, or `STAMP=DEEMBED`)
    let fix_left_file = find_kv(&merged, "deembed_left").or_else(|| {
        let is_deembed = find_kv(&merged, "stamp")
            .map(|s| s.eq_ignore_ascii_case("deembed"))
            .unwrap_or(false);
        if is_deembed || find_kv(&merged, "deembed_file").is_some() {
            find_kv(&merged, "deembed_file")
        } else {
            None
        }
    });
    let fix_right_file = find_kv(&merged, "deembed_right");
    let network = if fix_left_file.is_some() || fix_right_file.is_some() {
        let left_net = fix_left_file.and_then(|f| {
            ctx.ext_cache
                .load_touchstone(f, origin, ctx.sources, ctx.search, ctx.diags)
        });
        let right_net = fix_right_file.and_then(|f| {
            ctx.ext_cache
                .load_touchstone(f, origin, ctx.sources, ctx.search, ctx.diags)
        });
        match sisim_touchstone::deembed_2n(&network, left_net.as_deref(), right_net.as_deref()) {
            Ok(deembedded) => Arc::new(deembedded),
            Err(msg) => {
                ctx.diags.push(Diagnostic::error(
                    E_TOUCHSTONE_PORTS,
                    format!("S element '{dev_name}' fixture de-embedding failed: {msg}"),
                    origin.clone(),
                ));
                return;
            }
        }
    } else {
        network
    };

    let n_ports = network.num_ports;
    let ports: Vec<(NodeId, NodeId)> = if nodes.len() == n_ports + 1 {
        // Common reference node at the end
        let ref_id = map_node(&nodes[n_ports], hier, port_map, ctx);
        nodes[..n_ports]
            .iter()
            .map(|n| (map_node(n, hier, port_map, ctx), ref_id))
            .collect()
    } else if nodes.len() == 2 * n_ports {
        // Explicit (p+, p-) per port
        nodes
            .as_chunks::<2>()
            .0
            .iter()
            .map(|c| {
                (
                    map_node(&c[0], hier, port_map, ctx),
                    map_node(&c[1], hier, port_map, ctx),
                )
            })
            .collect()
    } else {
        ctx.diags.push(Diagnostic::error(
            E_TOUCHSTONE_PORTS,
            format!(
                "S element '{dev_name}' has {} node(s), but Touchstone '{ts_file}' has {n_ports} port(s) (expected {} with common ref or {} with per-port ref)",
                nodes.len(),
                n_ports + 1,
                2 * n_ports
            ),
            origin.clone(),
        ));
        return;
    };

    let z0_override = find_kv(&merged, "z0")
        .or_else(|| find_kv(&merged, "zo"))
        .and_then(|s| scope.eval_str(s, origin, ctx.diags));

    let delay_mode = match find_kv(&merged, "delayhandle")
        .map(|s| {
            s.trim_matches(|c| c == '\'' || c == '"')
                .to_ascii_lowercase()
        })
        .as_deref()
    {
        Some("on" | "1" | "true") => sisim_ir::SParamDelayMode::On,
        Some("off" | "0" | "false") => sisim_ir::SParamDelayMode::Off,
        _ => sisim_ir::SParamDelayMode::Auto,
    };

    ctx.devices.push(Device {
        name: dev_name.to_string(),
        kind: DeviceKind::SParam(SParamDev {
            ports,
            network,
            z0_override,
            delay_mode,
        }),
        origin: origin.clone(),
    });
}

#[allow(clippy::too_many_arguments)]
fn elaborate_ibis(
    dev_name: &str,
    nodes: &[String],
    params: &[(String, String)],
    hier: &str,
    port_map: Option<&HashMap<String, NodeId>>,
    scope: &ParamScope,
    origin: &Origin,
    ctx: &mut ExpandCtx<'_>,
) {
    let Some(file_ref) = find_kv(params, "file") else {
        ctx.diags.push(Diagnostic::error(
            E_SYNTAX,
            format!("IBIS B element '{dev_name}' missing FILE=<path>"),
            origin.clone(),
        ));
        return;
    };
    let Some(model_ref) = find_kv(params, "model") else {
        ctx.diags.push(Diagnostic::error(
            E_SYNTAX,
            format!("IBIS B element '{dev_name}' missing MODEL=<name>"),
            origin.clone(),
        ));
        return;
    };

    let file_resolved = scope.resolve_str(file_ref);
    let Some(ibis_file) =
        ctx.ext_cache
            .load_ibis(&file_resolved, origin, ctx.sources, ctx.search, ctx.diags)
    else {
        return;
    };

    let model_clean = scope.resolve_str(model_ref);
    let Some(model) = ibis_file.find_model(&model_clean).cloned() else {
        ctx.diags.push(Diagnostic::error(
            E_IBIS_MODEL_NOT_FOUND,
            format!("IBIS model '{model_clean}' not found in '{file_resolved}'"),
            origin.clone(),
        ));
        return;
    };

    let raw_typ = find_kv(params, "typ")
        .or_else(|| find_kv(params, "corner"))
        .unwrap_or("typ");
    let typ_str = scope.resolve_str(raw_typ).to_ascii_lowercase();
    let corner = match typ_str.as_str() {
        "min" | "-1" => Corner::Min,
        "typ" | "0" => Corner::Typ,
        "max" | "1" => Corner::Max,
        "slow" | "-2" => Corner::Slow,
        "fast" | "2" => Corner::Fast,
        other => match scope
            .eval_str(other, origin, ctx.diags)
            .map(|v| v.round() as i64)
        {
            Some(-1) => Corner::Min,
            Some(1) => Corner::Max,
            Some(-2) => Corner::Slow,
            Some(2) => Corner::Fast,
            _ => Corner::Typ,
        },
    };

    let power_on = !matches!(
        find_kv(params, "power")
            .unwrap_or("on")
            .to_ascii_lowercase()
            .as_str(),
        "off" | "0"
    );

    // Determine buffer kind from explicit BUFFER= or from IBIS Model_type
    let kind = if let Some(b_spec) = find_kv(params, "buffer") {
        match b_spec.to_ascii_lowercase().as_str() {
            "1" | "input" => IbisBufferKind::Input,
            "2" | "output" => IbisBufferKind::Output,
            "3" | "i/o" | "io" => IbisBufferKind::Io,
            "4" | "3-state" | "tristate" => IbisBufferKind::ThreeState,
            "5" | "open_drain" | "open_sink" => IbisBufferKind::OpenDrain,
            "6" | "open_source" => IbisBufferKind::OpenSource,
            "7" | "terminator" => IbisBufferKind::Terminator,
            other => {
                ctx.diags.push(Diagnostic::error(
                    E_IBIS_TERMINALS,
                    format!("unknown BUFFER='{other}' on IBIS element '{dev_name}'"),
                    origin.clone(),
                ));
                return;
            }
        }
    } else {
        match model.model_type {
            ModelType::Input | ModelType::InputEcl => IbisBufferKind::Input,
            ModelType::Output | ModelType::OutputEcl => IbisBufferKind::Output,
            ModelType::Io
            | ModelType::IoEcl
            | ModelType::IoOpenDrain
            | ModelType::IoOpenSink
            | ModelType::IoOpenSource => IbisBufferKind::Io,
            ModelType::ThreeState => IbisBufferKind::ThreeState,
            ModelType::OpenDrain | ModelType::OpenSink => IbisBufferKind::OpenDrain,
            ModelType::OpenSource => IbisBufferKind::OpenSource,
            ModelType::Terminator => IbisBufferKind::Terminator,
            _ => IbisBufferKind::Output,
        }
    };

    let nids: Vec<NodeId> = nodes
        .iter()
        .map(|n| map_node(n, hier, port_map, ctx))
        .collect();

    let terminals = match kind {
        IbisBufferKind::Input => match nids.len() {
            4 => IbisTerminals {
                nd_pu: None,
                nd_pd: None,
                nd_pc: Some(nids[0]),
                nd_gc: Some(nids[1]),
                nd_pad: nids[2],
                nd_in: None,
                nd_en: None,
                nd_out_of_in: Some(nids[3]),
            },
            2 => IbisTerminals {
                nd_pu: None,
                nd_pd: None,
                nd_pc: None,
                nd_gc: None,
                nd_pad: nids[0],
                nd_in: None,
                nd_en: None,
                nd_out_of_in: Some(nids[1]),
            },
            _ => {
                ctx.diags.push(Diagnostic::error(
                    E_IBIS_TERMINALS,
                    format!(
                        "IBIS Input buffer '{dev_name}' expects 4 terminals (nd_pc nd_gc pad out_of_in) or 2 terminals, got {}",
                        nids.len()
                    ),
                    origin.clone(),
                ));
                return;
            }
        },
        IbisBufferKind::Terminator => match nids.len() {
            3 | 4 => IbisTerminals {
                nd_pu: None,
                nd_pd: None,
                nd_pc: Some(nids[0]),
                nd_gc: Some(nids[1]),
                nd_pad: nids[2],
                nd_in: None,
                nd_en: None,
                nd_out_of_in: nids.get(3).copied(),
            },
            _ => {
                ctx.diags.push(Diagnostic::error(
                    E_IBIS_TERMINALS,
                    format!(
                        "IBIS Terminator '{dev_name}' expects 3 or 4 terminals, got {}",
                        nids.len()
                    ),
                    origin.clone(),
                ));
                return;
            }
        },
        IbisBufferKind::Output | IbisBufferKind::OpenDrain | IbisBufferKind::OpenSource => {
            match nids.len() {
                4 => IbisTerminals {
                    nd_pu: Some(nids[0]),
                    nd_pd: Some(nids[1]),
                    nd_pc: Some(nids[0]),
                    nd_gc: Some(nids[1]),
                    nd_pad: nids[2],
                    nd_in: Some(nids[3]),
                    nd_en: None,
                    nd_out_of_in: None,
                },
                6 => IbisTerminals {
                    nd_pu: Some(nids[0]),
                    nd_pd: Some(nids[1]),
                    nd_pad: nids[2],
                    nd_in: Some(nids[3]),
                    nd_pc: Some(nids[4]),
                    nd_gc: Some(nids[5]),
                    nd_en: None,
                    nd_out_of_in: None,
                },
                _ => {
                    ctx.diags.push(Diagnostic::error(
                        E_IBIS_TERMINALS,
                        format!(
                            "IBIS Output buffer '{dev_name}' expects 4 terminals (nd_pu nd_pd pad in) or 6 terminals, got {}",
                            nids.len()
                        ),
                        origin.clone(),
                    ));
                    return;
                }
            }
        }
        IbisBufferKind::ThreeState => match nids.len() {
            5 => IbisTerminals {
                nd_pu: Some(nids[0]),
                nd_pd: Some(nids[1]),
                nd_pc: Some(nids[0]),
                nd_gc: Some(nids[1]),
                nd_pad: nids[2],
                nd_in: Some(nids[3]),
                nd_en: Some(nids[4]),
                nd_out_of_in: None,
            },
            6 => IbisTerminals {
                nd_pu: Some(nids[0]),
                nd_pd: Some(nids[1]),
                nd_pc: Some(nids[0]),
                nd_gc: Some(nids[1]),
                nd_pad: nids[2],
                nd_in: Some(nids[3]),
                nd_en: Some(nids[4]),
                nd_out_of_in: Some(nids[5]),
            },
            7 => IbisTerminals {
                nd_pu: Some(nids[0]),
                nd_pd: Some(nids[1]),
                nd_pad: nids[2],
                nd_in: Some(nids[3]),
                nd_en: Some(nids[4]),
                nd_pc: Some(nids[5]),
                nd_gc: Some(nids[6]),
                nd_out_of_in: None,
            },
            _ => {
                ctx.diags.push(Diagnostic::error(
                    E_IBIS_TERMINALS,
                    format!(
                        "IBIS 3-state buffer '{dev_name}' expects 5, 6, or 7 terminals, got {}",
                        nids.len()
                    ),
                    origin.clone(),
                ));
                return;
            }
        },
        IbisBufferKind::Io => match nids.len() {
            6 => IbisTerminals {
                nd_pu: Some(nids[0]),
                nd_pd: Some(nids[1]),
                nd_pc: Some(nids[0]),
                nd_gc: Some(nids[1]),
                nd_pad: nids[2],
                nd_in: Some(nids[3]),
                nd_en: Some(nids[4]),
                nd_out_of_in: Some(nids[5]),
            },
            8 => IbisTerminals {
                nd_pu: Some(nids[0]),
                nd_pd: Some(nids[1]),
                nd_pad: nids[2],
                nd_in: Some(nids[3]),
                nd_en: Some(nids[4]),
                nd_out_of_in: Some(nids[5]),
                nd_pc: Some(nids[6]),
                nd_gc: Some(nids[7]),
            },
            _ => {
                ctx.diags.push(Diagnostic::error(
                    E_IBIS_TERMINALS,
                    format!(
                        "IBIS I/O buffer '{dev_name}' expects 6 terminals (nd_pu nd_pd pad in en out_of_in) or 8 terminals, got {}",
                        nids.len()
                    ),
                    origin.clone(),
                ));
                return;
            }
        },
    };

    let v_diags = sisim_ibis::validate_model(&model, corner, origin);
    ctx.diags.extend(v_diags);

    let package_rlc = if matches!(
        find_kv(params, "package")
            .map(|s| s.to_ascii_lowercase())
            .as_deref(),
        Some("on" | "1" | "2" | "3")
    ) {
        ibis_file.components.first().map(|c| {
            (
                c.package.r_pkg.get(corner).unwrap_or(0.0),
                c.package.l_pkg.get(corner).unwrap_or(0.0),
                c.package.c_pkg.get(corner).unwrap_or(0.0),
            )
        })
    } else {
        None
    };

    let parse_opt_time = |key: &str| -> Option<f64> {
        find_kv(params, key).and_then(|raw| sisim_expr::parse_number(raw.trim()).ok())
    };
    let rm_dly_rwf = parse_opt_time("rm_dly_rwf").or_else(|| parse_opt_time("rm_dly"));
    let rm_dly_fwf = parse_opt_time("rm_dly_fwf").or_else(|| parse_opt_time("rm_dly"));
    let rm_tail_rwf = parse_opt_time("rm_tail_rwf").or_else(|| parse_opt_time("rm_tail"));
    let rm_tail_fwf = parse_opt_time("rm_tail_fwf").or_else(|| parse_opt_time("rm_tail"));

    ctx.devices.push(Device {
        name: dev_name.to_string(),
        kind: DeviceKind::IbisBuffer(IbisBufferDev {
            kind,
            terminals,
            model: Arc::new(model),
            corner,
            power_on,
            package_rlc,
            rm_dly_rwf,
            rm_dly_fwf,
            rm_tail_rwf,
            rm_tail_fwf,
        }),
        origin: origin.clone(),
    });
}

#[allow(clippy::too_many_arguments)]
fn elaborate_wline(
    dev_name: &str,
    nodes: &[String],
    params: &[(String, String)],
    hier: &str,
    port_map: Option<&HashMap<String, NodeId>>,
    scope: &ParamScope,
    origin: &Origin,
    ctx: &mut ExpandCtx<'_>,
) {
    let mut merged: Vec<(String, String)> = Vec::new();
    if let Some(mname) = find_kv(params, "rlgcmodel").or_else(|| find_kv(params, "mname")) {
        let mkey = mname
            .trim_matches(|c| c == '\'' || c == '"')
            .to_ascii_lowercase();
        if let Some((mcard, _)) = ctx.models.get(&mkey) {
            merged.extend(mcard.params.clone());
        } else {
            ctx.diags.push(Diagnostic::error(
                E_UNDEF_MODEL,
                format!("W-line '{dev_name}' references undefined .MODEL '{mname}'"),
                origin.clone(),
            ));
            return;
        }
    }
    merged.extend(params.iter().cloned());

    let n_lines = find_kv(&merged, "n")
        .and_then(|s| scope.eval_str(s, origin, ctx.diags))
        .map(|v| v.round() as usize)
        .unwrap_or_else(|| nodes.len().saturating_sub(2) / 2);

    if n_lines == 0 || nodes.len() != 2 * (n_lines + 1) {
        ctx.diags.push(Diagnostic::error(
            E_ELEMENT_NODES,
            format!(
                "W-line '{dev_name}' with N={n_lines} expects {} nodes (left signals, left ref, right signals, right ref), got {}",
                2 * (n_lines + 1),
                nodes.len()
            ),
            origin.clone(),
        ));
        return;
    }

    let length = find_kv(&merged, "l")
        .or_else(|| find_kv(&merged, "len"))
        .and_then(|s| scope.eval_str(s, origin, ctx.diags))
        .unwrap_or(1.0);

    let parse_sym_mat = |key: &str, default_val: f64| -> Vec<f64> {
        let mut mat = vec![0.0_f64; n_lines * n_lines];
        if let Some(raw) = find_kv(&merged, key) {
            let cleaned = raw
                .trim()
                .trim_matches(|c| c == '(' || c == ')' || c == '[' || c == ']');
            let nums: Vec<f64> = cleaned
                .split(|c: char| c.is_ascii_whitespace() || c == ',')
                .filter(|s| !s.is_empty())
                .filter_map(|s| sisim_expr::parse_number(s).ok())
                .collect();
            if nums.len() == n_lines * (n_lines + 1) / 2 {
                // Lower-triangular symmetric matrix (HSPICE W-element convention)
                let mut k = 0;
                for r in 0..n_lines {
                    for c in 0..=r {
                        mat[r * n_lines + c] = nums[k];
                        mat[c * n_lines + r] = nums[k];
                        k += 1;
                    }
                }
            } else if nums.len() == n_lines * n_lines {
                mat.copy_from_slice(&nums);
            } else if nums.len() == 1 {
                for i in 0..n_lines {
                    mat[i * n_lines + i] = nums[0];
                }
            }
        } else {
            for i in 0..n_lines {
                mat[i * n_lines + i] = default_val;
            }
        }
        mat
    };

    let mut r0 = parse_sym_mat("r0", 0.0);
    let mut l0 = parse_sym_mat("l0", 300e-9);
    let mut g0 = parse_sym_mat("g0", 0.0);
    let mut c0 = parse_sym_mat("c0", 120e-12);
    let rs = find_kv(&merged, "rs").map(|_| parse_sym_mat("rs", 0.0));
    let gd = find_kv(&merged, "gd").map(|_| parse_sym_mat("gd", 0.0));
    let fgd = find_kv(&merged, "fgd").and_then(|s| scope.eval_str(s, origin, ctx.diags));

    // Optional frequency-tabulated RLGC (`MODELTYPE=TABLE`, `TABLE=(...)`, or `RLGCFILE=<path>`)
    let mut table: Option<Vec<sisim_ir::RlgcTablePoint>> = None;
    let modeltype = find_kv(&merged, "modeltype").map(|s| {
        s.trim_matches(|c| c == '\'' || c == '"')
            .to_ascii_lowercase()
    });
    if modeltype.as_deref() == Some("fieldsolver") {
        if let Some(pts) = ctx
            .fs_env
            .solve_wline_fieldsolver(&merged, n_lines, origin, ctx.diags)
            && !pts.is_empty()
        {
            r0 = pts[0].r.clone();
            l0 = pts[0].l.clone();
            g0 = pts[0].g.clone();
            c0 = pts[0].c.clone();
            table = Some(pts);
        }
    } else if let Some(raw_tbl) = find_kv(&merged, "table") {
        let parsed = parse_inline_rlgc_table(raw_tbl, n_lines);
        if !parsed.is_empty() {
            r0 = parsed[0].r.clone();
            l0 = parsed[0].l.clone();
            g0 = parsed[0].g.clone();
            c0 = parsed[0].c.clone();
            table = Some(parsed);
        }
    } else if let Some(rlgc_file) = find_kv(&merged, "rlgcfile")
        .or_else(|| find_kv(&merged, "tablemodel"))
        .filter(|_| modeltype.as_deref() != Some("fieldsolver"))
    {
        let clean = rlgc_file.trim().trim_matches(|c| c == '\'' || c == '"');
        let cur_path = ctx.sources.get(origin.span.file).map(|f| f.path.as_path());
        let resolved = ctx.search.resolve(cur_path, clean);
        if let Some(path) = resolved
            && let Ok(text) = std::fs::read_to_string(&path)
        {
            let parsed = parse_rlgc_table_file(&text, n_lines);
            if !parsed.is_empty() {
                r0 = parsed[0].r.clone();
                l0 = parsed[0].l.clone();
                g0 = parsed[0].g.clone();
                c0 = parsed[0].c.clone();
                table = Some(parsed);
            }
        }
    }

    let left_nodes = nodes[..n_lines]
        .iter()
        .map(|n| map_node(n, hier, port_map, ctx))
        .collect();
    let left_ref = map_node(&nodes[n_lines], hier, port_map, ctx);
    let right_nodes = nodes[n_lines + 1..2 * n_lines + 1]
        .iter()
        .map(|n| map_node(n, hier, port_map, ctx))
        .collect();
    let right_ref = map_node(&nodes[2 * n_lines + 1], hier, port_map, ctx);

    ctx.devices.push(Device {
        name: dev_name.to_string(),
        kind: DeviceKind::RlgcLine(RlgcLineDev {
            n_lines,
            left_nodes,
            left_ref,
            right_nodes,
            right_ref,
            length,
            r0,
            l0,
            g0,
            c0,
            rs,
            gd,
            table,
            fgd,
        }),
        origin: origin.clone(),
    });
}

fn expand_sym_slice(nums: &[f64], n: usize) -> Vec<f64> {
    let mut mat = vec![0.0_f64; n * n];
    if nums.len() == n * (n + 1) / 2 {
        let mut k = 0;
        for r in 0..n {
            for c in 0..=r {
                mat[r * n + c] = nums[k];
                mat[c * n + r] = nums[k];
                k += 1;
            }
        }
    } else if nums.len() == n * n {
        mat.copy_from_slice(nums);
    } else if nums.len() == 1 {
        for i in 0..n {
            mat[i * n + i] = nums[0];
        }
    }
    mat
}

/// Parse inline `TABLE=(f1 r... l... g... c..., f2 ...)` into sorted `RlgcTablePoint` entries.
fn parse_inline_rlgc_table(raw: &str, n_lines: usize) -> Vec<sisim_ir::RlgcTablePoint> {
    let cleaned = raw
        .trim()
        .trim_matches(|c| c == '(' || c == ')' || c == '[' || c == ']');
    let nums: Vec<f64> = cleaned
        .split(|c: char| c.is_ascii_whitespace() || c == ',' || c == ';')
        .filter(|s| !s.is_empty())
        .filter_map(|s| sisim_expr::parse_number(s).ok())
        .collect();
    let tri = n_lines * (n_lines + 1) / 2;
    let stride = 1 + 4 * tri;
    if stride == 0 || nums.len() < stride {
        return Vec::new();
    }
    let mut pts = Vec::new();
    let mut off = 0;
    while off + stride <= nums.len() {
        let freq_hz = nums[off];
        let r = expand_sym_slice(&nums[off + 1..off + 1 + tri], n_lines);
        let l = expand_sym_slice(&nums[off + 1 + tri..off + 1 + 2 * tri], n_lines);
        let g = expand_sym_slice(&nums[off + 1 + 2 * tri..off + 1 + 3 * tri], n_lines);
        let c = expand_sym_slice(&nums[off + 1 + 3 * tri..off + 1 + 4 * tri], n_lines);
        pts.push(sisim_ir::RlgcTablePoint {
            freq_hz,
            r,
            l,
            g,
            c,
        });
        off += stride;
    }
    pts.sort_by(|a, b| a.freq_hz.total_cmp(&b.freq_hz));
    pts
}

/// Parse a simple multi-line frequency-tabulated RLGC file (`freq r_tri l_tri g_tri c_tri` per line).
fn parse_rlgc_table_file(text: &str, n_lines: usize) -> Vec<sisim_ir::RlgcTablePoint> {
    let tri = n_lines * (n_lines + 1) / 2;
    let stride = 1 + 4 * tri;
    let mut pts = Vec::new();
    for line in text.lines() {
        let l = line.trim();
        if l.is_empty() || l.starts_with('*') || l.starts_with('#') || l.starts_with('!') {
            continue;
        }
        let nums: Vec<f64> = l
            .split(|c: char| c.is_ascii_whitespace() || c == ',')
            .filter(|s| !s.is_empty())
            .filter_map(|s| sisim_expr::parse_number(s).ok())
            .collect();
        if nums.len() >= stride {
            let freq_hz = nums[0];
            let r = expand_sym_slice(&nums[1..1 + tri], n_lines);
            let l_m = expand_sym_slice(&nums[1 + tri..1 + 2 * tri], n_lines);
            let g = expand_sym_slice(&nums[1 + 2 * tri..1 + 3 * tri], n_lines);
            let c = expand_sym_slice(&nums[1 + 3 * tri..1 + 4 * tri], n_lines);
            pts.push(sisim_ir::RlgcTablePoint {
                freq_hz,
                r,
                l: l_m,
                g,
                c,
            });
        }
    }
    pts.sort_by(|a, b| a.freq_hz.total_cmp(&b.freq_hz));
    pts
}
