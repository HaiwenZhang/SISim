// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim_source::code::{E_BAD_LFSR, E_BAD_WAVEFORM, E_ELEMENT_NODES, E_SYNTAX, E_UNKNOWN_DOT};
use sisim_source::{Diagnostic, Origin};

use crate::ast::*;
use crate::logical_line::LogicalLine;
use crate::token::{Field, tokenize_fields};

pub fn parse_loaded_lines(
    title: String,
    lines: Vec<LogicalLine>,
    diags: &mut Vec<Diagnostic>,
) -> Deck {
    let mut stmts = Vec::with_capacity(lines.len());
    let mut lines = lines.into_iter();
    while let Some(ll) = lines.next() {
        let origin = Origin::top(ll.span).with_include_chain(ll.include_chain.clone());
        if ll
            .text
            .split_whitespace()
            .next()
            .is_some_and(|w| w.eq_ignore_ascii_case(".data"))
        {
            let mut fields = ll.text.split_whitespace().skip(1);
            let name = fields.next().unwrap_or("").to_ascii_lowercase();
            let mut keys = Vec::new();
            let mut values = Vec::new();
            for token in fields {
                if !values.is_empty() || sisim_expr::parse_number(token).is_ok() {
                    values.push(token.to_string());
                } else {
                    keys.push(token.to_ascii_lowercase());
                }
            }
            let mut closed = false;
            for row in lines.by_ref() {
                if row.text.trim().eq_ignore_ascii_case(".enddata") {
                    closed = true;
                    break;
                }
                match tokenize_fields(&row.text) {
                    Ok(fields) => values.extend(fields.iter().map(|f| f.as_str().to_string())),
                    Err(e) => diags.push(Diagnostic::error(E_SYNTAX, e, origin.clone())),
                }
            }
            if !closed
                || name.is_empty()
                || keys.is_empty()
                || values.is_empty()
                || !values.len().is_multiple_of(keys.len())
            {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    "malformed .DATA table or missing .ENDDATA",
                    origin,
                ));
            } else {
                stmts.push(Stmt {
                    kind: StmtKind::Data(name, keys, values),
                    origin,
                    raw: ll.text,
                });
            }
            continue;
        }
        // Fast path for huge `G... FOSTER` / `G... LAPLACE` lines (30k–190k lines in HFSS/BBS exports)
        if let Some(foster_stmt) = try_parse_foster_fast(&ll.text, &origin, diags)
            .or_else(|| try_parse_laplace_fast(&ll.text, &origin, diags))
        {
            stmts.push(Stmt {
                kind: StmtKind::Element(foster_stmt),
                origin,
                raw: ll.text,
            });
            continue;
        }
        match parse_single_line(&ll.text, &origin, diags) {
            Some(kind) => stmts.push(Stmt {
                kind,
                origin,
                raw: ll.text,
            }),
            None => {
                // Diagnostic already recorded
            }
        }
    }
    Deck { title, stmts }
}

/// Fast direct parser for HSPICE `Gxxx n+ n- FOSTER nc+ nc- k0 k1 (r_re, r_im)/(p_re, p_im) ...`.
fn try_parse_foster_fast(
    text: &str,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<ElementCard> {
    let b0 = text.as_bytes().first().copied()?;
    if !matches!(b0, b'g' | b'G') {
        return None;
    }
    let mut iter = text.split_whitespace();
    let name = iter.next()?;
    let n_pos = iter.next()?;
    let n_neg = iter.next()?;
    let kw = iter.next()?;
    if !kw.eq_ignore_ascii_case("foster") {
        return None;
    }
    let nc_pos = iter.next()?;
    let nc_neg = iter.next()?;

    // Remaining slice starts after `nc_neg`
    let after_prefix = {
        let ptr_start = text.as_ptr() as usize;
        let ptr_end = nc_neg.as_ptr() as usize + nc_neg.len();
        &text[(ptr_end - ptr_start)..]
    };

    // Extract all numeric tokens treating `(`, `)`, `,`, `/` as whitespace delimiters
    let mut nums = Vec::new();
    for tok in
        after_prefix.split(|c: char| c.is_ascii_whitespace() || matches!(c, '(' | ')' | ',' | '/'))
    {
        if tok.is_empty() {
            continue;
        }
        match sisim_expr::parse_number(tok) {
            Ok(v) => nums.push(v),
            Err(_) => {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    format!("invalid numeric token '{tok}' in FOSTER element '{name}'"),
                    origin.clone(),
                ));
                return None;
            }
        }
    }

    if nums.len() < 2 || (nums.len() - 2) % 4 != 0 {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            format!(
                "FOSTER element '{name}' expects k0, k1 followed by (r_re, r_im)/(p_re, p_im) quadruples, got {} numbers",
                nums.len()
            ),
            origin.clone(),
        ));
        return None;
    }

    let k0 = nums[0];
    let k1 = nums[1];
    let mut pairs = Vec::with_capacity((nums.len() - 2) / 4);
    for chunk in nums[2..].as_chunks::<4>().0 {
        pairs.push(FosterPair {
            res_re: chunk[0],
            res_im: chunk[1],
            pole_re: chunk[2],
            pole_im: chunk[3],
        });
    }

    Some(ElementCard {
        name: name.to_string(),
        kind: ElementKind::FosterVccs {
            n_pos: n_pos.to_string(),
            n_neg: n_neg.to_string(),
            nc_pos: nc_pos.to_string(),
            nc_neg: nc_neg.to_string(),
            k0,
            k1,
            pairs,
        },
    })
}

/// Fast direct parser for HSPICE Broadband SPICE `Gxxx n+ n- LAPLACE nc+ nc- a0 [a1 ...] / b0 [b1 [b2]]`.
/// Lowers 0th/1st/2nd-order rational transfer functions (ascending powers of `s`) losslessly into
/// `ElementKind::FosterVccs` using `FosterBank`'s convention where each `FosterPair` contributes
/// `2 * Re(res / (s - pole))`.
fn try_parse_laplace_fast(
    text: &str,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<ElementCard> {
    let b0 = text.as_bytes().first().copied()?;
    if !matches!(b0, b'g' | b'G') {
        return None;
    }
    let mut iter = text.split_whitespace();
    let name = iter.next()?;
    let n_pos = iter.next()?;
    let n_neg = iter.next()?;
    let kw = iter.next()?;
    if !kw.eq_ignore_ascii_case("laplace") {
        return None;
    }
    let nc_pos = iter.next()?;
    let nc_neg = iter.next()?;

    let after_prefix = {
        let ptr_start = text.as_ptr() as usize;
        let ptr_end = nc_neg.as_ptr() as usize + nc_neg.len();
        &text[(ptr_end - ptr_start)..]
    };

    let Some((num_slice, den_slice)) = after_prefix.split_once('/') else {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            format!("LAPLACE element '{name}' missing '/' separating numerator and denominator"),
            origin.clone(),
        ));
        return None;
    };

    let parse_poly = |slice: &str, diags: &mut Vec<Diagnostic>| -> Option<Vec<f64>> {
        let mut out = Vec::new();
        for tok in slice.split(|c: char| c.is_ascii_whitespace() || matches!(c, '(' | ')' | ',')) {
            if tok.is_empty() {
                continue;
            }
            match sisim_expr::parse_number(tok) {
                Ok(v) => out.push(v),
                Err(_) => {
                    diags.push(Diagnostic::error(
                        E_SYNTAX,
                        format!("invalid numeric token '{tok}' in LAPLACE element '{name}'"),
                        origin.clone(),
                    ));
                    return None;
                }
            }
        }
        Some(out)
    };

    let mut num = parse_poly(num_slice, diags)?;
    let mut den = parse_poly(den_slice, diags)?;
    if num.is_empty() || den.is_empty() {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            format!("LAPLACE element '{name}' requires non-empty numerator and denominator"),
            origin.clone(),
        ));
        return None;
    }

    while den.len() > 1 && den.last() == Some(&0.0) {
        den.pop();
    }
    while num.len() > 1 && num.last() == Some(&0.0) {
        num.pop();
    }

    if den.len() > 3 || num.len() > den.len() + usize::from(den.len() == 1) {
        diags.push(Diagnostic::error(
            E_SYNTAX,
            format!(
                "LAPLACE element '{name}' unsupported rational degree ({} num / {} den coeffs)",
                num.len(),
                den.len()
            ),
            origin.clone(),
        ));
        return None;
    }

    let k0;
    let mut k1 = 0.0_f64;
    let mut pairs: Vec<FosterPair> = Vec::new();

    match den.len() {
        1 => {
            let b0 = den[0];
            if b0 == 0.0 {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    format!("LAPLACE element '{name}' has zero denominator"),
                    origin.clone(),
                ));
                return None;
            }
            k0 = num[0] / b0;
            k1 = num.get(1).copied().unwrap_or(0.0) / b0;
        }
        2 => {
            let b0 = den[0];
            let b1 = den[1];
            let a0 = num[0];
            let a1 = num.get(1).copied().unwrap_or(0.0);
            k0 = a1 / b1;
            let p = -b0 / b1;
            let c0 = (a0 + a1 * p) / b1;
            if c0.abs() > 0.0 {
                pairs.push(FosterPair {
                    res_re: 0.5 * c0,
                    res_im: 0.0,
                    pole_re: p,
                    pole_im: 0.0,
                });
            }
        }
        3 => {
            let b0 = den[0];
            let b1 = den[1];
            let b2 = den[2];
            let u0 = b0 / b2;
            let u1 = b1 / b2;
            let a0 = num[0];
            let a1 = num.get(1).copied().unwrap_or(0.0);
            let a2 = num.get(2).copied().unwrap_or(0.0);
            k0 = a2 / b2;
            let c0 = (a0 / b2) - k0 * u0;
            let c1 = (a1 / b2) - k0 * u1;

            let disc = u1 * u1 - 4.0 * u0;
            if disc < -1e-24 * (u1 * u1).max(1.0) {
                let p_re = -0.5 * u1;
                let p_im = 0.5 * (-disc).sqrt();
                let res_re = 0.5 * c1;
                let res_im = -(c0 + c1 * p_re) / (2.0 * p_im);
                pairs.push(FosterPair {
                    res_re,
                    res_im,
                    pole_re: p_re,
                    pole_im: p_im,
                });
            } else {
                let sqrt_d = disc.max(0.0).sqrt();
                let q = -0.5 * (u1 + if u1 >= 0.0 { sqrt_d } else { -sqrt_d });
                let (mut p1, mut p2) = if q.abs() > 0.0 {
                    (q, u0 / q)
                } else {
                    (0.0, 0.0)
                };
                if (p1 - p2).abs() <= 1e-7 * (p1.abs() + p2.abs() + 1.0) {
                    let pm = 0.5 * (p1 + p2);
                    let dp = 1e-5 * pm.abs().max(1.0);
                    p1 = pm - dp;
                    p2 = pm + dp;
                }
                let r1 = (c0 + c1 * p1) / (p1 - p2);
                let r2 = (c0 + c1 * p2) / (p2 - p1);
                if r1.abs() > 0.0 {
                    pairs.push(FosterPair {
                        res_re: 0.5 * r1,
                        res_im: 0.0,
                        pole_re: p1,
                        pole_im: 0.0,
                    });
                }
                if r2.abs() > 0.0 {
                    pairs.push(FosterPair {
                        res_re: 0.5 * r2,
                        res_im: 0.0,
                        pole_re: p2,
                        pole_im: 0.0,
                    });
                }
            }
        }
        _ => unreachable!(),
    }

    Some(ElementCard {
        name: name.to_string(),
        kind: ElementKind::FosterVccs {
            n_pos: n_pos.to_string(),
            n_neg: n_neg.to_string(),
            nc_pos: nc_pos.to_string(),
            nc_neg: nc_neg.to_string(),
            k0,
            k1,
            pairs,
        },
    })
}

fn parse_single_line(text: &str, origin: &Origin, diags: &mut Vec<Diagnostic>) -> Option<StmtKind> {
    let fields = match tokenize_fields(text) {
        Ok(f) => f,
        Err(err) => {
            diags.push(Diagnostic::error(
                E_SYNTAX,
                format!("tokenization error: {err}"),
                origin.clone(),
            ));
            return None;
        }
    };
    if fields.is_empty() {
        return None;
    }

    let first = fields[0].as_str();
    if first.starts_with('.') {
        parse_dot_cmd(first, &fields[1..], text, origin, diags)
    } else {
        parse_element(first, &fields[1..], origin, diags).map(StmtKind::Element)
    }
}

fn parse_dot_cmd(
    cmd_raw: &str,
    args: &[Field],
    raw_line: &str,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<StmtKind> {
    let cmd = cmd_raw.to_ascii_lowercase();
    if matches!(cmd.as_str(), ".tran" | ".tr" | ".ac" | ".dc") {
        if let Some(i) = args
            .iter()
            .position(|f| matches!(f,Field::Word(w) if w.eq_ignore_ascii_case("sweep")))
        {
            let inner = parse_dot_cmd(cmd_raw, &args[..i], raw_line, origin, diags)?;
            return Some(StmtKind::Sweep(
                Box::new(inner),
                args[i + 1..].iter().map(Field::raw_value).collect(),
            ));
        }
        if cmd == ".dc" && matches!(args,[Field::KeyVal{key,..}] if key=="data") {
            return Some(StmtKind::Sweep(
                Box::new(StmtKind::Op),
                vec![args[0].raw_value()],
            ));
        }
    }
    match cmd.as_str() {
        ".if" | ".elseif" | ".else" | ".endif" => Some(StmtKind::Conditional(
            cmd,
            raw_line.trim()[cmd_raw.len()..].trim().to_string(),
        )),
        ".tf" if args.len() == 2 => Some(StmtKind::Tf(
            args[0].raw_value(),
            args[1].as_str().to_ascii_lowercase(),
        )),
        ".four" if args.len() >= 2 => Some(StmtKind::Four(
            args[0].as_str().to_string(),
            args[1..].iter().map(Field::raw_value).collect(),
        )),
        ".end" => Some(StmtKind::End),
        ".dc" => {
            let values = match args {
                [Field::Word(source), a, b, c] => {
                    let fields = [a, b, c];
                    let value = |key: &str| {
                        fields.iter().find_map(|f| match f {
                            Field::KeyVal { key: k, val } if k == key => Some(val.clone()),
                            _ => None,
                        })
                    };
                    if fields.iter().any(|f| matches!(f, Field::KeyVal { .. })) {
                        value("start")
                            .zip(value("stop"))
                            .zip(value("step"))
                            .map(|((a, b), c)| (source, a, b, c))
                    } else {
                        Some((
                            source,
                            a.as_str().to_owned(),
                            b.as_str().to_owned(),
                            c.as_str().to_owned(),
                        ))
                    }
                }
                _ => None,
            };
            let Some((source, start, stop, step)) = values else {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    "expected .DC source start stop step or .DC source START=... STOP=... STEP=...",
                    origin.clone(),
                ));
                return None;
            };
            Some(StmtKind::Dc {
                source: source.to_ascii_lowercase(),
                start,
                stop,
                step,
            })
        }
        ".op" => Some(StmtKind::Op),
        ".option" | ".options" | ".opt" => {
            let mut items = Vec::new();
            for f in args {
                match f {
                    Field::KeyVal { key, val } => items.push(OptionItem {
                        name: key.clone(),
                        value: Some(val.clone()),
                    }),
                    _ => items.push(OptionItem {
                        name: f.as_str().to_ascii_lowercase(),
                        value: None,
                    }),
                }
            }
            Some(StmtKind::Option(items))
        }
        ".tran" | ".tr" => {
            let mut pos = Vec::new();
            let (mut start, mut simstart, mut tmax) = (None, None, None);
            let mut uic = false;
            for f in args {
                match f {
                    Field::Word(w) if w.eq_ignore_ascii_case("uic") => uic = true,
                    Field::KeyVal { key, val } => match key.as_str() {
                        "start" => start = Some(val.clone()),
                        "simstart" => simstart = Some(val.clone()),
                        "tmax" | "maxstep" => tmax = Some(val.clone()),
                        _ => diags.push(Diagnostic::error(
                            E_SYNTAX,
                            format!("unsupported .TRAN option {key}"),
                            origin.clone(),
                        )),
                    },
                    _ => pos.push(f.as_str().to_owned()),
                }
            }
            if pos.len() < 2 || (pos.len() > 4 && !pos.len().is_multiple_of(2)) {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    "expected .TRAN step stop [step stop ...]",
                    origin.clone(),
                ));
                return None;
            }
            if pos.len() == 3 {
                start = pos.pop();
            }
            let segments = pos[2..]
                .as_chunks::<2>()
                .0
                .iter()
                .map(|ab| (ab[0].clone(), ab[1].clone()))
                .collect();
            Some(StmtKind::Tran(TranCmd {
                tstep: pos[0].clone(),
                tstop: pos[1].clone(),
                tstart: start,
                tmax,
                simstart,
                segments,
                uic,
            }))
        }
        ".ac" => {
            let pos: Vec<String> = args
                .iter()
                .filter(|f| !matches!(f, Field::KeyVal { .. }))
                .map(Field::raw_value)
                .collect();
            if pos.len() < 4 {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    ".AC requires <DEC|OCT|LIN> <npts> <fstart> <fstop>",
                    origin.clone(),
                ));
                return None;
            }
            Some(StmtKind::Ac(AcCmd {
                sweep: pos[0].to_ascii_lowercase(),
                npts: pos[1].clone(),
                fstart: pos[2].clone(),
                fstop: pos[3].clone(),
            }))
        }
        ".lin" => {
            let mut params = Vec::new();
            for f in args {
                match f {
                    Field::KeyVal { key, val } => params.push((key.clone(), val.clone())),
                    Field::Word(w) => params.push((w.to_ascii_lowercase(), "1".to_string())),
                    _ => {}
                }
            }
            Some(StmtKind::Lin(LinCmd { params }))
        }
        ".param" | ".parameter" => {
            let mut defs = Vec::new();
            for f in args {
                if let Field::KeyVal { key, val } = f {
                    if let Some(lp) = key.find('(')
                        && let Some(rp) = key.rfind(')')
                    {
                        let fname = key[..lp].trim().to_ascii_lowercase();
                        let fargs = key[lp + 1..rp]
                            .split(',')
                            .map(|s| s.trim().to_ascii_lowercase())
                            .filter(|s| !s.is_empty())
                            .collect();
                        defs.push(ParamDef::Func {
                            name: fname,
                            args: fargs,
                            expr: val.clone(),
                        });
                    } else {
                        defs.push(ParamDef::Var {
                            name: key.clone(),
                            expr: val.clone(),
                        });
                    }
                } else {
                    diags.push(Diagnostic::error(
                        E_SYNTAX,
                        format!("expected name=value in .PARAM, got '{}'", f.raw_value()),
                        origin.clone(),
                    ));
                }
            }
            Some(StmtKind::Param(defs))
        }
        ".subckt" => {
            if args.is_empty() {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    ".SUBCKT requires a subcircuit name",
                    origin.clone(),
                ));
                return None;
            }
            let name = args[0].as_str().to_string();
            let mut ports = Vec::new();
            let mut params = Vec::new();
            for f in &args[1..] {
                match f {
                    Field::KeyVal { key, val } => params.push((key.clone(), val.clone())),
                    Field::Word(w) if w.eq_ignore_ascii_case("params:") => {}
                    _ => ports.push(f.as_str().to_string()),
                }
            }
            Some(StmtKind::Subckt(SubcktHeader {
                name,
                ports,
                params,
            }))
        }
        ".ends" => Some(StmtKind::Ends(args.first().map(|f| f.as_str().to_string()))),
        ".model" => {
            if args.len() < 2 {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    ".MODEL requires <name> and <type>",
                    origin.clone(),
                ));
                return None;
            }
            let name = args[0].as_str().to_string();
            let model = args[1].as_str();
            let mut params = Vec::new();
            // The lexer keeps D(IS=...) together as a call-like token.
            let model_type = if let Some((kind, body)) = model.split_once('(') {
                let fields = tokenize_fields(body.strip_suffix(')').unwrap_or(body))
                    .map_err(|e| diags.push(Diagnostic::error(E_SYNTAX, e, origin.clone())))
                    .ok()?;
                params = split_pos_and_kv(&fields).1;
                kind.to_ascii_lowercase()
            } else {
                model.to_ascii_lowercase()
            };
            for f in &args[2..] {
                match f {
                    Field::KeyVal { key, val } => params.push((key.clone(), val.clone())),
                    Field::Paren(inner) => {
                        if let Ok(inner_fields) = tokenize_fields(inner) {
                            for inf in inner_fields {
                                if let Field::KeyVal { key, val } = inf {
                                    params.push((key, val));
                                }
                            }
                        }
                    }
                    Field::Word(w) => {
                        // HSPICE W-element RLGC matrices may be written unparenthesized:
                        // `L0 = 320n 80n 320n`
                        if let Some((last_k, last_v)) = params.last_mut()
                            && matches!(last_k.as_str(), "r0" | "l0" | "g0" | "c0" | "rs" | "gd")
                        {
                            last_v.push(' ');
                            last_v.push_str(w);
                        }
                    }
                    _ => {}
                }
            }
            Some(StmtKind::Model(ModelCard {
                name,
                model_type,
                params,
            }))
        }
        ".pat" => {
            if args.is_empty() {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    ".PAT requires <name>=<pattern>",
                    origin.clone(),
                ));
                return None;
            }
            match &args[0] {
                Field::KeyVal { key, val } => {
                    let mut parts = Vec::with_capacity(args.len());
                    parts.push(val.as_str());
                    for f in &args[1..] {
                        parts.push(f.as_str());
                    }
                    Some(StmtKind::Pat(PatDef {
                        name: key.clone(),
                        data: parts.join(" "),
                    }))
                }
                _ if args.len() >= 2 => {
                    let start = if args[1].as_str() == "=" { 2 } else { 1 };
                    if start >= args.len() {
                        diags.push(Diagnostic::error(
                            E_SYNTAX,
                            "malformed .PAT definition",
                            origin.clone(),
                        ));
                        return None;
                    }
                    let parts: Vec<&str> = args[start..].iter().map(Field::as_str).collect();
                    Some(StmtKind::Pat(PatDef {
                        name: args[0].as_str().to_ascii_lowercase(),
                        data: parts.join(" "),
                    }))
                }
                _ => {
                    diags.push(Diagnostic::error(
                        E_SYNTAX,
                        "malformed .PAT definition",
                        origin.clone(),
                    ));
                    None
                }
            }
        }
        ".probe" => parse_probe_cmd(args, origin, diags).map(StmtKind::Probe),
        ".print" => {
            let (analysis, rest) = split_optional_analysis(args);
            let items = rest.iter().map(Field::raw_value).collect();
            Some(StmtKind::Print(PrintCmd { analysis, items }))
        }
        ".measure" | ".meas" => {
            let (analysis, rest) = split_optional_analysis(args);
            if rest.len() < 2 {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    ".MEASURE requires a measurement name and operation",
                    origin.clone(),
                ));
                return None;
            }
            let analysis = analysis.unwrap_or_default();
            let name = rest[0].as_str().to_string();
            let mut raw_args: Vec<_> = rest[1..].iter().map(Field::raw_value).collect();
            // Tokenization keeps DERIV('v(n)') together, unlike DERIV ('v(n)').
            if let Some(pos) = raw_args[0].find('(')
                && matches!(
                    raw_args[0][..pos].to_ascii_lowercase().as_str(),
                    "deriv" | "derivative"
                )
            {
                let signal = raw_args[0].split_off(pos);
                raw_args.insert(1, signal);
            }
            Some(StmtKind::Measure(MeasureCmd {
                analysis,
                name,
                raw_args,
            }))
        }
        ".global" => Some(StmtKind::Global(
            args.iter().map(|f| f.as_str().to_string()).collect(),
        )),
        ".temp" => {
            if args.is_empty() {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    ".TEMP needs a temperature",
                    origin.clone(),
                ));
                return None;
            }
            Some(StmtKind::Temp(
                args.iter().map(|f| f.as_str().to_owned()).collect(),
            ))
        }
        ".ic" | ".nodeset" => {
            let mut pairs = Vec::new();
            for f in args {
                if let Field::KeyVal { key, val } = f {
                    // Key might be `v(node)` or `node`
                    let node = strip_v_wrapper(key);
                    pairs.push((node, val.clone()));
                }
            }
            if cmd == ".ic" {
                Some(StmtKind::Ic(pairs))
            } else {
                Some(StmtKind::Nodeset(pairs))
            }
        }
        ".alter" => Some(StmtKind::Alter(
            args.first().map(|f| f.as_str().to_string()),
        )),
        ".stateye" => {
            // Collect key=value (note multi-value comma lists like `INCIDENT_PORT = 101, 102, ...`)
            let mut params = Vec::new();
            let mut cur_key: Option<String> = None;
            let mut cur_val = String::new();
            for f in args {
                match f {
                    Field::KeyVal { key, val } => {
                        if let Some(k) = cur_key.take() {
                            params.push((k, cur_val.clone()));
                            cur_val.clear();
                        }
                        cur_key = Some(key.clone());
                        cur_val.push_str(val);
                    }
                    _ => {
                        if cur_key.is_some() {
                            if !cur_val.is_empty() {
                                cur_val.push(',');
                            }
                            cur_val.push_str(&f.raw_value());
                        }
                    }
                }
            }
            if let Some(k) = cur_key {
                params.push((k, cur_val));
            }
            Some(StmtKind::StatEye(params))
        }
        ".ibis" | ".pkg" | ".ebd" | ".icm" | ".material" | ".shape" | ".layerstack"
        | ".fsoptions" => {
            let mut name = String::new();
            let mut positional = Vec::new();
            let mut params = Vec::new();
            let mut cur_key: Option<String> = None;
            let mut cur_val = String::new();

            for (idx, f) in args.iter().enumerate() {
                match f {
                    Field::KeyVal { key, val } => {
                        if let Some(k) = cur_key.take() {
                            params.push((k, cur_val.clone()));
                            cur_val.clear();
                        }
                        cur_key = Some(key.clone());
                        cur_val.push_str(val);
                    }
                    _ => {
                        if cur_key.is_some() {
                            if !cur_val.is_empty() {
                                cur_val.push(' ');
                            }
                            cur_val.push_str(&f.raw_value());
                        } else if idx == 0 {
                            name = f.raw_value();
                        } else {
                            positional.push(f.raw_value());
                        }
                    }
                }
            }
            if let Some(k) = cur_key {
                params.push((k, cur_val));
            }
            let block = DotBlockCmd {
                name,
                positional,
                params,
            };
            match cmd.as_str() {
                ".ibis" => Some(StmtKind::IbisCard(block)),
                ".pkg" => Some(StmtKind::PkgCard(block)),
                ".ebd" => Some(StmtKind::EbdCard(block)),
                ".icm" => Some(StmtKind::IcmCard(block)),
                ".material" => Some(StmtKind::Material(block)),
                ".shape" => Some(StmtKind::Shape(block)),
                ".layerstack" => Some(StmtKind::LayerStack(block)),
                _ => Some(StmtKind::FsOptions(block)),
            }
        }
        ".endl" => {
            // Standalone .endl (if encountered outside section extraction)
            Some(StmtKind::Ends(args.first().map(|f| f.as_str().to_string())))
        }
        _ => {
            // Preserve unknown dot commands (never silently dropped)
            let _ = raw_line;
            diags.push(Diagnostic::error(
                E_UNKNOWN_DOT,
                format!("unknown or unsupported dot command '{cmd_raw}'"),
                origin.clone(),
            ));
            Some(StmtKind::Unknown(cmd_raw.to_string()))
        }
    }
}

fn strip_v_wrapper(s: &str) -> String {
    let lower = s.trim();
    if let Some(rest) = lower
        .strip_prefix("v(")
        .or_else(|| lower.strip_prefix("V("))
        && let Some(inner) = rest.strip_suffix(')')
    {
        return inner.trim().to_string();
    }
    lower.to_string()
}

fn split_optional_analysis(args: &[Field]) -> (Option<String>, &[Field]) {
    if let Some(Field::Word(w)) = args.first() {
        let lower = w.to_ascii_lowercase();
        if matches!(
            lower.as_str(),
            "tran" | "dc" | "ac" | "op" | "noise" | "stateye"
        ) {
            return (Some(lower), &args[1..]);
        }
    }
    (None, args)
}

fn parse_probe_cmd(
    args: &[Field],
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<ProbeCmd> {
    let (analysis, rest) = split_optional_analysis(args);
    let mut items = Vec::new();
    for f in rest {
        match f {
            Field::KeyVal { key, val } => {
                // e.g. `v_dqs=par('v(A) - v(B)')`
                let val_trim = val.trim();
                let lower = val_trim.to_ascii_lowercase();
                if lower.starts_with("par(") && val_trim.ends_with(')') {
                    let inner = val_trim[4..val_trim.len() - 1]
                        .trim()
                        .trim_matches(|c| c == '\'' || c == '"');
                    items.push(ProbeItemAst::ParExpr {
                        alias: key.clone(),
                        expr: inner.to_string(),
                        raw: format!("{key}={val}"),
                    });
                } else {
                    items.push(ProbeItemAst::ParExpr {
                        alias: key.clone(),
                        expr: val_trim.trim_matches(|c| c == '\'' || c == '"').to_string(),
                        raw: format!("{key}={val}"),
                    });
                }
            }
            Field::Word(w) => {
                let lower = w.to_ascii_lowercase();
                if let Some(lp) = lower.find('(')
                    && w.ends_with(')')
                {
                    let func = &lower[..lp];
                    let inner = &w[lp + 1..w.len() - 1];
                    if func == "par" {
                        items.push(ProbeItemAst::ParExpr {
                            alias: w.clone(),
                            expr: inner.trim().trim_matches(['\'', '"']).to_owned(),
                            raw: w.clone(),
                        });
                        continue;
                    }
                    if func == "p" || inner.contains('*') {
                        items.push(ProbeItemAst::Pattern(lower));
                        continue;
                    }
                    match func {
                        "v" | "vm" | "vdb" | "vp" | "vr" | "vi" => {
                            let parts: Vec<&str> = inner.split(',').map(|s| s.trim()).collect();
                            let modifier = if func == "v" {
                                None
                            } else {
                                Some(func.to_string())
                            };
                            if parts.len() == 1 && !parts[0].is_empty() {
                                items.push(ProbeItemAst::Voltage {
                                    node_pos: parts[0].to_string(),
                                    node_neg: None,
                                    modifier,
                                    raw: w.clone(),
                                });
                            } else if parts.len() == 2
                                && !parts[0].is_empty()
                                && !parts[1].is_empty()
                            {
                                items.push(ProbeItemAst::Voltage {
                                    node_pos: parts[0].to_string(),
                                    node_neg: Some(parts[1].to_string()),
                                    modifier,
                                    raw: w.clone(),
                                });
                            } else {
                                diags.push(Diagnostic::error(
                                    E_SYNTAX,
                                    format!("malformed voltage probe '{w}'"),
                                    origin.clone(),
                                ));
                            }
                        }
                        "i" | "im" | "idb" | "ip" | "ir" | "ii" => {
                            let modifier = if func == "i" {
                                None
                            } else {
                                Some(func.to_string())
                            };
                            items.push(ProbeItemAst::Current {
                                device: inner.trim().to_string(),
                                modifier,
                                raw: w.clone(),
                            });
                        }
                        "eye" | "berc" => {
                            items.push(ProbeItemAst::StatEye {
                                func: func.to_string(),
                                arg: inner.trim().to_string(),
                                raw: w.clone(),
                            });
                        }
                        _ => {
                            diags.push(Diagnostic::error(
                                E_SYNTAX,
                                format!("unrecognized .PROBE item '{w}'"),
                                origin.clone(),
                            ));
                        }
                    }
                } else {
                    diags.push(Diagnostic::error(
                        E_SYNTAX,
                        format!("unrecognized .PROBE item '{w}'"),
                        origin.clone(),
                    ));
                }
            }
            _ => {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    format!("unexpected .PROBE token '{}'", f.raw_value()),
                    origin.clone(),
                ));
            }
        }
    }
    Some(ProbeCmd { analysis, items })
}

fn split_pos_and_kv(fields: &[Field]) -> (Vec<&Field>, Vec<(String, String)>) {
    let mut pos = Vec::new();
    let mut kv = Vec::new();
    for f in fields {
        if let Field::KeyVal { key, val } = f {
            kv.push((key.clone(), val.clone()));
        } else {
            pos.push(f);
        }
    }
    (pos, kv)
}

fn controlled_expr(kind: char, fields: &[Field]) -> Option<String> {
    let first = fields.first()?;
    let clean = |s: &str| s.trim_matches(['\'', '"', '{', '}']).to_owned();
    if let Field::KeyVal { key, val } = first
        && key != "table"
    {
        return Some(clean(val));
    }
    let k = first.as_str().to_ascii_lowercase();
    if k == "value" {
        return Some(clean(fields.get(1)?.as_str()));
    }
    if k == "table" || matches!(first,Field::KeyVal{key,..} if key=="table") {
        let skip = usize::from(k == "table");
        let input = clean(fields.get(skip)?.as_str());
        let mut values = Vec::new();
        for f in &fields[skip + 1..] {
            if f.as_str() == "=" {
                continue;
            }
            values.extend(
                tokenize_fields(f.as_str())
                    .ok()?
                    .iter()
                    .map(|v| clean(v.as_str())),
            );
        }
        if values.len() < 4 || !values.len().is_multiple_of(2) {
            return None;
        }
        return Some(format!("table({input},{})", values.join(",")));
    }
    let (n, skip) = if k == "poly" {
        (fields.get(1)?.as_str().parse::<usize>().ok()?, 2)
    } else {
        (
            k.strip_prefix("poly(")?
                .strip_suffix(')')?
                .parse::<usize>()
                .ok()?,
            1,
        )
    };
    let mut raw = Vec::new();
    for f in &fields[skip..] {
        if let Field::Paren(p) = f {
            raw.extend(
                tokenize_fields(p)
                    .ok()?
                    .iter()
                    .map(|x| x.as_str().to_owned()),
            );
        } else {
            raw.push(clean(f.as_str()));
        }
    }
    let width = if matches!(kind, 'E' | 'G') { 2 } else { 1 };
    if n == 0 || n > raw.len() / width {
        return None;
    }
    let (controls, coeffs) = raw.split_at(n * width);
    if coeffs.is_empty() {
        return None;
    }
    let vars: Vec<_> = controls
        .chunks_exact(width)
        .map(|p| {
            if width == 2 {
                format!("v({},{})", p[0], p[1])
            } else {
                format!("i({})", p[0])
            }
        })
        .collect();
    // SPICE orders monomials by total degree, then by nondecreasing variable indices.
    let mut indices = Vec::<usize>::new();
    let mut terms = Vec::new();
    for c in coeffs {
        let mut term = format!("({c})");
        for &i in &indices {
            term.push('*');
            term.push_str(&vars[i]);
        }
        terms.push(term);
        if let Some(i) = indices.iter().rposition(|v| *v + 1 < n) {
            let next = indices[i] + 1;
            indices[i..].fill(next);
        } else {
            indices = vec![0; indices.len() + 1];
        }
    }
    Some(terms.join("+"))
}

fn parse_element(
    name: &str,
    args: &[Field],
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<ElementCard> {
    let first = name.chars().next()?.to_ascii_uppercase();
    if matches!(first, 'E' | 'F' | 'G' | 'H') && args.len() >= 3 {
        let special = match &args[2] {
            Field::KeyVal { key, .. } => {
                matches!(key.as_str(), "value" | "vol" | "cur" | "v" | "i" | "table")
            }
            f => {
                let k = f.as_str().to_ascii_lowercase();
                k.starts_with("poly(") || matches!(k.as_str(), "table" | "value" | "poly")
            }
        };
        if special {
            let expr = controlled_expr(first, &args[2..]).or_else(|| {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    format!("malformed controlled source {name}"),
                    origin.clone(),
                ));
                None
            })?;
            return Some(ElementCard {
                name: name.to_string(),
                kind: ElementKind::Behavioral {
                    n_pos: args[0].as_str().into(),
                    n_neg: args[1].as_str().into(),
                    voltage: matches!(first, 'E' | 'H'),
                    expr,
                },
            });
        }
    }
    let kind = match first {
        'D' | 'Q' | 'M' => {
            let (pos, params) = split_pos_and_kv(args);
            ElementKind::Semiconductor {
                fields: pos.iter().map(|p| p.as_str().to_owned()).collect(),
                params,
            }
        }
        'R' | 'C' | 'L' => {
            let (pos, mut params) = split_pos_and_kv(args);
            if first == 'R' {
                for (field, key) in pos.iter().skip(3).zip(["tc1", "tc2"]) {
                    params.push((key.into(), field.as_str().to_owned()));
                }
            }
            let kw_value = if pos.len() < 3 {
                let target_keys: &[&str] = match first {
                    'R' => &["r", "resistance"],
                    'C' => &["c", "cap", "capacitance"],
                    _ => &["l", "ind", "inductance"],
                };
                params
                    .iter()
                    .find(|(k, _)| target_keys.iter().any(|tk| k.eq_ignore_ascii_case(tk)))
                    .map(|(_, v)| v.clone())
            } else {
                None
            };
            if pos.len() < 2 || (pos.len() < 3 && kw_value.is_none()) {
                diags.push(Diagnostic::error(
                    E_ELEMENT_NODES,
                    format!("element '{name}' requires 2 nodes and a value"),
                    origin.clone(),
                ));
                return None;
            }
            let n1 = pos[0].as_str().to_string();
            let n2 = pos[1].as_str().to_string();
            let value = kw_value.unwrap_or_else(|| pos[2].raw_value());
            match first {
                'R' => ElementKind::Resistor {
                    n1,
                    n2,
                    value,
                    params,
                },
                'C' => ElementKind::Capacitor {
                    n1,
                    n2,
                    value,
                    params,
                },
                _ => ElementKind::Inductor {
                    n1,
                    n2,
                    value,
                    params,
                },
            }
        }
        'K' => {
            let (pos, params) = split_pos_and_kv(args);
            let kw_k = if pos.len() < 3 {
                params
                    .iter()
                    .find(|(k, _)| {
                        k.eq_ignore_ascii_case("k") || k.eq_ignore_ascii_case("coupling")
                    })
                    .map(|(_, v)| v.clone())
            } else {
                None
            };
            if pos.len() < 2 || (pos.len() < 3 && kw_k.is_none()) {
                diags.push(Diagnostic::error(
                    E_ELEMENT_NODES,
                    format!("mutual inductor '{name}' requires L1, L2, and coupling k"),
                    origin.clone(),
                ));
                return None;
            }
            ElementKind::Mutual {
                l1: pos[0].as_str().to_string(),
                l2: pos[1].as_str().to_string(),
                k: kw_k.unwrap_or_else(|| pos[2].raw_value()),
            }
        }
        'V' | 'I' => {
            if args.len() < 2 {
                diags.push(Diagnostic::error(
                    E_ELEMENT_NODES,
                    format!("source '{name}' requires 2 nodes"),
                    origin.clone(),
                ));
                return None;
            }
            let n_pos = args[0].as_str().to_string();
            let n_neg = args[1].as_str().to_string();
            let (dc, waveform, params) = parse_source_spec(&args[2..], origin, diags)?;
            if first == 'V' {
                ElementKind::VSource {
                    n_pos,
                    n_neg,
                    dc,
                    waveform,
                    params,
                }
            } else {
                ElementKind::ISource {
                    n_pos,
                    n_neg,
                    dc,
                    waveform,
                    params,
                }
            }
        }
        'E' | 'G' => {
            let (pos, _) = split_pos_and_kv(args);
            if pos.len() < 5 {
                diags.push(Diagnostic::error(
                    E_ELEMENT_NODES,
                    format!("controlled source '{name}' requires 4 nodes and gain"),
                    origin.clone(),
                ));
                return None;
            }
            let n_pos = pos[0].as_str().to_string();
            let n_neg = pos[1].as_str().to_string();
            let nc_pos = pos[2].as_str().to_string();
            let nc_neg = pos[3].as_str().to_string();
            let gain = pos[4].raw_value();
            if first == 'E' {
                ElementKind::Vcvs {
                    n_pos,
                    n_neg,
                    nc_pos,
                    nc_neg,
                    gain,
                }
            } else {
                ElementKind::Vccs {
                    n_pos,
                    n_neg,
                    nc_pos,
                    nc_neg,
                    gm: gain,
                }
            }
        }
        'F' | 'H' => {
            let (pos, _) = split_pos_and_kv(args);
            if pos.len() < 4 {
                diags.push(Diagnostic::error(
                    E_ELEMENT_NODES,
                    format!("current-controlled source '{name}' requires 2 nodes, vname, and gain"),
                    origin.clone(),
                ));
                return None;
            }
            let n_pos = pos[0].as_str().to_string();
            let n_neg = pos[1].as_str().to_string();
            let vname = pos[2].as_str().to_string();
            let gain = pos[3].raw_value();
            if first == 'F' {
                ElementKind::Cccs {
                    n_pos,
                    n_neg,
                    vname,
                    gain,
                }
            } else {
                ElementKind::Ccvs {
                    n_pos,
                    n_neg,
                    vname,
                    rm: gain,
                }
            }
        }
        'T' => {
            let (pos, params) = split_pos_and_kv(args);
            if pos.len() < 4 {
                diags.push(Diagnostic::error(
                    E_ELEMENT_NODES,
                    format!("transmission line '{name}' requires 4 nodes"),
                    origin.clone(),
                ));
                return None;
            }
            ElementKind::TLine {
                n1_pos: pos[0].as_str().to_string(),
                n1_neg: pos[1].as_str().to_string(),
                n2_pos: pos[2].as_str().to_string(),
                n2_neg: pos[3].as_str().to_string(),
                params,
            }
        }
        'W' => {
            let (pos, params) = split_pos_and_kv(args);
            ElementKind::WLine {
                nodes: pos.iter().map(|f| f.as_str().to_string()).collect(),
                params,
            }
        }
        'S' => {
            let (pos, params) = split_pos_and_kv(args);
            if pos.len() < 2 {
                diags.push(Diagnostic::error(
                    E_ELEMENT_NODES,
                    format!("S-parameter element '{name}' requires at least 2 nodes"),
                    origin.clone(),
                ));
                return None;
            }
            ElementKind::SParam {
                nodes: pos.iter().map(|f| f.as_str().to_string()).collect(),
                params,
            }
        }
        'B' => {
            let (pos, params) = split_pos_and_kv(args);
            let is_ibis = params.iter().any(|(k, _)| {
                matches!(
                    k.as_str(),
                    "file" | "model" | "buffer" | "typ" | "component"
                )
            });
            if is_ibis {
                ElementKind::Ibis {
                    nodes: pos.iter().map(|f| f.as_str().to_string()).collect(),
                    params,
                }
            } else if pos.len() >= 2
                && let Some((_, expr)) = params.iter().find(|(k, _)| k == "v" || k == "i")
            {
                ElementKind::Behavioral {
                    voltage: params.iter().any(|(key, _)| key == "v"),
                    n_pos: pos[0].as_str().to_string(),
                    n_neg: pos[1].as_str().to_string(),
                    expr: expr.clone(),
                }
            } else {
                diags.push(Diagnostic::error(
                    E_SYNTAX,
                    format!("B element '{name}' must specify IBIS FILE/MODEL or behavioral V=/I="),
                    origin.clone(),
                ));
                return None;
            }
        }
        'P' => parse_port_element(name, args, origin, diags)?,
        'X' => {
            let (pos, params) = split_pos_and_kv(args);
            if pos.len() < 2 {
                diags.push(Diagnostic::error(
                    E_ELEMENT_NODES,
                    format!(
                        "subcircuit instance '{name}' requires at least 1 node and subckt name"
                    ),
                    origin.clone(),
                ));
                return None;
            }
            let subckt = pos.last().unwrap().as_str().to_string();
            let nodes = pos[..pos.len() - 1]
                .iter()
                .map(|f| f.as_str().to_string())
                .collect();
            ElementKind::SubcktInst {
                nodes,
                subckt,
                params,
            }
        }
        _ => {
            diags.push(Diagnostic::error(
                E_SYNTAX,
                format!("unsupported element card '{name}'"),
                origin.clone(),
            ));
            return None;
        }
    };

    Some(ElementCard {
        name: name.to_string(),
        kind,
    })
}

fn parse_port_element(
    name: &str,
    args: &[Field],
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<ElementKind> {
    // Nodes come before the first `key=val` (e.g. `PORT=101`) or waveform keyword
    let mut idx = 0;
    let mut nodes = Vec::new();
    while idx < args.len() {
        match &args[idx] {
            Field::KeyVal { .. } => break,
            Field::Word(w)
                if matches!(
                    w.to_ascii_lowercase().as_str(),
                    "pulse" | "pwl" | "sin" | "exp" | "lfsr" | "pat" | "dc" | "ac"
                ) =>
            {
                break;
            }
            _ => {
                nodes.push(args[idx].as_str().to_string());
                idx += 1;
            }
        }
    }
    if nodes.len() < 2 {
        diags.push(Diagnostic::error(
            E_ELEMENT_NODES,
            format!("port element '{name}' requires at least 2 nodes"),
            origin.clone(),
        ));
        return None;
    }

    let mut params = Vec::new();
    let mut waveform = None;
    let rest = &args[idx..];
    let mut i = 0;
    while i < rest.len() {
        match &rest[i] {
            Field::KeyVal { key, val } => {
                params.push((key.clone(), val.clone()));
                i += 1;
            }
            Field::Word(w) => {
                let lw = w.to_ascii_lowercase();
                if lw == "ac" {
                    i += 1;
                    if i < rest.len() && !matches!(rest[i], Field::KeyVal { .. }) {
                        params.push(("ac_mag".to_string(), rest[i].raw_value()));
                        i += 1;
                    } else {
                        params.push(("ac_mag".to_string(), "1".to_string()));
                    }
                    if i < rest.len()
                        && let Field::Word(nw) = &rest[i]
                        && sisim_expr::parse_number(nw).is_ok()
                    {
                        params.push(("ac_phase".to_string(), nw.clone()));
                        i += 1;
                    }
                } else if matches!(
                    lw.as_str(),
                    "pulse" | "pwl" | "sin" | "exp" | "lfsr" | "pat"
                ) {
                    let (wf, consumed, extra_kv) =
                        parse_waveform_at(&lw, &rest[i + 1..], origin, diags)?;
                    waveform = Some(wf);
                    params.extend(extra_kv);
                    i += 1 + consumed;
                } else {
                    i += 1;
                }
            }
            _ => {
                i += 1;
            }
        }
    }

    Some(ElementKind::Port {
        nodes,
        params,
        waveform,
    })
}

#[allow(clippy::type_complexity)]
fn parse_source_spec(
    rest: &[Field],
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<(Option<String>, Option<SourceFnAst>, Vec<(String, String)>)> {
    let mut dc: Option<String> = None;
    let mut waveform: Option<SourceFnAst> = None;
    let mut params: Vec<(String, String)> = Vec::new();

    let mut i = 0;
    while i < rest.len() {
        match &rest[i] {
            Field::KeyVal { key, val } => {
                if key == "dc" {
                    dc = Some(val.clone());
                } else {
                    params.push((key.clone(), val.clone()));
                }
                i += 1;
            }
            Field::Word(w) => {
                let lw = w.to_ascii_lowercase();
                if lw == "dc" {
                    if i + 1 < rest.len() {
                        dc = Some(rest[i + 1].raw_value());
                        i += 2;
                    } else {
                        i += 1;
                    }
                } else if lw == "ac" {
                    i += 1;
                    if i < rest.len() && !matches!(rest[i], Field::KeyVal { .. }) {
                        params.push(("ac_mag".to_string(), rest[i].raw_value()));
                        i += 1;
                    } else {
                        params.push(("ac_mag".to_string(), "1".to_string()));
                    }
                    if i < rest.len()
                        && let Field::Word(nw) = &rest[i]
                        && sisim_expr::parse_number(nw).is_ok()
                    {
                        params.push(("ac_phase".to_string(), nw.clone()));
                        i += 1;
                    }
                } else if matches!(
                    lw.as_str(),
                    "pulse" | "pwl" | "sin" | "exp" | "lfsr" | "pat"
                ) {
                    let (wf, consumed, extra_kv) =
                        parse_waveform_at(&lw, &rest[i + 1..], origin, diags)?;
                    waveform = Some(wf);
                    params.extend(extra_kv);
                    i += 1 + consumed;
                } else if let Some(lp) = lw.find('(')
                    && w.ends_with(')')
                    && matches!(&lw[..lp], "pulse" | "pwl" | "sin" | "exp" | "lfsr" | "pat")
                {
                    let kw = &lw[..lp];
                    let inner = &w[lp + 1..w.len() - 1];
                    let inner_fields = match tokenize_fields(inner) {
                        Ok(f) => f,
                        Err(e) => {
                            diags.push(Diagnostic::error(
                                E_BAD_WAVEFORM,
                                format!("bad {kw}(...) arguments: {e}"),
                                origin.clone(),
                            ));
                            return None;
                        }
                    };
                    let (wf, _, extra_kv) =
                        parse_waveform_fields(kw, &inner_fields, origin, diags)?;
                    waveform = Some(wf);
                    params.extend(extra_kv);
                    i += 1;
                } else if dc.is_none() && waveform.is_none() {
                    dc = Some(rest[i].raw_value());
                    i += 1;
                } else {
                    diags.push(Diagnostic::error(
                        E_SYNTAX,
                        format!("unexpected source token '{w}'"),
                        origin.clone(),
                    ));
                    i += 1;
                }
            }
            Field::Quoted { .. } | Field::Braced(_) => {
                if dc.is_none() && waveform.is_none() {
                    dc = Some(rest[i].raw_value());
                }
                i += 1;
            }
            _ => {
                i += 1;
            }
        }
    }

    Some((dc, waveform, params))
}

#[allow(clippy::type_complexity)]
fn parse_waveform_at(
    kw: &str,
    after: &[Field],
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<(SourceFnAst, usize, Vec<(String, String)>)> {
    // Check if the first token after `kw` is a `Paren(...)` group
    if let Some(Field::Paren(inner)) = after.first() {
        let inner_fields = match tokenize_fields(inner) {
            Ok(f) => f,
            Err(e) => {
                diags.push(Diagnostic::error(
                    E_BAD_WAVEFORM,
                    format!("malformed {kw} parentheses: {e}"),
                    origin.clone(),
                ));
                return None;
            }
        };
        // Also collect trailing `key=val` after `)` like `rout=0`
        let mut combined = inner_fields;
        let mut consumed = 1;
        while consumed < after.len() {
            if let Field::KeyVal { key, .. } = &after[consumed]
                && matches!(key.as_str(), "rout" | "r" | "rb")
            {
                combined.push(after[consumed].clone());
                consumed += 1;
            } else {
                break;
            }
        }
        let (wf, _, extra) = parse_waveform_fields(kw, &combined, origin, diags)?;
        return Some((wf, consumed, extra));
    }

    // Unparenthesized waveform arguments: stop before any non-waveform key=val (e.g. `AMI_OBJ=...`)
    let mut end = 0;
    while end < after.len() {
        if let Field::KeyVal { key, .. } = &after[end]
            && !matches!(
                key.as_str(),
                "rout"
                    | "r"
                    | "rb"
                    | "file"
                    | "td"
                    | "period"
                    | "per"
                    | "rstop"
                    | "stopvalue"
                    | "cycles"
                    | "ncycles"
            )
        {
            break;
        }
        end += 1;
    }
    let (wf, _, extra) = parse_waveform_fields(kw, &after[..end], origin, diags)?;
    Some((wf, end, extra))
}

#[allow(clippy::type_complexity)]
fn parse_waveform_fields(
    kw: &str,
    fields: &[Field],
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<(SourceFnAst, usize, Vec<(String, String)>)> {
    let mut extra_kv = Vec::new();
    match kw {
        "pulse" => {
            let (pos, kv) = split_pos_and_kv(fields);
            if let Some(n) = pos.get(7) {
                extra_kv.push(("cycles".into(), n.as_str().to_string()));
            }
            extra_kv.extend(kv);
            if pos.len() < 2 {
                diags.push(Diagnostic::error(
                    E_BAD_WAVEFORM,
                    "PULSE requires at least v1 and v2",
                    origin.clone(),
                ));
                return None;
            }
            Some((
                SourceFnAst::Pulse {
                    v1: pos[0].raw_value(),
                    v2: pos[1].raw_value(),
                    td: pos.get(2).map(|f| f.raw_value()),
                    tr: pos.get(3).map(|f| f.raw_value()),
                    tf: pos.get(4).map(|f| f.raw_value()),
                    pw: pos.get(5).map(|f| f.raw_value()),
                    per: pos.get(6).map(|f| f.raw_value()),
                },
                fields.len(),
                extra_kv,
            ))
        }
        "pwl" => {
            let (mut pos, kv) = split_pos_and_kv(fields);
            extra_kv.extend(kv);
            if pos
                .last()
                .is_some_and(|p| p.as_str().eq_ignore_ascii_case("r"))
            {
                pos.pop();
                extra_kv.push(("r".into(), "0".into()));
            }
            if pos.len() % 2 != 0 || (pos.is_empty() && !extra_kv.iter().any(|(k, _)| k == "file"))
            {
                diags.push(Diagnostic::error(
                    E_BAD_WAVEFORM,
                    "PWL requires time/value pairs or FILE=",
                    origin.clone(),
                ));
                return None;
            }
            let points = pos
                .as_chunks::<2>()
                .0
                .iter()
                .map(|c| (c[0].raw_value(), c[1].raw_value()))
                .collect();
            Some((SourceFnAst::Pwl { points }, fields.len(), extra_kv))
        }
        "sin" => {
            let (pos, kv) = split_pos_and_kv(fields);
            if let Some(n) = pos.get(6) {
                extra_kv.push(("cycles".into(), n.as_str().to_string()));
            }
            extra_kv.extend(kv);
            if pos.len() < 3 {
                diags.push(Diagnostic::error(
                    E_BAD_WAVEFORM,
                    "SIN requires at least vo, va, freq",
                    origin.clone(),
                ));
                return None;
            }
            Some((
                SourceFnAst::Sin {
                    vo: pos[0].raw_value(),
                    va: pos[1].raw_value(),
                    freq: pos[2].raw_value(),
                    td: pos.get(3).map(|f| f.raw_value()),
                    theta: pos.get(4).map(|f| f.raw_value()),
                    phi: pos.get(5).map(|f| f.raw_value()),
                },
                fields.len(),
                extra_kv,
            ))
        }
        "exp" => {
            let (pos, kv) = split_pos_and_kv(fields);
            extra_kv.extend(kv);
            if pos.len() < 2 {
                diags.push(Diagnostic::error(
                    E_BAD_WAVEFORM,
                    "EXP requires at least v1 and v2",
                    origin.clone(),
                ));
                return None;
            }
            Some((
                SourceFnAst::Exp {
                    v1: pos[0].raw_value(),
                    v2: pos[1].raw_value(),
                    td1: pos.get(2).map(|f| f.raw_value()),
                    tau1: pos.get(3).map(|f| f.raw_value()),
                    td2: pos.get(4).map(|f| f.raw_value()),
                    tau2: pos.get(5).map(|f| f.raw_value()),
                },
                fields.len(),
                extra_kv,
            ))
        }
        "lfsr" => {
            let mut pos = Vec::new();
            let mut taps: Vec<String> = Vec::new();
            let mut rout: Option<String> = None;
            for f in fields {
                match f {
                    Field::Bracketed(inner) => {
                        taps.extend(
                            inner
                                .split(|c: char| c == ',' || c.is_ascii_whitespace())
                                .filter(|s| !s.is_empty())
                                .map(|s| s.to_string()),
                        );
                    }
                    Field::KeyVal { key, val } if key == "rout" => {
                        rout = Some(val.clone());
                    }
                    Field::KeyVal { key, val } => {
                        extra_kv.push((key.clone(), val.clone()));
                    }
                    _ => pos.push(f.raw_value()),
                }
            }
            if pos.len() < 7 {
                diags.push(Diagnostic::error(
                    E_BAD_LFSR,
                    format!(
                        "LFSR requires 7 positional parameters (vlow vhigh td tr tf rate seed) and [taps], got {}",
                        pos.len()
                    ),
                    origin.clone(),
                ));
                return None;
            }
            if taps.is_empty() {
                // Allow trailing positional taps if brackets omitted
                for extra in &pos[7..] {
                    taps.push(extra.clone());
                }
            }
            if taps.is_empty() {
                diags.push(Diagnostic::error(
                    E_BAD_LFSR,
                    "LFSR requires tap list e.g. [7,6]",
                    origin.clone(),
                ));
                return None;
            }
            Some((
                SourceFnAst::Lfsr {
                    vlow: pos[0].clone(),
                    vhigh: pos[1].clone(),
                    td: pos[2].clone(),
                    tr: pos[3].clone(),
                    tf: pos[4].clone(),
                    rate: pos[5].clone(),
                    seed: pos[6].clone(),
                    taps,
                    rout,
                },
                fields.len(),
                extra_kv,
            ))
        }
        "pat" => {
            let mut pos = Vec::new();
            let mut repeat: Option<String> = None;
            let mut rb: Option<String> = None;
            for f in fields {
                match f {
                    Field::KeyVal { key, val } if key == "r" => repeat = Some(val.clone()),
                    Field::KeyVal { key, val } if key == "rb" => rb = Some(val.clone()),
                    Field::KeyVal { key, val } => extra_kv.push((key.clone(), val.clone())),
                    _ => pos.push(f.raw_value()),
                }
            }
            if pos.len() < 7 {
                diags.push(Diagnostic::error(
                    E_BAD_WAVEFORM,
                    format!(
                        "PAT requires 7 positional parameters (vhi vlo td tr tf tsample data), got {}",
                        pos.len()
                    ),
                    origin.clone(),
                ));
                return None;
            }
            Some((
                SourceFnAst::Pat {
                    vhi: pos[0].clone(),
                    vlo: pos[1].clone(),
                    td: pos[2].clone(),
                    tr: pos[3].clone(),
                    tf: pos[4].clone(),
                    tsample: pos[5].clone(),
                    data: pos[6].clone(),
                    repeat,
                    rb,
                },
                fields.len(),
                extra_kv,
            ))
        }
        _ => {
            diags.push(Diagnostic::error(
                E_BAD_WAVEFORM,
                format!("unknown waveform function '{kw}'"),
                origin.clone(),
            ));
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use sisim_source::SourceMap;

    use super::*;
    use crate::parse_str;

    #[test]
    fn parse_prbs7_and_foster() {
        let deck_txt = "\
PRBS7 matched channel
Vstim src 0 LFSR (0 1 1n 100p 100p 1G 127 [7,6])
Rs src tx 50 noise=0
T1 tx 0 rx 0 Z0=50 TD=250p
Rterm rx 0 50
GFOSTER_1_1 0 n2 FOSTER ni1 0 -2.4e-3 0.0
+ ( -1.4e9, 0.0 ) / ( -2.7e11, 0.0 )
+ ( -4.4e8, -5.4e8 ) / ( -1.0e11, 2.9e11 )
.OPTION POST=2 GSHUNT=1e-12
.TRAN 5p 1300n
.PROBE TRAN V(src) V(tx) V(rx)
.PROBE v_diff=par('v(tx) - v(rx)')
.END
";
        let mut sm = SourceMap::new();
        let (deck, diags) = parse_str("test.sp", deck_txt, &mut sm);
        assert!(diags.is_empty(), "diags: {diags:?}");
        assert_eq!(deck.title, "PRBS7 matched channel");
        assert!(deck.stmts.iter().any(|s| matches!(
            &s.kind,
            StmtKind::Element(ElementCard {
                kind: ElementKind::FosterVccs { pairs, .. },
                ..
            }) if pairs.len() == 2
        )));
    }

    #[test]
    fn parse_passive_explicit_keyword_values() {
        let deck_txt = "\
Passive keyword value syntax
.PARAM cint=230f
R1 a b R=50 M=2
C1 a 0 C=cint
L1 b c L='1.5n'
L2 c 0 2n
K1 L1 L2 K=0.25
.OP
.END
";
        let mut sm = SourceMap::new();
        let (deck, diags) = parse_str("kw_passives.sp", deck_txt, &mut sm);
        assert!(diags.is_empty(), "diags: {diags:?}");
        assert!(deck.stmts.iter().any(|s| matches!(
            &s.kind,
            StmtKind::Element(ElementCard {
                kind: ElementKind::Resistor { value, .. },
                ..
            }) if value == "50"
        )));
        assert!(deck.stmts.iter().any(|s| matches!(
            &s.kind,
            StmtKind::Element(ElementCard {
                kind: ElementKind::Capacitor { value, .. },
                ..
            }) if value == "cint"
        )));
        assert!(deck.stmts.iter().any(|s| matches!(
            &s.kind,
            StmtKind::Element(ElementCard {
                kind: ElementKind::Inductor { value, .. },
                ..
            }) if value == "'1.5n'"
        )));
        assert!(deck.stmts.iter().any(|s| matches!(
            &s.kind,
            StmtKind::Element(ElementCard {
                kind: ElementKind::Mutual { k, .. },
                ..
            }) if k == "0.25"
        )));
    }

    #[test]
    fn parse_laplace_matches_foster_and_concat_pat() {
        let deck_txt = "\
BBS LAPLACE and multi-token PAT test
.pat agg = b1010
.pat vic = b1100
.pat pat_dq0 = agg vic agg
G2727 ref 77 LAPLACE 78 ref
+ 5.0536727237820932e+22
+ 7.1175203883841385e+10
+ /
+ 2.7876451798348954e+23
+ 1.0137776498365216e+12
+ 1
G2729 ref 77 LAPLACE 78 ref
+ -1.0314854774191981e+07
+ /
+ 7.0924566604537754e+09
+ 1
.OP
.END
";
        let mut sm = SourceMap::new();
        let (deck, diags) = parse_str("bbs_test.sp", deck_txt, &mut sm);
        assert!(diags.is_empty(), "diags: {diags:?}");

        // Verify concatenated .PAT preserved all 3 tokens
        let pat_dq0 = deck.stmts.iter().find_map(|s| match &s.kind {
            StmtKind::Pat(p) if p.name == "pat_dq0" => Some(p.data.as_str()),
            _ => None,
        });
        assert_eq!(pat_dq0, Some("agg vic agg"));

        // Verify 2nd-order complex pole G2727 matches Ansys Foster G702 to 1e-12 rel
        let g2727 = deck
            .stmts
            .iter()
            .find_map(|s| match &s.kind {
                StmtKind::Element(ElementCard {
                    name,
                    kind: ElementKind::FosterVccs { pairs, k0, .. },
                }) if name == "G2727" => Some((*k0, pairs.clone())),
                _ => None,
            })
            .expect("G2727 parsed");
        assert_eq!(g2727.0, 0.0);
        assert_eq!(g2727.1.len(), 1);
        let p = &g2727.1[0];
        assert!((p.pole_re - (-5.068_888_249_182_608e11)).abs() < 1.0);
        assert!((p.pole_im - 1.477_438_227_354_168e11).abs() < 1.0);
        assert!((p.res_re - 3.558_760_194_192_069e10).abs() < 1.0);
        assert!((p.res_im - (-4.893_203_489_027_128e10)).abs() < 1.0);

        // Verify 1st-order real pole G2729 matches Ansys Foster G702 to 1e-12 rel
        let g2729 = deck
            .stmts
            .iter()
            .find_map(|s| match &s.kind {
                StmtKind::Element(ElementCard {
                    name,
                    kind: ElementKind::FosterVccs { pairs, k0, .. },
                }) if name == "G2729" => Some((*k0, pairs.clone())),
                _ => None,
            })
            .expect("G2729 parsed");
        assert_eq!(g2729.0, 0.0);
        assert_eq!(g2729.1.len(), 1);
        let p1 = &g2729.1[0];
        assert!((p1.pole_re - (-7.092_456_660_453_775e9)).abs() < 1.0);
        assert_eq!(p1.pole_im, 0.0);
        assert!((p1.res_re - (-5.157_427_387_095_991e6)).abs() < 1e-3);
        assert_eq!(p1.res_im, 0.0);
    }
}
