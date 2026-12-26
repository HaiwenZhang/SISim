// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::HashMap;

use sisim_ir::{LfsrWave, PatSymbol, PatWave, RepeatCount, Waveform};
use sisim_netlist::SourceFnAst;
use sisim_source::code::{E_BAD_LFSR, E_BAD_PAT_CHAR, E_BAD_PAT_RB, E_UNDEF_PAT};
use sisim_source::{Diagnostic, Origin};

use crate::params::ParamScope;

/// Parse a HSPICE PAT data string such as `B0010110M1Z` or named `.PAT` reference
/// (supporting nested references with depth limit).
pub fn resolve_pat_symbols(
    data: &str,
    pat_defs: &HashMap<String, String>,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<Vec<PatSymbol>> {
    resolve_pat_inner(data.trim(), pat_defs, 0, origin, diags)
}

fn resolve_pat_inner(
    raw: &str,
    pat_defs: &HashMap<String, String>,
    depth: usize,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<Vec<PatSymbol>> {
    if depth > 16 {
        diags.push(Diagnostic::error(
            E_BAD_PAT_CHAR,
            format!("nested .PAT recursion limit exceeded for '{raw}'"),
            origin.clone(),
        ));
        return None;
    }

    let trimmed = raw.trim().trim_matches(|c| c == '\'' || c == '"');
    let lower = trimmed.to_ascii_lowercase();

    // Named `.PAT` reference?
    if let Some(def_data) = pat_defs.get(&lower) {
        return resolve_pat_inner(def_data, pat_defs, depth + 1, origin, diags);
    }

    // Multi-token concatenated `.PAT` expression (e.g. `vic agg agg ...` or `b0101 b1010`)
    let is_single_b_lit = (trimmed.starts_with('B') || trimmed.starts_with('b'))
        && trimmed[1..]
            .chars()
            .all(|c| matches!(c, '0' | '1' | 'M' | 'm' | 'Z' | 'z' | '_' | ' ' | '\t'));
    let parts: Vec<&str> = trimmed
        .split(|c: char| c.is_ascii_whitespace() || c == ',')
        .filter(|s| !s.is_empty())
        .collect();
    if parts.len() > 1 && !is_single_b_lit {
        let mut combined = Vec::new();
        for part in parts {
            let chunk = resolve_pat_inner(part, pat_defs, depth + 1, origin, diags)?;
            combined.extend(chunk);
        }
        return Some(combined);
    }

    // Direct binary string `B...` or `b...`
    if let Some(bits_str) = trimmed
        .strip_prefix('B')
        .or_else(|| trimmed.strip_prefix('b'))
    {
        let mut syms = Vec::with_capacity(bits_str.len());
        for ch in bits_str.chars() {
            match ch {
                '0' => syms.push(PatSymbol::Zero),
                '1' => syms.push(PatSymbol::One),
                'M' | 'm' => syms.push(PatSymbol::Mid),
                'Z' | 'z' => syms.push(PatSymbol::HighZ),
                '_' | ' ' | '\t' => {}
                other => {
                    diags.push(Diagnostic::error(
                        E_BAD_PAT_CHAR,
                        format!("illegal character '{other}' in PAT bit string '{trimmed}'"),
                        origin.clone(),
                    ));
                    return None;
                }
            }
        }
        if syms.is_empty() {
            diags.push(Diagnostic::error(
                E_BAD_PAT_CHAR,
                format!("empty PAT bit string '{trimmed}'"),
                origin.clone(),
            ));
            return None;
        }
        return Some(syms);
    }

    diags.push(Diagnostic::error(
        E_UNDEF_PAT,
        format!("undefined .PAT reference or invalid pattern literal '{trimmed}' (expected B... or defined .PAT name)"),
        origin.clone(),
    ));
    None
}

pub fn elaborate_waveform(
    ast: &SourceFnAst,
    scope: &ParamScope,
    pat_defs: &HashMap<String, String>,
    origin: &Origin,
    diags: &mut Vec<Diagnostic>,
) -> Option<Waveform> {
    match ast {
        SourceFnAst::Pulse {
            v1,
            v2,
            td,
            tr,
            tf,
            pw,
            per,
        } => {
            let v1 = scope.eval_str(v1, origin, diags)?;
            let v2 = scope.eval_str(v2, origin, diags)?;
            let td = match td {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 0.0,
            };
            let tr = match tr {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 0.0,
            };
            let tf = match tf {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 0.0,
            };
            let pw = match pw {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 1e30,
            };
            let per = match per {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 0.0,
            };
            Some(Waveform::Pulse {
                v1,
                v2,
                td,
                tr,
                tf,
                pw,
                per,
            })
        }
        SourceFnAst::Pwl { points } => {
            let mut out = Vec::with_capacity(points.len());
            for (ts, vs) in points {
                let t = scope.eval_str(ts, origin, diags)?;
                let v = scope.eval_str(vs, origin, diags)?;
                out.push((t, v));
            }
            Some(Waveform::Pwl(out))
        }
        SourceFnAst::Sin {
            vo,
            va,
            freq,
            td,
            theta,
            phi,
        } => {
            let vo = scope.eval_str(vo, origin, diags)?;
            let va = scope.eval_str(va, origin, diags)?;
            let freq = scope.eval_str(freq, origin, diags)?;
            let td = match td {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 0.0,
            };
            let theta = match theta {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 0.0,
            };
            let phi_deg = match phi {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 0.0,
            };
            Some(Waveform::Sin {
                vo,
                va,
                freq,
                td,
                theta,
                phi_deg,
            })
        }
        SourceFnAst::Exp {
            v1,
            v2,
            td1,
            tau1,
            td2,
            tau2,
        } => {
            let v1 = scope.eval_str(v1, origin, diags)?;
            let v2 = scope.eval_str(v2, origin, diags)?;
            let td1 = match td1 {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 0.0,
            };
            let tau1 = match tau1 {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 1e-9,
            };
            let td2 = match td2 {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 1e30,
            };
            let tau2 = match tau2 {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => tau1,
            };
            Some(Waveform::Exp {
                v1,
                v2,
                td1,
                tau1,
                td2,
                tau2,
            })
        }
        SourceFnAst::Lfsr {
            vlow,
            vhigh,
            td,
            tr,
            tf,
            rate,
            seed,
            taps,
            rout,
        } => {
            let vlow = scope.eval_str(vlow, origin, diags)?;
            let vhigh = scope.eval_str(vhigh, origin, diags)?;
            let td = scope.eval_str(td, origin, diags)?;
            let tr = scope.eval_str(tr, origin, diags)?;
            let tf = scope.eval_str(tf, origin, diags)?;
            let rate = scope.eval_str(rate, origin, diags)?;
            let seed_f = scope.eval_str(seed, origin, diags)?;
            if seed_f < 0.0 || seed_f.fract() != 0.0 {
                diags.push(Diagnostic::error(
                    E_BAD_LFSR,
                    format!("LFSR seed must be a positive integer, got {seed_f}"),
                    origin.clone(),
                ));
                return None;
            }
            let seed_u = seed_f as u64;
            let mut tap_vals = Vec::with_capacity(taps.len());
            for t in taps {
                let tf_val = scope.eval_str(t, origin, diags)?;
                if tf_val < 1.0 || tf_val.fract() != 0.0 {
                    diags.push(Diagnostic::error(
                        E_BAD_LFSR,
                        format!("invalid LFSR tap '{t}'"),
                        origin.clone(),
                    ));
                    return None;
                }
                tap_vals.push(tf_val as u32);
            }
            let rout_v = match rout {
                Some(s) => scope.eval_str(s, origin, diags)?,
                None => 0.0,
            };
            match LfsrWave::new(vlow, vhigh, td, tr, tf, rate, seed_u, tap_vals, rout_v) {
                Ok(w) => Some(Waveform::Lfsr(w)),
                Err(msg) => {
                    diags.push(Diagnostic::error(E_BAD_LFSR, msg, origin.clone()));
                    None
                }
            }
        }
        SourceFnAst::Pat {
            vhi,
            vlo,
            td,
            tr,
            tf,
            tsample,
            data,
            repeat,
            rb,
        } => {
            let vhi = scope.eval_str(vhi, origin, diags)?;
            let vlo = scope.eval_str(vlo, origin, diags)?;
            let td = scope.eval_str(td, origin, diags)?;
            let tr = scope.eval_str(tr, origin, diags)?;
            let tf = scope.eval_str(tf, origin, diags)?;
            let tsample = scope.eval_str(tsample, origin, diags)?;
            let syms = resolve_pat_symbols(data, pat_defs, origin, diags)?;
            let repeat_count = match repeat {
                None => RepeatCount::Times(0),
                Some(s) => {
                    let r = scope.eval_str(s, origin, diags)?;
                    if r < 0.0 {
                        RepeatCount::Infinite
                    } else {
                        RepeatCount::Times(r.round() as u64)
                    }
                }
            };
            let rb_1based = match rb {
                None => 1usize,
                Some(s) => {
                    let r = scope.eval_str(s, origin, diags)?;
                    if r < 1.0 || r.fract() != 0.0 || (r as usize) > syms.len() {
                        diags.push(Diagnostic::error(
                            E_BAD_PAT_RB,
                            format!("PAT RB={r} out of range 1..={}", syms.len()),
                            origin.clone(),
                        ));
                        return None;
                    }
                    r as usize
                }
            };
            match PatWave::new(vhi, vlo, td, tr, tf, tsample, syms, repeat_count, rb_1based) {
                Ok(w) => Some(Waveform::Pat(w)),
                Err(msg) => {
                    diags.push(Diagnostic::error(E_BAD_PAT_RB, msg, origin.clone()));
                    None
                }
            }
        }
    }
}
