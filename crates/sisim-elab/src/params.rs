// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::{HashMap, HashSet};

use sisim_expr::{EvalContext, EvalError, Expr, eval_expr, parse_expr, parse_number};
use sisim_netlist::ParamDef;
use sisim_source::code::{E_EXPR_EVAL, E_EXPR_SYNTAX, E_PARAM_CYCLE, E_UNDEF_PARAM};
use sisim_source::{Diagnostic, Origin};

#[derive(Debug, Clone)]
pub struct UserFunc {
    pub args: Vec<String>,
    pub body: Expr,
}

#[derive(Debug, Default, Clone)]
pub struct ParamScope {
    pub values: HashMap<String, f64>,
    pub strings: HashMap<String, String>,
    pub funcs: HashMap<String, UserFunc>,
}

/// Parse an HSPICE `str('...')` / `str("...")` quoted string parameter literal.
/// Does NOT treat unquoted `str(ParamName)` references or plain `'datar/2'` expressions as literals.
pub fn parse_str_param_literal(raw: &str) -> Option<String> {
    let trimmed = raw.trim();
    if trimmed.len() >= 6 && trimmed[..4].eq_ignore_ascii_case("str(") && trimmed.ends_with(')') {
        let inner = trimmed[4..trimmed.len() - 1].trim();
        if inner.len() >= 2
            && ((inner.starts_with('\'') && inner.ends_with('\''))
                || (inner.starts_with('"') && inner.ends_with('"')))
        {
            return Some(inner[1..inner.len() - 1].to_string());
        }
    }
    None
}

/// Parse an HSPICE `str(ParamName)` unquoted string parameter reference.
pub fn parse_str_param_ref(raw: &str) -> Option<&str> {
    let trimmed = raw.trim();
    if trimmed.len() >= 5 && trimmed[..4].eq_ignore_ascii_case("str(") && trimmed.ends_with(')') {
        let inner = trimmed[4..trimmed.len() - 1].trim();
        if !inner.is_empty() && !inner.starts_with('\'') && !inner.starts_with('"') {
            return Some(inner);
        }
    }
    None
}

impl ParamScope {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn child(&self) -> Self {
        self.clone()
    }

    pub fn insert_val(&mut self, name: &str, value: f64) {
        let lname = name.to_ascii_lowercase();
        self.strings.remove(&lname);
        self.values.insert(lname, value);
    }

    pub fn insert_str(&mut self, name: &str, value: String) {
        let lname = name.to_ascii_lowercase();
        self.values.remove(&lname);
        self.strings.insert(lname, value);
    }

    /// Resolve a parameter value as a string: handles inline `str('...')`, `str(ParamName)`,
    /// bare named string `.PARAM` references, or literal quoted/unquoted tokens.
    pub fn resolve_str(&self, raw: &str) -> String {
        if let Some(s) = parse_str_param_literal(raw) {
            return s;
        }
        if let Some(ident) = parse_str_param_ref(raw) {
            let lname = ident.to_ascii_lowercase();
            if let Some(s) = self.strings.get(&lname) {
                return s.clone();
            }
            return ident.to_string();
        }
        let trimmed = raw.trim();
        if !trimmed.starts_with('\'') && !trimmed.starts_with('"') {
            let lname = trimmed.to_ascii_lowercase();
            if let Some(s) = self.strings.get(&lname) {
                return s.clone();
            }
        }
        trimmed.trim_matches(|c| c == '\'' || c == '"').to_string()
    }

    /// Evaluate a string that is either a bare engineering number or an HSPICE expression.
    pub fn eval_str(&self, raw: &str, origin: &Origin, diags: &mut Vec<Diagnostic>) -> Option<f64> {
        let trimmed = raw.trim();
        let trimmed = trimmed
            .strip_prefix('\'')
            .and_then(|s| s.strip_suffix('\''))
            .unwrap_or(trimmed);
        if let Ok(v) = parse_number(trimmed) {
            return Some(v);
        }
        let expr = match parse_expr(trimmed) {
            Ok(e) => e,
            Err(err) => {
                diags.push(Diagnostic::error(
                    E_EXPR_SYNTAX,
                    format!("cannot parse expression '{trimmed}': {err}"),
                    origin.clone(),
                ));
                return None;
            }
        };
        match eval_expr(&expr, self) {
            Ok(v) => Some(v),
            Err(EvalError::UndefinedIdent(id)) => {
                diags.push(Diagnostic::error(
                    E_UNDEF_PARAM,
                    format!("undefined parameter '{id}' in expression '{trimmed}'"),
                    origin.clone(),
                ));
                None
            }
            Err(err) => {
                diags.push(Diagnostic::error(
                    E_EXPR_EVAL,
                    format!("error evaluating '{trimmed}': {err}"),
                    origin.clone(),
                ));
                None
            }
        }
    }

    /// Resolve a batch of parameter definitions (which may reference each other in any order)
    /// using topological/iterative resolution with cycle detection.
    pub fn define_batch(&mut self, defs: &[(ParamDef, Origin)], diags: &mut Vec<Diagnostic>) {
        let mut pending: Vec<(String, Expr, Origin)> = Vec::new();
        for (def, origin) in defs {
            match def {
                ParamDef::Func { name, args, expr } => match parse_expr(expr) {
                    Ok(parsed) => {
                        self.funcs.insert(
                            name.to_ascii_lowercase(),
                            UserFunc {
                                args: args.clone(),
                                body: parsed,
                            },
                        );
                    }
                    Err(err) => {
                        diags.push(Diagnostic::error(
                            E_EXPR_SYNTAX,
                            format!("bad function '{name}' body '{expr}': {err}"),
                            origin.clone(),
                        ));
                    }
                },
                ParamDef::Var { name, expr } => {
                    let lname = name.to_ascii_lowercase();
                    if let Some(s) = parse_str_param_literal(expr) {
                        self.values.remove(&lname);
                        self.strings.insert(lname, s);
                    } else if let Some(ident) = parse_str_param_ref(expr) {
                        pending.push((
                            lname,
                            Expr::Ident(ident.to_ascii_lowercase()),
                            origin.clone(),
                        ));
                    } else if let Ok(v) = parse_number(expr.trim()) {
                        self.strings.remove(&lname);
                        self.values.insert(lname, v);
                    } else {
                        match parse_expr(expr) {
                            Ok(parsed) => pending.push((lname, parsed, origin.clone())),
                            Err(err) => {
                                diags.push(Diagnostic::error(
                                    E_EXPR_SYNTAX,
                                    format!("bad .PARAM '{name}={expr}': {err}"),
                                    origin.clone(),
                                ));
                            }
                        }
                    }
                }
            }
        }

        // Fixed-point resolution (handles both numeric expressions and string param aliases)
        let mut made_progress = true;
        while made_progress && !pending.is_empty() {
            made_progress = false;
            let mut next_pending = Vec::new();
            for (name, expr, origin) in pending {
                if let Expr::Ident(ref other) = expr
                    && !self.values.contains_key(other)
                    && let Some(s) = self.strings.get(other).cloned()
                {
                    self.values.remove(&name);
                    self.strings.insert(name, s);
                    made_progress = true;
                    continue;
                }
                match eval_expr(&expr, self) {
                    Ok(v) => {
                        self.strings.remove(&name);
                        self.values.insert(name, v);
                        made_progress = true;
                    }
                    Err(EvalError::UndefinedIdent(_)) => {
                        next_pending.push((name, expr, origin));
                    }
                    Err(err) => {
                        diags.push(Diagnostic::error(
                            E_EXPR_EVAL,
                            format!("error evaluating .PARAM '{name}': {err}"),
                            origin,
                        ));
                    }
                }
            }
            pending = next_pending;
        }

        // Remaining unresolved parameters are either cyclic or reference undefined names
        let pending_names: HashSet<&str> = pending.iter().map(|(n, _, _)| n.as_str()).collect();
        for (name, expr, origin) in &pending {
            let mut deps = HashSet::new();
            collect_idents(expr, &mut deps);
            if deps.iter().any(|d| pending_names.contains(d.as_str())) {
                diags.push(Diagnostic::error(
                    E_PARAM_CYCLE,
                    format!("cyclic dependency involving parameter '{name}'"),
                    origin.clone(),
                ));
            } else {
                let missing = deps
                    .into_iter()
                    .find(|d| {
                        !self.values.contains_key(d)
                            && !self.strings.contains_key(d)
                            && d != "pi"
                            && d != "e"
                    })
                    .unwrap_or_else(|| "?".to_string());
                diags.push(Diagnostic::error(
                    E_UNDEF_PARAM,
                    format!("undefined parameter '{missing}' referenced by '{name}'"),
                    origin.clone(),
                ));
            }
        }
    }
}

fn collect_idents(expr: &Expr, out: &mut HashSet<String>) {
    match expr {
        Expr::Number(_) => {}
        Expr::Ident(s) => {
            out.insert(s.clone());
        }
        Expr::Unary { expr, .. } => collect_idents(expr, out),
        Expr::Binary { lhs, rhs, .. } => {
            collect_idents(lhs, out);
            collect_idents(rhs, out);
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
        } => {
            collect_idents(cond, out);
            collect_idents(then_expr, out);
            collect_idents(else_expr, out);
        }
        Expr::Call { args, .. } => {
            for a in args {
                collect_idents(a, out);
            }
        }
    }
}

impl EvalContext for ParamScope {
    fn get_var(&self, name_lower: &str) -> Option<f64> {
        self.values.get(name_lower).copied()
    }

    fn call_user_fn(&self, name_lower: &str, args: &[f64]) -> Option<Result<f64, EvalError>> {
        let func = self.funcs.get(name_lower)?;
        if func.args.len() != args.len() {
            return Some(Err(EvalError::ArityMismatch {
                name: name_lower.to_string(),
                expected: func.args.len(),
                got: args.len(),
            }));
        }
        let mut local = self.clone();
        for (p, &v) in func.args.iter().zip(args.iter()) {
            local.values.insert(p.clone(), v);
        }
        Some(eval_expr(&func.body, &local))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn string_params_and_numeric_override() {
        let mut scope = ParamScope::new();
        let mut diags = Vec::new();
        let origin = Origin::synthetic();
        let defs = vec![
            (
                ParamDef::Var {
                    name: "SoC_IBIS_FILE".into(),
                    expr: "str('ibis/d1b_lp5x_mobile_r6.ibs')".into(),
                },
                origin.clone(),
            ),
            (
                ParamDef::Var {
                    name: "ALIAS_FILE".into(),
                    expr: "SoC_IBIS_FILE".into(),
                },
                origin.clone(),
            ),
            (
                ParamDef::Var {
                    name: "IBIS_CORNER".into(),
                    expr: "-1".into(),
                },
                origin.clone(),
            ),
            (
                ParamDef::Var {
                    name: "datar".into(),
                    expr: "8.533G".into(),
                },
                origin.clone(),
            ),
            (
                ParamDef::Var {
                    name: "ui".into(),
                    expr: "'1/datar'".into(),
                },
                origin.clone(),
            ),
        ];
        scope.define_batch(&defs, &mut diags);
        assert!(diags.is_empty(), "diags: {diags:?}");
        assert_eq!(
            scope.resolve_str("SoC_IBIS_FILE"),
            "ibis/d1b_lp5x_mobile_r6.ibs"
        );
        assert_eq!(
            scope.resolve_str("str(SoC_IBIS_FILE)"),
            "ibis/d1b_lp5x_mobile_r6.ibs"
        );
        assert_eq!(
            scope.resolve_str("ALIAS_FILE"),
            "ibis/d1b_lp5x_mobile_r6.ibs"
        );
        assert_eq!(
            scope.eval_str("IBIS_CORNER", &origin, &mut diags),
            Some(-1.0)
        );
        assert!((scope.eval_str("ui", &origin, &mut diags).unwrap() - 1.0 / 8.533e9).abs() < 1e-22);
    }
}
