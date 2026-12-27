// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::HashMap;

use thiserror::Error;

use crate::ast::{BinOp, Expr, UnaryOp};

#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum EvalError {
    #[error("undefined parameter '{0}'")]
    UndefinedIdent(String),
    #[error("unknown function '{0}'")]
    UnknownFunction(String),
    #[error("wrong argument count for '{name}': expected {expected}, got {got}")]
    ArityMismatch {
        name: String,
        expected: usize,
        got: usize,
    },
    #[error("division by zero")]
    DivByZero,
    #[error("non-finite expression result")]
    NonFinite,
}

pub trait EvalContext {
    fn get_var(&self, name_lower: &str) -> Option<f64>;
    fn call_user_fn(&self, _name_lower: &str, _args: &[f64]) -> Option<Result<f64, EvalError>> {
        None
    }
}

#[derive(Debug, Default, Clone)]
pub struct MapContext {
    pub vars: HashMap<String, f64>,
}

impl MapContext {
    pub fn insert(&mut self, name: impl Into<String>, value: f64) {
        self.vars.insert(name.into().to_ascii_lowercase(), value);
    }
}

impl EvalContext for MapContext {
    fn get_var(&self, name_lower: &str) -> Option<f64> {
        self.vars.get(name_lower).copied()
    }
}

fn check_arity(name: &str, args: &[f64], expected: usize) -> Result<(), EvalError> {
    if args.len() != expected {
        Err(EvalError::ArityMismatch {
            name: name.to_string(),
            expected,
            got: args.len(),
        })
    } else {
        Ok(())
    }
}

pub fn eval_expr(expr: &Expr, ctx: &dyn EvalContext) -> Result<f64, EvalError> {
    let val = match expr {
        Expr::Number(v) => *v,
        Expr::Ident(name) => {
            if let Some(v) = ctx.get_var(name) {
                v
            } else {
                match name.as_str() {
                    "pi" => std::f64::consts::PI,
                    "e" => std::f64::consts::E,
                    _ => return Err(EvalError::UndefinedIdent(name.clone())),
                }
            }
        }
        Expr::Unary { op, expr } => {
            let v = eval_expr(expr, ctx)?;
            match op {
                UnaryOp::Pos => v,
                UnaryOp::Neg => -v,
                UnaryOp::Not => {
                    if v == 0.0 {
                        1.0
                    } else {
                        0.0
                    }
                }
            }
        }
        Expr::Binary { op, lhs, rhs } => {
            let a = eval_expr(lhs, ctx)?;
            let b = eval_expr(rhs, ctx)?;
            match op {
                BinOp::Add => a + b,
                BinOp::Sub => a - b,
                BinOp::Mul => a * b,
                BinOp::Div => {
                    if b == 0.0 {
                        return Err(EvalError::DivByZero);
                    }
                    a / b
                }
                BinOp::Pow => a.powf(b),
                BinOp::Eq => f64::from(u8::from((a - b).abs() == 0.0)),
                BinOp::Ne => f64::from(u8::from((a - b).abs() != 0.0)),
                BinOp::Lt => f64::from(u8::from(a < b)),
                BinOp::Le => f64::from(u8::from(a <= b)),
                BinOp::Gt => f64::from(u8::from(a > b)),
                BinOp::Ge => f64::from(u8::from(a >= b)),
                BinOp::And => f64::from(u8::from(a != 0.0 && b != 0.0)),
                BinOp::Or => f64::from(u8::from(a != 0.0 || b != 0.0)),
            }
        }
        Expr::Ternary {
            cond,
            then_expr,
            else_expr,
        } => {
            if eval_expr(cond, ctx)? != 0.0 {
                eval_expr(then_expr, ctx)?
            } else {
                eval_expr(else_expr, ctx)?
            }
        }
        Expr::Call { name, args } => {
            let mut vals = Vec::with_capacity(args.len());
            for arg in args {
                vals.push(eval_expr(arg, ctx)?);
            }
            if let Some(res) = ctx.call_user_fn(name, &vals) {
                res?
            } else {
                eval_builtin(name, &vals)?
            }
        }
    };

    if !val.is_finite() {
        return Err(EvalError::NonFinite);
    }
    Ok(val)
}

pub fn eval_builtin(name: &str, args: &[f64]) -> Result<f64, EvalError> {
    match name {
        "limit" | "clamp" => {
            check_arity(name, args, 3)?;
            Ok(args[0].max(args[1]).min(args[2]))
        }
        "if" => {
            check_arity(name, args, 3)?;
            Ok(if args[0] != 0. { args[1] } else { args[2] })
        }
        "table" => {
            if args.len() < 5 || args.len().is_multiple_of(2) {
                return Err(EvalError::ArityMismatch {
                    name: name.into(),
                    expected: 5,
                    got: args.len(),
                });
            }
            let x = args[0];
            let points = args[1..].as_chunks::<2>().0;
            if points.windows(2).any(|w| w[0][0] >= w[1][0]) {
                return Err(EvalError::NonFinite);
            }
            let i = points.partition_point(|p| p[0] < x);
            if i == 0 {
                return Ok(points[0][1]);
            }
            if i == points.len() {
                return Ok(points[i - 1][1]);
            }
            let [a, b] = points[i - 1];
            let [c, d] = points[i];
            Ok(b + (d - b) * (x - a) / (c - a))
        }
        "sin" => {
            check_arity(name, args, 1)?;
            Ok(args[0].sin())
        }
        "cos" => {
            check_arity(name, args, 1)?;
            Ok(args[0].cos())
        }
        "tan" => {
            check_arity(name, args, 1)?;
            Ok(args[0].tan())
        }
        "asin" => {
            check_arity(name, args, 1)?;
            Ok(args[0].asin())
        }
        "acos" => {
            check_arity(name, args, 1)?;
            Ok(args[0].acos())
        }
        "atan" => {
            check_arity(name, args, 1)?;
            Ok(args[0].atan())
        }
        "sinh" => {
            check_arity(name, args, 1)?;
            Ok(args[0].sinh())
        }
        "cosh" => {
            check_arity(name, args, 1)?;
            Ok(args[0].cosh())
        }
        "tanh" => {
            check_arity(name, args, 1)?;
            Ok(args[0].tanh())
        }
        "exp" => {
            check_arity(name, args, 1)?;
            Ok(args[0].exp())
        }
        "log" | "ln" => {
            check_arity(name, args, 1)?;
            Ok(args[0].ln())
        }
        "log10" => {
            check_arity(name, args, 1)?;
            Ok(args[0].log10())
        }
        "sqrt" => {
            check_arity(name, args, 1)?;
            Ok(args[0].sqrt())
        }
        "abs" => {
            check_arity(name, args, 1)?;
            Ok(args[0].abs())
        }
        "int" => {
            check_arity(name, args, 1)?;
            Ok(args[0].trunc())
        }
        "floor" => {
            check_arity(name, args, 1)?;
            Ok(args[0].floor())
        }
        "ceil" => {
            check_arity(name, args, 1)?;
            Ok(args[0].ceil())
        }
        "nint" | "round" => {
            check_arity(name, args, 1)?;
            Ok(args[0].round())
        }
        "sgn" | "sign" => {
            if args.len() == 1 {
                Ok(if args[0] > 0.0 {
                    1.0
                } else if args[0] < 0.0 {
                    -1.0
                } else {
                    0.0
                })
            } else if args.len() == 2 {
                Ok(args[0].abs().copysign(args[1]))
            } else {
                Err(EvalError::ArityMismatch {
                    name: name.to_string(),
                    expected: 1,
                    got: args.len(),
                })
            }
        }
        "pow" => {
            check_arity(name, args, 2)?;
            Ok(args[0].powf(args[1]))
        }
        "pwr" => {
            check_arity(name, args, 2)?;
            Ok(args[0].abs().powf(args[1]))
        }
        "min" => {
            if args.is_empty() {
                return Err(EvalError::ArityMismatch {
                    name: name.to_string(),
                    expected: 2,
                    got: 0,
                });
            }
            Ok(args.iter().copied().fold(f64::INFINITY, f64::min))
        }
        "max" => {
            if args.is_empty() {
                return Err(EvalError::ArityMismatch {
                    name: name.to_string(),
                    expected: 2,
                    got: 0,
                });
            }
            Ok(args.iter().copied().fold(f64::NEG_INFINITY, f64::max))
        }
        _ => Err(EvalError::UnknownFunction(name.to_string())),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parser::parse_expr;

    #[test]
    fn expr_eval_works() {
        let mut ctx = MapContext::default();
        ctx.insert("_bps", 6.4e9);
        let e = parse_expr("'1 / _BPS'").unwrap();
        let v = eval_expr(&e, &ctx).unwrap();
        assert!((v - 1.0 / 6.4e9).abs() < 1e-22);

        let e2 = parse_expr("{sqrt(4) + 2**3 * 10m}").unwrap();
        let v2 = eval_expr(&e2, &ctx).unwrap();
        assert!((v2 - 2.08).abs() < 1e-12);

        let e3 = parse_expr("1 > 0 ? 10 : 20").unwrap();
        assert_eq!(eval_expr(&e3, &ctx).unwrap(), 10.0);
    }
}
