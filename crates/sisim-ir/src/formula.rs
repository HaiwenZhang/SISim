// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use crate::NodeId;
use sisim_expr::{EvalContext, Expr, eval_expr};

#[derive(Clone, Debug)]
pub enum Input {
    Voltage(NodeId, NodeId),
    Current(String),
    Axis,
}

#[derive(Clone, Debug)]
pub struct Formula {
    pub expr: Expr,
    pub inputs: Vec<Input>,
}

struct Context<'a>(&'a [f64]);
impl EvalContext for Context<'_> {
    fn get_var(&self, name: &str) -> Option<f64> {
        self.0
            .get(name.strip_prefix("__signal")?.parse::<usize>().ok()?)
            .copied()
    }
}

impl Formula {
    pub fn evaluate(&self, x: &[f64]) -> f64 {
        eval_expr(&self.expr, &Context(x)).unwrap_or(f64::NAN)
    }
    pub fn sample(
        &self,
        axis: f64,
        v: impl Fn(NodeId, NodeId) -> f64,
        i: impl Fn(&str) -> f64,
    ) -> Vec<f64> {
        self.inputs
            .iter()
            .map(|input| match input {
                Input::Voltage(a, b) => v(*a, *b),
                Input::Current(name) => i(name),
                Input::Axis => axis,
            })
            .collect()
    }
}
