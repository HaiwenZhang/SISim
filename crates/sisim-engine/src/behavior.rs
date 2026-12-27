// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors
use crate::circuit::EngineCircuit;
use sisim_ir::{Formula, Input, NodeId};
use sisim_linalg::{Scalar, TripletBuilder};
use std::collections::HashMap;

pub(crate) struct Source {
    pub pos: NodeId,
    pub neg: NodeId,
    pub branch: usize,
    pub voltage: bool,
    pub formula: Formula,
}

impl Source {
    pub fn linearize(
        &self,
        sol: &[f64],
        time: f64,
        branches: &HashMap<String, usize>,
    ) -> (Vec<f64>, f64) {
        let mut x = self.formula.sample(
            time,
            |a, b| EngineCircuit::node_v(sol, a) - EngineCircuit::node_v(sol, b),
            |name| sol[branches[name]],
        );
        let value = self.formula.evaluate(&x);
        let mut offset = value;
        let mut slopes = vec![0.; x.len()];
        for (i, input) in self.formula.inputs.iter().enumerate() {
            if matches!(input, Input::Axis) {
                continue;
            }
            let old = x[i];
            let h = 1e-6 * old.abs().max(1e-3);
            x[i] = old + h;
            let upper = self.formula.evaluate(&x);
            x[i] = old - h;
            let lower = self.formula.evaluate(&x);
            x[i] = old;
            let g = if lower.is_finite() && upper.is_finite() {
                (upper - lower) / (2. * h)
            } else if upper.is_finite() {
                (upper - value) / h
            } else {
                (value - lower) / h
            };
            offset -= g * old;
            slopes[i] = g;
        }
        (slopes, offset)
    }

    pub fn stamp<T: Scalar>(
        &self,
        branch: usize,
        slopes: &[f64],
        branches: &HashMap<String, usize>,
        tb: &mut TripletBuilder<T>,
    ) {
        for (n, sign) in [(self.pos, 1.), (self.neg, -1.)] {
            if !n.is_ground() {
                tb.add(n.index() - 1, branch, T::from_f64(sign));
                if self.voltage {
                    tb.add(branch, n.index() - 1, T::from_f64(sign));
                }
            }
        }
        if !self.voltage {
            tb.add(branch, branch, T::ONE);
        }
        for (input, &g) in self.formula.inputs.iter().zip(slopes) {
            match input {
                Input::Voltage(a, b) => {
                    if !a.is_ground() {
                        tb.add(branch, a.index() - 1, T::from_f64(-g));
                    }
                    if !b.is_ground() {
                        tb.add(branch, b.index() - 1, T::from_f64(g));
                    }
                }
                Input::Current(name) => tb.add(branch, branches[name], T::from_f64(-g)),
                Input::Axis => {}
            }
        }
    }
}
