// SPDX-License-Identifier: Apache-2.0 AND BSD-3-Clause
// Copyright 2026 The SISim Authors (modifications, Apache-2.0)
//
// Derived from ngspice-47 src/spicelib/devices/tra/traload.c
// Copyright 1985 - 2018, Regents of the University of California and others.
// Licensed under the BSD-3-Clause license; see licenses/ngspice-BSD-3-Clause.txt

use sisim_ir::NodeId;
use sisim_linalg::TripletBuilder;

/// Ideal lossless transmission line (`T` element) using Branin's method of characteristics
/// with rollback-safe delay history interpolation.
#[derive(Debug, Clone)]
pub struct IdealTLineRuntime {
    pub n1_pos: NodeId,
    pub n1_neg: NodeId,
    pub n2_pos: NodeId,
    pub n2_neg: NodeId,
    pub z0: f64,
    pub td: f64,
    /// Branch current entering port 1 (`n1_pos` -> `n1_neg`).
    pub br1: usize,
    /// Branch current entering port 2 (`n2_pos` -> `n2_neg`).
    pub br2: usize,
    /// Committed history of `(time, e1_sent, e2_sent)` where:
    /// - `e1_sent(t) = V2(t) + Z0 * I2(t)` (travels from port 2 to port 1, arriving at `t + td`)
    /// - `e2_sent(t) = V1(t) + Z0 * I1(t)` (travels from port 1 to port 2, arriving at `t + td`)
    history: Vec<(f64, f64, f64)>,
}

impl IdealTLineRuntime {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        n1_pos: NodeId,
        n1_neg: NodeId,
        n2_pos: NodeId,
        n2_neg: NodeId,
        z0: f64,
        td: f64,
        br1: usize,
        br2: usize,
    ) -> Self {
        Self {
            n1_pos,
            n1_neg,
            n2_pos,
            n2_neg,
            z0,
            td,
            br1,
            br2,
            history: Vec::new(),
        }
    }

    #[inline]
    fn node_v(sol: &[f64], nid: NodeId) -> f64 {
        if nid.is_ground() {
            0.0
        } else {
            sol[nid.index() - 1]
        }
    }

    fn stamp_port_kcl(&self, tb: &mut TripletBuilder<f64>) {
        if !self.n1_pos.is_ground() {
            tb.add(self.n1_pos.index() - 1, self.br1, 1.0);
        }
        if !self.n1_neg.is_ground() {
            tb.add(self.n1_neg.index() - 1, self.br1, -1.0);
        }
        if !self.n2_pos.is_ground() {
            tb.add(self.n2_pos.index() - 1, self.br2, 1.0);
        }
        if !self.n2_neg.is_ground() {
            tb.add(self.n2_neg.index() - 1, self.br2, -1.0);
        }
    }

    /// DC operating point: lossless transmission line is an ideal short (`V1 = V2`, `I1 + I2 = 0`).
    pub fn stamp_dc(&self, tb: &mut TripletBuilder<f64>) {
        self.stamp_port_kcl(tb);
        // Row br1: (V1+ - V1-) - (V2+ - V2-) = 0
        if !self.n1_pos.is_ground() {
            tb.add(self.br1, self.n1_pos.index() - 1, 1.0);
        }
        if !self.n1_neg.is_ground() {
            tb.add(self.br1, self.n1_neg.index() - 1, -1.0);
        }
        if !self.n2_pos.is_ground() {
            tb.add(self.br1, self.n2_pos.index() - 1, -1.0);
        }
        if !self.n2_neg.is_ground() {
            tb.add(self.br1, self.n2_neg.index() - 1, 1.0);
        }
        // Row br2: I1 + I2 = 0
        tb.add(self.br2, self.br1, 1.0);
        tb.add(self.br2, self.br2, 1.0);
    }

    pub fn init_from_dc(&mut self, sol: &[f64]) {
        let v1 = Self::node_v(sol, self.n1_pos) - Self::node_v(sol, self.n1_neg);
        let v2 = Self::node_v(sol, self.n2_pos) - Self::node_v(sol, self.n2_neg);
        let i1 = sol[self.br1];
        let i2 = sol[self.br2];
        let e1 = v2 + self.z0 * i2;
        let e2 = v1 + self.z0 * i1;
        self.history.clear();
        self.history.push((0.0, e1, e2));
    }

    fn interp_history(&self, tau: f64) -> (f64, f64) {
        if self.history.is_empty() {
            return (0.0, 0.0);
        }
        if tau <= self.history[0].0 {
            return (self.history[0].1, self.history[0].2);
        }
        let last = *self.history.last().unwrap();
        if tau >= last.0 {
            return (last.1, last.2);
        }
        let idx = self.history.partition_point(|&(t, _, _)| t < tau);
        if idx == 0 {
            return (self.history[0].1, self.history[0].2);
        }
        let (t0, e1_0, e2_0) = self.history[idx - 1];
        let (t1, e1_1, e2_1) = self.history[idx];
        let dt = t1 - t0;
        if dt <= 0.0 {
            return (e1_1, e2_1);
        }
        let a = (tau - t0) / dt;
        (e1_0 + a * (e1_1 - e1_0), e2_0 + a * (e2_1 - e2_0))
    }

    /// Transient stamp at time `t_next`:
    ///   Port 1: `(V1+ - V1-) - Z0 * I1 = e1(t_next - td)`
    ///   Port 2: `(V2+ - V2-) - Z0 * I2 = e2(t_next - td)`
    pub fn stamp_tran(&self, t_next: f64, tb: &mut TripletBuilder<f64>, rhs: &mut [f64]) {
        self.stamp_port_kcl(tb);
        let (e1, e2) = self.interp_history(t_next - self.td);

        // Row br1: V1 - Z0 * I1 = e1
        if !self.n1_pos.is_ground() {
            tb.add(self.br1, self.n1_pos.index() - 1, 1.0);
        }
        if !self.n1_neg.is_ground() {
            tb.add(self.br1, self.n1_neg.index() - 1, -1.0);
        }
        tb.add(self.br1, self.br1, -self.z0);
        rhs[self.br1] += e1;

        // Row br2: V2 - Z0 * I2 = e2
        if !self.n2_pos.is_ground() {
            tb.add(self.br2, self.n2_pos.index() - 1, 1.0);
        }
        if !self.n2_neg.is_ground() {
            tb.add(self.br2, self.n2_neg.index() - 1, -1.0);
        }
        tb.add(self.br2, self.br2, -self.z0);
        rhs[self.br2] += e2;
    }

    pub fn accept_step(&mut self, t: f64, sol: &[f64]) {
        let v1 = Self::node_v(sol, self.n1_pos) - Self::node_v(sol, self.n1_neg);
        let v2 = Self::node_v(sol, self.n2_pos) - Self::node_v(sol, self.n2_neg);
        let i1 = sol[self.br1];
        let i2 = sol[self.br2];
        let e1 = v2 + self.z0 * i2;
        let e2 = v1 + self.z0 * i1;
        self.history.push((t, e1, e2));

        // Trim obsolete history older than `t - 2 * td` (keeping 2 points before `t - td`)
        if self.history.len() > 256 {
            let cutoff = t - 2.0 * self.td;
            let keep_from = self
                .history
                .partition_point(|&(ht, _, _)| ht < cutoff)
                .saturating_sub(2);
            if keep_from > 128 {
                self.history.drain(0..keep_from);
            }
        }
    }
}
