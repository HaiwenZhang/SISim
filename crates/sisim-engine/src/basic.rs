// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use crate::circuit::{EngineCircuit, StepMethod};
use sisim_ir::{BasicModel, NodeId, NonlinearDevice};
use sisim_linalg::{Scalar, TripletBuilder};

pub(crate) struct Runtime {
    device: NonlinearDevice,
    on: bool,
    gmin: f64,
    q: [f64; 4],
    prev: [f64; 4],
    dq: [f64; 4],
}

/// Terminal currents and their voltage derivatives in netlist pin order.
pub(crate) struct Linearization {
    pub pins: [NodeId; 4],
    pub current: [f64; 4],
    pub jac: [[f64; 4]; 4],
}

impl Linearization {
    fn branch(&mut self, a: usize, b: usize, i: f64, gradient: [f64; 4]) {
        self.current[a] += i;
        self.current[b] -= i;
        for (k, g) in gradient.into_iter().enumerate() {
            self.jac[a][k] += g;
            self.jac[b][k] -= g;
        }
    }

    pub fn matrix<T: Scalar>(&self, tb: &mut TripletBuilder<T>) {
        for (i, a) in self.pins.iter().enumerate() {
            if a.is_ground() {
                continue;
            }
            for (j, b) in self.pins.iter().enumerate() {
                if !b.is_ground() {
                    tb.add(a.index() - 1, b.index() - 1, T::from_f64(self.jac[i][j]));
                }
            }
        }
    }
}

// Shockley law with a tangent continuation for extreme Newton trial voltages.
fn junction(v: f64, is: f64, nvt: f64) -> (f64, f64) {
    let x = v / nvt;
    let z = x.min(80.);
    let slope = is * z.exp() / nvt;
    (is * z.exp_m1() + slope * ((x - z) * nvt), slope)
}

impl Runtime {
    pub fn new(device: NonlinearDevice, gmin: f64) -> Self {
        let on = matches!(device.model, BasicModel::Switch { initial: true, .. });
        Self {
            device,
            on,
            gmin,
            q: [0.; 4],
            prev: [0.; 4],
            dq: [0.; 4],
        }
    }

    fn state(&self, v: [f64; 4]) -> bool {
        let BasicModel::Switch { vt, vh, .. } = self.device.model else {
            return false;
        };
        let control = v[2] - v[3];
        if control > vt + vh {
            true
        } else if control < vt - vh {
            false
        } else {
            self.on
        }
    }

    fn volts(&self, sol: &[f64]) -> [f64; 4] {
        self.device.pins.map(|n| EngineCircuit::node_v(sol, n))
    }

    // Rejected transient steps and intermediate Newton iterates must not change hysteresis.
    pub fn accept(&mut self, sol: &[f64]) {
        if matches!(self.device.model, BasicModel::Switch { .. }) {
            self.on = self.state(self.volts(sol));
        }
    }

    pub fn linearize(&self, sol: &[f64]) -> Linearization {
        let v = self.volts(sol);
        let mut lin = Linearization {
            pins: self.device.pins,
            current: [0.; 4],
            jac: [[0.; 4]; 4],
        };
        match self.device.model {
            BasicModel::Diode {
                saturation,
                emission_voltage,
                bv,
                ibv,
                ..
            } => {
                let vd = v[0] - v[1];
                let (mut i, mut g) = junction(vd, saturation, emission_voltage);
                if bv.is_finite() {
                    let (rev, gr) = junction(-vd - bv, ibv, emission_voltage);
                    i -= rev + ibv;
                    g += gr;
                }
                let g = g + self.gmin;
                lin.branch(0, 1, i + self.gmin * vd, [g, -g, 0., 0.]);
            }
            BasicModel::Switch {
                ron,
                roff,
                smooth,
                vt,
                vh,
                ..
            } => {
                let (g, dg) = if smooth > 0. {
                    let x = ((v[2] - v[3] - vt + if self.on { vh } else { -vh }) / smooth).tanh();
                    let half = (ron.recip() - roff.recip()) * 0.5;
                    (roff.recip() + half * (1. + x), half * (1. - x * x) / smooth)
                } else {
                    (if self.state(v) { ron } else { roff }.recip(), 0.)
                };
                let dv = v[0] - v[1];
                lin.branch(0, 1, g * dv, [g, -g, dg * dv, -dg * dv]);
            }
            BasicModel::Mos {
                polarity: p,
                beta,
                threshold,
                lambda,
                gamma,
                phi,
                body_is,
                thermal,
                ..
            } => {
                for k in [0, 2] {
                    let (i, g) = junction(p * (v[3] - v[k]), body_is, thermal);
                    let mut grad = [0.; 4];
                    grad[3] = g;
                    grad[k] = -g;
                    lin.branch(3, k, p * i, grad);
                }
                // Normalize PMOS polarity and interchange source/drain under reverse bias.
                let (d, s) = if p * (v[0] - v[2]) >= 0. {
                    (0, 2)
                } else {
                    (2, 0)
                };
                let ds = p * (v[d] - v[s]);
                let body = phi + p * (v[s] - v[3]);
                let root = body.max(1e-12).sqrt();
                let over = (p * (v[1] - v[s]) - threshold - gamma * (root - phi.sqrt())).max(0.);
                let channel = ds.min(over);
                let base = beta * channel * (over - 0.5 * channel);
                let factor = 1. + lambda * ds;
                let gm = beta * channel * factor;
                let gb = if body > 1e-12 {
                    gm * gamma / (2. * root)
                } else {
                    0.
                };
                let gd = beta * (over - channel) * factor + base * lambda + self.gmin;
                let mut grad = [0., gm, 0., gb];
                grad[d] = gd;
                grad[s] = -gd - gm - gb;
                lin.branch(d, s, p * (base * factor + self.gmin * ds), grad);
            }
            BasicModel::Bjt {
                polarity: p,
                saturation,
                vf,
                vr,
                bf,
                br,
                inv_vaf,
                ..
            } => {
                let be = p * (v[1] - v[2]);
                let bc = p * (v[1] - v[0]);
                let (f, gf) = junction(be, saturation, vf);
                let (r, gr) = junction(bc, saturation, vr);
                let early = 1. - bc * inv_vaf;
                let gce = gr * early + (f - r) * inv_vaf;
                let gm = gf * early;
                lin.branch(0, 2, p * (f - r) * early, [gce, gm - gce, -gm, 0.]);
                let ge = gf / bf + self.gmin;
                let gc = gr / br + self.gmin;
                lin.branch(1, 2, p * (f / bf + be * self.gmin), [0., ge, -ge, 0.]);
                lin.branch(1, 0, p * (r / br + bc * self.gmin), [-gc, gc, 0., 0.]);
            }
        }
        lin
    }

    pub fn crossing(&self, old: &[f64], new: &[f64]) -> Option<f64> {
        let BasicModel::Switch {
            vt, vh, smooth: 0., ..
        } = self.device.model
        else {
            return None;
        };
        let a = self.volts(old);
        let b = self.volts(new);
        if self.state(b) == self.on {
            return None;
        }
        let start = a[2] - a[3];
        let target = vt + if self.on { -vh } else { vh };
        let frac = (target - start) / (b[2] - b[3] - start);
        (frac > 1e-7 && frac < 0.9999999).then_some(frac)
    }

    // Terminal charge and capacitance matrix, with equal and opposite branch charges.
    pub fn charge(&self, sol: &[f64]) -> Linearization {
        let v = self.volts(sol);
        let mut lin = Linearization {
            pins: self.device.pins,
            current: [0.; 4],
            jac: [[0.; 4]; 4],
        };
        let mut pair = |a: usize, b: usize, c: f64, extra: f64, slope: f64| {
            let mut g = [0.; 4];
            g[a] = c + slope;
            g[b] = -g[a];
            lin.branch(a, b, c * (v[a] - v[b]) + extra, g);
        };
        match self.device.model {
            BasicModel::Diode {
                saturation,
                emission_voltage,
                cjo,
                tt,
                ..
            } => {
                let (i, g) = junction(v[0] - v[1], saturation, emission_voltage);
                pair(0, 1, cjo, tt * i, tt * g);
            }
            BasicModel::Bjt {
                polarity: p,
                saturation,
                vf,
                cje,
                cjc,
                tf,
                ..
            } => {
                let (i, g) = junction(p * (v[1] - v[2]), saturation, vf);
                pair(1, 2, cje, p * tf * i, tf * g);
                pair(1, 0, cjc, 0., 0.);
            }
            BasicModel::Mos { cgs, cgd, .. } => {
                pair(1, 2, cgs, 0., 0.);
                pair(1, 0, cgd, 0., 0.);
            }
            BasicModel::Switch { .. } => {}
        }
        lin
    }

    pub fn init(&mut self, sol: &[f64]) {
        self.q = self.charge(sol).current;
        self.prev = self.q;
        self.dq = [0.; 4];
        self.accept(sol);
    }
    pub fn commit(&mut self, sol: &[f64], method: StepMethod) {
        let q = self.charge(sol).current;
        for (i, value) in q.iter().enumerate() {
            let (a, b) = method.deriv_coeffs(self.q[i], self.prev[i], self.dq[i]);
            self.dq[i] = a * value + b;
        }
        self.prev = self.q;
        self.q = q;
        self.accept(sol);
    }
    pub fn sample(&self, sol: &[f64]) -> Linearization {
        let mut lin = self.linearize(sol);
        for (i, d) in lin.current.iter_mut().zip(self.dq) {
            *i += d;
        }
        lin
    }

    pub fn stamp(
        &self,
        sol: &[f64],
        tb: &mut TripletBuilder<f64>,
        rhs: &mut [f64],
        method: Option<StepMethod>,
    ) {
        let mut lin = self.linearize(sol);
        if let Some(method) = method {
            let q = self.charge(sol);
            for i in 0..4 {
                let (a, b) = method.deriv_coeffs(self.q[i], self.prev[i], self.dq[i]);
                lin.current[i] += a * q.current[i] + b;
                for j in 0..4 {
                    lin.jac[i][j] += a * q.jac[i][j];
                }
            }
        }
        lin.matrix(tb);
        let v = self.volts(sol);
        for (i, pin) in lin.pins.iter().enumerate() {
            if !pin.is_ground() {
                let offset =
                    lin.jac[i].iter().zip(v).map(|(g, v)| g * v).sum::<f64>() - lin.current[i];
                rhs[pin.index() - 1] += offset;
            }
        }
    }

    // A small voltage update can still leave a large current residual at a
    // junction or near a rail. Compare the Newton prediction with the device law.
    pub fn converged(&self, old: &[f64], new: &[f64], reltol: f64, abstol: f64) -> bool {
        let a = self.linearize(old);
        let b = self.linearize(new);
        let u = self.volts(old);
        let v = self.volts(new);
        (0..4).all(|i| {
            let predicted = a.current[i] + (0..4).map(|j| a.jac[i][j] * (v[j] - u[j])).sum::<f64>();
            let actual = b.current[i];
            (actual - predicted).abs() <= abstol + reltol * actual.abs().max(predicted.abs())
        })
    }

    pub fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
        let (p, pairs): (f64, &[(usize, usize)]) = match self.device.model {
            BasicModel::Diode { .. } => (1., &[(0, 1)]),
            BasicModel::Mos { polarity, .. } => (polarity, &[(3, 0), (3, 2)]),
            BasicModel::Bjt { polarity, .. } => (polarity, &[(1, 2), (1, 0)]),
            _ => return 1.,
        };
        let a = self.volts(old);
        let b = self.volts(new);
        let mut limit = 1.0_f64;
        if let BasicModel::Diode { bv, .. } = self.device.model {
            let start = a[1] - a[0];
            let end = b[1] - b[0];
            if end > bv && end > start + 0.1 {
                limit = limit.min((bv - start).max(0.1) / (end - start));
            }
        }
        for &(i, j) in pairs {
            let v0 = p * (a[i] - a[j]);
            let v1 = p * (b[i] - b[j]);
            if v1 > 0.65 && v1 > v0 + 0.15 {
                limit = limit.min((0.65 - v0).max(0.15) / (v1 - v0));
            }
        }
        limit.min(1.)
    }
}
