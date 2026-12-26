// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::HashMap;

use rayon::prelude::*;
use sisim_ir::{FosterTerm, NodeId};
use sisim_linalg::{Complex64, Scalar, TripletBuilder};

use crate::parallel::par_enabled;

/// Compute exact piecewise-linear recursive-convolution coefficients `(alpha, beta, gamma)`
/// for ODE `dx/dt = p * x + u(t)` over step `h > 0`:
///   `x(t+h) = alpha * x(t) + beta * u(t) + gamma * u(t+h)`.
/// Uses Taylor expansion for `|p * h| < 1e-4` to eliminate cancellation.
pub fn pwl_conv_coeffs(p: Complex64, h: f64) -> (Complex64, Complex64, Complex64) {
    let z = p.scale_f64(h);
    let alpha = z.exp();
    let (phi1, phi2) = if z.abs() < 1e-4 {
        let z2 = z * z;
        let phi1 = Complex64::ONE + z.scale_f64(0.5) + z2.scale_f64(1.0 / 6.0);
        let phi2 = Complex64::new(0.5, 0.0) + z.scale_f64(1.0 / 6.0) + z2.scale_f64(1.0 / 24.0);
        (phi1, phi2)
    } else {
        let phi1 = (alpha - Complex64::ONE) / z;
        let phi2 = (alpha - Complex64::ONE - z) / (z * z);
        (phi1, phi2)
    };
    let beta = (phi1 - phi2).scale_f64(h);
    let gamma = phi2.scale_f64(h);
    (alpha, beta, gamma)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct PoleStateKey {
    nc_pos: NodeId,
    nc_neg: NodeId,
    pole_re_bits: u64,
    pole_im_bits: u64,
}

#[derive(Debug, Clone)]
struct SharedPoleState {
    nc_pos: NodeId,
    nc_neg: NodeId,
    pole: Complex64,
    /// Committed state `x_n` and controlling voltage `u_n` at accepted step `t_n`.
    x_committed: Complex64,
    u_committed: f64,
    /// Cached step-size coefficients `(alpha, beta, gamma)` for `last_h`.
    last_h: f64,
    alpha: Complex64,
    beta: Complex64,
    gamma: Complex64,
    /// Precomputed `x_hist = alpha * x_n + beta * u_n` for the current time step.
    x_hist: Complex64,
}

#[derive(Debug, Clone)]
struct FosterInstance {
    n_pos: NodeId,
    n_neg: NodeId,
    nc_pos: NodeId,
    nc_neg: NodeId,
    k0: f64,
    k1: f64,
    dc_gm: f64,
    /// `(shared_state_idx, residue)` pairs. Every term contributes `2 * Re(r * x)`.
    terms: Vec<(usize, Complex64)>,
    u_prev_committed: f64,
    /// Cached per-step instantaneous conductance `gm_inst(h)` and history current `i_hist`.
    gm_inst: f64,
    i_hist: f64,
}

/// Circuit-wide bank of `G... FOSTER` VCCS devices with automatic deduplication of
/// `(controlling_nodes, pole)` recursive-convolution states.
///
/// In Ansys HFSS 26-port Foster subcircuits, all 676 `GFOSTER_i_j` instances share
/// only `26 * 48 = 1248` unique `(ni_j, pole)` states (26x faster than naive per-element states).
#[derive(Debug, Default, Clone)]
pub struct FosterBank {
    key_map: HashMap<PoleStateKey, usize>,
    states: Vec<SharedPoleState>,
    /// Cache-dense mirror of `states[i].gamma` for fast random reads inside `prepare_step`.
    gammas: Vec<Complex64>,
    /// Cache-dense mirror of `states[i].x_hist` for fast random reads inside `prepare_step`.
    x_hists: Vec<Complex64>,
    inst_map: HashMap<(NodeId, NodeId, NodeId, NodeId), usize>,
    instances: Vec<FosterInstance>,
    total_terms: usize,
    last_h: f64,
}

impl FosterBank {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn is_empty(&self) -> bool {
        self.instances.is_empty()
    }

    #[allow(clippy::too_many_arguments)]
    pub fn add_device(
        &mut self,
        n_pos: NodeId,
        n_neg: NodeId,
        nc_pos: NodeId,
        nc_neg: NodeId,
        k0: f64,
        k1: f64,
        raw_terms: &[FosterTerm],
    ) {
        let mut dc_gm = k0;
        let mut terms = Vec::with_capacity(raw_terms.len());
        for t in raw_terms {
            // Ensure stable left-half-plane pole
            let pre = if t.pole_re >= 0.0 {
                -t.pole_re.abs().max(1.0)
            } else {
                t.pole_re
            };
            let pole = Complex64::new(pre, t.pole_im);
            let res = Complex64::new(t.res_re, t.res_im);
            // HSPICE FOSTER rule (verified to 7 digits against PinToPinSim.ic0):
            // EVERY entry (real AND complex) contributes `2 * Re(r / (s - p))`.
            dc_gm += 2.0 * (res / (-pole)).re;

            let key = PoleStateKey {
                nc_pos,
                nc_neg,
                pole_re_bits: pre.to_bits(),
                pole_im_bits: t.pole_im.to_bits(),
            };
            let state_idx = match self.key_map.get(&key) {
                Some(&idx) => idx,
                None => {
                    let idx = self.states.len();
                    self.states.push(SharedPoleState {
                        nc_pos,
                        nc_neg,
                        pole,
                        x_committed: Complex64::ZERO,
                        u_committed: 0.0,
                        last_h: -1.0,
                        alpha: Complex64::ZERO,
                        beta: Complex64::ZERO,
                        gamma: Complex64::ZERO,
                        x_hist: Complex64::ZERO,
                    });
                    self.gammas.push(Complex64::ZERO);
                    self.x_hists.push(Complex64::ZERO);
                    self.key_map.insert(key, idx);
                    idx
                }
            };
            terms.push((state_idx, res));
        }

        self.total_terms += terms.len();
        let inst_key = (n_pos, n_neg, nc_pos, nc_neg);
        if let Some(&inst_idx) = self.inst_map.get(&inst_key) {
            let inst = &mut self.instances[inst_idx];
            inst.k0 += k0;
            inst.k1 += k1;
            inst.dc_gm += dc_gm;
            inst.gm_inst = inst.dc_gm;
            inst.terms.extend(terms);
        } else {
            let inst_idx = self.instances.len();
            self.inst_map.insert(inst_key, inst_idx);
            self.instances.push(FosterInstance {
                n_pos,
                n_neg,
                nc_pos,
                nc_neg,
                k0,
                k1,
                dc_gm,
                terms,
                u_prev_committed: 0.0,
                gm_inst: dc_gm,
                i_hist: 0.0,
            });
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

    #[inline]
    fn stamp_vccs(
        tb: &mut TripletBuilder<f64>,
        n_pos: NodeId,
        n_neg: NodeId,
        nc_pos: NodeId,
        nc_neg: NodeId,
        gm: f64,
    ) {
        if gm == 0.0 {
            return;
        }
        if !n_pos.is_ground() {
            let rp = n_pos.index() - 1;
            if !nc_pos.is_ground() {
                tb.add(rp, nc_pos.index() - 1, gm);
            }
            if !nc_neg.is_ground() {
                tb.add(rp, nc_neg.index() - 1, -gm);
            }
        }
        if !n_neg.is_ground() {
            let rn = n_neg.index() - 1;
            if !nc_pos.is_ground() {
                tb.add(rn, nc_pos.index() - 1, -gm);
            }
            if !nc_neg.is_ground() {
                tb.add(rn, nc_neg.index() - 1, gm);
            }
        }
    }

    /// Stamp DC transconductance `G_dc = k0 + sum 2 Re(r / (-p))`.
    pub fn stamp_dc(&self, tb: &mut TripletBuilder<f64>) {
        for inst in &self.instances {
            Self::stamp_vccs(
                tb,
                inst.n_pos,
                inst.n_neg,
                inst.nc_pos,
                inst.nc_neg,
                inst.dc_gm,
            );
        }
    }

    /// Initialize shared pole states to exact DC equilibrium `x_0 = u_0 / (-p)` after DCOP.
    pub fn init_from_dc(&mut self, sol: &[f64]) {
        self.last_h = -1.0;
        for st in &mut self.states {
            let u0 = Self::node_v(sol, st.nc_pos) - Self::node_v(sol, st.nc_neg);
            st.u_committed = u0;
            st.x_committed = Complex64::new(u0, 0.0) / (-st.pole);
            st.last_h = -1.0;
        }
        for inst in &mut self.instances {
            inst.u_prev_committed = Self::node_v(sol, inst.nc_pos) - Self::node_v(sol, inst.nc_neg);
        }
    }

    /// Precompute step-size coefficients, history states `x_hist = alpha * x_n + beta * u_n`,
    /// and per-instance `(gm_inst, i_hist)` once at the start of a trial time step `h`.
    pub fn prepare_step(&mut self, h: f64) {
        let h_changed = (self.last_h - h).abs() > 1e-15 * h.max(1e-30);
        let use_par = par_enabled();

        if h_changed {
            self.last_h = h;
            if use_par && self.states.len() >= 1024 {
                self.states
                    .par_chunks_mut(256)
                    .zip(self.gammas.par_chunks_mut(256))
                    .zip(self.x_hists.par_chunks_mut(256))
                    .for_each(|((st_ch, g_ch), xh_ch)| {
                        for ((st, g_slot), xh_slot) in
                            st_ch.iter_mut().zip(g_ch.iter_mut()).zip(xh_ch.iter_mut())
                        {
                            let (alpha, beta, gamma) = pwl_conv_coeffs(st.pole, h);
                            st.alpha = alpha;
                            st.beta = beta;
                            st.gamma = gamma;
                            st.last_h = h;
                            let xh = alpha * st.x_committed + beta.scale_f64(st.u_committed);
                            st.x_hist = xh;
                            *g_slot = gamma;
                            *xh_slot = xh;
                        }
                    });
            } else {
                for ((st, g_slot), xh_slot) in self
                    .states
                    .iter_mut()
                    .zip(self.gammas.iter_mut())
                    .zip(self.x_hists.iter_mut())
                {
                    let (alpha, beta, gamma) = pwl_conv_coeffs(st.pole, h);
                    st.alpha = alpha;
                    st.beta = beta;
                    st.gamma = gamma;
                    st.last_h = h;
                    let xh = alpha * st.x_committed + beta.scale_f64(st.u_committed);
                    st.x_hist = xh;
                    *g_slot = gamma;
                    *xh_slot = xh;
                }
            }
        } else {
            for (st, xh_slot) in self.states.iter_mut().zip(self.x_hists.iter_mut()) {
                let xh = st.alpha * st.x_committed + st.beta.scale_f64(st.u_committed);
                st.x_hist = xh;
                *xh_slot = xh;
            }
        }

        let inv_h = 1.0 / h;
        let gammas = self.gammas.as_slice();
        let x_hists = self.x_hists.as_slice();
        let update_inst = |inst: &mut FosterInstance| {
            if h_changed {
                let mut gm = inst.k0 + inst.k1 * inv_h;
                let mut ih = -inst.k1 * inv_h * inst.u_prev_committed;
                for &(st_idx, res) in &inst.terms {
                    let g = gammas[st_idx];
                    let xh = x_hists[st_idx];
                    gm += 2.0 * (res.re * g.re - res.im * g.im);
                    ih += 2.0 * (res.re * xh.re - res.im * xh.im);
                }
                inst.gm_inst = gm;
                inst.i_hist = ih;
            } else {
                let mut ih = -inst.k1 * inv_h * inst.u_prev_committed;
                for &(st_idx, res) in &inst.terms {
                    let xh = x_hists[st_idx];
                    ih += 2.0 * (res.re * xh.re - res.im * xh.im);
                }
                inst.i_hist = ih;
            }
        };

        if use_par && self.total_terms >= 65_536 {
            let chunk_sz = (self.instances.len() / 4).max(512);
            self.instances.par_chunks_mut(chunk_sz).for_each(|chunk| {
                for inst in chunk {
                    update_inst(inst);
                }
            });
        } else {
            for inst in &mut self.instances {
                update_inst(inst);
            }
        }
    }

    /// Stamp instantaneous transconductance & history current source for trial step `h`.
    pub fn stamp_tran(&self, _h: f64, tb: &mut TripletBuilder<f64>, rhs: &mut [f64]) {
        for inst in &self.instances {
            Self::stamp_vccs(
                tb,
                inst.n_pos,
                inst.n_neg,
                inst.nc_pos,
                inst.nc_neg,
                inst.gm_inst,
            );

            // Current `i_hist` flows from `n_pos` to `n_neg` -> RHS gets `-i_hist` at `n_pos`, `+i_hist` at `n_neg`
            if !inst.n_pos.is_ground() {
                rhs[inst.n_pos.index() - 1] -= inst.i_hist;
            }
            if !inst.n_neg.is_ground() {
                rhs[inst.n_neg.index() - 1] += inst.i_hist;
            }
        }
    }

    /// Commit accepted time step solution `sol`.
    pub fn accept_step(&mut self, sol: &[f64]) {
        for st in &mut self.states {
            let u_new = Self::node_v(sol, st.nc_pos) - Self::node_v(sol, st.nc_neg);
            st.x_committed = st.x_hist + st.gamma.scale_f64(u_new);
            st.u_committed = u_new;
        }
        for inst in &mut self.instances {
            inst.u_prev_committed = Self::node_v(sol, inst.nc_pos) - Self::node_v(sol, inst.nc_neg);
        }
    }
}
