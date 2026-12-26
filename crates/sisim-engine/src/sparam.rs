// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::VecDeque;

use rayon::prelude::*;
use sisim_fit::{DelayHandleMode, DelayedRationalModel, FitConfig, Pole, fit_network_delayed};
use sisim_ir::{NodeId, SParamDelayMode, SParamDev};
use sisim_linalg::{Complex64, Scalar, TripletBuilder};
use sisim_touchstone::Network;

use crate::foster::pwl_conv_coeffs;
use crate::parallel::par_enabled;

/// Multiport Touchstone S-parameter macromodel device using Delayed Vector Fitting (DVF)
/// and shared per-bucket common-pole piecewise-linear recursive convolution (`B * P * M` states).
#[derive(Debug, Clone)]
pub struct SParamRuntime {
    pub name: String,
    pub ports: Vec<(NodeId, NodeId)>,
    /// Branch current unknown index for each port `0..P` (current entering `port_pos`).
    pub branch_vars: Vec<usize>,
    pub delayed: DelayedRationalModel,
    pub sqrt_z: Vec<f64>,
    pub inv_2sqrt_z: Vec<f64>,
    pub half_sqrt_z: Vec<f64>,
    pub s_dc: Vec<f64>,
    /// Committed incident waves `a_committed[port]` at `t_committed`.
    t_committed: f64,
    a_committed: Vec<f64>,
    /// Per-port committed history ring buffer `(time, a_j(time))` used when `max_tau > 0`.
    a_ring: Vec<VecDeque<(f64, f64)>>,
    /// Committed complex pole states `x_committed[bucket][pole_idx][port]`.
    x_committed: Vec<Vec<Vec<Complex64>>>,
    /// Trial step cached coefficients & history.
    last_h: f64,
    alphas: Vec<Complex64>,
    betas: Vec<Complex64>,
    gammas: Vec<Complex64>,
    /// Per-entry instantaneous gain `s_base_inst[k * P + j]` (for `d + sum_m Res_m * gamma_m`).
    s_base_inst: Vec<f64>,
    x_hist: Vec<Vec<Vec<Complex64>>>,
    s_inst: Vec<f64>,
    b_hist: Vec<f64>,
}

fn map_delay_mode(m: SParamDelayMode) -> DelayHandleMode {
    match m {
        SParamDelayMode::Auto => DelayHandleMode::Auto,
        SParamDelayMode::On => DelayHandleMode::On,
        SParamDelayMode::Off => DelayHandleMode::Off,
    }
}

impl SParamRuntime {
    pub fn build(name: String, dev: &SParamDev, first_branch_var: usize) -> Result<Self, String> {
        Self::build_from_network(
            name,
            &dev.ports,
            &dev.network,
            dev.z0_override,
            map_delay_mode(dev.delay_mode),
            first_branch_var,
        )
    }

    pub fn build_from_network(
        name: String,
        ports: &[(NodeId, NodeId)],
        network: &Network,
        z0_override: Option<f64>,
        delay_mode: DelayHandleMode,
        first_branch_var: usize,
    ) -> Result<Self, String> {
        let p = ports.len();
        let cfg = FitConfig {
            order: if p >= 16 { 28 } else { 24 },
            iterations: 6,
            max_id_responses: (3 * p).max(64),
            enforce_passivity: true,
            ..FitConfig::default()
        };
        let delayed = fit_network_delayed(network, z0_override, &cfg, delay_mode)
            .map_err(|e| format!("failed to fit S-parameter block '{name}': {e}"))?;

        let sqrt_z: Vec<f64> = delayed.base.z_ref.iter().map(|&z| z.sqrt()).collect();
        let inv_2sqrt_z: Vec<f64> = sqrt_z.iter().map(|&s| 0.5 / s).collect();
        let half_sqrt_z: Vec<f64> = sqrt_z.iter().map(|&s| 0.5 * s).collect();
        let s_dc = delayed.eval_dc();
        let n_poles = delayed.base.poles.len();
        let n_buckets = delayed.bucket_taus.len();

        Ok(Self {
            name,
            ports: ports.to_vec(),
            branch_vars: (0..p).map(|k| first_branch_var + k).collect(),
            delayed,
            sqrt_z,
            inv_2sqrt_z,
            half_sqrt_z,
            s_dc,
            t_committed: 0.0,
            a_committed: vec![0.0; p],
            a_ring: vec![VecDeque::new(); p],
            x_committed: vec![vec![vec![Complex64::ZERO; p]; n_poles]; n_buckets],
            last_h: -1.0,
            alphas: vec![Complex64::ZERO; n_poles],
            betas: vec![Complex64::ZERO; n_poles],
            gammas: vec![Complex64::ZERO; n_poles],
            s_base_inst: vec![0.0; p * p],
            x_hist: vec![vec![vec![Complex64::ZERO; p]; n_poles]; n_buckets],
            s_inst: vec![0.0; p * p],
            b_hist: vec![0.0; p],
        })
    }

    #[inline]
    fn node_v(sol: &[f64], nid: NodeId) -> f64 {
        if nid.is_ground() {
            0.0
        } else {
            sol[nid.index() - 1]
        }
    }

    fn compute_incident_waves(&self, sol: &[f64], out_a: &mut [f64]) {
        for (k, &(np, nn)) in self.ports.iter().enumerate() {
            let vk = Self::node_v(sol, np) - Self::node_v(sol, nn);
            let ik = sol[self.branch_vars[k]];
            out_a[k] = vk * self.inv_2sqrt_z[k] + ik * self.half_sqrt_z[k];
        }
    }

    /// Evaluate committed incident wave `a_j(t_query)` from the PWL history ring buffer.
    fn eval_ring(&self, port_j: usize, t_query: f64) -> f64 {
        let ring = &self.a_ring[port_j];
        if ring.is_empty() {
            return self.a_committed[port_j];
        }
        if t_query <= ring.front().unwrap().0 {
            return ring.front().unwrap().1;
        }
        if t_query >= ring.back().unwrap().0 {
            return ring.back().unwrap().1;
        }
        // Binary search on monotonically increasing timestamps
        let idx = ring.partition_point(|&(t, _)| t < t_query);
        if idx == 0 {
            return ring[0].1;
        }
        let (t0, v0) = ring[idx - 1];
        let (t1, v1) = ring[idx];
        let dt = t1 - t0;
        if dt.abs() > 1e-30 {
            v0 + (v1 - v0) * ((t_query - t0) / dt)
        } else {
            v1
        }
    }

    /// Stamp port KCL + scattering relation `b - S_mat * a = b_rhs`.
    fn stamp_with_matrix(
        &self,
        s_mat: &[f64],
        b_rhs: Option<&[f64]>,
        tb: &mut TripletBuilder<f64>,
        rhs: &mut [f64],
    ) {
        let p = self.ports.len();
        for k in 0..p {
            let (np, nn) = self.ports[k];
            let br_k = self.branch_vars[k];

            // KCL at port k: branch current `I_k` enters `np` and leaves `nn`
            if !np.is_ground() {
                tb.add(np.index() - 1, br_k, 1.0);
            }
            if !nn.is_ground() {
                tb.add(nn.index() - 1, br_k, -1.0);
            }

            // Scattering equation row `br_k`:
            //   b_k - sum_j S[k,j] * a_j = b_hist[k]
            let cv_k = self.inv_2sqrt_z[k];
            let ci_k = self.half_sqrt_z[k];

            if !np.is_ground() {
                tb.add(br_k, np.index() - 1, cv_k);
            }
            if !nn.is_ground() {
                tb.add(br_k, nn.index() - 1, -cv_k);
            }
            tb.add(br_k, br_k, -ci_k);

            for j in 0..p {
                let skj = s_mat[k * p + j];
                if skj == 0.0 {
                    continue;
                }
                let (jp, jn) = self.ports[j];
                let br_j = self.branch_vars[j];
                let cv_j = -skj * self.inv_2sqrt_z[j];
                let ci_j = -skj * self.half_sqrt_z[j];

                if !jp.is_ground() {
                    tb.add(br_k, jp.index() - 1, cv_j);
                }
                if !jn.is_ground() {
                    tb.add(br_k, jn.index() - 1, -cv_j);
                }
                tb.add(br_k, br_j, ci_j);
            }

            if let Some(bh) = b_rhs {
                rhs[br_k] += bh[k];
            }
        }
    }

    pub fn stamp_dc(&self, tb: &mut TripletBuilder<f64>, rhs: &mut [f64]) {
        self.stamp_with_matrix(&self.s_dc, None, tb, rhs);
    }

    /// Initialize pole states & history ring buffers to exact DC equilibrium `x_{b,m,j}(0) = a_j(0) / (-p_m)`.
    pub fn init_from_dc(&mut self, sol: &[f64]) {
        let p = self.ports.len();
        let mut a0 = vec![0.0_f64; p];
        self.compute_incident_waves(sol, &mut a0);
        self.t_committed = 0.0;
        self.a_committed.copy_from_slice(&a0);
        for (j, ring) in self.a_ring.iter_mut().enumerate() {
            ring.clear();
            ring.push_back((0.0, a0[j]));
        }
        for (m, &pole) in self.delayed.base.poles.iter().enumerate() {
            let pc = pole.as_complex();
            let inv_neg_p = Complex64::ONE / (-pc);
            for b in 0..self.delayed.bucket_taus.len() {
                for j in 0..p {
                    self.x_committed[b][m][j] = inv_neg_p.scale_f64(a0[j]);
                }
            }
        }
        self.last_h = -1.0;
    }

    /// Prepare instantaneous scattering matrix `S_inst(h)` and history vector `b_hist` for step `(t_next, h)`.
    pub fn prepare_step(&mut self, t_next: f64, h: f64) {
        let p = self.ports.len();
        let n_poles = self.delayed.base.poles.len();
        let n_buckets = self.delayed.bucket_taus.len();
        let has_delays = n_buckets > 1;
        let use_par = par_enabled() && p >= 96;
        let recompute_h = (self.last_h - h).abs() > 1e-15 * h.max(1e-30);

        if recompute_h {
            for (m, &pole) in self.delayed.base.poles.iter().enumerate() {
                let (alpha, beta, gamma) = pwl_conv_coeffs(pole.as_complex(), h);
                self.alphas[m] = alpha;
                self.betas[m] = beta;
                self.gammas[m] = gamma;
            }
            let poles = &self.delayed.base.poles;
            let residues = &self.delayed.base.residues;
            let gammas = &self.gammas;
            let d = &self.delayed.base.d;

            if use_par {
                self.s_base_inst
                    .par_chunks_mut(p)
                    .enumerate()
                    .for_each(|(row, s_row)| {
                        let base = row * p;
                        s_row.copy_from_slice(&d[base..base + p]);
                        for (m, &pole) in poles.iter().enumerate() {
                            let res_row = &residues[m][base..base + p];
                            let gamma = gammas[m];
                            match pole {
                                Pole::Real(_) => {
                                    let gr = gamma.re;
                                    for j in 0..p {
                                        s_row[j] += res_row[j].re * gr;
                                    }
                                }
                                Pole::ConjPair { .. } => {
                                    for j in 0..p {
                                        s_row[j] += 2.0 * (res_row[j] * gamma).re;
                                    }
                                }
                            }
                        }
                    });
            } else {
                self.s_base_inst.copy_from_slice(d);
                for (m, &pole) in poles.iter().enumerate() {
                    let gamma = gammas[m];
                    let res_mat = &residues[m];
                    match pole {
                        Pole::Real(_) => {
                            let gr = gamma.re;
                            for k in 0..(p * p) {
                                self.s_base_inst[k] += res_mat[k].re * gr;
                            }
                        }
                        Pole::ConjPair { .. } => {
                            for k in 0..(p * p) {
                                self.s_base_inst[k] += 2.0 * (res_mat[k] * gamma).re;
                            }
                        }
                    }
                }
            }
            if !has_delays {
                self.s_inst.copy_from_slice(&self.s_base_inst);
            }
            self.last_h = h;
        }

        let t_n = self.t_committed;
        if !has_delays {
            // Fast zero-delay path (identical to original common-pole recursive convolution)
            for m in 0..n_poles {
                let alpha = self.alphas[m];
                let beta = self.betas[m];
                let xh = &mut self.x_hist[0][m];
                let xc = &self.x_committed[0][m];
                for j in 0..p {
                    xh[j] = alpha * xc[j] + beta.scale_f64(self.a_committed[j]);
                }
            }
            let poles = &self.delayed.base.poles;
            let residues = &self.delayed.base.residues;
            let x_hist = &self.x_hist[0];
            if use_par {
                self.b_hist
                    .par_iter_mut()
                    .enumerate()
                    .for_each(|(k, b_slot)| {
                        let mut total = 0.0_f64;
                        let base = k * p;
                        for (m, &pole) in poles.iter().enumerate() {
                            let res_row = &residues[m][base..base + p];
                            let xh = &x_hist[m];
                            match pole {
                                Pole::Real(_) => {
                                    let mut sum = 0.0;
                                    for j in 0..p {
                                        sum += res_row[j].re * xh[j].re;
                                    }
                                    total += sum;
                                }
                                Pole::ConjPair { .. } => {
                                    let mut sum = 0.0;
                                    for j in 0..p {
                                        sum += 2.0 * (res_row[j] * xh[j]).re;
                                    }
                                    total += sum;
                                }
                            }
                        }
                        *b_slot = total;
                    });
            } else {
                self.b_hist.fill(0.0);
                for (m, &pole) in poles.iter().enumerate() {
                    let xh = &x_hist[m];
                    let res_mat = &residues[m];
                    match pole {
                        Pole::Real(_) => {
                            for k in 0..p {
                                let mut sum = 0.0;
                                for j in 0..p {
                                    sum += res_mat[k * p + j].re * xh[j].re;
                                }
                                self.b_hist[k] += sum;
                            }
                        }
                        Pole::ConjPair { .. } => {
                            for k in 0..p {
                                let mut sum = 0.0;
                                for j in 0..p {
                                    sum += 2.0 * (res_mat[k * p + j] * xh[j]).re;
                                }
                                self.b_hist[k] += sum;
                            }
                        }
                    }
                }
            }
            return;
        }

        // Delayed multi-bucket path:
        // For each bucket `b` with delay `tau`:
        //   - `a_prev_b[j] = a_j(t_n - tau)` (strictly from history ring buffer)
        //   - `a_next_b[j]` is either known (`tau >= h`) or `w_new * a_j(t_next) + (1 - w_new) * a_j(t_n)`
        let mut bucket_w_new = vec![0.0_f64; n_buckets];
        let mut bucket_a_known = vec![vec![0.0_f64; p]; n_buckets];
        for (b, &tau) in self.delayed.bucket_taus.iter().enumerate() {
            if tau <= 0.0 {
                bucket_w_new[b] = 1.0;
                for m in 0..n_poles {
                    let alpha = self.alphas[m];
                    let beta = self.betas[m];
                    for j in 0..p {
                        self.x_hist[b][m][j] =
                            alpha * self.x_committed[b][m][j] + beta.scale_f64(self.a_committed[j]);
                    }
                }
            } else {
                let mut a_prev = vec![0.0_f64; p];
                for (j, slot) in a_prev.iter_mut().enumerate() {
                    *slot = self.eval_ring(j, t_n - tau);
                }
                for m in 0..n_poles {
                    let alpha = self.alphas[m];
                    let beta = self.betas[m];
                    for j in 0..p {
                        self.x_hist[b][m][j] =
                            alpha * self.x_committed[b][m][j] + beta.scale_f64(a_prev[j]);
                    }
                }
                let t_eval = t_next - tau;
                if t_eval <= t_n {
                    bucket_w_new[b] = 0.0;
                    for (j, slot) in bucket_a_known[b].iter_mut().enumerate().take(p) {
                        *slot = self.eval_ring(j, t_eval);
                    }
                } else {
                    let w_new = ((t_eval - t_n) / h.max(1e-30)).clamp(0.0, 1.0);
                    bucket_w_new[b] = w_new;
                    for (j, slot) in bucket_a_known[b].iter_mut().enumerate().take(p) {
                        *slot = (1.0 - w_new) * self.a_committed[j];
                    }
                }
            }
        }

        // Assemble `s_inst` and `b_hist` across all `(k, j)` entries according to their delay bucket
        self.s_inst.fill(0.0);
        self.b_hist.fill(0.0);
        let poles = &self.delayed.base.poles;
        let residues = &self.delayed.base.residues;
        for k in 0..p {
            let mut bh = 0.0_f64;
            for j in 0..p {
                let idx = k * p + j;
                let b = self.delayed.bucket_map[idx];
                let s_eff = self.s_base_inst[idx];
                let w_new = bucket_w_new[b];
                if w_new > 0.0 {
                    self.s_inst[idx] = w_new * s_eff;
                }
                let a_known = bucket_a_known[b][j];
                if a_known != 0.0 {
                    bh += s_eff * a_known;
                }
                for (m, &pole) in poles.iter().enumerate() {
                    let xh = self.x_hist[b][m][j];
                    let res = residues[m][idx];
                    match pole {
                        Pole::Real(_) => bh += res.re * xh.re,
                        Pole::ConjPair { .. } => bh += 2.0 * (res * xh).re,
                    }
                }
            }
            self.b_hist[k] = bh;
        }
    }

    pub fn stamp_tran(&self, tb: &mut TripletBuilder<f64>, rhs: &mut [f64]) {
        self.stamp_with_matrix(&self.s_inst, Some(&self.b_hist), tb, rhs);
    }

    pub fn accept_step(&mut self, t_new: f64, sol: &[f64]) {
        let p = self.ports.len();
        let n_poles = self.delayed.base.poles.len();
        let n_buckets = self.delayed.bucket_taus.len();
        let mut a_new = vec![0.0_f64; p];
        self.compute_incident_waves(sol, &mut a_new);
        self.t_committed = t_new;
        self.a_committed.copy_from_slice(&a_new);

        let max_tau = self.delayed.max_tau();
        if max_tau > 0.0 {
            let prune_before = t_new - max_tau - 4.0 * self.last_h.max(1e-12);
            for (j, ring) in self.a_ring.iter_mut().enumerate() {
                ring.push_back((t_new, a_new[j]));
                while ring.len() > 3 && ring[1].0 < prune_before {
                    ring.pop_front();
                }
            }
        }

        for (b, &tau) in self.delayed.bucket_taus.iter().enumerate() {
            let a_eff: Vec<f64> = if tau <= 0.0 {
                a_new.clone()
            } else {
                (0..p).map(|j| self.eval_ring(j, t_new - tau)).collect()
            };
            for m in 0..n_poles {
                let gamma = self.gammas[m];
                let xh = &self.x_hist[b][m];
                let xc = &mut self.x_committed[b][m];
                for j in 0..p {
                    xc[j] = xh[j] + gamma.scale_f64(a_eff[j]);
                }
            }
        }
        let _ = n_buckets;
    }
}
