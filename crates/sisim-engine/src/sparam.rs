// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use rayon::prelude::*;
use sisim_fit::{FitConfig, Pole, RationalModel, fit_network};
use sisim_ir::{NodeId, SParamDev};
use sisim_linalg::{Complex64, Scalar, TripletBuilder};

use crate::foster::pwl_conv_coeffs;
use crate::parallel::par_enabled;

/// Multiport Touchstone S-parameter macromodel device using shared per-port common-pole
/// piecewise-linear recursive convolution (`P * M` states instead of `P^2 * M`).
#[derive(Debug, Clone)]
pub struct SParamRuntime {
    pub name: String,
    pub ports: Vec<(NodeId, NodeId)>,
    /// Branch current unknown index for each port `0..P` (current entering `port_pos`).
    pub branch_vars: Vec<usize>,
    pub model: RationalModel,
    pub sqrt_z: Vec<f64>,
    pub inv_2sqrt_z: Vec<f64>,
    pub half_sqrt_z: Vec<f64>,
    pub s_dc: Vec<f64>,
    /// Committed incident waves `a_committed[port]`.
    a_committed: Vec<f64>,
    /// Committed complex pole states `x_committed[pole_idx][port]`.
    x_committed: Vec<Vec<Complex64>>,
    /// Trial step cached coefficients & history.
    last_h: f64,
    alphas: Vec<Complex64>,
    betas: Vec<Complex64>,
    gammas: Vec<Complex64>,
    x_hist: Vec<Vec<Complex64>>,
    s_inst: Vec<f64>,
    b_hist: Vec<f64>,
}

impl SParamRuntime {
    pub fn build(name: String, dev: &SParamDev, first_branch_var: usize) -> Result<Self, String> {
        let p = dev.ports.len();
        let cfg = FitConfig {
            order: if p >= 16 { 28 } else { 24 },
            iterations: 6,
            max_id_responses: (3 * p).max(64),
            enforce_passivity: true,
            ..FitConfig::default()
        };
        let model = fit_network(&dev.network, dev.z0_override, &cfg)
            .map_err(|e| format!("failed to fit S-parameter block '{name}': {e}"))?;

        let sqrt_z: Vec<f64> = model.z_ref.iter().map(|&z| z.sqrt()).collect();
        let inv_2sqrt_z: Vec<f64> = sqrt_z.iter().map(|&s| 0.5 / s).collect();
        let half_sqrt_z: Vec<f64> = sqrt_z.iter().map(|&s| 0.5 * s).collect();
        let s_dc = model.eval_dc();
        let n_poles = model.poles.len();

        Ok(Self {
            name,
            ports: dev.ports.clone(),
            branch_vars: (0..p).map(|k| first_branch_var + k).collect(),
            model,
            sqrt_z,
            inv_2sqrt_z,
            half_sqrt_z,
            s_dc,
            a_committed: vec![0.0; p],
            x_committed: vec![vec![Complex64::ZERO; p]; n_poles],
            last_h: -1.0,
            alphas: vec![Complex64::ZERO; n_poles],
            betas: vec![Complex64::ZERO; n_poles],
            gammas: vec![Complex64::ZERO; n_poles],
            x_hist: vec![vec![Complex64::ZERO; p]; n_poles],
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
            // where b_k = c_v[k]*v_k - c_i[k]*I_k,  a_j = c_v[j]*v_j + c_i[j]*I_j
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

    /// Initialize pole states to exact DC equilibrium `x_{m,j}(0) = a_j(0) / (-p_m)`.
    pub fn init_from_dc(&mut self, sol: &[f64]) {
        let p = self.ports.len();
        let mut a0 = vec![0.0_f64; p];
        self.compute_incident_waves(sol, &mut a0);
        self.a_committed.copy_from_slice(&a0);
        for (m, &pole) in self.model.poles.iter().enumerate() {
            let pc = pole.as_complex();
            let inv_neg_p = Complex64::ONE / (-pc);
            for j in 0..p {
                self.x_committed[m][j] = inv_neg_p.scale_f64(a0[j]);
            }
        }
        self.last_h = -1.0;
    }

    /// Prepare instantaneous scattering matrix `S_inst(h)` and history vector `b_hist` for step `h`.
    pub fn prepare_step(&mut self, h: f64) {
        let p = self.ports.len();
        let use_par = par_enabled() && p >= 96;
        let recompute_h = (self.last_h - h).abs() > 1e-15 * h.max(1e-30);
        if recompute_h {
            for (m, &pole) in self.model.poles.iter().enumerate() {
                let (alpha, beta, gamma) = pwl_conv_coeffs(pole.as_complex(), h);
                self.alphas[m] = alpha;
                self.betas[m] = beta;
                self.gammas[m] = gamma;
            }
            let poles = &self.model.poles;
            let residues = &self.model.residues;
            let gammas = &self.gammas;
            let d = &self.model.d;

            if use_par {
                self.s_inst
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
                self.s_inst.copy_from_slice(d);
                for (m, &pole) in poles.iter().enumerate() {
                    let gamma = gammas[m];
                    let res_mat = &residues[m];
                    match pole {
                        Pole::Real(_) => {
                            let gr = gamma.re;
                            for k in 0..(p * p) {
                                self.s_inst[k] += res_mat[k].re * gr;
                            }
                        }
                        Pole::ConjPair { .. } => {
                            for k in 0..(p * p) {
                                self.s_inst[k] += 2.0 * (res_mat[k] * gamma).re;
                            }
                        }
                    }
                }
            }
            self.last_h = h;
        }

        // Update history states `x_hist[m][j] = alpha[m] * x_n[m][j] + beta[m] * a_n[j]`
        for m in 0..self.model.poles.len() {
            let alpha = self.alphas[m];
            let beta = self.betas[m];
            let xh = &mut self.x_hist[m];
            let xc = &self.x_committed[m];
            for j in 0..p {
                xh[j] = alpha * xc[j] + beta.scale_f64(self.a_committed[j]);
            }
        }

        let poles = &self.model.poles;
        let residues = &self.model.residues;
        let x_hist = &self.x_hist;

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
    }

    pub fn stamp_tran(&self, tb: &mut TripletBuilder<f64>, rhs: &mut [f64]) {
        self.stamp_with_matrix(&self.s_inst, Some(&self.b_hist), tb, rhs);
    }

    pub fn accept_step(&mut self, sol: &[f64]) {
        let p = self.ports.len();
        let mut a_new = vec![0.0_f64; p];
        self.compute_incident_waves(sol, &mut a_new);
        self.a_committed.copy_from_slice(&a_new);
        for m in 0..self.model.poles.len() {
            let gamma = self.gammas[m];
            let xh = &self.x_hist[m];
            let xc = &mut self.x_committed[m];
            for j in 0..p {
                xc[j] = xh[j] + gamma.scale_f64(a_new[j]);
            }
        }
    }
}
