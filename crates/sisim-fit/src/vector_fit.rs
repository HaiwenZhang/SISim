// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors
// Algorithm: B. Gustavsen, "Improving the Pole Relocating Properties of Vector Fitting", IEEE TPWRD 21(3), 2006;
//            D. Deschrijver, M. Mrozowski, T. Dhaene & D. De Zutter, "Macromodeling of Multiport Systems Using a Fast Implementation of the Vector Fitting Method", IEEE MWCL 18(6), 2008;
//            Column normalization, pole spacing, and DC equality enforcement informed by scikit-rf vectorFitting.py.

use std::f64::consts::PI;

use rayon::prelude::*;
use sisim_linalg::{Complex64, HouseholderQr, real_eigenvalues};
use sisim_touchstone::{Network, convert::to_s_parameters};

use crate::FitError;
use crate::passivity::{PassivityReport, check_and_enforce_passivity};
use crate::spice::synthesize_spice_subcircuit;

/// A pole in the common-pole rational model:
/// - `Real(p)` contributes `r / (s - p)` where `r` is real (`r_im = 0`).
/// - `ConjPair { re, im }` (`im > 0`) contributes `r / (s - p) + r* / (s - p*) = 2 Re(r / (s - p))`.
#[derive(Debug, Clone, Copy)]
pub enum Pole {
    Real(f64),
    ConjPair { re: f64, im: f64 },
}

impl Pole {
    pub fn as_complex(self) -> Complex64 {
        match self {
            Pole::Real(re) => Complex64::new(re, 0.0),
            Pole::ConjPair { re, im } => Complex64::new(re, im),
        }
    }

    pub fn basis_dim(self) -> usize {
        match self {
            Pole::Real(_) => 1,
            Pole::ConjPair { .. } => 2,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PoleSpacing {
    Lin,
    Log,
}

#[derive(Debug, Clone)]
pub struct FitConfig {
    /// Target number of real-equivalent pole states (e.g. 16..32).
    pub order: usize,
    /// Number of pole-relocation VF iterations.
    pub iterations: usize,
    /// Maximum number of responses used during QR-decoupled pole identification.
    pub max_id_responses: usize,
    /// Initial pole spacing across frequency band (`Lin` or `Log`).
    pub pole_spacing: PoleSpacing,
    /// Enforce exact DC point `S_fit(0) = S_data(0)` when DC is present.
    pub enforce_dc: bool,
    /// Whether to enforce passivity if any frequency exceeds `sigma_max > 1`.
    pub enforce_passivity: bool,
}

impl Default for FitConfig {
    fn default() -> Self {
        Self {
            order: 24,
            iterations: 5,
            max_id_responses: 48,
            pole_spacing: PoleSpacing::Lin,
            enforce_dc: true,
            enforce_passivity: true,
        }
    }
}

#[derive(Debug, Clone)]
pub struct FitReport {
    pub num_ports: usize,
    pub num_poles_states: usize,
    pub rms_error: f64,
    pub max_abs_error: f64,
    pub passivity: PassivityReport,
}

/// Common-pole multiport rational S-parameter macromodel:
/// $$S_{ij}(s) = D_{ij} + \sum_{m \in \text{Real}} \frac{R_{ij,m}^{\text{re}}}{s - p_m}
///             + \sum_{m \in \text{ConjPair}} \left(\frac{R_{ij,m}}{s - p_m} + \frac{R_{ij,m}^*}{s - p_m^*}\right)$$
#[derive(Debug, Clone)]
pub struct RationalModel {
    pub num_ports: usize,
    pub z_ref: Vec<f64>,
    pub poles: Vec<Pole>,
    /// Row-major `num_ports x num_ports` direct feedthrough matrix `D`.
    pub d: Vec<f64>,
    /// Residues indexed as `residues[pole_idx][row * num_ports + col]`.
    /// For `Pole::Real`, `im == 0.0`.
    /// For `Pole::ConjPair`, `r = Complex64::new(re, im)` (representing `r/(s-p) + r*/(s-p*)`).
    pub residues: Vec<Vec<Complex64>>,
    pub report: FitReport,
}

impl RationalModel {
    /// Total real state dimension per port (`sum pole.basis_dim()`).
    pub fn state_dim_per_port(&self) -> usize {
        total_state_dim(&self.poles)
    }

    /// Evaluate the `num_ports x num_ports` S-matrix at complex frequency `s = j * omega` (or `s = 0` for DC).
    pub fn eval_at(&self, s: Complex64) -> Vec<Complex64> {
        let p = self.num_ports;
        let mut out: Vec<Complex64> = self.d.iter().map(|&v| Complex64::new(v, 0.0)).collect();
        for (m, &pole) in self.poles.iter().enumerate() {
            let res_mat = &self.residues[m];
            match pole {
                Pole::Real(pr) => {
                    let denom = s - Complex64::new(pr, 0.0);
                    let inv = Complex64::ONE / denom;
                    for k in 0..(p * p) {
                        out[k] += Complex64::new(res_mat[k].re, 0.0) * inv;
                    }
                }
                Pole::ConjPair { re, im } => {
                    let p1 = Complex64::new(re, im);
                    let p2 = Complex64::new(re, -im);
                    let inv1 = Complex64::ONE / (s - p1);
                    let inv2 = Complex64::ONE / (s - p2);
                    for k in 0..(p * p) {
                        let r = res_mat[k];
                        out[k] += r * inv1 + r.conj() * inv2;
                    }
                }
            }
        }
        out
    }

    /// Evaluate real DC S-matrix `S(0)`.
    pub fn eval_dc(&self) -> Vec<f64> {
        let s0 = self.eval_at(Complex64::ZERO);
        s0.into_iter().map(|c| c.re).collect()
    }

    /// Build the real block-diagonal state-space realization `(A, B, C, D)` where
    /// `S(s) = D + C * (sI - A)^-1 * B`, with `dim_a = num_ports * state_dim_per_port()`:
    /// - `A`: `dim_a x dim_a` (row-major)
    /// - `B`: `dim_a x num_ports` (row-major)
    /// - `C`: `num_ports x dim_a` (row-major)
    /// - `D`: `num_ports x num_ports` (row-major)
    pub fn state_space_abcd(&self) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        let p = self.num_ports;
        let m = total_state_dim(&self.poles);
        let dim_a = p * m;
        let mut a = vec![0.0_f64; dim_a * dim_a];
        let mut b = vec![0.0_f64; dim_a * p];
        let mut c = vec![0.0_f64; p * dim_a];

        for port_j in 0..p {
            let base = port_j * m;
            let mut off = 0;
            for (k, &pole) in self.poles.iter().enumerate() {
                match pole {
                    Pole::Real(pr) => {
                        let idx = base + off;
                        a[idx * dim_a + idx] = pr;
                        b[idx * p + port_j] = 1.0;
                        for port_i in 0..p {
                            c[port_i * dim_a + idx] = self.residues[k][port_i * p + port_j].re;
                        }
                        off += 1;
                    }
                    Pole::ConjPair { re, im } => {
                        let idx = base + off;
                        a[idx * dim_a + idx] = re;
                        a[idx * dim_a + (idx + 1)] = im;
                        a[(idx + 1) * dim_a + idx] = -im;
                        a[(idx + 1) * dim_a + (idx + 1)] = re;
                        b[idx * p + port_j] = 2.0;
                        for port_i in 0..p {
                            let res = self.residues[k][port_i * p + port_j];
                            c[port_i * dim_a + idx] = res.re;
                            c[port_i * dim_a + (idx + 1)] = res.im;
                        }
                        off += 2;
                    }
                }
            }
        }
        (a, b, c, self.d.clone())
    }

    /// Synthesize a passive broadband SPICE `.SUBCKT` macromodel representing this `RationalModel`.
    pub fn to_spice_subcircuit(&self, subckt_name: &str, create_reference_pins: bool) -> String {
        synthesize_spice_subcircuit(self, subckt_name, create_reference_pins)
    }
}

/// Evaluate real/imag basis functions for a pole list at `s = j * w`.
/// For `Pole::Real(p)`: 1 column `1 / (s - p)`.
/// For `Pole::ConjPair { re, im }`: 2 columns:
///   col 0: `1 / (s - p) + 1 / (s - p*)`  (multiplies `Re(r)`)
///   col 1: `i / (s - p) - i / (s - p*)`  (multiplies `Im(r)`)
pub(crate) fn eval_basis_at(poles: &[Pole], w: f64, out: &mut [Complex64]) {
    let s = Complex64::new(0.0, w);
    let mut c = 0;
    for &pole in poles {
        match pole {
            Pole::Real(pr) => {
                out[c] = Complex64::ONE / (s - Complex64::new(pr, 0.0));
                c += 1;
            }
            Pole::ConjPair { re, im } => {
                let inv1 = Complex64::ONE / (s - Complex64::new(re, im));
                let inv2 = Complex64::ONE / (s - Complex64::new(re, -im));
                out[c] = inv1 + inv2;
                out[c + 1] = Complex64::I * (inv1 - inv2);
                c += 2;
            }
        }
    }
}

pub(crate) fn total_state_dim(poles: &[Pole]) -> usize {
    poles.iter().map(|p| p.basis_dim()).sum()
}

/// Euclidean column normalization `A[:, c] *= scale[c]` returning `scale[c] = 1 / ||A[:, c]||_2`.
pub(crate) fn normalize_columns(nrows: usize, ncols: usize, mat: &mut [f64]) -> Vec<f64> {
    let mut scales = vec![1.0_f64; ncols];
    for c in 0..ncols {
        let mut norm_sq = 0.0_f64;
        for r in 0..nrows {
            let v = mat[r * ncols + c];
            norm_sq += v * v;
        }
        let norm = norm_sq.sqrt();
        if norm > 1e-30 && norm.is_finite() {
            let s = 1.0 / norm;
            scales[c] = s;
            for r in 0..nrows {
                mat[r * ncols + c] *= s;
            }
        }
    }
    scales
}

fn initial_poles(order: usize, w_min: f64, w_max: f64, spacing: PoleSpacing) -> Vec<Pole> {
    let n_pairs = (order.saturating_sub(2)) / 2;
    let mut poles = Vec::new();
    let w_lo = w_min.max(w_max * 1e-3).max(1e-6);
    let w_hi = w_max.max(w_lo * 2.0);
    // Two real poles covering low/high decay
    poles.push(Pole::Real(-0.05 * w_hi));
    if order >= 2 {
        poles.push(Pole::Real(-0.5 * w_hi));
    }
    if n_pairs > 0 {
        for k in 0..n_pairs {
            let frac = if n_pairs == 1 {
                0.5
            } else {
                k as f64 / (n_pairs - 1) as f64
            };
            let wk = match spacing {
                PoleSpacing::Lin => w_lo + frac * (w_hi - w_lo),
                PoleSpacing::Log => w_lo * (w_hi / w_lo).powf(frac),
            };
            poles.push(Pole::ConjPair {
                re: -0.02 * wk,
                im: wk,
            });
        }
    }
    poles
}

/// Convert eigenvalues of `A - b * c^T / d_tilde` back to stable `Vec<Pole>`.
fn eigenvalues_to_stable_poles(eigs: &[Complex64]) -> Vec<Pole> {
    let mut used = vec![false; eigs.len()];
    let mut poles = Vec::new();

    for i in 0..eigs.len() {
        if used[i] {
            continue;
        }
        let e = eigs[i];
        if e.im.abs() <= 1e-9 * e.abs().max(1.0) {
            used[i] = true;
            let re = -e.re.abs().max(1e-6);
            poles.push(Pole::Real(re));
        } else {
            let mut best_j = None;
            let mut best_dist = f64::INFINITY;
            for j in (i + 1)..eigs.len() {
                if !used[j] {
                    let dist = (eigs[j] - e.conj()).abs();
                    if dist < best_dist {
                        best_dist = dist;
                        best_j = Some(j);
                    }
                }
            }
            used[i] = true;
            if let Some(j) = best_j {
                used[j] = true;
            }
            let im = e.im.abs();
            let re = -e.re.abs().max(1e-4 * im).max(1e-6);
            poles.push(Pole::ConjPair { re, im });
        }
    }
    poles
}

/// Build the real state-space `(A_diag, b_vec)` for pole relocation.
fn pole_relocation_matrix(poles: &[Pole], c_tilde: &[f64], d_tilde: f64) -> Vec<f64> {
    let n = total_state_dim(poles);
    let mut h = vec![0.0_f64; n * n];
    let mut b = vec![0.0_f64; n];
    let mut idx = 0;
    for &pole in poles {
        match pole {
            Pole::Real(pr) => {
                h[idx * n + idx] = pr;
                b[idx] = 1.0;
                idx += 1;
            }
            Pole::ConjPair { re, im } => {
                h[idx * n + idx] = re;
                h[idx * n + (idx + 1)] = im;
                h[(idx + 1) * n + idx] = -im;
                h[(idx + 1) * n + (idx + 1)] = re;
                b[idx] = 2.0;
                b[idx + 1] = 0.0;
                idx += 2;
            }
        }
    }
    let inv_d = 1.0 / d_tilde;
    for r in 0..n {
        if b[r] == 0.0 {
            continue;
        }
        let scale = b[r] * inv_d;
        for c in 0..n {
            h[r * n + c] -= scale * c_tilde[c];
        }
    }
    h
}

/// Fit a Touchstone `Network` into a guaranteed-passive common-pole `RationalModel`
/// using Fast Relaxed Vector Fitting with column normalization and adaptive order selection
/// (cf. scikit-rf `auto_fit`: tries compact orders first for `<= 8` ports and stops once `RMS < 1e-3`).
pub fn fit_network(
    network: &Network,
    z0_override: Option<f64>,
    config: &FitConfig,
) -> Result<RationalModel, FitError> {
    if network.num_ports <= 8 && config.order > 6 {
        let mut candidates = Vec::new();
        for &ord in &[6usize, 12usize, config.order] {
            if ord <= config.order && !candidates.contains(&ord) {
                candidates.push(ord);
            }
        }
        let mut best: Option<RationalModel> = None;
        for ord in candidates {
            let mut sub_cfg = config.clone();
            sub_cfg.order = ord;
            if let Ok(m) = fit_network_fixed_order(network, z0_override, &sub_cfg) {
                let rms = m.report.rms_error;
                let better = best
                    .as_ref()
                    .map(|b| rms < b.report.rms_error)
                    .unwrap_or(true);
                if better {
                    best = Some(m);
                }
                if rms < 1e-3 {
                    break;
                }
            }
        }
        if let Some(m) = best {
            return Ok(m);
        }
    }
    fit_network_fixed_order(network, z0_override, config)
}

fn fit_network_fixed_order(
    network: &Network,
    z0_override: Option<f64>,
    config: &FitConfig,
) -> Result<RationalModel, FitError> {
    let n_ports = network.num_ports;
    let target_z = match z0_override {
        Some(z) => vec![z; n_ports],
        None => network.z_ref.clone(),
    };
    let s_net = to_s_parameters(network, &target_z).map_err(FitError::Convert)?;
    let n_orig_f = s_net.freqs_hz.len();
    if n_orig_f < 2 {
        return Err(FitError::TooFewFrequencies(n_orig_f));
    }

    let mut freqs: Vec<f64> = Vec::new();
    let mut mats: Vec<Vec<Complex64>> = Vec::new();

    // Prepend DC point (f = 0) if missing by smooth real extrapolation from lowest frequency
    let has_measured_dc = s_net.freqs_hz[0] == 0.0;
    if !has_measured_dc {
        freqs.push(0.0);
        let mut dc_mat = vec![Complex64::ZERO; n_ports * n_ports];
        for k in 0..(n_ports * n_ports) {
            let s0 = s_net.matrices[0][k];
            dc_mat[k] = Complex64::new(s0.re, 0.0);
        }
        mats.push(dc_mat);
    }

    let stride = (n_orig_f / 600).max(1);
    for fi in 0..n_orig_f {
        if fi == 0 || fi == n_orig_f - 1 || fi % stride == 0 {
            freqs.push(s_net.freqs_hz[fi]);
            mats.push(
                s_net.matrices[fi]
                    .iter()
                    .map(|c| Complex64::new(c.re, c.im))
                    .collect(),
            );
        }
    }

    let n_f = freqs.len();
    let w_max_raw = 2.0 * PI * freqs.last().copied().unwrap().max(1.0);
    let w_scale = w_max_raw;
    let omegas: Vec<f64> = freqs.iter().map(|&f| 2.0 * PI * f / w_scale).collect();
    let w_min_nz = omegas.iter().copied().find(|&w| w > 0.0).unwrap_or(1e-3);

    let order = config.order.min((n_f.saturating_sub(2)).max(2)).max(2);
    let mut poles = initial_poles(order, w_min_nz, 1.0, config.pole_spacing);

    // Select representative responses for FastVF pole identification:
    // all P diagonal entries + highest-energy off-diagonal entries up to `max_id_responses`
    let mut selected_entries: Vec<usize> = (0..n_ports).map(|i| i * n_ports + i).collect();
    let mut off_energies: Vec<(usize, f64)> = Vec::new();
    for r in 0..n_ports {
        for c in 0..n_ports {
            if r == c {
                continue;
            }
            let idx = r * n_ports + c;
            let energy: f64 = mats.iter().map(|m| m[idx].norm_sqr()).sum();
            off_energies.push((idx, energy));
        }
    }
    off_energies.sort_by(|a, b| b.1.total_cmp(&a.1));
    let remaining = config
        .max_id_responses
        .saturating_sub(selected_entries.len());
    for &(idx, _) in off_energies.iter().take(remaining) {
        selected_entries.push(idx);
    }

    // Fast Relaxed Vector Fitting pole relocation iterations (Deschrijver QR projection + column scaling)
    for _iter in 0..config.iterations {
        let m_dim = total_state_dim(&poles);
        let n_basis = m_dim + 1;
        let n_cols_loc = 2 * n_basis;
        let n_rows_loc = 2 * n_f;
        if n_rows_loc < n_cols_loc {
            break;
        }

        let mut phi: Vec<Vec<Complex64>> = vec![vec![Complex64::ZERO; m_dim]; n_f];
        for fi in 0..n_f {
            eval_basis_at(&poles, omegas[fi], &mut phi[fi]);
        }

        let compute_r22 = |entry_idx: usize| -> Option<Vec<f64>> {
            let energy: f64 = mats.iter().map(|m| m[entry_idx].norm_sqr()).sum();
            let weight = 1.0 / (energy / n_f as f64).sqrt().max(1e-3);
            let mut loc_mat = vec![0.0_f64; n_rows_loc * n_cols_loc];

            for fi in 0..n_f {
                let fval = mats[fi][entry_idx];
                let r_re = 2 * fi;
                let r_im = 2 * fi + 1;

                for c in 0..m_dim {
                    let b = phi[fi][c];
                    loc_mat[r_re * n_cols_loc + c] = weight * b.re;
                    loc_mat[r_im * n_cols_loc + c] = weight * b.im;
                }
                loc_mat[r_re * n_cols_loc + m_dim] = weight;
                loc_mat[r_im * n_cols_loc + m_dim] = 0.0;

                for c in 0..m_dim {
                    let prod = fval * phi[fi][c];
                    loc_mat[r_re * n_cols_loc + n_basis + c] = -weight * prod.re;
                    loc_mat[r_im * n_cols_loc + n_basis + c] = -weight * prod.im;
                }
                loc_mat[r_re * n_cols_loc + n_basis + m_dim] = -weight * fval.re;
                loc_mat[r_im * n_cols_loc + n_basis + m_dim] = -weight * fval.im;
            }

            let qr = HouseholderQr::factor(n_rows_loc, n_cols_loc, &loc_mat).ok()?;
            let r_full = qr.r_matrix();
            let mut r22 = Vec::with_capacity(n_basis * n_basis);
            for rr in 0..n_basis {
                for cc in 0..n_basis {
                    r22.push(r_full[(n_basis + rr) * n_cols_loc + (n_basis + cc)]);
                }
            }
            Some(r22)
        };

        let r22_blocks: Vec<Vec<f64>> = if crate::par_enabled() && selected_entries.len() >= 4 {
            selected_entries
                .par_iter()
                .filter_map(|&entry_idx| compute_r22(entry_idx))
                .collect()
        } else {
            selected_entries
                .iter()
                .filter_map(|&entry_idx| compute_r22(entry_idx))
                .collect()
        };

        let mut stacked_a: Vec<f64> =
            Vec::with_capacity((r22_blocks.len() * n_basis + 1) * n_basis);
        let mut stacked_b: Vec<f64> = Vec::with_capacity(r22_blocks.len() * n_basis + 1);
        for r22 in r22_blocks {
            stacked_a.extend_from_slice(&r22);
            stacked_b.resize(stacked_b.len() + n_basis, 0.0);
        }

        // Relaxation constraint row
        let relax_scale = (selected_entries.len() as f64).sqrt();
        for c in 0..m_dim {
            let sum_re: f64 = phi.iter().map(|row| row[c].re).sum();
            stacked_a.push(relax_scale * sum_re / n_f as f64);
        }
        stacked_a.push(relax_scale * 1.0);
        stacked_b.push(relax_scale * 1.0);

        let n_stack_rows = stacked_b.len();
        if n_stack_rows < n_basis {
            break;
        }
        let col_scales = normalize_columns(n_stack_rows, n_basis, &mut stacked_a);
        let Ok(qr_global) = HouseholderQr::factor(n_stack_rows, n_basis, &stacked_a) else {
            break;
        };
        let Ok(mut sol) = qr_global.solve_lstsq(&stacked_b, 1e-12) else {
            break;
        };
        for c in 0..n_basis {
            sol[c] *= col_scales[c];
        }

        let c_tilde = &sol[..m_dim];
        let mut d_tilde = sol[m_dim];
        if d_tilde.abs() < 1e-8 {
            d_tilde = if d_tilde >= 0.0 { 1e-8 } else { -1e-8 };
        }
        let h_mat = pole_relocation_matrix(&poles, c_tilde, d_tilde);
        if let Ok(new_eigs) = real_eigenvalues(m_dim, &h_mat) {
            let candidate = eigenvalues_to_stable_poles(&new_eigs);
            if !candidate.is_empty() {
                poles = candidate;
            }
        }
    }

    // Final residue & feedthrough solve for ALL `P x P` entries sharing the converged common poles.
    // For baseband networks (f_min <= 10 MHz) with `enforce_dc`, use exact equality elimination
    // `D = S_dc - sum_c phi_c(0) * x_c` (cf. scikit-rf `vectorFitting.py`) so `S_fit(0) == S_dc`
    // to machine precision without distorting high-frequency conditioning.
    let m_dim = total_state_dim(&poles);
    let exact_dc = config.enforce_dc && s_net.freqs_hz[0] <= 10e6 && freqs[0] == 0.0 && n_f >= 2;

    let mut d_mat = vec![0.0_f64; n_ports * n_ports];
    let mut residues = vec![vec![Complex64::ZERO; n_ports * n_ports]; poles.len()];
    let mut basis_row = vec![Complex64::ZERO; m_dim];

    if exact_dc {
        let mut phi0 = vec![Complex64::ZERO; m_dim];
        eval_basis_at(&poles, 0.0, &mut phi0);

        let n_nz = n_f - 1;
        let n_rows = 2 * n_nz;
        let mut a_res = vec![0.0_f64; n_rows * m_dim];
        for (fi, &omega) in omegas.iter().enumerate().take(n_f).skip(1) {
            eval_basis_at(&poles, omega, &mut basis_row);
            let r_re = 2 * (fi - 1);
            let r_im = r_re + 1;
            for c in 0..m_dim {
                a_res[r_re * m_dim + c] = basis_row[c].re - phi0[c].re;
                a_res[r_im * m_dim + c] = basis_row[c].im;
            }
        }
        let qr_res = HouseholderQr::factor(n_rows, m_dim, &a_res)?;
        let n_entries = n_ports * n_ports;
        let solve_entry = |entry: usize| -> Result<(f64, Vec<f64>), FitError> {
            let s_dc = mats[0][entry].re;
            let mut rhs = vec![0.0_f64; n_rows];
            for (fi, mat_f) in mats.iter().enumerate().take(n_f).skip(1) {
                let r_re = 2 * (fi - 1);
                rhs[r_re] = mat_f[entry].re - s_dc;
                rhs[r_re + 1] = mat_f[entry].im;
            }
            let coeff = qr_res.solve_lstsq(&rhs, 1e-12)?;
            let mut dc_res_sum = 0.0_f64;
            for c in 0..m_dim {
                dc_res_sum += phi0[c].re * coeff[c];
            }
            Ok((s_dc - dc_res_sum, coeff))
        };

        let solved: Vec<(f64, Vec<f64>)> = if crate::par_enabled() && n_entries >= 16 {
            (0..n_entries)
                .into_par_iter()
                .map(solve_entry)
                .collect::<Result<Vec<_>, FitError>>()?
        } else {
            (0..n_entries)
                .map(solve_entry)
                .collect::<Result<Vec<_>, FitError>>()?
        };

        for (entry, (d_val, coeff)) in solved.into_iter().enumerate() {
            d_mat[entry] = d_val;
            let mut c = 0;
            for (p_idx, &pole) in poles.iter().enumerate() {
                match pole {
                    Pole::Real(_) => {
                        residues[p_idx][entry] = Complex64::new(coeff[c] * w_scale, 0.0);
                        c += 1;
                    }
                    Pole::ConjPair { .. } => {
                        residues[p_idx][entry] =
                            Complex64::new(coeff[c] * w_scale, coeff[c + 1] * w_scale);
                        c += 2;
                    }
                }
            }
        }
    } else {
        let n_basis = m_dim + 1;
        let n_rows = 2 * n_f;
        let mut a_res = vec![0.0_f64; n_rows * n_basis];
        let dc_weight = if config.enforce_dc && has_measured_dc {
            3.0
        } else {
            1.0
        };
        for fi in 0..n_f {
            eval_basis_at(&poles, omegas[fi], &mut basis_row);
            let w = if freqs[fi] == 0.0 { dc_weight } else { 1.0 };
            for c in 0..m_dim {
                a_res[(2 * fi) * n_basis + c] = w * basis_row[c].re;
                a_res[(2 * fi + 1) * n_basis + c] = w * basis_row[c].im;
            }
            a_res[(2 * fi) * n_basis + m_dim] = w;
            a_res[(2 * fi + 1) * n_basis + m_dim] = 0.0;
        }
        let qr_res = HouseholderQr::factor(n_rows, n_basis, &a_res)?;
        let n_entries = n_ports * n_ports;
        let solve_entry = |entry: usize| -> Result<Vec<f64>, FitError> {
            let mut rhs = vec![0.0_f64; n_rows];
            for fi in 0..n_f {
                let w = if freqs[fi] == 0.0 { dc_weight } else { 1.0 };
                rhs[2 * fi] = w * mats[fi][entry].re;
                rhs[2 * fi + 1] = w * mats[fi][entry].im;
            }
            Ok(qr_res.solve_lstsq(&rhs, 1e-12)?)
        };

        let solved: Vec<Vec<f64>> = if crate::par_enabled() && n_entries >= 16 {
            (0..n_entries)
                .into_par_iter()
                .map(solve_entry)
                .collect::<Result<Vec<_>, FitError>>()?
        } else {
            (0..n_entries)
                .map(solve_entry)
                .collect::<Result<Vec<_>, FitError>>()?
        };

        for (entry, coeff) in solved.into_iter().enumerate() {
            let mut c = 0;
            for (p_idx, &pole) in poles.iter().enumerate() {
                match pole {
                    Pole::Real(_) => {
                        residues[p_idx][entry] = Complex64::new(coeff[c] * w_scale, 0.0);
                        c += 1;
                    }
                    Pole::ConjPair { .. } => {
                        residues[p_idx][entry] =
                            Complex64::new(coeff[c] * w_scale, coeff[c + 1] * w_scale);
                        c += 2;
                    }
                }
            }
            d_mat[entry] = coeff[m_dim];
        }
    }

    // Unscale poles back to rad/s
    let unscaled_poles: Vec<Pole> = poles
        .into_iter()
        .map(|p| match p {
            Pole::Real(re) => Pole::Real(re * w_scale),
            Pole::ConjPair { re, im } => Pole::ConjPair {
                re: re * w_scale,
                im: im * w_scale,
            },
        })
        .collect();

    let mut model = RationalModel {
        num_ports: n_ports,
        z_ref: target_z,
        poles: unscaled_poles,
        d: d_mat,
        residues,
        report: FitReport {
            num_ports: n_ports,
            num_poles_states: m_dim,
            rms_error: 0.0,
            max_abs_error: 0.0,
            passivity: PassivityReport::default(),
        },
    };

    // Passivity check & optional enforcement
    let pass_rep = check_and_enforce_passivity(&mut model, &freqs, config.enforce_passivity);

    // Measure final fitting error on the sampled frequency grid (ordered reduction for bit-determinism)
    let eval_freq_err = |(fi, &f_hz): (usize, &f64)| -> (f64, f64, usize) {
        let s_fit = model.eval_at(Complex64::new(0.0, 2.0 * PI * f_hz));
        let mut f_sum_sq = 0.0_f64;
        let mut f_max = 0.0_f64;
        for k in 0..(n_ports * n_ports) {
            let err = (s_fit[k] - mats[fi][k]).abs();
            f_sum_sq += err * err;
            f_max = f_max.max(err);
        }
        (f_sum_sq, f_max, n_ports * n_ports)
    };
    let per_freq_errs: Vec<(f64, f64, usize)> =
        if crate::par_enabled() && freqs.len() >= 32 && n_ports >= 4 {
            freqs.par_iter().enumerate().map(eval_freq_err).collect()
        } else {
            freqs.iter().enumerate().map(eval_freq_err).collect()
        };
    let mut sum_sq = 0.0_f64;
    let mut max_err = 0.0_f64;
    let mut count = 0usize;
    for (fsq, fmx, fcnt) in per_freq_errs {
        sum_sq += fsq;
        max_err = max_err.max(fmx);
        count += fcnt;
    }
    let rms_error = if count > 0 {
        (sum_sq / count as f64).sqrt()
    } else {
        0.0
    };

    model.report = FitReport {
        num_ports: n_ports,
        num_poles_states: m_dim,
        rms_error,
        max_abs_error: max_err,
        passivity: pass_rep,
    };

    Ok(model)
}
