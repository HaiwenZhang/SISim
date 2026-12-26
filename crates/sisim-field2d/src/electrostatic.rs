// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! 2D Boundary Element / Method of Moments (BEM/MoM) electrostatic Laplace solver:
//! - Exact conformal parallel-plate Green's function for dual-plane striplines (Collin)
//! - Exact image Green's function for single ground-plane microstrips
//! - Dielectric interface polarization panels (Wei, Harrington, Mautz & Sarkar, IEEE TMTT 1984)
//! - Extracts vacuum capacitance `C0`, external inductance `L_ext = mu0 * eps0 * C0^-1`,
//!   static dielectric capacitance `C_static`, and normalized perimeter current weights `J_hat`.

use std::f64::consts::PI;

use sisim_linalg::{DenseLu, DenseMatrix, SparseLu};

use crate::stackup::{CrossSectionProblem, Field2dError, ShapeSpec};

pub const EPS0: f64 = 8.854_187_812_8e-12;
pub const MU0: f64 = 4.0e-7 * PI;

/// 4-point Gauss-Legendre quadrature nodes in `[-1, 1]` and weights (sum = 2).
const GL4_X: [f64; 4] = [
    -0.861_136_311_594_052_6,
    -0.339_981_043_584_856_3,
    0.339_981_043_584_856_3,
    0.861_136_311_594_052_6,
];
const GL4_W: [f64; 4] = [
    0.347_854_845_137_453_85,
    0.652_145_154_862_546_1,
    0.652_145_154_862_546_1,
    0.347_854_845_137_453_85,
];

#[derive(Debug, Clone)]
pub struct Panel {
    pub x0: f64,
    pub y0: f64,
    pub x1: f64,
    pub y1: f64,
    pub xm: f64,
    pub ym: f64,
    pub len: f64,
    /// Outward unit normal `(nx, ny)` (for dielectric interfaces, points upward `+y`).
    pub nx: f64,
    pub ny: f64,
    /// `Some(cond_idx)` for conductor panels; `None` for dielectric interface panels.
    pub cond_idx: Option<usize>,
    /// Medium permittivity immediately outside the panel (for conductor panels: `eps_ext`).
    pub eps_ext: f64,
    /// Lower/upper dielectric permittivities for interface panels `(eps_below, eps_above)`.
    pub eps_below: f64,
    pub eps_above: f64,
}

#[derive(Debug, Clone)]
pub struct ElectrostaticResult {
    pub n_lines: usize,
    /// Vacuum Maxwell capacitance matrix `C0` (F/m, row-major `N x N`).
    pub c_vacuum: Vec<f64>,
    /// Static dielectric Maxwell capacitance matrix `C` (F/m, row-major `N x N`).
    pub c_static: Vec<f64>,
    /// External inductance matrix `L_ext = mu0 * eps0 * C0^-1` (H/m, row-major `N x N`).
    pub l_ext: Vec<f64>,
    /// Effective perimeter-crowding inverse widths `inv_w_eff[i * N + j] = sum_k J_hat_i(k) * J_hat_j(k) * l_k` (1/m).
    pub inv_w_eff: Vec<f64>,
    /// Effective dielectric loss tangent weighted by excess dielectric energy.
    pub effective_loss_tangent: f64,
    pub reference_freq_hz: f64,
}

#[derive(Debug, Clone, Copy)]
enum GroundGeom {
    SinglePlane { y_gnd: f64 },
    ParallelPlates { y_bot: f64, h: f64 },
}

/// Evaluate scaled potential kernel `K(r; r') = eps0 * G(r; r')` (dimensionless, positive near source).
#[inline]
fn kernel_potential(geom: GroundGeom, x: f64, y: f64, xp: f64, yp: f64) -> f64 {
    let dx = x - xp;
    let dy = y - yp;
    match geom {
        GroundGeom::SinglePlane { y_gnd } => {
            let r2 = (dx * dx + dy * dy).max(1e-36);
            let dy_img = y - (2.0 * y_gnd - yp);
            let r_img2 = (dx * dx + dy_img * dy_img).max(1e-36);
            -0.25 / PI * (r2 / r_img2).ln()
        }
        GroundGeom::ParallelPlates { y_bot, h } => {
            let s = PI / h;
            let u = (s * dx).abs();
            // Avoid overflow in cosh(u) for large |dx|/h:
            //   cosh(u) - cos(a) = 0.5*e^u * (1 - 2*e^-u*cos(a) + e^-2u)
            //   so ratio `(cosh(u) - cos(a)) / (cosh(u) - cos(b))` cancels `0.5*e^u` cleanly!
            let a = s * dy;
            let b = s * (y + yp - 2.0 * y_bot);
            if u > 20.0 {
                let em = (-u).exp();
                let num = 1.0 - 2.0 * em * a.cos() + em * em;
                let den = 1.0 - 2.0 * em * b.cos() + em * em;
                return -0.25 / PI * (num / den).ln();
            }
            let ch = u.cosh();
            let num = (ch - a.cos()).max(1e-36);
            let den = (ch - b.cos()).max(1e-36);
            -0.25 / PI * (num / den).ln()
        }
    }
}

/// Evaluate scaled vertical electric field `-d(eps0 * G)/dy` at `(x, y)` from unit charge at `(xp, yp)`.
#[inline]
fn kernel_ey(geom: GroundGeom, x: f64, y: f64, xp: f64, yp: f64) -> f64 {
    let dx = x - xp;
    let dy = y - yp;
    match geom {
        GroundGeom::SinglePlane { y_gnd } => {
            let r2 = (dx * dx + dy * dy).max(1e-36);
            let dy_img = y - (2.0 * y_gnd - yp);
            let r_img2 = (dx * dx + dy_img * dy_img).max(1e-36);
            (0.5 / PI) * (dy / r2 - dy_img / r_img2)
        }
        GroundGeom::ParallelPlates { y_bot, h } => {
            let s = PI / h;
            let u = (s * dx).abs();
            let a = s * dy;
            let b = s * (y + yp - 2.0 * y_bot);
            if u > 20.0 {
                let em = (-u).exp();
                let d1 = 2.0 * em * a.sin() / (1.0 - 2.0 * em * a.cos() + em * em);
                let d2 = 2.0 * em * b.sin() / (1.0 - 2.0 * em * b.cos() + em * em);
                return (0.25 / h) * (d1 - d2);
            }
            let ch = u.cosh();
            let d1 = a.sin() / (ch - a.cos()).max(1e-36);
            let d2 = b.sin() / (ch - b.cos()).max(1e-36);
            (0.25 / h) * (d1 - d2)
        }
    }
}

/// Integrate `eps0 * G(r_i; r')` over panel `p` using analytic self-singularity + 4-pt Gauss-Legendre.
fn integrate_potential_panel(geom: GroundGeom, xi: f64, yi: f64, p: &Panel, is_self: bool) -> f64 {
    if is_self {
        // Split off the exact logarithmic singularity `-(1/(2*pi)) * ln|r - r'|`:
        //   integral_{-L/2}^{L/2} -(1/(2*pi)) * ln|s| ds = -(L/(2*pi)) * (ln(L/2) - 1)
        let singular = -(p.len / (2.0 * PI)) * ((0.5 * p.len).ln() - 1.0);
        // Smooth remainder `K(r_i; r') + (1/(2*pi))*ln|r_i - r'|` integrated by 4-point GL
        let mut smooth = 0.0;
        let half_l = 0.5 * p.len;
        let hx = 0.5 * (p.x1 - p.x0);
        let hy = 0.5 * (p.y1 - p.y0);
        for q in 0..4 {
            let t = GL4_X[q];
            let xp = p.xm + t * hx;
            let yp = p.ym + t * hy;
            let r = (xi - xp).hypot(yi - yp).max(1e-18);
            let rem = kernel_potential(geom, xi, yi, xp, yp) + (0.5 / PI) * r.ln();
            smooth += GL4_W[q] * rem;
        }
        return singular + half_l * smooth;
    }

    let half_l = 0.5 * p.len;
    let hx = 0.5 * (p.x1 - p.x0);
    let hy = 0.5 * (p.y1 - p.y0);
    let mut sum = 0.0;
    for q in 0..4 {
        let t = GL4_X[q];
        let xp = p.xm + t * hx;
        let yp = p.ym + t * hy;
        sum += GL4_W[q] * kernel_potential(geom, xi, yi, xp, yp);
    }
    half_l * sum
}

/// Integrate vertical field `eps0 * E_y(r_i; r')` over panel `p` (4-point GL).
fn integrate_ey_panel(geom: GroundGeom, xi: f64, yi: f64, p: &Panel) -> f64 {
    let half_l = 0.5 * p.len;
    let hx = 0.5 * (p.x1 - p.x0);
    let hy = 0.5 * (p.y1 - p.y0);
    let mut sum = 0.0;
    for q in 0..4 {
        let t = GL4_X[q];
        let xp = p.xm + t * hx;
        let yp = p.ym + t * hy;
        sum += GL4_W[q] * kernel_ey(geom, xi, yi, xp, yp);
    }
    half_l * sum
}

/// Discretize a straight segment `(x0, y0) -> (x1, y1)` with cosine-clustered panels near corners.
#[allow(clippy::too_many_arguments)]
fn add_segmented_edge(
    panels: &mut Vec<Panel>,
    x0: f64,
    y0: f64,
    x1: f64,
    y1: f64,
    nx: f64,
    ny: f64,
    n_seg: usize,
    cond_idx: usize,
    problem: &CrossSectionProblem,
) {
    let n = n_seg.max(4);
    let eps_probe = 1e-8 * (x1 - x0).hypot(y1 - y0).max(1e-6);
    for k in 0..n {
        // Cosine clustering packs panels tightly at conductor corners where charge density is singular
        let s0 = 0.5 * (1.0 - (PI * (k as f64) / (n as f64)).cos());
        let s1 = 0.5 * (1.0 - (PI * ((k + 1) as f64) / (n as f64)).cos());
        let ax = x0 + s0 * (x1 - x0);
        let ay = y0 + s0 * (y1 - y0);
        let bx = x0 + s1 * (x1 - x0);
        let by = y0 + s1 * (y1 - y0);
        let xm = 0.5 * (ax + bx);
        let ym = 0.5 * (ay + by);
        let len = (bx - ax).hypot(by - ay);
        if len < 1e-14 {
            continue;
        }
        // Probe dielectric permittivity strictly outside the conductor face along outward normal
        let (er_ext, _, _) = problem.stack.dielectric_at(ym + eps_probe * ny);
        panels.push(Panel {
            x0: ax,
            y0: ay,
            x1: bx,
            y1: by,
            xm,
            ym,
            len,
            nx,
            ny,
            cond_idx: Some(cond_idx),
            eps_ext: er_ext,
            eps_below: er_ext,
            eps_above: er_ext,
        });
    }
}

/// Build conductor perimeter panels + graded dielectric interface panels (excluding conductor footprints).
fn build_bem_panels(
    problem: &CrossSectionProblem,
    include_dielectric_interfaces: bool,
) -> Vec<Panel> {
    let n_face = problem.options.panels_per_face.clamp(8, 32);
    let mut panels = Vec::new();
    let mut x_min = f64::INFINITY;
    let mut x_max = f64::NEG_INFINITY;
    let mut h_char = 100e-6_f64;

    for (ci, cond) in problem.signal_conductors.iter().enumerate() {
        let (bx0, bx1, by0, by1) = cond.shape.bbox(cond.origin_x, cond.origin_y);
        x_min = x_min.min(bx0);
        x_max = x_max.max(bx1);
        h_char = h_char.max((bx1 - bx0).max(by1 - by0));

        match cond.shape {
            ShapeSpec::Rectangle { width, height } => {
                let x0 = cond.origin_x - 0.5 * width;
                let x1 = cond.origin_x + 0.5 * width;
                let y0 = cond.origin_y;
                let y1 = cond.origin_y + height;
                let n_side = ((n_face as f64) * (height / width).clamp(0.35, 1.0)).round() as usize;
                add_segmented_edge(&mut panels, x0, y0, x1, y0, 0.0, -1.0, n_face, ci, problem);
                add_segmented_edge(&mut panels, x1, y0, x1, y1, 1.0, 0.0, n_side, ci, problem);
                add_segmented_edge(&mut panels, x1, y1, x0, y1, 0.0, 1.0, n_face, ci, problem);
                add_segmented_edge(&mut panels, x0, y1, x0, y0, -1.0, 0.0, n_side, ci, problem);
            }
            ShapeSpec::Trapezoid {
                bottom_width,
                top_width,
                height,
            } => {
                let xb0 = cond.origin_x - 0.5 * bottom_width;
                let xb1 = cond.origin_x + 0.5 * bottom_width;
                let xt0 = cond.origin_x - 0.5 * top_width;
                let xt1 = cond.origin_x + 0.5 * top_width;
                let y0 = cond.origin_y;
                let y1 = cond.origin_y + height;
                let n_side = (n_face / 2).max(4);
                // Right slanted edge outward normal
                let rdx = xt1 - xb1;
                let rdy = y1 - y0;
                let rlen = rdx.hypot(rdy).max(1e-14);
                let ldx = xb0 - xt0;
                let ldy = y0 - y1;
                let llen = ldx.hypot(ldy).max(1e-14);
                add_segmented_edge(
                    &mut panels,
                    xb0,
                    y0,
                    xb1,
                    y0,
                    0.0,
                    -1.0,
                    n_face,
                    ci,
                    problem,
                );
                add_segmented_edge(
                    &mut panels,
                    xb1,
                    y0,
                    xt1,
                    y1,
                    rdy / rlen,
                    -rdx / rlen,
                    n_side,
                    ci,
                    problem,
                );
                add_segmented_edge(&mut panels, xt1, y1, xt0, y1, 0.0, 1.0, n_face, ci, problem);
                add_segmented_edge(
                    &mut panels,
                    xt0,
                    y1,
                    xb0,
                    y0,
                    ldy / llen,
                    -ldx / llen,
                    n_side,
                    ci,
                    problem,
                );
            }
            ShapeSpec::Circle { radius } => {
                let n_circ = (2 * n_face).max(20);
                for k in 0..n_circ {
                    let a0 = 2.0 * PI * (k as f64) / (n_circ as f64);
                    let a1 = 2.0 * PI * ((k + 1) as f64) / (n_circ as f64);
                    let am = 0.5 * (a0 + a1);
                    let x0 = cond.origin_x + radius * a0.cos();
                    let y0 = cond.origin_y + radius * a0.sin();
                    let x1 = cond.origin_x + radius * a1.cos();
                    let y1 = cond.origin_y + radius * a1.sin();
                    let nx = am.cos();
                    let ny = am.sin();
                    let xm = 0.5 * (x0 + x1);
                    let ym = 0.5 * (y0 + y1);
                    let len = (x1 - x0).hypot(y1 - y0);
                    let (er_ext, _, _) = problem.stack.dielectric_at(ym + 1e-8 * radius * ny);
                    panels.push(Panel {
                        x0,
                        y0,
                        x1,
                        y1,
                        xm,
                        ym,
                        len,
                        nx,
                        ny,
                        cond_idx: Some(ci),
                        eps_ext: er_ext,
                        eps_below: er_ext,
                        eps_above: er_ext,
                    });
                }
            }
        }
    }

    if !include_dielectric_interfaces {
        return panels;
    }

    // Collect distinct horizontal dielectric interface y-levels where er changes across the interface
    let mut y_levels: Vec<f64> = Vec::new();
    for layer in &problem.stack.dielectric_layers {
        for y in [layer.y_bottom, layer.y_top] {
            // Skip ground plane elevations (potential is already zero there by Green's function)
            if problem
                .stack
                .bottom_ground_y
                .is_some_and(|yg| (y - yg).abs() < 1e-12)
            {
                continue;
            }
            if problem
                .stack
                .top_ground_y
                .is_some_and(|yg| (y - yg).abs() < 1e-12)
            {
                continue;
            }
            if !y_levels.iter().any(|&old| (old - y).abs() < 1e-11) {
                y_levels.push(y);
            }
        }
    }

    let h_ref = problem
        .stack
        .dielectric_layers
        .iter()
        .map(|l| (l.y_top - l.y_bottom).abs())
        .fold(h_char, f64::max);
    let margin = (8.0 * h_ref).max(4.0 * (x_max - x_min).max(h_char));
    let x_lo = x_min - margin;
    let x_hi = x_max + margin;

    for y_int in y_levels {
        let eps_probe = 1e-9 * h_ref.max(1e-6);
        let (er_below, _, _) = problem.stack.dielectric_at(y_int - eps_probe);
        let (er_above, _, _) = problem.stack.dielectric_at(y_int + eps_probe);
        if (er_above - er_below).abs() < 1e-6 {
            continue;
        }

        // Exclude horizontal intervals where any conductor intersects or sits directly on `y_int`
        let mut blocked: Vec<(f64, f64)> = Vec::new();
        for cond in &problem.signal_conductors {
            let (bx0, bx1, by0, by1) = cond.shape.bbox(cond.origin_x, cond.origin_y);
            if y_int >= by0 - 1e-11 && y_int <= by1 + 1e-11 {
                blocked.push((bx0, bx1));
            }
        }
        blocked.sort_by(|a, b| a.0.total_cmp(&b.0));

        // Build open intervals `[a, b]` along `y_int` outside conductor footprints
        let mut intervals: Vec<(f64, f64)> = Vec::new();
        let mut cursor = x_lo;
        for (b0, b1) in blocked {
            if b0 > cursor + 1e-12 {
                intervals.push((cursor, b0));
            }
            cursor = cursor.max(b1);
        }
        if x_hi > cursor + 1e-12 {
            intervals.push((cursor, x_hi));
        }

        // Discretize each open interval with geometric grading away from conductor edges
        for (ia, ib) in intervals {
            let span = ib - ia;
            let near_left = (ia - x_lo).abs() > 1e-11;
            let near_right = (x_hi - ib).abs() > 1e-11;
            let n_sub = if near_left && near_right {
                12usize
            } else {
                24usize
            };
            let mut xs = Vec::with_capacity(n_sub + 1);
            for k in 0..=n_sub {
                let u = (k as f64) / (n_sub as f64);
                let s = if near_left && near_right {
                    // Cluster at both ends (gap between coupled traces)
                    0.5 * (1.0 - (PI * u).cos())
                } else if near_left {
                    // Cluster near `ia` (conductor right edge), grow exponentially outward
                    u * u * u
                } else if near_right {
                    // Cluster near `ib` (conductor left edge)
                    1.0 - (1.0 - u).powi(3)
                } else {
                    u
                };
                xs.push(ia + s * span);
            }
            for k in 0..n_sub {
                let ax = xs[k];
                let bx = xs[k + 1];
                let len = bx - ax;
                if len < 1e-14 {
                    continue;
                }
                panels.push(Panel {
                    x0: ax,
                    y0: y_int,
                    x1: bx,
                    y1: y_int,
                    xm: 0.5 * (ax + bx),
                    ym: y_int,
                    len,
                    nx: 0.0,
                    ny: 1.0,
                    cond_idx: None,
                    eps_ext: er_above,
                    eps_below: er_below,
                    eps_above: er_above,
                });
            }
        }
    }

    panels
}

/// Assemble and solve the 2D BEM linear system for `N` unit-voltage excitations, returning
/// `(C_mat [N x N], sigma_solutions [N][num_panels])`.
fn solve_bem_capacitance(
    geom: GroundGeom,
    panels: &[Panel],
    n_cond: usize,
    uniform_er: Option<f64>,
) -> Result<(Vec<f64>, Vec<Vec<f64>>), Field2dError> {
    let m = panels.len();
    if m == 0 {
        return Err(Field2dError::InvalidGeometry(
            "no BEM panels generated".into(),
        ));
    }

    let mut a_mat = DenseMatrix::zeros(m, m);
    for (i, pi) in panels.iter().enumerate() {
        if pi.cond_idx.is_some() {
            // Conductor Dirichlet row: sum_j (eps0 * G_{ij}) * (sigma_j / eps0) = V_i
            // Solve directly for scaled total charge density `q_j = sigma_j / eps0` (V/m)
            for (j, pj) in panels.iter().enumerate() {
                let val = integrate_potential_panel(geom, pi.xm, pi.ym, pj, i == j);
                a_mat.set(i, j, val);
            }
        } else {
            // Dielectric interface row:
            //   0.5 * (er_below + er_above) * q_i + (er_above - er_below) * sum_{j != i} (eps0*Ey_{ij}) * q_j = 0
            let er_b = pi.eps_below;
            let er_a = pi.eps_above;
            let diff = er_a - er_b;
            for (j, pj) in panels.iter().enumerate() {
                if i == j {
                    a_mat.set(i, j, 0.5 * (er_b + er_a));
                } else {
                    let ey = integrate_ey_panel(geom, pi.xm, pi.ym, pj);
                    a_mat.set(i, j, diff * ey);
                }
            }
        }
    }

    let mut c_mat = vec![0.0_f64; n_cond * n_cond];
    let mut q_sols = Vec::with_capacity(n_cond);

    let mut lu = DenseLu::new();
    lu.factor_dense(&a_mat)
        .map_err(|e| Field2dError::LinearSolve(e.to_string()))?;

    for exc in 0..n_cond {
        let mut rhs = vec![0.0_f64; m];
        for (i, pi) in panels.iter().enumerate() {
            if pi.cond_idx == Some(exc) {
                rhs[i] = 1.0;
            }
        }
        let mut q = vec![0.0_f64; m];
        lu.solve(&rhs, &mut q)
            .map_err(|e| Field2dError::LinearSolve(e.to_string()))?;

        // Free charge on conductor `r`: Q_r = sum_{j in cond r} (eps0 * er_ext_j * q_j * len_j)
        for (j, pj) in panels.iter().enumerate() {
            if let Some(r) = pj.cond_idx {
                let er = uniform_er.unwrap_or(pj.eps_ext);
                c_mat[r * n_cond + exc] += EPS0 * er * q[j] * pj.len;
            }
        }
        q_sols.push(q);
    }

    // Symmetrize Maxwell capacitance matrix numerically `C = 0.5 * (C + C^T)`
    for r in 0..n_cond {
        for c in (r + 1)..n_cond {
            let avg = 0.5 * (c_mat[r * n_cond + c] + c_mat[c * n_cond + r]);
            c_mat[r * n_cond + c] = avg;
            c_mat[c * n_cond + r] = avg;
        }
    }

    Ok((c_mat, q_sols))
}

pub fn solve_electrostatics(
    problem: &CrossSectionProblem,
) -> Result<ElectrostaticResult, Field2dError> {
    let n = problem.signal_conductors.len();
    let geom = match (problem.stack.bottom_ground_y, problem.stack.top_ground_y) {
        (Some(yb), Some(yt)) if yt > yb => GroundGeom::ParallelPlates {
            y_bot: yb,
            h: yt - yb,
        },
        (Some(yg), None) => GroundGeom::SinglePlane { y_gnd: yg },
        (None, Some(yg)) => GroundGeom::SinglePlane { y_gnd: yg },
        _ => {
            return Err(Field2dError::InvalidGeometry(
                "layer stack must define at least one reference ground plane".into(),
            ));
        }
    };

    // 1. Vacuum solve (er = 1.0 everywhere, no dielectric interface panels needed) -> C0 & L_ext
    let vac_panels = build_bem_panels(problem, false);
    let (c_vacuum, q_vac) = solve_bem_capacitance(geom, &vac_panels, n, Some(1.0))?;

    // L_ext = mu0 * eps0 * C0^-1
    let mut c0_mat = DenseMatrix::zeros(n, n);
    for r in 0..n {
        for c in 0..n {
            c0_mat.set(r, c, c_vacuum[r * n + c]);
        }
    }
    let mut c0_lu = DenseLu::new();
    c0_lu
        .factor_dense(&c0_mat)
        .map_err(|err| Field2dError::LinearSolve(err.to_string()))?;
    let mut inv_c0 = vec![0.0_f64; n * n];
    let mut l_ext = vec![0.0_f64; n * n];
    for col in 0..n {
        let mut e = vec![0.0_f64; n];
        e[col] = 1.0;
        let mut x = vec![0.0_f64; n];
        c0_lu
            .solve(&e, &mut x)
            .map_err(|err| Field2dError::LinearSolve(err.to_string()))?;
        for row in 0..n {
            inv_c0[row * n + col] = x[row];
            l_ext[row * n + col] = MU0 * EPS0 * x[row];
        }
    }
    for r in 0..n {
        for c in (r + 1)..n {
            let avg = 0.5 * (l_ext[r * n + c] + l_ext[c * n + r]);
            l_ext[r * n + c] = avg;
            l_ext[c * n + r] = avg;
        }
    }

    // Extract normalized high-frequency perimeter current crowding weights from vacuum BEM solution!
    // Unit current on conductor `m` corresponds to linear combination of vacuum voltage solutions
    // `V_vec = C0^-1 * e_m` => `J_hat_m(panel k) = sum_u (C0^-1)[u, m] * (eps0 * q_vac[u][k])`.
    let m_vac = vac_panels.len();
    let mut j_hat = vec![vec![0.0_f64; m_vac]; n];
    for (m_idx, j_row) in j_hat.iter_mut().enumerate().take(n) {
        for (k, slot) in j_row.iter_mut().enumerate().take(m_vac) {
            let mut sum = 0.0;
            for u in 0..n {
                sum += inv_c0[u * n + m_idx] * (EPS0 * q_vac[u][k]);
            }
            *slot = sum;
        }
    }
    let mut inv_w_eff = vec![0.0_f64; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut acc = 0.0;
            for (k, pk) in vac_panels.iter().enumerate() {
                acc += j_hat[i][k] * j_hat[j][k] * pk.len;
            }
            inv_w_eff[i * n + j] = acc;
        }
    }

    // 2. Full inhomogeneous dielectric solve -> C_static
    let uniform_er_opt = if problem.stack.dielectric_layers.len() == 1
        && problem.stack.bottom_ground_y.is_some()
        && problem.stack.top_ground_y.is_some()
        && (problem.stack.dielectric_layers[0].y_bottom - problem.stack.bottom_ground_y.unwrap())
            .abs()
            < 1e-11
        && (problem.stack.dielectric_layers[0].y_top - problem.stack.top_ground_y.unwrap()).abs()
            < 1e-11
    {
        Some(problem.stack.dielectric_layers[0].er)
    } else {
        None
    };

    let c_static = if let Some(er_u) = uniform_er_opt {
        c_vacuum.iter().map(|&c| c * er_u).collect()
    } else {
        let full_panels = build_bem_panels(problem, true);
        let (c_mat, _) = solve_bem_capacitance(geom, &full_panels, n, None)?;
        c_mat
    };

    // Effective dielectric loss tangent (weighted over dielectric layers)
    let mut tan_num = 0.0;
    let mut tan_den = 0.0;
    let mut ref_fgd = 1.0e9_f64;
    for l in &problem.stack.dielectric_layers {
        let w = (l.y_top - l.y_bottom).abs() * (l.er - 1.0).max(0.0);
        if w > 0.0 {
            tan_num += w * l.loss_tangent;
            tan_den += w;
            ref_fgd = l.fgd_hz;
        }
    }
    let effective_loss_tangent = if tan_den > 0.0 {
        tan_num / tan_den
    } else {
        0.0
    };

    Ok(ElectrostaticResult {
        n_lines: n,
        c_vacuum,
        c_static,
        l_ext,
        inv_w_eff,
        effective_loss_tangent,
        reference_freq_hz: ref_fgd,
    })
}
