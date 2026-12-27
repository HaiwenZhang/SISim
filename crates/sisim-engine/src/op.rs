// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim_ir::{Options, SimJob};
use sisim_linalg::LinalgError;
use sisim_source::code::{E_DC_NO_CONVERGENCE, E_NON_FINITE};
use sisim_source::{Diagnostic, Origin};

use crate::circuit::EngineCircuit;
use crate::linalg::{LinearSolver, SolverKind};

#[derive(Debug, Clone)]
pub struct OpResult {
    pub sol: Vec<f64>,
    pub iterations: usize,
}

/// Run Newton-Raphson for fixed `(src_scale, extra_gmin)`.
#[allow(clippy::too_many_arguments, clippy::result_large_err)]
fn run_nr_dc(
    circuit: &mut EngineCircuit,
    solver: &mut LinearSolver,
    sol: &mut [f64],
    src_scale: f64,
    extra_gmin: f64,
    apply_ic: bool,
    options: &Options,
    max_iters: usize,
    origin: &Origin,
) -> Result<usize, Result<Diagnostic, ()>> {
    let n = circuit.num_vars;
    let mut next_sol = vec![0.0_f64; n];

    for iter in 1..=max_iters {
        let (csc, rhs) = circuit.assemble_dc(sol, src_scale, extra_gmin, apply_ic);
        if let Err(err) = solver.factor_or_refactor(&csc) {
            return match err {
                LinalgError::Singular { index } => Err(Ok(circuit.singular_diag(index, origin))),
                other => Err(Ok(Diagnostic::error(
                    sisim_source::code::E_SINGULAR_MATRIX,
                    format!("DC matrix factorization failed: {other}"),
                    origin.clone(),
                ))),
            };
        }
        if let Err(err) = solver.solve(&rhs, &mut next_sol) {
            return Err(Ok(Diagnostic::error(
                sisim_source::code::E_SINGULAR_MATRIX,
                format!("DC linear solve failed: {err}"),
                origin.clone(),
            )));
        }
        if next_sol.iter().any(|v| !v.is_finite()) {
            return Err(Ok(Diagnostic::error(
                E_NON_FINITE,
                "DC operating point produced NaN or infinite values",
                origin.clone(),
            )));
        }

        if !circuit.has_nonlinear {
            sol.copy_from_slice(&next_sol);
            return Ok(iter);
        }

        // Voltage-step damping on IBIS pad nodes to prevent overshooting steep clamp curves
        let mut max_raw_err = 0.0_f64;
        let mut converged = true;
        for i in 0..n {
            let dv = next_sol[i] - sol[i];
            let tol = if i < circuit.num_nodes {
                options.reltol * next_sol[i].abs().max(sol[i].abs()) + options.vntol
            } else {
                options.reltol * next_sol[i].abs().max(sol[i].abs()) + options.abstol
            };
            if dv.abs() > tol {
                converged = false;
            }
            if dv.abs() > max_raw_err {
                max_raw_err = dv.abs();
            }
        }

        // Damp large pad jumps (`> 0.35 V`) during Newton iteration
        let mut damp = 1.0_f64;
        for &pad_idx in &circuit.ibis_pad_vars {
            let dv = (next_sol[pad_idx] - sol[pad_idx]).abs();
            if dv > 0.35 {
                damp = damp.min(0.35 / dv);
            }
        }
        for device in &circuit.basic {
            converged =
                converged && device.converged(sol, &next_sol, options.reltol, options.abstol);
            damp = damp.min(device.damping(sol, &next_sol));
        }
        if damp < 1.0 {
            for i in 0..n {
                sol[i] += damp * (next_sol[i] - sol[i]);
            }
        } else {
            sol.copy_from_slice(&next_sol);
        }

        if converged && damp == 1.0 && iter >= 2 {
            return Ok(iter);
        }
    }

    Err(Err(()))
}

/// Solve DC operating point with damped Newton-Raphson -> gmin stepping -> source stepping.
pub fn solve_op(
    circuit: &mut EngineCircuit,
    solver: &mut LinearSolver,
    options: &Options,
    apply_ic: bool,
    origin: &Origin,
) -> Result<OpResult, Vec<Diagnostic>> {
    let mut sol = vec![0.0_f64; circuit.num_vars];

    // Seed initial guess with `.NODESET` and `.IC` (when enabled)
    for &(nid, val) in &circuit.nodeset {
        if !nid.is_ground() {
            sol[nid.index() - 1] = val;
        }
    }
    if apply_ic {
        for &(nid, val) in &circuit.ic {
            if !nid.is_ground() {
                sol[nid.index() - 1] = val;
            }
        }
    }
    // Seed IBIS internal power nodes to their reference voltages so initial NR guess is near equilibrium
    for ib in &circuit.ibis {
        for sup in [ib.sup_pu, ib.sup_pd, ib.sup_pc, ib.sup_gc]
            .into_iter()
            .flatten()
        {
            if !sup.0.is_ground() {
                sol[sup.0.index() - 1] = sup.1;
            }
        }
    }

    let mut total_iters = 0usize;

    // Strategy 1: Direct damped NR
    match run_nr_dc(
        circuit, solver, &mut sol, 1.0, 0.0, apply_ic, options, 80, origin,
    ) {
        Ok(it) => {
            return Ok(OpResult {
                sol,
                iterations: it,
            });
        }
        Err(Ok(diag)) => {
            // Hard matrix singularity on a purely linear circuit should fail immediately
            if !circuit.has_nonlinear {
                return Err(vec![diag]);
            }
        }
        Err(Err(())) => {
            total_iters += 80;
        }
    }

    // Strategy 2: Gmin stepping (`1e-3 -> 1e-12 -> 0`) for nonlinear convergence
    let gmin_steps = [1e-3, 1e-4, 1e-5, 1e-6, 1e-8, 1e-10, 1e-12, 0.0];
    let mut gmin_sol = sol.clone();
    let mut gmin_ok = true;
    for &g in &gmin_steps {
        match run_nr_dc(
            circuit,
            solver,
            &mut gmin_sol,
            1.0,
            g,
            apply_ic,
            options,
            60,
            origin,
        ) {
            Ok(it) => total_iters += it,
            Err(_) => {
                gmin_ok = false;
                break;
            }
        }
    }
    if gmin_ok {
        return Ok(OpResult {
            sol: gmin_sol,
            iterations: total_iters,
        });
    }

    // Strategy 3: Source stepping (`0.0 -> 1.0`) with light gmin
    let mut src_sol = vec![0.0_f64; circuit.num_vars];
    for step in 1..=10 {
        let s = (step as f64) / 10.0;
        let g = if step < 10 { 1e-9 } else { 0.0 };
        match run_nr_dc(
            circuit,
            solver,
            &mut src_sol,
            s,
            g,
            apply_ic,
            options,
            60,
            origin,
        ) {
            Ok(it) => total_iters += it,
            Err(Ok(diag)) => return Err(vec![diag]),
            Err(Err(())) => {
                return Err(vec![Diagnostic::error(
                    E_DC_NO_CONVERGENCE,
                    format!(
                        "DC operating point failed to converge (at source scale {:.1})",
                        s
                    ),
                    origin.clone(),
                )]);
            }
        }
    }

    Ok(OpResult {
        sol: src_sol,
        iterations: total_iters,
    })
}

/// Convenience helper: compile and solve DC operating point of a `SimJob`, returning `(node_name -> voltage)` map.
#[allow(clippy::type_complexity)]
pub fn solve_job_dcop(
    job: &SimJob,
    solver_kind: SolverKind,
) -> Result<(Vec<(String, f64)>, Vec<Diagnostic>), Vec<Diagnostic>> {
    let mut circuit = EngineCircuit::compile(job)?;
    let mut solver = LinearSolver::new(solver_kind);
    let res = solve_op(
        &mut circuit,
        &mut solver,
        &job.options,
        true,
        &job.analysis_origin,
    )?;
    let mut nodes = Vec::with_capacity(job.circuit.nodes.num_non_ground());
    for i in 1..job.circuit.nodes.num_nodes() {
        let name = job
            .circuit
            .nodes
            .name(sisim_ir::NodeId(i as u32))
            .to_string();
        nodes.push((name, res.sol[i - 1]));
    }
    Ok((nodes, circuit.warnings))
}
