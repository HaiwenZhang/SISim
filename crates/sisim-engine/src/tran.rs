// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use sisim_ir::{IntegrationMethod, RunStats, SimJob, TranAnalysis};
use sisim_linalg::LinalgError;
use sisim_source::code::{E_IO_ERROR, E_NON_FINITE, E_TRAN_NO_CONVERGENCE};
use sisim_source::{Diagnostic, Origin};
use sisim_wave::{RunStatus, WaveHeader, WaveSink};

use crate::circuit::{EngineCircuit, StepMethod};
use crate::linalg::LinearSolver;
use crate::op::solve_op;

/// Solve one transient step `(t_next, method)` via Newton-Raphson (1 solve if linear).
/// Returns `Ok((iters, reused_factor))` or `Err(Option<Diagnostic>)` (`None` = retry with smaller step).
#[allow(clippy::too_many_arguments, clippy::result_large_err)]
fn solve_tran_step(
    circuit: &mut EngineCircuit,
    solver: &mut LinearSolver,
    sol_guess: &mut [f64],
    t_next: f64,
    method: StepMethod,
    can_reuse_linear_factor: bool,
    reltol: f64,
    vntol: f64,
    abstol: f64,
    origin: &Origin,
) -> Result<usize, Option<Diagnostic>> {
    let n = circuit.num_vars;
    let mut next_sol = vec![0.0_f64; n];

    if !circuit.has_nonlinear {
        let (csc, rhs) = circuit.assemble_tran(t_next, method, sol_guess);
        if !can_reuse_linear_factor && let Err(err) = solver.factor_or_refactor(&csc) {
            return match err {
                LinalgError::Singular { index } => Err(Some(circuit.singular_diag(index, origin))),
                other => Err(Some(Diagnostic::error(
                    sisim_source::code::E_SINGULAR_MATRIX,
                    format!("transient matrix factorization failed: {other}"),
                    origin.clone(),
                ))),
            };
        }
        if let Err(err) = solver.solve(&rhs, &mut next_sol) {
            return Err(Some(Diagnostic::error(
                sisim_source::code::E_SINGULAR_MATRIX,
                format!("transient linear solve failed: {err}"),
                origin.clone(),
            )));
        }
        if next_sol.iter().any(|v| !v.is_finite()) {
            return Err(Some(Diagnostic::error(
                E_NON_FINITE,
                format!("transient solution became non-finite at t={t_next:.6e}"),
                origin.clone(),
            )));
        }
        sol_guess.copy_from_slice(&next_sol);
        return Ok(1);
    }

    // Nonlinear circuit: damped Newton-Raphson
    const MAX_ITERS: usize = 30;
    for iter in 1..=MAX_ITERS {
        let (csc, rhs) = circuit.assemble_tran(t_next, method, sol_guess);
        if let Err(err) = solver.factor_or_refactor(&csc) {
            return match err {
                LinalgError::Singular { .. } => Err(None), // retry with smaller step
                other => Err(Some(Diagnostic::error(
                    sisim_source::code::E_SINGULAR_MATRIX,
                    format!("transient matrix factorization failed at t={t_next:.6e}: {other}"),
                    origin.clone(),
                ))),
            };
        }
        if solver.solve(&rhs, &mut next_sol).is_err() {
            return Err(None);
        }
        if next_sol.iter().any(|v| !v.is_finite()) {
            return Err(None);
        }

        let mut converged = true;
        for i in 0..n {
            let dv = (next_sol[i] - sol_guess[i]).abs();
            let tol = if i < circuit.num_nodes {
                reltol * next_sol[i].abs().max(sol_guess[i].abs()) + vntol
            } else {
                reltol * next_sol[i].abs().max(sol_guess[i].abs()) + abstol
            };
            if dv > tol {
                converged = false;
                break;
            }
        }

        // Mild step-limiting on IBIS pads during NR
        let mut damp = 1.0_f64;
        for &pad_idx in &circuit.ibis_pad_vars {
            let dv = (next_sol[pad_idx] - sol_guess[pad_idx]).abs();
            if dv > 0.5 {
                damp = damp.min(0.5 / dv);
            }
        }
        for device in &circuit.basic {
            converged = converged && device.converged(sol_guess, &next_sol, reltol, abstol);
            damp = damp.min(device.damping(sol_guess, &next_sol));
        }
        if damp < 1.0 {
            for i in 0..n {
                sol_guess[i] += damp * (next_sol[i] - sol_guess[i]);
            }
        } else {
            sol_guess.copy_from_slice(&next_sol);
        }

        if converged && damp == 1.0 {
            return Ok(iter);
        }
    }

    Err(None)
}

/// Execute full adaptive transient simulation and stream accepted time points into `sink`.
pub fn run_tran(
    job: &SimJob,
    tran: &TranAnalysis,
    circuit: &mut EngineCircuit,
    solver: &mut LinearSolver,
    sink: &mut dyn WaveSink,
) -> Result<RunStats, Vec<Diagnostic>> {
    let t_wall_start = std::time::Instant::now();
    let mut stats = RunStats {
        backend_name: "rust",
        warnings: std::mem::take(&mut circuit.warnings),
        ..Default::default()
    };

    // 1. Initial state: DCOP or UIC
    let mut sol = if tran.uic {
        let mut s = vec![0.0_f64; circuit.num_vars];
        for &(nid, val) in &circuit.ic {
            if !nid.is_ground() {
                s[nid.index() - 1] = val;
            }
        }
        for l in &circuit.inductors {
            if let Some(ic) = l.ic {
                s[l.br] = ic;
            }
        }
        for c in &circuit.capacitors {
            if let Some(ic) = c.ic {
                if !c.n1.is_ground() {
                    s[c.n1.index() - 1] = ic + EngineCircuit::node_v(&s, c.n2);
                } else if !c.n2.is_ground() {
                    s[c.n2.index() - 1] = -ic;
                }
            }
        }
        s
    } else {
        let op = solve_op(circuit, solver, &job.options, true, &job.analysis_origin)?;
        stats.nr_iterations += op.iterations;
        op.sol
    };

    circuit.init_from_dc(&sol, tran.uic);

    // 2. Initialize wave sink
    let columns = job.probes.iter().map(|p| p.column_info()).collect();
    let mut header = WaveHeader::new(job.title.clone(), columns);
    header.plotname = "Transient Analysis".to_string();
    header.job_label = job.label.clone();
    sink.begin(&header).map_err(|e| {
        vec![Diagnostic::error(
            E_IO_ERROR,
            format!("failed to initialize waveform sink: {e}"),
            job.analysis_origin.clone(),
        )]
    })?;

    let mut probe_buf = vec![0.0_f64; job.probes.len()];
    if tran.tstart <= tran.simstart {
        circuit.eval_probes(tran.simstart, &job.probes, &sol, &mut probe_buf);
        if let Err(e) = sink.push(tran.simstart, &probe_buf) {
            let _ = sink.finish(RunStatus::Failed);
            return Err(vec![Diagnostic::error(
                E_IO_ERROR,
                format!("failed to write t=0 waveform sample: {e}"),
                job.analysis_origin.clone(),
            )]);
        }
        stats.accepted_steps += 1;
    }

    // 3. Time-stepping configuration & breakpoints
    let max_step = |t: f64| {
        tran.segments
            .iter()
            .find(|(end, _)| *end > t)
            .map_or(tran.tstep, |(_, step)| *step)
            .min(tran.tmax.unwrap_or(f64::INFINITY))
            .max(1e-18)
    };
    let dt_max = max_step(tran.simstart);
    let smallest = tran.segments.iter().map(|s| s.1).fold(dt_max, f64::min);
    let dt_min = (tran.tstop * 1e-12).clamp(1e-18, (smallest * 1e-6).max(1e-18));
    let mut dt = (dt_max * 0.25).clamp(dt_min, dt_max);

    let mut breakpoints = circuit.collect_breakpoints(tran.simstart, tran.tstop);
    breakpoints.extend(tran.segments.iter().map(|(end, _)| *end));
    breakpoints.push(tran.tstart);
    breakpoints.sort_by(f64::total_cmp);
    let mut bp_idx = 0usize;

    let mut t = tran.simstart;
    let mut h_prev = 0.0_f64;
    let mut use_be_next = true; // Step 1 (and any High-Z topology switch) uses Backward Euler
    let mut last_linear_method: Option<StepMethod> = None;
    let mut sol_trial = vec![0.0_f64; circuit.num_vars];

    let eps_t = 1e-14 * tran.tstop.max(1e-9);
    let mut consecutive_rejects = 0usize;

    while t < tran.tstop - eps_t {
        let dt_max = max_step(t + eps_t);
        // Advance breakpoint index past current time `t`
        while bp_idx < breakpoints.len() && breakpoints[bp_idx] <= t + eps_t {
            bp_idx += 1;
        }
        let mut next_bp = breakpoints.get(bp_idx).copied().unwrap_or(tran.tstop);
        if let Some(dyn_bp) = circuit.next_dynamic_breakpoint(t + eps_t)
            && dyn_bp < next_bp
        {
            next_bp = dyn_bp;
        }

        // Clamp step to hit `next_bp` cleanly (avoid tiny sliver step right before breakpoint)
        let mut h = dt.min(dt_max);
        let dist_bp = next_bp - t;
        let hit_bp = if h >= dist_bp - eps_t {
            h = dist_bp;
            true
        } else if dist_bp < 1.25 * h {
            h = 0.5 * dist_bp;
            false
        } else {
            false
        };

        let t_next = t + h;
        let hz_switched = circuit.high_z_changed(t, t_next);
        let method = if use_be_next || hz_switched {
            StepMethod::BackwardEuler { h }
        } else {
            match job.options.method {
                IntegrationMethod::BackwardEuler => StepMethod::BackwardEuler { h },
                IntegrationMethod::Trap => StepMethod::Trapezoidal { h },
                IntegrationMethod::Gear => {
                    if h_prev > 0.0 {
                        StepMethod::Gear2 { h, h_prev }
                    } else {
                        StepMethod::BackwardEuler { h }
                    }
                }
            }
        };

        let can_reuse = !circuit.has_nonlinear
            && !hz_switched
            && last_linear_method.is_some_and(|lm| match (lm, method) {
                (StepMethod::BackwardEuler { h: h1 }, StepMethod::BackwardEuler { h: h2 })
                | (StepMethod::Trapezoidal { h: h1 }, StepMethod::Trapezoidal { h: h2 }) => {
                    (h1 - h2).abs() <= 1e-13 * h2
                }
                (
                    StepMethod::Gear2 { h: h1, h_prev: p1 },
                    StepMethod::Gear2 { h: h2, h_prev: p2 },
                ) => (h1 - h2).abs() <= 1e-13 * h2 && (p1 - p2).abs() <= 1e-13 * p2,
                _ => false,
            });

        circuit.prepare_tran_step(t_next, h);
        sol_trial.copy_from_slice(&sol);

        let step_res = solve_tran_step(
            circuit,
            solver,
            &mut sol_trial,
            t_next,
            method,
            can_reuse,
            job.options.reltol,
            job.options.vntol,
            job.options.abstol,
            &job.analysis_origin,
        );

        match step_res {
            Ok(iters) => {
                stats.nr_iterations += iters;
                if let Some(f) = circuit
                    .basic
                    .iter()
                    .filter_map(|d| d.crossing(&sol, &sol_trial))
                    .reduce(f64::min)
                    && h * f > dt_min
                    && consecutive_rejects < 8
                    && h * f + eps_t < h
                {
                    dt = h * f + eps_t;
                    stats.rejected_steps += 1;
                    consecutive_rejects += 1;
                    continue;
                }
                if !circuit.has_nonlinear {
                    last_linear_method = Some(method);
                }

                // LTE check (skip on High-Z topology discontinuities where d^2V/dt^2 is impulsive)
                let lte_ratio = if hz_switched {
                    0.0
                } else {
                    circuit.estimate_lte_ratio(
                        &sol_trial,
                        method,
                        job.options.reltol,
                        job.options.vntol,
                        job.options.abstol,
                        h_prev > 0.0 && !use_be_next,
                    )
                };
                if lte_ratio > 1.0 && h > dt_min * 1.5 && consecutive_rejects < 4 {
                    stats.rejected_steps += 1;
                    consecutive_rejects += 1;
                    let factor = (0.85 / lte_ratio.sqrt()).clamp(0.25, 0.7);
                    dt = (h * factor).max(dt_min);
                    last_linear_method = None;
                    continue;
                }

                // Accept step!
                consecutive_rejects = 0;
                circuit.accept_tran_step(t_next, method, &sol_trial);
                sol.copy_from_slice(&sol_trial);
                t = t_next;
                h_prev = h;
                // Keep one extra BE step immediately after a High-Z switch to damp impulse currents
                use_be_next = hz_switched;

                if t >= tran.tstart - eps_t {
                    circuit.eval_probes(t, &job.probes, &sol, &mut probe_buf);
                    if let Err(e) = sink.push(t, &probe_buf) {
                        let _ = sink.finish(RunStatus::Failed);
                        return Err(vec![Diagnostic::error(
                            E_IO_ERROR,
                            format!("failed to write waveform sample at t={t:.6e}: {e}"),
                            job.analysis_origin.clone(),
                        )]);
                    }
                    stats.accepted_steps += 1;
                }

                // Step-size adaptation for next step
                if !hit_bp {
                    if lte_ratio > 0.0 {
                        let grow = (0.9 / lte_ratio.powf(0.35)).clamp(0.8, 1.5);
                        dt = (h * grow).clamp(dt_min, dt_max);
                    } else {
                        dt = (h * 1.5).clamp(dt_min, dt_max);
                    }
                } else {
                    dt = dt.clamp(dt_min, dt_max);
                }
            }
            Err(Some(fatal_diag)) => {
                let _ = sink.finish(RunStatus::Failed);
                return Err(vec![fatal_diag]);
            }
            Err(None) => {
                // Step rejected due to NR failure -> cut step size and rollback
                stats.rejected_steps += 1;
                consecutive_rejects += 1;
                last_linear_method = None;
                let new_dt = h * 0.25;
                if new_dt < dt_min || consecutive_rejects > 16 {
                    let _ = sink.finish(RunStatus::Failed);
                    return Err(vec![Diagnostic::error(
                        E_TRAN_NO_CONVERGENCE,
                        format!(
                            "transient solver failed to converge at t={t:.6e} s (dt={h:.3e} s)"
                        ),
                        job.analysis_origin.clone(),
                    )]);
                }
                dt = new_dt;
            }
        }
    }

    sink.finish(RunStatus::Ok).map_err(|e| {
        vec![Diagnostic::error(
            E_IO_ERROR,
            format!("failed to finalize waveform sink: {e}"),
            job.analysis_origin.clone(),
        )]
    })?;

    stats.elapsed_secs = t_wall_start.elapsed().as_secs_f64();
    Ok(stats)
}
