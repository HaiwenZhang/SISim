// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use sisim::{
    BackendKind, NativeSolver, OutputFormat, RunConfig, run_netlist, run_netlist_to_memory,
};
use sisim_wave::{
    Waveforms, compare_waveforms, edge_crossing_time, interpolate_at, read_raw_file,
    validate_waveforms,
};

use crate::analytic::{rc_ramp_step, rl_inductor_voltage, rlc_ramp_step};
use crate::case::{CaseSpec, CheckSpec};

fn find_col<'a>(wave: &'a Waveforms, name: &str) -> Result<&'a [f64], String> {
    wave.column_by_name(name).ok_or_else(|| {
        let avail: Vec<&str> = wave.columns.iter().map(|c| c.name.as_str()).collect();
        format!("probe '{name}' not found in waveform (available: {avail:?})")
    })
}

fn find_ngspice_bin(case_dir: &Path) -> Option<PathBuf> {
    let mut dir = Some(case_dir);
    while let Some(d) = dir {
        let cand = d.join("target/ngspice-47/install/bin/ngspice");
        if cand.is_file() {
            return Some(cand);
        }
        dir = d.parent();
    }
    None
}

pub fn run_check(
    check: &CheckSpec,
    case_dir: &Path,
    spec: &CaseSpec,
    wave: &Waveforms,
) -> Result<(), String> {
    match check {
        CheckSpec::AnalyticDc {
            probe,
            expected,
            tol,
        } => {
            let col = find_col(wave, probe)?;
            let got = *col.last().ok_or("empty probe column")?;
            let diff = (got - expected).abs();
            if diff > *tol {
                return Err(format!(
                    "analytic_dc '{probe}': got {got:.6e}, expected {expected:.6e} (diff {diff:.3e} > tol {tol:.3e})"
                ));
            }
            Ok(())
        }
        CheckSpec::AnalyticRcStep {
            probe,
            v_init,
            v_final,
            tau,
            t_start,
            tr,
            tol,
        } => {
            let col = find_col(wave, probe)?;
            let mut max_err = 0.0_f64;
            let mut max_t = 0.0_f64;
            for (&t, &v) in wave.time.iter().zip(col.iter()) {
                let exp = rc_ramp_step(t, *v_init, *v_final, *tau, *t_start, *tr);
                let err = (v - exp).abs();
                if err > max_err {
                    max_err = err;
                    max_t = t;
                }
            }
            if max_err > *tol {
                return Err(format!(
                    "analytic_rc_step '{probe}': max err {max_err:.3e} V at t={max_t:.3e}s > tol {tol:.3e} V"
                ));
            }
            Ok(())
        }
        CheckSpec::AnalyticRlStep {
            probe,
            v_step,
            tau,
            t_start,
            tr,
            tol,
        } => {
            let col = find_col(wave, probe)?;
            let mut max_err = 0.0_f64;
            let mut max_t = 0.0_f64;
            for (&t, &v) in wave.time.iter().zip(col.iter()) {
                let exp = rl_inductor_voltage(t, *v_step, *tau, *t_start, *tr);
                let err = (v - exp).abs();
                if err > max_err {
                    max_err = err;
                    max_t = t;
                }
            }
            if max_err > *tol {
                return Err(format!(
                    "analytic_rl_step '{probe}': max err {max_err:.3e} V at t={max_t:.3e}s > tol {tol:.3e} V"
                ));
            }
            Ok(())
        }
        CheckSpec::AnalyticRlcStep {
            probe,
            v_final,
            r,
            l,
            c,
            t_start,
            tr,
            tol,
        } => {
            let col = find_col(wave, probe)?;
            let mut max_err = 0.0_f64;
            let mut max_t = 0.0_f64;
            for (&t, &v) in wave.time.iter().zip(col.iter()) {
                let exp = rlc_ramp_step(t, *v_final, *r, *l, *c, *t_start, *tr);
                let err = (v - exp).abs();
                if err > max_err {
                    max_err = err;
                    max_t = t;
                }
            }
            if max_err > *tol {
                return Err(format!(
                    "analytic_rlc_step '{probe}': max err {max_err:.3e} V at t={max_t:.3e}s > tol {tol:.3e} V"
                ));
            }
            Ok(())
        }
        CheckSpec::AnalyticTlineMatched {
            src_probe,
            tx_probe,
            rx_probe,
            td,
            tol_v,
            tol_t,
        } => {
            let src = find_col(wave, src_probe)?;
            let tx = find_col(wave, tx_probe)?;
            let rx = find_col(wave, rx_probe)?;
            let mut max_tx_err = 0.0_f64;
            let mut max_rx_err = 0.0_f64;
            for (i, &t) in wave.time.iter().enumerate() {
                let exp_tx = 0.5 * src[i];
                max_tx_err = max_tx_err.max((tx[i] - exp_tx).abs());
                let src_del = interpolate_at(&wave.time, src, t - td).unwrap_or(src[0]);
                let exp_rx = 0.5 * src_del;
                max_rx_err = max_rx_err.max((rx[i] - exp_rx).abs());
            }
            if max_tx_err > *tol_v {
                return Err(format!(
                    "analytic_tline_matched tx err {max_tx_err:.3e} V > tol {tol_v:.3e} V"
                ));
            }
            if max_rx_err > *tol_v {
                return Err(format!(
                    "analytic_tline_matched rx err {max_rx_err:.3e} V > tol {tol_v:.3e} V"
                ));
            }

            // Verify midpoint edge crossing delay |t_rx - t_tx - td| <= tol_t
            let tx_min = tx.iter().copied().fold(f64::INFINITY, f64::min);
            let tx_max = tx.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            if tx_max - tx_min > 0.1 {
                let mid = 0.5 * (tx_min + tx_max);
                let rising = tx[0] < mid;
                if let (Some(t_tx), Some(t_rx)) = (
                    edge_crossing_time(&wave.time, tx, mid, 0.0, rising),
                    edge_crossing_time(&wave.time, rx, mid, 0.0, rising),
                ) {
                    let delay_err = ((t_rx - t_tx) - td).abs();
                    if delay_err > *tol_t {
                        return Err(format!(
                            "analytic_tline_matched delay err {delay_err:.3e} s > tol {tol_t:.3e} s (measured {:.3e} s, expected {td:.3e} s)",
                            t_rx - t_tx
                        ));
                    }
                }
            }
            Ok(())
        }
        CheckSpec::DualBackend { tol_v } => {
            let netlist_path = case_dir.join(&spec.netlist);
            let (ng_plots, _) =
                run_netlist_to_memory(&netlist_path, BackendKind::Ngspice, NativeSolver::Klu)
                    .map_err(|(_, diags)| {
                        format!("ngspice reference backend failed: {:?}", diags)
                    })?;
            let ng_wave = ng_plots
                .first()
                .ok_or("ngspice backend returned no waveform plots")?;
            validate_waveforms(ng_wave, None).map_err(|e| format!("ngspice invalid wave: {e}"))?;
            let report = compare_waveforms(ng_wave, wave)?;
            if report.overall_max_abs_diff > *tol_v {
                return Err(format!(
                    "dual_backend max_abs_diff = {:.3e} V > tol {:.3e} V",
                    report.overall_max_abs_diff, tol_v
                ));
            }
            Ok(())
        }
        CheckSpec::StepHalving {
            fine_netlist,
            tol_v,
        } => {
            let fine_path = case_dir.join(fine_netlist);
            let (fine_plots, _) =
                run_netlist_to_memory(&fine_path, BackendKind::Rust, NativeSolver::Klu)
                    .map_err(|(_, diags)| format!("fine netlist failed: {:?}", diags))?;
            let fine_wave = fine_plots.first().ok_or("fine netlist returned no plots")?;
            let report = compare_waveforms(fine_wave, wave)?;
            if report.overall_max_abs_diff > *tol_v {
                return Err(format!(
                    "step_halving max_abs_diff = {:.3e} V > tol {:.3e} V",
                    report.overall_max_abs_diff, tol_v
                ));
            }
            Ok(())
        }
        CheckSpec::FileEquivalence {
            other_netlist,
            tol_v,
        } => {
            let other_path = case_dir.join(other_netlist);
            let (other_plots, _) =
                run_netlist_to_memory(&other_path, BackendKind::Rust, NativeSolver::Klu)
                    .map_err(|(_, diags)| format!("other netlist failed: {:?}", diags))?;
            let other_wave = other_plots
                .first()
                .ok_or("other netlist returned no plots")?;
            let report = compare_waveforms(other_wave, wave)?;
            if report.overall_max_abs_diff > *tol_v {
                return Err(format!(
                    "file_equivalence max_abs_diff = {:.3e} V > tol {:.3e} V",
                    report.overall_max_abs_diff, tol_v
                ));
            }
            Ok(())
        }
        CheckSpec::DiffIdentity {
            pos,
            neg,
            diff,
            tol_v,
        } => {
            let vp = find_col(wave, pos)?;
            let vn = find_col(wave, neg)?;
            let vd = find_col(wave, diff)?;
            let mut max_err = 0.0_f64;
            for i in 0..wave.time.len() {
                let err = (vd[i] - (vp[i] - vn[i])).abs();
                if err > max_err {
                    max_err = err;
                }
            }
            if max_err > *tol_v {
                return Err(format!(
                    "diff_identity '{diff}' != '{pos}' - '{neg}': max err {max_err:.3e} V > tol {tol_v:.3e} V"
                ));
            }
            Ok(())
        }
        CheckSpec::AtTime {
            probe,
            t,
            expected,
            tol,
        } => {
            let col = find_col(wave, probe)?;
            let got = interpolate_at(&wave.time, col, *t)
                .ok_or_else(|| format!("cannot interpolate '{probe}' at t={t}"))?;
            let err = (got - expected).abs();
            if err > *tol {
                return Err(format!(
                    "at_time '{probe}' @ t={t:.3e}s: got {got:.6e} V, expected {expected:.6e} V (err {err:.3e} > tol {tol:.3e})"
                ));
            }
            Ok(())
        }
        CheckSpec::Bounds { probe, min, max } => {
            let col = find_col(wave, probe)?;
            let mut vmin = f64::INFINITY;
            let mut vmax = f64::NEG_INFINITY;
            for &v in col {
                vmin = vmin.min(v);
                vmax = vmax.max(v);
            }
            if vmin < *min || vmax > *max {
                return Err(format!(
                    "bounds '{probe}': got [{vmin:.6e}, {vmax:.6e}], expected within [{min:.6e}, {max:.6e}]"
                ));
            }
            Ok(())
        }
        CheckSpec::EdgeTime {
            probe,
            threshold,
            t_start,
            rising,
            t_expected,
            tol_t,
        } => {
            let col = find_col(wave, probe)?;
            let got = edge_crossing_time(&wave.time, col, *threshold, *t_start, *rising)
                .ok_or_else(|| {
                    format!(
                        "edge_time '{probe}': never crossed {threshold} ({}) after t={t_start:.3e}s",
                        if *rising { "rising" } else { "falling" }
                    )
                })?;
            let err = (got - t_expected).abs();
            if err > *tol_t {
                return Err(format!(
                    "edge_time '{probe}': got {got:.6e}s, expected {t_expected:.6e}s (err {err:.3e} > tol {tol_t:.3e})"
                ));
            }
            Ok(())
        }
        CheckSpec::MinSwing { probe, min_swing } => {
            let col = find_col(wave, probe)?;
            let mut vmin = f64::INFINITY;
            let mut vmax = f64::NEG_INFINITY;
            for &v in col {
                vmin = vmin.min(v);
                vmax = vmax.max(v);
            }
            let swing = vmax - vmin;
            if swing < *min_swing {
                return Err(format!(
                    "min_swing '{probe}': swing {swing:.4e} V < required {min_swing:.4e} V"
                ));
            }
            Ok(())
        }
        CheckSpec::NgspiceRawLoad => {
            use std::sync::atomic::{AtomicU64, Ordering};
            static RAW_TMP_COUNTER: AtomicU64 = AtomicU64::new(0);
            let run_id = RAW_TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
            let netlist_path = case_dir.join(&spec.netlist);
            let tmp_dir = std::env::temp_dir().join(format!(
                "sisim_testkit_raw_{}_{}",
                std::process::id(),
                run_id
            ));
            let cfg = RunConfig {
                backend: BackendKind::Rust,
                solver: NativeSolver::Klu,
                format: OutputFormat::Raw,
                out_dir: Some(tmp_dir.clone()),
                ngspice_bin: None,
                threads: 1,
            };
            let out = run_netlist(&netlist_path, &cfg).map_err(|(_, d)| {
                let _ = std::fs::remove_dir_all(&tmp_dir);
                format!("raw export run failed: {:?}", d)
            })?;
            let raw_path = out.output_files.first().ok_or_else(|| {
                let _ = std::fs::remove_dir_all(&tmp_dir);
                "no raw file written".to_string()
            })?;
            let plots = read_raw_file(raw_path).map_err(|e| {
                let _ = std::fs::remove_dir_all(&tmp_dir);
                format!("read_raw_file failed: {e}")
            })?;
            if plots.is_empty() {
                let _ = std::fs::remove_dir_all(&tmp_dir);
                return Err("read_raw_file returned zero plots".into());
            }
            for p in &plots {
                if let Err(e) = validate_waveforms(&p.to_waveforms(), None) {
                    let _ = std::fs::remove_dir_all(&tmp_dir);
                    return Err(format!("round-tripped raw failed validation: {e}"));
                }
            }

            if let Some(ng_bin) = find_ngspice_bin(case_dir) {
                let mut child = Command::new(&ng_bin)
                    .args(["-p", "-n"])
                    .stdin(Stdio::piped())
                    .stdout(Stdio::piped())
                    .stderr(Stdio::piped())
                    .spawn()
                    .map_err(|e| format!("failed to spawn ngspice: {e}"))?;
                {
                    let stdin = child.stdin.as_mut().ok_or("missing ngspice stdin")?;
                    writeln!(stdin, "load {}", raw_path.display())
                        .map_err(|e| format!("write to ngspice stdin failed: {e}"))?;
                    writeln!(stdin, "display")
                        .map_err(|e| format!("write to ngspice stdin failed: {e}"))?;
                    writeln!(stdin, "quit")
                        .map_err(|e| format!("write to ngspice stdin failed: {e}"))?;
                }
                let output = child
                    .wait_with_output()
                    .map_err(|e| format!("ngspice wait failed: {e}"))?;
                let stdout = String::from_utf8_lossy(&output.stdout);
                let stderr = String::from_utf8_lossy(&output.stderr);
                if !output.status.success()
                    || !stdout.contains("done.")
                    || stderr.contains("Error:")
                {
                    return Err(format!(
                        "ngspice failed to load binary raw '{}': status={:?}\nstdout={stdout}\nstderr={stderr}",
                        raw_path.display(),
                        output.status
                    ));
                }
            }
            let _ = std::fs::remove_dir_all(&tmp_dir);
            Ok(())
        }
        CheckSpec::BackendError { backend, code } => {
            let netlist_path = case_dir.join(&spec.netlist);
            let bk = match backend.as_str() {
                "ngspice" => BackendKind::Ngspice,
                _ => BackendKind::Rust,
            };
            match run_netlist_to_memory(&netlist_path, bk, NativeSolver::Klu) {
                Ok(_) => Err(format!(
                    "backend_error expected '{code}' on backend '{backend}', but simulation succeeded"
                )),
                Err((_, diags)) => {
                    if diags.iter().any(|d| d.code.0 == code) {
                        Ok(())
                    } else {
                        let got: Vec<&str> = diags.iter().map(|d| d.code.0).collect();
                        Err(format!(
                            "backend_error expected '{code}' on backend '{backend}', got codes {got:?}"
                        ))
                    }
                }
            }
        }
    }
}
