// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

pub mod analytic;
pub mod case;
pub mod check;

use std::fs;
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use sisim::{
    BackendKind, NativeSolver, install_pool, par_enabled, run_netlist_to_memory_with_threads,
};
use sisim_wave::validate_waveforms;

use crate::case::CaseSpec;
use crate::check::run_check;

#[derive(Debug, Default, Clone)]
pub struct RegressSummary {
    pub passed: usize,
    pub failed: usize,
    pub skipped: usize,
    pub failures: Vec<(String, String)>,
}

fn discover_case_tomls(dir: &Path, out: &mut Vec<PathBuf>) -> Result<(), String> {
    if !dir.exists() {
        return Ok(());
    }
    let mut entries: Vec<PathBuf> = fs::read_dir(dir)
        .map_err(|e| format!("cannot read '{}': {e}", dir.display()))?
        .filter_map(|e| e.ok().map(|x| x.path()))
        .collect();
    entries.sort();

    for path in entries {
        if path.is_dir() {
            discover_case_tomls(&path, out)?;
        } else if path
            .file_name()
            .and_then(|n| n.to_str())
            .is_some_and(|n| n == "case.toml" || n.ends_with(".case.toml"))
        {
            out.push(path);
        }
    }
    Ok(())
}

pub fn run_case_file(case_toml: &Path) -> Result<(), String> {
    run_case_file_with_threads(case_toml, 1)
}

pub fn run_case_file_with_threads(case_toml: &Path, threads: usize) -> Result<(), String> {
    let raw = fs::read_to_string(case_toml)
        .map_err(|e| format!("cannot read '{}': {e}", case_toml.display()))?;
    let spec: CaseSpec = toml::from_str(&raw)
        .map_err(|e| format!("invalid TOML in '{}': {e}", case_toml.display()))?;
    let case_dir = case_toml.parent().unwrap_or_else(|| Path::new("."));
    let netlist_path = case_dir.join(&spec.netlist);
    let backend = match spec.backend.as_str() {
        "ngspice" => BackendKind::Ngspice,
        _ => BackendKind::Rust,
    };

    let res =
        run_netlist_to_memory_with_threads(&netlist_path, backend, NativeSolver::Klu, threads);
    if spec.expect == "error" {
        match res {
            Ok(_) => {
                return Err(format!(
                    "expected error (code={:?}), but '{}' succeeded",
                    spec.error_code,
                    netlist_path.display()
                ));
            }
            Err((_, diags)) => {
                if let Some(expected_code) = &spec.error_code
                    && !diags.iter().any(|d| d.code.0 == expected_code)
                {
                    let got: Vec<&str> = diags.iter().map(|d| d.code.0).collect();
                    return Err(format!(
                        "expected error code '{expected_code}', got {got:?}"
                    ));
                }
                return Ok(());
            }
        }
    }

    let (plots, _stats) = res.map_err(|(sources, diags)| {
        let rendered: Vec<String> = diags.iter().map(|d| d.render(&sources)).collect();
        format!("simulation failed:\n{}", rendered.join("\n"))
    })?;
    let wave = plots
        .first()
        .ok_or_else(|| "simulation produced zero plots".to_string())?;
    validate_waveforms(wave, None).map_err(|e| format!("waveform validation failed: {e}"))?;

    for chk in &spec.checks {
        run_check(chk, case_dir, &spec, wave)?;
    }
    Ok(())
}

pub fn run_all_cases(cases_dir: &Path, filter: Option<&str>) -> Result<RegressSummary, String> {
    run_all_cases_with_jobs(cases_dir, filter, 0)
}

pub fn run_all_cases_with_jobs(
    cases_dir: &Path,
    filter: Option<&str>,
    jobs: usize,
) -> Result<RegressSummary, String> {
    let mut files = Vec::new();
    discover_case_tomls(cases_dir, &mut files)?;

    let mut summary = RegressSummary::default();
    let mut selected: Vec<(String, PathBuf)> = Vec::new();
    for path in files {
        let rel = path
            .strip_prefix(cases_dir)
            .unwrap_or(&path)
            .display()
            .to_string();
        if let Some(f) = filter
            && !rel.contains(f)
        {
            summary.skipped += 1;
            continue;
        }
        selected.push((rel, path));
    }

    let results: Vec<(String, Result<(), String>)> = install_pool(jobs, || {
        if selected.len() > 1 && par_enabled() {
            selected
                .par_iter()
                .map(|(rel, path)| (rel.clone(), run_case_file_with_threads(path, 1)))
                .collect()
        } else {
            selected
                .iter()
                .map(|(rel, path)| (rel.clone(), run_case_file_with_threads(path, 1)))
                .collect()
        }
    });

    for (rel, res) in results {
        match res {
            Ok(()) => {
                println!("  PASS  {rel}");
                summary.passed += 1;
            }
            Err(msg) => {
                eprintln!("  FAIL  {rel}\n        {msg}");
                summary.failed += 1;
                summary.failures.push((rel, msg));
            }
        }
    }
    Ok(summary)
}
