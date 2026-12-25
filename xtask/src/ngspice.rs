// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use serde::Serialize;

#[derive(Serialize)]
struct BuildInfo {
    source_dir: String,
    binary_path: String,
    version_output: String,
    cmake_options: Vec<String>,
    sha256: String,
}

fn find_ngspice_src(root: &Path) -> Result<PathBuf, String> {
    if let Ok(env_path) = std::env::var("SISIM_NGSPICE_SRC") {
        let p = PathBuf::from(env_path);
        if p.join("CMakeLists.txt").exists() {
            return Ok(p);
        }
    }
    for candidate in ["references/ngspice", "references/ngspice-47"] {
        let p = root.join(candidate);
        if p.join("CMakeLists.txt").exists() {
            return Ok(p);
        }
    }
    Err("Could not find ngspice source with CMakeLists.txt under references/ngspice or references/ngspice-47".into())
}

fn compute_sha256(path: &Path) -> String {
    Command::new("sha256sum")
        .arg(path)
        .output()
        .ok()
        .filter(|o| o.status.success())
        .map(|o| {
            String::from_utf8_lossy(&o.stdout)
                .split_whitespace()
                .next()
                .unwrap_or("unknown")
                .to_string()
        })
        .unwrap_or_else(|| "unknown".into())
}

pub fn build_ngspice(root: &Path, jobs: usize, force: bool) -> Result<(), String> {
    let src_dir = find_ngspice_src(root)?;
    let out_root = root.join("target/ngspice-47");
    let build_dir = out_root.join("build");
    let install_dir = out_root.join("install");
    let bin_path = install_dir.join("bin/ngspice");

    if !force && bin_path.exists() {
        println!("Reference ngspice already built at {}", bin_path.display());
        return Ok(());
    }

    fs::create_dir_all(&build_dir).map_err(|e| format!("mkdir {}: {e}", build_dir.display()))?;
    fs::create_dir_all(&install_dir)
        .map_err(|e| format!("mkdir {}: {e}", install_dir.display()))?;

    let cmake_options = vec![
        "-DCMAKE_BUILD_TYPE=Release".to_string(),
        format!("-DCMAKE_INSTALL_PREFIX={}", install_dir.display()),
        "-DNGSPICE_ENABLE_X11=OFF".to_string(),
        "-DNGSPICE_WITH_FFTW3=OFF".to_string(),
        "-DNGSPICE_WITH_SNDFILE=OFF".to_string(),
        "-DNGSPICE_WITH_READLINE=none".to_string(),
        "-DNGSPICE_ENABLE_XSPICE=OFF".to_string(),
        "-DNGSPICE_ENABLE_CODEMODELS=OFF".to_string(),
        "-DNGSPICE_ENABLE_OSDI=OFF".to_string(),
        "-DNGSPICE_ENABLE_TESTS=OFF".to_string(),
        "-DNGSPICE_ENABLE_KLU=ON".to_string(),
        "-DNGSPICE_KLU_PROVIDER=bundled".to_string(),
    ];

    println!("Configuring ngspice from {}...", src_dir.display());
    let status = Command::new("cmake")
        .arg("-S")
        .arg(&src_dir)
        .arg("-B")
        .arg(&build_dir)
        .args(&cmake_options)
        .status()
        .map_err(|e| format!("failed to launch cmake: {e}"))?;
    if !status.success() {
        return Err(format!("cmake configure failed with status {status}"));
    }

    let capped_jobs = jobs.clamp(1, 32);
    println!("Building ngspice with -j {capped_jobs}...");
    let status = Command::new("cmake")
        .arg("--build")
        .arg(&build_dir)
        .arg("--parallel")
        .arg(capped_jobs.to_string())
        .status()
        .map_err(|e| format!("failed to build ngspice: {e}"))?;
    if !status.success() {
        return Err(format!("cmake build failed with status {status}"));
    }

    let status = Command::new("cmake")
        .arg("--install")
        .arg(&build_dir)
        .status()
        .map_err(|e| format!("failed to install ngspice: {e}"))?;
    if !status.success() {
        return Err(format!("cmake install failed with status {status}"));
    }

    if !bin_path.exists() {
        return Err(format!(
            "Expected ngspice binary missing at {}",
            bin_path.display()
        ));
    }

    let ver_out = Command::new(&bin_path)
        .arg("--version")
        .output()
        .map_err(|e| format!("failed to run ngspice --version: {e}"))?;
    let version_output = String::from_utf8_lossy(&ver_out.stdout).trim().to_string();
    let sha256 = compute_sha256(&bin_path);

    let info = BuildInfo {
        source_dir: src_dir.display().to_string(),
        binary_path: bin_path.display().to_string(),
        version_output: version_output.clone(),
        cmake_options,
        sha256: sha256.clone(),
    };
    let json = serde_json::to_string_pretty(&info)
        .map_err(|e| format!("serialize build-info.json: {e}"))?;
    fs::write(out_root.join("build-info.json"), json)
        .map_err(|e| format!("write build-info.json: {e}"))?;

    println!(
        "Built reference ngspice: {}\nSHA-256: {}\n{}",
        bin_path.display(),
        sha256,
        version_output.lines().next().unwrap_or("")
    );
    Ok(())
}
