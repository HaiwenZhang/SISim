// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

static RUN_COUNTER: AtomicU64 = AtomicU64::new(0);

pub fn locate_ngspice(override_path: Option<&Path>) -> Result<PathBuf, String> {
    if let Some(p) = override_path {
        if p.exists() {
            return Ok(p.to_path_buf());
        }
        return Err(format!("ngspice binary not found at {}", p.display()));
    }
    if let Ok(env_p) = std::env::var("SISIM_NGSPICE_BIN") {
        let p = PathBuf::from(env_p);
        if p.exists() {
            return Ok(p);
        }
    }
    // Check workspace target/ngspice-47/install/bin/ngspice
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    if let Some(ws_root) = manifest_dir.parent().and_then(|p| p.parent()) {
        let built = ws_root.join("target/ngspice-47/install/bin/ngspice");
        if built.exists() {
            return Ok(built);
        }
    }
    if let Ok(cwd) = std::env::current_dir() {
        let built = cwd.join("target/ngspice-47/install/bin/ngspice");
        if built.exists() {
            return Ok(built);
        }
    }
    // Fallback to PATH
    if let Ok(out) = Command::new("which").arg("ngspice").output()
        && out.status.success()
    {
        let p = PathBuf::from(String::from_utf8_lossy(&out.stdout).trim());
        if p.exists() {
            return Ok(p);
        }
    }
    Err("reference ngspice binary not found; run `cargo xtask ngspice-build` first".into())
}

pub fn run_ngspice_batch(ngspice_bin: &Path, deck_text: &str) -> Result<PathBuf, String> {
    let id = RUN_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let tmp_dir = std::env::temp_dir().join("sisim-ngspice");
    fs::create_dir_all(&tmp_dir).map_err(|e| format!("create tmp dir: {e}"))?;
    let deck_path = tmp_dir.join(format!("deck_{pid}_{id}.cir"));
    let raw_path = tmp_dir.join(format!("out_{pid}_{id}.raw"));
    let _ = fs::remove_file(&raw_path);
    fs::write(&deck_path, deck_text).map_err(|e| format!("write deck: {e}"))?;

    let output = Command::new(ngspice_bin)
        .arg("-b")
        .arg("-r")
        .arg(&raw_path)
        .arg(&deck_path)
        .output()
        .map_err(|e| format!("failed to spawn ngspice: {e}"))?;

    let _ = fs::remove_file(&deck_path);

    if !output.status.success() || !raw_path.exists() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        let stdout = String::from_utf8_lossy(&output.stdout);
        return Err(format!(
            "ngspice exited with {}\nstdout:\n{}\nstderr:\n{}",
            output.status, stdout, stderr
        ));
    }

    Ok(raw_path)
}
