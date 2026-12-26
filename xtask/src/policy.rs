// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};

fn layer_of(crate_name: &str) -> Option<u8> {
    match crate_name {
        "sisim-source" | "sisim-wave" | "sisim-linalg" | "sisim-ami-worker" => Some(0),
        "sisim-expr" | "sisim-netlist" | "sisim-touchstone" | "sisim-ibis" | "sisim-field2d" => {
            Some(1)
        }
        "sisim-ir" => Some(2),
        "sisim-elab" | "sisim-fit" => Some(3),
        "sisim-engine" | "sisim-ngspice" => Some(4),
        "sisim" | "sisim-cli" | "sisim-testkit" | "xtask" => Some(5),
        _ => None,
    }
}

fn collect_rs_files(dir: &Path, out: &mut Vec<PathBuf>) -> Result<(), String> {
    if !dir.exists() {
        return Ok(());
    }
    let entries = fs::read_dir(dir).map_err(|e| format!("read_dir {}: {e}", dir.display()))?;
    for entry in entries {
        let entry = entry.map_err(|e| format!("dir entry: {e}"))?;
        let path = entry.path();
        if path.is_dir() {
            let name = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
            if matches!(name, "target" | "references" | "out" | ".git") {
                continue;
            }
            collect_rs_files(&path, out)?;
        } else if path.extension().and_then(|s| s.to_str()) == Some("rs") {
            out.push(path);
        }
    }
    Ok(())
}

pub fn check_policy(root: &Path) -> Result<(), String> {
    let mut errors = Vec::new();

    // 1. SPDX headers on every .rs file in crates/ and xtask/
    let mut rs_files = Vec::new();
    collect_rs_files(&root.join("crates"), &mut rs_files)?;
    collect_rs_files(&root.join("xtask"), &mut rs_files)?;
    rs_files.sort();

    for file in &rs_files {
        let content =
            fs::read_to_string(file).map_err(|e| format!("read {}: {e}", file.display()))?;
        let first_line = content.lines().next().unwrap_or("");
        if !first_line.starts_with("// SPDX-License-Identifier:") {
            errors.push(format!(
                "Missing SPDX header in {}",
                file.strip_prefix(root).unwrap_or(file).display()
            ));
        }
        // Check KLU clean-room rule: no ngspice KLU file paths or LGPL notices in klu/
        let rel = file.strip_prefix(root).unwrap_or(file).to_string_lossy();
        if rel.contains("sisim-linalg/src/klu/") {
            if first_line != "// SPDX-License-Identifier: Apache-2.0" {
                errors.push(format!(
                    "KLU file {} must use pure Apache-2.0 SPDX header",
                    rel
                ));
            }
            if content.contains("LGPL") || content.contains("SuiteSparse") {
                errors.push(format!(
                    "KLU file {} must not contain LGPL/SuiteSparse copied references",
                    rel
                ));
            }
        }
    }

    // 2. Crate dependency layering rules
    let crates_dir = root.join("crates");
    let mut deps_map: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    if crates_dir.exists() {
        for entry in fs::read_dir(&crates_dir).map_err(|e| format!("read crates/: {e}"))? {
            let entry = entry.map_err(|e| format!("entry: {e}"))?;
            let manifest = entry.path().join("Cargo.toml");
            if !manifest.exists() {
                continue;
            }
            let text = fs::read_to_string(&manifest)
                .map_err(|e| format!("read {}: {e}", manifest.display()))?;
            let val: toml::Value =
                toml::from_str(&text).map_err(|e| format!("parse {}: {e}", manifest.display()))?;
            let pkg_name = val
                .get("package")
                .and_then(|p| p.get("name"))
                .and_then(|n| n.as_str())
                .ok_or_else(|| format!("missing package.name in {}", manifest.display()))?
                .to_string();
            // Enforce `#![forbid(unsafe_code)]` via `[lints] workspace = true` on every crate
            // except the isolated C-ABI FFI worker binary `sisim-ami-worker`.
            if pkg_name != "sisim-ami-worker" {
                let inherits_ws = val
                    .get("lints")
                    .and_then(|l| l.get("workspace"))
                    .and_then(|w| w.as_bool())
                    .unwrap_or(false);
                if !inherits_ws {
                    errors.push(format!(
                        "Crate {pkg_name} must inherit `[lints] workspace = true` (unsafe_code = forbid)"
                    ));
                }
            }
            let mut sisim_deps = BTreeSet::new();
            if let Some(deps) = val.get("dependencies").and_then(|d| d.as_table()) {
                for dep_name in deps.keys() {
                    if dep_name.starts_with("sisim") {
                        sisim_deps.insert(dep_name.clone());
                    }
                }
            }
            deps_map.insert(pkg_name, sisim_deps);
        }
    }

    for (pkg, deps) in &deps_map {
        let Some(pkg_layer) = layer_of(pkg) else {
            errors.push(format!("Unknown crate {pkg} not assigned to a layer"));
            continue;
        };
        for dep in deps {
            let Some(dep_layer) = layer_of(dep) else {
                errors.push(format!("Crate {pkg} depends on unknown sisim crate {dep}"));
                continue;
            };
            if dep_layer > pkg_layer {
                errors.push(format!(
                    "Layering violation: {pkg} (L{pkg_layer}) must not depend on {dep} (L{dep_layer})"
                ));
            }
            if pkg_layer == 0 {
                errors.push(format!(
                    "L0 violation: {pkg} must not depend on any sisim crate ({dep})"
                ));
            }
            if pkg_layer == 4 && (dep == "sisim-netlist" || dep == "sisim-elab") {
                errors.push(format!(
                    "Backend isolation violation: {pkg} must not depend on {dep}"
                ));
            }
            if (pkg == "sisim-engine" && dep == "sisim-ngspice")
                || (pkg == "sisim-ngspice" && dep == "sisim-engine")
            {
                errors.push(format!(
                    "Backends must not depend on each other: {pkg} -> {dep}"
                ));
            }
        }
    }

    // 3. Verify compat manifest parses cleanly
    let compat_path = root.join("compat/hspice-B-2008.09.toml");
    if compat_path.exists() {
        let text = fs::read_to_string(&compat_path)
            .map_err(|e| format!("read {}: {e}", compat_path.display()))?;
        let _: toml::Value =
            toml::from_str(&text).map_err(|e| format!("parse {}: {e}", compat_path.display()))?;
    }

    if errors.is_empty() {
        println!(
            "Policy check passed ({} Rust files, {} crates verified).",
            rs_files.len(),
            deps_map.len()
        );
        Ok(())
    } else {
        Err(format!(
            "Policy check failed:\n  - {}",
            errors.join("\n  - ")
        ))
    }
}
