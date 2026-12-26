// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! Parser for IBIS `[Define Package Model]` sections (standalone `.pkg` or embedded in `.ibs`).
//! Supports `[Pin Numbers]`, `[Model Data]` (`Banded_matrix`, `Sparse_matrix`, `Full_matrix`
//! for `[Resistance Matrix]`, `[Inductance Matrix]`, `[Capacitance Matrix]`), and per-pin stubs.

use std::path::Path;

use crate::parser::{IbisError, parse_ibis_number};

/// Matrix storage format in IBIS package models.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PkgMatrixKind {
    Full,
    Banded,
    Sparse,
}

/// Coupled or uncoupled RLC package model parsed from `[Define Package Model]`.
#[derive(Debug, Clone, Default)]
pub struct PackageModel {
    pub name: String,
    pub pins: Vec<String>,
    /// Row-major `N x N` symmetric resistance matrix (Ohms).
    pub r_mat: Vec<f64>,
    /// Row-major `N x N` symmetric inductance matrix (Henries).
    pub l_mat: Vec<f64>,
    /// Row-major `N x N` symmetric Maxwell capacitance matrix (Farads).
    pub c_mat: Vec<f64>,
    /// Optional per-pin lumped stub `(pin_name, r, l, c)` when `[Pin Numbers]` specifies `Len=0`.
    pub pin_stubs: Vec<(String, f64, f64, f64)>,
}

fn parse_pkg_num(s: &str) -> Option<f64> {
    let clean = s.trim().trim_end_matches(',');
    if clean.is_empty() || clean.eq_ignore_ascii_case("na") {
        return None;
    }
    parse_ibis_number(clean)
}

pub fn parse_pkg_file(path: &Path) -> Result<Vec<PackageModel>, IbisError> {
    let content = std::fs::read_to_string(path).map_err(|source| IbisError::Io {
        path: path.display().to_string(),
        source,
    })?;
    Ok(parse_pkg_str(&content))
}

/// Extract all `[Define Package Model]` blocks from a `.pkg` or `.ibs` file string.
pub fn parse_pkg_str(content: &str) -> Vec<PackageModel> {
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Sec {
        None,
        Header,
        PinNumbers,
        RMat,
        LMat,
        CMat,
    }

    let mut models = Vec::new();
    let mut cur: Option<PackageModel> = None;
    let mut sec = Sec::None;
    let mut mat_kind = PkgMatrixKind::Full;
    let mut cur_row: Option<usize> = None;
    let mut row_col_cursor = 0usize;
    let mut comment_char = '|';

    let ensure_mats = |m: &mut PackageModel| {
        let n = m.pins.len();
        if n > 0 && m.r_mat.len() != n * n {
            m.r_mat = vec![0.0; n * n];
            m.l_mat = vec![0.0; n * n];
            m.c_mat = vec![0.0; n * n];
        }
    };

    for raw in content.lines() {
        let line = match raw.find(comment_char) {
            Some(pos) => &raw[..pos],
            None => raw,
        }
        .trim();
        if line.is_empty() {
            continue;
        }
        if line.starts_with('[')
            && let Some(rb) = line.find(']')
        {
            let kw = line[1..rb]
                .split(|c: char| c.is_whitespace() || c == '_')
                .filter(|s| !s.is_empty())
                .collect::<Vec<_>>()
                .join(" ")
                .to_ascii_lowercase();
            let rest = line[rb + 1..].trim();

            match kw.as_str() {
                "comment char" => {
                    if let Some(ch) = rest.chars().next() {
                        comment_char = ch;
                    }
                }
                "define package model" => {
                    if let Some(prev) = cur.take() {
                        models.push(prev);
                    }
                    cur = Some(PackageModel {
                        name: rest.to_string(),
                        ..PackageModel::default()
                    });
                    sec = Sec::Header;
                    cur_row = None;
                }
                "end package model" => {
                    if let Some(m) = cur.take() {
                        models.push(m);
                    }
                    sec = Sec::None;
                    cur_row = None;
                }
                "pin numbers" if cur.is_some() => {
                    sec = Sec::PinNumbers;
                }
                "resistance matrix" | "inductance matrix" | "capacitance matrix"
                    if cur.is_some() =>
                {
                    if let Some(m) = cur.as_mut() {
                        ensure_mats(m);
                    }
                    mat_kind = if rest.to_ascii_lowercase().contains("banded") {
                        PkgMatrixKind::Banded
                    } else if rest.to_ascii_lowercase().contains("sparse") {
                        PkgMatrixKind::Sparse
                    } else {
                        PkgMatrixKind::Full
                    };
                    sec = match kw.as_str() {
                        "resistance matrix" => Sec::RMat,
                        "inductance matrix" => Sec::LMat,
                        _ => Sec::CMat,
                    };
                    cur_row = None;
                    row_col_cursor = 0;
                }
                "row" if matches!(sec, Sec::RMat | Sec::LMat | Sec::CMat) => {
                    if let Some(m) = cur.as_ref() {
                        let pin_tok = rest.split_whitespace().next().unwrap_or("");
                        cur_row = m.pins.iter().position(|p| p.eq_ignore_ascii_case(pin_tok));
                        row_col_cursor = cur_row.unwrap_or(0);
                    }
                }
                "model data" | "end model data" | "bandwidth" | "number of pins"
                | "number of sections" | "manufacturer" | "oem" | "description" => {}
                _ => {
                    if sec != Sec::None && kw == "end" {
                        if let Some(m) = cur.take() {
                            models.push(m);
                        }
                        sec = Sec::None;
                    }
                }
            }
            continue;
        }

        let Some(m) = cur.as_mut() else {
            continue;
        };
        match sec {
            Sec::PinNumbers => {
                let toks: Vec<&str> = line.split_whitespace().collect();
                if let Some(&pin_name) = toks.first() {
                    if !m.pins.iter().any(|p| p.eq_ignore_ascii_case(pin_name)) {
                        m.pins.push(pin_name.to_string());
                    }
                    // Parse optional inline stub `Len=0 L=... R=... C=...`
                    let mut r = 0.0;
                    let mut l = 0.0;
                    let mut c = 0.0;
                    let mut has_stub = false;
                    for tok in &toks[1..] {
                        if let Some((k, v)) = tok.split_once('=')
                            && let Some(val) = parse_pkg_num(v)
                        {
                            match k.trim().to_ascii_lowercase().as_str() {
                                "r" => {
                                    r = val;
                                    has_stub = true;
                                }
                                "l" => {
                                    l = val;
                                    has_stub = true;
                                }
                                "c" => {
                                    c = val;
                                    has_stub = true;
                                }
                                _ => {}
                            }
                        }
                    }
                    if has_stub {
                        m.pin_stubs.push((pin_name.to_string(), r, l, c));
                    }
                }
            }
            Sec::RMat | Sec::LMat | Sec::CMat => {
                ensure_mats(m);
                let n = m.pins.len();
                let Some(row) = cur_row else {
                    continue;
                };
                let target = match sec {
                    Sec::RMat => &mut m.r_mat,
                    Sec::LMat => &mut m.l_mat,
                    Sec::CMat => &mut m.c_mat,
                    _ => continue,
                };
                match mat_kind {
                    PkgMatrixKind::Sparse => {
                        let toks: Vec<&str> = line.split_whitespace().collect();
                        if toks.len() >= 2
                            && let Some(col) =
                                m.pins.iter().position(|p| p.eq_ignore_ascii_case(toks[0]))
                            && let Some(val) = parse_pkg_num(toks[1])
                        {
                            target[row * n + col] = val;
                            target[col * n + row] = val;
                        }
                    }
                    PkgMatrixKind::Full | PkgMatrixKind::Banded => {
                        for tok in line.split_whitespace() {
                            if let Some(val) = parse_pkg_num(tok)
                                && row_col_cursor < n
                            {
                                let col = row_col_cursor;
                                target[row * n + col] = val;
                                target[col * n + row] = val;
                                row_col_cursor += 1;
                            }
                        }
                    }
                }
            }
            Sec::Header | Sec::None => {}
        }
    }

    if let Some(m) = cur.take() {
        models.push(m);
    }
    models
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_define_package_model_banded_and_sparse() {
        let text = "\
[Define Package Model] PKG_2PIN
[Number of Pins] 2
[Pin Numbers]
A1
A2
[Model Data]
[Resistance Matrix] Banded_matrix
[Bandwidth] 1
[Row] A1
0.15 0.01
[Row] A2
0.15
[Inductance Matrix] Sparse_matrix
[Row] A1
A1 2.0n
A2 0.4n
[Row] A2
A2 2.0n
[Capacitance Matrix] Full_matrix
[Row] A1
0.8p -0.15p
[Row] A2
0.8p
[End Model Data]
[End Package Model]
";
        let pkgs = parse_pkg_str(text);
        assert_eq!(pkgs.len(), 1);
        let p = &pkgs[0];
        assert_eq!(p.name, "PKG_2PIN");
        assert_eq!(p.pins, vec!["A1", "A2"]);
        assert!((p.r_mat[0] - 0.15).abs() < 1e-12);
        assert!((p.l_mat[1] - 0.4e-9).abs() < 1e-15);
        assert!((p.l_mat[2] - 0.4e-9).abs() < 1e-15);
        assert!((p.c_mat[1] + 0.15e-12).abs() < 1e-18);
    }
}
