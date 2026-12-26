// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! Parser for IBIS Interconnect Model (`.icm`, ICM v1.1) files:
//! `[Begin ICM Model]`, `[ICM Pin Map]`, `[ICM RLGC Section]` / `[Begin ICM Matrix]`,
//! and Touchstone S-parameter sections (`[ICM S-parameter]`).

use std::path::Path;

use crate::parser::{IbisError, parse_ibis_number};

#[derive(Debug, Clone)]
pub enum IcmSection {
    /// Multiconductor RLGC transmission line section.
    Rlgc {
        n_lines: usize,
        length: f64,
        r0: Vec<f64>,
        l0: Vec<f64>,
        g0: Vec<f64>,
        c0: Vec<f64>,
    },
    /// Touchstone S-parameter interconnect section.
    SParam { file: String, num_ports: usize },
}

#[derive(Debug, Clone, Default)]
pub struct IcmModel {
    pub name: String,
    pub num_ports: usize,
    pub sections: Vec<IcmSection>,
}

#[derive(Debug, Clone, Default)]
pub struct IcmFile {
    pub icm_ver: String,
    pub models: Vec<IcmModel>,
}

pub fn parse_icm_file(path: &Path) -> Result<IcmFile, IbisError> {
    let content = std::fs::read_to_string(path).map_err(|source| IbisError::Io {
        path: path.display().to_string(),
        source,
    })?;
    Ok(parse_icm_str(&content))
}

fn expand_lower_or_full(nums: &[f64], n: usize) -> Vec<f64> {
    let mut m = vec![0.0; n * n];
    if nums.len() == n * (n + 1) / 2 {
        let mut k = 0;
        for r in 0..n {
            for c in 0..=r {
                m[r * n + c] = nums[k];
                m[c * n + r] = nums[k];
                k += 1;
            }
        }
    } else if nums.len() >= n * n {
        m.copy_from_slice(&nums[..n * n]);
    } else if nums.len() == 1 {
        for i in 0..n {
            m[i * n + i] = nums[0];
        }
    }
    m
}

pub fn parse_icm_str(content: &str) -> IcmFile {
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Sec {
        None,
        Model,
        RMat,
        LMat,
        GMat,
        CMat,
    }

    let mut icm = IcmFile::default();
    let mut cur: Option<IcmModel> = None;
    let mut sec = Sec::None;
    let mut cur_len = 1.0_f64;
    let mut cur_n = 1usize;
    let mut r_nums: Vec<f64> = Vec::new();
    let mut l_nums: Vec<f64> = Vec::new();
    let mut g_nums: Vec<f64> = Vec::new();
    let mut c_nums: Vec<f64> = Vec::new();
    let mut comment_char = '|';

    let flush_rlgc = |m: &mut IcmModel,
                      n: usize,
                      len: f64,
                      rn: &mut Vec<f64>,
                      ln: &mut Vec<f64>,
                      gn: &mut Vec<f64>,
                      cn: &mut Vec<f64>| {
        if !ln.is_empty() || !cn.is_empty() || !rn.is_empty() {
            let r0 = expand_lower_or_full(rn, n);
            let l0 = expand_lower_or_full(ln, n);
            let g0 = expand_lower_or_full(gn, n);
            let c0 = expand_lower_or_full(cn, n);
            m.sections.push(IcmSection::Rlgc {
                n_lines: n,
                length: len,
                r0,
                l0,
                g0,
                c0,
            });
            rn.clear();
            ln.clear();
            gn.clear();
            cn.clear();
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
                "icm ver" => icm.icm_ver = rest.to_string(),
                "begin icm model" => {
                    if let Some(mut prev) = cur.take() {
                        flush_rlgc(
                            &mut prev,
                            cur_n,
                            cur_len,
                            &mut r_nums,
                            &mut l_nums,
                            &mut g_nums,
                            &mut c_nums,
                        );
                        icm.models.push(prev);
                    }
                    cur = Some(IcmModel {
                        name: rest.to_string(),
                        ..IcmModel::default()
                    });
                    cur_len = 1.0;
                    cur_n = 1;
                    sec = Sec::Model;
                }
                "end icm model" => {
                    if let Some(mut prev) = cur.take() {
                        flush_rlgc(
                            &mut prev,
                            cur_n,
                            cur_len,
                            &mut r_nums,
                            &mut l_nums,
                            &mut g_nums,
                            &mut c_nums,
                        );
                        icm.models.push(prev);
                    }
                    sec = Sec::None;
                }
                "icm section" | "begin icm section" => {
                    if let Some(m) = cur.as_mut() {
                        flush_rlgc(
                            m,
                            cur_n,
                            cur_len,
                            &mut r_nums,
                            &mut l_nums,
                            &mut g_nums,
                            &mut c_nums,
                        );
                    }
                    sec = Sec::Model;
                }
                "resistance matrix" | "r matrix" => sec = Sec::RMat,
                "inductance matrix" | "l matrix" => sec = Sec::LMat,
                "conductance matrix" | "g matrix" => sec = Sec::GMat,
                "capacitance matrix" | "c matrix" => sec = Sec::CMat,
                "icm s-parameter" | "s-parameter" | "touchstone" => {
                    if let Some(m) = cur.as_mut() {
                        let f = rest
                            .split_whitespace()
                            .next()
                            .unwrap_or("")
                            .trim_matches(|c| c == '\'' || c == '"');
                        if !f.is_empty() {
                            m.sections.push(IcmSection::SParam {
                                file: f.to_string(),
                                num_ports: m.num_ports.max(2 * cur_n),
                            });
                        }
                    }
                    sec = Sec::Model;
                }
                _ => {}
            }
            continue;
        }

        let Some(m) = cur.as_mut() else {
            continue;
        };
        match sec {
            Sec::Model => {
                if let Some((k, v)) = line.split_once('=') {
                    let kl = k.trim().to_ascii_lowercase();
                    let vr = v.trim().trim_matches(|c| c == '\'' || c == '"');
                    match kl.as_str() {
                        "length" | "len" => {
                            if let Some(x) = parse_ibis_number(vr) {
                                cur_len = x;
                            }
                        }
                        "number_of_lines" | "n_lines" | "n" => {
                            if let Some(x) = parse_ibis_number(vr) {
                                cur_n = (x.round() as usize).max(1);
                                m.num_ports = m.num_ports.max(2 * cur_n);
                            }
                        }
                        "number_of_ports" | "ports" => {
                            if let Some(x) = parse_ibis_number(vr) {
                                m.num_ports = (x.round() as usize).max(1);
                            }
                        }
                        "tstonefile" | "file" => {
                            m.sections.push(IcmSection::SParam {
                                file: vr.to_string(),
                                num_ports: m.num_ports.max(2 * cur_n),
                            });
                        }
                        _ => {}
                    }
                }
            }
            Sec::RMat | Sec::LMat | Sec::GMat | Sec::CMat => {
                let dst = match sec {
                    Sec::RMat => &mut r_nums,
                    Sec::LMat => &mut l_nums,
                    Sec::GMat => &mut g_nums,
                    Sec::CMat => &mut c_nums,
                    _ => continue,
                };
                for tok in line.split_whitespace() {
                    if let Some(v) = parse_ibis_number(tok) {
                        dst.push(v);
                    }
                }
            }
            Sec::None => {}
        }
    }

    if let Some(mut prev) = cur.take() {
        flush_rlgc(
            &mut prev,
            cur_n,
            cur_len,
            &mut r_nums,
            &mut l_nums,
            &mut g_nums,
            &mut c_nums,
        );
        icm.models.push(prev);
    }
    icm
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_icm_rlgc_model() {
        let text = "\
[ICM Ver] 1.1
[Begin ICM Model] TRACE_1L
Number_of_lines = 1
Length = 0.08
[Resistance Matrix]
3.0
[Inductance Matrix]
250n
[Capacitance Matrix]
100p
[End ICM Model]
";
        let icm = parse_icm_str(text);
        assert_eq!(icm.models.len(), 1);
        assert_eq!(icm.models[0].name, "TRACE_1L");
        assert_eq!(icm.models[0].sections.len(), 1);
    }
}
