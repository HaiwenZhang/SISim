// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fs;
use std::path::Path;

use thiserror::Error;

use crate::network::{
    C64, DataFormat, FreqUnit, MatrixFormat, Network, NoisePoint, ParamKind, TouchstoneVersion,
};

#[derive(Debug, Error)]
pub enum TouchstoneError {
    #[error("I/O error reading Touchstone file '{path}': {source}")]
    Io {
        path: String,
        #[source]
        source: std::io::Error,
    },
    #[error(
        "cannot determine port count for Touchstone file (use .sNp extension or [Number of Ports])"
    )]
    UnknownPortCount,
    #[error("line {line}: {message}")]
    Parse { line: usize, message: String },
    #[error(
        "truncated network data: expected {expected} numbers per frequency, remainder {remainder}"
    )]
    TruncatedData { expected: usize, remainder: usize },
    #[error("frequency count mismatch: declared {declared}, found {found}")]
    FreqCountMismatch { declared: usize, found: usize },
}

pub fn infer_ports_from_path(path: &Path) -> Option<usize> {
    let ext = path.extension()?.to_str()?.to_ascii_lowercase();
    if ext.starts_with('s') && ext.ends_with('p') && ext.len() >= 3 {
        ext[1..ext.len() - 1]
            .parse::<usize>()
            .ok()
            .filter(|&n| n >= 1)
    } else {
        None
    }
}

fn decode_pair(a: f64, b: f64, fmt: DataFormat) -> C64 {
    match fmt {
        DataFormat::RI => C64::new(a, b),
        DataFormat::MA => C64::from_polar(a, b),
        DataFormat::DB => C64::from_db_deg(a, b),
    }
}

fn parse_option_line(
    line: &str,
    line_no: usize,
) -> Result<(FreqUnit, ParamKind, DataFormat, f64), TouchstoneError> {
    let mut freq_unit = FreqUnit::GHz;
    let mut kind = ParamKind::S;
    let mut fmt = DataFormat::MA;
    let mut z0 = 50.0_f64;

    let tokens: Vec<&str> = line.trim_start_matches('#').split_whitespace().collect();
    let mut i = 0;
    while i < tokens.len() {
        let u = tokens[i].to_ascii_uppercase();
        match u.as_str() {
            "HZ" => freq_unit = FreqUnit::Hz,
            "KHZ" => freq_unit = FreqUnit::KHz,
            "MHZ" => freq_unit = FreqUnit::MHz,
            "GHZ" => freq_unit = FreqUnit::GHz,
            "S" => kind = ParamKind::S,
            "Y" => kind = ParamKind::Y,
            "Z" => kind = ParamKind::Z,
            "H" => kind = ParamKind::H,
            "G" => kind = ParamKind::G,
            "RI" => fmt = DataFormat::RI,
            "MA" => fmt = DataFormat::MA,
            "DB" => fmt = DataFormat::DB,
            "R" => {
                i += 1;
                if i >= tokens.len() {
                    return Err(TouchstoneError::Parse {
                        line: line_no,
                        message: "missing resistance value after 'R' in option line".into(),
                    });
                }
                z0 = tokens[i]
                    .parse::<f64>()
                    .map_err(|_| TouchstoneError::Parse {
                        line: line_no,
                        message: format!("invalid R value '{}' in option line", tokens[i]),
                    })?;
            }
            _ => {
                return Err(TouchstoneError::Parse {
                    line: line_no,
                    message: format!("unknown option token '{}'", tokens[i]),
                });
            }
        }
        i += 1;
    }
    Ok((freq_unit, kind, fmt, z0))
}

pub fn parse_file(path: &Path) -> Result<Network, TouchstoneError> {
    let content = fs::read_to_string(path).map_err(|e| TouchstoneError::Io {
        path: path.display().to_string(),
        source: e,
    })?;
    let inferred = infer_ports_from_path(path);
    parse_str(&content, inferred)
}

pub fn parse_str(content: &str, inferred_ports: Option<usize>) -> Result<Network, TouchstoneError> {
    let mut version = TouchstoneVersion::V1;
    let mut num_ports = inferred_ports;
    let mut declared_freqs: Option<usize> = None;
    let mut freq_unit = FreqUnit::GHz;
    let mut kind = ParamKind::S;
    let mut fmt = DataFormat::MA;
    let mut default_z0 = 50.0_f64;
    let mut per_port_zref: Vec<f64> = Vec::new();
    let mut matrix_fmt = MatrixFormat::Full;
    let mut two_port_21_12 = true; // Touchstone v1 default for 2-port is S11 S21 S12 S22
    let mut mixed_mode_order: Vec<String> = Vec::new();

    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Section {
        Header,
        Reference,
        MixedMode,
        NetworkData,
        NoiseData,
        Ignore,
    }
    let mut section = Section::Header;
    let mut is_v2 = false;

    let mut net_nums: Vec<f64> = Vec::new();
    let mut noise_nums: Vec<f64> = Vec::new();

    for (idx, raw_line) in content.lines().enumerate() {
        let line_no = idx + 1;
        let line = match raw_line.find('!') {
            Some(pos) => &raw_line[..pos],
            None => raw_line,
        }
        .trim();
        if line.is_empty() {
            continue;
        }

        if line.starts_with('#') {
            let (fu, pk, df, z0) = parse_option_line(line, line_no)?;
            freq_unit = fu;
            kind = pk;
            fmt = df;
            default_z0 = z0;
            continue;
        }

        if line.starts_with('[') {
            is_v2 = true;
            let Some(rb) = line.find(']') else {
                return Err(TouchstoneError::Parse {
                    line: line_no,
                    message: "unclosed '[' keyword".into(),
                });
            };
            let kw = line[1..rb].trim().to_ascii_lowercase();
            let rest = line[rb + 1..].trim();
            match kw.as_str() {
                "version" => {
                    version = match rest {
                        "2.0" => TouchstoneVersion::V2_0,
                        "2.1" => TouchstoneVersion::V2_1,
                        other => {
                            return Err(TouchstoneError::Parse {
                                line: line_no,
                                message: format!("unsupported Touchstone version '{other}'"),
                            });
                        }
                    };
                    section = Section::Header;
                }
                "number of ports" => {
                    let n = rest.parse::<usize>().map_err(|_| TouchstoneError::Parse {
                        line: line_no,
                        message: format!("invalid [Number of Ports] '{rest}'"),
                    })?;
                    if n == 0 {
                        return Err(TouchstoneError::Parse {
                            line: line_no,
                            message: "[Number of Ports] must be >= 1".into(),
                        });
                    }
                    num_ports = Some(n);
                    section = Section::Header;
                }
                "number of frequencies" => {
                    let n = rest.parse::<usize>().map_err(|_| TouchstoneError::Parse {
                        line: line_no,
                        message: format!("invalid [Number of Frequencies] '{rest}'"),
                    })?;
                    declared_freqs = Some(n);
                    section = Section::Header;
                }
                "two-port data order" => {
                    match rest.to_ascii_uppercase().as_str() {
                        "21_12" => two_port_21_12 = true,
                        "12_21" => two_port_21_12 = false,
                        other => {
                            return Err(TouchstoneError::Parse {
                                line: line_no,
                                message: format!("invalid [Two-Port Data Order] '{other}'"),
                            });
                        }
                    }
                    section = Section::Header;
                }
                "matrix format" => {
                    matrix_fmt = match rest.to_ascii_lowercase().as_str() {
                        "full" => MatrixFormat::Full,
                        "lower" => MatrixFormat::Lower,
                        "upper" => MatrixFormat::Upper,
                        other => {
                            return Err(TouchstoneError::Parse {
                                line: line_no,
                                message: format!("invalid [Matrix Format] '{other}'"),
                            });
                        }
                    };
                    section = Section::Header;
                }
                "reference" => {
                    section = Section::Reference;
                    for tok in rest.split_whitespace() {
                        let v = tok.parse::<f64>().map_err(|_| TouchstoneError::Parse {
                            line: line_no,
                            message: format!("invalid [Reference] impedance '{tok}'"),
                        })?;
                        per_port_zref.push(v);
                    }
                }
                "mixed-mode order" => {
                    section = Section::MixedMode;
                    for tok in rest.split_whitespace() {
                        mixed_mode_order.push(tok.to_string());
                    }
                }
                "network data" => {
                    section = Section::NetworkData;
                    for tok in rest.split_whitespace() {
                        let v = tok.parse::<f64>().map_err(|_| TouchstoneError::Parse {
                            line: line_no,
                            message: format!("invalid number '{tok}' in [Network Data]"),
                        })?;
                        net_nums.push(v);
                    }
                }
                "noise data" => {
                    section = Section::NoiseData;
                    for tok in rest.split_whitespace() {
                        let v = tok.parse::<f64>().map_err(|_| TouchstoneError::Parse {
                            line: line_no,
                            message: format!("invalid number '{tok}' in [Noise Data]"),
                        })?;
                        noise_nums.push(v);
                    }
                }
                "end" => break,
                _ => {
                    // Metadata blocks like [Number of Noise Frequencies], [Begin Information], etc.
                    section = Section::Ignore;
                }
            }
            continue;
        }

        // Data line
        if !is_v2 || section == Section::NetworkData {
            for tok in line.split_whitespace() {
                let v = tok.parse::<f64>().map_err(|_| TouchstoneError::Parse {
                    line: line_no,
                    message: format!("invalid floating-point number '{tok}'"),
                })?;
                net_nums.push(v);
            }
        } else if section == Section::Reference {
            for tok in line.split_whitespace() {
                let v = tok.parse::<f64>().map_err(|_| TouchstoneError::Parse {
                    line: line_no,
                    message: format!("invalid [Reference] impedance '{tok}'"),
                })?;
                per_port_zref.push(v);
            }
        } else if section == Section::MixedMode {
            for tok in line.split_whitespace() {
                mixed_mode_order.push(tok.to_string());
            }
        } else if section == Section::NoiseData {
            for tok in line.split_whitespace() {
                let v = tok.parse::<f64>().map_err(|_| TouchstoneError::Parse {
                    line: line_no,
                    message: format!("invalid noise value '{tok}'"),
                })?;
                noise_nums.push(v);
            }
        }
    }

    let n = num_ports.ok_or(TouchstoneError::UnknownPortCount)?;
    let z_ref = if !per_port_zref.is_empty() {
        if per_port_zref.len() != n {
            return Err(TouchstoneError::Parse {
                line: 0,
                message: format!(
                    "[Reference] specifies {} impedances for {n}-port network",
                    per_port_zref.len()
                ),
            });
        }
        per_port_zref
    } else {
        vec![default_z0; n]
    };

    let entries_per_freq = match matrix_fmt {
        MatrixFormat::Full => n * n,
        MatrixFormat::Lower | MatrixFormat::Upper => n * (n + 1) / 2,
    };
    let nums_per_freq = 1 + 2 * entries_per_freq;

    if net_nums.is_empty() {
        return Err(TouchstoneError::TruncatedData {
            expected: nums_per_freq,
            remainder: 0,
        });
    }

    // In v1 2-port files, optional noise data may follow network data (when frequency decreases).
    // Detect v1 noise split only if !is_v2 && n == 2 && net_nums.len() % nums_per_freq != 0.
    let mut v1_noise_slice: &[f64] = &[];
    let net_slice: &[f64] = if !is_v2 && n == 2 && !net_nums.len().is_multiple_of(nums_per_freq) {
        // Find where frequency stops increasing
        let mut split = net_nums.len();
        let mut prev_f = f64::NEG_INFINITY;
        let mut pos = 0;
        while pos + nums_per_freq <= net_nums.len() {
            let f = net_nums[pos];
            if f < prev_f {
                split = pos;
                break;
            }
            prev_f = f;
            pos += nums_per_freq;
        }
        v1_noise_slice = &net_nums[split..];
        &net_nums[..split]
    } else {
        &net_nums[..]
    };

    if !net_slice.len().is_multiple_of(nums_per_freq) {
        return Err(TouchstoneError::TruncatedData {
            expected: nums_per_freq,
            remainder: net_slice.len() % nums_per_freq,
        });
    }

    let n_freqs = net_slice.len() / nums_per_freq;
    if let Some(decl) = declared_freqs
        && decl != n_freqs
    {
        return Err(TouchstoneError::FreqCountMismatch {
            declared: decl,
            found: n_freqs,
        });
    }

    let scale = freq_unit.scale_hz();
    let mut freqs_hz = Vec::with_capacity(n_freqs);
    let mut matrices = Vec::with_capacity(n_freqs);

    for f_idx in 0..n_freqs {
        let base = f_idx * nums_per_freq;
        freqs_hz.push(net_slice[base] * scale);
        let data = &net_slice[base + 1..base + nums_per_freq];
        let mut mat = vec![C64::ZERO; n * n];

        match matrix_fmt {
            MatrixFormat::Full => {
                if n == 2 && two_port_21_12 {
                    // Touchstone 2-port 21_12 order: S11, S21, S12, S22
                    mat[0] = decode_pair(data[0], data[1], fmt);
                    mat[2] = decode_pair(data[2], data[3], fmt);
                    mat[1] = decode_pair(data[4], data[5], fmt);
                    mat[3] = decode_pair(data[6], data[7], fmt);
                } else {
                    for r in 0..n {
                        for c in 0..n {
                            let k = (r * n + c) * 2;
                            mat[r * n + c] = decode_pair(data[k], data[k + 1], fmt);
                        }
                    }
                }
            }
            MatrixFormat::Lower => {
                let mut k = 0;
                for r in 0..n {
                    for c in 0..=r {
                        let val = decode_pair(data[k], data[k + 1], fmt);
                        mat[r * n + c] = val;
                        mat[c * n + r] = val;
                        k += 2;
                    }
                }
            }
            MatrixFormat::Upper => {
                let mut k = 0;
                for r in 0..n {
                    for c in r..n {
                        let val = decode_pair(data[k], data[k + 1], fmt);
                        mat[r * n + c] = val;
                        mat[c * n + r] = val;
                        k += 2;
                    }
                }
            }
        }
        matrices.push(mat);
    }

    let all_noise = if !noise_nums.is_empty() {
        &noise_nums[..]
    } else {
        v1_noise_slice
    };
    let mut noise_data = Vec::new();
    for chunk in all_noise.as_chunks::<5>().0 {
        noise_data.push(NoisePoint {
            freq_hz: chunk[0] * scale,
            nf_min_db: chunk[1],
            gamma_opt: C64::from_polar(chunk[2], chunk[3]),
            rn_norm: chunk[4],
        });
    }

    Ok(Network {
        version,
        num_ports: n,
        kind,
        z_ref,
        freqs_hz,
        matrices,
        mixed_mode_order,
        noise_data,
    })
}
