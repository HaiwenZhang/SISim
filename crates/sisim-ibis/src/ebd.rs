// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

//! Parser for IBIS `.ebd` (Electrical Board Description) files:
//! `[Begin Board Description]`, `[Pin List]`, `[Reference Designator Map]`,
//! and `[Path Description]` (`Pin`, `Node`, `Fork`/`Endfork`, `Len`/`L`/`R`/`C`).

use std::path::Path;

use crate::parser::{IbisError, parse_ibis_number};

/// One primitive step inside an EBD `[Path Description]`.
#[derive(Debug, Clone)]
pub enum EbdToken {
    /// External edge connector pin (`Pin <pin_name>`).
    Pin(String),
    /// Board-mounted component pin (`Node <refdes>.<pin>`).
    Node(String),
    /// Lumped or distributed transmission segment (`Len`, `L`, `R`, `C`).
    Segment { len: f64, l: f64, r: f64, c: f64 },
    /// Begin branch (`Fork`).
    Fork,
    /// End branch and return to fork node (`Endfork`).
    Endfork,
}

#[derive(Debug, Clone)]
pub struct EbdPath {
    pub name: String,
    pub tokens: Vec<EbdToken>,
}

#[derive(Debug, Clone, Default)]
pub struct EbdFile {
    pub board_name: String,
    pub pins: Vec<(String, String)>,
    pub ref_designators: Vec<(String, String, String)>,
    pub paths: Vec<EbdPath>,
}

pub fn parse_ebd_file(path: &Path) -> Result<EbdFile, IbisError> {
    let content = std::fs::read_to_string(path).map_err(|source| IbisError::Io {
        path: path.display().to_string(),
        source,
    })?;
    Ok(parse_ebd_str(&content))
}

pub fn parse_ebd_str(content: &str) -> EbdFile {
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Sec {
        None,
        PinList,
        RefDes,
        PathDesc,
    }

    let mut ebd = EbdFile::default();
    let mut sec = Sec::None;
    let mut cur_path: Option<EbdPath> = None;
    let mut comment_char = '|';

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

            if let Some(p) = cur_path.take() {
                ebd.paths.push(p);
            }
            match kw.as_str() {
                "comment char" => {
                    if let Some(ch) = rest.chars().next() {
                        comment_char = ch;
                    }
                }
                "begin board description" => {
                    ebd.board_name = rest.to_string();
                    sec = Sec::None;
                }
                "pin list" => sec = Sec::PinList,
                "reference designator map" => sec = Sec::RefDes,
                "path description" => {
                    cur_path = Some(EbdPath {
                        name: rest.to_string(),
                        tokens: Vec::new(),
                    });
                    sec = Sec::PathDesc;
                }
                "end board description" | "end" => sec = Sec::None,
                _ => sec = Sec::None,
            }
            continue;
        }

        match sec {
            Sec::PinList => {
                let toks: Vec<&str> = line.split_whitespace().collect();
                if toks.len() >= 2 {
                    ebd.pins.push((toks[0].to_string(), toks[1].to_string()));
                }
            }
            Sec::RefDes => {
                let toks: Vec<&str> = line.split_whitespace().collect();
                if toks.len() >= 3 {
                    ebd.ref_designators.push((
                        toks[0].to_string(),
                        toks[1].to_string(),
                        toks[2].to_string(),
                    ));
                }
            }
            Sec::PathDesc => {
                let Some(path) = cur_path.as_mut() else {
                    continue;
                };
                // Normalize `Len = 1.0` -> `Len=1.0`
                let normalized = line.replace(" =", "=").replace("= ", "=");
                let toks: Vec<&str> = normalized.split_whitespace().collect();
                let mut i = 0usize;
                while i < toks.len() {
                    let t = toks[i];
                    let tl = t.to_ascii_lowercase();
                    if tl == "pin" {
                        if let Some(name) = toks.get(i + 1) {
                            path.tokens.push(EbdToken::Pin((*name).to_string()));
                            i += 2;
                            continue;
                        }
                    } else if tl == "node" {
                        if let Some(name) = toks.get(i + 1) {
                            path.tokens.push(EbdToken::Node((*name).to_string()));
                            i += 2;
                            continue;
                        }
                    } else if tl == "fork" {
                        path.tokens.push(EbdToken::Fork);
                        i += 1;
                        continue;
                    } else if tl == "endfork" {
                        path.tokens.push(EbdToken::Endfork);
                        i += 1;
                        continue;
                    } else if tl.starts_with("len=") {
                        let mut len = 0.0;
                        let mut l = 0.0;
                        let mut r = 0.0;
                        let mut c = 0.0;
                        while i < toks.len() {
                            let kv = toks[i];
                            if let Some((k, v)) = kv.split_once('=') {
                                let kl = k.to_ascii_lowercase();
                                let clean_v = v.trim_end_matches('/');
                                if let Some(val) = parse_ibis_number(clean_v) {
                                    match kl.as_str() {
                                        "len" => len = val,
                                        "l" => l = val,
                                        "r" => r = val,
                                        "c" => c = val,
                                        _ => break,
                                    }
                                }
                                i += 1;
                                if v.ends_with('/') {
                                    break;
                                }
                            } else {
                                if kv == "/" {
                                    i += 1;
                                }
                                break;
                            }
                        }
                        path.tokens.push(EbdToken::Segment { len, l, r, c });
                        continue;
                    }
                    i += 1;
                }
            }
            Sec::None => {}
        }
    }

    if let Some(p) = cur_path.take() {
        ebd.paths.push(p);
    }
    ebd
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_ebd_path_with_fork_and_segments() {
        let text = "\
[Begin Board Description] DIMM_BOARD
[Pin List] signal_name
J1 DQ0
[Path Description] DQ0_NET
Pin J1
Len=0 L=1.2n R=0.05 /
Len=0.05 L=300n C=120p R=2.0 /
Fork
Len=0 C=0.5p /
Node U1.A1
Endfork
Len=0.02 L=300n C=120p /
Node U2.A1
[End Board Description]
";
        let ebd = parse_ebd_str(text);
        assert_eq!(ebd.board_name, "DIMM_BOARD");
        assert_eq!(ebd.paths.len(), 1);
        assert_eq!(ebd.paths[0].tokens.len(), 9);
    }
}
