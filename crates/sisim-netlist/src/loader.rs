// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::path::{Path, PathBuf};

use sisim_source::code::{E_FILE_NOT_FOUND, E_INCLUDE_CYCLE, E_IO_ERROR, E_LIB_SECTION_NOT_FOUND};
use sisim_source::{Diagnostic, FileId, Origin, SearchPath, SourceMap, Span};

use crate::logical_line::{LogicalLine, split_logical_lines};

pub struct LoadedDeck {
    pub title: String,
    pub lines: Vec<LogicalLine>,
}

fn unquote(s: &str) -> &str {
    s.trim().trim_matches(|c| c == '\'' || c == '"')
}

/// Extract `.OPTION SEARCH=...` directories early so subsequent `.INCLUDE` can find files.
fn maybe_register_search_option(line: &str, current_file: Option<&Path>, search: &mut SearchPath) {
    let lower = line.to_ascii_lowercase();
    if !(lower.starts_with(".option") || lower.starts_with(".opt")) {
        return;
    }
    // Simple scan for search=...
    let mut rest = line;
    while let Some(idx) = rest.to_ascii_lowercase().find("search") {
        let after = &rest[idx + 6..].trim_start();
        if let Some(after_eq) = after.strip_prefix('=') {
            let val_str = after_eq.trim_start();
            let dir_token = if val_str.starts_with('\'') || val_str.starts_with('"') {
                let q = val_str.chars().next().unwrap();
                val_str[1..]
                    .find(q)
                    .map(|end| &val_str[1..1 + end])
                    .unwrap_or(val_str)
            } else {
                val_str.split_whitespace().next().unwrap_or("")
            };
            if !dir_token.is_empty() {
                let p = PathBuf::from(dir_token);
                let resolved = if p.is_absolute() {
                    p
                } else if let Some(cur) = current_file.and_then(|c| c.parent()) {
                    cur.join(p)
                } else {
                    p
                };
                search.add_search_dir(resolved);
            }
        }
        rest = &rest[idx + 6..];
    }
}

fn parse_include_arg(text: &str) -> Option<String> {
    let mut parts = text.splitn(2, char::is_whitespace);
    let _kw = parts.next()?;
    let rest = parts.next()?.trim();
    if rest.is_empty() {
        return None;
    }
    if rest.starts_with('\'') || rest.starts_with('"') {
        let q = rest.chars().next().unwrap();
        let inner = &rest[1..];
        let end = inner.find(q).unwrap_or(inner.len());
        Some(inner[..end].to_string())
    } else {
        rest.split_whitespace().next().map(|s| s.to_string())
    }
}

fn parse_lib_args(text: &str) -> Option<(String, String)> {
    // `.LIB 'file' section` (2 args) vs `.LIB section` (section header inside a lib file)
    let mut parts = text.splitn(2, char::is_whitespace);
    let _kw = parts.next()?;
    let rest = parts.next()?.trim();
    if rest.is_empty() {
        return None;
    }
    let (first, rem) = if rest.starts_with('\'') || rest.starts_with('"') {
        let q = rest.chars().next().unwrap();
        let inner = &rest[1..];
        let end = inner.find(q)?;
        (&inner[..end], inner[end + 1..].trim())
    } else {
        let mut sp = rest.splitn(2, char::is_whitespace);
        (sp.next()?, sp.next().unwrap_or("").trim())
    };
    let second = rem.split_whitespace().next()?;
    Some((unquote(first).to_string(), unquote(second).to_string()))
}

pub fn load_top_file(
    path: &Path,
    sources: &mut SourceMap,
    search: &mut SearchPath,
    diags: &mut Vec<Diagnostic>,
) -> LoadedDeck {
    let fid = match sources.load_file(path) {
        Ok(id) => id,
        Err(err) => {
            diags.push(Diagnostic::error(
                E_FILE_NOT_FOUND,
                format!("cannot read netlist '{}': {err}", path.display()),
                Origin::synthetic(),
            ));
            return LoadedDeck {
                title: String::new(),
                lines: Vec::new(),
            };
        }
    };
    let mut active_stack = vec![canonical_or_raw(path)];
    load_file_id(fid, true, sources, search, &mut active_stack, diags)
}

fn canonical_or_raw(p: &Path) -> PathBuf {
    std::fs::canonicalize(p).unwrap_or_else(|_| p.to_path_buf())
}

pub fn load_file_id(
    fid: FileId,
    is_top: bool,
    sources: &mut SourceMap,
    search: &mut SearchPath,
    active_stack: &mut Vec<PathBuf>,
    diags: &mut Vec<Diagnostic>,
) -> LoadedDeck {
    load_file_id_inner(fid, is_top, None, &[], sources, search, active_stack, diags)
}

#[allow(clippy::too_many_arguments)]
fn load_file_id_inner(
    fid: FileId,
    is_top: bool,
    lib_section: Option<&str>,
    include_chain: &[Span],
    sources: &mut SourceMap,
    search: &mut SearchPath,
    active_stack: &mut Vec<PathBuf>,
    diags: &mut Vec<Diagnostic>,
) -> LoadedDeck {
    let (file_path, content) = {
        let f = sources.get(fid).expect("valid FileId");
        (f.path.clone(), f.content.clone())
    };

    let (title, raw_lines) = split_logical_lines(fid, &content, is_top, include_chain);

    // If a specific `.LIB section` is requested, slice out only that section
    let selected_lines: Vec<LogicalLine> = if let Some(target_sec) = lib_section {
        let target_lower = target_sec.to_ascii_lowercase();
        let mut inside = false;
        let mut found = false;
        let mut out = Vec::new();
        for ll in raw_lines {
            let first = ll
                .text
                .split_whitespace()
                .next()
                .unwrap_or("")
                .to_ascii_lowercase();
            if first == ".lib" {
                // Inside a lib file, `.LIB <secname>` starts a section if only 1 arg
                let tokens: Vec<&str> = ll.text.split_whitespace().collect();
                if tokens.len() == 2 {
                    let sec = unquote(tokens[1]).to_ascii_lowercase();
                    if sec == target_lower {
                        inside = true;
                        found = true;
                    }
                    continue;
                }
            } else if first == ".endl" {
                if inside {
                    inside = false;
                }
                continue;
            }
            if inside {
                out.push(ll);
            }
        }
        if !found {
            let origin = Origin::top(include_chain.last().copied().unwrap_or(Span::dummy()))
                .with_include_chain(include_chain.to_vec());
            diags.push(Diagnostic::error(
                E_LIB_SECTION_NOT_FOUND,
                format!(
                    "library section '{}' not found in '{}'",
                    target_sec,
                    file_path.display()
                ),
                origin,
            ));
        }
        out
    } else {
        raw_lines
    };

    let mut out_lines = Vec::with_capacity(selected_lines.len());

    for ll in selected_lines {
        maybe_register_search_option(&ll.text, Some(&file_path), search);
        let first_word = ll
            .text
            .split_whitespace()
            .next()
            .unwrap_or("")
            .to_ascii_lowercase();

        if first_word == ".include" || first_word == ".inc" {
            let Some(target) = parse_include_arg(&ll.text) else {
                diags.push(Diagnostic::error(
                    E_FILE_NOT_FOUND,
                    "missing filename after .INCLUDE/.INC",
                    Origin::top(ll.span).with_include_chain(ll.include_chain.clone()),
                ));
                continue;
            };
            let Some(resolved) = search.resolve(Some(&file_path), &target) else {
                diags.push(Diagnostic::error(
                    E_FILE_NOT_FOUND,
                    format!("included file '{target}' not found"),
                    Origin::top(ll.span).with_include_chain(ll.include_chain.clone()),
                ));
                continue;
            };
            let canon = canonical_or_raw(&resolved);
            if active_stack.contains(&canon) {
                diags.push(Diagnostic::error(
                    E_INCLUDE_CYCLE,
                    format!("cyclic .INCLUDE of '{}'", resolved.display()),
                    Origin::top(ll.span).with_include_chain(ll.include_chain.clone()),
                ));
                continue;
            }
            let child_fid = match sources.load_file(&resolved) {
                Ok(id) => id,
                Err(err) => {
                    diags.push(Diagnostic::error(
                        E_IO_ERROR,
                        format!("failed to read '{}': {err}", resolved.display()),
                        Origin::top(ll.span).with_include_chain(ll.include_chain.clone()),
                    ));
                    continue;
                }
            };
            let mut next_chain = ll.include_chain.clone();
            next_chain.push(ll.span);
            active_stack.push(canon);
            let child = load_file_id_inner(
                child_fid,
                false,
                None,
                &next_chain,
                sources,
                search,
                active_stack,
                diags,
            );
            active_stack.pop();
            out_lines.extend(child.lines);
        } else if first_word == ".lib" {
            if let Some((target, section)) = parse_lib_args(&ll.text) {
                let Some(resolved) = search.resolve(Some(&file_path), &target) else {
                    diags.push(Diagnostic::error(
                        E_FILE_NOT_FOUND,
                        format!("library file '{target}' not found"),
                        Origin::top(ll.span).with_include_chain(ll.include_chain.clone()),
                    ));
                    continue;
                };
                let canon = canonical_or_raw(&resolved);
                if active_stack.contains(&canon) {
                    diags.push(Diagnostic::error(
                        E_INCLUDE_CYCLE,
                        format!("cyclic .LIB inclusion of '{}'", resolved.display()),
                        Origin::top(ll.span).with_include_chain(ll.include_chain.clone()),
                    ));
                    continue;
                }
                let child_fid = match sources.load_file(&resolved) {
                    Ok(id) => id,
                    Err(err) => {
                        diags.push(Diagnostic::error(
                            E_IO_ERROR,
                            format!("failed to read library '{}': {err}", resolved.display()),
                            Origin::top(ll.span).with_include_chain(ll.include_chain.clone()),
                        ));
                        continue;
                    }
                };
                let mut next_chain = ll.include_chain.clone();
                next_chain.push(ll.span);
                active_stack.push(canon);
                let child = load_file_id_inner(
                    child_fid,
                    false,
                    Some(&section),
                    &next_chain,
                    sources,
                    search,
                    active_stack,
                    diags,
                );
                active_stack.pop();
                out_lines.extend(child.lines);
            } else {
                // Single-arg `.LIB` inside a non-section include: pass through
                out_lines.push(ll);
            }
        } else if first_word == ".end" && is_top {
            out_lines.push(ll);
            break;
        } else {
            out_lines.push(ll);
        }
    }

    LoadedDeck {
        title,
        lines: out_lines,
    }
}
