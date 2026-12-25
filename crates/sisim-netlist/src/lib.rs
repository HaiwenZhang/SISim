// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

pub mod ast;
pub mod loader;
pub mod logical_line;
pub mod parse;
pub mod token;

use std::path::Path;

use sisim_source::{Diagnostic, SearchPath, SourceMap};

pub use ast::*;

/// Load and parse a top-level HSPICE netlist file (resolving `.INCLUDE`/`.INC`/`.LIB`).
pub fn parse_file(path: &Path, sources: &mut SourceMap) -> (Deck, Vec<Diagnostic>) {
    let mut search = SearchPath::new(path.parent().map(|p| p.to_path_buf()));
    let mut diags = Vec::new();
    let loaded = loader::load_top_file(path, sources, &mut search, &mut diags);
    let deck = parse::parse_loaded_lines(loaded.title, loaded.lines, &mut diags);
    (deck, diags)
}

/// Parse an in-memory HSPICE netlist string (useful for unit tests).
pub fn parse_str(name: &str, content: &str, sources: &mut SourceMap) -> (Deck, Vec<Diagnostic>) {
    let path = Path::new(name);
    let fid = sources.add_file(path.to_path_buf(), content);
    let mut search = SearchPath::new(
        path.parent()
            .filter(|p| !p.as_os_str().is_empty())
            .map(|p| p.to_path_buf()),
    );
    let mut diags = Vec::new();
    let loaded = loader::load_file_id(fid, true, sources, &mut search, &mut Vec::new(), &mut diags);
    let deck = parse::parse_loaded_lines(loaded.title, loaded.lines, &mut diags);
    (deck, diags)
}
