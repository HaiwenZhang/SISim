// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::{BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use rayon::prelude::*;
use sisim_ibis::IbisFile;
use sisim_netlist::{ElementKind, Stmt, StmtKind};
use sisim_source::code::{E_FILE_NOT_FOUND, E_IBIS_PARSE, E_TOUCHSTONE_PARSE};
use sisim_source::{Diagnostic, Origin, SearchPath, SourceMap};
use sisim_touchstone::Network;

#[derive(Default)]
pub struct ExternalCache {
    touchstone: HashMap<PathBuf, Arc<Network>>,
    ibis: HashMap<PathBuf, Arc<IbisFile>>,
}

impl ExternalCache {
    pub fn load_touchstone(
        &mut self,
        file_ref: &str,
        origin: &Origin,
        sources: &SourceMap,
        search: &SearchPath,
        diags: &mut Vec<Diagnostic>,
    ) -> Option<Arc<Network>> {
        let cur_path = sources.get(origin.span.file).map(|f| f.path.as_path());
        let resolved = match search.resolve(cur_path, file_ref) {
            Some(p) => p,
            None => {
                diags.push(Diagnostic::error(
                    E_FILE_NOT_FOUND,
                    format!("Touchstone file '{file_ref}' not found"),
                    origin.clone(),
                ));
                return None;
            }
        };
        let key = std::fs::canonicalize(&resolved).unwrap_or_else(|_| resolved.clone());
        if let Some(cached) = self.touchstone.get(&key) {
            return Some(Arc::clone(cached));
        }
        match sisim_touchstone::parse_file(&resolved) {
            Ok(net) => {
                let arc = Arc::new(net);
                self.touchstone.insert(key, Arc::clone(&arc));
                Some(arc)
            }
            Err(err) => {
                diags.push(Diagnostic::error(
                    E_TOUCHSTONE_PARSE,
                    format!("failed to parse Touchstone '{}': {err}", resolved.display()),
                    origin.clone(),
                ));
                None
            }
        }
    }

    pub fn load_ibis(
        &mut self,
        file_ref: &str,
        origin: &Origin,
        sources: &SourceMap,
        search: &SearchPath,
        diags: &mut Vec<Diagnostic>,
    ) -> Option<Arc<IbisFile>> {
        let cur_path = sources.get(origin.span.file).map(|f| f.path.as_path());
        let resolved = match search.resolve(cur_path, file_ref) {
            Some(p) => p,
            None => {
                diags.push(Diagnostic::error(
                    E_FILE_NOT_FOUND,
                    format!("IBIS file '{file_ref}' not found"),
                    origin.clone(),
                ));
                return None;
            }
        };
        let key = std::fs::canonicalize(&resolved).unwrap_or_else(|_| resolved.clone());
        if let Some(cached) = self.ibis.get(&key) {
            return Some(Arc::clone(cached));
        }
        match sisim_ibis::parse_file(&resolved) {
            Ok(ibis) => {
                let arc = Arc::new(ibis);
                self.ibis.insert(key, Arc::clone(&arc));
                Some(arc)
            }
            Err(err) => {
                diags.push(Diagnostic::error(
                    E_IBIS_PARSE,
                    format!("failed to parse IBIS '{}': {err}", resolved.display()),
                    origin.clone(),
                ));
                None
            }
        }
    }

    /// Pre-parse distinct Touchstone (`TSTONEFILE`) and IBIS (`FILE`) external files in parallel
    /// when running inside a multi-threaded Rayon pool. Any parse/missing-file error is silently
    /// skipped here so normal elaboration reports it at the exact referencing element `Origin`.
    pub fn preload_deck_files(&mut self, stmts: &[Stmt], sources: &SourceMap, search: &SearchPath) {
        let par_ok = rayon::current_thread_index().is_some() && rayon::current_num_threads() > 1;
        if !par_ok {
            return;
        }

        let mut str_params: HashMap<String, String> = HashMap::new();
        for stmt in stmts {
            if let StmtKind::Param(defs) = &stmt.kind {
                for def in defs {
                    if let sisim_netlist::ParamDef::Var { name, expr } = def
                        && let Some(s) = crate::params::parse_str_param_literal(expr)
                    {
                        str_params.insert(name.to_ascii_lowercase(), s);
                    }
                }
            }
        }
        let resolve_path_ref = |v: &str| -> String {
            if let Some(s) = crate::params::parse_str_param_literal(v) {
                return s;
            }
            if let Some(ident) = crate::params::parse_str_param_ref(v) {
                if let Some(s) = str_params.get(&ident.to_ascii_lowercase()) {
                    return s.clone();
                }
                return ident.to_string();
            }
            let trimmed = v.trim();
            if !trimmed.starts_with('\'')
                && !trimmed.starts_with('"')
                && let Some(s) = str_params.get(&trimmed.to_ascii_lowercase())
            {
                return s.clone();
            }
            trimmed.trim_matches(|c| c == '\'' || c == '"').to_string()
        };

        let mut ts_paths: BTreeSet<PathBuf> = BTreeSet::new();
        let mut ibis_paths: BTreeSet<PathBuf> = BTreeSet::new();

        for stmt in stmts {
            let cur_path = sources.get(stmt.origin.span.file).map(|f| f.path.as_path());
            match &stmt.kind {
                StmtKind::Model(mc) if mc.model_type.eq_ignore_ascii_case("s") => {
                    for (k, v) in &mc.params {
                        if k.eq_ignore_ascii_case("tstonefile") {
                            let resolved_ref = resolve_path_ref(v);
                            if let Some(resolved) = search.resolve(cur_path, &resolved_ref) {
                                let key = std::fs::canonicalize(&resolved).unwrap_or(resolved);
                                if !self.touchstone.contains_key(&key) {
                                    ts_paths.insert(key);
                                }
                            }
                        }
                    }
                }
                StmtKind::Element(ec) => match &ec.kind {
                    ElementKind::SParam { params, .. } => {
                        for (k, v) in params {
                            if k.eq_ignore_ascii_case("tstonefile") {
                                let resolved_ref = resolve_path_ref(v);
                                if let Some(resolved) = search.resolve(cur_path, &resolved_ref) {
                                    let key = std::fs::canonicalize(&resolved).unwrap_or(resolved);
                                    if !self.touchstone.contains_key(&key) {
                                        ts_paths.insert(key);
                                    }
                                }
                            }
                        }
                    }
                    ElementKind::Ibis { params, .. } => {
                        for (k, v) in params {
                            if k.eq_ignore_ascii_case("file") {
                                let resolved_ref = resolve_path_ref(v);
                                if let Some(resolved) = search.resolve(cur_path, &resolved_ref) {
                                    let key = std::fs::canonicalize(&resolved).unwrap_or(resolved);
                                    if !self.ibis.contains_key(&key) {
                                        ibis_paths.insert(key);
                                    }
                                }
                            }
                        }
                    }
                    _ => {}
                },
                _ => {}
            }
        }

        if ts_paths.len() + ibis_paths.len() <= 1 {
            return;
        }

        let ts_vec: Vec<PathBuf> = ts_paths.into_iter().collect();
        let ibis_vec: Vec<PathBuf> = ibis_paths.into_iter().collect();

        let (parsed_ts, parsed_ibis) = rayon::join(
            || {
                ts_vec
                    .par_iter()
                    .filter_map(|p| {
                        sisim_touchstone::parse_file(p)
                            .ok()
                            .map(|net| (p.clone(), Arc::new(net)))
                    })
                    .collect::<Vec<_>>()
            },
            || {
                ibis_vec
                    .par_iter()
                    .filter_map(|p| {
                        sisim_ibis::parse_file(p)
                            .ok()
                            .map(|ib| (p.clone(), Arc::new(ib)))
                    })
                    .collect::<Vec<_>>()
            },
        );

        for (k, v) in parsed_ts {
            self.touchstone.insert(k, v);
        }
        for (k, v) in parsed_ibis {
            self.ibis.insert(k, v);
        }
    }

    pub fn resolve_existing_file(
        file_ref: &str,
        origin: &Origin,
        sources: &SourceMap,
        search: &SearchPath,
    ) -> Option<PathBuf> {
        let cur_path: Option<&Path> = sources.get(origin.span.file).map(|f| f.path.as_path());
        search.resolve(cur_path, file_ref)
    }
}
