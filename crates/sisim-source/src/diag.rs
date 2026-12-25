// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fmt;

use crate::code::DiagCode;
use crate::file::SourceMap;
use crate::origin::Origin;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Severity {
    Error,
    Warning,
    Note,
}

impl fmt::Display for Severity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Severity::Error => f.write_str("error"),
            Severity::Warning => f.write_str("warning"),
            Severity::Note => f.write_str("note"),
        }
    }
}

#[derive(Debug, Clone)]
pub struct Diagnostic {
    pub severity: Severity,
    pub code: DiagCode,
    pub message: String,
    pub origin: Origin,
    pub notes: Vec<String>,
}

impl Diagnostic {
    pub fn error(code: DiagCode, message: impl Into<String>, origin: Origin) -> Self {
        Self {
            severity: Severity::Error,
            code,
            message: message.into(),
            origin,
            notes: Vec::new(),
        }
    }

    pub fn warning(code: DiagCode, message: impl Into<String>, origin: Origin) -> Self {
        Self {
            severity: Severity::Warning,
            code,
            message: message.into(),
            origin,
            notes: Vec::new(),
        }
    }

    pub fn with_note(mut self, note: impl Into<String>) -> Self {
        self.notes.push(note.into());
        self
    }

    pub fn is_error(&self) -> bool {
        self.severity == Severity::Error
    }

    pub fn render(&self, sources: &SourceMap) -> String {
        let mut out = String::new();
        out.push_str(&format!(
            "{}[{}]: {}\n",
            self.severity, self.code, self.message
        ));
        if !self.origin.span.is_dummy() {
            out.push_str(&format!(
                "  --> {}\n",
                sources.format_span(self.origin.span)
            ));
            if let Some(file) = sources.get(self.origin.span.file) {
                let lc = file.line_col(self.origin.span.start);
                if let Some(line) = file.line_text(lc.line) {
                    out.push_str(&format!("   | {}\n", line));
                }
            }
        }
        if !self.origin.hier_path.is_empty() {
            out.push_str(&format!("  in hierarchy: {}\n", self.origin.hier_path));
        }
        for inc in self.origin.include_chain.iter().rev() {
            if !inc.is_dummy() {
                out.push_str(&format!("  included from: {}\n", sources.format_span(*inc)));
            }
        }
        for note in &self.notes {
            out.push_str(&format!("  note: {note}\n"));
        }
        out
    }
}
