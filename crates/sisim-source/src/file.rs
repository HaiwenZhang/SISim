// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::span::{LineCol, Span};

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FileId(pub u32);

#[derive(Debug, Clone)]
pub struct SourceFile {
    pub id: FileId,
    pub path: PathBuf,
    pub content: Arc<str>,
    line_starts: Vec<usize>,
}

impl SourceFile {
    pub fn new(id: FileId, path: PathBuf, content: impl Into<Arc<str>>) -> Self {
        let content: Arc<str> = content.into();
        let mut line_starts = vec![0usize];
        for (idx, b) in content.bytes().enumerate() {
            if b == b'\n' {
                line_starts.push(idx + 1);
            }
        }
        Self {
            id,
            path,
            content,
            line_starts,
        }
    }

    pub fn line_col(&self, offset: usize) -> LineCol {
        let clamped = offset.min(self.content.len());
        let line_idx = match self.line_starts.binary_search(&clamped) {
            Ok(i) => i,
            Err(i) => i.saturating_sub(1),
        };
        let line_start = self.line_starts[line_idx];
        let col = clamped.saturating_sub(line_start) + 1;
        LineCol {
            line: (line_idx + 1) as u32,
            col: col as u32,
        }
    }

    pub fn line_text(&self, line_1based: u32) -> Option<&str> {
        let idx = line_1based.checked_sub(1)? as usize;
        let start = *self.line_starts.get(idx)?;
        let end = self
            .line_starts
            .get(idx + 1)
            .copied()
            .unwrap_or(self.content.len());
        let slice = self.content.get(start..end)?;
        Some(slice.trim_end_matches(&['\r', '\n'][..]))
    }

    pub fn line_count(&self) -> usize {
        self.line_starts.len()
    }
}

#[derive(Debug, Default, Clone)]
pub struct SourceMap {
    files: Vec<Arc<SourceFile>>,
}

impl SourceMap {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_file(&mut self, path: PathBuf, content: impl Into<Arc<str>>) -> FileId {
        let id = FileId(self.files.len() as u32);
        self.files
            .push(Arc::new(SourceFile::new(id, path, content)));
        id
    }

    pub fn load_file(&mut self, path: &Path) -> io::Result<FileId> {
        let raw = fs::read(path)?;
        let content = match String::from_utf8(raw) {
            Ok(s) => s,
            Err(err) => {
                // Lossy Latin-1 fallback for legacy SPICE/IBIS files with non-UTF8 comments
                err.into_bytes().into_iter().map(|b| b as char).collect()
            }
        };
        Ok(self.add_file(path.to_path_buf(), content))
    }

    pub fn get(&self, id: FileId) -> Option<&Arc<SourceFile>> {
        self.files.get(id.0 as usize)
    }

    pub fn line_col(&self, span: Span) -> Option<LineCol> {
        self.get(span.file).map(|f| f.line_col(span.start))
    }

    pub fn format_span(&self, span: Span) -> String {
        match self.get(span.file) {
            Some(file) => {
                let lc = file.line_col(span.start);
                format!("{}:{}:{}", file.path.display(), lc.line, lc.col)
            }
            None => format!("<file:{}>:{}", span.file.0, span.start),
        }
    }
}
