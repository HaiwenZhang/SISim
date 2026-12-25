// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::path::{Path, PathBuf};

/// HSPICE file search strategy:
/// 1. If path is absolute, check directly.
/// 2. Relative to the directory of the referencing file.
/// 3. Relative to the top-level deck directory.
/// 4. Relative to each `.OPTION SEARCH` directory.
/// 5. Relative to the current working directory.
#[derive(Debug, Default, Clone)]
pub struct SearchPath {
    pub top_dir: Option<PathBuf>,
    pub search_dirs: Vec<PathBuf>,
}

impl SearchPath {
    pub fn new(top_dir: Option<PathBuf>) -> Self {
        Self {
            top_dir,
            search_dirs: Vec::new(),
        }
    }

    pub fn add_search_dir(&mut self, dir: PathBuf) {
        if !self.search_dirs.contains(&dir) {
            self.search_dirs.push(dir);
        }
    }

    pub fn resolve(&self, current_file: Option<&Path>, target: &str) -> Option<PathBuf> {
        let cleaned = target.trim().trim_matches(|c| c == '\'' || c == '"');
        let p = Path::new(cleaned);
        if p.is_absolute() {
            return p.exists().then(|| p.to_path_buf());
        }

        if let Some(cur) = current_file
            && let Some(dir) = cur.parent()
        {
            let cand = dir.join(p);
            if cand.exists() {
                return Some(cand);
            }
        }

        if let Some(top) = &self.top_dir {
            let cand = top.join(p);
            if cand.exists() {
                return Some(cand);
            }
        }

        for dir in &self.search_dirs {
            let cand = dir.join(p);
            if cand.exists() {
                return Some(cand);
            }
        }

        if p.exists() {
            return Some(p.to_path_buf());
        }

        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::file::SourceMap;
    use crate::span::Span;

    #[test]
    fn line_col_and_format() {
        let mut sm = SourceMap::new();
        let fid = sm.add_file(PathBuf::from("deck.sp"), "title\nR1 a b 50\n.end\n");
        let lc = sm.line_col(Span::new(fid, 6, 15)).unwrap();
        assert_eq!(lc.line, 2);
        assert_eq!(lc.col, 1);
        assert_eq!(sm.get(fid).unwrap().line_text(2), Some("R1 a b 50"));
    }
}
