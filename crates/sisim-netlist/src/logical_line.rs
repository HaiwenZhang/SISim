// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::sync::Arc;

use sisim_source::{FileId, Span};

#[derive(Debug, Clone)]
pub struct LogicalLine {
    pub text: Arc<str>,
    pub span: Span,
    pub include_chain: Vec<Span>,
}

/// Strip inline comments (`$`) outside single/double quotes.
fn strip_inline_comment(line: &str) -> &str {
    let bytes = line.as_bytes();
    let mut in_single = false;
    let mut in_double = false;
    for (i, &b) in bytes.iter().enumerate() {
        match b {
            b'\'' if !in_double => in_single = !in_single,
            b'"' if !in_single => in_double = !in_double,
            b'$' if !in_single && !in_double => {
                return &line[..i];
            }
            _ => {}
        }
    }
    line
}

/// Split raw file text into HSPICE logical lines (handling title line, `*` comments,
/// `$` inline comments, and `+` line continuations).
pub fn split_logical_lines(
    file_id: FileId,
    content: &str,
    is_top_file: bool,
    include_chain: &[Span],
) -> (String, Vec<LogicalLine>) {
    let mut title = String::new();
    let mut out: Vec<LogicalLine> = Vec::new();
    let mut cur_text = String::new();
    let mut cur_start = 0usize;
    let mut cur_end = 0usize;
    let mut has_cur = false;

    let bytes = content.as_bytes();
    let mut offset = 0usize;
    let mut line_num = 0usize;

    while offset <= bytes.len() {
        if offset == bytes.len() {
            break;
        }
        let line_start = offset;
        while offset < bytes.len() && bytes[offset] != b'\n' {
            offset += 1;
        }
        let line_end = offset;
        if offset < bytes.len() && bytes[offset] == b'\n' {
            offset += 1;
        }
        line_num += 1;

        let raw_line = &content[line_start..line_end].trim_end_matches('\r');

        // Line 1 of top-level deck is always the title line in HSPICE
        if is_top_file && line_num == 1 {
            title = raw_line.trim().to_string();
            continue;
        }

        let trimmed_start = raw_line.trim_start();
        if trimmed_start.is_empty() || trimmed_start.starts_with('*') {
            continue;
        }

        let cleaned = strip_inline_comment(trimmed_start).trim_end();
        if cleaned.is_empty() {
            continue;
        }

        if let Some(rest) = cleaned.strip_prefix('+') {
            if has_cur {
                if !cur_text.ends_with(' ') {
                    cur_text.push(' ');
                }
                cur_text.push_str(rest.trim_start());
                cur_end = line_end;
            } else {
                // Orphan continuation line; start a new logical line so parser can report it
                cur_text.clear();
                cur_text.push_str(cleaned);
                cur_start = line_start;
                cur_end = line_end;
                has_cur = true;
            }
        } else {
            if has_cur {
                out.push(LogicalLine {
                    text: Arc::from(cur_text.as_str()),
                    span: Span::new(file_id, cur_start, cur_end),
                    include_chain: include_chain.to_vec(),
                });
            }
            cur_text.clear();
            cur_text.push_str(cleaned);
            cur_start = line_start;
            cur_end = line_end;
            has_cur = true;
        }
    }

    if has_cur {
        out.push(LogicalLine {
            text: Arc::from(cur_text.as_str()),
            span: Span::new(file_id, cur_start, cur_end),
            include_chain: include_chain.to_vec(),
        });
    }

    (title, out)
}
