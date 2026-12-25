// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

pub mod code;
pub mod diag;
pub mod file;
pub mod origin;
pub mod search;
pub mod span;

pub use code::DiagCode;
pub use diag::{Diagnostic, Severity};
pub use file::{FileId, SourceFile, SourceMap};
pub use origin::Origin;
pub use search::SearchPath;
pub use span::{LineCol, Span};
