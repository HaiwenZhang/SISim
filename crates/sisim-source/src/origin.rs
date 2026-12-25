// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::sync::Arc;

use crate::span::Span;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Origin {
    pub span: Span,
    pub include_chain: Vec<Span>,
    pub hier_path: Arc<str>,
}

impl Origin {
    pub fn top(span: Span) -> Self {
        Self {
            span,
            include_chain: Vec::new(),
            hier_path: Arc::from(""),
        }
    }

    pub fn with_include_chain(mut self, chain: Vec<Span>) -> Self {
        self.include_chain = chain;
        self
    }

    pub fn with_hier(mut self, hier: impl Into<Arc<str>>) -> Self {
        self.hier_path = hier.into();
        self
    }

    pub fn synthetic() -> Self {
        Self::top(Span::dummy())
    }
}
