// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::HashMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct NodeId(pub u32);

impl NodeId {
    pub const GROUND: Self = Self(0);

    pub const fn is_ground(self) -> bool {
        self.0 == 0
    }

    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

#[derive(Debug, Clone)]
pub struct NodeTable {
    names: Vec<String>,
    lookup: HashMap<String, NodeId>,
}

impl Default for NodeTable {
    fn default() -> Self {
        Self::new()
    }
}

impl NodeTable {
    pub fn new() -> Self {
        let mut lookup = HashMap::new();
        lookup.insert("0".to_string(), NodeId::GROUND);
        lookup.insert("gnd".to_string(), NodeId::GROUND);
        lookup.insert("gnd!".to_string(), NodeId::GROUND);
        Self {
            names: vec!["0".to_string()],
            lookup,
        }
    }

    pub fn intern(&mut self, name: &str) -> NodeId {
        let key = name.trim().to_ascii_lowercase();
        if let Some(&id) = self.lookup.get(&key) {
            return id;
        }
        let id = NodeId(self.names.len() as u32);
        self.names.push(key.clone());
        self.lookup.insert(key, id);
        id
    }

    /// Add an alias name (e.g. subcircuit port internal path) pointing to an existing `NodeId`.
    pub fn add_alias(&mut self, alias: &str, id: NodeId) {
        let key = alias.trim().to_ascii_lowercase();
        self.lookup.entry(key).or_insert(id);
    }

    pub fn lookup(&self, name: &str) -> Option<NodeId> {
        let key = name.trim().to_ascii_lowercase();
        self.lookup.get(&key).copied()
    }

    pub fn name(&self, id: NodeId) -> &str {
        self.names
            .get(id.0 as usize)
            .map(|s| s.as_str())
            .unwrap_or("?")
    }

    pub fn num_nodes(&self) -> usize {
        self.names.len()
    }

    /// Number of non-ground nodes (IDs `1..num_nodes`).
    pub fn num_non_ground(&self) -> usize {
        self.names.len().saturating_sub(1)
    }
}
