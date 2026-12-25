// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::fmt;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DiagCode(pub &'static str);

impl fmt::Display for DiagCode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.0)
    }
}

// Loading & file errors
pub const E_FILE_NOT_FOUND: DiagCode = DiagCode("E0001");
pub const E_INCLUDE_CYCLE: DiagCode = DiagCode("E0002");
pub const E_LIB_SECTION_NOT_FOUND: DiagCode = DiagCode("E0003");
pub const E_IO_ERROR: DiagCode = DiagCode("E0004");

// Lexical & expression errors
pub const E_BAD_NUMBER: DiagCode = DiagCode("E0101");
pub const E_EXPR_SYNTAX: DiagCode = DiagCode("E0102");
pub const E_EXPR_EVAL: DiagCode = DiagCode("E0103");
pub const E_UNTERMINATED_QUOTE: DiagCode = DiagCode("E0104");

// Netlist syntax errors
pub const E_SYNTAX: DiagCode = DiagCode("E0201");
pub const E_ELEMENT_NODES: DiagCode = DiagCode("E0202");
pub const E_UNKNOWN_DOT: DiagCode = DiagCode("E0203");
pub const E_UNMATCHED_ENDS: DiagCode = DiagCode("E0204");
pub const E_UNCLOSED_SUBCKT: DiagCode = DiagCode("E0205");
pub const E_BAD_WAVEFORM: DiagCode = DiagCode("E0206");
pub const E_BAD_PAT_CHAR: DiagCode = DiagCode("E0207");
pub const E_BAD_PAT_RB: DiagCode = DiagCode("E0208");
pub const E_BAD_LFSR: DiagCode = DiagCode("E0209");

// Elaboration & binding errors
pub const E_UNDEF_PARAM: DiagCode = DiagCode("E0301");
pub const E_PARAM_CYCLE: DiagCode = DiagCode("E0302");
pub const E_UNDEF_SUBCKT: DiagCode = DiagCode("E0303");
pub const E_PORT_MISMATCH: DiagCode = DiagCode("E0304");
pub const E_UNDEF_MODEL: DiagCode = DiagCode("E0305");
pub const E_UNDEF_PAT: DiagCode = DiagCode("E0306");
pub const E_UNDEF_PROBE_NODE: DiagCode = DiagCode("E0307");
pub const E_DUPLICATE_SUBCKT: DiagCode = DiagCode("E0308");
pub const E_UNDEF_ELEMENT: DiagCode = DiagCode("E0309");
pub const E_NO_ANALYSIS: DiagCode = DiagCode("E0310");

// External format errors (Touchstone / IBIS)
pub const E_TOUCHSTONE_PARSE: DiagCode = DiagCode("E0401");
pub const E_TOUCHSTONE_PORTS: DiagCode = DiagCode("E0402");
pub const E_IBIS_PARSE: DiagCode = DiagCode("E0411");
pub const E_IBIS_MODEL_NOT_FOUND: DiagCode = DiagCode("E0412");
pub const E_IBIS_TERMINALS: DiagCode = DiagCode("E0413");
pub const E_IBIS_MISSING_TABLE: DiagCode = DiagCode("E0414");

// Capability errors
pub const E_CAP_UNSUPPORTED: DiagCode = DiagCode("E0501");
pub const E_CAP_STATEYE: DiagCode = DiagCode("E0502");
pub const E_CAP_AMI: DiagCode = DiagCode("E0503");
pub const E_CAP_PAT_HIGHZ: DiagCode = DiagCode("E0504");

// Runtime / solver errors
pub const E_SINGULAR_MATRIX: DiagCode = DiagCode("E0601");
pub const E_DC_NO_CONVERGENCE: DiagCode = DiagCode("E0602");
pub const E_TRAN_NO_CONVERGENCE: DiagCode = DiagCode("E0603");
pub const E_NON_FINITE: DiagCode = DiagCode("E0604");
pub const E_NGSPICE_FAILED: DiagCode = DiagCode("E0605");
pub const E_FIT_FAILED: DiagCode = DiagCode("E0606");

// Warnings
pub const W_IBIS_NON_MONOTONIC: DiagCode = DiagCode("W0101");
pub const W_PASSIVITY_ENFORCED: DiagCode = DiagCode("W0102");
pub const W_SUBCKT_REDEF: DiagCode = DiagCode("W0103");
pub const W_OPTION_IGNORED: DiagCode = DiagCode("W0104");
