// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use thiserror::Error;

#[derive(Debug, Error)]
pub enum AmiError {
    #[error("failed to read AMI file '{path}': {source}")]
    Io {
        path: String,
        #[source]
        source: std::io::Error,
    },
    #[error("AMI syntax error: {0}")]
    Syntax(String),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AmiUsage {
    In,
    Out,
    InOut,
    Info,
    Dep,
}

impl AmiUsage {
    fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "in" => Some(Self::In),
            "out" => Some(Self::Out),
            "inout" => Some(Self::InOut),
            "info" => Some(Self::Info),
            "dep" => Some(Self::Dep),
            _ => None,
        }
    }

    pub fn is_input(self) -> bool {
        matches!(self, Self::In | Self::InOut)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum AmiAtom {
    Ident(String),
    Str(String),
}

impl AmiAtom {
    pub fn as_str(&self) -> &str {
        match self {
            AmiAtom::Ident(s) | AmiAtom::Str(s) => s.as_str(),
        }
    }

    pub fn format_ami_value(&self) -> String {
        match self {
            AmiAtom::Str(s) => format!("\"{s}\""),
            AmiAtom::Ident(s) => s.clone(),
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum SExpr {
    Atom(AmiAtom),
    List(Vec<SExpr>),
}

impl SExpr {
    pub fn as_list(&self) -> Option<&[SExpr]> {
        match self {
            SExpr::List(v) => Some(v),
            _ => None,
        }
    }

    pub fn as_atom(&self) -> Option<&AmiAtom> {
        match self {
            SExpr::Atom(a) => Some(a),
            _ => None,
        }
    }
}

#[derive(Debug, Clone)]
pub struct AmiParam {
    pub name: String,
    pub usage: Option<AmiUsage>,
    pub param_type: Option<String>,
    pub value: Option<AmiAtom>,
    pub children: Vec<AmiParam>,
}

impl AmiParam {
    pub fn is_branch(&self) -> bool {
        !self.children.is_empty() && self.usage.is_none()
    }

    pub fn find_child(&self, name: &str) -> Option<&AmiParam> {
        self.children
            .iter()
            .find(|c| c.name.eq_ignore_ascii_case(name))
    }

    pub fn as_bool(&self) -> Option<bool> {
        let s = self.value.as_ref()?.as_str().to_ascii_lowercase();
        match s.as_str() {
            "true" | "1" => Some(true),
            "false" | "0" => Some(false),
            _ => None,
        }
    }

    pub fn as_f64(&self) -> Option<f64> {
        let s = self.value.as_ref()?.as_str();
        s.parse::<f64>().ok()
    }

    pub fn as_usize(&self) -> Option<usize> {
        let s = self.value.as_ref()?.as_str();
        s.parse::<f64>().ok().map(|v| v.max(0.0).round() as usize)
    }

    pub fn as_string(&self) -> Option<String> {
        self.value.as_ref().map(|a| a.as_str().to_string())
    }
}

#[derive(Debug, Clone)]
pub struct AmiReserved {
    pub ami_version: Option<String>,
    pub init_returns_impulse: bool,
    pub getwave_exists: bool,
    pub use_init_output: bool,
    pub max_init_aggressors: usize,
    pub ignore_bits: usize,
    pub modulation: String,
    pub tx_dj_ui: f64,
    pub tx_rj_ui: f64,
    pub rx_dj_ui: f64,
    pub rx_rj_ui: f64,
    pub dc_offset_usage: Option<AmiUsage>,
    pub dc_offset_default: Option<f64>,
}

impl Default for AmiReserved {
    fn default() -> Self {
        Self {
            ami_version: None,
            init_returns_impulse: true,
            getwave_exists: false,
            use_init_output: true,
            max_init_aggressors: 0,
            ignore_bits: 0,
            modulation: "NRZ".to_string(),
            tx_dj_ui: 0.0,
            tx_rj_ui: 0.0,
            rx_dj_ui: 0.0,
            rx_rj_ui: 0.0,
            dc_offset_usage: None,
            dc_offset_default: None,
        }
    }
}

#[derive(Debug, Clone)]
pub struct AmiFile {
    pub root_name: String,
    pub reserved: AmiReserved,
    pub reserved_params: Vec<AmiParam>,
    pub model_specific: Vec<AmiParam>,
}

#[derive(Debug, Clone)]
enum Tok {
    LParen,
    RParen,
    Atom(AmiAtom),
}

fn tokenize_ami(input: &str) -> Result<Vec<Tok>, AmiError> {
    let bytes = input.as_bytes();
    let n = bytes.len();
    let mut i = 0usize;
    let mut toks = Vec::new();

    while i < n {
        let b = bytes[i];
        if b.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        // IBIS .ami comments start with `|` (and tolerate `;` or `//`)
        if b == b'|' || b == b';' || (b == b'/' && i + 1 < n && bytes[i + 1] == b'/') {
            while i < n && bytes[i] != b'\n' {
                i += 1;
            }
            continue;
        }
        if b == b'(' {
            toks.push(Tok::LParen);
            i += 1;
            continue;
        }
        if b == b')' {
            toks.push(Tok::RParen);
            i += 1;
            continue;
        }
        if b == b'"' {
            i += 1;
            let start = i;
            let mut s = String::new();
            while i < n && bytes[i] != b'"' {
                if bytes[i] == b'\\' && i + 1 < n {
                    i += 1;
                    s.push(bytes[i] as char);
                    i += 1;
                } else {
                    s.push(bytes[i] as char);
                    i += 1;
                }
            }
            if i >= n {
                return Err(AmiError::Syntax(format!(
                    "unterminated string literal at byte {start}"
                )));
            }
            i += 1;
            toks.push(Tok::Atom(AmiAtom::Str(s)));
            continue;
        }
        let start = i;
        while i < n
            && !bytes[i].is_ascii_whitespace()
            && !matches!(bytes[i], b'(' | b')' | b'|' | b';' | b'"')
        {
            i += 1;
        }
        let word = input[start..i].to_string();
        toks.push(Tok::Atom(AmiAtom::Ident(word)));
    }
    Ok(toks)
}

fn parse_sexpr(toks: &[Tok], pos: &mut usize) -> Result<SExpr, AmiError> {
    if *pos >= toks.len() {
        return Err(AmiError::Syntax("unexpected end of .ami file".into()));
    }
    match &toks[*pos] {
        Tok::LParen => {
            *pos += 1;
            let mut items = Vec::new();
            while *pos < toks.len() {
                if matches!(toks[*pos], Tok::RParen) {
                    *pos += 1;
                    return Ok(SExpr::List(items));
                }
                items.push(parse_sexpr(toks, pos)?);
            }
            Err(AmiError::Syntax("unclosed '(' in .ami file".into()))
        }
        Tok::RParen => Err(AmiError::Syntax("unexpected ')' in .ami file".into())),
        Tok::Atom(a) => {
            *pos += 1;
            Ok(SExpr::Atom(a.clone()))
        }
    }
}

fn is_meta_keyword(name: &str) -> bool {
    matches!(
        name.to_ascii_lowercase().as_str(),
        "usage"
            | "type"
            | "value"
            | "default"
            | "format"
            | "range"
            | "list"
            | "list_tip"
            | "corner"
            | "increment"
            | "steps"
            | "table"
            | "gaussian"
            | "dual-dirac"
            | "djordjevicsarkar"
            | "description"
            | "labels"
    )
}

fn parse_param_node(expr: &SExpr) -> Option<AmiParam> {
    let items = expr.as_list()?;
    let name = items.first()?.as_atom()?.as_str().to_string();
    let mut usage: Option<AmiUsage> = None;
    let mut param_type: Option<String> = None;
    let mut explicit_value: Option<AmiAtom> = None;
    let mut default_value: Option<AmiAtom> = None;
    let mut format_value: Option<AmiAtom> = None;
    let mut children: Vec<AmiParam> = Vec::new();

    for sub in items.iter().skip(1) {
        let Some(sub_list) = sub.as_list() else {
            // Simple `(Name Value)` leaf
            if let Some(a) = sub.as_atom()
                && explicit_value.is_none()
            {
                explicit_value = Some(a.clone());
            }
            continue;
        };
        let Some(key_atom) = sub_list.first().and_then(SExpr::as_atom) else {
            continue;
        };
        let key_l = key_atom.as_str().to_ascii_lowercase();
        if is_meta_keyword(&key_l) {
            match key_l.as_str() {
                "usage" => {
                    if let Some(v) = sub_list.get(1).and_then(SExpr::as_atom) {
                        usage = AmiUsage::parse(v.as_str());
                    }
                }
                "type" => {
                    if let Some(v) = sub_list.get(1).and_then(SExpr::as_atom) {
                        param_type = Some(v.as_str().to_string());
                    }
                }
                "value" => {
                    if let Some(v) = sub_list.get(1).and_then(SExpr::as_atom) {
                        explicit_value = Some(v.clone());
                    }
                }
                "default" => {
                    if let Some(v) = sub_list.get(1).and_then(SExpr::as_atom) {
                        default_value = Some(v.clone());
                    }
                }
                "range" | "list" | "corner" | "increment" | "steps" => {
                    if format_value.is_none()
                        && let Some(v) = sub_list.get(1).and_then(SExpr::as_atom)
                    {
                        format_value = Some(v.clone());
                    }
                }
                "format" => {
                    // `(Format Value <v>)` or `(Format Range <typ> <min> <max>)` or `(Format List ...)`
                    if let Some(v) = sub_list.get(2).and_then(SExpr::as_atom)
                        && format_value.is_none()
                    {
                        format_value = Some(v.clone());
                    }
                }
                _ => {}
            }
        } else if let Some(child) = parse_param_node(sub) {
            children.push(child);
        }
    }

    let value = explicit_value.or(default_value).or(format_value);
    Some(AmiParam {
        name,
        usage,
        param_type,
        value,
        children,
    })
}

impl AmiFile {
    pub fn parse_file(path: &Path) -> Result<Self, AmiError> {
        let content = fs::read_to_string(path).map_err(|source| AmiError::Io {
            path: path.display().to_string(),
            source,
        })?;
        Self::parse_str(&content)
    }

    pub fn parse_str(content: &str) -> Result<Self, AmiError> {
        let toks = tokenize_ami(content)?;
        let mut pos = 0usize;
        let root_expr = parse_sexpr(&toks, &mut pos)?;
        let root_items = root_expr
            .as_list()
            .ok_or_else(|| AmiError::Syntax("root of .ami file must be a list".into()))?;
        let root_name = root_items
            .first()
            .and_then(SExpr::as_atom)
            .ok_or_else(|| AmiError::Syntax("missing root model name in .ami file".into()))?
            .as_str()
            .to_string();

        let mut reserved_params = Vec::new();
        let mut model_specific = Vec::new();
        for item in root_items.iter().skip(1) {
            let Some(list) = item.as_list() else {
                continue;
            };
            let Some(section) = list.first().and_then(SExpr::as_atom) else {
                continue;
            };
            match section.as_str().to_ascii_lowercase().as_str() {
                "reserved_parameters" => {
                    for sub in list.iter().skip(1) {
                        if let Some(p) = parse_param_node(sub) {
                            reserved_params.push(p);
                        }
                    }
                }
                "model_specific" => {
                    for sub in list.iter().skip(1) {
                        if let Some(p) = parse_param_node(sub) {
                            model_specific.push(p);
                        }
                    }
                }
                _ => {}
            }
        }

        let mut reserved = AmiReserved::default();
        for p in &reserved_params {
            match p.name.to_ascii_lowercase().as_str() {
                "ami_version" => reserved.ami_version = p.as_string(),
                "init_returns_impulse" => {
                    if let Some(b) = p.as_bool() {
                        reserved.init_returns_impulse = b;
                    }
                }
                "getwave_exists" => {
                    if let Some(b) = p.as_bool() {
                        reserved.getwave_exists = b;
                    }
                }
                "use_init_output" => {
                    if let Some(b) = p.as_bool() {
                        reserved.use_init_output = b;
                    }
                }
                "max_init_aggressors" => {
                    if let Some(n) = p.as_usize() {
                        reserved.max_init_aggressors = n;
                    }
                }
                "ignore_bits" => {
                    if let Some(n) = p.as_usize() {
                        reserved.ignore_bits = n;
                    }
                }
                "modulation" => {
                    if let Some(s) = p.as_string() {
                        reserved.modulation = s;
                    }
                }
                "tx_dj" => {
                    if let Some(v) = p.as_f64() {
                        reserved.tx_dj_ui = v;
                    }
                }
                "tx_rj" => {
                    if let Some(v) = p.as_f64() {
                        reserved.tx_rj_ui = v;
                    }
                }
                "rx_dj" => {
                    if let Some(v) = p.as_f64() {
                        reserved.rx_dj_ui = v;
                    }
                }
                "rx_rj" => {
                    if let Some(v) = p.as_f64() {
                        reserved.rx_rj_ui = v;
                    }
                }
                "dc_offset" => {
                    reserved.dc_offset_usage = p.usage;
                    reserved.dc_offset_default = p.as_f64();
                }
                _ => {}
            }
        }

        Ok(Self {
            root_name,
            reserved,
            reserved_params,
            model_specific,
        })
    }

    /// Serialize `AMI_parameters_in` string per IBIS v7.2 Section 10.2.2:
    /// includes ONLY `Usage In` / `Usage InOut` parameters, unwrapping `Reserved_Parameters`
    /// and `Model_Specific` directly under `(<root_name>...)`.
    pub fn build_parameters_in(
        &self,
        overrides: &[(String, String)],
        computed_dc_offset: Option<f64>,
    ) -> String {
        let ov_map: HashMap<String, String> = overrides
            .iter()
            .map(|(k, v)| (k.to_ascii_lowercase(), v.clone()))
            .collect();

        let mut out = format!("({}", self.root_name);
        for p in &self.reserved_params {
            serialize_param_in(p, "", &ov_map, computed_dc_offset, &mut out);
        }
        for p in &self.model_specific {
            serialize_param_in(p, "", &ov_map, None, &mut out);
        }
        out.push(')');
        out
    }
}

fn serialize_param_in(
    p: &AmiParam,
    prefix: &str,
    overrides: &HashMap<String, String>,
    dc_offset: Option<f64>,
    out: &mut String,
) {
    let full_path = if prefix.is_empty() {
        p.name.to_ascii_lowercase()
    } else {
        format!("{prefix}.{}", p.name.to_ascii_lowercase())
    };

    if p.is_branch() {
        let mut inner = String::new();
        for ch in &p.children {
            serialize_param_in(ch, &full_path, overrides, None, &mut inner);
        }
        if !inner.is_empty() {
            out.push('(');
            out.push_str(&p.name);
            out.push_str(&inner);
            out.push(')');
        }
        return;
    }

    let Some(u) = p.usage else {
        return;
    };
    if !u.is_input() {
        return;
    }

    let formatted_val = if p.name.eq_ignore_ascii_case("dc_offset")
        && let Some(dc) = dc_offset
    {
        format!("{dc:.6}")
    } else if let Some(ov) = overrides
        .get(&full_path)
        .or_else(|| overrides.get(&p.name.to_ascii_lowercase()))
    {
        if p.param_type
            .as_deref()
            .is_some_and(|t| t.eq_ignore_ascii_case("string"))
            && !ov.starts_with('"')
        {
            format!("\"{ov}\"")
        } else {
            ov.clone()
        }
    } else if let Some(val) = &p.value {
        if p.param_type
            .as_deref()
            .is_some_and(|t| t.eq_ignore_ascii_case("string"))
            && matches!(val, AmiAtom::Ident(_))
        {
            format!("\"{}\"", val.as_str())
        } else {
            val.format_ami_value()
        }
    } else {
        return;
    };

    out.push('(');
    out.push_str(&p.name);
    out.push(' ');
    out.push_str(&formatted_val);
    out.push(')');
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_ami_and_build_parameters_in_matches_ibis_v72() {
        let sample = r#"
        (demo_rx
          (Reserved_Parameters
            (AMI_Version (Usage Info) (Type String) (Value "7.1"))
            (Init_Returns_Impulse (Usage Info) (Type Boolean) (Value True))
            (GetWave_Exists (Usage Info) (Type Boolean) (Value True))
            (Ignore_Bits (Usage Info) (Type Integer) (Value 50000))
            (Modulation (Usage In) (Type String) (Value "NRZ"))
            (DC_Offset (Usage In) (Type Float) (Value 0.7))
          )
          (Model_Specific
            (CTLE
              (Mode (Usage In) (Type Integer) (List 1 0) (Default 1))
              (GainOut (Usage Out) (Type Float) (Value 0))
            )
            (DFE
              (Tap1 (Usage InOut) (Type Integer) (Range 0 -40 10) (Default 0))
            )
          )
        )
        "#;
        let ami = AmiFile::parse_str(sample).expect("parse ami");
        assert_eq!(ami.root_name, "demo_rx");
        assert!(ami.reserved.init_returns_impulse);
        assert!(ami.reserved.getwave_exists);
        assert_eq!(ami.reserved.ignore_bits, 50_000);
        assert_eq!(ami.reserved.dc_offset_usage, Some(AmiUsage::In));

        let params_in = ami.build_parameters_in(&[], Some(0.772214));
        assert_eq!(
            params_in,
            "(demo_rx(Modulation \"NRZ\")(DC_Offset 0.772214)(CTLE(Mode 1))(DFE(Tap1 0)))"
        );
    }
}
