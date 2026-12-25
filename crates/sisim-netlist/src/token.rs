// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Field {
    /// Plain unquoted word (e.g. `R1`, `nd_pu`, `50`, `PULSE`)
    Word(String),
    /// Single- or double-quoted string (quotes stripped; `quote` remembers `'` or `"`)
    Quoted { quote: char, text: String },
    /// Braced expression `{...}` (outer braces stripped)
    Braced(String),
    /// Bracketed list `[7,6]` (outer brackets stripped)
    Bracketed(String),
    /// Parenthesized group `(...)` (outer parens stripped)
    Paren(String),
    /// `key=value` pair (handles `k=v`, `k = v`, `k="v"`, `k='v'`, `k=(...)`, `k=par('...')`)
    KeyVal { key: String, val: String },
}

impl Field {
    pub fn as_str(&self) -> &str {
        match self {
            Field::Word(s)
            | Field::Quoted { text: s, .. }
            | Field::Braced(s)
            | Field::Bracketed(s)
            | Field::Paren(s) => s.as_str(),
            Field::KeyVal { val, .. } => val.as_str(),
        }
    }

    pub fn raw_value(&self) -> String {
        match self {
            Field::Word(s) => s.clone(),
            Field::Quoted { quote: '\'', text } => format!("'{text}'"),
            Field::Quoted { text, .. } => text.clone(),
            Field::Braced(s) => format!("{{{s}}}"),
            Field::Bracketed(s) => format!("[{s}]"),
            Field::Paren(s) => format!("({s})"),
            Field::KeyVal { key, val } => format!("{key}={val}"),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum RawTok {
    Word(String),
    Quoted { quote: char, text: String },
    Braced(String),
    Bracketed(String),
    Paren(String),
    Eq,
}

fn tokenize_raw(input: &str) -> Result<Vec<RawTok>, String> {
    let bytes = input.as_bytes();
    let mut i = 0;
    let mut toks = Vec::new();

    while i < bytes.len() {
        let b = bytes[i];
        if b.is_ascii_whitespace() || b == b',' {
            i += 1;
            continue;
        }
        if b == b'=' {
            toks.push(RawTok::Eq);
            i += 1;
            continue;
        }
        if b == b'\'' || b == b'"' {
            let q = b as char;
            i += 1;
            let start = i;
            while i < bytes.len() && bytes[i] != b {
                i += 1;
            }
            if i >= bytes.len() {
                return Err(format!("unterminated {q} string"));
            }
            toks.push(RawTok::Quoted {
                quote: q,
                text: input[start..i].to_string(),
            });
            i += 1;
            continue;
        }
        if b == b'{' || b == b'[' || b == b'(' {
            let (open, close) = match b {
                b'{' => (b'{', b'}'),
                b'[' => (b'[', b']'),
                _ => (b'(', b')'),
            };
            i += 1;
            let start = i;
            let mut depth = 1usize;
            let mut in_sq = false;
            let mut in_dq = false;
            while i < bytes.len() && depth > 0 {
                let c = bytes[i];
                if c == b'\'' && !in_dq {
                    in_sq = !in_sq;
                } else if c == b'"' && !in_sq {
                    in_dq = !in_dq;
                } else if !in_sq && !in_dq {
                    if c == open {
                        depth += 1;
                    } else if c == close {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                }
                i += 1;
            }
            if depth != 0 {
                return Err(format!("unclosed '{}'", open as char));
            }
            let inner = input[start..i].to_string();
            i += 1;
            match open {
                b'{' => toks.push(RawTok::Braced(inner)),
                b'[' => toks.push(RawTok::Bracketed(inner)),
                _ => toks.push(RawTok::Paren(inner)),
            }
            continue;
        }

        // Plain word — stop at whitespace, `=`, quotes, `{`, `[`, `(`, `,`
        // Special case: preserve `v(a)` or `par('...')` as a single token if `(` immediately follows word!
        let start = i;
        while i < bytes.len() {
            let c = bytes[i];
            if c.is_ascii_whitespace() || matches!(c, b'=' | b',' | b'\'' | b'"' | b'{' | b'[') {
                break;
            }
            if c == b'(' {
                // Attach matching `(...)` to the preceding identifier (e.g. `v(n1)`, `v(a,b)`, `par('...')`, `eye(1)`)
                let mut depth = 1usize;
                let mut in_sq = false;
                let mut in_dq = false;
                i += 1;
                while i < bytes.len() && depth > 0 {
                    let ch = bytes[i];
                    if ch == b'\'' && !in_dq {
                        in_sq = !in_sq;
                    } else if ch == b'"' && !in_sq {
                        in_dq = !in_dq;
                    } else if !in_sq && !in_dq {
                        if ch == b'(' {
                            depth += 1;
                        } else if ch == b')' {
                            depth -= 1;
                        }
                    }
                    i += 1;
                }
                if depth != 0 {
                    return Err("unclosed '(' in call-like token".into());
                }
                break;
            }
            i += 1;
        }
        toks.push(RawTok::Word(input[start..i].to_string()));
    }

    Ok(toks)
}

/// Tokenize a logical line into structured `Field`s, folding `key = val` into `Field::KeyVal`.
pub fn tokenize_fields(input: &str) -> Result<Vec<Field>, String> {
    let raw = tokenize_raw(input)?;
    let mut fields = Vec::with_capacity(raw.len());
    let mut i = 0;

    while i < raw.len() {
        if let RawTok::Word(ref w) = raw[i]
            && i + 2 < raw.len()
            && matches!(raw[i + 1], RawTok::Eq)
        {
            let val = match &raw[i + 2] {
                RawTok::Word(s) => s.clone(),
                RawTok::Quoted { quote: '\'', text } => format!("'{text}'"),
                RawTok::Quoted { text, .. } => text.clone(),
                RawTok::Braced(s) => format!("{{{s}}}"),
                RawTok::Bracketed(s) => format!("[{s}]"),
                RawTok::Paren(s) => format!("({s})"),
                RawTok::Eq => "=".to_string(),
            };
            fields.push(Field::KeyVal {
                key: w.to_ascii_lowercase(),
                val,
            });
            i += 3;
            continue;
        }

        match &raw[i] {
            RawTok::Word(s) => fields.push(Field::Word(s.clone())),
            RawTok::Quoted { quote, text } => fields.push(Field::Quoted {
                quote: *quote,
                text: text.clone(),
            }),
            RawTok::Braced(s) => fields.push(Field::Braced(s.clone())),
            RawTok::Bracketed(s) => fields.push(Field::Bracketed(s.clone())),
            RawTok::Paren(s) => fields.push(Field::Paren(s.clone())),
            RawTok::Eq => fields.push(Field::Word("=".to_string())),
        }
        i += 1;
    }

    Ok(fields)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tokenize_real_hspice_cards() {
        let f = tokenize_fields(
            r#"B_u1 nd_pu nd_pd pad in en dig file = "soc.ibs" model = "m1" typ = typ"#,
        )
        .unwrap();
        assert_eq!(f.len(), 10);
        assert_eq!(
            f[7],
            Field::KeyVal {
                key: "file".into(),
                val: "soc.ibs".into()
            }
        );

        let f2 = tokenize_fields(".probe v_dqs=par('v(A) - v(B)') v(n1,n2)").unwrap();
        assert_eq!(f2.len(), 3);
        assert_eq!(
            f2[1],
            Field::KeyVal {
                key: "v_dqs".into(),
                val: "par('v(A) - v(B)')".into()
            }
        );
        assert_eq!(f2[2], Field::Word("v(n1,n2)".into()));
    }
}
