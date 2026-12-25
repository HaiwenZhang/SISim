// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use thiserror::Error;

#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum NumberError {
    #[error("empty numeric literal")]
    Empty,
    #[error("invalid numeric literal '{0}'")]
    Invalid(String),
}

/// Parse an HSPICE engineering-notation number.
///
/// Suffixes (case-insensitive, per HSPICE):
/// - `T` = 1e12, `G` = 1e9, `MEG` or `X` = 1e6, `K` = 1e3
/// - `MIL` = 25.4e-6, `M` = 1e-3 (milli!), `U` = 1e-6, `N` = 1e-9
/// - `P` = 1e-12, `F` = 1e-15, `A` = 1e-18
///   Trailing unit characters (e.g., `Ohm`, `V`, `A`, `H`, `F`, `s`, `C`, `Hz`) are ignored.
pub fn parse_number(input: &str) -> Result<f64, NumberError> {
    let s = input.trim();
    if s.is_empty() {
        return Err(NumberError::Empty);
    }

    let bytes = s.as_bytes();
    let mut i = 0;

    if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
        i += 1;
    }

    let mut has_digits = false;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        has_digits = true;
        i += 1;
    }
    if i < bytes.len() && bytes[i] == b'.' {
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            has_digits = true;
            i += 1;
        }
    }
    if !has_digits {
        return Err(NumberError::Invalid(s.to_string()));
    }

    // Optional exponent (`e`/`E`/`d`/`D`)
    let mut exp_replaced = false;
    if i < bytes.len() && matches!(bytes[i], b'e' | b'E' | b'd' | b'D') {
        let save = i;
        let is_d = matches!(bytes[i], b'd' | b'D');
        i += 1;
        if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
            i += 1;
        }
        let exp_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        if i == exp_start {
            // Not an exponent (e.g. '10e' or '1d'); roll back
            i = save;
        } else if is_d {
            exp_replaced = true;
        }
    }

    let num_part = &s[..i];
    let base: f64 = if exp_replaced {
        let normalized = num_part.replace(['d', 'D'], "e");
        normalized
            .parse::<f64>()
            .map_err(|_| NumberError::Invalid(s.to_string()))?
    } else {
        num_part
            .parse::<f64>()
            .map_err(|_| NumberError::Invalid(s.to_string()))?
    };

    let suffix = &s[i..];
    if suffix.is_empty() {
        return Ok(base);
    }

    // Suffix must consist only of ASCII letters (and optional `%`?) — reject garbage like `10_foo` or `10+2`
    if !suffix.bytes().all(|b| b.is_ascii_alphabetic()) {
        return Err(NumberError::Invalid(s.to_string()));
    }

    let lower = suffix.to_ascii_lowercase();
    let scale = if lower.starts_with("meg") {
        1e6
    } else if lower.starts_with("mil") {
        25.4e-6
    } else if lower.starts_with('t') {
        1e12
    } else if lower.starts_with('g') {
        1e9
    } else if lower.starts_with('x') {
        1e6
    } else if lower.starts_with('k') {
        1e3
    } else if lower.starts_with('m') {
        1e-3
    } else if lower.starts_with('u') {
        1e-6
    } else if lower.starts_with('n') {
        1e-9
    } else if lower.starts_with('p') {
        1e-12
    } else if lower.starts_with('f') {
        1e-15
    } else if lower.starts_with('a') {
        // Be careful: standalone "a" / "amp" / "amps" as current unit vs atto?
        // In SPICE: `10a` = 10e-18 (atto), whereas `10mA` starts with 'm' (1e-3).
        // In IBIS: `1.5A` is rare (usually mA/uA), but `a` in SPICE is atto (1e-18).
        // Check exact "amp" / "amps": those are amperes (scale 1.0); "a" alone is atto.
        if lower == "amp" || lower == "amps" {
            1.0
        } else {
            1e-18
        }
    } else if matches!(
        lower.as_str(),
        "v" | "s" | "sec" | "hz" | "h" | "ohm" | "ohms" | "c" | "deg" | "rad" | "db"
    ) {
        1.0
    } else {
        return Err(NumberError::Invalid(s.to_string()));
    };

    Ok(base * scale)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn suffixes() {
        let cases = [
            ("50", 50.0),
            ("1T", 1e12),
            ("1G", 1e9),
            ("2.5MEG", 2.5e6),
            ("2.5meg", 2.5e6),
            ("3x", 3e6),
            ("4.7k", 4.7e3),
            ("10m", 10e-3),
            ("10M", 10e-3),
            ("1mil", 25.4e-6),
            ("22u", 22e-6),
            ("1n", 1e-9),
            ("100p", 100e-12),
            ("5f", 5e-15),
            ("2a", 2e-18),
            ("50Ohm", 50.0),
            ("50.000Ohm", 50.0),
            ("1.95nH", 1.95e-9),
            ("0.84pF", 0.84e-12),
            ("306.000mV", 0.306),
            ("2060.16m", 2.06016),
            ("1.5d-3", 1.5e-3),
            ("0.0000D+00", 0.0),
            ("1.0V", 1.0),
            ("50C", 50.0),
        ];
        for (s, expected) in cases {
            let got = parse_number(s).unwrap_or_else(|e| panic!("failed {s}: {e}"));
            assert!(
                (got - expected).abs() <= expected.abs() * 1e-12 + 1e-30,
                "{s}: got {got}, expected {expected}"
            );
        }
        assert!(parse_number("abc").is_err());
        assert!(parse_number("10+2").is_err());
    }
}
