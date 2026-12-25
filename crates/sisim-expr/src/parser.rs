// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 The SISim Authors

use thiserror::Error;

use crate::ast::{BinOp, Expr, UnaryOp};
use crate::number::parse_number;

#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum ParseError {
    #[error("unexpected end of expression")]
    UnexpectedEof,
    #[error("unexpected token '{0}'")]
    UnexpectedToken(String),
    #[error("expected '{expected}', found '{found}'")]
    Expected { expected: String, found: String },
    #[error("invalid number '{0}'")]
    BadNumber(String),
}

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Number(f64),
    Ident(String),
    Plus,
    Minus,
    Star,
    Slash,
    Pow,
    LParen,
    RParen,
    Comma,
    Question,
    Colon,
    Bang,
    EqEq,
    Ne,
    Lt,
    Le,
    Gt,
    Ge,
    AndAnd,
    OrOr,
}

fn tokenize(input: &str) -> Result<Vec<Tok>, ParseError> {
    let mut s = input.trim();
    if (s.starts_with('\'') && s.ends_with('\'') && s.len() >= 2)
        || (s.starts_with('{') && s.ends_with('}') && s.len() >= 2)
        || (s.starts_with('"') && s.ends_with('"') && s.len() >= 2)
    {
        s = &s[1..s.len() - 1];
    }

    let bytes = s.as_bytes();
    let mut i = 0;
    let mut toks = Vec::new();

    while i < bytes.len() {
        let b = bytes[i];
        if b.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        // Number starting with digit or `.digit`
        if b.is_ascii_digit() || (b == b'.' && i + 1 < bytes.len() && bytes[i + 1].is_ascii_digit())
        {
            let start = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            if i < bytes.len() && bytes[i] == b'.' {
                i += 1;
                while i < bytes.len() && bytes[i].is_ascii_digit() {
                    i += 1;
                }
            }
            if i < bytes.len() && matches!(bytes[i], b'e' | b'E' | b'd' | b'D') {
                let save = i;
                i += 1;
                if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
                    i += 1;
                }
                let exp_start = i;
                while i < bytes.len() && bytes[i].is_ascii_digit() {
                    i += 1;
                }
                if i == exp_start {
                    i = save;
                }
            }
            // Engineering suffix
            while i < bytes.len() && bytes[i].is_ascii_alphabetic() {
                i += 1;
            }
            let slice = &s[start..i];
            let val = parse_number(slice).map_err(|_| ParseError::BadNumber(slice.to_string()))?;
            toks.push(Tok::Number(val));
            continue;
        }

        // Identifier (may include dots for hierarchical names inside par('v(x1.n1)'))
        if b.is_ascii_alphabetic() || b == b'_' {
            let start = i;
            i += 1;
            while i < bytes.len()
                && (bytes[i].is_ascii_alphanumeric() || matches!(bytes[i], b'_' | b'.'))
            {
                i += 1;
            }
            toks.push(Tok::Ident(s[start..i].to_ascii_lowercase()));
            continue;
        }

        // Two-char operators
        if i + 1 < bytes.len() {
            match (b, bytes[i + 1]) {
                (b'*', b'*') => {
                    toks.push(Tok::Pow);
                    i += 2;
                    continue;
                }
                (b'=', b'=') => {
                    toks.push(Tok::EqEq);
                    i += 2;
                    continue;
                }
                (b'!', b'=') => {
                    toks.push(Tok::Ne);
                    i += 2;
                    continue;
                }
                (b'<', b'=') => {
                    toks.push(Tok::Le);
                    i += 2;
                    continue;
                }
                (b'>', b'=') => {
                    toks.push(Tok::Ge);
                    i += 2;
                    continue;
                }
                (b'&', b'&') => {
                    toks.push(Tok::AndAnd);
                    i += 2;
                    continue;
                }
                (b'|', b'|') => {
                    toks.push(Tok::OrOr);
                    i += 2;
                    continue;
                }
                _ => {}
            }
        }

        match b {
            b'+' => toks.push(Tok::Plus),
            b'-' => toks.push(Tok::Minus),
            b'*' => toks.push(Tok::Star),
            b'/' => toks.push(Tok::Slash),
            b'^' => toks.push(Tok::Pow),
            b'(' => toks.push(Tok::LParen),
            b')' => toks.push(Tok::RParen),
            b',' => toks.push(Tok::Comma),
            b'?' => toks.push(Tok::Question),
            b':' => toks.push(Tok::Colon),
            b'!' => toks.push(Tok::Bang),
            b'<' => toks.push(Tok::Lt),
            b'>' => toks.push(Tok::Gt),
            _ => {
                return Err(ParseError::UnexpectedToken((b as char).to_string()));
            }
        }
        i += 1;
    }

    Ok(toks)
}

struct Parser {
    toks: Vec<Tok>,
    pos: usize,
}

impl Parser {
    fn peek(&self) -> Option<&Tok> {
        self.toks.get(self.pos)
    }

    fn next(&mut self) -> Option<Tok> {
        if self.pos < self.toks.len() {
            let t = self.toks[self.pos].clone();
            self.pos += 1;
            Some(t)
        } else {
            None
        }
    }

    fn parse_ternary(&mut self) -> Result<Expr, ParseError> {
        let cond = self.parse_or()?;
        if matches!(self.peek(), Some(Tok::Question)) {
            self.next();
            let then_expr = self.parse_ternary()?;
            match self.next() {
                Some(Tok::Colon) => {}
                other => {
                    return Err(ParseError::Expected {
                        expected: ":".into(),
                        found: format!("{other:?}"),
                    });
                }
            }
            let else_expr = self.parse_ternary()?;
            Ok(Expr::Ternary {
                cond: Box::new(cond),
                then_expr: Box::new(then_expr),
                else_expr: Box::new(else_expr),
            })
        } else {
            Ok(cond)
        }
    }

    fn parse_or(&mut self) -> Result<Expr, ParseError> {
        let mut lhs = self.parse_and()?;
        while matches!(self.peek(), Some(Tok::OrOr)) {
            self.next();
            let rhs = self.parse_and()?;
            lhs = Expr::Binary {
                op: BinOp::Or,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
            };
        }
        Ok(lhs)
    }

    fn parse_and(&mut self) -> Result<Expr, ParseError> {
        let mut lhs = self.parse_cmp()?;
        while matches!(self.peek(), Some(Tok::AndAnd)) {
            self.next();
            let rhs = self.parse_cmp()?;
            lhs = Expr::Binary {
                op: BinOp::And,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
            };
        }
        Ok(lhs)
    }

    fn parse_cmp(&mut self) -> Result<Expr, ParseError> {
        let mut lhs = self.parse_add()?;
        while let Some(op) = match self.peek() {
            Some(Tok::EqEq) => Some(BinOp::Eq),
            Some(Tok::Ne) => Some(BinOp::Ne),
            Some(Tok::Lt) => Some(BinOp::Lt),
            Some(Tok::Le) => Some(BinOp::Le),
            Some(Tok::Gt) => Some(BinOp::Gt),
            Some(Tok::Ge) => Some(BinOp::Ge),
            _ => None,
        } {
            self.next();
            let rhs = self.parse_add()?;
            lhs = Expr::Binary {
                op,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
            };
        }
        Ok(lhs)
    }

    fn parse_add(&mut self) -> Result<Expr, ParseError> {
        let mut lhs = self.parse_mul()?;
        while let Some(op) = match self.peek() {
            Some(Tok::Plus) => Some(BinOp::Add),
            Some(Tok::Minus) => Some(BinOp::Sub),
            _ => None,
        } {
            self.next();
            let rhs = self.parse_mul()?;
            lhs = Expr::Binary {
                op,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
            };
        }
        Ok(lhs)
    }

    fn parse_mul(&mut self) -> Result<Expr, ParseError> {
        let mut lhs = self.parse_unary()?;
        while let Some(op) = match self.peek() {
            Some(Tok::Star) => Some(BinOp::Mul),
            Some(Tok::Slash) => Some(BinOp::Div),
            _ => None,
        } {
            self.next();
            let rhs = self.parse_unary()?;
            lhs = Expr::Binary {
                op,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
            };
        }
        Ok(lhs)
    }

    fn parse_unary(&mut self) -> Result<Expr, ParseError> {
        match self.peek() {
            Some(Tok::Plus) => {
                self.next();
                Ok(Expr::Unary {
                    op: UnaryOp::Pos,
                    expr: Box::new(self.parse_unary()?),
                })
            }
            Some(Tok::Minus) => {
                self.next();
                Ok(Expr::Unary {
                    op: UnaryOp::Neg,
                    expr: Box::new(self.parse_unary()?),
                })
            }
            Some(Tok::Bang) => {
                self.next();
                Ok(Expr::Unary {
                    op: UnaryOp::Not,
                    expr: Box::new(self.parse_unary()?),
                })
            }
            _ => self.parse_pow(),
        }
    }

    fn parse_pow(&mut self) -> Result<Expr, ParseError> {
        let lhs = self.parse_primary()?;
        if matches!(self.peek(), Some(Tok::Pow)) {
            self.next();
            // Right-associative power
            let rhs = self.parse_unary()?;
            Ok(Expr::Binary {
                op: BinOp::Pow,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
            })
        } else {
            Ok(lhs)
        }
    }

    fn parse_primary(&mut self) -> Result<Expr, ParseError> {
        match self.next() {
            Some(Tok::Number(v)) => Ok(Expr::Number(v)),
            Some(Tok::Ident(name)) => {
                if matches!(self.peek(), Some(Tok::LParen)) {
                    self.next();
                    let mut args = Vec::new();
                    if !matches!(self.peek(), Some(Tok::RParen)) {
                        loop {
                            args.push(self.parse_ternary()?);
                            if matches!(self.peek(), Some(Tok::Comma)) {
                                self.next();
                            } else {
                                break;
                            }
                        }
                    }
                    match self.next() {
                        Some(Tok::RParen) => Ok(Expr::Call { name, args }),
                        other => Err(ParseError::Expected {
                            expected: ")".into(),
                            found: format!("{other:?}"),
                        }),
                    }
                } else {
                    Ok(Expr::Ident(name))
                }
            }
            Some(Tok::LParen) => {
                let inner = self.parse_ternary()?;
                match self.next() {
                    Some(Tok::RParen) => Ok(inner),
                    other => Err(ParseError::Expected {
                        expected: ")".into(),
                        found: format!("{other:?}"),
                    }),
                }
            }
            Some(tok) => Err(ParseError::UnexpectedToken(format!("{tok:?}"))),
            None => Err(ParseError::UnexpectedEof),
        }
    }
}

pub fn parse_expr(input: &str) -> Result<Expr, ParseError> {
    let toks = tokenize(input)?;
    if toks.is_empty() {
        return Err(ParseError::UnexpectedEof);
    }
    let mut parser = Parser { toks, pos: 0 };
    let expr = parser.parse_ternary()?;
    if let Some(rem) = parser.peek() {
        return Err(ParseError::UnexpectedToken(format!("{rem:?}")));
    }
    Ok(expr)
}
