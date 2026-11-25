//! Splits a dictionary into tokens, each with the whitespace and comments
//! in front of it.
//!
//! The rules follow OpenFOAM's own reader where it matters for real files:
//! a word runs until whitespace or one of `"`, `;`, `{`, `}`, `[`, `]`, and
//! takes balanced parentheses with it (`div(phi,U)` is one word); a token
//! that starts like a number ends at `(`, so `3(1 2 3)` is a count and a
//! list. Comments are `//` to the end of the line and `/* ... */`.

use super::ParseError;
use super::syntax::{Span, Token, TokenKind};

pub(crate) struct Lexer<'a> {
    src: &'a str,
    bytes: &'a [u8],
    pos: usize,
}

fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c)
}

fn find(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    haystack.windows(needle.len()).position(|w| w == needle)
}

impl<'a> Lexer<'a> {
    pub(crate) fn new(src: &'a str, pos: usize) -> Self {
        Lexer { src, bytes: src.as_bytes(), pos }
    }

    fn at(&self, offset: usize) -> Option<u8> {
        self.bytes.get(self.pos + offset).copied()
    }

    fn error(&self, offset: usize, message: impl Into<String>) -> ParseError {
        ParseError::new(self.src, offset, message)
    }

    fn skip_trivia(&mut self) -> Result<(), ParseError> {
        while let Some(c) = self.at(0) {
            match c {
                c if is_space(c) => self.pos += 1,
                b'/' if self.at(1) == Some(b'/') => {
                    self.pos = match self.bytes[self.pos..].iter().position(|&c| c == b'\n') {
                        Some(i) => self.pos + i,
                        None => self.bytes.len(),
                    };
                }
                b'/' if self.at(1) == Some(b'*') => match find(&self.bytes[self.pos + 2..], b"*/") {
                    Some(i) => self.pos += 2 + i + 2,
                    None => return Err(self.error(self.pos, "this `/*` comment is never closed")),
                },
                _ => break,
            }
        }
        Ok(())
    }

    pub(crate) fn next(&mut self) -> Result<Token, ParseError> {
        let lead_start = self.pos;
        self.skip_trivia()?;
        let lead = Span::new(lead_start, self.pos);
        let start = self.pos;
        let Some(c) = self.at(0) else {
            return Ok(Token { kind: TokenKind::Eof, lead, text: Span::new(start, start) });
        };
        let single = |kind| (kind, 1);
        let (kind, len) = match c {
            b'{' => single(TokenKind::LBrace),
            b'}' => single(TokenKind::RBrace),
            b'(' => single(TokenKind::LParen),
            b')' => single(TokenKind::RParen),
            b'[' => single(TokenKind::LBracket),
            b']' => single(TokenKind::RBracket),
            b';' => single(TokenKind::Semicolon),
            b'"' => {
                self.scan_string()?;
                (TokenKind::String, 0)
            }
            b'#' if self.at(1) == Some(b'{') => {
                match find(&self.bytes[start + 2..], b"#}") {
                    Some(i) => self.pos = start + 2 + i + 2,
                    None => return Err(self.error(start, "this `#{` block is never closed with `#}`")),
                }
                (TokenKind::Verbatim, 0)
            }
            b'#' => {
                self.pos += 1;
                while matches!(self.at(0), Some(c) if c.is_ascii_alphanumeric() || c == b'_') {
                    self.pos += 1;
                }
                if self.pos == start + 1 {
                    return Err(
                        self.error(start, "`#` must start a directive such as `#include`, or a `#{ ... #}` block")
                    );
                }
                (TokenKind::Directive, 0)
            }
            b'$' => {
                self.pos += 1;
                if self.at(0) == Some(b'{') {
                    self.scan_braces(start)?;
                } else {
                    self.scan_word();
                }
                (TokenKind::Variable, 0)
            }
            _ => {
                self.scan_word();
                (TokenKind::Word, 0)
            }
        };
        self.pos += len;
        Ok(Token { kind, lead, text: Span::new(start, self.pos) })
    }

    /// From an opening `"` to the closing one, past backslash escapes.
    fn scan_string(&mut self) -> Result<(), ParseError> {
        let start = self.pos;
        self.pos += 1;
        while let Some(c) = self.at(0) {
            self.pos += 1;
            match c {
                b'\\' if self.at(0).is_some() => self.pos += 1,
                b'"' => return Ok(()),
                _ => {}
            }
        }
        Err(self.error(start, "this string is never closed with `\"`"))
    }

    /// From a `{` to its matching `}`, skipping strings.
    fn scan_braces(&mut self, error_at: usize) -> Result<(), ParseError> {
        let mut depth = 0usize;
        while let Some(c) = self.at(0) {
            match c {
                b'"' => {
                    self.scan_string()?;
                    continue;
                }
                b'{' => depth += 1,
                b'}' => {
                    depth -= 1;
                    if depth == 0 {
                        self.pos += 1;
                        return Ok(());
                    }
                }
                _ => {}
            }
            self.pos += 1;
        }
        Err(self.error(error_at, "these braces are never closed"))
    }

    fn scan_word(&mut self) {
        let first = self.at(0);
        let second = self.at(1);
        let numeric = match first {
            Some(b'0'..=b'9') => true,
            Some(b'-' | b'+' | b'.') => matches!(second, Some(b'0'..=b'9' | b'.')),
            _ => false,
        };
        let mut depth = 0usize;
        while let Some(c) = self.at(0) {
            match c {
                c if is_space(c) => break,
                b'"' | b';' | b'{' | b'}' | b'[' | b']' => break,
                b'/' if matches!(self.at(1), Some(b'/' | b'*')) => break,
                b'(' if numeric => break,
                b'(' => depth += 1,
                b')' if depth == 0 => break,
                b')' => depth -= 1,
                _ => {}
            }
            self.pos += 1;
        }
    }

    /// The braces that follow an expression directive (`#eval{ 2*$x }`),
    /// taken as one raw token. `brace` is the `{` token the parser already
    /// read; scanning restarts at it.
    pub(crate) fn raw_block(&mut self, brace: Token) -> Result<Token, ParseError> {
        let start = brace.text.start as usize;
        self.pos = start;
        self.scan_braces(start)?;
        Ok(Token { kind: TokenKind::Raw, lead: brace.lead, text: Span::new(start, self.pos) })
    }

    /// The rest of the line after a line directive, as one raw token, or
    /// `None` if nothing but blanks and a comment follows. Brackets and
    /// braces opened on the line may close on a later one; strings are
    /// skipped whole. Ends before a `;` or a `//` comment.
    pub(crate) fn raw_args(&mut self) -> Result<Option<Token>, ParseError> {
        let lead_start = self.pos;
        while matches!(self.at(0), Some(b' ' | b'\t')) {
            self.pos += 1;
        }
        let start = self.pos;
        let mut end = start;
        let mut depth = 0usize;
        while let Some(c) = self.at(0) {
            match c {
                b'\n' | b'\r' | b';' if depth == 0 => break,
                b'/' if depth == 0 && matches!(self.at(1), Some(b'/' | b'*')) => break,
                b'"' => {
                    self.scan_string()?;
                    end = self.pos;
                    continue;
                }
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' if depth == 0 => break,
                b')' | b']' | b'}' => depth -= 1,
                _ => {}
            }
            self.pos += 1;
            if !is_space(c) {
                end = self.pos;
            }
        }
        if depth > 0 {
            return Err(self.error(start, "a bracket opened here is never closed"));
        }
        self.pos = end;
        if end == start {
            self.pos = lead_start;
            return Ok(None);
        }
        Ok(Some(Token { kind: TokenKind::Raw, lead: Span::new(lead_start, start), text: Span::new(start, end) }))
    }

    /// An `#if` block as one raw token, from the `#if` to its matching
    /// `#endif`, found line by line without reading what is between.
    pub(crate) fn opaque_conditional(&mut self, start: Token) -> Result<Token, ParseError> {
        let from = start.text.start as usize;
        let mut depth = 0usize;
        let mut line_start = from;
        loop {
            let line_end = self.src[line_start..].find('\n').map_or(self.src.len(), |i| line_start + i);
            let line = &self.src[line_start..line_end];
            let trimmed = line.trim_start();
            let name = trimmed.strip_prefix('#').map(|rest| {
                let len = rest.bytes().take_while(|c| c.is_ascii_alphanumeric() || *c == b'_').count();
                &rest[..len]
            });
            match name {
                Some("if" | "ifeq") => depth += 1,
                Some("endif") => {
                    depth -= 1;
                    if depth == 0 {
                        let hash = line_start + (line.len() - trimmed.len());
                        self.pos = hash + "#endif".len();
                        return Ok(Token { kind: TokenKind::Raw, lead: start.lead, text: Span::new(from, self.pos) });
                    }
                }
                _ => {}
            }
            if line_end >= self.src.len() {
                return Err(self.error(from, "this `#if` has no matching `#endif`"));
            }
            line_start = line_end + 1;
        }
    }
}
