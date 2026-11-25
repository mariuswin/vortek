//! OpenFOAM dictionaries, read and edited without losing anything.
//!
//! [`Document::parse`] reads a dictionary into a syntax tree that keeps
//! every byte: comments, layout, `#include` and the other directives,
//! `$variables`, quoted regular-expression keys and `#{ ... #}` code. Its
//! [`Display`](std::fmt::Display) prints the file back exactly as it was.
//!
//! On top of that:
//!
//! - [`Document::get`] finds an entry by its path, `"solvers/p/tolerance"`.
//! - [`Document::set`] and [`Document::remove`] change one entry and leave
//!   the rest of the file as it was.
//! - [`diff`] compares two dictionaries by their entries, not their text:
//!   changes to comments or layout do not count.
//!
//! The parser reads what OpenFOAM writes and what people write by hand. It
//! does not evaluate anything: `#include` is not followed, `$variables` are
//! not expanded and `#if` blocks are kept as they are. A path is matched
//! against keys literally, so `"(U|k)Final"` is found with the path
//! segment `(U|k)Final`, not by matching the regular expression.

mod diff;
mod edit;
mod lexer;
mod parser;
pub mod syntax;

use std::borrow::Cow;
use std::fmt;

pub use diff::{Change, ChangeKind, diff};
pub use edit::EditError;
use parser::Parser;
use syntax::{Body, Entry, Item, Token, TokenKind, Value};

/// Where and why a dictionary does not parse.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParseError {
    /// 1-based line.
    pub line: usize,
    /// 1-based column, in characters.
    pub column: usize,
    /// Byte offset in the input.
    pub offset: usize,
    pub message: String,
}

impl ParseError {
    pub(crate) fn new(src: &str, offset: usize, message: impl Into<String>) -> Self {
        let offset = offset.min(src.len());
        let before = &src[..offset];
        let line = before.matches('\n').count() + 1;
        let line_start = before.rfind('\n').map_or(0, |i| i + 1);
        let column = before[line_start..].chars().count() + 1;
        ParseError { line, column, offset, message: message.into() }
    }
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}, column {}: {}", self.line, self.column, self.message)
    }
}

impl std::error::Error for ParseError {}

/// A parsed dictionary.
#[derive(Clone, Debug)]
pub struct Document {
    /// The source, followed by the text of any edits. Tokens point into it.
    text: String,
    body: Body,
    eof: Token,
}

impl Document {
    pub fn parse(src: &str) -> Result<Document, ParseError> {
        if src.len() >= u32::MAX as usize {
            return Err(ParseError::new(src, 0, "the file is too large (4 GB or more)"));
        }
        let (body, eof) = Parser::new(src, 0).file()?;
        Ok(Document { text: src.to_owned(), body, eof })
    }

    /// The top-level items.
    pub fn body(&self) -> &Body {
        &self.body
    }

    /// The text of a token of this document.
    pub fn token_text(&self, t: &Token) -> &str {
        &self.text[t.text.range()]
    }

    /// The entry at `path`, segments separated by `/`. With several entries
    /// of the same key, the last one counts, as in OpenFOAM.
    pub fn get(&self, path: &str) -> Option<&Entry> {
        self.get_path(&split_path(path))
    }

    /// The entry at `path`, given as segments. Use this when a key itself
    /// contains a `/`.
    pub fn get_path(&self, path: &[&str]) -> Option<&Entry> {
        let (last, parents) = path.split_last()?;
        let mut body = &self.body;
        for seg in parents {
            body = &self.find(body, seg)?.dict()?.body;
        }
        self.find(body, last)
    }

    /// The value of an entry in a normalised form: tokens separated by
    /// single spaces, no comments, dictionaries on one line. Two values
    /// that differ only in layout give the same text.
    pub fn value_text(&self, entry: &Entry) -> String {
        let mut out = String::new();
        norm_values(&self.text, &entry.values, &mut out);
        out
    }

    /// The key an entry is found under: a word as it is, a quoted key
    /// without its quotes. Entries keyed by a directive (`#default a 1;`)
    /// have none.
    pub fn entry_key<'d>(&'d self, entry: &Entry) -> Option<Cow<'d, str>> {
        key_of(&self.text, entry)
    }

    fn find<'b>(&self, body: &'b Body, key: &str) -> Option<&'b Entry> {
        find_index(&self.text, body, key).map(|i| match &body.items[i] {
            Item::Entry(e) => e,
            _ => unreachable!("find_index returns entries only"),
        })
    }
}

impl fmt::Display for Document {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut out = String::with_capacity(self.text.len());
        let mut push = |t: &Token| {
            out.push_str(&self.text[t.lead.range()]);
            out.push_str(&self.text[t.text.range()]);
        };
        self.body.for_each_token(&mut push);
        push(&self.eof);
        f.write_str(&out)
    }
}

pub(crate) fn split_path(path: &str) -> Vec<&str> {
    path.split('/').filter(|s| !s.is_empty()).collect()
}

fn key_of<'s>(src: &'s str, entry: &Entry) -> Option<Cow<'s, str>> {
    let text = &src[entry.key.text.range()];
    match entry.key.kind {
        TokenKind::Word => Some(Cow::Borrowed(text)),
        TokenKind::String => Some(Cow::Borrowed(&text[1..text.len() - 1])),
        _ => None,
    }
}

/// Index of the last entry with this key.
pub(crate) fn find_index(src: &str, body: &Body, key: &str) -> Option<usize> {
    body.items.iter().rposition(|item| match item {
        Item::Entry(e) => key_of(src, e).as_deref() == Some(key),
        _ => false,
    })
}

fn push_collapsed(text: &str, out: &mut String) {
    let mut words = text.split_ascii_whitespace();
    if let Some(w) = words.next() {
        out.push_str(w);
    }
    for w in words {
        out.push(' ');
        out.push_str(w);
    }
}

pub(crate) fn norm_values(src: &str, values: &[Value], out: &mut String) {
    for (i, v) in values.iter().enumerate() {
        if i > 0 {
            out.push(' ');
        }
        norm_value(src, v, out);
    }
}

pub(crate) fn norm_value(src: &str, value: &Value, out: &mut String) {
    match value {
        Value::Token(t) if t.kind == TokenKind::Raw => push_collapsed(&src[t.text.range()], out),
        Value::Token(t) => out.push_str(&src[t.text.range()]),
        Value::List(g) | Value::Dims(g) => {
            out.push_str(&src[g.open.text.range()]);
            norm_values(src, &g.items, out);
            out.push_str(&src[g.close.text.range()]);
        }
        Value::Dict(d) => {
            out.push('{');
            for item in &d.body.items {
                if !matches!(item, Item::Stray(_)) {
                    out.push(' ');
                    norm_item(src, item, out);
                }
                // A line directive takes the rest of its line: end it, so
                // the text still parses as the same dictionary.
                if matches!(item, Item::Directive(_) | Item::Opaque(_)) {
                    out.push('\n');
                }
            }
            out.push_str(" }");
        }
    }
}

pub(crate) fn norm_item(src: &str, item: &Item, out: &mut String) {
    match item {
        Item::Entry(e) => {
            out.push_str(&src[e.key.text.range()]);
            if !e.values.is_empty() {
                out.push(' ');
                norm_values(src, &e.values, out);
            }
            if !matches!(e.values.last(), Some(Value::Dict(_))) {
                out.push(';');
            }
        }
        Item::Directive(d) => {
            out.push_str(&src[d.name.text.range()]);
            if let Some(args) = &d.args {
                out.push(' ');
                push_collapsed(&src[args.text.range()], out);
            }
        }
        Item::Expand { var, .. } => {
            out.push_str(&src[var.text.range()]);
            out.push(';');
        }
        Item::Value(v) => norm_value(src, v, out),
        // Line structure matters inside: kept exactly.
        Item::Opaque(t) => out.push_str(&src[t.text.range()]),
        Item::Stray(_) => {}
    }
}

#[cfg(test)]
mod tests;
