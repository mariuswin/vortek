//! Builds the syntax tree from tokens.
//!
//! The grammar, as OpenFOAM files use it:
//!
//! ```text
//! body   = item*
//! item   = entry | line-directive | "$var" [";"] | value | ";"
//! entry  = key value* ";"          key = word | string | directive
//!        | key value* dict [";"]   (an entry ends after a dictionary)
//! value  = word | string | variable | directive | verbatim | raw
//!        | "(" value* ")" | "[" value* "]" | "{" body "}"
//! ```
//!
//! Line directives (`#include`, `#if`, `#remove`, ...) take the rest of
//! their line as raw text. An expression directive followed by braces
//! (`#eval{ ... }`, `#message { ... }`) takes the braces as raw text too,
//! because what is inside is an expression, not entries; only
//! `#codeStream` is followed by a real dictionary.
//!
//! An `#if ... #endif` block is parsed like everything else when it can
//! be. OpenFOAM does not read the branch it skips, though, so that branch
//! may be anything; if a branch does not parse, the whole block is kept as
//! one opaque item instead.

use super::ParseError;
use super::lexer::Lexer;
use super::syntax::{Body, Dict, Directive, Entry, Group, Item, Token, TokenKind, Value};

/// Directives that take the rest of their line.
const LINE_DIRECTIVES: &[&str] = &[
    "include",
    "includeEtc",
    "includeIfPresent",
    "sinclude",
    "includeFunc",
    "includeModel",
    "remove",
    "inputMode",
    "if",
    "ifeq",
    "elif",
    "else",
    "endif",
    "message",
];

pub(crate) fn directive_name(text: &str) -> &str {
    text.strip_prefix('#').unwrap_or(text)
}

pub(crate) struct Parser<'a> {
    src: &'a str,
    lexer: Lexer<'a>,
    peeked: Option<Token>,
}

impl<'a> Parser<'a> {
    /// A parser that starts reading at byte `pos` of `src`.
    pub(crate) fn new(src: &'a str, pos: usize) -> Self {
        Parser { src, lexer: Lexer::new(src, pos), peeked: None }
    }

    fn peek(&mut self) -> Result<Token, ParseError> {
        match self.peeked {
            Some(t) => Ok(t),
            None => {
                let t = self.lexer.next()?;
                self.peeked = Some(t);
                Ok(t)
            }
        }
    }

    fn bump(&mut self) -> Result<Token, ParseError> {
        match self.peeked.take() {
            Some(t) => Ok(t),
            None => self.lexer.next(),
        }
    }

    fn eat(&mut self, kind: TokenKind) -> Result<Option<Token>, ParseError> {
        if self.peek()?.kind == kind { self.bump().map(Some) } else { Ok(None) }
    }

    fn text(&self, t: Token) -> &'a str {
        &self.src[t.text.range()]
    }

    fn error(&self, t: Token, message: impl Into<String>) -> ParseError {
        ParseError::new(self.src, t.text.start as usize, message)
    }

    fn unexpected(&self, t: Token, context: &str) -> ParseError {
        match t.kind {
            TokenKind::Eof => self.error(t, format!("the file ends {context}")),
            _ => self.error(t, format!("unexpected `{}` {context}", self.text(t))),
        }
    }

    /// The whole input: its items and the end token.
    pub(crate) fn file(&mut self) -> Result<(Body, Token), ParseError> {
        let body = self.body(None)?;
        let eof = self.bump()?;
        debug_assert_eq!(eof.kind, TokenKind::Eof);
        Ok((body, eof))
    }

    /// Items up to the `}` that closes `open`, or to the end of the input
    /// at the top level (`open` is `None`).
    fn body(&mut self, open: Option<Token>) -> Result<Body, ParseError> {
        let mut items = Vec::new();
        loop {
            let t = self.peek()?;
            match (t.kind, open) {
                (TokenKind::Eof, None) | (TokenKind::RBrace, Some(_)) => break,
                (TokenKind::Eof, Some(open)) => {
                    return Err(self.error(open, "this `{` is never closed"));
                }
                _ if self.starts_conditional(t) => self.conditional(open.is_none(), &mut items)?,
                _ => items.push(self.item(open.is_none())?),
            }
        }
        Ok(Body { items })
    }

    fn starts_conditional(&self, t: Token) -> bool {
        t.kind == TokenKind::Directive && matches!(directive_name(self.text(t)), "if" | "ifeq")
    }

    /// An `#if ... #endif` block: its items if all its branches parse, or
    /// else the whole block as one opaque item.
    fn conditional(&mut self, top: bool, items: &mut Vec<Item>) -> Result<(), ParseError> {
        let start = self.peek()?;
        let mark = items.len();
        if self.conditional_items(start, top, items).is_ok() {
            return Ok(());
        }
        items.truncate(mark);
        self.peeked = None;
        items.push(Item::Opaque(self.lexer.opaque_conditional(start)?));
        Ok(())
    }

    fn conditional_items(&mut self, start: Token, top: bool, items: &mut Vec<Item>) -> Result<(), ParseError> {
        items.push(self.item(top)?);
        loop {
            let t = self.peek()?;
            match t.kind {
                TokenKind::Eof | TokenKind::RBrace => {
                    return Err(self.error(start, "this `#if` has no matching `#endif`"));
                }
                _ if self.starts_conditional(t) => self.conditional(top, items)?,
                TokenKind::Directive if directive_name(self.text(t)) == "endif" => {
                    items.push(self.item(top)?);
                    return Ok(());
                }
                _ => items.push(self.item(top)?),
            }
        }
    }

    fn item(&mut self, top: bool) -> Result<Item, ParseError> {
        let t = self.peek()?;
        match t.kind {
            TokenKind::Semicolon => Ok(Item::Stray(self.bump()?)),
            TokenKind::Variable => {
                let var = self.bump()?;
                let end = self.eat(TokenKind::Semicolon)?;
                Ok(Item::Expand { var, end })
            }
            TokenKind::Directive if LINE_DIRECTIVES.contains(&directive_name(self.text(t))) => {
                let name = self.bump()?;
                // Nothing is peeked now, so the lexer stands right after the name.
                let args = self.lexer.raw_args()?;
                Ok(Item::Directive(Directive { name, args }))
            }
            TokenKind::Word | TokenKind::String | TokenKind::Directive => {
                let key = self.bump()?;
                if key.kind == TokenKind::Directive {
                    self.after_directive(key)?;
                }
                self.entry(key, top).map(Item::Entry)
            }
            TokenKind::LParen | TokenKind::LBracket | TokenKind::LBrace => Ok(Item::Value(self.value()?)),
            TokenKind::RBrace if top => Err(self.error(t, "this `}` has no matching `{`")),
            TokenKind::Verbatim | TokenKind::Raw => {
                Err(self.error(t, "a `#{ ... #}` block needs a keyword in front of it"))
            }
            _ => Err(self.unexpected(t, "where an entry should start")),
        }
    }

    fn entry(&mut self, key: Token, top: bool) -> Result<Entry, ParseError> {
        let mut values = Vec::new();
        loop {
            let t = self.peek()?;
            match t.kind {
                TokenKind::Semicolon => {
                    let end = Some(self.bump()?);
                    return Ok(Entry { key, values, end });
                }
                // List files (`polyMesh/boundary`) end without a `;`.
                TokenKind::Eof if top => return Ok(Entry { key, values, end: None }),
                TokenKind::Eof | TokenKind::RBrace => {
                    return Err(self.error(key, format!("the entry `{}` is missing its closing `;`", self.text(key))));
                }
                TokenKind::RParen | TokenKind::RBracket => {
                    return Err(self.unexpected(t, &format!("in the entry `{}`", self.text(key))));
                }
                _ => {
                    let value = self.value()?;
                    let is_dict = matches!(value, Value::Dict(_));
                    values.push(value);
                    if is_dict {
                        let end = self.eat(TokenKind::Semicolon)?;
                        return Ok(Entry { key, values, end });
                    }
                }
            }
        }
    }

    fn value(&mut self) -> Result<Value, ParseError> {
        let t = self.bump()?;
        match t.kind {
            TokenKind::LParen => Ok(Value::List(self.group(t, TokenKind::RParen)?)),
            TokenKind::LBracket => Ok(Value::Dims(self.group(t, TokenKind::RBracket)?)),
            TokenKind::LBrace => {
                let body = self.body(Some(t))?;
                let close = self.bump()?;
                Ok(Value::Dict(Dict { open: t, body, close }))
            }
            TokenKind::Directive => {
                self.after_directive(t)?;
                Ok(Value::Token(t))
            }
            TokenKind::Word | TokenKind::String | TokenKind::Variable | TokenKind::Verbatim | TokenKind::Raw => {
                Ok(Value::Token(t))
            }
            _ => Err(self.unexpected(t, "where a value should be")),
        }
    }

    fn group(&mut self, open: Token, close: TokenKind) -> Result<Group, ParseError> {
        let mut items = Vec::new();
        loop {
            let t = self.peek()?;
            if t.kind == close {
                let close = self.bump()?;
                return Ok(Group { open, items, close });
            }
            match t.kind {
                TokenKind::Eof => {
                    return Err(self.error(open, format!("this `{}` is never closed", self.text(open))));
                }
                TokenKind::Semicolon | TokenKind::RBrace | TokenKind::RParen | TokenKind::RBracket => {
                    return Err(self.unexpected(t, &format!("inside `{}`", self.text(open))));
                }
                _ => items.push(self.value()?),
            }
        }
    }

    /// After an expression directive, braces hold an expression, not
    /// entries: read them as one raw token.
    fn after_directive(&mut self, directive: Token) -> Result<(), ParseError> {
        if directive_name(self.text(directive)) == "codeStream" {
            return Ok(());
        }
        let t = self.peek()?;
        if t.kind == TokenKind::LBrace {
            self.peeked = None;
            self.peeked = Some(self.lexer.raw_block(t)?);
        }
        Ok(())
    }
}
