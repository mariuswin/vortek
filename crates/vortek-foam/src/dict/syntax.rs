//! The syntax tree of a dictionary.
//!
//! Every byte of the source belongs to exactly one token: either to the
//! token's text, or to the whitespace and comments in front of it, its
//! *lead*. Printing the tokens in order gives the source back unchanged,
//! which is what lets Vortek edit one entry of a file an expert has
//! formatted and commented by hand and leave the rest as it was.

use std::ops::Range;

/// A byte range in the document's text.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Span {
    pub start: u32,
    pub end: u32,
}

impl Span {
    pub(crate) fn new(start: usize, end: usize) -> Span {
        // Document::parse rejects sources that do not fit in u32.
        Span { start: start as u32, end: end as u32 }
    }

    pub fn range(self) -> Range<usize> {
        self.start as usize..self.end as usize
    }

    pub fn is_empty(self) -> bool {
        self.start == self.end
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TokenKind {
    /// A keyword, number or other bare word: `simpleFoam`, `1e-05`,
    /// `div(phi,U)`, `List<scalar>`. OpenFOAM reads balanced parentheses
    /// as part of a word, and so does this parser.
    Word,
    /// A quoted string, quotes included.
    String,
    /// `$name`, `$../name`, `$/a/b`, `${name}`.
    Variable,
    /// `#include`, `#codeStream`, `#eval`, ... (the name, `#` included).
    Directive,
    /// `#{ ... #}`, delimiters included.
    Verbatim,
    /// Text taken as it is: the rest of the line after a line directive
    /// (`#includeEtc "caseDicts/setConstraintTypes"`, `#if ${A:-1}`), or
    /// the braces after an expression directive (`#eval{ 2*$x }`).
    Raw,
    LBrace,
    RBrace,
    LParen,
    RParen,
    LBracket,
    RBracket,
    Semicolon,
    /// The end of the input. Its lead holds what follows the last token.
    Eof,
}

/// A token: its kind, the whitespace and comments in front of it, and its
/// own text.
#[derive(Clone, Copy, Debug)]
pub struct Token {
    pub kind: TokenKind,
    pub lead: Span,
    pub text: Span,
}

/// The items of a dictionary, or of a whole file.
#[derive(Clone, Debug, Default)]
pub struct Body {
    pub items: Vec<Item>,
}

#[derive(Clone, Debug)]
pub enum Item {
    /// `key value ...;` or `key { ... }`. The key is a word, a quoted
    /// string (regular-expression keys), or a directive for the entry
    /// modifiers (`#default key value;`).
    Entry(Entry),
    /// A directive that takes the rest of its line: `#include "file"`,
    /// `#remove (a b)`, `#if ...`, `#else`, `#endif`, `#includeFunc ...`.
    Directive(Directive),
    /// `$name;` (the `;` is optional): the contents of another entry,
    /// expanded in place.
    Expand { var: Token, end: Option<Token> },
    /// A value without a key, as at the top of list files such as
    /// `polyMesh/boundary`.
    Value(Value),
    /// A `;` on its own.
    Stray(Token),
    /// An `#if ... #endif` block kept as raw text, because a branch of it
    /// is not valid syntax. OpenFOAM does not read the branch it skips, so
    /// such files are legal (`#if 0` is used to comment things out).
    Opaque(Token),
}

#[derive(Clone, Debug)]
pub struct Entry {
    pub key: Token,
    pub values: Vec<Value>,
    /// The closing `;`. Optional after a dictionary, and at the end of a
    /// list file.
    pub end: Option<Token>,
}

impl Entry {
    /// The dictionary, if this is a `key { ... }` entry.
    pub fn dict(&self) -> Option<&Dict> {
        match self.values.as_slice() {
            [Value::Dict(d)] => Some(d),
            _ => None,
        }
    }

    pub fn dict_mut(&mut self) -> Option<&mut Dict> {
        match self.values.as_mut_slice() {
            [Value::Dict(d)] => Some(d),
            _ => None,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Directive {
    pub name: Token,
    pub args: Option<Token>,
}

#[derive(Clone, Debug)]
pub enum Value {
    /// A word, string, variable, directive, verbatim block or raw text.
    Token(Token),
    /// `( ... )`
    List(Group),
    /// `[ ... ]`, the dimensions of a quantity.
    Dims(Group),
    /// `{ ... }`
    Dict(Dict),
}

#[derive(Clone, Debug)]
pub struct Group {
    pub open: Token,
    pub items: Vec<Value>,
    pub close: Token,
}

#[derive(Clone, Debug)]
pub struct Dict {
    pub open: Token,
    pub body: Body,
    pub close: Token,
}

impl Body {
    /// Calls `f` on every token, in source order.
    pub fn for_each_token(&self, f: &mut dyn FnMut(&Token)) {
        for item in &self.items {
            item.for_each_token(f);
        }
    }
}

impl Item {
    pub fn for_each_token(&self, f: &mut dyn FnMut(&Token)) {
        match self {
            Item::Entry(e) => {
                f(&e.key);
                for v in &e.values {
                    v.for_each_token(f);
                }
                if let Some(t) = &e.end {
                    f(t);
                }
            }
            Item::Directive(d) => {
                f(&d.name);
                if let Some(t) = &d.args {
                    f(t);
                }
            }
            Item::Expand { var, end } => {
                f(var);
                if let Some(t) = end {
                    f(t);
                }
            }
            Item::Value(v) => v.for_each_token(f),
            Item::Stray(t) | Item::Opaque(t) => f(t),
        }
    }

    /// The first token, whose lead says where the item starts on its line.
    pub fn first_token(&self) -> &Token {
        match self {
            Item::Entry(e) => &e.key,
            Item::Directive(d) => &d.name,
            Item::Expand { var, .. } => var,
            Item::Value(v) => v.first_token(),
            Item::Stray(t) | Item::Opaque(t) => t,
        }
    }
}

impl Value {
    pub fn for_each_token(&self, f: &mut dyn FnMut(&Token)) {
        match self {
            Value::Token(t) => f(t),
            Value::List(g) | Value::Dims(g) => {
                f(&g.open);
                for v in &g.items {
                    v.for_each_token(f);
                }
                f(&g.close);
            }
            Value::Dict(d) => {
                f(&d.open);
                d.body.for_each_token(f);
                f(&d.close);
            }
        }
    }

    pub fn first_token(&self) -> &Token {
        match self {
            Value::Token(t) => t,
            Value::List(g) | Value::Dims(g) => &g.open,
            Value::Dict(d) => &d.open,
        }
    }

    pub fn first_token_mut(&mut self) -> &mut Token {
        match self {
            Value::Token(t) => t,
            Value::List(g) | Value::Dims(g) => &mut g.open,
            Value::Dict(d) => &mut d.open,
        }
    }
}
