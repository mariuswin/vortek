//! Changing one entry of a dictionary and leaving the rest as it was.
//!
//! A new value replaces the old one's tokens only: the key, the comment
//! after the `;` and everything around stay. New entries go at the end of
//! their dictionary, indented like their neighbours, with a blank line in
//! front if the entry before them has one; dictionaries on the way that do
//! not exist yet are created. Keys are aligned the way OpenFOAM writes
//! them, the value starting in column 17.

use std::fmt;

use super::lexer::Lexer;
use super::parser::Parser;
use super::syntax::{Body, Entry, Item, Span, Token, TokenKind, Value};
use super::{Document, find_index, key_of, norm_item, norm_values, split_path};

/// Why an edit was refused. The document is unchanged.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EditError {
    /// The path has no segments.
    EmptyPath,
    /// An entry on the path exists but is not a dictionary.
    NotADict { path: String },
    /// The new value does not parse, or is more than the value of one entry.
    BadValue { value: String, message: String },
}

impl fmt::Display for EditError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            EditError::EmptyPath => write!(f, "the path is empty"),
            EditError::NotADict { path } => write!(f, "`{path}` is not a dictionary"),
            EditError::BadValue { value, message } => write!(f, "bad value `{value}`: {message}"),
        }
    }
}

impl std::error::Error for EditError {}

/// The column OpenFOAM pads keywords to.
const KEY_WIDTH: usize = 16;
const INDENT: &str = "    ";

struct Located {
    /// Item indices of the entries found along the path, from the top.
    idx: Vec<usize>,
    /// Indentation of the entries of the deepest dictionary found.
    indent: String,
    /// Indentation of the entry holding that dictionary.
    outer_indent: String,
}

impl Document {
    /// Sets the entry at `path` (segments separated by `/`) to `value`,
    /// given in OpenFOAM syntax: `"0.5"`, `"uniform (0 0 0)"`,
    /// `"{ type zeroGradient; }"`. A missing entry is added, and so are
    /// missing dictionaries on the way.
    pub fn set(&mut self, path: &str, value: &str) -> Result<(), EditError> {
        self.set_path(&split_path(path), value)
    }

    /// [`set`](Self::set) with the path given as segments.
    pub fn set_path(&mut self, path: &[&str], value: &str) -> Result<(), EditError> {
        if path.is_empty() {
            return Err(EditError::EmptyPath);
        }
        let value = value.trim();
        let value = value.strip_suffix(';').unwrap_or(value).trim_end();
        let probe = parse_value(value)?;
        let Some(Item::Entry(probe_entry)) = probe.body.items.first() else {
            unreachable!("parse_value checks for one entry");
        };
        let loc = self.locate(path)?;
        let found = loc.idx.len() == path.len();
        let first_new = if found { path.len() - 1 } else { loc.idx.len() };
        let parent = &loc.idx[..first_new];
        let nl = if self.text.contains("\r\n") { "\r\n" } else { "\n" };

        let lead = if found { nl.to_owned() } else { entry_lead(&self.text, self.body_at(parent), nl) };
        let mut rendered = String::new();
        let style = Style { src: &probe.text, nl };
        style.nested(&mut rendered, &path[first_new..], &probe_entry.values, &loc.indent, &lead);
        let start = self.text.len();
        self.text.push_str(&rendered);
        let new_entry = match Parser::new(&self.text, start).file() {
            Ok((mut body, _)) if body.items.len() == 1 => match body.items.pop() {
                Some(Item::Entry(e)) => e,
                _ => unreachable!("the rendered text is one entry"),
            },
            _ => {
                // Only a key that cannot be written gets here.
                self.text.truncate(start);
                return Err(EditError::BadValue {
                    value: value.to_owned(),
                    message: format!("cannot write the key `{}`", path[first_new]),
                });
            }
        };

        // An empty dictionary written on one line, `inlet {}`, gets its
        // `}` onto a line of its own below the new entry.
        let close_lead = match self.close_of(parent) {
            Some(close) if !found && !self.text[close.lead.range()].contains('\n') => {
                Some(self.append(&format!("{nl}{}", loc.outer_indent)))
            }
            _ => None,
        };

        let (body, close) = self.container_mut(parent);
        if found {
            let Item::Entry(old) = &mut body.items[loc.idx[path.len() - 1]] else {
                unreachable!("located entries are entries");
            };
            replace_values(old, new_entry);
        } else {
            body.items.push(Item::Entry(new_entry));
            if let (Some(close), Some(lead)) = (close, close_lead) {
                close.lead = lead;
            }
        }
        Ok(())
    }

    /// Removes the entry at `path`, every one if the key is repeated.
    /// Returns whether there was one.
    pub fn remove(&mut self, path: &str) -> bool {
        self.remove_path(&split_path(path))
    }

    /// [`remove`](Self::remove) with the path given as segments.
    pub fn remove_path(&mut self, path: &[&str]) -> bool {
        let Some((key, _)) = path.split_last() else { return false };
        let Ok(loc) = self.locate(path) else { return false };
        if loc.idx.len() != path.len() {
            return false;
        }
        let parent = &loc.idx[..path.len() - 1];
        let doomed: Vec<usize> = (self.body_at(parent).items.iter().enumerate())
            .filter(|(_, item)| matches!(item, Item::Entry(e) if key_of(&self.text, e).as_deref() == Some(*key)))
            .map(|(i, _)| i)
            .collect();
        let body = self.body_at_mut(parent);
        for i in doomed.into_iter().rev() {
            body.items.remove(i);
        }
        true
    }

    fn append(&mut self, text: &str) -> Span {
        let start = self.text.len();
        self.text.push_str(text);
        Span::new(start, self.text.len())
    }

    /// Follows `path` as far as it exists.
    fn locate(&self, path: &[&str]) -> Result<Located, EditError> {
        let mut body = &self.body;
        let mut idx = Vec::new();
        let mut outer_indent = String::new();
        let mut indent = self.child_indent(body, None);
        for (depth, seg) in path.iter().enumerate() {
            let Some(i) = find_index(&self.text, body, seg) else { break };
            idx.push(i);
            if depth + 1 == path.len() {
                break;
            }
            let Item::Entry(entry) = &body.items[i] else { unreachable!("find_index returns entries") };
            let Some(dict) = entry.dict() else {
                return Err(EditError::NotADict { path: path[..=depth].join("/") });
            };
            outer_indent = self.line_indent(entry.key.lead).unwrap_or_else(|| indent.clone());
            body = &dict.body;
            indent = self.child_indent(body, Some(&outer_indent));
        }
        Ok(Located { idx, indent, outer_indent })
    }

    /// The indentation of the entries in `body`: copied from the first one
    /// that starts a line, or one step in from `outer`.
    fn child_indent(&self, body: &Body, outer: Option<&str>) -> String {
        body.items
            .iter()
            .find_map(|item| self.line_indent(item.first_token().lead))
            .unwrap_or_else(|| outer.map_or_else(String::new, |o| format!("{o}{INDENT}")))
    }

    /// The blanks after the last line break of a lead, if the token starts
    /// a line.
    fn line_indent(&self, lead: Span) -> Option<String> {
        let lead = &self.text[lead.range()];
        let rest = &lead[lead.rfind('\n')? + 1..];
        rest.bytes().all(|b| b == b' ' || b == b'\t').then(|| rest.to_owned())
    }

    fn body_at(&self, idx: &[usize]) -> &Body {
        let mut body = &self.body;
        for &i in idx {
            body = match &body.items[i] {
                Item::Entry(e) => &e.dict().expect("located entries on the way are dictionaries").body,
                _ => unreachable!("located items are entries"),
            };
        }
        body
    }

    fn body_at_mut(&mut self, idx: &[usize]) -> &mut Body {
        let mut body = &mut self.body;
        for &i in idx {
            body = match &mut body.items[i] {
                Item::Entry(e) => &mut e.dict_mut().expect("located entries on the way are dictionaries").body,
                _ => unreachable!("located items are entries"),
            };
        }
        body
    }

    /// The closing brace of the dictionary at `idx`; none at the top.
    fn close_of(&self, idx: &[usize]) -> Option<Token> {
        let (&last, outer) = idx.split_last()?;
        match &self.body_at(outer).items[last] {
            Item::Entry(e) => e.dict().map(|d| d.close),
            _ => None,
        }
    }

    fn container_mut(&mut self, idx: &[usize]) -> (&mut Body, Option<&mut Token>) {
        let Some((&last, outer)) = idx.split_last() else {
            return (&mut self.body, None);
        };
        match &mut self.body_at_mut(outer).items[last] {
            Item::Entry(e) => {
                let d = e.dict_mut().expect("located entries on the way are dictionaries");
                (&mut d.body, Some(&mut d.close))
            }
            _ => unreachable!("located items are entries"),
        }
    }
}

/// Puts the new values in place of the old, keeping the old spacing in
/// front of a plain value so aligned columns stay aligned.
fn replace_values(old: &mut Entry, mut new: Entry) {
    if let (Some(old_first), Some(new_first)) = (old.values.first(), new.values.first_mut())
        && !matches!(old_first, Value::Dict(_))
        && !matches!(new_first, Value::Dict(_))
    {
        new_first.first_token_mut().lead = old_first.first_token().lead;
    }
    old.values = new.values;
    old.end = new.end;
}

/// `v <value>;`, parsed: one entry, or the value is no good.
fn parse_value(value: &str) -> Result<Document, EditError> {
    let bad = |message: String| EditError::BadValue { value: value.to_owned(), message };
    let probe = Document::parse(&format!("v {value};")).map_err(|e| bad(e.message))?;
    match probe.body.items.as_slice() {
        [Item::Entry(e)] if e.key.kind == TokenKind::Word => Ok(probe),
        _ => Err(bad("this is more than the value of one entry".into())),
    }
}

/// The line break in front of a new last entry: a blank line too if the
/// current last entry has one in front of it.
fn entry_lead(src: &str, body: &Body, nl: &str) -> String {
    let blank = body.items.last().is_some_and(|item| {
        let lead = &src[item.first_token().lead.range()];
        lead.contains("\n\n") || lead.contains("\n\r\n")
    });
    if blank { format!("{nl}{nl}") } else { nl.to_owned() }
}

/// A key as it can be written: bare if it reads back as one word, quoted
/// otherwise.
fn quote_key(key: &str) -> String {
    let bare = Lexer::new(key, 0)
        .next()
        .is_ok_and(|t| t.kind == TokenKind::Word && t.lead.is_empty() && t.text.range() == (0..key.len()));
    if bare { key.to_owned() } else { format!("\"{key}\"") }
}

/// Writes entries the way OpenFOAM does.
struct Style<'a> {
    /// The text the values' tokens point into.
    src: &'a str,
    nl: &'a str,
}

impl Style<'_> {
    /// The entry for the last segment of `path`, inside dictionaries for
    /// the others.
    fn nested(&self, out: &mut String, path: &[&str], values: &[Value], indent: &str, lead: &str) {
        let key = quote_key(path[0]);
        if path.len() == 1 {
            self.entry(out, &key, values, indent, lead);
            return;
        }
        let nl = self.nl;
        out.push_str(&format!("{lead}{indent}{key}{nl}{indent}{{"));
        self.nested(out, &path[1..], values, &format!("{indent}{INDENT}"), nl);
        out.push_str(&format!("{nl}{indent}}}"));
    }

    fn entry(&self, out: &mut String, key: &str, values: &[Value], indent: &str, lead: &str) {
        let nl = self.nl;
        out.push_str(&format!("{lead}{indent}{key}"));
        match values {
            [Value::Dict(d)] => {
                out.push_str(&format!("{nl}{indent}{{"));
                let inner = format!("{indent}{INDENT}");
                for item in &d.body.items {
                    self.item(out, item, &inner);
                }
                out.push_str(&format!("{nl}{indent}}}"));
            }
            [] => out.push(';'),
            _ => {
                let pad = KEY_WIDTH.saturating_sub(key.chars().count()).max(1);
                out.extend(std::iter::repeat_n(' ', pad));
                norm_values(self.src, values, out);
                out.push(';');
            }
        }
    }

    fn item(&self, out: &mut String, item: &Item, indent: &str) {
        match item {
            Item::Entry(e) => self.entry(out, &self.src[e.key.text.range()], &e.values, indent, self.nl),
            Item::Stray(_) => {}
            // Its lines keep their own indentation.
            Item::Opaque(t) => {
                out.push_str(self.nl);
                out.push_str(&self.src[t.text.range()]);
            }
            _ => {
                out.push_str(self.nl);
                out.push_str(indent);
                norm_item(self.src, item, out);
            }
        }
    }
}
