//! Comparing two dictionaries entry by entry.
//!
//! Both sides are reduced to a tree of keys and normalised values (see
//! [`Document::value_text`]), so changes to comments, blank lines or
//! alignment are not changes. Within one dictionary, a repeated key works
//! as in OpenFOAM: a repeated dictionary is merged into the first, any
//! other value replaces the earlier one.
//!
//! Items that have no key of their own are keyed by their whole text, so
//! adding or removing them shows up as such: directives
//! (`#includeEtc "caseDicts/setConstraintTypes"`), expansions (`$U;`) and
//! entries keyed by a directive (`#default a 1;`), and `#if` blocks kept
//! as opaque text. Values without a key,
//! as in list files, are keyed by position, `[0]`, `[1]`, ...

use super::syntax::{Body, Item};
use super::{Document, key_of, norm_item, norm_value, norm_values};

/// One difference between two dictionaries.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Change {
    /// The keys from the top of the file down to the entry.
    pub path: Vec<String>,
    pub kind: ChangeKind,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ChangeKind {
    Added { new: String },
    Removed { old: String },
    Modified { old: String, new: String },
}

impl Change {
    /// The path as one string, segments separated by `/`.
    pub fn path_text(&self) -> String {
        self.path.join("/")
    }
}

enum Node {
    Dict(Vec<(String, Node)>),
    Leaf(String),
}

impl Node {
    fn text(&self) -> String {
        match self {
            Node::Leaf(s) => s.clone(),
            Node::Dict(children) => {
                let mut out = String::from("{");
                for (key, node) in children {
                    out.push(' ');
                    out.push_str(key);
                    match node {
                        // Keyed by their own text: nothing to add. A line
                        // directive runs to the end of its line, so end it.
                        Node::Leaf(s) if s.is_empty() => out.push('\n'),
                        Node::Leaf(s) => {
                            out.push(' ');
                            out.push_str(s);
                            out.push(';');
                        }
                        Node::Dict(_) => {
                            out.push(' ');
                            out.push_str(&node.text());
                        }
                    }
                }
                out.push_str(" }");
                out
            }
        }
    }
}

fn insert(children: &mut Vec<(String, Node)>, key: String, node: Node) {
    match children.iter_mut().find(|(k, _)| *k == key) {
        Some((_, existing)) => match (existing, node) {
            (Node::Dict(old), Node::Dict(new)) => {
                for (k, n) in new {
                    insert(old, k, n);
                }
            }
            (existing, node) => *existing = node,
        },
        None => children.push((key, node)),
    }
}

fn tree(src: &str, body: &Body) -> Vec<(String, Node)> {
    let mut children = Vec::new();
    let mut position = 0;
    for item in &body.items {
        let (key, node) = match item {
            Item::Entry(e) => match key_of(src, e) {
                Some(key) => {
                    let node = match e.dict() {
                        Some(d) => Node::Dict(tree(src, &d.body)),
                        None => {
                            let mut text = String::new();
                            norm_values(src, &e.values, &mut text);
                            Node::Leaf(text)
                        }
                    };
                    (key.into_owned(), node)
                }
                None => (item_text(src, item), Node::Leaf(String::new())),
            },
            Item::Directive(_) | Item::Expand { .. } | Item::Opaque(_) => {
                (item_text(src, item), Node::Leaf(String::new()))
            }
            Item::Value(v) => {
                let mut text = String::new();
                norm_value(src, v, &mut text);
                position += 1;
                (format!("[{}]", position - 1), Node::Leaf(text))
            }
            Item::Stray(_) => continue,
        };
        insert(&mut children, key, node);
    }
    children
}

fn item_text(src: &str, item: &Item) -> String {
    let mut text = String::new();
    norm_item(src, item, &mut text);
    text
}

fn compare(path: &mut Vec<String>, old: &[(String, Node)], new: &[(String, Node)], out: &mut Vec<Change>) {
    for (key, n) in new {
        path.push(key.clone());
        match old.iter().find(|(k, _)| k == key) {
            None => out.push(Change { path: path.clone(), kind: ChangeKind::Added { new: n.text() } }),
            Some((_, o)) => match (o, n) {
                (Node::Dict(o), Node::Dict(n)) => compare(path, o, n, out),
                _ => {
                    let (old, new) = (o.text(), n.text());
                    if old != new {
                        out.push(Change { path: path.clone(), kind: ChangeKind::Modified { old, new } });
                    }
                }
            },
        }
        path.pop();
    }
    for (key, o) in old {
        if !new.iter().any(|(k, _)| k == key) {
            path.push(key.clone());
            out.push(Change { path: path.clone(), kind: ChangeKind::Removed { old: o.text() } });
            path.pop();
        }
    }
}

/// The changes that turn `old` into `new`: entries added, removed or
/// changed, in the order of `new`, removals last.
pub fn diff(old: &Document, new: &Document) -> Vec<Change> {
    let mut out = Vec::new();
    compare(&mut Vec::new(), &tree(&old.text, &old.body), &tree(&new.text, &new.body), &mut out);
    out
}
