//! `case.toml` as a file: read, checked, and changed without losing the
//! user's comments and layout.
//!
//! The text is the source of truth. Every change is made to the text's
//! syntax tree and then read back into the typed [`Case`]; a change that
//! would make the file invalid is refused and leaves it as it was.

use std::fmt;
use std::ops::Range;

use toml_edit::{DocumentMut, InlineTable, Item, Table, Value};

use crate::model::{Case, FileMode, Override};

/// Why `case.toml` is not valid, and where.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CaseError {
    pub message: String,
    /// 1-based, where the problem is in the file, if it is in one place.
    pub line: Option<usize>,
    pub column: Option<usize>,
}

impl fmt::Display for CaseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (self.line, self.column) {
            (Some(l), Some(c)) => write!(f, "line {l}, column {c}: {}", self.message),
            _ => f.write_str(&self.message),
        }
    }
}

impl std::error::Error for CaseError {}

fn error(text: &str, span: Option<Range<usize>>, message: &str) -> CaseError {
    let message = message.trim().to_owned();
    let Some(span) = span else { return CaseError { message, line: None, column: None } };
    let before = &text[..span.start.min(text.len())];
    let line = before.matches('\n').count() + 1;
    let column = before[before.rfind('\n').map_or(0, |i| i + 1)..].chars().count() + 1;
    CaseError { message, line: Some(line), column: Some(column) }
}

fn typed(text: &str) -> Result<Case, CaseError> {
    toml::from_str(text).map_err(|e| error(text, e.span(), e.message()))
}

/// A `case.toml`, its text and what it says.
#[derive(Clone, Debug)]
pub struct CaseFile {
    doc: DocumentMut,
    case: Case,
}

impl CaseFile {
    pub fn parse(text: &str) -> Result<CaseFile, CaseError> {
        let doc: DocumentMut = text.parse().map_err(|e: toml_edit::TomlError| error(text, e.span(), e.message()))?;
        Ok(CaseFile { doc, case: typed(text)? })
    }

    /// What the file says.
    pub fn case(&self) -> &Case {
        &self.case
    }

    /// A value as written in the file, by its keys from the top: a string's
    /// content (`2 mm`), anything else as TOML (`5`, `[1, 0, 0]`).
    pub fn raw_value(&self, keys: &[&str]) -> Option<String> {
        let mut item = self.doc.as_item();
        for k in keys {
            item = item.get(k)?;
        }
        match item.as_value()? {
            Value::String(s) => Some(s.value().clone()),
            v => {
                // Without the spacing and comment around it.
                let mut v = v.clone();
                v.decor_mut().clear();
                Some(v.to_string().trim().to_owned())
            }
        }
    }

    /// Sets an override of a generated OpenFOAM file.
    pub fn set_override(&mut self, file: &str, path: &str, value: &Override) -> Result<(), CaseError> {
        let item = match value {
            Override::Set(s) => toml_edit::value(s.as_str()),
            Override::Remove => {
                let mut t = InlineTable::new();
                t.insert("remove", true.into());
                toml_edit::value(t)
            }
        };
        self.change(|doc| {
            table_at(doc.as_table_mut(), &["openfoam", "overrides", file])?.insert(path, item);
            Ok(())
        })
    }

    /// Drops an override; returns whether there was one.
    pub fn remove_override(&mut self, file: &str, path: &str) -> Result<bool, CaseError> {
        let mut found = false;
        self.change(|doc| {
            found = remove_at(doc.as_table_mut(), &["openfoam", "overrides", file, path]);
            Ok(())
        })?;
        Ok(found)
    }

    /// Hands a generated file over (`Manual`), stops writing it
    /// (`Removed`), or gives it back to the generator (`None`).
    pub fn set_file_mode(&mut self, file: &str, mode: Option<FileMode>) -> Result<(), CaseError> {
        self.change(|doc| {
            match mode {
                Some(m) => {
                    let name = match m {
                        FileMode::Manual => "manual",
                        FileMode::Removed => "removed",
                    };
                    table_at(doc.as_table_mut(), &["openfoam", "files"])?.insert(file, toml_edit::value(name));
                }
                None => {
                    remove_at(doc.as_table_mut(), &["openfoam", "files", file]);
                }
            }
            Ok(())
        })
    }

    /// Sets any value by its keys from the top, e.g.
    /// `["boundary", "inlet", "velocity"]` to `"40 m/s"`. Tables on the
    /// way are created.
    pub fn set_value(&mut self, keys: &[&str], value: impl Into<Value>) -> Result<(), CaseError> {
        let Some((last, tables)) = keys.split_last() else {
            return Err(CaseError { message: "no keys given".into(), line: None, column: None });
        };
        let value = value.into();
        self.change(|doc| {
            let table = table_at(doc.as_table_mut(), tables)?;
            match table.get_mut(last).and_then(Item::as_value_mut) {
                // Keep the comment and spacing around the old value.
                Some(old) => {
                    let decor = old.decor().clone();
                    *old = value;
                    *old.decor_mut() = decor;
                }
                None => {
                    table.insert(last, Item::Value(value));
                }
            }
            Ok(())
        })
    }

    /// Replaces the table at `keys` by one with `entries`, in one step, so
    /// that values that only make sense together (a boundary's type and
    /// its velocity) change together. Comments in front of the table stay.
    pub fn set_table(&mut self, keys: &[&str], entries: &[(&str, Value)]) -> Result<(), CaseError> {
        let Some((last, parents)) = keys.split_last() else {
            return Err(CaseError { message: "no keys given".into(), line: None, column: None });
        };
        self.change(|doc| {
            let parent = table_at(doc.as_table_mut(), parents)?;
            let mut table = match parent.get(last).and_then(Item::as_table) {
                Some(old) => {
                    let mut t = old.clone();
                    t.clear();
                    t
                }
                None => Table::new(),
            };
            table.set_implicit(false);
            for (k, v) in entries {
                table.insert(k, Item::Value(v.clone()));
            }
            parent.insert(last, Item::Table(table));
            Ok(())
        })
    }

    /// Removes a value or table by its keys; returns whether it was there.
    pub fn remove_value(&mut self, keys: &[&str]) -> Result<bool, CaseError> {
        let mut found = false;
        self.change(|doc| {
            found = remove_at(doc.as_table_mut(), keys);
            Ok(())
        })?;
        Ok(found)
    }

    /// Applies `edit` to the text and reads it back; undoes it if the
    /// result is not a valid case.
    fn change(&mut self, edit: impl FnOnce(&mut DocumentMut) -> Result<(), CaseError>) -> Result<(), CaseError> {
        let before = self.doc.clone();
        let result = edit(&mut self.doc).and_then(|()| typed(&self.doc.to_string()));
        match result {
            Ok(case) => {
                self.case = case;
                Ok(())
            }
            Err(e) => {
                self.doc = before;
                Err(e)
            }
        }
    }
}

impl fmt::Display for CaseFile {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.doc)
    }
}

/// The table at `keys`, created where missing. Created tables are
/// implicit: they get no header of their own unless they hold values.
fn table_at<'a>(root: &'a mut Table, keys: &[&str]) -> Result<&'a mut Table, CaseError> {
    let mut table = root;
    for (i, key) in keys.iter().enumerate() {
        let item = table.entry(key).or_insert_with(|| {
            let mut t = Table::new();
            t.set_implicit(true);
            Item::Table(t)
        });
        if let Some(inline) = item.as_inline_table().cloned() {
            *item = Item::Table(inline.into_table());
        }
        table = item.as_table_mut().ok_or_else(|| CaseError {
            message: format!("`{}` is a value, not a table", keys[..=i].join(".")),
            line: None,
            column: None,
        })?;
    }
    Ok(table)
}

/// Removes the item at `keys`, and tables on the way that it leaves empty.
fn remove_at(table: &mut Table, keys: &[&str]) -> bool {
    match keys {
        [] => false,
        [last] => table.remove(last).is_some(),
        [first, rest @ ..] => {
            let removed = match table.get_mut(first) {
                Some(Item::Table(t)) => remove_at(t, rest),
                Some(Item::Value(Value::InlineTable(t))) => remove_inline(t, rest),
                _ => false,
            };
            if removed && table.get(first).and_then(Item::as_table_like).is_some_and(|t| t.is_empty()) {
                table.remove(first);
            }
            removed
        }
    }
}

fn remove_inline(table: &mut InlineTable, keys: &[&str]) -> bool {
    match keys {
        [] => false,
        [last] => table.remove(last).is_some(),
        [first, rest @ ..] => {
            let removed = match table.get_mut(first) {
                Some(Value::InlineTable(t)) => remove_inline(t, rest),
                _ => false,
            };
            if removed && matches!(table.get(first), Some(Value::InlineTable(t)) if t.is_empty()) {
                table.remove(first);
            }
            removed
        }
    }
}
