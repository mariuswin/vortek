//! Every dictionary of the OpenFOAM tutorials, read, printed and edited.
//!
//! The corpus is the folders in `VORTEK_FOAM_CORPUS` (separated by `:`) or
//! else `FOAM_TUTORIALS`; without either the test says so and passes. A
//! dictionary is any UTF-8 file with `FoamFile` near its top. For each one:
//!
//! - it parses and prints back byte for byte;
//! - it compares equal to itself;
//! - setting values to what they already are changes nothing, which runs
//!   every kind of value through normalising, rendering and re-parsing.

use std::path::{Path, PathBuf};

use vortek_foam::dict::syntax::{Body, Item};
use vortek_foam::dict::{Document, diff};

/// Files the OpenFOAM tutorials ship as examples of what must not parse.
const MEANT_TO_FAIL: &[&str] = &["/IO/dictionary/bad", "/IO/dictionary/fatal-"];

/// Templates for other preprocessors (m4, sed), not dictionaries yet.
const NOT_DICTIONARIES: &[&str] = &["m4", "template"];

/// Values per file set to themselves, and the largest file that check runs on.
const SET_PER_FILE: usize = 40;
const SET_MAX_BYTES: usize = 256 * 1024;

fn corpus_dirs() -> Vec<PathBuf> {
    let var = std::env::var("VORTEK_FOAM_CORPUS").or_else(|_| std::env::var("FOAM_TUTORIALS"));
    var.unwrap_or_default().split(':').filter(|s| !s.is_empty()).map(PathBuf::from).collect()
}

fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(entries) = std::fs::read_dir(dir) else { return };
    for entry in entries.flatten() {
        let path = entry.path();
        match entry.file_type() {
            Ok(t) if t.is_dir() => walk(&path, out),
            Ok(t) if t.is_file() => out.push(path),
            _ => {}
        }
    }
}

fn dictionary_text(path: &Path) -> Option<String> {
    if path.extension().is_some_and(|e| NOT_DICTIONARIES.iter().any(|n| e == *n)) {
        return None;
    }
    let bytes = std::fs::read(path).ok()?;
    let head = &bytes[..bytes.len().min(4096)];
    if !head.windows(8).any(|w| w == b"FoamFile") {
        return None;
    }
    String::from_utf8(bytes).ok()
}

/// Paths of the plain-valued entries, looked up the way OpenFOAM would
/// (the last of repeated keys), so setting them can be checked.
fn leaf_paths(doc: &Document, body: &Body, prefix: &mut Vec<String>, out: &mut Vec<Vec<String>>) {
    for item in &body.items {
        let Item::Entry(entry) = item else { continue };
        let Some(key) = doc.entry_key(entry) else { continue };
        prefix.push(key.into_owned());
        match entry.dict() {
            Some(dict) => leaf_paths(doc, &dict.body, prefix, out),
            None => out.push(prefix.clone()),
        }
        prefix.pop();
    }
}

fn check_set_to_self(doc: &Document, path: &Path) {
    let mut leaves = Vec::new();
    leaf_paths(doc, doc.body(), &mut Vec::new(), &mut leaves);
    for leaf in leaves.iter().take(SET_PER_FILE) {
        let segs: Vec<&str> = leaf.iter().map(String::as_str).collect();
        let Some(entry) = doc.get_path(&segs) else { continue };
        let value = doc.value_text(entry);
        let mut edited = doc.clone();
        if let Err(e) = edited.set_path(&segs, &value) {
            panic!("{}: setting {} to its own value `{value}` failed: {e}", path.display(), leaf.join("/"));
        }
        let changes = diff(doc, &edited);
        assert!(changes.is_empty(), "{}: setting {} to `{value}` changed {changes:?}", path.display(), leaf.join("/"));
        let reparsed = Document::parse(&edited.to_string())
            .unwrap_or_else(|e| panic!("{}: after setting {}: {e}", path.display(), leaf.join("/")));
        assert!(diff(doc, &reparsed).is_empty(), "{}: {} does not read back", path.display(), leaf.join("/"));
    }
}

#[test]
fn openfoam_tutorials() {
    let dirs = corpus_dirs();
    if dirs.is_empty() {
        eprintln!("skipped: neither VORTEK_FOAM_CORPUS nor FOAM_TUTORIALS is set");
        return;
    }
    let mut files = Vec::new();
    for dir in &dirs {
        walk(dir, &mut files);
    }
    files.sort();

    let (mut parsed, mut failed) = (0, Vec::new());
    for path in &files {
        let Some(text) = dictionary_text(path) else { continue };
        let meant_to_fail = MEANT_TO_FAIL.iter().any(|p| path.to_string_lossy().contains(p));
        match Document::parse(&text) {
            Err(e) if !meant_to_fail => failed.push(format!("{}: {e}", path.display())),
            Err(_) => {}
            Ok(doc) => {
                parsed += 1;
                assert!(doc.to_string() == text, "{} does not print back unchanged", path.display());
                assert!(diff(&doc, &doc).is_empty(), "{} differs from itself", path.display());
                if text.len() <= SET_MAX_BYTES {
                    check_set_to_self(&doc, path);
                }
            }
        }
    }
    eprintln!("{parsed} dictionaries parsed and printed back, {} failed", failed.len());
    for f in &failed {
        eprintln!("  {f}");
    }
    assert!(parsed > 0, "no dictionaries found in {dirs:?}");
    assert!(failed.is_empty(), "{} dictionaries do not parse", failed.len());
}
