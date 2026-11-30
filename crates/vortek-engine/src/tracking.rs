//! Writing generated files without overwriting what people changed.
//!
//! Vortek remembers what it wrote: `.vortek/manifest` holds a hash of every
//! file as written. On the next write:
//!
//! - a file that still is what Vortek wrote is replaced by the new version;
//! - a file changed since, or one Vortek never wrote, is kept as it is and
//!   reported (`force` replaces it anyway);
//! - files handed over in `case.toml` (`[openfoam.files] "<file>" =
//!   "manual"`) are written once and then never touched; `"removed"` ones
//!   are never written;
//! - overrides in `case.toml` (`[openfoam.overrides."<file>"]`) are
//!   applied to the generated text, entry by entry, before it is written,
//!   so changes made that way survive every regeneration.
//!
//! Files Vortek does not generate are never touched. Merging a hand edit
//! with a new version, and turning edits into overrides by themselves, are
//! planned (docs/TODO.md).

use std::collections::BTreeMap;
use std::path::Path;

use vortek_case::{FileMode, OpenFoam, Override};
use vortek_foam::dict::Document;

use crate::{EngineError, io, message};

const MANIFEST: &str = ".vortek/manifest";

/// What happened to each generated file.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct WriteReport {
    /// New or changed, written.
    pub written: Vec<String>,
    /// Already as generated.
    pub unchanged: Vec<String>,
    /// Changed by hand (or not written by Vortek), kept as it is.
    pub kept: Vec<String>,
    /// Handed over in `case.toml`, kept as it is.
    pub manual: Vec<String>,
    /// Marked removed in `case.toml`, not written.
    pub removed: Vec<String>,
    /// Result folders removed because the initial fields changed.
    pub stale_results_removed: Vec<String>,
}

/// 64-bit FNV-1a: stable across versions and platforms, unlike the
/// standard library's hasher.
fn hash(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3))
}

/// The files Vortek wrote, with their hashes; see [`manifest`'s file](MANIFEST).
pub(crate) fn read_manifest(dir: &Path) -> BTreeMap<String, u64> {
    let Ok(text) = std::fs::read_to_string(dir.join(MANIFEST)) else { return BTreeMap::new() };
    text.lines()
        .filter_map(|l| {
            let (h, path) = l.split_once(' ')?;
            Some((path.to_owned(), u64::from_str_radix(h, 16).ok()?))
        })
        .collect()
}

fn write_manifest(dir: &Path, manifest: &BTreeMap<String, u64>) -> Result<(), EngineError> {
    let path = dir.join(MANIFEST);
    let text: String = manifest.iter().map(|(p, h)| format!("{h:016x} {p}\n")).collect();
    write_atomic(&path, &text)
}

/// Writes through a temporary file, so a crash never leaves half a file.
fn write_atomic(path: &Path, text: &str) -> Result<(), EngineError> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).map_err(io(parent))?;
    }
    let tmp = path.with_extension("vortek-tmp");
    std::fs::write(&tmp, text).map_err(io(&tmp))?;
    std::fs::rename(&tmp, path).map_err(io(path))
}

/// The generated text of `file` with the case's overrides applied.
pub fn apply_overrides(
    file: &str,
    text: &str,
    overrides: Option<&indexmap::IndexMap<String, Override>>,
) -> Result<String, EngineError> {
    let Some(overrides) = overrides.filter(|o| !o.is_empty()) else { return Ok(text.to_owned()) };
    let mut doc = Document::parse(text).map_err(|e| message(format!("{file} as generated does not parse: {e}")))?;
    // Outer entries first, so that an override inside one set as a whole
    // still counts.
    let mut sorted: Vec<(&String, &Override)> = overrides.iter().collect();
    sorted.sort_by_key(|(path, _)| path.split('/').filter(|s| !s.is_empty()).count());
    for (path, ov) in sorted {
        match ov {
            Override::Set(value) => {
                doc.set(path, value).map_err(|e| message(format!("case.toml, override of {file}, {path}: {e}")))?
            }
            Override::Remove => {
                doc.remove(path);
            }
        }
    }
    Ok(doc.to_string())
}

/// Takes `files` as they are on disk now as written by Vortek, so that
/// they do not count as edited by hand: for files a Vortek step changed
/// after writing them, such as initial fields mapped from an old solution.
pub fn record(dir: &Path, files: &[String]) -> Result<(), EngineError> {
    let mut manifest = read_manifest(dir);
    for file in files {
        let path = dir.join(file);
        let bytes = std::fs::read(&path).map_err(io(&path))?;
        manifest.insert(file.clone(), hash(&bytes));
    }
    write_manifest(dir, &manifest)
}

/// Writes `files` (path in the case folder, text) to `dir`.
pub fn write_files(
    dir: &Path,
    files: &BTreeMap<String, String>,
    openfoam: &OpenFoam,
    force: bool,
) -> Result<WriteReport, EngineError> {
    let mut manifest = read_manifest(dir);
    let mut report = WriteReport::default();
    for (file, generated) in files {
        let mode = openfoam.files.get(file);
        if mode == Some(&FileMode::Removed) {
            report.removed.push(file.clone());
            continue;
        }
        let text = apply_overrides(file, generated, openfoam.overrides.get(file))?;
        let path = dir.join(file);
        let on_disk = std::fs::read(&path).ok();
        match on_disk {
            Some(ref old) if old == text.as_bytes() => {
                report.unchanged.push(file.clone());
                manifest.insert(file.clone(), hash(text.as_bytes()));
            }
            Some(_) if mode == Some(&FileMode::Manual) => report.manual.push(file.clone()),
            Some(ref old) if !force && manifest.get(file) != Some(&hash(old)) => report.kept.push(file.clone()),
            _ => {
                write_atomic(&path, &text)?;
                manifest.insert(file.clone(), hash(text.as_bytes()));
                report.written.push(file.clone());
            }
        }
    }
    write_manifest(dir, &manifest)?;
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use vortek_case::CaseFile;

    struct TempDir(std::path::PathBuf);

    impl TempDir {
        fn new(name: &str) -> TempDir {
            let dir = std::env::temp_dir().join(format!("vortek-{name}-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(&dir).unwrap();
            TempDir(dir)
        }
    }

    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn files(relax: &str) -> BTreeMap<String, String> {
        BTreeMap::from([
            (
                "system/fvSolution".to_owned(),
                format!("relaxationFactors\n{{\n    U               {relax};\n    p               0.3;\n}}\n"),
            ),
            ("system/fvSchemes".to_owned(), "ddtSchemes\n{\n    default         steadyState;\n}\n".to_owned()),
        ])
    }

    fn read(dir: &TempDir, file: &str) -> String {
        std::fs::read_to_string(dir.0.join(file)).unwrap()
    }

    #[test]
    fn hand_edits_are_kept_until_forced() {
        let dir = TempDir::new("keep");
        let none = OpenFoam::default();
        let r = write_files(&dir.0, &files("0.9"), &none, false).unwrap();
        assert_eq!(r.written.len(), 2);
        assert_eq!(write_files(&dir.0, &files("0.9"), &none, false).unwrap().unchanged.len(), 2);

        // Regenerated with a change: written, as nobody touched it.
        let r = write_files(&dir.0, &files("0.8"), &none, false).unwrap();
        assert_eq!(r.written, ["system/fvSolution"]);

        // Edited by hand: kept, also when the generated text changes.
        let edited = read(&dir, "system/fvSolution").replace("0.3", "0.25 // mine");
        std::fs::write(dir.0.join("system/fvSolution"), &edited).unwrap();
        let r = write_files(&dir.0, &files("0.7"), &none, false).unwrap();
        assert_eq!(r.kept, ["system/fvSolution"]);
        assert_eq!(read(&dir, "system/fvSolution"), edited);

        // Forced: replaced.
        let r = write_files(&dir.0, &files("0.7"), &none, true).unwrap();
        assert_eq!(r.written, ["system/fvSolution"]);
        assert!(read(&dir, "system/fvSolution").contains("0.7"));
    }

    #[test]
    fn files_vortek_never_wrote_are_kept() {
        let dir = TempDir::new("foreign");
        std::fs::create_dir_all(dir.0.join("system")).unwrap();
        std::fs::write(dir.0.join("system/fvSchemes"), "mine\n").unwrap();
        let r = write_files(&dir.0, &files("0.9"), &OpenFoam::default(), false).unwrap();
        assert_eq!(r.kept, ["system/fvSchemes"]);
        assert_eq!(read(&dir, "system/fvSchemes"), "mine\n");
    }

    #[test]
    fn overrides_and_file_modes_from_the_case() {
        let dir = TempDir::new("overrides");
        let case = CaseFile::parse(
            "[openfoam.overrides.\"system/fvSolution\"]\n\"relaxationFactors/U\" = \"0.5\"\n\"relaxationFactors/p\" = { remove = true }\n\"relaxationFactors/k\" = \"0.6\"\n[openfoam.files]\n\"system/fvSchemes\" = \"removed\"\n",
        )
        .unwrap();
        let of = &case.case().openfoam;
        let r = write_files(&dir.0, &files("0.9"), of, false).unwrap();
        assert_eq!(r.written, ["system/fvSolution"]);
        assert_eq!(r.removed, ["system/fvSchemes"]);
        assert_eq!(
            read(&dir, "system/fvSolution"),
            "relaxationFactors\n{\n    U               0.5;\n    k               0.6;\n}\n"
        );
        assert!(!dir.0.join("system/fvSchemes").exists());
        // The overridden text counts as generated: no false alarm next time.
        assert_eq!(write_files(&dir.0, &files("0.8"), of, false).unwrap().unchanged, ["system/fvSolution"]);

        // A file handed over is written once, then left alone.
        let manual = CaseFile::parse("[openfoam.files]\n\"system/fvSchemes\" = \"manual\"\n").unwrap();
        let mf = &manual.case().openfoam;
        assert_eq!(
            write_files(&dir.0, &files("0.9"), mf, false).unwrap().written,
            ["system/fvSchemes", "system/fvSolution"]
        );
        std::fs::write(dir.0.join("system/fvSchemes"), "mine\n").unwrap();
        let mut changed = files("0.9");
        changed.insert("system/fvSchemes".into(), "ddtSchemes { default Euler; }\n".into());
        assert_eq!(write_files(&dir.0, &changed, mf, false).unwrap().manual, ["system/fvSchemes"]);
        assert_eq!(read(&dir, "system/fvSchemes"), "mine\n");
    }

    #[test]
    fn a_bad_override_is_an_error_naming_it() {
        let case =
            CaseFile::parse("[openfoam.overrides.\"system/fvSolution\"]\n\"relaxationFactors/U/deeper\" = \"1\"\n")
                .unwrap();
        let e =
            write_files(&TempDir::new("bad").0, &files("0.9"), &case.case().openfoam, false).unwrap_err().to_string();
        assert!(e.contains("override of system/fvSolution, relaxationFactors/U/deeper"), "{e}");
    }
}
