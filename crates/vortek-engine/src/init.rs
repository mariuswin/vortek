//! A new case: a folder with the geometry in it and a `case.toml` to fill
//! in. What `vortek init` and Vortek Studio's "New case" do.

use std::path::Path;

use crate::{CASE_FILE, EngineError, geometry, message};

/// A geometry file for a new case: its name, which it keeps in the case's
/// `geometry/` folder, and its contents.
pub struct NewFile {
    pub name: String,
    pub data: Vec<u8>,
}

/// Makes a case in `dir` (created if need be) from `files`, for flow
/// inside the geometry, or round it in a box `around` times its size.
/// Returns its parts. Refuses a folder that has a case already.
pub fn init(dir: &Path, files: &[NewFile], around: Option<f64>) -> Result<Vec<String>, EngineError> {
    if files.is_empty() {
        return Err(message("a case needs at least one geometry file"));
    }
    if let Some(f) = around
        && (f.is_nan() || f <= 1.0)
    {
        return Err(message(format!("the box round the geometry has to be larger than it, not {f} times its size")));
    }
    if dir.join(CASE_FILE).exists() {
        return Err(message(format!("{} already has a {CASE_FILE}", dir.display())));
    }
    for f in files {
        check_name(&f.name)?;
    }
    let geo = dir.join("geometry");
    std::fs::create_dir_all(&geo).map_err(|e| message(format!("{}: {e}", geo.display())))?;
    let mut written = Vec::new();
    let result = (|| {
        let mut parts = Vec::new();
        for f in files {
            let path = geo.join(&f.name);
            match std::fs::read(&path) {
                Ok(old) if old == f.data => {}
                Ok(_) => return Err(message(format!("{} exists already, with other contents", path.display()))),
                Err(_) => {
                    std::fs::write(&path, &f.data).map_err(|e| message(format!("{}: {e}", path.display())))?;
                    written.push(path.clone());
                }
            }
            // Solids of the same name are one part, as the geometry loads.
            for p in geometry::parts_in_file(&path)? {
                if !parts.contains(&p) {
                    parts.push(p);
                }
            }
        }
        let names: Vec<&str> = files.iter().map(|f| f.name.as_str()).collect();
        let path = dir.join(CASE_FILE);
        std::fs::write(&path, template(&names, &parts, around))
            .map_err(|e| message(format!("{}: {e}", path.display())))?;
        Ok(parts)
    })();
    if result.is_err() {
        // Leave the folder as it was, so that the next try starts clean.
        for p in &written {
            let _ = std::fs::remove_file(p);
        }
        let _ = std::fs::remove_dir(&geo);
    }
    result
}

/// A file name, not a path: nothing that could land outside the folder.
fn check_name(name: &str) -> Result<(), EngineError> {
    let plain = Path::new(name).file_name().is_some_and(|n| n == name);
    if !plain || name.starts_with('.') || name.contains(['/', '\\']) {
        return Err(message(format!("`{name}` is not a plain file name")));
    }
    Ok(())
}

/// The `case.toml` of a new case: every setting it needs, the rest as
/// comments with their defaults.
fn template(files: &[&str], parts: &[String], around: Option<f64>) -> String {
    let paths: Vec<String> = files.iter().map(|n| toml_string(&format!("geometry/{n}"))).collect();
    let mut t = String::from(
        "# A Vortek case. Values take units (\"40 m/s\", \"2 mm\"); plain numbers are SI.\n\
         # Every solid of an STL file is a patch; a file with one solid gives a patch\n\
         # named after the file. All settings: docs/CASE.md.\n\n",
    );
    t += &format!("[geometry]\nfiles = [{}]\n\n", paths.join(", "));
    if let Some(f) = around {
        t += &format!(
            "[domain]\n# Flow round the geometry, in a box {f} times its size, its sides the patches\n# box_xmin ... box_zmax.\naround = {{ factor = {f} }}\n\n"
        );
    }
    t += "[mesh]\n\
          # first_layer_height = \"1 mm\"      # default: the top layer half the cell at the wall\n\
          # max_cell_size = \"20 mm\"          # default: 1/16 of the domain; finer cells, finer layers\n\n";
    t += "[physics]\ntime = \"steady\"                     # or \"transient\" (then end_time in [run])\nturbulence = \"kOmegaSST\"            # or \"laminar\", \"kEpsilon\"\nfluid = \"air\"                       # or \"water\", or { density = ..., viscosity = ... }\n\n";
    t += "# One table per patch, or per pattern such as \"box_*\". Types: wall, slip,\n# symmetry, velocity-inlet, pressure-outlet, freestream.\n";
    if around.is_some() {
        t += "[boundary.box_xmin]\ntype = \"velocity-inlet\"\nvelocity = \"(10 0 0) m/s\"\n\n[boundary.box_xmax]\ntype = \"pressure-outlet\"\n\n[boundary.\"box_*\"]\ntype = \"slip\"\n\n";
    }
    // Walls, but for what is named like an inlet or an outlet.
    for p in parts {
        let name = p.to_lowercase();
        t += &format!("[boundary.{}]\n", toml_key(p));
        if name.contains("inlet") || name.contains("inflow") {
            t += "type = \"velocity-inlet\"\nvelocity = \"1 m/s\"                  # guessed from the name: set the real speed\n\n";
        } else if name.contains("outlet") || name.contains("outflow") {
            t += "type = \"pressure-outlet\"\n\n";
        } else {
            t += "type = \"wall\"\n\n";
        }
    }
    t += "[run]\niterations = 1000\n";
    t
}

fn toml_string(s: &str) -> String {
    format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\""))
}

/// A key as TOML wants it: bare if it can be, quoted if not.
fn toml_key(k: &str) -> String {
    if !k.is_empty() && k.chars().all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-') {
        k.to_owned()
    } else {
        toml_string(k)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const DUCT: &str = "solid inlet\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid inlet\n\
                        solid \"side wall\"\nfacet normal 0 0 1\nouter loop\nvertex 0 0 1\nvertex 1 0 1\nvertex 0 1 1\nendloop\nendfacet\nendsolid \"side wall\"\n";

    fn tmp(name: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("vortek-init-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    #[test]
    fn a_new_case_reads_back() {
        let dir = tmp("new");
        let parts =
            init(&dir, &[NewFile { name: "duct.stl".into(), data: DUCT.as_bytes().to_vec() }], Some(4.0)).unwrap();
        assert_eq!(parts.len(), 2);
        let project = crate::Project::open(&dir).unwrap();
        let case = project.case();
        assert_eq!(case.geometry.files.len(), 1);
        assert!(case.domain.around.is_some());
        for p in &parts {
            assert!(case.boundary_for(p).is_some(), "{p} has a condition");
        }
        assert!(matches!(case.boundary_for("inlet"), Some((_, vortek_case::Boundary::VelocityInlet { .. }))));
        assert!(matches!(case.boundary_for(&parts[1]), Some((_, vortek_case::Boundary::Wall))), "{parts:?}");
        // Not twice.
        assert!(init(&dir, &[NewFile { name: "duct.stl".into(), data: DUCT.as_bytes().to_vec() }], None).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn names_stay_in_the_folder_and_failures_leave_nothing() {
        let dir = tmp("names");
        for bad in ["../x.stl", "/etc/x.stl", "a/b.stl", ".hidden.stl", ""] {
            let r = init(&dir, &[NewFile { name: bad.into(), data: DUCT.as_bytes().to_vec() }], None);
            assert!(r.is_err(), "{bad}");
        }
        let r = init(&dir, &[NewFile { name: "junk.stl".into(), data: b"not an stl".to_vec() }], None);
        assert!(r.is_err());
        assert!(!dir.join("geometry").exists() && !dir.join(CASE_FILE).exists());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
