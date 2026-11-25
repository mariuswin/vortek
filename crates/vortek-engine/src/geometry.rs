//! The case's geometry: its STL files read, scaled to metres and joined.
//!
//! Every solid of an STL file is a part, and every part becomes a patch.
//! A file with a single solid (and every binary file) gives one part named
//! after the file, `body.stl` the part `body`. Parts of the same name in
//! different files are one part.

use std::path::Path;

use hexcoremesher::stl::{self, TriSurface};

use crate::{EngineError, Project, message};

pub struct Geometry {
    pub surface: TriSurface,
    /// The part of every triangle, an index into `part_names`.
    pub parts: Vec<u32>,
    pub part_names: Vec<String>,
}

/// The file's name without `.stl` (and `.gz`).
fn stem(path: &Path) -> String {
    let name = path.file_name().map_or_else(String::new, |n| n.to_string_lossy().into_owned());
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    let lower = name.to_ascii_lowercase();
    match lower.strip_suffix(".stl") {
        Some(s) => name[..s.len()].to_owned(),
        None => name.to_owned(),
    }
}

/// The part names one STL file gives, by the rule above.
pub fn parts_in_file(path: &Path) -> Result<Vec<String>, EngineError> {
    let (_, loaded) = stl::read_stl_file(path).map_err(|e| message(format!("{}: {e}", path.display())))?;
    Ok(if loaded.part_names.len() == 1 { vec![stem(path)] } else { loaded.part_names })
}

pub fn load(project: &Project) -> Result<Geometry, EngineError> {
    let files = &project.case().geometry.files;
    if files.is_empty() {
        return Err(message("no geometry: add STL files to [geometry] in case.toml"));
    }
    let mut g = Geometry {
        surface: TriSurface { points: Vec::new(), tris: Vec::new() },
        parts: Vec::new(),
        part_names: Vec::new(),
    };
    for file in files {
        let path = project.path(&file.path);
        let (surface, loaded) = stl::read_stl_file(&path).map_err(|e| message(format!("{}: {e}", path.display())))?;
        let names: Vec<String> =
            if loaded.part_names.len() == 1 { vec![stem(&file.path)] } else { loaded.part_names.clone() };
        let index: Vec<u32> = names
            .iter()
            .map(|n| match g.part_names.iter().position(|m| m == n) {
                Some(i) => i as u32,
                None => {
                    g.part_names.push(n.clone());
                    (g.part_names.len() - 1) as u32
                }
            })
            .collect();
        let base = g.surface.points.len() as u32;
        g.surface.points.extend(surface.points.iter().map(|p| p.map(|x| x * file.scale)));
        g.surface.tris.extend(surface.tris.iter().map(|t| t.map(|i| i + base)));
        g.parts.extend(loaded.parts.iter().map(|&p| index[p as usize]));
    }
    Ok(g)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn part_names_from_files() {
        assert_eq!(stem(Path::new("geometry/Body.STL")), "Body");
        assert_eq!(stem(Path::new("sphere.stl.gz")), "sphere");
        assert_eq!(stem(Path::new("noext")), "noext");
    }
}
