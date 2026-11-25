//! The patches of a mesh, from `constant/polyMesh/boundary`.

use std::fmt;

use crate::dict::syntax::{Item, TokenKind, Value};
use crate::dict::{Document, ParseError};

/// A patch as the boundary file lists it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Patch {
    pub name: String,
    /// The OpenFOAM type: `patch`, `wall`, `symmetry`, `empty`, ...
    pub kind: String,
    pub n_faces: usize,
    pub start_face: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BoundaryError {
    Parse(ParseError),
    Format(String),
}

impl fmt::Display for BoundaryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BoundaryError::Parse(e) => write!(f, "{e}"),
            BoundaryError::Format(m) => f.write_str(m),
        }
    }
}

impl std::error::Error for BoundaryError {}

/// Reads the text of a `boundary` file: a count and a list of
/// `name { type ...; nFaces ...; startFace ...; }`.
pub fn read_boundary(text: &str) -> Result<Vec<Patch>, BoundaryError> {
    let bad = |m: &str| BoundaryError::Format(m.to_owned());
    let doc = Document::parse(text).map_err(BoundaryError::Parse)?;
    let list = doc
        .body()
        .items
        .iter()
        .find_map(|item| match item {
            Item::Entry(e) if e.key.kind == TokenKind::Word && doc.token_text(&e.key) != "FoamFile" => {
                e.values.iter().find_map(|v| if let Value::List(g) = v { Some(g) } else { None })
            }
            Item::Value(Value::List(g)) => Some(g),
            _ => None,
        })
        .ok_or_else(|| bad("no list of patches"))?;
    let mut patches = Vec::new();
    let mut items = list.items.iter();
    while let Some(name) = items.next() {
        let (Value::Token(name), Some(Value::Dict(d))) = (name, items.next()) else {
            return Err(bad("expected `name { ... }` for every patch"));
        };
        let name = doc.token_text(name).to_owned();
        let mut patch = Patch { name, kind: String::new(), n_faces: 0, start_face: 0 };
        for item in &d.body.items {
            let Item::Entry(e) = item else { continue };
            let value = doc.value_text(e);
            let number = |what: &str| {
                value
                    .parse::<usize>()
                    .map_err(|_| BoundaryError::Format(format!("patch {}: {what} `{value}`", patch.name)))
            };
            match doc.entry_key(e).as_deref() {
                Some("type") => patch.kind = value.clone(),
                Some("nFaces") => patch.n_faces = number("nFaces")?,
                Some("startFace") => patch.start_face = number("startFace")?,
                _ => {}
            }
        }
        if patch.kind.is_empty() {
            return Err(BoundaryError::Format(format!("patch {} has no type", patch.name)));
        }
        patches.push(patch);
    }
    Ok(patches)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_the_patch_list() {
        let text = "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class polyBoundaryMesh;\n    object boundary;\n}\n\n3\n(\n    domain\n    {\n        type            patch;\n        nFaces          0;\n        startFace       120;\n    }\n    body\n    {\n        type            wall;\n        inGroups        1(wall);\n        nFaces          40;\n        startFace       120;\n    }\n    box_ymin\n    {\n        type symmetry;\n        nFaces 8;\n        startFace 160;\n    }\n)\n";
        let p = read_boundary(text).unwrap();
        assert_eq!(p.len(), 3);
        assert_eq!(p[1], Patch { name: "body".into(), kind: "wall".into(), n_faces: 40, start_face: 120 });
        assert_eq!(p[2].kind, "symmetry");
        assert!(read_boundary("FoamFile { version 2.0; }\n").is_err());
    }
}
