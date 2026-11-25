//! OpenFOAM polyMesh writer (ASCII).
//!
//! `write_case` writes `constant/polyMesh/{points,faces,owner,neighbour,
//! boundary}`, minimal `system/{controlDict,fvSchemes,fvSolution}` (what
//! checkMesh needs) and an empty `case.foam` for ParaView; `write_poly_mesh`
//! writes the mesh alone, for a case set up by someone else.
//! `write_cell_kind` adds `0/cellKind`, which kind of cell each one is,
//! for colouring the mesh in ParaView.

use crate::polymesh::{PatchKind, PolyMesh};
use std::io::Write;
use std::path::Path;

fn header(w: &mut impl Write, class: &str, object: &str, note: Option<&str>) -> std::io::Result<()> {
    writeln!(w, "FoamFile\n{{\n    version     2.0;\n    format      ascii;")?;
    writeln!(w, "    arch        \"LSB;label=32;scalar=64\";")?;
    writeln!(w, "    class       {class};")?;
    if let Some(n) = note {
        writeln!(w, "    note        \"{n}\";")?;
    }
    writeln!(w, "    location    \"constant/polyMesh\";\n    object      {object};\n}}\n")
}

fn create(path: &Path) -> std::io::Result<std::io::BufWriter<std::fs::File>> {
    Ok(std::io::BufWriter::new(std::fs::File::create(path)?))
}

pub fn write_case(case: &Path, mesh: &PolyMesh) -> std::io::Result<()> {
    write_poly_mesh(&case.join("constant/polyMesh"), mesh)?;
    std::fs::create_dir_all(case.join("system"))?;
    write_system_files(case)
}

/// The mesh alone: `points`, `faces`, `owner`, `neighbour` and `boundary`
/// in `dir` (a case's `constant/polyMesh`), nothing else.
pub fn write_poly_mesh(dir: &Path, mesh: &PolyMesh) -> std::io::Result<()> {
    std::fs::create_dir_all(dir)?;

    let note = format!(
        "nPoints:{} nCells:{} nFaces:{} nInternalFaces:{}",
        mesh.points.len(),
        mesh.n_cells,
        mesh.faces.len(),
        mesh.neighbour.len()
    );

    let mut w = create(&dir.join("points"))?;
    header(&mut w, "vectorField", "points", None)?;
    writeln!(w, "{}\n(", mesh.points.len())?;
    for p in &mesh.points {
        writeln!(w, "({:.17e} {:.17e} {:.17e})", p[0], p[1], p[2])?;
    }
    writeln!(w, ")")?;

    let mut w = create(&dir.join("faces"))?;
    header(&mut w, "faceList", "faces", None)?;
    writeln!(w, "{}\n(", mesh.faces.len())?;
    for f in &mesh.faces {
        write!(w, "{}(", f.len())?;
        for (k, p) in f.iter().enumerate() {
            if k > 0 {
                write!(w, " ")?;
            }
            write!(w, "{p}")?;
        }
        writeln!(w, ")")?;
    }
    writeln!(w, ")")?;

    for (name, list) in [("owner", &mesh.owner), ("neighbour", &mesh.neighbour)] {
        let mut w = create(&dir.join(name))?;
        header(&mut w, "labelList", name, Some(&note))?;
        writeln!(w, "{}\n(", list.len())?;
        for v in list {
            writeln!(w, "{v}")?;
        }
        writeln!(w, ")")?;
    }

    let mut w = create(&dir.join("boundary"))?;
    header(&mut w, "polyBoundaryMesh", "boundary", None)?;
    writeln!(w, "{}\n(", mesh.patches.len())?;
    for p in &mesh.patches {
        let kind = p.kind.openfoam_type();
        writeln!(
            w,
            "    {}\n    {{\n        type            {kind};\n        nFaces          {};\n        startFace       {};\n    }}",
            p.name, p.size, p.start
        )?;
    }
    writeln!(w, ")")?;
    w.flush()
}

fn write_system_files(case: &Path) -> std::io::Result<()> {
    // Minimal system files so checkMesh and paraFoam run; never overwrite
    // what a user put there.
    let system: [(&str, &str); 3] = [
        (
            "controlDict",
            "application none;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\n\
             deltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\n",
        ),
        (
            "fvSchemes",
            "ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\n\
             divSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\n\
             interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n",
        ),
        ("fvSolution", ""),
    ];
    // Empty marker file: ParaView opens a case through it.
    std::fs::write(case.join("case.foam"), "")?;
    for (name, body) in system {
        let path = case.join("system").join(name);
        if !path.exists() {
            let mut w = create(&path)?;
            writeln!(
                w,
                "FoamFile\n{{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object {name};\n}}\n\n{body}"
            )?;
        }
    }
    Ok(())
}

/// `0/cellKind`: 0 for the hexes of the core (the first `n_core` cells),
/// 1 for the prism layers (the next `n_layer`), 2 for the polyhedra of the
/// transition. A plain cell field, for colouring the mesh in ParaView;
/// runs copy only `constant/polyMesh` and never see it.
pub fn write_cell_kind(case: &Path, mesh: &PolyMesh, n_core: usize, n_layer: usize) -> std::io::Result<()> {
    std::fs::create_dir_all(case.join("0"))?;
    let mut w = create(&case.join("0/cellKind"))?;
    writeln!(
        w,
        "FoamFile\n{{\n    version     2.0;\n    format      ascii;\n    class       volScalarField;\n    location    \"0\";\n    object      cellKind;\n}}\n"
    )?;
    writeln!(w, "// 0 hex core, 1 prism layers, 2 polyhedra\ndimensions [0 0 0 0 0 0 0];\n\ninternalField nonuniform List<scalar>\n{}\n(", mesh.n_cells)?;
    for c in 0..mesh.n_cells {
        let k = if c < n_core { 0 } else if c < n_core + n_layer { 1 } else { 2 };
        writeln!(w, "{k}")?;
    }
    writeln!(w, ");\n\nboundaryField\n{{")?;
    for p in &mesh.patches {
        // A constraint patch needs the field type of the same name.
        if p.kind == PatchKind::Symmetry {
            writeln!(w, "    {}\n    {{\n        type symmetry;\n    }}", p.name)?;
        } else {
            writeln!(w, "    {}\n    {{\n        type calculated;\n        value uniform 0;\n    }}", p.name)?;
        }
    }
    writeln!(w, "}}")
}
