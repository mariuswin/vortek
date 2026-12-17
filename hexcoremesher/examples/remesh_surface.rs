//! Remesh a surface on its own and look at it, before and after.
//!
//!     cargo run --release --example remesh_surface -- <geometry> [edge_length]
//!
//! `<geometry>` is a path to an STL file or the name of a reference
//! geometry (see `examples/mesh.rs`). Without an edge length the one the
//! full mesher would pick is used. Writes `input.png`, `remeshed.png` and
//! `remeshed.stl` to `tests/output/<name>/`.

use hexcoremesher::remesh::{remesh, RemeshSettings};
use hexcoremesher::settings::{MeshSettings, Sizing};
use hexcoremesher::{debug, stl};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let Some(arg) = args.get(1) else {
        eprintln!("usage: remesh_surface <stl file or reference name> [edge_length]");
        std::process::exit(2);
    };
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let path = if Path::new(arg).is_file() {
        PathBuf::from(arg)
    } else {
        root.join("tests/reference/geometries").join(format!("{arg}.stl.gz"))
    };
    let name = path.file_name().unwrap().to_string_lossy().trim_end_matches(".gz").trim_end_matches(".stl").to_string();
    let (surface, _) = stl::read_stl_file(&path)?;
    let size = surface.bbox().ok_or("empty surface")?.size();
    let target = match args.get(2) {
        Some(s) => s.parse()?,
        None => Sizing::derive(&MeshSettings::new(size / 250.0), 4.0 * size)?.surface_size,
    };

    let t = Instant::now();
    let (out, stats) = remesh(&surface, &RemeshSettings::new(target));
    println!("{name}: {} triangles in, edge length {target:.3e}, {:.2?}\n{stats}", surface.num_tris(), t.elapsed());

    let dir = root.join("tests/output").join(&name);
    std::fs::create_dir_all(&dir)?;
    let view = [-1.0, -0.7, -0.5];
    debug::render_surface_png(&dir.join("input.png"), &surface, view, 1200, 900)?;
    debug::render_surface_png(&dir.join("remeshed.png"), &out, view, 1200, 900)?;

    let mut f = std::io::BufWriter::new(std::fs::File::create(dir.join("remeshed.stl"))?);
    writeln!(f, "solid {name}")?;
    for i in 0..out.num_tris() {
        let n = out.normal(i).unwrap_or([0.0; 3]);
        writeln!(f, "facet normal {} {} {}\nouter loop", n[0], n[1], n[2])?;
        for p in out.triangle(i) {
            writeln!(f, "vertex {} {} {}", p[0], p[1], p[2])?;
        }
        writeln!(f, "endloop\nendfacet")?;
    }
    writeln!(f, "endsolid {name}")?;
    println!("written to {}", dir.display());
    Ok(())
}
