//! Remesh one reference geometry to its derived wall cell size and render
//! before/after.
//!
//!     cargo run --release --example remesh_surface -- [name] [first_layer_height]
//!
//! Output: target/debug-out/<name>_surface_{input,remeshed}.png and
//! <name>_remeshed.stl (ascii).

use hexcoremesher::remesh::{remesh, RemeshSettings};
use hexcoremesher::settings::{MeshSettings, Sizing};
use hexcoremesher::{debug, stl};
use std::io::Write;
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let name = args.get(1).map(String::as_str).unwrap_or("sphere");
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let (surface, _) = stl::read_stl_gz_file(root.join("tests/reference/geometries").join(format!("{name}.stl.gz")))?;
    let size = surface.bbox().ok_or("empty")?.size();
    let first: f64 = args.get(2).map(|s| s.parse()).transpose()?.unwrap_or(size / 250.0);
    let sizing = Sizing::derive(&MeshSettings::new(first), 4.0 * size)?;

    let t = Instant::now();
    let (out, stats) = remesh(&surface, &RemeshSettings::new(sizing.surface_size));
    println!("{name}: {} input tris, target {:.4e}, {:.2?}\n{stats}", surface.num_tris(), sizing.surface_size, t.elapsed());

    let dir = root.join("target/debug-out");
    std::fs::create_dir_all(&dir)?;
    let view = [-1.0, -0.7, -0.5];
    debug::render_surface_png(&dir.join(format!("{name}_surface_input.png")), &surface, view, 900, 700)?;
    debug::render_surface_png(&dir.join(format!("{name}_surface_remeshed.png")), &out, view, 900, 700)?;

    let mut f = std::io::BufWriter::new(std::fs::File::create(dir.join(format!("{name}_remeshed.stl")))?);
    writeln!(f, "solid {name}")?;
    for i in 0..out.num_tris() {
        let [a, b, c] = out.triangle(i);
        let n = out.normal(i).unwrap_or([0.0; 3]);
        writeln!(f, "facet normal {} {} {}\nouter loop", n[0], n[1], n[2])?;
        for p in [a, b, c] {
            writeln!(f, "vertex {} {} {}", p[0], p[1], p[2])?;
        }
        writeln!(f, "endloop\nendfacet")?;
    }
    writeln!(f, "endsolid {name}")?;
    println!("wrote {}", dir.display());
    Ok(())
}
