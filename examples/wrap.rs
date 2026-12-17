//! Wrap a dirty/non-manifold STL into a clean closed 2-manifold STL.
//!
//! Usage:
//!   cargo run --release --example wrap -- <input.stl> <output.stl> <cell_size> [offset] [solid_name]

use std::fs::File;
use std::io::{BufWriter, Write};
use std::time::Instant;

use hexcoremesher::stl::read_stl_file;
use hexcoremesher::wrap::{wrap_surface, WrapOptions};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!("usage: wrap <input.stl> <output.stl> <cell_size> [offset] [close_radius] [solid_name]");
        std::process::exit(1);
    }
    let input_path = &args[1];
    let output_path = &args[2];
    let cell_size: f64 = args[3].parse()?;
    let mut opts = WrapOptions::new(cell_size);
    if args.len() >= 5 {
        opts.offset = args[4].parse()?;
    }
    if args.len() >= 6 {
        opts.close_radius = args[5].parse()?;
    }
    let solid_name = args.get(6).map(|s| s.as_str()).unwrap_or("wrapped");

    let t0 = Instant::now();
    let (surf, _) = read_stl_file(input_path)?;
    eprintln!(
        "loaded {} triangles from {input_path} in {:.2?}",
        surf.num_tris(),
        t0.elapsed()
    );

    let t1 = Instant::now();
    let (wrapped, stats) = wrap_surface(&surf, &opts);
    // Count dihedral edges > 20 deg and > 35 deg as a smoothness check.
    let (mut over20, mut over35, mut over45, mut max_deg) = (0usize, 0usize, 0usize, 0.0f64);
    let mut worst_pos = [0.0; 3];
    {
        let mut edge_n: hexcoremesher::HashMap<(u32, u32), [f64; 3]> = Default::default();
        for ti in 0..wrapped.num_tris() {
            let Some(n) = wrapped.normal(ti) else { continue };
            let tri = wrapped.tris[ti];
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                let key = if a < b { (a, b) } else { (b, a) };
                if let Some(&other) = edge_n.get(&key) {
                    let deg = hexcoremesher::geom::dot(n, other).clamp(-1.0, 1.0).acos().to_degrees();
                    if deg > max_deg {
                        max_deg = deg;
                        worst_pos = wrapped.points[a as usize];
                    }
                    if deg > 20.0 {
                        over20 += 1;
                    }
                    if deg > 35.0 {
                        over35 += 1;
                    }
                    if deg > 45.0 {
                        over45 += 1;
                    }
                } else {
                    edge_n.insert(key, n);
                }
            }
        }
    }
    eprintln!(
        "wrapped in {:.2?}: grid {:?}, {} -> 1 component, {} verts, {} tris (dihedral >20deg: {over20}, >35deg: {over35}, >45deg: {over45}, max: {max_deg:.1} deg at [{:.3}, {:.3}, {:.3}])",
        t1.elapsed(),
        stats.grid,
        stats.components_before,
        stats.verts,
        stats.tris,
        worst_pos[0],
        worst_pos[1],
        worst_pos[2]
    );

    let f = File::create(output_path)?;
    let mut w = BufWriter::new(f);
    writeln!(w, "solid {solid_name}")?;
    for i in 0..wrapped.num_tris() {
        let [a, b, c] = wrapped.triangle(i);
        let n = wrapped.normal(i).unwrap_or([0.0, 0.0, 1.0]);
        writeln!(w, "  facet normal {:.8e} {:.8e} {:.8e}", n[0], n[1], n[2])?;
        writeln!(w, "    outer loop")?;
        writeln!(w, "      vertex {:.8e} {:.8e} {:.8e}", a[0], a[1], a[2])?;
        writeln!(w, "      vertex {:.8e} {:.8e} {:.8e}", b[0], b[1], b[2])?;
        writeln!(w, "      vertex {:.8e} {:.8e} {:.8e}", c[0], c[1], c[2])?;
        writeln!(w, "    endloop")?;
        writeln!(w, "  endfacet")?;
    }
    writeln!(w, "endsolid {solid_name}")?;
    w.flush()?;
    eprintln!("wrote {output_path}");
    Ok(())
}
