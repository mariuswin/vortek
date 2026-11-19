//! Remesh one reference geometry, refine, balance, flood fill and carve the
//! gap, build and check the core mesh, then write a VTK file, an OpenFOAM
//! case of the core and three PNG slices through the centre.
//!
//!     cargo run --release --example core_carve -- [name] [first_layer_height]
//!
//! `name` is a file under tests/reference/geometries without `.stl.gz`
//! (default `sphere`). The first layer height defaults to 1/250 of the body
//! size; everything else comes from the `MeshSettings` defaults. Output goes
//! to target/debug-out/.
//!
//! The material point is a corner of the domain (external flow). The bbox
//! centre is passed as a "must be solid" leak check when the ray oracle
//! votes it inside; on a non-convex body it may simply be outside.

use hexcoremesher::bvh::TriangleBvh;
use hexcoremesher::classify::{self, CellClass};
use hexcoremesher::inside::{InsideOracle, Side};
use hexcoremesher::orthotree::Orthotree;
use hexcoremesher::settings::{MeshSettings, Sizing};
use hexcoremesher::{check, debug, foam, layers, polymesh, remesh, stl, Aabb};
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let name = args.get(1).map(String::as_str).unwrap_or("sphere");

    let root_dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let path = root_dir.join("tests/reference/geometries").join(format!("{name}.stl.gz"));
    let (surface, _) = stl::read_stl_gz_file(&path)?;
    let bb = surface.bbox().ok_or("empty surface")?;
    let size = bb.size();
    let c = bb.center();
    // Domain: cube four times the body size, body in the middle.
    let domain = Aabb::from_center_size(c, [4.0 * size; 3]);
    let first: f64 = args.get(2).map(|s| s.parse()).transpose()?.unwrap_or(size / 250.0);
    let settings = MeshSettings::new(first);
    let sizing = Sizing::derive(&settings, domain.size())?;
    println!("{name}: {} triangles, first layer {first:.4e}\n{sizing}", surface.num_tris());

    let t = Instant::now();
    let (surface, rs) = remesh::remesh(&surface, &remesh::RemeshSettings::new(sizing.surface_size));
    println!("remeshed in {:.2?}: {} tris, {:.1}% edges in band", t.elapsed(), rs.n_tris, 100.0 * rs.frac_in_band);

    let t = Instant::now();
    let bvh = TriangleBvh::build(&surface);
    let tree = classify::refine_near_surface(&domain, &bvh, &sizing);
    let t_refine = t.elapsed();
    let ortho = Orthotree::build(&tree);
    let cut = classify::mark_cut(&tree, &bvh);
    let seed = [domain.min[0] + 0.01 * size, domain.min[1] + 0.01 * size, domain.min[2] + 0.01 * size];
    let solid_hint: Vec<[f64; 3]> = match InsideOracle::from_surface(&surface).classify(c) {
        Side::Inside => vec![c],
        _ => vec![],
    };
    let mut class = classify::flood_fill(&tree, &ortho, &cut, seed, &solid_hint)?;
    let carved = classify::carve_gap(&tree, &bvh, &mut class, sizing.keep_out);
    let mut tree = tree;
    let leaves_before = tree.num_cells();
    classify::coarsen_solid(&mut tree, &mut class, sizing.balance);
    println!("coarsening solid: {leaves_before} -> {} leaves", tree.num_cells());
    let ortho = Orthotree::build(&tree);
    let t_all = t.elapsed();

    let count = |k| class.iter().filter(|&&x| x == k).count();
    println!(
        "leaves {}  core {}  gap {} (carved {carved})  cut {}  solid {}",
        tree.num_cells(),
        count(CellClass::Core),
        count(CellClass::Gap),
        count(CellClass::Cut),
        count(CellClass::Solid)
    );
    println!("refine+balance {:.2?}, total {:.2?}", t_refine, t_all);

    let out = root_dir.join("target/debug-out");
    std::fs::create_dir_all(&out)?;

    let t = Instant::now();
    let mesh = polymesh::core_mesh(&tree, &ortho, &class);
    let report = check::check(&mesh);
    println!("core mesh in {:.2?}\n{report}", t.elapsed());
    let case = out.join(format!("{name}_core"));
    foam::write_case(&case, &mesh)?;
    println!("wrote {}", case.display());

    // Prism layers on the same wall.
    let t = Instant::now();
    let (lay, lrep) = layers::grow(&surface, &layers::LayerSpec::from_settings(&settings));
    let lmesh = layers::layer_mesh(&lay);
    let lcheck = check::check(&lmesh);
    println!("layers in {:.2?}\n{lrep}\n{lcheck}", t.elapsed());
    let lcase = out.join(format!("{name}_layers"));
    foam::write_case(&lcase, &lmesh)?;
    println!("wrote {}", lcase.display());
    for (axis, tag) in [(1usize, "y"), (2, "z")] {
        let (ua, va) = [(1, 2), (0, 2), (0, 1)][axis];
        // Full view and a close-up of the gap on the +u side.
        for (zoom, suffix) in [(0.7, "mesh"), (0.12, "mesh_zoom")] {
            let half = zoom * size;
            let centre_u = if suffix == "mesh" { c[ua] } else { bb.max[ua] - 0.02 * size };
            let png = out.join(format!("{name}_{suffix}_{tag}.png"));
            debug::slice_meshes_png(
                &png,
                &[(&mesh, [30, 60, 140]), (&lmesh, [190, 40, 40])],
                axis,
                c[axis] + 1e-7 * size,
                (centre_u - half, centre_u + half),
                (c[va] - half, c[va] + half),
                900,
            )?;
            println!("wrote {}", png.display());
        }
    }
    let vtk = out.join(format!("{name}_octree.vtk"));
    debug::write_vtk(&vtk, &tree, &class, |k| k != CellClass::Solid)?;
    println!("wrote {}", vtk.display());

    // Slices through the body centre, framed on the body with some margin.
    let half = 0.5 * size * 1.4;
    for axis in 0..3 {
        let (ua, va) = [(1, 2), (0, 2), (0, 1)][axis];
        let png = out.join(format!("{name}_slice_{}.png", ["x", "y", "z"][axis]));
        debug::slice_png(
            &png,
            &tree,
            &class,
            &bvh,
            axis,
            c[axis] + 1e-7 * size, // off the octree planes
            (c[ua] - half, c[ua] + half),
            (c[va] - half, c[va] + half),
            900,
        )?;
        println!("wrote {}", png.display());
    }
    Ok(())
}
