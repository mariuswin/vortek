//! The whole pipeline so far, on one reference geometry:
//! remesh -> layers -> octree -> flood fill -> carve -> core mesh -> tet
//! fill of the gap, with every mesh checked and written out.
//!
//!     nix-shell -p cargo rustc tetgen --run \
//!       'cargo run --release --example pipeline -- [name] [first_layer_height]'
//!
//! `name` is a file under tests/reference/geometries without `.stl.gz`
//! (default `sphere`); the first layer height defaults to 1/250 of the
//! body size. External flow: the material point is a domain corner.
//! Everything lands in target/debug-out/<name>/.

use hexcoremesher::bvh::TriangleBvh;
use hexcoremesher::classify::{self, CellClass};
use hexcoremesher::geom::{cross, dot};
use hexcoremesher::inside::{InsideOracle, Side};
use hexcoremesher::orthotree::Orthotree;
use hexcoremesher::settings::{MeshSettings, Sizing};
use hexcoremesher::{check, debug, foam, layers, polymesh, remesh, stl, tetfill, Aabb};
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let name = args.get(1).map(String::as_str).unwrap_or("sphere");
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let out = root.join("target/debug-out").join(name);
    std::fs::create_dir_all(&out)?;

    let (input, _) = stl::read_stl_gz_file(root.join("tests/reference/geometries").join(format!("{name}.stl.gz")))?;
    let bb = input.bbox().ok_or("empty surface")?;
    let size = bb.size();
    let c = bb.center();
    let domain = Aabb::from_center_size(c, [4.0 * size; 3]);
    let first: f64 = args.get(2).map(|s| s.parse()).transpose()?.unwrap_or(size / 250.0);
    let settings = MeshSettings::new(first);
    let sizing = Sizing::derive(&settings, domain.size())?;
    println!("== {name}: {} input triangles, first layer {first:.4e}\n{sizing}", input.num_tris());

    // Wall.
    let t = Instant::now();
    let (wall, rs) = remesh::remesh(&input, &remesh::RemeshSettings::new(sizing.surface_size));
    println!("\n-- remesh {:.2?}\n{rs}", t.elapsed());

    // Layers.
    let t = Instant::now();
    let (lay, lrep) = layers::grow(&wall, &layers::LayerSpec::from_settings(&settings));
    let lmesh = layers::layer_mesh(&lay);
    println!("\n-- layers {:.2?}\n{lrep}\n{}", t.elapsed(), check::check(&lmesh));

    // Core.
    let t = Instant::now();
    let wall_bvh = TriangleBvh::build(&wall);
    let top_bvh = TriangleBvh::build(&lay.top_surface());
    let mut tree = classify::refine_near_surface(&domain, &wall_bvh, &sizing);
    let ortho = Orthotree::build(&tree);
    let cut = classify::mark_cut(&tree, &wall_bvh);
    let seed = [domain.min[0] + 0.01 * size, domain.min[1] + 0.01 * size, domain.min[2] + 0.01 * size];
    let solid_hint = match InsideOracle::from_surface(&wall).classify(c) {
        Side::Inside => vec![c],
        _ => vec![],
    };
    let mut class = classify::flood_fill(&tree, &ortho, &cut, seed, &solid_hint)?;
    classify::carve_gap_multi(
        &tree,
        &[(&wall_bvh, sizing.keep_out), (&top_bvh, sizing.top_clearance)],
        &mut class,
    );
    classify::coarsen_solid(&mut tree, &mut class, sizing.balance);
    let ortho = Orthotree::build(&tree);
    let core = polymesh::core_mesh(&tree, &ortho, &class);
    let count = |k| class.iter().filter(|&&x| x == k).count();
    println!(
        "\n-- core {:.2?}: leaves {} (core {}, gap {}, cut {}, solid {})\n{}",
        t.elapsed(),
        tree.num_cells(),
        count(CellClass::Core),
        count(CellClass::Gap),
        count(CellClass::Cut),
        count(CellClass::Solid),
        check::check(&core)
    );

    // Gap fill.
    let t = Instant::now();
    let boundary = tetfill::gap_boundary(&core, &lay, &lmesh);
    let fill = tetfill::run_tetgen(&boundary, &out.join("tetgen"), 1.3)?;
    let tmesh = tetfill::tet_mesh(&fill);
    let tcheck = check::check(&tmesh);
    println!(
        "\n-- tet fill {:.2?}: {} boundary facets, {} holes, {} tets, {} Steiner points, min dihedral {:.1} deg\n{tcheck}",
        t.elapsed(),
        boundary.facets.len(),
        boundary.holes.len(),
        fill.tets.len(),
        fill.points.len() - boundary.points.len(),
        tetfill::min_dihedral_deg(&fill),
    );

    // Bookkeeping: the pieces plus the body must fill the domain exactly.
    let body: f64 = (0..wall.num_tris())
        .map(|t| {
            let [a, b, c] = wall.triangle(t);
            dot(a, cross(b, c)) / 6.0
        })
        .sum();
    let parts = [
        ("core", check::check(&core).total_volume),
        ("layers", check::check(&lmesh).total_volume),
        ("tets", tcheck.total_volume),
        ("body", body),
    ];
    let sum: f64 = parts.iter().map(|p| p.1).sum();
    let dom = domain.size().powi(3);
    println!("\n-- volumes {parts:?}\n   sum {sum:.10} domain {dom:.10} rel. error {:.2e}", (sum - dom).abs() / dom);

    // Area bookkeeping on both interfaces.
    let area = |m: &polymesh::PolyMesh, patch: usize| -> f64 {
        let p = &m.patches[patch];
        (p.start..p.start + p.size)
            .map(|f| hexcoremesher::geom::norm(check::face_area(&m.points, &m.faces[f])))
            .sum()
    };
    println!(
        "   layer top {:.10} vs fill {:.10}; core gap {:.10} vs fill {:.10}",
        area(&lmesh, layers::PATCH_TOP),
        area(&tmesh, tetfill::PATCH_TO_LAYERS),
        area(&core, polymesh::PATCH_GAP),
        area(&tmesh, tetfill::PATCH_TO_CORE)
    );

    // Output.
    foam::write_case(&out.join("core"), &core)?;
    foam::write_case(&out.join("layers"), &lmesh)?;
    foam::write_case(&out.join("tets"), &tmesh)?;
    debug::render_surface_png(&out.join("wall.png"), &wall, [-1.0, -0.7, -0.5], 900, 700)?;
    for (axis, tag) in [(1usize, "y"), (2, "z")] {
        let (ua, va) = [(1, 2), (0, 2), (0, 1)][axis];
        for (zoom, suffix) in [(0.7, "slice"), (0.12, "slice_zoom")] {
            let half = zoom * size;
            let cu = if suffix == "slice" { c[ua] } else { bb.max[ua] - 0.02 * size };
            debug::slice_meshes_png(
                &out.join(format!("{suffix}_{tag}.png")),
                &[(&core, [30, 60, 140]), (&lmesh, [190, 40, 40]), (&tmesh, [30, 140, 60])],
                axis,
                c[axis] + 1e-7 * size,
                (cu - half, cu + half),
                (c[va] - half, c[va] + half),
                900,
            )?;
        }
    }
    println!("\nwrote {}", out.display());
    Ok(())
}
