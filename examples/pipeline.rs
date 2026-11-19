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

    // One mesh.
    let t = Instant::now();
    let (mut mesh, drep) = hexcoremesher::dual::assemble(&core, &lay, &fill);
    println!("\n-- dual + assembly {:.2?}: {drep:?}", t.elapsed());
    let t = Instant::now();
    let first_trans = drep.core_cells + drep.layer_cells;
    let mergeable: Vec<bool> = (0..mesh.n_cells).map(|c| c >= first_trans).collect();
    let orep = hexcoremesher::optimize::optimize(&mut mesh, &drep.free_points, &mergeable, 10);
    let mcheck = check::check(&mesh);
    println!("-- quality pass {:.2?}: {orep:?}\n{mcheck}", t.elapsed());
    foam::write_case(&out.join("mesh"), &mesh)?;
    {
        // How well the wall patch keeps the wall: enclosed volume and the
        // largest distance of a wall-patch point from the wall triangles.
        let wp = &mesh.patches[hexcoremesher::dual::PATCH_OUT_WALL];
        let mut enclosed = 0.0;
        let mut dev: f64 = 0.0;
        for f in wp.start..wp.start + wp.size {
            let a = check::face_area(&mesh.points, &mesh.faces[f]);
            let ctr = mesh.faces[f].iter().fold([0.0; 3], |s, &p| hexcoremesher::geom::add(s, mesh.points[p as usize]));
            enclosed -= dot(a, ctr) / (3.0 * mesh.faces[f].len() as f64);
            for &p in &mesh.faces[f] {
                dev = dev.max(wall_bvh.closest_point(mesh.points[p as usize]).unwrap().dist2.sqrt());
            }
        }
        let body_v: f64 = (0..wall.num_tris())
            .map(|t| {
                let [a, b, c] = wall.triangle(t);
                dot(a, cross(b, c)) / 6.0
            })
            .sum();
        println!("   wall patch: enclosed {enclosed:.6} vs body {body_v:.6} (rel {:.2e}), point deviation {dev:.2e}", (enclosed - body_v) / body_v);
    }
    let geo = check::geometry(&mesh);
    let q = check::quality(&mesh, &geo);
    let kind = |c: u32| {
        if c < drep.core_cells as u32 {
            "core"
        } else if c < (drep.core_cells + drep.layer_cells) as u32 {
            "layer"
        } else {
            "trans"
        }
    };
    let mut by_kind: std::collections::BTreeMap<String, usize> = Default::default();
    for &f in &q.bad_pyramid_faces {
        let o = kind(mesh.owner[f]);
        let n = if f < mesh.neighbour.len() { kind(mesh.neighbour[f]) } else { "bnd" };
        let how = hexcoremesher::dual::FACE_KINDS[drep.face_kind[f] as usize];
        *by_kind.entry(format!("{o}-{n} {how} ({}-gon)", mesh.faces[f].len().min(9))).or_insert(0) += 1;
    }
    let mut ortho_kind: std::collections::BTreeMap<String, usize> = Default::default();
    for &f in &q.severe_non_ortho_faces {
        let how = hexcoremesher::dual::FACE_KINDS[drep.face_kind[f] as usize];
        *ortho_kind.entry(format!("{}-{} {how}", kind(mesh.owner[f]), kind(mesh.neighbour[f]))).or_insert(0) += 1;
    }
    if std::env::var("HCM_DEBUG").is_ok() {
        let first = (drep.core_cells + drep.layer_cells) as u32;
        let info = |c: u32| if c >= first { format!("{:?}", drep.trans_info[(c - first) as usize]) } else { kind(c).to_string() };
        for &f in q.bad_pyramid_faces.iter().take(6) {
            let (o, n) = (mesh.owner[f], mesh.neighbour[f]);
            let fc = geo.face_centres[f];
            let a = geo.face_areas[f];
            let un = hexcoremesher::geom::normalize(a).unwrap();
            let d = |c: u32| hexcoremesher::geom::dot(hexcoremesher::geom::sub(geo.cell_centres[c as usize], fc), un);
            println!(
                "   bad face {f}: {}-gon |A| {:.2e}; owner {o} {} behind by {:.3e}; nb {n} {} ahead by {:.3e}",
                mesh.faces[f].len(),
                hexcoremesher::geom::norm(a),
                info(o),
                -d(o),
                info(n),
                d(n)
            );
            if let (Some(i), Some(j)) = (drep.trans_info.get((o - first) as usize), drep.trans_info.get((n - first) as usize)) {
                let (pa, pb) = (fill.points[i.0 as usize], fill.points[j.0 as usize]);
                println!(
                    "      nodes {:?} -> {:?}, centres {:?} / {:?}, face {:?}",
                    pa, pb, geo.cell_centres[o as usize], geo.cell_centres[n as usize], fc
                );
            }
        }
    }
    println!(
        "   skewness max {:.2} mean {:.3}, >4: {}",
        q.max_skewness, q.mean_skewness, q.n_skew_4
    );
    println!(
        "   non-ortho max {:.1} mean {:.1}, >70: {:?}\n   bad pyramids {}: {:?}",
        q.max_non_ortho_deg,
        q.mean_non_ortho_deg,
        ortho_kind,
        q.bad_pyramid_faces.len(),
        by_kind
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
            debug::slice_meshes_png(
                &out.join(format!("mesh_{suffix}_{tag}.png")),
                &[(&mesh, [20, 20, 30])],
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
