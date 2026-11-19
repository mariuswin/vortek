//! Mesh one closed surface, start to finish.
//!
//!     cargo run --release --example mesh -- <geometry> [first_layer_height]
//!
//! `<geometry>` is either a path to an STL file (ascii or binary, plain or
//! gzipped) or the name of one of the reference geometries in
//! `tests/reference/geometries`, e.g. `sphere` or `simpleCar`. The first
//! layer height defaults to 1/250 of the body size; everything else comes
//! from the defaults in `MeshSettings`.
//!
//! The body sits in the middle of a cube four times its size and the flow
//! is outside (the material point is a corner of that cube). TetGen has to
//! be on the PATH, or named by the TETGEN environment variable.
//!
//! Output goes to `tests/output/<name>/`:
//!
//! - `mesh/`       the OpenFOAM case (open `mesh/case.foam` in ParaView,
//!                 or run `checkMesh` inside `mesh/`)
//! - `wall.png`    the remeshed wall
//! - `parts_*.png` cuts through the pieces before they are joined: hex core
//!                 blue, prism layers red, tets of the gap green
//! - `mesh_*.png`  the same cuts through the finished mesh

use hexcoremesher::bvh::TriangleBvh;
use hexcoremesher::classify;
use hexcoremesher::inside::{InsideOracle, Side};
use hexcoremesher::orthotree::Orthotree;
use hexcoremesher::settings::{MeshSettings, Sizing};
use hexcoremesher::{check, debug, dual, foam, layers, optimize, polymesh, remesh, stl, tetfill, Aabb};
use std::path::{Path, PathBuf};
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let Some(geometry) = args.get(1) else {
        eprintln!("usage: mesh <stl file or reference name> [first_layer_height]");
        std::process::exit(2);
    };
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let (path, name) = resolve(root, geometry)?;
    let out = root.join("tests/output").join(&name);
    std::fs::create_dir_all(&out)?;
    let started = Instant::now();

    // Settings: one number from the user, the rest derived.
    let (input, _) = stl::read_stl_file(&path)?;
    let bb = input.bbox().ok_or("the STL file has no triangles")?;
    let (size, centre) = (bb.size(), bb.center());
    let domain = Aabb::from_center_size(centre, [4.0 * size; 3]);
    let first: f64 = args.get(2).map(|s| s.parse()).transpose()?.unwrap_or(size / 250.0);
    let settings = MeshSettings::new(first);
    let sizing = Sizing::derive(&settings, domain.size())?;
    println!("{name}: {} triangles, first layer {first:.3e}\n{sizing}\n", input.num_tris());

    // 1. Wall: heal and remesh to the wall cell size.
    let t = Instant::now();
    let (wall, rs) = remesh::remesh(&input, &remesh::RemeshSettings::new(sizing.surface_size));
    step("wall", t, format!("{} triangles, {:.0}% of edges within 20% of target", rs.n_tris, 100.0 * rs.frac_in_band));

    // 2. Prism layers.
    let t = Instant::now();
    let (lay, lrep) = layers::grow(&wall, &layers::LayerSpec::from_settings(&settings));
    let layer_mesh = layers::layer_mesh(&lay);
    step(
        "layers",
        t,
        format!("{} prisms, {} invalid, {} vertices compressed", lrep.n_prisms, lrep.n_bad_prisms, lrep.n_compressed),
    );

    // 3. Hex core: refine, find the fluid, carve room for layers and transition.
    let t = Instant::now();
    let wall_bvh = TriangleBvh::build(&wall);
    let top_bvh = TriangleBvh::build(&lay.top_surface());
    let mut tree = classify::refine_near_surface(&domain, &wall_bvh, &sizing);
    let cut = classify::mark_cut(&tree, &wall_bvh);
    let material_point = [domain.min[0] + 0.01 * size, domain.min[1] + 0.01 * size, domain.min[2] + 0.01 * size];
    // If the body's centre is clearly inside, the flood must never reach it.
    let must_be_solid = match InsideOracle::from_surface(&wall).classify(centre) {
        Side::Inside => vec![centre],
        _ => vec![],
    };
    let mut class = classify::flood_fill(&tree, &Orthotree::build(&tree), &cut, material_point, &must_be_solid)?;
    classify::carve_gap_multi(&tree, &[(&wall_bvh, sizing.keep_out), (&top_bvh, sizing.top_clearance)], &mut class);
    classify::coarsen_solid(&mut tree, &mut class, sizing.balance);
    let core = polymesh::core_mesh(&tree, &Orthotree::build(&tree), &class);
    step("hex core", t, format!("{} hexes", core.n_cells));

    // 4. Fill the gap between layers and core with tets.
    let t = Instant::now();
    let boundary = tetfill::gap_boundary(&core, &lay, &layer_mesh);
    let fill = tetfill::run_tetgen(&boundary, &out.join("tetgen"), 1.3)?;
    let tet_mesh = tetfill::tet_mesh(&fill);
    step("gap fill", t, format!("{} tets", fill.tets.len()));

    // 5. Turn tets and prisms into polyhedra and join everything.
    let t = Instant::now();
    let (mut mesh, drep) = dual::assemble(&core, &lay, &fill);
    step(
        "polyhedra",
        t,
        format!("{} cells ({} hex, {} layer, {} transition)", mesh.n_cells, drep.core_cells, drep.layer_cells, drep.transition_cells),
    );

    // 6. Quality pass on the transition cells.
    let t = Instant::now();
    let first_transition = drep.core_cells + drep.layer_cells;
    let mergeable: Vec<bool> = (0..mesh.n_cells).map(|c| c >= first_transition).collect();
    let orep = optimize::optimize(&mut mesh, &drep.free_points, &mergeable, 10);
    step("quality", t, format!("{} points moved, {} cell pairs merged", orep.points_moved, orep.merged_cells));

    // Check and write.
    let report = check::check(&mesh);
    let q = check::quality(&mesh, &check::geometry(&mesh));
    println!("\n{report}");
    println!(
        "non-orthogonality max {:.1} mean {:.1} deg, skewness max {:.2}, failed face pyramids {}",
        q.max_non_ortho_deg,
        q.mean_non_ortho_deg,
        q.max_skewness,
        q.bad_pyramid_faces.len()
    );
    foam::write_case(&out.join("mesh"), &mesh)?;

    debug::render_surface_png(&out.join("wall.png"), &wall, [-1.0, -0.7, -0.5], 1200, 900)?;
    for (axis, tag) in [(1usize, "y"), (2, "z")] {
        let (ua, va) = [(1, 2), (0, 2), (0, 1)][axis];
        let half = 0.7 * size;
        let cut_at = centre[axis] + 1e-7 * size; // just off the octree planes
        let window = ((centre[ua] - half, centre[ua] + half), (centre[va] - half, centre[va] + half));
        debug::slice_meshes_png(
            &out.join(format!("parts_{tag}.png")),
            &[(&core, [30, 60, 140]), (&layer_mesh, [190, 40, 40]), (&tet_mesh, [30, 140, 60])],
            axis,
            cut_at,
            window.0,
            window.1,
            1200,
        )?;
        debug::slice_meshes_png(&out.join(format!("mesh_{tag}.png")), &[(&mesh, [20, 20, 30])], axis, cut_at, window.0, window.1, 1200)?;
    }
    println!("\ndone in {:.1?}, written to {}", started.elapsed(), out.display());
    Ok(())
}

/// A path to an STL file, or the name of a reference geometry.
fn resolve(root: &Path, arg: &str) -> Result<(PathBuf, String), Box<dyn std::error::Error>> {
    let given = PathBuf::from(arg);
    let path = if given.is_file() {
        given
    } else {
        let reference = root.join("tests/reference/geometries").join(format!("{arg}.stl.gz"));
        if !reference.is_file() {
            return Err(format!("{arg}: no such file, and no reference geometry of that name").into());
        }
        reference
    };
    let file = path.file_name().unwrap().to_string_lossy();
    let name = file.trim_end_matches(".gz").trim_end_matches(".stl").trim_end_matches(".STL").to_string();
    Ok((path, name))
}

fn step(what: &str, since: Instant, detail: String) {
    println!("{what:>10}  {:>7.2?}  {detail}", since.elapsed());
}
