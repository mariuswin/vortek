//! End to end on a coarse sphere: remesh, layers, core, tet fill, dual,
//! one mesh. With our own tet mesher always; with TetGen as well if it is
//! there (`$TETGEN` or on the PATH).
//!
//!     cargo test --release --test pipeline_sphere

use hexcoremesher::bvh::TriangleBvh;
use hexcoremesher::classify;
use hexcoremesher::orthotree::Orthotree;
use hexcoremesher::settings::{MeshSettings, Sizing};
use hexcoremesher::{check, dual, layers, polymesh, remesh, stl, tetfill, Aabb};

fn tetgen_available() -> bool {
    let exe = std::env::var("TETGEN").unwrap_or_else(|_| "tetgen".into());
    std::process::Command::new(exe).arg("-h").output().is_ok()
}

#[test]
fn coarse_sphere_end_to_end() {
    end_to_end(false);
}

#[test]
fn coarse_sphere_end_to_end_with_tetgen() {
    if !tetgen_available() {
        eprintln!("tetgen not found, skipping (install TetGen or set TETGEN)");
        return;
    }
    end_to_end(true);
}

fn end_to_end(tetgen: bool) {
    let geo = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/reference/geometries/sphere.stl.gz");
    let (input, _) = stl::read_stl_gz_file(geo).unwrap();
    let bb = input.bbox().unwrap();
    let domain = Aabb::from_center_size(bb.center(), [4.0; 3]);
    // Thick first layer: wall cell at level 6, a few thousand cells.
    let settings = MeshSettings::new(0.015);
    let sizing = Sizing::derive(&settings, domain.size()).unwrap();

    let (wall, _) = remesh::remesh(&input, &remesh::RemeshSettings::new(sizing.surface_size));
    let (lay, lrep) = layers::grow(&wall, &layers::LayerSpec::from_settings(&settings));
    assert_eq!(lrep.n_bad_prisms, 0, "{lrep}");
    let lmesh = layers::layer_mesh(&lay);

    let wall_bvh = TriangleBvh::build(&wall);
    let top_bvh = TriangleBvh::build(&lay.top_surface());
    let mut tree = classify::refine_near_surface(&domain, &wall_bvh, &sizing);
    let ortho = Orthotree::build(&tree);
    let cut = classify::mark_cut(&tree, &wall_bvh);
    let mut class = classify::flood_fill(&tree, &ortho, &cut, [-1.35, -1.65, -1.95], &[bb.center()]).unwrap();
    classify::carve_gap_multi(&tree, &[(&wall_bvh, sizing.keep_out), (&top_bvh, sizing.top_clearance)], &mut class);
    classify::coarsen_solid(&mut tree, &mut class, sizing.balance);
    let core = polymesh::core_mesh(&tree, &Orthotree::build(&tree), &class);

    let work = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("pipeline_sphere");
    let boundary = tetfill::gap_boundary(&core, &lay, &lmesh);
    let fill = if tetgen {
        tetfill::run_tetgen(&boundary, &work, 1.3).unwrap()
    } else {
        hexcoremesher::tet::fill(&boundary, Some(&hexcoremesher::tet::refine::Quality::default())).unwrap().0
    };

    let parts = vec![0; lay.wall.num_tris()];
    let (mut mesh, rep) = dual::assemble(&core, &lay, &fill, &parts, &["wall".to_string()], 0.25).unwrap();
    assert!(dual::open_cells(&mesh).is_empty(), "cells that do not close");
    let first_trans = rep.core_cells + rep.layer_cells;
    let mergeable: Vec<bool> = (0..mesh.n_cells).map(|c| c >= first_trans).collect();
    hexcoremesher::optimize::optimize(&mut mesh, &rep.free_points, &mergeable, 10);
    let r = check::check(&mesh);
    assert!(r.is_ok(), "{r}");
    assert_eq!(rep.fan_fallbacks, 0);

    // Every bit of the domain outside the wall is meshed exactly once. The
    // wall polygons skip the wall vertices, so compare against the volume
    // the wall polygons enclose, not the triangles.
    let wall_patch = &mesh.patches[dual::PATCH_OUT_WALL];
    let enclosed: f64 = (wall_patch.start..wall_patch.start + wall_patch.size)
        .map(|f| {
            let a = check::face_area(&mesh.points, &mesh.faces[f]);
            let c = mesh.faces[f].iter().fold([0.0; 3], |s, &p| hexcoremesher::geom::add(s, mesh.points[p as usize]));
            -hexcoremesher::geom::dot(a, c) / (3.0 * mesh.faces[f].len() as f64)
        })
        .sum();
    let dom = domain.size().powi(3);
    assert!(((r.total_volume + enclosed) - dom).abs() < 1e-9 * dom, "{} + {enclosed} vs {dom}", r.total_volume);

    // Quality after the optimisation pass: what checkMesh insists on.
    let q = check::quality(&mesh, &check::geometry(&mesh));
    assert!(q.bad_pyramid_faces.is_empty(), "{} bad pyramids", q.bad_pyramid_faces.len());
    assert!(q.max_non_ortho_deg < 70.0, "non-orthogonality {}", q.max_non_ortho_deg);
    assert!(q.max_skewness < 4.0, "skewness {}", q.max_skewness);
    // Faces OpenFOAM cannot cut into tets show up as holes in ParaView.
    // Before the dual dropped its kink points this was over 10% of faces.
    let share = q.undecomposable_faces.len() as f64 / mesh.faces.len() as f64;
    assert!(share < 0.01, "{} faces not decomposable", q.undecomposable_faces.len());
}
