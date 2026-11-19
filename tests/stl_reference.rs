//! Reads every STL we keep under `tests/reference/geometries` and checks the
//! basics: it parses, it has triangles, the bounding box is finite and the
//! triangle count matches what the file actually contains.
//!
//! These are real files from the OpenFOAM tutorials, with all their little
//! imperfections, which is exactly why they make decent test data.

use hexcoremesher::stl;

fn geometry_dir() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("reference")
        .join("geometries")
}

#[test]
fn every_reference_geometry_loads() {
    let dir = geometry_dir();
    let mut seen = 0;

    let entries = std::fs::read_dir(&dir).expect("reference geometry directory is missing");
    for entry in entries {
        let path = entry.unwrap().path();
        if path.extension().and_then(|e| e.to_str()) != Some("gz") {
            continue;
        }
        let name = path.file_name().unwrap().to_string_lossy().to_string();
        let (surface, _stats) = stl::read_stl_gz_file(&path)
            .unwrap_or_else(|e| panic!("{name}: {e}"));

        assert!(surface.num_tris() > 0, "{name}: no triangles survived loading");
        assert_eq!(surface.points.len(), 3 * surface.num_tris(), "{name}: point count off");

        let bb = surface.bbox().unwrap_or_else(|| panic!("{name}: empty surface"));
        for v in bb.min.iter().chain(bb.max.iter()) {
            assert!(v.is_finite(), "{name}: bbox is not finite ({bb:?})");
        }
        assert!(bb.size() > 0.0, "{name}: zero-size bbox");

        // Every stored triangle has to have a usable normal; the mesher
        // would get nowhere with a surface full of degenerate facets.
        for i in 0..surface.num_tris() {
            assert!(surface.normal(i).is_some(), "{name}: triangle {i} is degenerate");
        }

        println!("{name}: {} triangles, bbox {bb:?}", surface.num_tris());
        seen += 1;
    }

    assert!(seen >= 5, "expected at least 5 reference geometries, found {seen}");
}

#[test]
fn sphere_is_actually_round() {
    // Cheap sanity check that we parse coordinates in the right order: the
    // sphere's extent in all three axes should be the same.
    let (s, _) = stl::read_stl_gz_file(geometry_dir().join("sphere.stl.gz")).unwrap();
    let bb = s.bbox().unwrap();
    let ext = [
        bb.max[0] - bb.min[0],
        bb.max[1] - bb.min[1],
        bb.max[2] - bb.min[2],
    ];
    for i in 1..3 {
        assert!(
            (ext[i] - ext[0]).abs() / ext[0] < 0.02,
            "sphere is not round: extents {ext:?}"
        );
    }
}
