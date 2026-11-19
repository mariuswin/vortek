# hexcoremesher

A hexahedral-dominant volume mesher. Octree hex core, poly-prism boundary
layers, and a polyhedral transition built as the dual of a tet fill of the
gap; OpenFOAM polyMesh output. Target look is Ansys Fluent poly-hexcore
(mosaic). We never snap hex vertices to the surface.

Status: early. Currently in the repo: the design notes, geometry helpers,
an STL reader, surface healing and isotropic remeshing, a linear octree
with 2:1 balancing, flood fill and gap carving, and the hex core written
as a checked OpenFOAM polyMesh. Prism layers and the transition fill are
next.

## Layout

- `docs/DESIGN.md` — the plan, decisions and milestones
- `src/lib.rs` — crate root, bounding boxes
- `src/geom.rs` — vector/triangle helpers, ray–triangle tests
- `src/stl.rs` — STL reader (ascii + binary), degenerate facets dropped
- `src/bvh.rs` — triangle BVH: closest point, ray counts, box queries
- `src/inside.rs` — ray-vote inside/outside oracle (cross-check only)
- `src/octree.rs` — linear octree, anchor+level Morton keys
- `src/orthotree.rs` — face neighbours, 2:1 balance
- `src/settings.rs` — user settings and the derived size chain
- `src/heal.rs` — consistent outward orientation
- `src/remesh.rs` — isotropic surface remesh, sharp edges kept
- `src/classify.rs` — refinement, flood fill, gap carving, solid coarsening
- `src/polymesh.rs`, `src/check.rs`, `src/foam.rs` — core mesh, validator,
  OpenFOAM writer
- `src/debug.rs` — VTK, PNG slices and surface renders for eyeballing
- `examples/` — `core_carve` (whole chain so far), `remesh_surface`
- `tests/reference/geometries/` — tutorial STLs used as test data

## Build

```
cargo test
cargo run --release -- <args>
```

Needs a Rust toolchain. On NixOS none is installed system wide, so the
usual wrapper is

```
nix-shell -p cargo rustc --run 'cargo test'
nix-shell -p cargo rustc --run 'cargo build --release'
```

Do not run plain `cargo` outside the shell, it will not be found.
