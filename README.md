# hexcoremesher

A hexahedral-dominant volume mesher. Octree hex core, poly-prism boundary
layers, and a polyhedral transition built as the dual of a tet fill of the
gap; OpenFOAM polyMesh output. Target look is Ansys Fluent poly-hexcore
(mosaic). We never snap hex vertices to the surface.

Status: early. Currently in the repo: the design notes, geometry helpers,
an STL reader (ascii and binary, gzip transparent) tested against the
OpenFOAM tutorial geometries, a triangle BVH, a ray-vote inside/outside
oracle, and a linear octree with face neighbours and 2:1 balancing. No
meshing stage works yet.

## Layout

- `docs/DESIGN.md` — the plan, decisions and milestones
- `src/lib.rs` — crate root, bounding boxes
- `src/geom.rs` — vector/triangle helpers, ray–triangle tests
- `src/stl.rs` — STL reader (ascii + binary), degenerate facets dropped
- `src/bvh.rs` — triangle BVH: closest point, ray counts, box queries
- `src/inside.rs` — ray-vote inside/outside oracle (cross-check only)
- `src/octree.rs` — linear octree, anchor+level Morton keys
- `src/orthotree.rs` — face neighbours, 2:1 balance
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
