# hexcoremesher

A hexahedral-dominant volume mesher. Octree hex core, polyhedral transition
band, prism-stack boundary layers, OpenFOAM polyMesh output. Target look is
Ansys Fluent mosaic/hexcore; where mosaic behaviour is unclear we follow
engrid's front-trimming approach instead of snappyHexMesh's vertex snapping.

Status: early. Currently in the repo: the design notes, geometry helpers,
and an STL reader (ascii and binary, gzip transparent) that is tested against
the OpenFOAM tutorial geometries. Octree comes next; no meshing stage works
yet.

## Layout

- `docs/DESIGN.md` — the plan, decisions and milestones
- `src/lib.rs` — crate root, bounding boxes
- `src/geom.rs` — vector/triangle helpers, ray–triangle tests
- `src/stl.rs` — STL reader (ascii + binary), degenerate facets dropped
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
