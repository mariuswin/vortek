# hexcoremesher

A hexahedral-dominant volume mesher. Octree hex core, polyhedral transition
band, prism-stack boundary layers, OpenFOAM polyMesh output. Target look is
Ansys Fluent mosaic/hexcore; where mosaic behaviour is unclear we follow
engrid's front-trimming approach instead of snappyHexMesh's vertex snapping.

Status: early. Currently in the repo: the design notes and the geometry
helpers the octree will need. No meshing stage works yet.

## Layout

- `docs/DESIGN.md` — the plan, decisions and milestones
- `src/lib.rs` — crate root, bounding boxes
- `src/geom.rs` — vector/triangle helpers, ray–triangle tests

## Build

```
cargo test
cargo run --release -- <args>
```

Needs a Rust toolchain (not installed on the development machine yet, so the
current tree has not been compiled).
