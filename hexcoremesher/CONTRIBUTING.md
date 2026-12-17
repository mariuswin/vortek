# Contributing

Bug reports, test geometries and improvements are all welcome.

## Reporting a problem

Open an issue with:

- the geometry (the STL file, or a description if you cannot share it),
- the command you ran,
- the full output of the mesher, and of `checkMesh` if the mesh was written.

`tools/stress.sh` and `examples/stress.rs` (README, "Stress test") show how
cases are checked here; a failing case that the stress generator can
reproduce is the easiest kind to fix.

## Changes

Before you start on something big, open an issue to talk it over. For any
change:

- `cargo test --release` passes (TetGen is not needed; with it installed
  the end-to-end test runs once more with TetGen's fill),
- the reference cases in `docs/HANDOFF.md` ("How to check a change") still
  pass `checkMesh`, and their quality numbers do not get worse,
- the docs say what changed, in plain words.

## Licence of contributions

Unless you explicitly state otherwise, any contribution intentionally
submitted for inclusion in the work by you, as defined in the Apache-2.0
license, shall be dual licensed under MIT OR Apache-2.0, like the rest of
Vortek, without any additional terms or conditions.
