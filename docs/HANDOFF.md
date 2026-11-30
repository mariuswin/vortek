# Handoff: where to take the mesher next

Read `docs/DESIGN.md` first; it explains the pipeline and lists what was
tried and dropped, with numbers, so it is not tried again. This note is the
short list of what to do next, most useful first.

## How to check a change

- `cargo test --release` (needs TetGen for the end-to-end test).
- Mesh the five reference cases and run `checkMesh` (and `checkMesh
  -allGeometry`) in each `tests/output/<name>/mesh`:
  `simpleCar`, `sphere`, `blob` and `cone`, each with `--outside 4`, and
  `onera_m6_box 0.005 --layers wing`. All five pass the
  standard checks today; keep it that way. The example prints max/mean
  non-orthogonality, skewness and where the bad faces are.
- The stress shapes: `tools/stress.sh 6` (then `checkMesh` per case, see
  "The stress test" below). For the layers or the dual alone,
  `cargo run --release --example until_layers -- surface.stl FIRST
  MAX_CELL PART[,PART] [polyhedra]` meshes a flow inside up to that
  stage and stops; `HCM_SHRINK=1` and `HCM_OPEN=1` say what the shrink
  left folded and which cells do not close.
- Look at it: `pvbatch tools/snapshot.py <case dir> <png> --normal y
  --origin x,y,z --at x,y,z --width w` gives a cut like the one the user
  looks at in ParaView.
- The flow cases: `validation/run-all.sh` meshes and runs the sphere, the
  Ahmed body (25 and 35 degrees) and the DrivAer, each on all cores; the
  summary goes to `tests/output/run-all.log`.

Outputs go to `tests/output/` (ignored by git), never into `target/`. Repo
text is plain prose for outsiders.

## Done since this note was first written

- **Volume jumps on the Ahmed body.** They sat under the body, where 7 mm
  cells on its underside faced a floor coarsened to 56 mm, 3.5 cm away.
  Walls without layers now stay fine wherever a layered wall is near.
  Faces with a volume ratio below 0.01: 1164 before, 27 after. The example
  prints the volume ratios across faces by kinds of cell.
- **Needle-shaped input triangles** no longer break the wall remesher (see
  DESIGN.md, step 2).
- **Faces between hexes of different size** are tilted
  (`optimize::tilt_level_steps`, `--tilt`, default a quarter cell: 25.2 to
  15.5 degrees). See DESIGN.md, step 7.

Still open from these: many faces (6,000 on the car, 34,000 on the Ahmed
mesh) have a volume ratio
below 0.1, almost all between two transition polyhedra. A size field for
TetGen (`-m`), growing smoothly from the layer top to the hexes, or a
volume term in the quality pass, are the two ideas not tried yet.

## Open, roughly by payoff

- **Refinement from a solution on the Ahmed body** (found through Vortek,
  which passes the run's fields in memory at full precision): a 492k-cell
  mesh (`ahmed25_box 0.002 --layers body,stilts --bare-coarsening 3`) and
  its k-omega SST solution after 3000 iterations, refined by factors 1.8
  to 2.5. All of them mesh now, with both tet meshers, without failed
  pyramids (TetGen's fill: 1.8 at 67.8 degrees, 2.5 at 69.6). What it
  took: the wall remesh unfolds what it folded and makes flat stretches
  Delaunay (the tunnel floor's needle fans), fans that end on unlayered
  parts get a wall neighbour behind them (`fan::room_behind_fans`), and
  the quality pass merges cells only into closed cells and only where it
  helps. To reproduce from the CLI exactly, export C, V and grad(U) of
  the run as ascii with writePrecision 17 and use `--refine-from`.
  Still open:
  - *Degenerate layer-top triangles where a stilt meets the body*: the
    columns there are compressed and their tops can come out nearly
    collinear; a gap tet on such a triangle is flat whatever fills the
    gap, and its dual faces lean flat. They are what is left of the bad
    faces at 2.5. Fix in the layers (no collinear tops) rather than in
    the fill.
  - *TetGen's fill at factor 2* builds one transition cell with an edge
    used four times, before the quality pass (`dual.rs` on that tet
    configuration); ours does not.

- **ONERA M6's root trailing edge** (fixed by `fan::room_behind_fans`):
  the wall vertex beside the trailing-edge tip got tied to the whole fan
  of columns, and the layer shrink could not move it out of their way;
  any change to the remesh could bring it back. `HCM_SHRINK=1` still
  prints unlayered triangles the shrink leaves folded.

- **The stress test** (`examples/stress.rs`, `tools/stress.sh`, README
  "Stress test"). 2026-11-29, with the concave lean and the windings from
  topology: 25 of 36 pass `checkMesh`, against 18 the same day before
  them (26 with the fans opened at a blade's foot, s1_015_slot too); the seven that changed had open cells (OpenFOAM's check) or a
  few failed face pyramids at concave edges. `tools/stress.sh` wrote the
  meshes where it did not look for them and called every case a check
  failure; it writes them under `tests/output/stress/` again. Earlier,
  seed 1, 36 cases: 20 pass, 12 fail `checkMesh`, 4 stop
  with an error (`--layer-offset smooth`: 23, 8, 5; with
  `--noisy-surface` as well: 22, 6, 8). Smooth is not the default because
  of one stilt fillet on the Ahmed body (DESIGN.md, step 3); making that
  junction robust would let it be. (First 18 before the layer-top
  crossing test: 6 pass, 10 errors.) Fixed since: cells that did not
  close (the dual wound faces round tet edges by their own normal), and,
  with smooth layers, the concave-edge pyramids of L/T/star prisms. What is
  left, by kind:
  - *Layers that cannot be made valid*: the melted blobs (sharp concave
    creases from the marching tetrahedra) keep hundreds of invalid prisms
    and crossing tops after all compression rounds, and TetGen fails.
    Thinner does not help there; the layers have to stop locally (mark the
    triangles unlayered and let the columns next to them slide, as at the
    border to a part without layers).
    All the errors left are of this kind: the posts on plates without a
    fillet, and the blobs. `HCM_LAYERBAD=1` prints the first invalid
    prisms. What they are: (a) wall triangles of zero area (the remesher
    now removes flat triangles from its result and merges points that
    coincide), (b) folded wall triangles: on the blobs the remesher leaves
    59 to 364 folds and angles of 0 degrees (the `wall` line prints them),
    because it keeps the zigzag of a jagged crease as feature edges and
    cannot clean up between them, and (c) fan prisms on those creases: the
    marching-tetrahedra surfaces zigzag along a concave crease, the
    remesher keeps convex feature edges there, and fans in a concave
    corner twist. Tried and dropped: stopping the layers locally (the
    failing triangles and two rings round them made unlayered, grown
    again). The columns on the new border slide along the bare wall and
    the bare wall is pushed back, which folds on a curved crease: 23
    invalid prisms became 492. That machinery is made for flat floors.
  - *Failed face pyramids*: posts on plates (30 to 200), two bodies 2.6 mm
    apart (about 700; less than one first layer, where the layers should
    stop), thin slots and one star prism (a few to 16).

- **Speed of the quality pass.** It is most of the run time: 6 minutes of
  10 on the 1.28M-cell Ahmed mesh, a minute on the sphere. Its scores are
  now cached between rounds; what is left is the pattern search itself
  (every trial move re-scores all faces of the cells around the point,
  with the face-tet tests). Threads over independent points, or fewer
  trial directions, are the obvious next steps.
- **Hex faces at edges and corners of the core** are not tilted towards
  the transition (`gap_tilt` moves only nodes on flat stretches): on the
  Ahmed mesh 52,000 hex-polyhedron faces are still above 40 degrees, most
  of them there.

- **Layers from a target y+** (`--yplus-from`, `--yplus`): thinner where a
  first run's wall shear says so, never thicker. Thinner layers make the
  step to the transition bigger: on the Ahmed body faces OpenFOAM cannot
  cut into tets went from about 1,200 to 3,500. Growing the core closer
  (a keep-out per wall point) would balance that.
- **Refinement from a solution** works for the hex core (`refine.rs`,
  `--refine-from`, README "Refinement from a solution"): the sphere's
  wake went from 25% to 4% short in two passes. It reaches walls
  without layers too (their triangles follow the field through
  `RemeshSettings::size_sources`, and the core is carved back from them by
  two local cells): on the Ahmed body that resolved the wake between base
  and floor and brought the body's drag from 0.37 to 0.31 (measured
  0.285). Sector cells of core nodes at protruding corners of the core
  could end up with their centroid behind the hex face (18 failed face
  pyramids on the second round); letting the quality pass move the core's
  interface points took that to 1. (Merging such a cell with a
  neighbour made it much worse: the unions are badly shaped.) A second refinement round did not change the drag (README of the Ahmed case): the mesh is no longer what limits it there. Next steps: those sectors; refine the layered walls' transition
  too (a size field for TetGen); then other indicators (the user's
  study found gradient sizing best for RANS; a Hessian or adjoint
  indicator would be the next thing to compare).
- **Walls without layers** are coarsened by whole octree levels only
  (`--bare-coarsening`), off by default because in the tight ONERA box it
  costs quality next to the wing, and because a large fine zone on a plane
  made of long sliver triangles made the remesher churn. A proper per-part
  size, with the remesher made robust against sliver input, would let it be
  on by default.
- **Thin concave junctions.** Where a cylinder no thicker than the layer
  stack meets a wall at a sharp corner (the Ahmed body's stilts), the
  layer growth squashes the cylinder's layers to keep its prisms valid,
  and the dual cuts tiny cells out of the corner. The Ahmed generator now
  rounds the corner with a 10 mm fillet (80 failed face pyramids down to
  1); the mesher itself still has no answer. Layers that terminate in
  tight concave corners, instead of only getting thinner, would be one.
- **Ducts whose ends have no layers** (found through Vortek: flow inside a
  bent duct 29 mm high, its inlet and outlet end faces without layers, a
  first layer of 1/250 of its size). Fixed: the shrink's last untangling
  put inlet vertices on top of each other at the inlet's corners (a
  collapsed triangle scored better than a folded one), and the gap fill
  stopped on "points ... coincide" at every cell size but the coarsest;
  folds left are now laid out afresh first (`relax_folded`), see the test
  `a_small_unlayered_inlet_makes_room_without_folds`. Then fixed as
  well: the lean next to concave edges, set from the distance to them
  rather than smoothed (the stack had been squashed to an eighth along
  every concave edge of the duct, and the inlet's corners with it,
  which no layout of the inlet could untangle at 0.5 mm cells; see
  `concave_edges_keep_the_full_stack_however_fine_the_wall`), and the
  dual's windings, now from topology (cells that did not close next to
  slivers on the layer top). The duct now meshes at 5 and 2 mm cells
  with every cell closed (mesh OK but for the pocket below); at 1 mm the
  gap fill and the polyhedra go through with every cell closed too (the
  quality pass on its million cells took over an hour). Open:
  - The face pyramids that still failed (60 at 5 mm, 56 at 2 mm) were not
    at the duct's 26 deg pocket but at the feet of its two convex vertical
    edges, where they stand on the top and bottom walls; the fan there is
    now opened (DESIGN, step 3). At 5 mm the duct is then clean; the
    pocket itself only has faces over 70 deg non-orthogonality.
  - At 2 mm 4 faces of one cell still fail: a sector cell of a layer-top
    node at the crease where the bottom's and a wall's layer tops meet,
    flat against one of them (volume -4e-26). Merging flat cells into a
    neighbour was tried four ways (before the quality pass, after it,
    only inside-out ones, only into a neighbour from whose centre they
    pass); each fixed 2 mm and broke 5 mm (merged cells the moves would
    have mended, and the unions failed) or fixed nothing. The place is
    the dual's sectors at such a crease.
- **Corners where three layer fans meet** (the car's boxy corners) give
  bent layer cells; most of the layer faces `-allGeometry` still flags.
- **Big inputs.** The DrivAer wall has 11 million input triangles and the
  remesher takes well over an hour. Decimate the input to a few times the
  target density before remeshing, and/or give the remesher a half-edge
  structure and threads.
- **Our own tet mesher** to replace TetGen (AGPL, external). It would also
  revive the experiment on branch `conformal-staircase` (one polyhedron per
  hex face), which needs control over the points next to the staircase.
- **A crash to look into:** with the Ahmed stilts faceted at 48 points
  and 12 fillet rings, the dual panicked with "boundary triangle mixes
  core and layer points": a tet face on the gap boundary touching both
  the core and the layer top, so somewhere the two met. TetGen accepted
  the boundary. 48 points and 6 rings (the generator's setting) mesh fine.
  The dual now reports it as an error with the position, instead of
  panicking; the gap should never close in the first place.
- **The face-tet check** (`-allGeometry`): a few hundred faces per case,
  mostly polyhedra wrapped round convex hex edges after pinch merges.
