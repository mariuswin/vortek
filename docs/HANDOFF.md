# Handoff: where to take the mesher next

Read `docs/DESIGN.md` first; it explains the pipeline and lists what was
tried and dropped, with numbers, so it is not tried again. This note is the
short list of what to do next, most useful first.

## How to check a change

- `cargo test --release` (needs TetGen for the end-to-end test).
- Mesh the five reference cases and run `checkMesh` (and `checkMesh
  -allGeometry`) in each `tests/output/<name>/mesh`:
  `simpleCar`, `sphere`, `blob`, `cone`, and
  `onera_m6_box 0.005 --inside 1.9,0.5,1.5 --layers wing`. All five pass the
  standard checks today; keep it that way. The example prints max/mean
  non-orthogonality, skewness and where the bad faces are.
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

- **Layers from a target y+** (`--yplus-from`, `--yplus`): thinner where a
  first run's wall shear says so, never thicker. Thinner layers make the
  step to the transition bigger: on the Ahmed body faces OpenFOAM cannot
  cut into tets went from about 1,200 to 3,500. Growing the core closer
  (a keep-out per wall point) would balance that.
- **Refinement from a solution** works for the hex core (`refine.rs`,
  `--refine-from`, README "Refinement from a solution"): the sphere's
  wake went from 25% to 4% short in two passes. On the Ahmed body it
  refines the shear layer off the slant and the upper wake, but the lower
  wake, between the base and the floor, lies in the transition over the
  floor: polyhedra 40 to 50 mm across that the hex core refinement cannot
  touch (`tests/output/ahmed25_refined/rear.png`). Next steps: refine the
  transition too (a size field for TetGen, from the same targets), and
  let the bare floor's band follow the field; then other indicators (the user's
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

## Branch `refine-bare-walls` (work in progress)

Refinement from a solution reaching walls without layers: the field is
built before the wall is remeshed, samples next to bare walls count
(except the cells touching them, whose gradient is the wall's own shear),
and the remesher takes the field's samples as size sources
(`RemeshSettings::size_sources`). Tried on the Ahmed body (25 degrees, from
`tests/output/ahmed25-run`): 593k cells, 68.8 degrees, skewness 3.5, but

- 234 open cells: pairs of transition polyhedra with a missing face
  between them, a quad hole whose corners are core points plus one gap
  point. All at the bottom of the hex core (z 0.11 to 0.14 m), where the
  field refined the core to the finest level right at the gap boundary.
  The dual has not met that before; find which tet edge's face is lost.
- The band over the floor stays coarse anyway: the core is carved back
  `bare_clearance` (two bare cells, 0.11 m here) from bare walls whatever
  the local cell size. It should be two local cells.
