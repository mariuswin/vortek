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

## 1. Volume jumps between neighbouring polyhedra

On the Ahmed body, neighbouring transition cells differ too much in size
(checkMesh -allGeometry: about 1400 faces with a volume ratio below 0.01).
Where to look:

- Measure first: add the volume ratio per face to `check::quality` and
  report it like the other measures (by cell kinds, and where).
- The prism layers end with a top layer about half the wall cell high
  (`transition_ratio`), the tets of the gap are as big as the wall cell, and
  near walls without layers (`--bare-coarsening`) the gap reaches cells
  eight times bigger. TetGen grades as it likes in between. Options: give
  TetGen a size field (`-m` with a metric per point, or a volume bound per
  region with `-a`) that grows smoothly from the layer top to the hexes;
  or add a volume-ratio term to the quality pass (`optimize.rs`), whose
  objective today is non-orthogonality and skewness only.
- The dual itself: a node's cell is the sum of its corner regions, so a
  node with few, flat tets around it gets a small cell next to a big one.
  Merging tiny cells into a neighbour (there is a pair-merging step in the
  quality pass already) is the blunt fix.

## 2. Non-orthogonality across 2:1 hex steps

Where the octree changes level, a coarse hex faces four small ones; the
line between their centres is tilted against the shared face (about 20 to
25 degrees, the mean non-orthogonality floor of every mesh here). The
user's idea: treat the hexes on both sides of a level change as polyhedra
(they already are, topologically: the coarse face is split by hanging
nodes) and move points, tilting their faces so that each face normal lines
up with the line between the two cell centres. Concretely:

- Mark the core points on level interfaces (hanging nodes and the corners
  of the fine cells next to a coarse one) as free for the quality pass;
  today every core point is fixed. Keep the octree's outer points (domain
  boundary) and the gap faces fixed.
- The optimiser already minimises non-orthogonality per face with a
  Gauss-Seidel point update; letting it move these points, limited to a
  fraction of the local cell size, should bring the 2:1 faces well below
  20 degrees. Watch the hexes' own faces: a moved hanging node bends the
  coarse face, which is fine for a polyhedron but must not fold it.
- The same applies to the staircase faces next to the gap, if the dual's
  faces on them are allowed to move along.

## 3. The rest, roughly by payoff

- **Wake refinement / sizing per region.** The sphere's recirculation
  bubble comes out 25% short because the octree only refines towards
  walls. A refinement box (or a size field read from a coarse solution,
  which the user wants for adaptation later; see the user's study of
  refinement rules in their blog notes) is the next sizing feature. Keep
  the boundary layer in prisms; y+ based first-layer heights per region
  should come from the layers' per-vertex thickness factor, which exists.
- **Walls without layers** are coarsened by whole octree levels only
  (`--bare-coarsening`), off by default because in the tight ONERA box it
  costs quality next to the wing, and because a large fine zone on a plane
  made of long sliver triangles made the remesher churn. A proper per-part
  size, with the remesher made robust against sliver input, would let it be
  on by default.
- **Stilts and other thin concave junctions.** The Ahmed body's stilts are
  as thick as the layer stack; 34 to 49 layer faces at their tops fail the
  face-pyramid test. Layers that collapse or terminate in tight concave
  corners (instead of only getting thinner) would fix it.
- **Corners where three layer fans meet** (the car's boxy corners) give
  bent layer cells; most of the layer faces `-allGeometry` still flags.
- **Big inputs.** The DrivAer wall has 11 million input triangles and the
  remesher takes well over an hour. Decimate the input to a few times the
  target density before remeshing, and/or give the remesher a half-edge
  structure and threads.
- **Our own tet mesher** to replace TetGen (AGPL, external). It would also
  revive the experiment on branch `conformal-staircase` (one polyhedron per
  hex face), which needs control over the points next to the staircase.
- **The face-tet check** (`-allGeometry`): a few hundred faces per case,
  mostly polyhedra wrapped round convex hex edges after pinch merges.
