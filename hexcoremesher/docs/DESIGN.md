# How hexcoremesher works

This is the long version of the README: what the mesher does, why it does
it that way, and what we tried and threw away along the way. If a comment in
the code says "see DESIGN.md", this is where it points.

## What we are aiming for

The target is the kind of mesh Ansys Fluent calls *poly-hexcore* (or
*mosaic*): a Cartesian hex core in the far field, prism-like boundary
layers on the walls, and a band of polyhedra that joins the two without
hanging nodes or pyramids. It gives you cheap, well-shaped hexes where the
flow is boring and good layers where it is not, and the polyhedra between
them are forgiving to build.

Fluent's algorithm is not published, so we work from what you can see in
its meshes:

- the core is octree hexes with 2:1 size steps;
- the wall is covered in polygons (mostly hexagons), and the layer cells
  are polygonal columns growing out of them;
- between the top of the layers and the core there are only polyhedra;
- every interface is conformal.

The polygonal wall is what gives the honeycomb look. Fluent has built
polyhedral meshes as the dual of a tet mesh for a long time, and
poly-hexcore reads like exactly that plus a hex core. That is how we build
it too.

## The pipeline

```
STL ─▶ heal ─▶ remesh wall ─▶ grow prism layers ─┐
                                                  ├─▶ tet-fill the gap ─▶ dual ─▶ optimise ─▶ polyMesh
       octree ─▶ balance ─▶ flood fill ─▶ carve ──┘
```

**1. Read and heal** (`stl`, `heal`). Ascii and binary STL, gzipped or
not. Coincident vertices are welded, triangle winding is made consistent
across each piece, and pieces with negative volume are turned inside out.
The tutorial car comes with one of its two parts wound the wrong way round,
which is why this step exists.

**2. Remesh the wall** (`remesh`). The input triangles are usually far too
coarse or too uneven to grow layers from. The wall is remeshed to a uniform
edge length (Botsch & Kobbelt: split, collapse, flip, smooth, project back
onto the input). Edges bent by more than 20° are kept as features (at 45°, the
default for a long time, the 25° and 35° slant edges of the Ahmed body
were rounded off by the remeshing, a millimetre deep, and the flow stayed
attached over the slant: drag coefficient 0.48 instead of about 0.26 at
35°), and so are
corners: vertices where a feature line kinks, and tips like the apex of a
cone, where no single edge is sharp but the angles around the vertex fall
well short of 360°.

Needle-shaped input triangles need care. Split to the target length, a
needle turns into pieces that are one target long and, towards its tip,
next to nothing wide: flat triangles with a corner on the opposite edge,
and points on top of each other. Their normals mean nothing, so the
"does anything flip?" tests of collapse and smoothing cannot be trusted
next to them. Each round therefore first swaps flat triangles away (the
long edge goes, the neighbour is split at the corner instead), and a
triangle that is flat already can never veto a collapse or a move.
Exactly flat triangles in the input are removed the same way before
anything else (`heal::remove_caps`).

Where the surface bends tightly, edges get shorter: about 20° of turn per
edge, measured by how much the vertex normals of the input turn along each
of its edges, down to an eighth of the wall cell size, and growing back by
at most 0.3 per unit distance. Without this a bend whose radius is close
to the cell size, like the rounded tip of the ONERA M6 wing, is cut across
by single triangles in a zig-zag, and the layers grown from it fold. It
only ever refines; coarsening flat regions below the wall cell size is a
separate item.

Noise in the input. Feature edges come in runs, split where they branch,
end or turn sharply. Short runs that turn sharply at both ends (the zigzag
of a jagged crease) or one or two edges with a loose end (a "sharp" edge
between two slivers, whose normals are noise) are dropped before
remeshing; real creases end at junctions or run long, and on all
reference geometries nothing is dropped. Edges of zero length left at
the end are merged, flat triangles swapped away. For surfaces full of
slivers (scans, iso-surfaces) `--noisy-surface` goes further: slivers get
no say in the shape checks of collapses and smoothing (their random
normal vetoed every move near them, leaving dense folded patches), and
the curvature comes from area-weighted, smoothed vertex normals, ignoring
edges far below the target (weighted by angle, a sliver's corner of
nearly 180 degrees gave its vertex a random normal). On a blob from
marching tetrahedra the folds went from 364 to 3. It is not the default:
on clean input it changes the remesh a little, sometimes for the worse
(two slots, a star prism and the ONERA wing), and the share of slivers
does not tell the inputs apart (11% on the clean Ahmed body, 0.6% on the
blob).

**3. Grow prism layers** (`layers`). Each wall vertex gets a direction to
grow in. A plain average of the face normals goes wrong at corners, so we
use the *most normal* direction (Aubry & Löhner): the one that the worst
adjacent face sees best. The normals are then smoothed, but only as far as
every adjacent face can still see them. Heights grow geometrically from the
first layer, and the step is stretched where the wall bends so that every
layer keeps its full thickness above every face. Where the layers do not fit
(two walls close together, a spike) they are made thinner locally, the
way SALOME does it, rather than dropped. Every prism has to pass a check of
its six corner tetrahedra, which catches twisted cells as well as inverted
ones. The top of the layers must not cross itself either: a ray along the
normal only sees walls straight ahead, and two bodies, or the two sides of
a slot, whose stacks meet at an angle grew through each other and left
the tet fill a boundary it cannot mesh. Each round also tests every top
triangle against the top triangles near it (not those sharing a vertex)
and thins the stack where they cross.

Next to concave sharp edges between layered faces the columns have to
lean away from the edge, or the stacks of the two walls grow into each
other. The lean is set from the distance to the edge, not left to the
smoothing: a column at distance d turns from its normal towards the
edge's bisector by an angle a with tan a = tan a0 (1 - d/w), a0 being half
the turn between the two faces and w one and a half stacks (more where a0
is steep). The tops of the columns along a straight edge then stay in
order at every height, whatever the size of the wall triangles. Left to
ten smoothing passes, the lean died within three triangles, a fraction of
the stack on a fine wall; the columns crossed, and the compression
squashed the stack along the whole edge (to an eighth of it in a duct
whose wall had eight triangles to a stack). The edges are taken as
chains, split where three meet or one turns by more than 45 degrees, and
each chain pulls once, from its nearest point, so a corner where three
walls meet leans two ways. Chains shorter than a stack (creases the
remesher leaves at a tip) do not pull, nor do chains past their end
(round a knife edge standing on a wall).

How long each column is follows one of SALOME's three extrusion methods
(`--layer-offset`): *face* offset stretches the column so that the stack
is its full height above every adjacent face (what is described above),
*node* offset makes every column the stack height long, a little thinner
over bends, and *smooth* is face offset with the top of the layers
smoothed (Taubin) near concave edges, so the columns spread apart instead
of crowding into the corner. Face offset is the default. On 36 stress
shapes smooth meshed 22 cleanly against 19 for face offset and 19 for node
offset (node offset alone barely helped); it removes the failed face
pyramids at the concave edges of L, T and star prisms (11 to 28 each,
then 0). But on the Ahmed body at 25 degrees with a 2 mm first layer,
smooth layers together with the hex-face tilt gave one polyhedron next
to a stilt fillet that fails the face-pyramid test (16 faces, 117
degrees); each alone, or the 35 degree body, or a 2.1 mm first layer,
mesh cleanly. A fragile spot rather than a fault, but on the case people
try first, so smooth stays an option until that junction is robust.
Smoothing everywhere was worse: over convex edges the columns fan out,
and smoothing bends the fans (the cone's worst angle went from 50 to 62
degrees). Smoothing the top again after each compression round also
failed: it pulled thinned columns back up to their neighbours, and in
thin gaps the layers never became valid; the smoothed directions are
fixed once, before compression.

At a sharp convex edge (sharper than 45°, like a trailing edge or the rim of
the cone's base) one column per vertex cannot work: the only direction both
sides see is the bisector, almost in line with the faces, and the cells next
to the edge come out sheared flat. So before the layers grow, each vertex on
such an edge is split into copies at the same place (`fan`): one per side,
growing straight off its own faces, and one more for every 40° of turn in
between. Strips of triangles join the copies along the edge. They have no
area on the wall, but their prisms are the wedges of a fan of cells round the
edge, the O-grid look a structured mesher would give. Everything after that
sees an ordinary surface; only on the wall itself, where the copies
coincide, do faces run together into edges and points, and those are dropped.
The two triangles of every strip quad share one centre in the dual, so there
is no face across the quad's long diagonal. Where three such edges meet (a
box corner) a cap of triangles to one more copy closes the fans. Where an
edge ends on a smooth surface the fan narrows down to the last vertex,
over a few vertices (at most 40° of turn per vertex away from the end), and
where it ends on a part without layers (a wing on a symmetry plane) the
columns slide along that part and zero-area triangles close the gap there.
Where it ends on a layered wall across concave edges (a blade standing on a
wall, a post on a plate) it does not end on a smooth surface at all: the
last vertex kept one column for both sides of the blade and the wall, seen
by all three at a grazing angle, and the cells round it failed the face
pyramid test (all 60 of a duct's at 5 mm cells). There the wall's
triangles are taken out of the last vertex's fan, which so opens like one
on a part without layers: a full fan round the blade, and the wall's
triangles on its copies, with layered wedges between. A fan's columns turn
round its edge: the parts of the sides' directions across the edge turn,
the parts along it (the lean away from the wall at the blade's foot) go
over linearly. A plain turn from one side to the other, both leaning away
from the wall alike, stood the middle columns of a wide fan almost upright
on the wall.

**4. Build the hex core** (`octree`, `orthotree`, `classify`). A linear
octree, keyed by the Morton code of each cell's corner plus its level.
Cells are refined towards the wall with a band that scales with their own
size, so the core coarsens gradually, and the tree is 2:1 balanced across
faces, edges and corners. A flood fill from a point in the flow decides
what is fluid; it can only pass between cells the surface does not touch,
so it cannot leak through a closed wall, and if the wall has a hole it
reports that instead of guessing. Finally every fluid cell closer to the
wall than the layer stack plus one cell is removed. That empty band, the
*gap*, is where the transition goes.

**5. Fill the gap with tets** (`tetfill`). The gap is bounded by the top
of the layers and by the staircase of hex faces. Both boundaries must be
kept exactly as they are, because the polyhedra will share them. Our own
tet mesher does it (`tet`, docs/TETMESHER.md): Delaunay, the boundary
recovered without points on it, refined, its added points smoothed so
that the polyhedra stand square on the edges, slivers flipped away.
TetGen, as an external program, can do it instead for comparison.

**6. Make polyhedra** (`dual`). Every tet is cut into four corner regions,
one per node, and every node collects its corner regions into one cell: the
classic median dual. The prisms get the same treatment, which turns each
column of triangle prisms into a polygonal column around a wall vertex.
Hex faces on the gap are cut into the pieces of the polyhedra that touch
them.

Two details matter a lot here. At a hex edge that sticks out into the gap,
the dual cell of a node on that edge would wrap around the edge. The cell
is then L-shaped, and its centre lies behind some of its own faces, which
OpenFOAM rightly rejects. So such nodes get one cell per side of the edge.
The same thing happens in the layers at sharp wall edges, and it is solved
the same way: one column per side, with the wall vertex itself as a corner
of both, so the sharp edge stays sharp.

The other detail is which way round each face goes, and that comes from
topology, never from where the points ended up. Layer faces follow the
wall's winding; the quads of corner regions and the faces round tet edges
follow the order of the tets' corners (all tets of the fill run the same
way). Geometry used to decide it, a face's normal against a tet's
centroid, and on slivers of four layer-top points nearly in a plane the
centroid lies all but on its own face: the quads round one node came out
wound both ways, and the cell did not close (105 of them in a duct with
leaning layers). The same goes for which side of a boundary triangle the
fill is on: a layer top faces up its columns, a hex face out of its hex.
From a sliver's centroid the side was a toss, the node looked folded and
was split into sectors, and one of them came out flat (18 such cells in
the duct at 2 mm, one of them past the quality pass).

**7. Optimise** (`optimize`). The points the dual created inside the
transition can move freely without touching any boundary. The optimiser
moves them, and the hex core's points on the interface (its corners and
the points the dual put on its faces), to lower non-orthogonality and
skewness, measured exactly the
way OpenFOAM's `checkMesh` measures them. It first minimises an energy that
weighs bad faces heavily, then works directly on the worst faces that are
left. If a face still fails the face-pyramid test after that, the two
transition cells on either side of it are merged.

The pattern search tries positions against an overlay (the point, its
faces and its cells) and changes nothing, so searches for points that do
not read each other's cells run on all cores. Each round sorts the
candidates worst first and cuts them into batches with no cell read by
two of them; a batch is searched in parallel and then applied in order, so
the result is the same on any number of threads. On the sphere this took
the pass from 72 to 18 seconds on 12 cores; scores are kept between
rounds and only refreshed round points that moved.

Hexes of different size get a move of their own before that
(`optimize::tilt_level_steps`). Where the octree changes level, a coarse hex
meets four fine ones across one face, and the line from its centre to each
fine centre leans 25 degrees against the quarter face between them: every
such face, in every mesh, a floor under the mean non-orthogonality. So the
hanging point in the middle of the coarse face moves a quarter of a fine
cell towards the fine side, and the four hanging points on its edges half
as far. The quarter faces stay flat and lean towards that line (15.5
degrees instead of 25.2), the faces next to them stay flat too, and the
coarse hex gets a shallow pyramid on that side. `level_step_tilt` sets how
far: the angle falls almost linearly, to 7 degrees at half a cell, but by
then the cells are visibly bent. Points that anything but hexes use, next
to the gap or on the outer boundary, stay where they are. (Tried first:
letting the pattern search of the quality pass loose on these points. It
gets the angle down to 3 degrees, by moving every point its own way; the
result is a jumble no two cells of which look alike.)

The faces between hexes and transition cells get a tilt too, in the
dual (`gap_tilt`). A transition cell stands on a hex corner, so the line
from a hex centre to it leans against the quarter of the hex face they
share, about 40 degrees on average: on the car's interface a third of the
mean non-orthogonality of the whole mesh. On flat stretches of the
interface the hex corners and the midpoints of hex edges sink 0.4 hex
edges into the core, and the points inside each hex face stay; each hex
face becomes a shallow pyramid whose quarters lean towards their cells
(40 down to 17 degrees on the car; the optimum lies between 0.4 and 0.5).
Only points on the core's surface move, and only into the core, so the
transition cells just grow at their base. (Moving the dual's points in
the fill along with them brought the tet centroids over a hex face down
to the face's centre and turned hundreds of cells inside out.) Nodes on
edges and corners of the core stay; they have more than one sector.

Letting the quality pass move the hex core's interface points also
removed most failed face pyramids at protruding corners of the core,
where a transition cell's centre ended up behind the hex face: 18 to 1
on the twice-refined Ahmed mesh.

**Refinement from a solution** (`refine`). After a first run, the mesh
can be built again with the hex core refined where the flow needs it. The
criterion is the one that came out best in a comparison of refinement rules
for steady RANS (splitting cells with the largest `|grad U| sqrt(A)`, in
2D): per cell of the old mesh the indicator `|grad U| h`, `h` the cube root
of its volume, and a target size `eps / |grad U|` that would make it the
same everywhere, never below the cells next to the gap. `eps` is found by
bisection so that the cell count grows by a given factor (2 by default).
The targets are binned per octree level (smallest per cell), and the
octree splits every cell bigger than the smallest target inside it; the
2:1 balance grades the rest. Only refinement: nothing gets coarser than
the first mesh. The old run's cell centres, volumes and velocity gradient
come from OpenFOAM's `postProcess` as text (`validation/export-fields.sh`);
nothing else of the old mesh is needed, so the new one may differ in
anything but the domain.

Walls without layers follow the field. Next to walls with layers the
core is carved away for layers and transition, so samples there take no
part; next to bare walls they do, except in the cells touching the wall,
whose gradient is the wall's own shear and would take the whole budget.
The octree splits down to those walls; their triangles follow too, the
remesher taking the refined samples as size sources (target times the
usual surface-to-cell ratio, growing with the grading away from them);
and the core is carved back from bare walls by two local cells, counted
in the size of the coarsest neighbour so that a fine cell next to a
carved coarse one does not stick out into the gap. Before, the band was
two bare-wall cells thick whatever the cells next to it, and the Ahmed
body's lower wake sat in polyhedra 40 to 50 mm across.

The first run can size the layers as well. From its wall shear stress
(OpenFOAM's `wallShearStress`, written by `export-fields.sh`) comes the
friction velocity at every wall face, and from a target y+ the first layer
height `2 y+ nu / u_tau` (OpenFOAM measures y+ at the first cell centre).
Where that is below the first layer asked for, the stack is scaled down at
that wall point, through the same per-vertex factor that compression uses,
so it is smoothed the same way. It is never scaled up: the core was carved
for the full stack. On the Ahmed body, y+ 50 instead of the 107 the first
run had thinned the stack at 46,000 of 57,000 wall points, and the thinner
layers took the strain out of the stilt fillets (no failed face pyramids).

On the sphere at Re = 100 one pass (141k to 254k cells) brought the
recirculation length from 25% short to 6% short and the drag onto the
literature value; a second (513k) to 4%. What is left is likely next to the
wall, which this does not refine (layers and transition keep their size).

**8. Write** (`foam`). An OpenFOAM polyMesh in ascii, with minimal
`system/` files so that `checkMesh` and ParaView work straight away.

## Parts, patches and partial layers

Every `solid` in an ascii STL file is a *part*, and every part becomes a
patch of the mesh. The remesher keeps part borders as sharp edges. It hands
each output triangle the part of its patch (the triangles between sharp
edges) by majority vote, rather than trusting the nearest input triangle
alone: in a narrow corner, like where a wing's leading edge meets a floor,
a sliver's centroid can be closer to the wrong part.

Layers grow only on the parts you choose. Where a layered part meets an
unlayered one, say a wing standing on a symmetry plane, the columns along
the border slide along the unlayered surface instead of growing along their
own normal. The unlayered triangles next to them then start at the top of
those columns, which leaves some of them squashed or folded, so the
unlayered mesh around the border is pushed back like a rubber sheet (the
displacement of the nearest column, fading out) and smoothed. SALOME calls
this shrinking. Where that leaves folds, the pieces with them are laid out
afresh: every vertex at the mean of its neighbours, the column tops held,
in one linear solve. That is Tutte's embedding, which has no folds on a
flat part whose held outline is convex: an inlet of a duct whose whole
border carries columns, say, shrunk to a rounded quadrilateral. What is
still folded after that gets a local search, which never puts a vertex on
top of another: a fold traded for two points at one place stops the gap
fill.

In the dual, unlayered walls bound the gap directly: the polyhedra there
have faces on the wall patch. Columns on the border have open cross
sections that run through their wall vertex, plus a face on the unlayered
part.

## Internal flow

With a point inside the surface given, the fluid is the inside: the wall
normals are flipped so layers grow inwards, the octree domain fits the
surface snugly, and the hex core, which is now enclosed by the gap, gets
hole points for the tet fill.

## Decisions, and why

**Hexes are never moved onto the wall.** snappyHexMesh snaps hex vertices
to the surface and pays for it in cell quality right where it matters.
Here the core is carved back and the layers and polyhedra fill the space.

**The core is carved by distance, not just where the surface cuts it.**
Removing only the cells the wall passes through leaves a gap of about one
cell, too narrow for a layer stack. The core keeps a distance of stack
height plus one wall cell, and also one wall cell from the layer top
itself, because at convex corners the stretched layers reach further out
than the stack height.

**Most sizes are derived, not asked for.** The only number without a
default is the first layer height, because only the user knows what y+ they
need. From it, the layer count and the growth rate follow the top layer
height, then the size of the first core cell (twice the top layer, rounded
to an octree level), the wall triangle size and the carving distance. The
derived values are printed so you can see them, but you do not have to
pick them. The knobs that rarely need touching live in `settings::Advanced`.
When the first layer height is not given either, it is chosen the other way
round: a cell size from about 1/250 of the body (or from `max_cell_size`,
when that is smaller), rounded to its octree level, and then the first layer
so that the top layer is exactly half that cell. A given first layer height
is kept as it is; if `max_cell_size` makes the cells at the wall smaller
than its top layer, the plan warns.

**Quality is measured the way the solver will see it.** Non-orthogonality
and skewness decide whether a case runs, so every stage reports them, using
OpenFOAM's own definitions of face centres, cell centres and skewness.
Two numbers have a floor we accept: a 2:1 hex step has about 25° of
non-orthogonality whatever you do, as in snappyHexMesh.

**Flood fill rather than ray casting for inside and outside.** Ray parity
is meaningless on open or leaky surfaces. The flood fill is consistent with
the cells it classifies by construction. (A ray-vote oracle still exists, as
a cross-check.)

**Octree keys carry the level.** An earlier version interleaved the
coordinates at each cell's own level. That is ambiguous: two different cells
on different levels can end up with the same key.

**The same input gives the same mesh.** Rust's standard hash maps seed
their hasher randomly per process, and iterating over one visits entries in
a different order each time. Several decisions in the remesher and the dual
depend on that order, so the crate uses hash maps with a fixed hasher
throughout, and a test checks that remeshing twice gives identical results.

**The quality pass may not tangle the mesh.** Each point may move at most
half its shortest edge from where it started, and moves are checked with a
face-tet test: every triangle of the fan around a face centre must face
away from the owner's centre and towards the neighbour's. Without these,
points walked step by step through the wall of the box around the wing,
each step looking fine by angles alone.

## Things we tried and dropped

These are worth writing down, because each of them looked like the obvious
choice at the time.

- *One dual cell per gap node, no matter what.* About 5000 faces on the
  sphere failed the face-pyramid test, all next to hex edges that stick out
  into the gap.
- *Splitting dual cells at every sharp edge of the gap, concave ones too.*
  A cell sitting in a notch is already fine; splitting it only makes two
  thin wedges with bad non-orthogonality.
- *Choosing a cell's side by geometry alone, tet by tet.* Leaves cells in
  several pieces that touch themselves along an edge.
- *Handing the corners at hex nodes to cells further out in the gap.*
  Valid, but the cells come out jagged: 33,000 bad faces instead of 26.
- *A single folded layer column at a sharp wall edge.* The wall is exact,
  but the thin folded cell is L-shaped and fails the pyramid test.
- *Layers on every wall of a box around a model.* The layers of two walls
  meeting at the box's inside edges and corners run into each other, and
  no amount of compression makes those cells good. Box walls get no layers
  now.
- *Treating a column folded round a concave sharp edge as one cell.* A
  thin folded slab is L-shaped whichever way it bends: 3000 bad faces.
- *Stricter TetGen settings to fix bad polyhedra.* Changes almost nothing.
  A wider gap does help, and two wall cells of room instead of one is the
  default now (see below); three is no better than two.
- *A row of cells on the hex staircase, with a smoothed outer surface.*
  Each hex face extruded by most of a cell, the outer surface moved onto a
  smooth level surface at a fixed distance from the layer top, and the
  fill and dual built against that. It does what it promises on the
  surface (out of 50,000 edges, 33,000 bent by more than 45 degrees
  before, 58 after) and removes almost all split cells. But the mesh got
  much worse: on the sphere, 136 degrees non-orthogonality and 86 failed
  pyramids against 53 degrees and none. The reason is TetGen. Seen from the
  gap, a smooth surface around it is slightly concave at every edge, and
  with the boundary held fixed TetGen fills each of those shallow dents
  with a flat tet whose corners all lie on the surface: 1488 tets below 10
  degrees instead of 445. The flat terraces of the staircase, ugly as they
  look, mesh far better. Worth another look once we have our own tet
  mesher, which could put points on that surface.
- *One polyhedron per hex face (branch `wip/conformal-hex-faces`).* The
  look of a commercial poly-hexcore mesh: every hex face on the staircase
  shared whole with exactly one polyhedron. Built with one extra fill
  point half a cell in front of each hex face; its dual cell plus the
  corner pieces of the face's four nodes make the cell on that face, and
  faces between the same two cells are merged into one. The hex side
  comes out perfectly clean, but the faces between neighbouring hex-face
  cells are stitched from pieces of whatever tets TetGen put there and
  end up warped: on the car 79 degrees and 6000 faces OpenFOAM cannot cut
  into tets, against 60 degrees and 176, and thirteen minutes of quality
  pass. Flattening those faces by moving their points towards their
  planes pulls cells apart. It probably needs a regular layer of tets of
  our own on the staircase, which is easier once we have our own tet
  mesher.
- *A skin of our own on the staircase (branch `conformal-staircase`).*
  The second try at one polyhedron per hex face, this time without
  leaving anything near the staircase to TetGen. An offset surface a
  quarter cell in front of the staircase, with nodes over every face
  centre and vertex (and convex edge, or the surface cuts across the
  corner of the hex there), each pushed out along the direction its faces
  see best; TetGen fills only from there outwards, and below it every
  node's cell reaches down to its face, vertex or edge. On a flat stretch
  the faces between neighbouring hex-face cells are exact planes through
  the hex edge. It works, but the small cells at every staircase vertex
  and convex edge are worse than what they replace: on the car 550 failed
  face pyramids before the quality pass against 1, 32k more cells, and a
  quality pass that does not finish in 25 minutes. Sharing the vertex and
  edge nodes out between the face cells instead brings the stitched faces
  back, one level up. Worth another look with our own tet mesher.
- *One polyhedron per hex face, from corner regions (2026-11-27, with our
  own tet mesher).* The corner regions at a hex face's nodes all go to
  one cell per hex face (the face whose centre is nearest the tet). The
  hex side becomes what it should: on the car the faces between hexes
  and polyhedra 10.6 degrees on average and none over 40, against 14.6
  and 3522 (before the quality pass). But the cell's faces towards the
  next cells are still pieces of the dual faces of edges from the hex
  corners, while its centre now sits over the face centre: 63,602 faces
  between polyhedra over 40 degrees against 412, 25,546 failed pyramids.
  The misalignment only moves one row up, as with the two branches
  above. Hexes are centred on faces, the fill's cells on nodes; what
  sits between them must change from one to the other. The way that
  should work: a skin of our own with nodes only over hex face centres
  (an offset surface we triangulate ourselves), one skin cell per hex
  face reaching from the face up to its node's dual polygon, and the
  fill starting from that surface, so the chain hex, skin cell, fill
  cell is aligned all the way, as at the layer top (faces between layers
  and polyhedra: 4 degrees on average on the car).
- *Pure minimax optimisation.* It does lower the worst face, but it lets
  everything else drift up towards it; the mean non-orthogonality got worse.

## Where things stand

All reference geometries pass `checkMesh` with its standard checks:

| geometry | cells | max non-orthogonality | max skewness | checkMesh |
|---|---|---|---|---|
| sphere | 210k | 50° | 3.0 | OK |
| blob | 235k | 52° | 2.6 | OK |
| simpleCar | 168k | 52° | 1.9 | OK |
| cone | 182k | 51° | 2.5 | OK |
| ONERA M6 in a box | 366k | 85° | 3.0 | OK |

With `-allGeometry`, `checkMesh` also reports a few hundred faces it cannot
cut into tets (under 0.1% of all faces), mostly pieces of hex faces where a
polyhedron wraps round a hex edge and layer cells at the corners of fans,
and concave cells, which every
polyhedral mesh has since its faces are not quite flat. The whole run takes
20 seconds to two minutes.

Until the dual dropped its kink points (the centroids of interior tet
faces), over 10% of the faces could not be cut into tets, and ParaView,
which cuts cells up the same way, drew those cells with holes in them.

The ONERA M6 wing in a box (layers on the wing only) got there in two
steps. Its rounded tip has a radius close to the wall cell size; the
remesher cut across it in a zig-zag and the layers folded, until edges got
shorter in tight bends. Its trailing edge is a 12° wedge; with one column
per vertex the layer cells there were sheared flat (102° non-orthogonality,
17 inverted face pyramids), until the columns fanned round it. The last
step was the tip itself: with edges no shorter than a quarter cell its
rounded cap, about 0.005 across, was still cut into triangles bent by more
than 45°, and the fans treated it as a tangle of sharp edges. An eighth of
a cell keeps it round. The worst faces left (79°, 85° since edges from 20° on are kept sharp) are polyhedra near the
leading edge at the tip.

## Known limitations

- **Closed surfaces only.** An open model on a symmetry plane has to be
  stitched into a box first, as `examples/wing_in_box.rs` does for the
  ONERA M6 wing.
- **Patch types are guessed.** Parts with layers become `wall`, the others
  `patch`.
- **Polyhedra wrapping round hex edges.** Where the dual merges two sector
  cells at a pinch, the merged cell touches both faces at a hex edge, and
  its face there cannot be cut into tets. Most of the faces checkMesh still
  flags are of this kind.
- **Cells at corners where three fans meet are bent** (the boxy corners of
  the car); their faces are most of the layer faces checkMesh
  `-allGeometry` still flags.
- **Sizing is per kind of wall, not per part.** Walls without layers can
  be made coarser by whole octree levels (`advanced.bare_coarsening`); the
  wall remesher then grades from the body's size to theirs. A coarse wall
  stays fine wherever a wall with layers is closer than the keep-out
  distance, whether the two touch (sliding layer columns need the room) or
  only face each other: under the Ahmed body, 3.5 cm above the floor, 7 mm
  cells on the body otherwise meet floor cells hundreds of times their
  volume. Off by default: in the tight ONERA box it costs quality next to
  the wing (112 against 79 degrees). Wind tunnels round a car need it.
- **The polyhedra against the hex core are cut round hex corners.** A
  transition cell next to the core belongs to a corner of the hex face,
  so the line from the hex's centre to its centre runs towards the
  corner: the faces between hexes and polyhedra are the worst there are
  (the car: 14 degrees on average, against 8 between polyhedra and 3
  between hexes). Cells straight across each hex face (points mirrored
  across it) should fix that.
- **Layers get thinner, never fewer.** Where compression makes cells very
  flat, dropping layers locally would be better.
- **The wall is never coarser than the wall cell.** Edges get shorter in
  tight bends but never longer on flat regions, which would save a lot of
  cells on large models.
- **Serial.** The data structures are flat arrays and Morton keys, so they
  are meant to split well, but nothing runs in parallel yet.
- **The domain is a cube around the body.** A long external-flow box would
  want a forest of octrees on a coarse block grid.

## Roadmap

1. Better polyhedra against the hex staircase. A smoothed row of cells on
   it did not work with TetGen (see "Things we tried and dropped"); the
   next idea is to let the dual merge the thin split cells at protruding
   hex edges with their neighbours before the quality pass.
2. A faster quality pass.
3. Better polyhedra against the hex core: cells straight across the hex
   faces.
4. Sizing per part and per region (a wake box), so far-field walls stay
   coarse without hurting the body, and so a wake can be refined.
5. Layer termination where compression is not enough.
6. Coarser wall triangles on flat regions.
7. Parallel octree and dual.

## References

- M. Botsch, L. Kobbelt, *A remeshing approach to multiresolution
  modeling*, 2004. The wall remesher.
- R. Aubry, R. Löhner, *On the 'most normal' normal*, 2008. Layer normals.
- T. Akenine-Möller, *Fast 3D triangle-box overlap testing*, 2001.
- H. Si, *TetGen, a Delaunay-based quality tetrahedral mesh generator*,
  ACM TOMS, 2015.
- engrid and SALOME (SMESH viscous layers): the references for how layers
  should behave when they do not fit.
