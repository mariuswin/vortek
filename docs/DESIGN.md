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
onto the input). Edges sharper than 45° are kept as features, and so are
corners: vertices where a feature line kinks, and tips like the apex of a
cone, where no single edge is sharp but the angles around the vertex fall
well short of 360°.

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
ones.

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
kept exactly as they are, because the polyhedra will share them. For now
this step calls TetGen as an external program (see *Licence* below).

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

**7. Optimise** (`optimize`). The points the dual created inside the
transition can move freely without touching any boundary. The optimiser
moves them to lower non-orthogonality and skewness, measured exactly the
way OpenFOAM's `checkMesh` measures them. It first minimises an energy that
weighs bad faces heavily, then works directly on the worst faces that are
left. If a face still fails the face-pyramid test after that, the two
transition cells on either side of it are merged.

**8. Write** (`foam`). An OpenFOAM polyMesh in ascii, with minimal
`system/` files so that `checkMesh` and ParaView work straight away.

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
- *Pure minimax optimisation.* It does lower the worst face, but it lets
  everything else drift up towards it; the mean non-orthogonality got worse.

## Where things stand

On the closed reference geometries the whole pipeline takes 10 to 30
seconds, and the result passes `checkMesh`:

| geometry | cells | max non-orthogonality | max skewness | checkMesh |
|---|---|---|---|---|
| sphere | 199k | 50° | 2.4 | OK |
| blob | 223k | 50° | 2.3 | OK |
| simpleCar | 150k | 61° | 2.6 | OK |
| cone | 166k | 64° | 5.4 | five skewed faces at the apex |

The 50° on the sphere and blob is simply where the optimiser stops looking;
with a threshold of 40° the sphere goes down to 45°, at about ten times the
run time.

## Known limitations

- **Closed surfaces only.** Symmetry planes, open walls and internal flow
  are not supported yet. That rules out the ONERA M6 wing in the reference
  set for now, since it sits on a symmetry plane.
- **TetGen is an external dependency.** It is AGPL, so it is called as a
  separate program and never linked. Our own constrained tet mesher is the
  biggest item on the list.
- **Layers get thinner, never fewer.** Where compression makes cells very
  flat, dropping layers locally would be better.
- **The wall is remeshed with one edge length.** Curvature-adaptive sizing
  would save a lot of cells on large models.
- **Serial.** The data structures are flat arrays and Morton keys, so they
  are meant to split well, but nothing runs in parallel yet.
- **The domain is a cube around the body.** A long external-flow box would
  want a forest of octrees on a coarse block grid.

## Roadmap

1. Faster optimisation, so the 40° threshold can be the default.
2. Symmetry planes, then the ONERA M6 wing end to end.
3. Our own constrained tet mesher, with sliver removal, to replace TetGen.
4. Layer termination where compression is not enough.
5. Curvature-adaptive wall sizing.
6. Parallel octree and dual.

## References

- M. Botsch, L. Kobbelt, *A remeshing approach to multiresolution
  modeling*, 2004. The wall remesher.
- R. Aubry, R. Löhner, *On the 'most normal' normal*, 2008. Layer normals.
- T. Akenine-Möller, *Fast 3D triangle-box overlap testing*, 2001.
- H. Si, *TetGen, a Delaunay-based quality tetrahedral mesh generator*,
  ACM TOMS, 2015.
- engrid and SALOME (SMESH viscous layers): the references for how layers
  should behave when they do not fit.
