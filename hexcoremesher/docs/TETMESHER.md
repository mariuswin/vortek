# Our own tet mesher

The gap between the layer top and the hex core is filled with tets whose
dual becomes the transition polyhedra. TetGen does this today
(`src/tetfill.rs`), called as an external program. This is the plan, and
the state, of the mesher that replaces it (`src/tet/`).

## Why our own

- **What matters is the dual, not the tets.** TetGen optimises the tets
  (radius-edge ratio, dihedral angles); OpenFOAM sees the polyhedra built
  from them. A fill aimed at the dual (well-centred tets, no slivers, sizes
  graded from the layer top to the hex size) can do better on
  non-orthogonality and on the volume jumps between transition cells
  (HANDOFF.md).
- **Points on the boundary where they help.** TetGen with `-Y` adds none,
  which is what sank the smooth offset surface and the skin on the
  staircase (DESIGN.md, "tried and dropped").
- **Repair instead of failure.** Refinement from a solution sometimes gives
  a gap boundary that crosses itself slightly; TetGen stops ("the input
  surface mesh contains self-intersections"). We know which point belongs
  to the core and which to the layers, and can mend such places.
- **In the process, deterministic, no files, no external program**, and
  no AGPL.

## The job

In: `tetfill::GapBoundary`, points with their source (core or layer),
facets (polygons: the gap faces of the core, with hanging nodes on their
edges; the layer-top triangles; triangles of walls without layers), and
hole points (inside each piece of core, inside each body).

Out: `tetfill::TetFill`, tets that fill the region between the facets and
outside the holes, every facet tiled exactly by tet faces, no point added
on a facet (as TetGen's `-Y`), positively oriented, the boundary points
first in their order, then the points added inside (`Source::Steiner`).
The same quality as TetGen's `-q1.3/10` at least: radius-edge ratio 1.3,
dihedral angles 10 degrees.

## State

Our tet mesher fills the gap by default since 2026-11-27; `--tet
tetgen` (or `HCM_TET=tetgen`, `Advanced::tet_mesher`) runs TetGen
instead, for comparison. Against TetGen's fill through the whole
pipeline (five reference cases, the Ahmed body refined by 1.8 and 2.5):
the same max non-orthogonality everywhere (within 0.1 degree), no failed
face pyramids where TetGen's leaves 4 and 1 on the refined Ahmed body, a
lower mean, fewer volume ratios below 0.1 and fewer cells not
decomposable everywhere; TetGen's keeps the better max skewness on the
blob and the better worst volume ratio on the blob and the cone. About
as fast.

Better polyhedra from our own tets, the first half: the dual's tet
points sit at (clipped) circumcentres instead of centroids
(`dual::VORONOI_INTERIOR`), so the faces between transition cells stand
nearly square on the edges, as in a Voronoi diagram. The whole-mesh mean
non-orthogonality fell by a fifth to a third on every reference case,
the maxima stayed. Next, the second half: cells straight across the hex
faces, where most of what is left is (the car: faces between hexes and
polyhedra 14 degrees on average, between polyhedra 8).

What each stage does, in the order `tet::fill` runs them:

- `delaunay`: Bowyer-Watson, exact predicates with symbolic perturbation.
- `recover`: missing edges as stars from an end; what is still missing as
  patches of triangles joined by missing edges, the hole round a patch
  cut in two by it and each side filled as a star from a corner or an
  added point, the hole growing where no point sees a side whole.
- `recover::inside`: flood from the far points and the hole points.
- `refine`: circumcentres of bad tets (radius-edge 1.3, dihedral 10),
  cavities stopping at the boundary, none beyond it or in a boundary
  face's diametral sphere.
- `smooth`: optimal Delaunay smoothing of the added points and Lawson
  flips back to Delaunay, eight rounds: the median dual's faces stand
  square on the edges (on the car 8.5 degrees mean tilt between added
  points, against 14.5 before and 9.8 for TetGen's mesh).
- `improve`: edge removal (best triangulation of the ring), 2-3 flips and
  smoothing for the last slivers; then flips round boundary edges whose
  dual face leans more than 45 degrees (`straighten_runs`).

## Stages (the plan as it was)


1. **Predicates** (`tet/predicates.rs`, done). Orientation and in-sphere
   by Shewchuk's exact adaptive arithmetic (the `robust` crate), and the
   in-sphere test with ties broken by symbolic perturbation (Edelsbrunner
   and Muecke; in the form of Devillers and Teillaud): the octree's points
   are coplanar and cospherical everywhere, and every answer must come
   from one consistent point set in general position.
2. **Delaunay** (`tet/delaunay.rs`, done). Bowyer-Watson insertion with a
   walking point location, a biased randomised insertion order along a
   Morton curve, four far points removed at the end. 300k points, 2
   million tets in about 5 seconds; a regular grid comes out as a valid
   mesh without flat tets.
3. **Boundary recovery** (next). The Delaunay mesh of the boundary points
   contains most facets but not all: in a gap two cells thick, a layer-top
   edge often has a core point in its diametral sphere. For every facet:
   check whether tet faces already tile it (the tet faces with all three
   corners among the facet's points cover its area exactly); else recover
   its edges and faces by flips (2-3, 3-2, 4-4 and edge removal), and
   where flips cannot, take out the tets that cross it, split the hole by
   the facet, and fill each half again, with points added inside the hole
   where needed (as TetGen does; Shewchuk 2002, Si and Gaertner 2005, Si
   2015). From then on every operation respects the recovered facets.
4. **Outside and holes.** Flood the tets from the far points and from the
   tet holding each hole point, never crossing a facet; what is reached is
   removed.
5. **Quality.** Points added inside at the circumcentres of bad tets
   (constrained Delaunay insertion: the cavity stops at facets), none that
   would land on or too near a facet; slivers removed by moving or adding
   points; then aimed at the dual: well-centred tets, sizes graded from
   the layer top to the hexes.
6. **Into the pipeline.** `tetfill` gets a choice of mesher, TetGen or
   ours. Both run on the five reference cases and the stress set, compared
   by checkMesh's numbers; ours becomes the default when it is at least as
   good everywhere. Then the dropped ideas that waited for it: points on
   an offset surface, a regular skin on the staircase.
