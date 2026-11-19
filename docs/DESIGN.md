# Hexcore Mesher — Design Notes

Working design document. This is a planning file; code comments will refer
back to it when a decision is not obvious from the code itself.

## Goal

A hexahedral-dominant volume mesher in the spirit of Ansys Fluent's
poly-hexcore (mosaic). Cartesian octree core, poly-prism boundary layers on
walls, and a conformal polyhedral transition between the two. Where mosaic
behaviour is unclear we copy engrid / Fluent's older public tet-to-poly
approach instead of inventing our own thing.

Rust, serial first, but every data structure should be easy to parallelize
later (flat vectors, Morton keys, no pointers between cells).

## The target look, and what we actually know about it

Mosaic's algorithm is not published. What is visible in poly-hexcore
meshes and the public material:

- the core is octree hexes with 2:1 steps,
- wall faces are polygons (mostly hexagons), and the layer cells are
  poly-prisms, i.e. polygonal columns extruded from the wall,
- the transition between layer top and hex core is general polyhedra; no
  tets or pyramids survive,
- all interfaces are conformal; hanging nodes are absorbed by polyhedra.

So the honeycomb look comes from the polygonal wall mesh, not from
transition cells between triangular prism columns (an earlier version of
this file said the latter).

Our reconstruction: Fluent has built polyhedral meshes as the dual of a
tet mesh for a long time, and poly-hexcore reads like that plus a hex core.
That is the plan below.

## References we lean on

- Fluent poly conversion — dual of tets, the basis of our transition
- engrid       — layer front, local layer termination, collision handling
- SALOME SMESH viscous layers — second reference for layer normals and
                 shrinking; when in doubt on layers, follow engrid/SALOME
                 and pick the most robust variant
- snappyHexMesh— octree domain, refinement levels, locationInMesh flood
                 fill; what NOT to do (we do not morph hexes onto the surface)
- cfMesh       — quality thinking
- Star-CCM+ trimmer — the fallback look if the tet/dual route fails
  (refine octree in the gap, cut it with the layer top)

## Pipeline

1. Read geometry (STL first, later CGNS/STEP) and heal it.
2. Feature extraction: sharp edges, corners, surface patches.
3. Surface remesh to a triangle mesh following a size field (curvature,
   proximity, features). This mesh decides the quality of everything
   downstream, so it is a real stage, not a preprocessing detail.
4. Prism layers grown from the triangles:
   - smoothed node normals
   - geometric extrusion, per-layer collision checks
   - local termination where fronts collide
5. Octree build, refinement from surface proximity and layer-top size, so
   the jump from the last layer to the first core cell is controlled.
6. 2:1 balance between neighbouring leaves (faces, edges and corners).
7. Inside/outside by flood fill over the octree from a material point,
   across faces of leaves the surface does not cut.
8. Delete core leaves within `T_layers + c * h_local` of the surface (signed
   distance through the BVH). What remains is the hex core; its outer
   boundary is a staircase of quads with hanging nodes.
9. Tet-fill the gap. Boundary: layer-top triangles plus the core staircase
   quads, each split into two triangles. Both boundaries stay fixed.
10. Dual conversion of everything that is not core:
    - tet region: one polyhedron per tet node,
    - layers: dual of the wall triangle mesh (one polygon per wall node),
      extruded along the same normals and layer heights -> poly-prisms,
    - core interface: core quads are kept as faces of the adjacent dual
      cells, the split diagonals vanish, hanging nodes become polygon
      vertices,
    - feature edges and corners stay primal so they are not rounded off.
11. Quality pass: merge tiny faces, collapse short edges, smooth dual
    vertices with the core fixed.
12. Write OpenFOAM polyMesh.

## Decided

- Rust.
- Poly-hexcore: octree hex core, poly-prism layers, polyhedral transition
  built as the dual of a tet fill. Templates are at most a later fast path,
  not the mechanism; cut cells are out.
- Layers are grown on triangles and dualised afterwards. No
  triangle-split-to-quads.
- Body-fitted conformal. We never move hex vertices onto the surface.
- The gap is made wide enough for the layers by deleting core cells by
  distance, not only intersected ones. If the gap is still too thin
  locally, the local layer count is reduced. The core does not move.
- Inside/outside by octree flood fill from a material point. The ray
  oracle stays as a debugging/cross-check tool only; ray parity is
  meaningless on open surfaces, and most of our test geometry is open.
- Octree keys: Morton code of the cell anchor at full resolution plus the
  level. Coordinates at the cell's own level are ambiguous across levels.
- polyMesh is the output format and doubles as a topology test: mesh must
  stay 1- or 2-manifold, faces sorted internal-first then per patch,
  owner < neighbour.
- Serial first, parallel-friendly everywhere.
- Licence: MIT/Apache. That rules out linking TetGen (AGPL). External tools
  are fine as a temporary pipeline step only.

## Quality goals (user, 2026-11-19)

Solver stability first: keep non-orthogonality (angle between face normal
and the line joining the two cell centres) and skewness (how far that line
misses the face centre) small everywhere, and judge every stage by them,
not only by validity. Where the freedom is:

- 2:1 hex steps: faces stay axis-aligned as in snappyHexMesh; about 25 deg
  non-orthogonality is the geometric floor there.
- Transition polyhedra and the interfaces to layers and core: the dual
  points (tet and face centroids) are free and get moved by an
  optimisation pass (M9) that minimises the worst non-orthogonality and
  skewness while keeping every cell valid.
- Layer columns: normals and smoothing decide it (M4, M8).

## Settings

As few inputs as possible, sane defaults, everything derivable derived
(`src/settings.rs`). User-facing: first layer height (no default), layer
count (5), growth (1.2), max cell size (domain/16). Hidden in `Advanced`:
transition ratio (top layer / first core cell, 0.5), buffer layers (cells
per size before the core coarsens, 2, like Fluent hexcore), peel layers
(extra wall cells between stack and core, 1), balance kind (full).

Size chain: first height, count, growth -> top layer and stack height;
top layer / transition ratio -> wall cell, rounded to the nearest octree
level; stack + peel * wall cell -> keep-out. Derived values are printed,
not asked for.

Closed surfaces only for now; symmetry planes and open geometry after M6.

## Open / next questions

- Tet mesher: our own constrained Delaunay + boundary recovery long term;
  fTetWild (MPL) or TetGen as an external step to prove the pipeline first.
- Dual conversion at feature edges and at the core interface: the fiddly
  part, needs its own design note before M7.
- Single cubic root vs. a forest of octrees on a background block grid for
  long external-flow domains.
- Collision handling details: Garimella & Shephard 2000 plus engrid's
  front logic is the intended reading before that milestone.
- No Fluent access, so "looks like mosaic" is judged from published
  images; quality metrics against cfMesh/snappy are the measurable part.

## Progress

- STL reader done (ascii + binary, gzip), tested against the tutorial
  geometries in tests/reference/geometries/.
- Triangle BVH and ray-vote inside/outside oracle done (oracle to be
  demoted to a cross-check, see Decided).
- Octree with anchor+level keys, face neighbours, 2:1 balance (face or
  full 26-neighbour) done.
- Exact triangle/box test (SAT) behind the BVH box queries.
- `classify`: sizing by distance band, cut marking, flood fill from a
  material point with leak check, distance-based gap carving.
- `debug`: VTK output and PNG slices; `examples/core_carve.rs` runs the
  chain on a reference geometry. Sphere, blob, simpleCar carve cleanly;
  cyclone and wigley leak as expected (open surfaces).
- Settings/sizing chain with buffer and peel layers.
- Hex core to polyMesh (`polymesh::core_mesh`): faces at the smaller
  cell's size, hanging nodes inserted on face edges, patches `domain` and
  `gap`. ASCII polyMesh writer (`foam`).
- M2.5 validator (`check`): layout, face validity, closed cells, edge
  orientation, positive volume, manifold boundary. Sphere, blob, cone,
  simpleCar cores pass it, and OpenFOAM v2606 checkMesh says "Mesh OK"
  for the sphere core (max non-orthogonality 25 deg at 2:1 faces).
- Solid leaves merged back into parents after the flood fill, within the
  2:1 rule (sphere: 63k -> 15k solid leaves).
- Decided 2026-11-19: surface remesher (isotropic, Botsch & Kobbelt, with
  basic feature-edge preservation) moves ahead of M4. The STL triangles
  are far coarser than the derived wall cell (sphere: 0.1 vs 0.016).
- Surface remesher (`remesh`): weld, orientation fix (`heal`), sharp edges
  by dihedral angle (45 deg), corners at feature kinks and cone tips
  (angle deficit > 1 rad), isotropic split/collapse/flip/smooth with
  projection onto the input. Target edge = wall cell (`surface_ratio`,
  hidden, 1.0). Sphere/cone/blob/simpleCar: 97-99% of edges within
  [0.8, 1.33] of the target, min angles 19-29 deg, 1.5-2.5 s each.
- The core pipeline example now runs on the remeshed surface.
- M4 prism layers (`layers`): most-normal vertex normals (Aubry & Löhner),
  constrained Laplacian smoothing (keeps >= 0.9 of the visibility),
  thickness correction capped at 2x, six-corner-tet prism check. Sphere:
  139k prisms, 0 bad, checkMesh OK. simpleCar: 93.5k prisms, 0 bad, min
  visibility 0.45 at box corners, stretch cap active there.
- `debug::slice_meshes_png` cuts any set of polyMeshes; core and layers
  are drawn together to judge the gap the transition has to fill.
- Open: how strongly to smooth normals near sharp edges (columns lean up
  to ~25 deg next to the car's edges). User is happy with it for now.
- Carving also keeps core cells `peel * wall cell` off the layer top
  (stretched convex corners reach past the stack height).
- M5 tet fill (`tetfill`): external TetGen `-pYMq1.3/10`, boundary = core
  `gap` faces + layer top, one hole per wall piece. Sphere, blob, cone,
  simpleCar: all meshes valid, volumes of core + layers + tets + body add
  up to the domain to 1e-13 or better, interface areas match exactly.
  Slivers on the fixed boundary remain (car worst 0.3 deg, a few dozen
  below 3 deg); our own mesher needs sliver removal.
- Known layer failure: cone apex (26 deg half angle), 4 twisted prisms in
  the top layer. Needs local termination (M8).
- `examples/pipeline.rs` runs everything; output in target/debug-out/<name>/.
- M6 dual conversion + assembly (`dual`): one polyMesh with core hexes,
  poly-prism layer columns (median-dual polygons of the wall, lifted) and
  median-dual transition cells. Decision A (2026-11-19): core faces on the
  gap are split into dual pieces; edge midpoints go into neighbouring core
  faces like hanging nodes.
  Transition cells are built from corner regions (barycentric pieces of
  tets). Boundary nodes on reflex edges of the gap boundary (where the fill
  wraps round a protruding hex edge) get one cell per sector, else the
  cell is L-shaped and fails checkMesh's face-pyramid test (plain dual:
  5123 bad faces on the sphere). Sectors are grown from their boundary
  triangles, then an alignment pass lines up the sector boundaries of
  neighbouring nodes. Tried and dropped: splitting at concave edges too
  (thin wedges), a purely geometric per-tet rule (sectors in pieces),
  giving core corners to gap-side cells (jagged cells, 33k bad faces).
  Result: all four closed geometries valid; checkMesh fails only on a few
  dozen faces of ~0.9M (sphere 29 bad pyramids, 6 faces > 90 deg
  non-orthogonal; car 8 and 3), all small faces between sector cells.
- Quality report now includes OpenFOAM skewness (matches checkMesh).
- M7 sharp wall edges: wall vertices on >= 2 sharp edges (> 45 deg) get one
  poly-prism column per sector; cross-sections run through the vertex, side
  faces across the edge split per side, separator faces up along the edge.
  One folded column per vertex was tried first: wall exact, but the folded
  thin cells are L-shaped (1.7k bad pyramids on the car). Car: 681 split
  wall vertices, wall points exactly on the wall, 8 bad faces as before.
- M8 v1, local compression (SALOME-style: thinner, not fewer layers):
  thickness factor per vertex from a ray along the normal (stack fills at
  most 45% of the free distance), gradient-limited (0.15 per edge), and
  lowered at the vertices of invalid prisms until all are valid. Cone apex:
  18 vertices at 0.7, 0 bad prisms. Narrow-gap test: two cubes 0.05 apart
  keep their stacks apart. Rare pinched sector pairs in the dual are
  merged (cone: 1). Layer *count* reduction is left for when compression
  makes cells too flat.
- M9 quality pass (`optimize`): moves only the dual's interior transition
  points. Scores are checkMesh's (OpenFOAM face/cell centres,
  non-orthogonality, skewness, face pyramids). Phase 1 minimises an energy
  sum m^2 + (m-35)^4 (worst faces dominate, bulk stays put); phase 2 is
  minimax on what is left; faces whose pyramid test still fails merge their
  two transition cells, then it runs again. Faces may not shrink below 5%
  of their area. Tried and dropped: pure minimax (bulk drifts up, mean
  non-ortho 11.7 -> 14.7) and minimax with a sum-of-squares tie-break
  (a pyramid penalty in the sum lets everything else get worse).
  checkMesh "Mesh OK" for the assembled sphere (max non-ortho 50.0, skew
  2.37), blob (50.0, 2.30) and simpleCar (60.5, 2.57); cone: 63.5 and 5
  faces with skewness > 4 near the apex. 2-13 s per geometry.
  Threshold 40 instead of 50: sphere 45.0 / mean 10.8, but 13x slower;
  incremental candidate tracking would make that affordable.
- Next: speed up the quality pass; then our own tet mesher (licence) and
  ONERA M6.

## Milestones

- M1  STL reader, AABB tree, inside/outside              (done)
- M2  octree build + 2:1 balance, core hexes of a box     (done)
- M2.5 topology validator and quality metrics, gated into every later stage
      (validator done, quality metrics with the first non-hex cells)
- M3  flood fill + distance-based core deletion on the sphere (done)
- M3.5 isotropic surface remesh to the wall cell size, sharp edges kept (done)
- M4  prism layers on the sphere (no collision handling)   (done)
- M5  gap tet fill via an external tet mesher               (done)
- M6  dual conversion + polyMesh writer: first end-to-end poly-hexcore (done,
      a few dozen bad faces left)
      sphere
- M7  feature edges/corners in the dual (done), curvature-adaptive remesh
- M8  collision handling and local layer termination (v1: compression, done)
- M9  own tet mesher, smoothing, quality optimisation (v1 done), ONERA M6 wing
- M10 parallel pass

## Reference cases

Same three to five geometries meshed with cfMesh, snappy and engrid, their
quality metrics stored under tests/reference/ so "good" is testable.

Planned set: unit box, sphere, 90 deg L-bracket, cylinder, ONERA M6 wing.
