# Hexcore Mesher — Design Notes

Working design document. This is a planning file; code comments will refer
back to it when a decision is not obvious from the code itself.

## Goal

A hexahedral-dominant volume mesher in the spirit of Ansys Fluent's
hexcore/mosaic. Cartesian octree core, polyhedral transition band, and
body-fitted prism-stack boundary layers on walls. Where mosaic behaviour is
unclear we copy engrid instead of inventing our own thing.

Rust, serial first, but every data structure should be easy to parallelize
later (flat vectors, Morton keys, no pointers between cells).

## References we lean on

- cfMesh       — cut-cell templates, quality thinking
- snappyHexMesh— octree domain, refinement levels, what NOT to do
                 (we do not morph hexes onto the surface)
- engrid       — layer-front trimming, local layer termination, gap fill
- Ansys mosaic — the target look: hexes in the layers where possible,
                 polyhedra only as transition

## Pipeline

1. Read geometry (STL first, later CGNS/STEP) and heal it.
2. Feature extraction: sharp edges, corners, surface patches.
3. Octree build, refinement from surface proximity, curvature, features.
4. 2:1 balance between neighbouring leaves.
5. Inside/outside classification (Delaunay test, cfMesh style).
6. Delete intersected leaves; this opens the "gap region" between the
   surface and the hex core.
7. Boundary layers, built inside the gap only:
   - quad base on the wall (start with triangle-split-to-quads)
   - smoothed node normals
   - geometric extrusion, per-layer collision checks
   - local termination where fronts collide, never push the core back
8. Fill the remaining gap between layer front and hex core with
   polyhedra; use templates for the canonical flat/edge/vertex cases so
   the common geometry comes out clean.
9. Quality optimisation (prism sweeping, constrained smoothing).
10. Write OpenFOAM polyMesh.

## Decided

- Rust.
- Prism-stack layers (the honeycomb look comes from the polyhedral
  transition cells between prism columns, not from hex layers).
- Body-fitted conformal. Prism layers force this anyway.
- Trimming as the primary gap-fill mechanism, template fitting as the fast
  path for canonical cases. We never move hex vertices onto the surface.
- Layers live in the gap region only. If the gap is too thin for the
  requested layer count, the local layer count is reduced. The core does
  not move.
- polyMesh is the output format and doubles as a topology test: mesh must
  stay 1- or 2-manifold, faces sorted internal-first then per patch,
  owner < neighbour.
- Serial first, parallel-friendly everywhere.

## Open / next questions

- Wall front: start with triangle-split-to-quads, upgrade to a real
  quad-dominant surface remesh later.
- Collision handling details: Garimella & Shephard 2000 plus engrid's
  front logic is the intended reading before that milestone.

## Progress

- STL reader done (ascii + binary, gzip), tested against the tutorial
  geometries in tests/reference/geometries/.
- Next: AABB tree over the triangles, then the inside/outside oracle.

## Milestones

- M1  STL reader, AABB tree, inside/outside oracle
- M2  octree build + 2:1 balance, core hexes of a box
- M2.5 topology validator and quality metrics, gated into every later stage
- M3  cut cells for a simple plane wall
- M4  full cut-cell template set (edge, vertex cases)
- M5a prism layers on simple walls (no collision handling)
- M5b template fast path for flat/edge/vertex cases
- M6  collision handling and local layer termination
- M7  smoothing, quality optimisation, ONERA M6 wing end-to-end
- M8  polyMesh writer polish, parallel pass

## Reference cases

Same three to five geometries meshed with cfMesh, snappy and engrid, their
quality metrics stored under tests/reference/ so "good" is testable.

Planned set: unit box, sphere, 90 deg L-bracket, cylinder, ONERA M6 wing.
