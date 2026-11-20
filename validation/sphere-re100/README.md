# Laminar flow round a sphere, Re = 100

A first check of the whole chain on a real solve: steady laminar flow
(`simpleFoam`) round the unit sphere at Re = 100, where the flow is steady
and axisymmetric and well documented.

```sh
cargo run --release --example mesh -- sphere --domain 20
validation/sphere-re100/Allrun
```

What to open in ParaView:

- the mesh: `tests/output/sphere_domain20/mesh/case.foam`
- the solution: `tests/output/sphere-re100/case.foam` (log in
  `log.simpleFoam` next to it; a few minutes on six cores)

The mesh is the reference sphere (the faceted 720-triangle STL from the
OpenFOAM tutorials) in a cube of 20 diameters, default settings otherwise:
141k cells. `Allrun` runs in `tests/output/sphere-re100`. Inflow 1, nu =
0.01, `freestreamVelocity` and `freestreamPressure` on all six sides of the
box, `linearUpwind` for U.

| | this mesh | reference |
|---|---|---|
| drag coefficient | 1.107 | 1.09 (Johnson & Patel 1999; Schiller–Naumann correlation 1.092) |
| recirculation length / D | 0.66 | 0.88 (Johnson & Patel 1999) |

The solution settles within 500 iterations, residuals below 1e-8.

Refined from its own solution (see "Refinement from a solution" in the
main README), once and twice:

| mesh | cells | drag coefficient | recirculation length / D |
|---|---|---|---|
| default | 141k | 1.107 | 0.66 |
| refined once | 254k | 1.090 | 0.83 |
| refined twice | 513k | 1.090 | 0.84 |

```sh
validation/export-fields.sh tests/output/sphere-re100
cargo run --release --example mesh -- sphere --domain 20 --refine-from tests/output/sphere-re100
../run-case.sh . ../../tests/output/sphere_domain20_refined/mesh ../../tests/output/sphere-re100-refined
```

On the default mesh drag is within 1.5% and the recirculation bubble 25%
short. The mesh is
refined towards the wall only, so the hexes behind the sphere coarsen
quickly and the wake gets a handful of cells; a refinement region along the
wake, or adaptation from this solution, is the obvious next step. The
faceted sphere (about 15 degrees between facets) also moves the separation
line a little.

Reference: T. A. Johnson, V. C. Patel, *Flow past a sphere up to a Reynolds
number of 300*, J. Fluid Mech. 378 (1999) 19–70.
