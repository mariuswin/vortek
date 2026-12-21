# The case file

A Vortek case is a folder with a `case.toml` and the geometry in it.
`case.toml` says what to simulate; Vortek writes every OpenFOAM file from
it (`0/`, `constant/`, `system/`, `Allrun`). Edit it by hand or in Vortek
Studio: comments and layout are kept either way.

## A first case

In Vortek Studio: **New Case…** in the menu under the case's name, add
the STL files, say whether the flow is inside the geometry or around it,
**Create**. Click the parts to set their conditions, then **Mesh** and
**Run**. Studio opens on the folder it is given (`vortek-studio mycase`),
and offers a new case there if it has none; **Open Case…** switches to
another.

On the command line:

```
vortek init mycase body.stl --around 4
```

makes `mycase/` with the STL copied into `mycase/geometry/` and a
`case.toml` to fill in. `--around 4` is flow round the body, in a box four
times its size; leave it out for flow inside the geometry (a duct, a
manifold: the STL is then the closed fluid volume, its inlets and outlets
solids of their own).

Every solid of the STL is a part, and every part a patch that needs a
condition. A new case makes them walls, but for parts named like an inlet
(`inlet`, `inflow`), which become velocity inlets at 1 m/s to be set, and
like an outlet (`outlet`, `outflow`), which become pressure outlets. Then:

```
vortek check mycase    # the patches, their conditions, the sizes the mesher derives
vortek all mycase      # mesh, set up and run
vortek report mycase   # forces, if [forces] asks for them
```

or `vortek mesh`, `vortek setup` and `vortek run` one by one. The results stay in the case: open `case.foam` in
ParaView (Case Type "Decomposed Case" after a parallel run).

A complete case for a car in a box:

```toml
[geometry]
files = ["geometry/car.stl"]

[domain]
around = { factor = 6 }

[mesh]
first_layer_height = "0.5 mm"

[physics]
turbulence = "kOmegaSST"
fluid = "air"

[boundary.box_xmin]
type = "velocity-inlet"
velocity = "(30 0 0) m/s"

[boundary.box_xmax]
type = "pressure-outlet"

[boundary."box_*"]
type = "slip"

[boundary."*"]
type = "wall"

[run]
iterations = 2000

[forces.car]
patches = ["body", "wheels"]
```

## Values and units

Plain numbers are SI. Anything else takes a unit, in a string: `"40 m/s"`,
`"2 mm"`, `"1.5 bar"`, `"10 l/min"`, `"0.5 %"`. Units combine with `/`,
spaces and powers (`"kg/m3"`, `"Pa s"`, `"m3/h"`). Known: m, mm, cm, km,
um, in, ft; kg, g; s, ms, min, h; l, ml; Pa, kPa, MPa, mbar, bar, atm,
psi; N, J, W, kW; Hz, rpm; deg, rad, %. Vectors are written the OpenFOAM
way, `"(30 0 0) m/s"`, or as arrays, `[30, 0, 0]`.

A value of the wrong kind (a length where a speed is wanted) is an error
that names the key. So is a key Vortek does not know.

## [geometry]

| key | meaning |
|---|---|
| `files` | STL files (ascii or binary, may be gzipped), relative to the case. A file with several solids gives one part per solid; a file with one solid, one part named after the file. In other units than metres: `{ path = "geometry/part.stl", units = "mm" }`. |

## [domain]

| key | default | meaning |
|---|---|---|
| `around` | none: flow inside | Flow round the geometry, in a box. `{ factor = 6 }` is a cube six times the geometry's size round its centre; `{ min = "(-5 -3 0) m", max = "(15 3 4) m" }` a box with these corners. Its sides are the patches `box_xmin`, `box_xmax`, `box_ymin`, `box_ymax`, `box_zmin`, `box_zmax`. |
| `fluid_point` | found | A point in the fluid, for when the search for one fails. |

Without `around` the flow is inside the geometry, which must then be
closed.

## [mesh]

| key | default | meaning |
|---|---|---|
| `first_layer_height` | from the cells: the top layer half the cell at the wall | Height of the first prism layer at the wall. Give it for the y+ you want. |
| `layers` | initial: `3`; refined: auto-tuned for δ99 | Number of prism layers. |
| `layer_growth` | initial: `1.2`; refined: `1.15–1.25` (WF) or `1.15–1.20` (WR) | Height ratio between neighbouring layers. |
| `layers_on` | the parts with a wall condition | Parts or patterns that get layers (`["body", "wing*"]`). Without any condition yet: every part. |
| `max_cell_size` | 1/16 of the domain | The largest cell. |
| `bare_coarsening` | inside: 0; round: as coarse as the box allows | Octree levels by which walls without layers (tunnel walls, inlets, outlets) are coarser than walls with layers: 3 makes their cells eight times larger. |
| `mesher` | `"snappy"` | `"snappy"` (`snappyHexMesh`) or `"hexcore"` (`hexcoremesher`). |

### How the sizes follow from each other

The top layer is `first_layer_height × layer_growth^(layers − 1)` and the
stack the sum of all layers. The cells next to the layers are hexes of an octree, so their
size can only be the domain halved some number of times. The two are
matched so the polyhedra between the top layer and the hexes grade from
one to the other: the top layer is about half the cell next to it.

The first (unrefined) mesh starts with **3 lean layers at growth 1.2** and
an analytical $y^+ \approx 50$ estimate so the first solve runs fast. On
`vortek refine`, Vortek reads the wall shear from that solution and tunes
`layers`, `layer_growth` and `first_layer_height` together within the
regime's valid band (`y+ = 50` with `r ∈ [1.15, 1.25]` for wall functions,
or `y+ = 1` with `r ∈ [1.15, 1.20]` for wall-resolved) so the stack covers
the boundary-layer thickness $\delta_{99}$ without overshooting it
(`vortek refine --yplus Y` overrides the target; see
[BOUNDARY_LAYERS.md](BOUNDARY_LAYERS.md) for the full derivation).

**Without `first_layer_height`** the cells come first. The cell at the wall
is about a sixtieth of the geometry, but not larger than `max_cell_size`,
rounded to an octree size; the first layer is then chosen so the top layer
is exactly half of it. In fluid thinner than that (a narrow duct) it is
halved, with the cells, until the first layer is at most a twentieth of the
distance from the fluid point to the wall. So `max_cell_size` alone is
enough to make a mesh finer or coarser, layers included.

**With `first_layer_height`** the layers come first: the cell at the wall is
twice the top layer, rounded to the nearest octree size (so between 1.4
and 2.8 times the top layer). `max_cell_size` caps it; set it below the top
layer and the layer cells are thicker than their neighbours, which `vortek
check` and Vortek Studio warn about.

Either way the wall is remeshed into triangles as wide as the cell at the
wall, so the layer cells are about twice as wide as the top layer is high,
and away from the walls the cells double in size every few cells up to
`max_cell_size`. `max_cell_size` is rounded down to an octree size too: in
a 137 mm domain, 1 mm gives cells of 0.54 mm (137/256), as the next size up
is 1.07 mm.

`vortek check` and the panel in Vortek Studio show the result before
meshing: the first and top layer, the stack, the cell at the wall, the
largest cell.

## [physics]

| key | default | meaning |
|---|---|---|
| `time` | `"steady"` | Or `"transient"` (then `end_time` in `[run]`). Steady runs simpleFoam, transient pimpleFoam. |
| `turbulence` | `"kOmegaSST"` | Or `"kEpsilon"`, or `"laminar"`. Wall functions are chosen to suit. |
| `wall_treatment` | `"wall-functions"` | Or `"wall-resolved"`. How a wall is treated: wall functions reaching into the log region (`y+ = 50`), or resolving the boundary layer (`y+ = 1`, low-Re wall conditions on `nut` and `k`). Decides the refined layer stack and growth band (see [BOUNDARY_LAYERS.md](BOUNDARY_LAYERS.md)). |
| `fluid` | `"air"` | `"air"` (20 °C), `"water"` (20 °C), or `{ density = "1.2 kg/m3", viscosity = "1.8e-5 Pa s" }` (dynamic viscosity). Incompressible. |

## [boundary.\<name\>]

One table per patch, or per pattern: `[boundary."box_*"]`, `[boundary."*"]`.
A patch takes the table named exactly like it, or else the first pattern
that matches it, in the order of the file; so put specific tables before
catch-alls. Every patch needs a condition; set-up says which have none.

| `type` | keys | meaning |
|---|---|---|
| `"wall"` | | No-slip wall. Gets layers unless `layers_on` says otherwise. |
| `"slip"` | | A wall the fluid slides along (tunnel sides and roof). |
| `"symmetry"` | | A symmetry plane. |
| `"velocity-inlet"` | `velocity` or `flow_rate`, `turbulence` | Fluid comes in. `velocity = "5 m/s"` is a speed normal to the patch, into the domain; `velocity = "(5 0 0) m/s"` a vector. `flow_rate = "2 l/s"` (volume) or `"0.5 kg/s"` (mass) instead. |
| `"pressure-outlet"` | `pressure` (`"0 Pa"`) | Fluid leaves at this static (gauge) pressure. |
| `"freestream"` | `velocity` (a vector), `pressure` (`"0 Pa"`) | Far field: in or out depending on the direction of the free stream. |

`turbulence = { intensity = "1 %", length_scale = "5 mm" }` sets what comes
in. Default: for flow round a body 1 % and 1 % of its size; inside 5 % and
7 % of the geometry's smallest extent.

## [run]

| key | default | meaning |
|---|---|---|
| `iterations` | 2000 | Steady: the most iterations; the run stops earlier when converged. |
| `end_time` | | Transient: how much time to simulate (`"0.5 s"`). |
| `time_step` | adaptive | Transient: a fixed step. Without it the step adapts to `max_courant`. |
| `max_courant` | 1 | Transient, adaptive step: the largest Courant number. |
| `processes` | one per 50,000 cells, at most the machine's physical cores | Processes to run on. |

A run goes on from the latest saved time; to start again, delete the time
folders (`vortek mesh` does, as a new mesh needs a new start).

## [forces.\<name\>]

Drag, lift and moments on groups of patches, written each iteration and
summarised by `vortek report` (Cd, Cl, their means over the last third of
the run).

| key | default |
|---|---|
| `patches` | (required) patch names or patterns |
| `drag_direction` | along the free stream or the inlet velocity |
| `lift_direction` | upwards (z) across it |
| `reference_area` | the frontal area of the patches |
| `reference_length` | their extent along the flow |
| `centre` | the middle of them (for moments) |

## [openfoam]

For experts. Files Vortek generated and you then edited by hand are kept as
they are on the next set-up (`vortek setup --force` replaces them). For a
change that lasts through every set-up, put it here:

```toml
[openfoam.overrides."system/fvSolution"]
"relaxationFactors/equations/U" = "0.7"
"solvers/p/tolerance" = "1e-8"
"PIMPLE/nOuterCorrectors" = { remove = true }

[openfoam.files]
"system/fvSchemes" = "manual"     # written once, then never touched
"system/fvOptions" = "removed"    # never written
```

Entry paths are slash-separated keys inside the file; values are in
OpenFOAM syntax.
