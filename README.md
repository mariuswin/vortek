# hexcoremesher

A volume mesher for CFD, written in Rust, that builds *poly-hexcore* meshes:
plain hexahedra in the far field, layers of polygonal prisms on the walls,
and a thin band of polyhedra that joins the two. The result is written as an
OpenFOAM `polyMesh` and is meant to pass `checkMesh` without complaints.

![The Ahmed body in a wind tunnel, cut along its centre plane](docs/images/ahmed_hero.jpg)

*The Ahmed body on its stilts, cut along the centre plane: prism layers
(orange) on body and stilts, polyhedra (green) joining them to the hex core
(blue), which is refined in steps towards the body and its wake.*

**Status: beta.** It meshes closed surfaces, flow outside or inside them,
end to end: under a minute for the reference geometries, about ten
minutes for a million cells. All reference cases and the Ahmed body pass
`checkMesh`; on a set of deliberately awkward generated shapes about two
thirds do (see [Stress test](#stress-test)). Known weak spots: surfaces
full of slivers (scans, iso-surfaces), thin parts meeting a wall at a
sharp concave corner, and very large inputs (millions of triangles). More
under [Limitations](#limitations). Please try it on your geometry and
[report](CONTRIBUTING.md) what breaks.

## What it does

Starting from an STL file, the mesher

1. heals the surface and remeshes it into evenly sized triangles (smaller
   in tight bends), keeping sharp edges and corners;
2. grows prism layers from the wall, fanning them round sharp convex edges
   and thinning them where they would not fit;
3. builds an octree of hexahedra around the body and carves out a gap next
   to the wall;
4. fills that gap with tetrahedra;
5. turns the tets and prisms into polyhedra (their *dual*), so the wall is
   covered in polygons and nothing but polyhedra sits between layers and
   hexes;
6. moves the free points of those polyhedra to bring non-orthogonality and
   skewness down, and tilts the faces between hexes of different size,
   and between hexes and polyhedra, towards the line between their cell
   centres (25° down to about 15°, and 40° to about 17°);
7. writes everything as one OpenFOAM mesh.

You set one number, the height of the first layer. The size of the hexes
next to the layers, the wall triangle size, how far the core keeps away from
the wall and so on are all derived from it, and printed so you can see what
was chosen.

[docs/DESIGN.md](docs/DESIGN.md) explains how each step works and why, and
lists what was tried and dropped along the way.

## Getting started

You need:

- a recent stable Rust toolchain (`cargo`),
- optionally OpenFOAM (for `checkMesh`) and ParaView to look at the result,
- optionally [TetGen](https://wias-berlin.de/software/tetgen/) 1.6, only
  to compare its gap fill with ours (`--tet tetgen`; on the `PATH`, or
  named by the `TETGEN` environment variable).

Install the `hexcoremesher` command:

```
cargo install --path .
hexcoremesher path/to/body.stl
```

That writes the OpenFOAM case to `./body/mesh/` (`-o DIR` puts it
elsewhere); `hexcoremesher --help` lists the options. The tutorial below
works in a checkout of the repository instead, with
`cargo run --release --example mesh`: the same program, which also knows
the reference geometries by name and writes to `tests/output/`.

Run the tests:

```
cargo test --release
```

The end-to-end test meshes a coarse sphere with our own tet mesher, and
once more with TetGen if TetGen is installed.

## A short tutorial

### Mesh the sphere

```
cargo run --release --example mesh -- sphere --outside 4
```

`sphere` is one of the reference geometries in `tests/reference/geometries`.
The output tells you what it derived and how each step went:

```
sphere: 720 triangles, first layer 4.000e-3
layer stack   2.9766e-2 (top layer 8.2944e-3)
wall cell     1.5625e-2 (level 8)
coarse cell   2.5000e-1 (level 4)
keep-out      4.5391e-2, 2 buffer layers
surface edge  1.5625e-2

      wall    2.05s  27786 triangles, 99% of edges within 20% of target
    layers  344.74ms  138930 prisms, 0 invalid, 0 vertices compressed
  hex core    1.66s  75682 hexes
  gap fill    1.50s  125469 tets
 polyhedra    2.07s  198844 cells (75682 hex, 69475 layer, 53687 transition)
   quality    6.49s  3863 points moved, 1 cell pairs merged

points 1002456  faces 881239 (internal 865808)  cells 198843
...
mesh OK
non-orthogonality max 50.0 mean 11.6 deg, skewness max 2.37, failed face pyramids 0

done in 16.0s, written to .../tests/output/sphere
```

The first block is what was derived from the first layer height: the
height of the whole stack, the size of the hexes next to the layers, the
coarsest hexes, how far the core stays away from the wall, and the target
edge length on the wall. The last lines are the checks; `mesh OK` is our
own validity check, the line after it the numbers `checkMesh` will report.

(The exact numbers change as the mesher changes.)

Everything ends up in `tests/output/sphere/`:

| file | what it is |
|---|---|
| `mesh/` | the OpenFOAM case |
| `wall.png` | the remeshed wall |
| `parts_y.png`, `parts_z.png` | cuts through the pieces before they are joined: hexes in blue, prism layers in red, the gap's tets in green |
| `mesh_y.png`, `mesh_z.png` | the same cuts through the finished mesh |

![A cut through the sphere mesh](docs/images/sphere.jpg)

### Look at it

Open `tests/output/sphere/mesh/case.foam` in ParaView. Show the wall
patch (named after the STL's solid, `ascii` for the sphere) to see the
polygonal wall, and use a *Clip* with *Crinkle clip*
switched on to see whole cells: the layer columns, the polyhedra and the
hexes behind them.

The field `cellKind` in `mesh/0` says which cell is what (0 hex, 1 layer,
2 polyhedron); untick *Skip Zero Time* in ParaView's reader to colour by
it. `tools/showcase.py` makes pictures like the ones here
(`tools/readme_images.sh` has the commands).

If you have OpenFOAM, check it:

```
cd tests/output/sphere/mesh
checkMesh
```

It should end with `Mesh OK.`

For screenshots without clicking through ParaView, `tools/snapshot.py`
does a clip like the one above (cells cut, surface with edges) from the
command line:

```
pvbatch tools/snapshot.py tests/output/sphere/mesh sphere.png --normal z
```

`--origin`, `--at` and `--width` choose the cut and the part you see;
the top of the script lists all options. It draws polyhedra the way
ParaView does on screen, so a cell OpenFOAM cannot cut into tets shows
up with holes here as well.

### Your own geometry

Give it a path instead of a name, and optionally the first layer height
(otherwise it uses about 1/250 of the body size, adjusted so that the top
layer is half the cell next to it, but never more than a twentieth of how
far the fluid point it finds is from the wall, so the layers fit even in a
thin body):

```
cargo run --release --example mesh -- path/to/body.stl 0.001
```

That one number sizes everything else: with the default growth of 1.2 the
layer stack tops out at about twice it, the octree is refined until its
cells next to the wall are about the size of the top layer times two, and the
coarsest cells are a sixteenth of the domain. So a smaller first layer
height means smaller cells everywhere, not just thinner layers; there is
no separate cell size to give. The mesher prints the sizes it derived
from it before it starts.

The surface has to be closed, and the flow is inside it: a duct, a
manifold, a tunnel or box around a model. The mesher finds a point in the
fluid itself, by sampling and ray casting. Bodies inside an outer surface
are fine: the fluid is what lies inside the outer surface and outside
them. If the surface has a hole, the flood fill finds its way outside and
the mesher stops with a message about a leak rather than producing
something wrong.

For flow *round* a body, ask for a box around it (`--outside`, below):

```
cargo run --release --example mesh -- path/to/body.stl 0.001 --outside 4
```

```
cargo run --release --example mesh -- onera_m6_box 0.005 --layers wing
```

`onera_m6_box` is the ONERA M6 wing stitched into a box, built by
`cargo run --release --example wing_in_box`. Every `solid` in an ascii STL
file is a part, and every part becomes its own patch in the mesh; here they
are `wing`, `symmetry` and `farfield`. `--layers wing` puts prism layers on
the wing only. Where the wing meets the symmetry plane its layers slide
along the plane, and the plane's mesh moves aside to make room for them.

<img src="docs/images/onera_root.jpg" width="49%" alt="ONERA M6 wing root: the layers end on the symmetry plane"> <img src="docs/images/onera_section.jpg" width="49%" alt="ONERA M6 wing, section at half span">

*Left: a cut across the chord at the wing root; the layers run down to the
symmetry plane and end on it. Right: the section at half span.*

Other options, all optional:

| option | what it does |
|---|---|
| `first_layer_height` (the number after the file) | the one size that everything is derived from (see above) |
| `--layers a,b` | prism layers only on these parts (default: all) |
| `--bare-coarsening n` | walls without layers `n` octree levels coarser |
| `--outside x,y,z x,y,z` | flow round the body, in a box with these two corners; its six sides become patches `box_xmin` .. `box_zmax` |
| `--outside f` | the same in a cube `f` times the body size |
| `--inside x,y,z` | a point in the fluid, by hand (the mesher finds one itself by default) |
| `--layer-offset face\|node\|smooth` | how the layer columns are sized at bends (default `face`; `smooth` helps at concave edges, see DESIGN.md) |
| `--noisy-surface` | for scanned or iso-surface STLs full of slivers |
| `--tilt x`, `--gap-tilt x` | tilt of hex faces at level steps and towards the polyhedra |
| `--refine-from run`, `--yplus-from run --yplus y` | refine or size layers from a first solution (below) |
| `--out name` | output folder name under `tests/output/` |

To see just what the remesher does with a surface:

```
cargo run --release --example remesh_surface -- path/to/body.stl
```

![The Ahmed body's wall at the slant edge](docs/images/ahmed_surface.jpg)

*The Ahmed body's wall as the mesher leaves it: one polygon per remeshed
vertex, and the 25 degree slant edge kept sharp.*

## How good are the meshes?

On the reference geometries, with default settings:

| geometry          | cells | max non-orthogonality | max skewness | `checkMesh` |
|-------------------|-------|-----------------------|--------------|-------------|
| sphere            | 210k  | 50°                   | 2.6          | OK          |
| blob              | 235k  | 50°                   | 2.4          | OK          |
| simpleCar         | 168k  | 50°                   | 1.9          | OK          |
| cone              | 182k  | 51°                   | 2.6          | OK          |
| ONERA M6 in a box | 366k  | 85°                   | 3.0          | OK          |

<img src="docs/images/ahmed_rear.jpg" width="49%" alt="Ahmed body, rear: slant, base and the gap to the floor"> <img src="docs/images/ahmed_stilt.jpg" width="49%" alt="Ahmed body: a cut through a stilt and its fillet">

<img src="docs/images/onera_te.jpg" width="49%" alt="ONERA M6 trailing edge: layers fanning round the sharp edge">

*The Ahmed body's rear (slant, base and the gap to the floor) and a cut
through a stilt, where the layers turn round the fillet into the body;
the ONERA wing's trailing edge, with the layers fanning round the sharp
edge.*

The mean non-orthogonality (as `checkMesh` gives it) is 12–15°. A 2:1 step
between hexes has about 15° (25° in a plain octree, as in snappyHexMesh;
`--tilt` sets how far the faces there are tilted). That is
`checkMesh` with its standard checks. With `-allGeometry` it also flags a few
hundred faces (well under 0.1%) that OpenFOAM cannot cut into tets, mostly
where polyhedra wrap round an edge of the hex core or where the layers fan
round a corner, and it calls most polyhedra "concave". The latter is normal for polyhedral meshes: their
faces are not quite flat.

### Stress test

`cargo run --release --example stress -- 40 1` writes 40 awkward shapes
with random parameters (seed 1) to `tests/output/stress/`: thin plates,
rotated cubes, sharp wedges, L, T and star prisms, two bodies a small gap
apart, a big sphere with a small one, thin slots, posts on plates, and
melted blobs. `tools/stress.sh 6` meshes them six at a time with default
settings, runs `checkMesh` on each, and writes a table to
`tests/output/stress/summary.tsv`. Of 36 (seed 1), 20 pass, 12 are meshed
but fail `checkMesh`, and 4 stop with an error (with `--layer-offset
smooth`, 23, 8 and 5: it fixes the concave edges of L and T prisms); see `docs/HANDOFF.md` for
what fails and why. `STRESS_ARGS` passes options to every case and
`STRESS_TAG` keeps such a run apart, to compare settings.

## Validation

Each folder in `validation/` has an OpenFOAM case, an `Allrun` script and a
README with the commands and the reference data. The runs are parallel
(`NP=` sets the number of processes, half the logical cores by default),
and `validation/run-all.sh` meshes and runs all of them in a row, with a
summary in `tests/output/run-all.log`.

- `sphere-re100`: laminar flow round the sphere at Re = 100. Drag within
  1.5% of the literature; the recirculation bubble is 25% short on the
  first mesh and 4% short after two rounds of refinement from the
  solution.
- `ahmed-body`: the Ahmed body (25 or 35 degree slant) on its stilts in a
  wind tunnel, k-omega SST at 40 m/s. Geometry from
  `examples/ahmed_in_box.rs`. Refined from the solution down to the
  floor, the body's drag at 25 degrees is 0.31 to 0.33 against 0.285
  measured; a second round of refinement does not move it, so the rest is
  the steady RANS model (results in its README).
- `drivaer`: the DrivAer notchback of the AutoCFD workshop in a tunnel of
  our own (`examples/drivaer_in_box.rs`; the geometry is downloaded by
  `tests/reference/geometries/fetch_drivaer.sh`). Not run yet: its 11
  million input triangles take the surface remesher hours (see
  Limitations).

## Refinement from a solution

A first solution on a coarse mesh tells where the mesh should be finer. The
mesher reads the velocity gradient of a finished OpenFOAM run and refines
the hex core where `|grad U|` times the cell size is large, so that it ends
up about the same everywhere (the criterion that worked best in a
comparison of refinement rules for steady RANS), then builds the whole
mesh again:

```sh
validation/export-fields.sh tests/output/sphere-re100       # C, V, grad(U) as text
cargo run --release --example mesh -- sphere --outside 20 --refine-from tests/output/sphere-re100
```

`validation/adapt.sh` does a whole round in one go (export, mesh, run;
see the top of the script). By hand, use the same arguments as for the
first mesh, plus `--refine-from <run>`;
`--refine-factor f` sets how many times more cells to aim for (default 2).
The result goes to `<name>_refined` (or `--out <name>`). The hex core is
refined, down to the size of the cells next to the gap, and so are walls
without layers (a tunnel floor) and the transition over them; next to
walls with layers, the layers and the transition stay as they are.

The same first run can also size the layers: `--yplus-from <run> --yplus
<target>` makes the first layer `2 y+ nu / u_tau` high, with `u_tau` from
the run's wall shear stress (y+ is measured at the first cell centre,
hence the 2), wherever that is thinner than the first layer asked for. The
whole stack scales with it, smoothly; it never gets thicker, so the hex
core keeps its distance.

On the sphere at Re = 100 (see `validation/sphere-re100`):

| mesh | cells | drag coefficient | recirculation length / D |
|---|---|---|---|
| default | 141k | 1.107 | 0.66 |
| refined once | 254k | 1.090 | 0.83 |
| refined twice | 513k | 1.090 | 0.84 |
| Johnson & Patel (1999) | | 1.09 | 0.88 |

## Limitations

- Closed surfaces only, with the flow either outside or inside them. An
  open model on a symmetry plane has to be stitched into a box first (as
  `examples/wing_in_box.rs` does for the ONERA M6 wing).
- The command line guesses patch types: parts with layers become `wall`,
  the others `patch`. Change them in `constant/polyMesh/boundary` as
  needed. Called as a library, the mesher takes them per part (see below).
- Walls without layers can be made coarser (`--bare-coarsening 3`, eight
  times), but only by whole octree levels and for all of them alike; there
  is no sizing per part or region yet. In a tight box (the ONERA wing) the
  coarse walls cost quality next to the body, so it is off by default.
- The gap is filled by our own tet mesher (`src/tet/`, docs/TETMESHER.md).
  TetGen can fill it instead for comparison (`--tet tetgen`); it is AGPL
  licensed and called as an external program, never linked.
- In a body thinner than its own extent (an extruded profile, a thin
  plate meshed inside) the hex core may not fit at all: the mesh then
  consists of layers and transition polyhedra only, and is coarser and
  less regular than usual. The mesher scales the layers down so they fit,
  but the core is sized by octree levels and can only be small enough or
  absent.

  <img src="docs/images/thin_interior.png" width="49%" alt="A thin extruded profile meshed inside: the interior is too thin for hexes">

  *A thin extruded profile, meshed inside: the whole interior is layers
  and polyhedra, no hex core in the middle.*

- Layers get thinner where they do not fit, but never fewer, and they
  cannot stop part-way along a wall: where they cannot be made valid at
  all (sharp concave junctions on uneven surfaces), the mesher fails.
- Large inputs are slow: the surface remesher takes over an hour on 11
  million triangles. Reduce the STL first.
- Surfaces full of slivers (scans, iso-surfaces) remesh with dense
  patches and folds; `--noisy-surface` helps, but not always.
- The domain is a cube around the body. The quality pass runs on all
  cores (`HCM_THREADS` limits it), everything else on one.

## Using it from Rust

The command line is a thin layer over one library call. `pipeline::mesh`
takes the surface with its parts and the options, and returns the mesh,
the derived sizes, the reports of each step and the quality numbers;
`foam::write_case` writes it. Progress, the printed report and
cancelling go through an `Observer`; `pipeline::Print` prints what the
command line prints.

```rust
use hexcoremesher::pipeline::{self, MeshInput, Outside, Print};
use hexcoremesher::polymesh::PatchKind;
use hexcoremesher::{foam, stl};

let (surface, loaded) = stl::read_stl_file("body.stl")?;
let mut input = MeshInput::new("body", surface, loaded);
input.outside = Some(Outside::Factor(4.0));
input.options.first_layer_height = Some(0.001);
input.patch_kinds = vec![("box_ymin".into(), PatchKind::Symmetry)];
let done = pipeline::mesh(input, "work/tetgen".as_ref(), &mut Print)?;
foam::write_case("body/mesh".as_ref(), &done.mesh)?;
```

Patch types can be given per part (`patch`, `wall`, `symmetry`); parts
not named are guessed as on the command line. Refinement and y+ sizing
from a first solution take the cells and wall shear in memory
(`refine::CellSamples`, `refine::WallShear::from_faces`), so a caller
that already has the fields need not export them as text.
`pipeline::plan` gives the settings and derived sizes for a bounding box
without meshing, quickly and without touching files, for showing them
while someone types the first layer height.

## Layout

| path                                         | contents                                                                                                                                                   |
|----------------------------------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `src/stl.rs`, `src/heal.rs`                  | STL reader, surface healing                                                                                                                                |
| `src/remesh.rs`                              | isotropic surface remesher                                                                                                                                 |
| `src/layers.rs`                              | prism layer growth and compression                                                                                                                         |
| `src/octree.rs`, `src/orthotree.rs`          | linear octree, neighbours, 2:1 balance                                                                                                                     |
| `src/classify.rs`                            | refinement, flood fill, carving the gap                                                                                                                    |
| `src/settings.rs`                            | the user settings and everything derived from them                                                                                                         |
| `src/polymesh.rs`                            | the hex core as a polyMesh, and the mesh builder                                                                                                           |
| `src/tetfill.rs`                             | the gap's boundary, the fill's data, and the fill through TetGen for comparison                                                                            |
| `src/tet/`                                   | our tet mesher: Delaunay, boundary recovery, refinement, smoothing for the dual, sliver removal                                                            |
| `src/dual.rs`                                | polyhedra from tets and prisms, assembly into one mesh                                                                                                     |
| `src/optimize.rs`                            | quality optimisation                                                                                                                                       |
| `src/check.rs`                               | validity and quality checks, OpenFOAM style                                                                                                                |
| `src/foam.rs`                                | OpenFOAM writer                                                                                                                                            |
| `src/debug.rs`                               | PNG cuts and renders, VTK output                                                                                                                           |
| `src/bvh.rs`, `src/geom.rs`, `src/inside.rs` | geometry helpers                                                                                                                                           |
| `src/pipeline.rs`                            | the whole pipeline as one call (`pipeline::mesh`), and the sizes it would use without meshing (`pipeline::plan`)                                          |
| `src/bin/hexcoremesher.rs`                   | the command-line program: options, reading the STL, writing the case                                                                                       |
| `examples/`                                  | `mesh` (the same program, writing to `tests/output/`), `remesh_surface`, `stress`, and the tunnel builders `wing_in_box`, `ahmed_in_box`, `drivaer_in_box` |
| `validation/`                                | OpenFOAM cases with reference data                                                                                                                         |
| `tools/snapshot.py`                          | ParaView screenshots of a mesh, from the command line                                                                                                      |
| `tools/showcase.py`, `tools/readme_images.sh` | presentation pictures (cuts coloured by kind of cell), and the ones in `docs/images` |
| `tools/stress.sh`, `examples/stress.rs`      | stress test: awkward generated shapes, meshed and checked in bulk                                                                                          |
| `tests/`                                     | integration tests and the reference geometries                                                                                                             |
| `docs/DESIGN.md`                             | how it works and why                                                                                                                                       |

## Licence

Copyright (C) 2026 Marius Winkler.

This program is free software: you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by the Free
Software Foundation, either version 3 of the License, or (at your option)
any later version ([LICENSE](LICENSE)). It is distributed in the hope that
it will be useful, but without any warranty; see the licence for details.

The mesher stays under the GPL. It fills the gap with its own tet mesher;
TetGen (AGPL) is only an optional external program for comparison. A
commercial edition with further features is planned; it will be offered
alongside, not instead. Commercial
licences of this code, for uses the GPL does not allow, are available on
request.

Contributions are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md). They
need a contributor licence agreement, so that the code can stay under one
owner and be offered under both licences.

The reference geometries mostly come from the OpenFOAM tutorials; see
[tests/reference/geometries/README.md](tests/reference/geometries/README.md).
