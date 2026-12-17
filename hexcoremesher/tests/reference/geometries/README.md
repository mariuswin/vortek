# Reference geometries

These are the shapes the tests and examples run on. All of them are gzipped
STL files, some ascii and some binary, because real input comes in both
flavours and the reader has to cope with each.

Most of them come from the OpenFOAM v2606 tutorial resources
(`tutorials/resources/geometry/`). They are real files with real
imperfections, which is exactly what makes them useful.

## Closed surfaces (meshed end to end today)

| file | faces | what it is good for |
|---|---|---|
| `sphere.stl.gz` | 720 | Smooth and featureless. The baseline: if this one looks wrong, everything does. |
| `cone.stl.gz` | 118 | One sharp circular edge and a sharp tip. Tests feature handling and the layers at a spike. |
| `blob.stl.gz` | 3072 | Properly non-convex with uneven curvature. |
| `simpleCar.stl.gz` | 3154 | Two boxy parts with many flat faces and hard edges. One of them is wound inside out in the original file, which the healing step fixes. |
| `onera_m6_box.stl.gz` | 9374 | The ONERA M6 wing stitched into a box (`examples/wing_in_box.rs`): the box's z = 0 face has a hole cut along the wing root, so wing and box are one watertight surface. Solids `wing`, `symmetry` and `farfield`. Meshed as internal flow. |

## Open surfaces (need features we do not have yet)

| file | faces | what is missing |
|---|---|---|
| `onera_m6_lower.stl.gz`, `onera_m6_upper.stl.gz` | 4608 + 4608 | The ONERA M6 half wing from [baramcfd.org](https://baramcfd.org), lower and upper surface as two files. Together they are closed except at the root (z = 0), where the wing sits on the symmetry plane. |
| `wigley.stl.gz` | 12896 | Ship hull that ends at the waterline. Also needs a symmetry plane. |
| `cyclone.stl.gz` | 670 | Inlet and outlet stubs are open; this is an internal-flow part. |
| `aerofoil.stl.gz` | 512 | An extruded 2D section without end caps. |

The mesher refuses open surfaces on purpose: the flood fill that decides
what is fluid would leak through the holes, and it says so instead of
producing a mesh that is silently wrong.

## Licences of these files

The geometries are test data, not part of the mesher's code, and are not
covered by its MIT OR Apache-2.0 licence; each keeps the terms of its
source. The files taken from the OpenFOAM tutorials come under OpenFOAM's
GPL-3.0; the ONERA M6 surfaces come from baramcfd.org; the Ahmed body
boxes are drawn here from the published dimensions of the Ahmed body.
