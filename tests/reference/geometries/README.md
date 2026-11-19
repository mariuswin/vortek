# Reference geometries

Copied from the OpenFOAM v2606 tutorial resources
(`share/openfoam/tutorials/resources/geometry/`). They are gzipped STL,
some of them ascii, some binary; the reader has to deal with both.

Closed: sphere, cone, blob, simpleCar. Open: cyclone (54 open edges at the
in/outlet stubs, an internal-flow part), wigley (392, the hull ends at the
waterline and needs a symmetry plane to close it), aerofoil (512 of 1024
edges: an extruded 2D section without end caps). The domain box does not
close an open surface for the flood fill; the fill reports a leak instead.

| file | source | faces | bbox (x, y, z) | why it is here |
|---|---|---|---|---|
| `sphere.stl.gz` | `simpleShapes/sphere.stl.gz` | 720 | [0.10 1.10], [-0.20 0.80], [-0.50 0.50] | smooth, no features, curved refinement criteria |
| `cone.stl.gz` | `simpleShapes/cone.stl.gz` | 118 | [-0.5 0.5]^3 | one sharp circular edge and a tip: feature extraction |
| `aerofoil.stl.gz` | `airfoilWithLayers/aerofoil.stl.gz` | 512 | [0 1], [-1 0], [-0.06 0.06] | closed teardrop, thin trailing edge, layer collision |
| `cyclone.stl.gz` | `cyclone.stl.gz` | 670 | [-0.5 0.55], [-0.5 0.5], [-1.0 1.1] | open in/outlet stubs, rotational, concave regions |
| `blob.stl.gz` | `blob.stl.gz` | 3072 | [-1.24 0.58], [-1.06 0.75], [-1.35 0.49] | genuinely non-convex, random-ish curvature |
| `simpleCar.stl.gz` | `simpleCar.stl.gz` | 3154 | [-1.45 0.5], [-1.5 1.5], [0 2.5] | many flat patches meeting at hard edges: templates |
| `wigley.stl.gz` | `wigley.stl.gz` | 12896 | [-0.5 0.5], [-0.05 0.05], [-0.062 0.04] | thin, curved, ships' usual layer trouble |

The planned "unit box" and "L-bracket" cases are not here on purpose: we
generate those in code, they are more useful as a test we control than as an
imported file.

`tests/reference/expected/` (not written yet) will hold the mesh quality
metrics we get from cfMesh/snappy/engrid for these, so "good enough" is a
comparison and not a feeling.
