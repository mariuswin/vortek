# The Ahmed body

The bluff car body of Ahmed, Ramm and Faltin (1984) on its stilts in a
wind tunnel, at 40 m/s (Re = 2.8 million on the body length), with
k-omega SST and wall functions. The geometry is generated from its
published dimensions (`examples/ahmed_in_box.rs`, which also explains the
few details to check against the drawing).

```sh
cargo run --release --example ahmed_in_box
cargo run --release --example mesh -- ahmed25_box 0.002 --inside 3,0,0.7 --layers body,stilts --bare-coarsening 3
validation/ahmed-body/Allrun 25
```

`35` instead of `25` for the steeper slant. The first layer of 2 mm puts
y+ in the wall-function range (about 100 to 300; the `yPlus` function
object writes it). `--bare-coarsening 3` makes the tunnel walls eight times
coarser than the body; without it they would be refined like the body. The
mesh has about 450k cells and takes a minute and a half; the run writes to `tests/output/ahmed25-run`, where `case.foam` opens
in ParaView.

Patches: `body` and `stilts` (no-slip, wall functions, drag on both),
`floor` (no-slip), `walls` (sides and roof, slip), `inlet` and `outlet`.

Reference: total drag coefficient about 0.285 at 25 degrees and 0.26 at 35
degrees on the frontal area 0.389 x 0.288 m (Ahmed et al. 1984); velocity
profiles and the separation on the slant in Lienhart and Becker (2003),
and in the ERCOFTAC database. Check the drag values against the paper you
compare with: they depend on how the stilts are counted.

The stilts meet the body in a 10 mm fillet, which the original model
does not have: with the sharp corner, the stilts' layers and those of the
underside squashed each other into tiny cells (80 faces failing the
face-pyramid test). With the fillet, and the stilts faceted at 48 points
round (at 24 the fillet's facets bend by more than the 20 degree feature
angle and the remesher keeps them as creases), both meshes pass checkMesh
without failed pyramids: 69 and 71 degrees maximum non-orthogonality,
skewness 3.8 and 2.4.

## Results

Drag and lift coefficients on body and stilts, mean over the last third
of 3000 iterations; the body alone at the last iteration:

| mesh | Cd | Cl | body only Cd |
|---|---|---|---|
| 25 degrees, slant edge rounded by the remesher | 0.386 | 0.27 | 0.383 |
| 25 degrees, slant edge sharp | 0.398 | 0.30 | 0.366 |
| 25 degrees, layers for y+ 50 from that run | 0.397 | 0.26 | 0.363 |
| 25 degrees, hex core refined from that run (621k cells) | 0.400 | 0.36 | 0.353 |
| 25 degrees, refined down to the floor (674k cells) | 0.375 | 0.38 | 0.314 |
| 25 degrees, second round from that run (1.28M cells) | 0.376 | 0.41 | 0.329 |
| measured, 25 degrees (Ahmed et al.) | | | about 0.285 |
| 35 degrees, slant edge rounded by the remesher | 0.506 | 0.64 | 0.479 |
| 35 degrees, slant edge sharp | 0.406 | 0.22 | 0.367 |
| measured, 35 degrees | | | about 0.26 |

The remesher used to keep only edges bent by more than 45 degrees; the
slant edge bends by 25 or 35, so it came out chamfered by about a
millimetre, and over the rounded edge the flow stayed attached down the
35 degree slant. That is the wrong regime: above about 30 degrees the flow
separates at the edge, which it now does. The drag is still 40% high. The
pressure drag is 89% of the body's. The wake behind the base sits in
hexes of 25 mm and polyhedra over the coarsened floor, a handful of cells
over the height of the base, which is where refinement from the solution
should help. Blockage (4.3% of the tunnel section) adds a few percent.
y+ on the body is 18 to 148, mean 105. At 25 degrees the flow separates
at the edge and reattaches near the end of the slant, the regime RANS
models find hardest; the drag oscillates between 0.38 and 0.42 there.

Layers sized from the first run for y+ 50 (`--yplus-from
tests/output/ahmed25-run --yplus 50`) brought the body's mean y+ from 105
to 55 and left the drag where it was: the wall treatment is not what
makes it high.

One round of refinement from the same run (`--refine-from`, 457k to 621k
cells; it aimed for twice as many, but most of what it would refine lies
next to the walls) resolves the shear layer off the slant edge: the
bubble on the slant shrinks, the lift rises, and the drag stays at 0.40.
The lower wake, between the base and the floor, was still in polyhedra 40
to 50 mm across, in the band over the floor that refinement of the hex
core did not reach. Refining down to walls without layers (the floor
triangles follow the field, and the core is carved back from the floor
by two local cells instead of two floor cells) puts hexes there down to
25 mm from the floor; the recirculation behind the base is resolved, and
the body's drag comes down to 0.31 (measured 0.285). The drag still
oscillates by about 0.05 between iterations.

A second round from that run (674k to 1.28M cells) leaves the drag where
it was: 0.376 against 0.375 on body and stilts, and the body's 0.33 at the
last iteration lies inside the oscillation. The mesh no longer decides the
drag; what is left of the gap to 0.285 is the steady k-omega SST solution
of the separating and reattaching flow on the 25 degree slant, which RANS
models are known to get wrong (published k-omega SST drag at 25 degrees
is usually above the measurement too). The wake changes shape between rounds and between iterations: in
the second round the shear layer off the slant leaves at a steeper angle
and the flow from under the body turns up behind the base. A time-averaged
unsteady run would be the next step for the flow, not a finer mesh.

## References

- S. R. Ahmed, G. Ramm, G. Faltin, *Some salient features of the
  time-averaged ground vehicle wake*, SAE 840300, 1984.
- H. Lienhart, S. Becker, *Flow and turbulence structure in the wake of a
  simplified car model*, SAE 2003-01-0656, 2003.
