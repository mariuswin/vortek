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
face-pyramid test, 1 with the fillet). Known mesh issues left: that one
face, and two faces with a skewness of 7.7, all at the fillets.

- S. R. Ahmed, G. Ramm, G. Faltin, *Some salient features of the
  time-averaged ground vehicle wake*, SAE 840300, 1984.
- H. Lienhart, S. Becker, *Flow and turbulence structure in the wake of a
  simplified car model*, SAE 2003-01-0656, 2003.
