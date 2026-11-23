# The DrivAer notchback

The DrivAer (TU Munich, Heft et al. 2012) in the version of the AutoCFD
workshop, case 2a: notchback, closed cooling, static wheels on plinths.
The geometry is not kept in the repository (275 MB, AutoCFD's and TU
Munich's terms); `fetch_drivaer.sh` downloads it.

```sh
tests/reference/geometries/fetch_drivaer.sh
cargo run --release --example drivaer_in_box
cargo run --release --example mesh -- drivaer_box 0.004 --inside 15,0,3 --layers car --bare-coarsening 3
validation/drivaer/Allrun
```

`drivaer_in_box` keeps the car, its control surfaces (they close the
cooling outlet and the wheelhouses) and the piece of the AutoCFD road next
to it, and puts them into a tunnel 35 m long, 12 m wide and 8 m high
(blockage about 2%). Patches: `car`, `floor` (no-slip), `walls` (slip),
`inlet`, `outlet`.

The input has 11 million triangles, most of them on the tyres, so the
mesher spends a long time on the wall: well over an hour before anything
else happens. First layer 4 mm, wall functions, 40 m/s.

Reference data (forces, surface pressures, wake planes from the Pininfarina
tunnel) come with the AutoCFD case 2 material on https://autocfd.org; check
the frontal area (2.16 m2 here) and the speed against it.

Not run yet: an attempt stopped after eight hours, still in the surface
remesher. The input needs reducing first (see the README's Limitations).
