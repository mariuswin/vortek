# Handoff for the Vortek integration

For the agent folding hexcoremesher into the new Rust CFD suite. Read
`README.md`, `docs/DESIGN.md` (pipeline, what was tried and dropped) and
`docs/HANDOFF.md` (open work by payoff) first. This note only adds what is
not written there: state of work, what is worth keeping, decisions and
pitfalls that lived in conversation, and bugs nobody wrote down.

## 1. Work in progress

**Last change set** (committed together with this note): external flow is
no longer the default. Since `701959e` the mesher meshes *inside* a closed
surface and finds the fluid point itself; flow round a body needs
`--outside 4` (or two box corners). The scripts and docs that still
assumed the old default were updated in this commit: the stress runner
(`tools/stress.sh` now passes `--outside 4` to every generated shape), the
CI mesh step, the README tutorial, `tools/readme_images.sh` and the
reference-case list in `HANDOFF.md`.

**Unfinished when the session ended:**

- **Reference quality regressed with `--outside`** and was not
  diagnosed. Meshed through the new box path, all five reference cases
  pass `checkMesh`, but blob went from 50.0 to 77.7 degrees max
  non-orthogonality and cone from 50.3 to 71.3 (sphere 50.0, simpleCar
  50.0, ONERA 84.8 unchanged). The old external path put the domain
  boundary on octree root faces; the new one remeshes a box surface and
  fills the gap next to it with tets. The bad faces are probably at the
  box walls or where the auto-chosen `bare_coarsening` (about 1/16 of the
  box's smallest side, `pipeline::plan_in`) steps down; find them
  with `HCM_LBAD=1`. The README quality table still shows the old numbers.
- **The stress numbers in the README and HANDOFF** (20/12/4 of 36) were
  measured before `--outside`; rerun `tools/stress.sh 4` to refresh them.
- **`a0936b4`** (default first layer capped at fluid clearance / 20, and
  the README section on interiors too thin for a hex core) was committed
  outside my session; I have not reviewed or tested it beyond the test
  suite passing.

## 2. Valuable vs. throwaway

**Worth keeping as library code** (well tested, each the result of several
iterations; the numbers are in DESIGN.md):

- `remesh.rs`: isotropic remesher with feature handling, noise-feature
  dropping, coincident-point merge. Robust on CAD input; the
  `noisy_input` path is experimental.
- `layers.rs`: most-normal directions, fans at sharp edges, compression,
  the layer-top self-crossing test, the three offset methods.
- `dual.rs`: polyhedra from tets and prisms, sectors, the ring-turn
  winding (see pitfalls). The core of the poly-hexcore idea.
- `optimize.rs`: the quality pass, threaded and deterministic
  (`optimize_threads`). Scores faces exactly as `checkMesh` does.
- `check.rs`: OpenFOAM-equivalent quality metrics (non-orthogonality,
  skewness, face pyramids, face tets). Useful to the whole suite.
- `octree.rs`, `orthotree.rs`, `classify.rs`, `polymesh.rs`, `foam.rs`.
- `inside.rs`: `find_fluid_point`, `orient_into_fluid`.
- `examples/stress.rs` + `tools/stress.sh`: the regression harness. Keep
  it; it found most of the real bugs.

**Throwaway or replaceable:**

- `tetfill.rs` is a shell around the external TetGen binary (AGPL). It
  must be replaced by an own tet mesher before any commercial edition
  (licence decision below).
- `refine.rs` reads OpenFOAM's text output (`postProcess` exports via
  `validation/export-fields.sh`). Done: the fields can now be passed in
  memory (`CellSamples`, `WallShear::from_faces`); the text readers stay
  for the command line.
- `debug.rs` PNG cuts, `tools/snapshot.py`, `tools/showcase.py`: developer
  and marketing tools, not product.
- Done: the pipeline is a library call, `pipeline::mesh` (input, options,
  observer in; mesh and reports out), and the command line a thin layer
  over it. Its output is unchanged, byte for byte, on the five reference
  cases. Not done yet: errors with locations for layers that cannot be
  made valid (the layer report has counts, not places), and a warning
  when the surface holds several separate fluid regions.
- `fan.rs`'s `taper` and the `LayerOffset::Auto` variant: Auto never beat
  Face in the stress test; Node barely helped. Face and Smooth are the
  two worth keeping.

## 3. Decisions and pitfalls from the conversation

- **Licence:** GPL-3.0-or-later, with a contributor licence agreement, so
  the owner can sell commercial licences; a commercial edition with an own
  tet mesher is planned alongside. AGPL was discussed (it covers hosted
  use, which GPL does not, e.g. a SimScale-like service) and deferred; the
  owner can switch future versions while holding all copyright. Never
  accept outside code without the CLA. The repo has not been published.
- **The user's priorities:** quality judged by `checkMesh`
  non-orthogonality and skewness (solver stability first); simple settings
  (one number, the first layer height); work autonomously and commit as you
  go; bring the user in for visual checks; repo text is plain prose for
  outsiders, no mention of nix (it is only how this machine provides
  `cargo` and `tetgen`: `nix-shell -p cargo rustc tetgen`).
- **No more CFD runs for validation** (user's decision): judge mesher
  changes by `checkMesh` on the reference cases and the stress set.
- **Defaults chosen deliberately:**
  - `--layer-offset face`, not `smooth`: smooth wins 23 to 20 on the
    stress set, but together with the hex-face tilt it leaves one bad
    polyhedron next to a stilt fillet on the Ahmed body at 25 degrees with
    a 2 mm first layer (117 degrees, 16 failed pyramids), which is the
    README's own example. The failure is local and chaotic: 35 degrees, or
    a 2.1 mm first layer, are fine. Capping the smoothing tilt did not help.
  - `--noisy-surface` is off by default: it fixes folds on sliver-heavy
    input (364 to 3) but shifts clean CAD remeshes, sometimes for the
    worse. Auto-detection by sliver share does not work (the clean Ahmed
    input has 11% slivers, a marching-tetrahedra blob 0.6%).
  - Feature angle 20 degrees (45 chamfered the Ahmed slant edge and
    changed the flow regime).
  - Inside is the default, `--outside` builds a box as six parts
    (`box_xmin` .. `box_zmax`) so inlet and outlet come out as patches.
- **Pitfalls:**
  - Never take a polygon's winding from its own normal in the dual: faces
    round a tet edge squashed flat on the layer top flip. Wind by the
    ring's turn (sign of the tets' volumes). An open-cell check must sum
    edge *directions*; counting uses misses it.
  - The marching-tetrahedra sliver normals are noise; any test that uses a
    sliver's normal (collapse/smooth vetoes, curvature from angle-weighted
    normals) goes wrong on such input.
  - Averaging vertex normals across sharp edges made the ONERA wing look
    tightly bent everywhere: 2.5 million triangles instead of 110,000 and a
    two-hour hang. Any change to curvature sizing must be checked on ONERA.
  - Stopping layers locally by making triangles unlayered does not work
    on curved creases: the sliding-column and shrink machinery is built
    for flat floors (23 invalid prisms became 492).
  - Merging cells with stuck face pyramids makes badly shaped unions (54
    faces); it is a last resort that often fails.
  - TetGen output differs with round-off in the input: reorder a
    multiplication in the layer code and the tet count changes, and so do
    face-tet counts downstream. Compare quality, not exact counts.
  - ParaView's OpenFOAM reader lists fields in `0/` only after
    `SkipZeroTime = 0` *and* `ReloadFiles(reader)`.
  - Don't rebuild the binary a running script uses; scripts copy it first
    (`MESH_BIN`, `tests/output/stress/mesh-bin*`).

## 4. Known bugs not written down elsewhere

- **The sphere validation case is broken by `--outside`.**
  `validation/sphere-re100/0/{U,p}` set `freestreamVelocity` /
  `freestreamPressure` on a patch called `domain`; meshes now have
  `box_xmin` .. `box_zmax` instead (and an empty `domain` patch), so the
  far field gets no boundary condition. Use a regex patch name such as
  `"(domain|box_.*)"`. The Ahmed and DrivAer cases are internal flow and
  unaffected.
- **The blob and cone regression** with `--outside` (section 1).
- **`--outside` boxes must clear the body:** the box has to contain the
  surface's bounding box strictly in every axis; a box touching the body
  (a ground plane, say) is rejected, not handled.
- **Several fluid regions:** the flood fill starts from one point, so in
  an STL with several disconnected fluid volumes only the one containing
  the chosen point is meshed, silently.
- **Patch types are guessed** on the command line (layered parts become
  `wall`, the rest `patch`; the library takes them per part); OpenFOAM cases need the floor and the like retyped to `wall`
  for wall functions (`validation/run-case.sh` does it for the Ahmed
  floor).
- **`check::check` reports "edge used 4 times, orientation sum 0"** as an
  error; those are valid cells wrapped round a hex edge from both sides.
  `checkMesh` accepts them.

## 5. The OpenFOAM side

I did not work on foamer (`../foamerGo`) in this session, so I cannot say
which of its boundary conditions, numerics or snappyHexMesh settings are
validated; nothing here used snappyHexMesh, MRF, AMI or CHT, and I have no
lessons on those to pass on. Ask the user or read foamer's own history for
that part. What this repository did validate by actual runs, all with
**OpenFOAM v2606 (ESI)**, `simpleFoam`, steady, in parallel:

**Sphere, Re = 100, laminar** (`validation/sphere-re100`): drag within
1.5% of Johnson and Patel; recirculation bubble 25% short on the first
mesh, 4% short after two refinement rounds from the solution.
- BCs: `freestreamVelocity` / `freestreamPressure` on the far field,
  `noSlip` / `zeroGradient` on the sphere.
- Schemes: `cellLimited Gauss linear 1` gradients, `bounded Gauss
  linearUpwind grad(U)` for U, `Gauss linear limited corrected 0.5`
  laplacian, `limited corrected 0.5` snGrad, `wallDist meshWave`.
- Solution: SIMPLEC (`consistent yes`), GAMG for p (rel 0.05), smoothSolver
  for U, 1 non-orthogonal corrector, U relaxed 0.9.

**Ahmed body, 40 m/s, k-omega SST, wall functions**
(`validation/ahmed-body`): body-only drag 0.31 to 0.33 at 25 degrees
against 0.285 measured; a further refinement round did not move it, so
the remaining gap is the steady RANS model, not the mesh. y+ 18 to 148
on the default 2 mm layer, 55 with `--yplus 50`.
- BCs: inlet `fixedValue` U (40 0 0), k 0.06, omega 45; outlet `fixedValue`
  p 0 with `inletOutlet` for U, k, omega; tunnel sides and roof `slip`;
  floor `noSlip` with `kqRWallFunction`, `omegaWallFunction`,
  `nutkWallFunction`; body and stilts the same.
- The inlet turbulence is a guess, not tunnel data: k = 0.06 is about
  0.5% intensity at 40 m/s; where omega = 45 came from is not recorded.
  The drag result did not get a sensitivity check on either.
- Schemes as for the sphere, plus `bounded Gauss upwind` for k and omega.
- Solution as for the sphere, k and omega relaxed 0.7, residual controls
  p 1e-5 and the rest 1e-6 (never reached; runs stop at 3000 iterations
  and the drag oscillates by about 0.05, so report means over the last
  third).

**OpenFOAM lessons from those runs:**
- Forces on the body alone: add a second `forces` function object with
  `patches (body)`; when editing `controlDict` from scripts use a regex or
  `sed`, because `foamDictionary` rewrites the whole file (and raced with
  another script editing it).
- `wallShearStress` and field export come from `simpleFoam -postProcess
  -latestTime -func ...` (`validation/export-fields.sh`).
- `--refine-from` and `--yplus-from` read those exported text files; the
  refinement indicator ignores cells touching walls (their gradient is the
  wall's own shear).
- The DrivAer case was never run: its 11-million-triangle input takes the
  remesher hours (an attempt stopped after eight).
