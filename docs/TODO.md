# To do

Larger pieces that are planned but not built, roughly in the order they
are needed. Smaller things live next to the code they concern.

## Edits to generated files (beyond the simple version)

Today ([`tracking`](../crates/vortek-engine/src/tracking.rs)): Vortek
remembers a hash of every file it wrote. A file changed since is kept as
it is and reported; `--force` replaces it. Overrides written into
`case.toml` by hand are applied on every set-up, and files can be handed
over (`manual`) or switched off (`removed`). The full design
([ARCHITECTURE.md](ARCHITECTURE.md#manual-edits)) adds:

- **Adopting edits by themselves.** Keep a copy of every file as written
  (`.vortek/generated/`), compare an edited file with it entry by entry
  (`vortek_foam::dict::diff`), and write the changes into
  `[openfoam.overrides]` of `case.toml`. Then a hand edit survives a
  regeneration and the generator's own changes still arrive, instead of
  the whole file being frozen.
- **Directives and other items without a key** as overrides: `diff` keys
  them by their text (`#includeFunc streamlines`); `set` and `remove` need
  to accept such paths.
- **A journal for interrupted writes**, so a crash halfway through a
  set-up is not mistaken for hand edits next time.
- **Watching the mesh and results:** a `polyMesh` changed outside Vortek
  (`topoSet`, `createPatch`, `renumberMesh`) marks the mesh as external, so
  it is not meshed over without asking; results of an older set-up are
  marked stale.
- **Files no longer generated** (the physics changed): remove them if
  untouched, report them if edited.
- **The client's side:** `case.toml` is watched (changed by hand, the
  client follows); left are overridden settings marked in the panels with
  a way to drop the override, and an editor for dictionaries that writes
  overrides directly (the browser has no files to edit).

## Pipeline

- **Cache stages by their inputs** (the mesh by geometry and mesh
  settings, the set-up by everything else), so `vortek all` repeats only
  what changed.
- **Run the mesher in a child process** (a hidden `vortek` subcommand),
  for crash isolation and cancelling; today it runs inside `vortek`.
- **Refinement:** `vortek refine` does one round (export, mesh, set up,
  map, run). Left: several rounds in one go, stopping when the forces
  stop changing.
- **Mapping on any re-mesh**, not only in `vortek refine`: keep the last
  result aside instead of deleting it, map it at the start of the next run
  (`mapFieldsPar` for large meshes), and skip that when the patches or the
  physics changed. Measured on the sphere: 137 iterations from scratch,
  124 from the mapped solution, a third less linear-solver work, the same
  drag.
- **More reports:** probes, y+ per patch, flow rates through patches.
- **Results for the client:** fields are read (ascii and binary); left is
  extracting surfaces and cuts, and residual histories as series.

## Client

- **Results in the view:** pressure and velocity on the walls, a cut
  plane through the domain (fields are read already; surfaces and cuts
  need extracting from the mesh), y+ on the walls.
- **The mesh in the view:** the wall mesh and a cut through the cells,
  coloured by kind (hex, layer, polyhedron).
- **Open and new:** a case chooser and `init` in the window (today the
  case comes from the command line).
- **Several rounds of refinement** with their forces side by side.
- **Studio in the browser:** the WebAssembly build, connecting to
  `vortek serve`.

## Physics

- **Layers from the physics, not the user:** the user chooses wall
  functions or a wall-resolved approach, nothing else. A first run meshes
  with few layers and wall functions; its fields and y+ then size the
  cells and the layer stack of the refined run (the y+ sizing of
  `vortek refine` is a start), with the counts the literature recommends
  for each approach.
- Validate the transient template (`pimpleFoam`) against a reference case.
- A principled default for inlet turbulence (today 1 % and 1 % of the
  geometry outside, 5 % and 7 % of the smallest extent inside).
- MRF, AMI and conjugate heat transfer through a snappyHexMesh backend,
  starting from foamer's meshing sequence.

## Mesher (in its own repository)

- Refinement from a solution on the Ahmed body now meshes at every
  factor tried (1.8 to 2.5) without failed pyramids. Left: degenerate
  layer-top triangles where a stilt meets the body (the mesher's
  docs/HANDOFF.md).
- Errors with the places where layers cannot be made valid.
- A warning when the surface holds several separate fluid regions.
- Better polyhedra from the own tet mesher (now the default): Voronoi
  faces in the transition region and points mirrored across the hex
  faces, where nearly all the non-orthogonality is.
- Run the mesher in the process instead of as a child, once it has seen
  more cases; it no longer needs TetGen.

## Running

- The collated file format (one file per field instead of one per
  processor) for the hosted workers; ParaView's built-in reader cannot
  read it, so not on the desktop.
- Mapping a refined case runs `mapFields` in serial when the old and new
  cases are decomposed differently (`mapFieldsPar` needs the same number
  of pieces); for big meshes, redistribute the old result first.
