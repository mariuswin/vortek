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
- **The client's side:** a file watcher, overridden settings marked in the
  panels with a way to drop the override, and an editor for dictionaries
  that writes overrides directly (the browser has no files to edit).

## Pipeline

- **Cache stages by their inputs** (the mesh by geometry and mesh
  settings, the set-up by everything else), so `vortek all` repeats only
  what changed.
- **Run the mesher in a child process** (a hidden `vortek` subcommand),
  for crash isolation and cancelling; today it runs inside `vortek`.
- **Refinement from a solution as one command** (`vortek refine`): read
  `C`, `V` and `grad(U)` from the run (write them with a function object),
  pass them to the mesher (`pipeline::Refinement`), mesh, set up, run.
  The same for sizing the first layer from y+.
- **Forces and other reports** from the case (`report = ["forces"]` on a
  boundary), with reference values derived from the geometry.
- **Results:** read fields (binary as written), extract surfaces and cuts
  for the client, force coefficients and residuals as series.

## Physics

- Validate the transient template (`pimpleFoam`) against a reference case.
- A principled default for inlet turbulence (today 1 % and 1 % of the
  geometry outside, 5 % and 7 % of the smallest extent inside).
- MRF, AMI and conjugate heat transfer through a snappyHexMesh backend,
  starting from foamer's meshing sequence.

## Mesher (in its own repository)

- Errors with the places where layers cannot be made valid.
- A warning when the surface holds several separate fluid regions.
- The own tet mesher in place of TetGen.
