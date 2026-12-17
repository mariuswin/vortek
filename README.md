# Vortek

A CFD suite built on OpenFOAM: geometry in, mesh, set-up, run and results
out, from a small native client (also in the browser) and a command line.

Early development. [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) describes
the design and the decisions behind it.

## Trying it

```
cargo build --release
vortek init mycase body.stl --around 4     # a folder with the geometry and a case.toml
# fill in case.toml: boundary conditions, fluid, first layer height
vortek check mycase                        # patches, conditions, the sizes the mesher derives
vortek all mycase                          # mesh, set up, run
```

[docs/CASE.md](docs/CASE.md) walks through a first case and lists every
setting of `case.toml`, its default, and how the mesh sizes follow from
the layers.

`vortek mesh`, `vortek setup` and `vortek run` do the steps one by one.
`vortek refine` makes the mesh finer where the solution needs it, starts
from the old solution mapped onto the new mesh, and runs again (`--yplus
50` also sizes the first layer from the wall shear). Drag and lift come
from `[forces.<name>]` tables in `case.toml`; `vortek report` shows them.
Meshing needs nothing else (the mesher has its own tet mesher; TetGen is
only used if asked for with `HCM_TET=tetgen`). Running needs OpenFOAM (ESI,
openfoam.com): its solvers on the `PATH`, or the `openfoam` launcher.

The case folder is a plain OpenFOAM case, and Vortek runs it the way a
tutorial would: the set-up writes `Allrun.pre` and `Allrun` in OpenFOAM's
style (its RunFunctions), and `vortek run` runs `./Allrun`, which works
without Vortek too. With more than one process the mesh is decomposed in
parallel (`redistributePar`), the cells are renumbered, a steady run starts
from a potential flow, and the results stay decomposed: open `case.foam`
in ParaView with Case Type "Decomposed Case". Vortek runs one process per
50,000 cells, at most the machine's physical cores (`[run] processes`
sets it).

Files Vortek generated and you changed by hand are kept as they are
(`vortek setup --force` replaces them). To make a change that lasts
through every set-up, put it in `case.toml`:

```toml
[openfoam.overrides."system/fvSolution"]
"relaxationFactors/equations/U" = "0.7"
```

## Vortek Studio

Vortek Studio, the graphical client, is not part of this repository: it is
a separate, closed-source product that builds against the crates here and
talks to the engine through the protocol described below. Everything Studio
does, the command line, the protocol and the MCP server do too.

Vortek Studio shows the geometry in 3D, coloured by boundary condition.
Click a part to set its condition; the few values most cases need are on
the left, the rest under **More** (they go straight into `case.toml`,
comments kept). **Mesh**, then **Run** (which sets the case up), from the
top; residuals and forces appear below once there is a run, and a click
on the status shows the log. Once meshed, **Mesh** over the view shows the
mesh: its boundary faces, and a cut through the cells along x, y or z,
coloured by kind (hex, layer, polyhedron); cells OpenFOAM would complain
about are orange (a face over 70 degrees) or red (a failed pyramid), and
the Mesh panel steps through the worst of them. The case's name at the top left is its menu:
**New Case…** takes STL files and makes the case (on a folder without one,
Studio offers it at once), **Open Case…** opens another. It needs a GPU
with Vulkan, Metal, DirectX 12 or OpenGL. File dialogs come from the
desktop's xdg-desktop-portal on Linux; files dropped on the window do not
arrive under Wayland yet.

## Scripts and agents

Studio does everything through a small protocol, JSON commands in and
events out, and `vortek protocol` offers the same on standard input and
output, one message per line:

```
vortek protocol
{"id":1,"command":"open","dir":"/home/me/mycase"}
{"id":2,"command":"edit","edits":[{"op":"set","keys":["run","iterations"],"value":"3000"}]}
{"id":3,"command":"start","job":{"kind":"run"}}
```

[docs/PROTOCOL.md](docs/PROTOCOL.md) lists the commands and events.

AI agents can also have Vortek as their tools, speaking the Model Context
Protocol on standard input and output:

```
vortek mcp
```

They get `open_case`, `edit_case`, `start_job`, `wait_job`, `get_results`
and the rest as MCP tools; long jobs are waited for with `wait_job`, which
answers with the job's stage, the latest time step and recent report lines
while it works.

## Layout

| path | contents |
|---|---|
| `crates/vortek-foam` | OpenFOAM input and output: a lossless dictionary parser and editor, a dictionary writer, the patch list of a mesh |
| `crates/vortek-case` | the case model: `case.toml` read and edited without losing comments, values with units, boundary conditions in physical terms |
| `crates/vortek-engine` | the pipeline: geometry, meshing through the poly-hexcore mesher, the OpenFOAM set-up, keeping hand edits, running the solver |
| `crates/vortek-protocol` | the protocol between clients and the engine: commands, events, their JSON |
| `crates/vortek-service` | the engine as a service: one case, commands in, events out |
| `crates/vortek-server` | `vortek serve`: the service behind a WebSocket, for a browser |
| `crates/vortek-mcp` | `vortek mcp`: the protocol as tools of the Model Context Protocol, for AI agents |
| `crates/vortek-cli` | the `vortek` command |
| `hexcoremesher` | the poly-hexcore mesher (octree hex core, prism layers, polyhedral transition), a library and a command of its own; see its [README](hexcoremesher/README.md) |
| `docs/CASE.md` | the case file: a first case, every setting |
| `docs/ARCHITECTURE.md` | the design |
| `docs/PROTOCOL.md` | the protocol |
| `docs/TODO.md` | what is planned next |

## Building

A recent stable Rust toolchain:

```
cargo test --release
```

The dictionary parser has an extra test that reads every dictionary of the
OpenFOAM tutorials and checks that it prints back unchanged. It runs when
`FOAM_TUTORIALS` is set (it is, in a shell with OpenFOAM sourced), or
when `VORTEK_FOAM_CORPUS` names one or more folders (separated by `:`).

## Licence

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE))
- MIT license ([LICENSE-MIT](LICENSE-MIT))

at your option. This covers every crate here, the mesher included.

Unless you explicitly state otherwise, any contribution intentionally
submitted for inclusion in the work by you, as defined in the Apache-2.0
license, shall be dual licensed as above, without any additional terms or
conditions.

OpenFOAM is GPL licensed and only ever runs as a separate program; it is
never linked into Vortek. The test geometries under
`hexcoremesher/tests/reference/geometries` keep the terms of their sources
(see the README there).
