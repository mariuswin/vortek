# Vortek architecture

Vortek is a CFD suite built on OpenFOAM. It takes geometry and turns it into a mesh, a set-up case, a
run and results, all from one small program: a graphical client and a command line. It is meant to
stay small, so every feature has to earn its place. ParaView remains the tool for deep
post-processing, and the generated OpenFOAM case stays a plain case that runs without Vortek.

This document records the decisions taken so far and the reasons for them. Where something is
planned rather than built, it says so.

## Goals

- **One workflow for beginners and experts.** Beginners never have to open a dictionary. Experts
  can open and edit any generated file, and Vortek keeps their edits (see
  [Manual edits](#manual-edits)).
- **A fast, minimal client.** It runs natively on Linux, and the same client runs in the browser
  for the hosted service.
- **A command line** that does everything the client does, for scripts and clusters.
- **The poly-hexcore mesher** ([hexcoremesher](../hexcoremesher)) as the default mesher.
  Refinement from a solution (mesh, run, refine, run) is a first-class loop, not a script.
- **Determinism.** The same inputs give byte-identical generated files. Caching and edit detection
  both depend on it.

**Not goals:** an own solver, a general post-processor, CAD modelling, or support for every
OpenFOAM fork.

## Decisions

| Decision | Why |
|---|---|
| **One language: Rust** | The mesher is Rust. One Cargo workspace lets the client, server and CLI share the case model and the mesher. The client also compiles to WebAssembly. |
| **foamer's Go code is ported, not wrapped** | foamer was Vortek's predecessor, written in Go and not part of this repository. It is about 4,000 lines, mostly string templates and a filename parser that is being replaced. What carries over is the OpenFOAM knowledge, not the code. An earlier Rust version of foamer exists, but the Go code is a later port of it with fixes added (AMI through `createPatch`, MRF repairs, gap and curvature refinement), so Go is the reference. |
| **A case file replaces filename conventions** | Patch types and boundary values encoded in STL names were ambiguous (substring matching, accidental multi-region cases). Names stay names; settings live in `case.toml`. |
| **Client: egui + wgpu** | Immediate-mode UI with one code base for native and browser (WebGPU, with WebGL2 fallback). The 3D viewport is a plain wgpu render pass, and the licence is permissive. It is not a web app wrapped in a desktop shell: in the browser it draws into a single canvas. |
| **OpenFOAM ESI (openfoam.com) only** | Both predecessor tools and all validation runs use ESI (v2606). The Foundation release renamed files and replaced solvers with modules. |
| **OpenFOAM and long jobs run as separate processes** | This keeps a clean GPL boundary, means a crash never takes the client down, makes cancel just a kill, and lets the same path run jobs locally, in a container or on a remote machine. |

## Overview

```
browser client (wasm) ──websocket──┐
                                   ▼
native client (Linux) ──local───► vortek server ──job queue──► workers
                                   │  engine: case model,       hexcore mesher, OpenFOAM
                                   │  pipeline, edit tracking   (separate processes,
vortek CLI ────────────────────────┘                             sandboxed when hosted)
```

The engine speaks one protocol, commands in and events out, whether it runs in the same process as
the native client or behind a WebSocket for the browser. The native client starts a local server
and talks to it like the browser does, so there is a single code path. The pure parts (case model,
validation, the mesher's derived sizes) also compile into the WebAssembly client, so feedback while
typing is instant in the browser too.

## Components

The crates of this workspace:

| Crate | Contents |
|---|---|
| `vortek-foam` | OpenFOAM input and output: a lossless dictionary parser and editor, a dictionary writer, the patch list of a mesh (built). Readers for `polyMesh` and fields are planned. |
| `vortek-case` | The case model: `case.toml`, validation, units, the high-level boundary conditions. Saving keeps the user's comments and layout (built). |
| `vortek-engine` | The pipeline (built): geometry, meshing through the mesher library, the physics template (incompressible, one region) that turns the case model into OpenFOAM files, keeping hand edits, running the solver through generated `Allrun` scripts with live residuals. Planned: stage caching. The physics template may become a crate of its own when there are several. |
| `vortek-protocol` | The command and event protocol: the types and their JSON, nothing else, so it also compiles to WebAssembly (built; see [PROTOCOL.md](PROTOCOL.md)). |
| `vortek-service` | The engine as a service (built): one open case, commands in, events out, jobs on their own threads, `case.toml` watched for changes by hand. Studio runs it in the same process; `vortek serve` puts it behind a WebSocket, single user, the self-hosted mode. |
| `vortek-server` | `vortek serve` (built): the service behind a WebSocket, the cases the folders under the root, the address with a token as with Jupyter. |
| `vortek-mcp` | `vortek mcp` (built): the protocol as tools of the Model Context Protocol, for AI agents; jobs are waited for with a tool, and their stream is kept in a journal between the calls. |
| `vortek-cli` | The `vortek` command (built): `init`, `check`, `mesh`, `setup`, `run`, `all`, `refine`, `report`, `protocol` (on standard input and output, or over a WebSocket with `--connect`), `serve`, and `mcp`. |
| `hexcoremesher` | The poly-hexcore mesher (built): a library and a command of its own, a member of this workspace (see [Mesher integration](#mesher-integration)). |

Separate, closed-source repositories:

- **Vortek Studio**, the egui application (built, native; `studio/`, checked out inside this
  folder but ignored by it): the geometry in 3D coloured by boundary condition, picking parts to
  set their conditions, the case's values edited in place, mesh, set-up, run and refinement with
  live residuals and forces. It talks to the engine only through the protocol, so the WebAssembly
  build only needs another connection.
- **A private repository for the hosted service**: accounts, multi-tenancy, billing, usage
  metering, sandboxed workers and deployment. It builds on the crates here.

## The case file

`case.toml` is the single source of truth. The client and the CLI both edit it, and the OpenFOAM
case is generated from it the way a build produces output.

```toml
[geometry]
files = ["geometry/ahmed.stl"]   # every solid in the STL is a part

[mesh]
mesher = "hexcore"               # or "snappy"
first_layer_height = "1 mm"
layers = { count = 5, on = ["body", "stilts"] }

[physics]
time = "steady"
turbulence = "kOmegaSST"
fluid = "air"

[boundary.inlet]
type = "velocity-inlet"
velocity = "40 m/s"

[boundary.body]
type = "wall"
report = ["forces"]
```

- **Boundary conditions are high level** ("velocity inlet", "pressure outlet", "wall", "slip").
  The physics template turns them into the per-field OpenFOAM conditions.
- **Values carry units.** foamer's unit parsing survives as value syntax (`"10 l/min"`,
  `"0.3 m3/h"`, `"20 C"`).
- **Vortek never deletes or moves the user's geometry files.**

## Pipeline

The pipeline is a chain of stages. Each stage is cached by a hash of its inputs, which works
because every stage is deterministic.

```
geometry ─► mesh ─► setup ─► run ─► results
              ▲                        │
              └──── refine from run ───┘
```

| Stage | Inputs | Output |
|---|---|---|
| geometry | STL files, transforms | named parts |
| mesh | parts, mesh settings, optionally a refinement field from a run | `constant/polyMesh` |
| setup | case file, the mesh's actual patch list, expert overrides | `system/`, `constant/` (not the mesh), `0/` |
| run | setup, mesh | time directories, logs, residuals |
| results | run | extracted surfaces, cuts, force coefficients |

So changing an inlet velocity re-runs setup but not the mesh, while changing the first layer
height invalidates everything from the mesh on.

Fields are generated after meshing, against the real patch list. That is foamer's key lesson:
patches made during meshing (region interfaces, AMI pairs) do not exist in the input geometry.

## Manual edits

Experts may edit any generated file, and those edits must survive.

**Built so far (the simple version):** Vortek keeps a hash of every file it wrote. A file changed
since is kept as it is and reported (`vortek setup --force` replaces it). Overrides in `case.toml`
are applied on every set-up, and files can be handed over (`manual`) or switched off (`removed`).
The rest of the design below is planned ([TODO.md](TODO.md)).

The full mechanism:

1. **Record what was written.** Every generation writes `.vortek/manifest` with each generated
   file's path and the hash of its content. It also keeps a copy of that content as the reference.
   Vortek only ever writes files listed in the manifest. Files an expert adds (a `topoSetDict`, a
   function object) are never touched.
2. **Detect.** Before regenerating or running, Vortek compares the hashes on disk with the
   manifest. The client watches the files and notices edits live.
3. **Understand the edit, not the text.** An edited file is compared with its reference as a
   dictionary tree, giving key-level changes such as
   `relaxationFactors/equations/U: 0.7 -> 0.5`. Changes to comments or layout alone are not edits.
   A file that no longer parses stops the pipeline with the file, line and column.
4. **Adopt.** The changes are written into `case.toml` as overrides, automatically and reported
   loudly. Nothing is lost, and every later generation applies them:

   ```toml
   [openfoam.overrides."system/fvSolution"]
   "relaxationFactors/equations/U" = "0.5"

   [openfoam.overrides."0/U"]
   "boundaryField/inlet" = "{ type timeVaryingMappedFixedValue; offset (0 0 0); }"

   [openfoam.files]
   "system/fvSchemes" = "manual"   # handed over: Vortek never writes this file again
   ```

5. **Show it.** The client marks a setting that is overridden, for example "inlet: overridden by
   an expert edit", with a button to drop the override.
6. **Offer three levels of escape:** override single keys, hand over whole files, or detach the
   case entirely. The case is always a plain OpenFOAM case with an `Allrun`.
7. **Watch outputs too.** If `polyMesh` or the time directories change outside Vortek (someone ran
   `topoSet`, `createPatch` or `renumberMesh`), the mesh is marked as externally modified. It is not
   re-meshed without asking, and results that depend on it are marked stale.

In the browser there are no files to watch. The built-in dictionary editor writes overrides
directly, through the same mechanism.

This rests on the dictionary parser in `vortek-foam`. It reads every dictionary of the OpenFOAM
tutorials and prints each one back byte for byte, keeping comments, `#include` and the other
directives, `$variables`, regular-expression keys and `#{ ... #}` code blocks. It also edits a
dictionary in place (set or remove a key) and leaves the rest of the file as it was. Scripts that
edit dictionaries with `foamDictionary` rewrite the whole file, so Vortek does not use it.

## Client

The 3D viewport is the centre of the client, with five slim panels: **Geometry, Mesh, Physics, Run,
Results**.

- **Parts are picked in 3D.** Click a part to give it a boundary condition. This is what replaces
  the filename convention in daily use.
- **Feedback is immediate.** The mesher's derived sizes (wall cell, layer stack, levels) update
  while the first layer height is typed. Residuals and forces plot live during a run.
- **Results:** contours on surfaces and cut planes, plus force and residual plots. Anything deeper
  goes to "Open in ParaView".
- **Look:** a custom theme, light and dark, one accent colour, and as few modal dialogs as
  possible. egui's default look is a developer tool's, so the theme is designed on purpose, early.

The browser never receives whole volume meshes or fields. The engine extracts what is being viewed
(surfaces and cuts, simplified and compressed) and sends only that.

## Command line

`vortek init | check | mesh | setup | run | refine | report | all | protocol | serve | mcp`

The command line works on the same `case.toml`, so a case set up in the client runs headless on a
cluster. Every command can print JSON for scripts. The command line is its own binary, without
graphics dependencies.

## Hosted service and self-hosting

- **Self-hosting:** `vortek serve` on a Linux machine with OpenFOAM, used from a browser or the
  native client.
- **Hosted service:** adds accounts, project storage, a job queue, sandboxed compute workers and
  billing. These parts live in the private repository.

**Security.** OpenFOAM cases can run arbitrary code: `#codeStream`, `coded` boundary conditions and
`systemCall` compile and run code on the machine that reads the case. Since experts may edit any
file, every hosted job runs in its own sandbox: a micro-VM or gVisor container with no network and
with resource limits. OpenFOAM's system operations are disabled by default.

## OpenFOAM target and physics

- **Target:** ESI OpenFOAM, developed against v2606. The minimum version is still to be fixed
  (`curvatureLevel` in snappyHexMesh needs a fairly recent release).
- **First scope:** incompressible flow in one region, steady and transient (`simpleFoam`,
  `pimpleFoam`).
- **Validated templates first.** The physics templates start from the set-ups the mesher was
  validated with on v2606:
  - laminar flow round a sphere at Re = 100: drag within 1.5% of the literature;
  - the Ahmed body with k-omega SST and wall functions.

  foamer's numerics and boundary values were never checked against runs, so none of them becomes a
  default without one.
- **Later:** MRF, AMI and conjugate heat transfer go through a snappyHexMesh backend, because the
  poly-hexcore mesher does not make cell zones or several regions yet. foamer's meshing sequence
  (feature extraction, background mesh, parallel snappy, a separate layer pass, `createPatch`,
  `splitMeshRegions`) is the starting point. Its thermal and multiphase output is rewritten, not
  ported.

## Mesher integration

The mesher is a library with one entry point, `hexcoremesher::pipeline` (in
[hexcoremesher](../hexcoremesher)); its command line is a thin layer over it.

- **`pipeline::mesh(input, workdir, observer)`:** the surface with its parts, the domain (inside
  the surface, or a box around it) and the options go in. The mesh, the derived sizes, the report
  of each step and the quality numbers come out.
- **An `Observer`** sees each step start and end, gets the report lines the command line prints,
  and can cancel between steps.
- **Patch types per part** (`patch`, `wall`, `symmetry`) from the caller. Parts not named are
  guessed.
- **Refinement and y+ input in memory:** per cell of the previous run, its centre, volume and
  `|grad U|`, and the wall shear stress per wall face, as Vortek reads them from the run. The
  indicator logic stays in the mesher.
- **`pipeline::plan`:** the settings and derived sizes for a bounding box without meshing. It
  touches no files, threads or processes, so the client can call it on every keystroke, in the
  browser too.
- **Errors:** a `MeshError` enum. A leak in the surface carries the point the flood fill escaped
  to.

Still missing in the mesher:

- errors with locations for layers that cannot be made valid (its layer report has counts, not
  places);
- a warning when the surface holds several separate fluid regions (only the one holding the fluid
  point is meshed).

In the product the mesher still runs as a child process, because it is beta software. It no
longer needs TetGen: its own tet mesher fills the gap by default (TetGen only with
`HCM_TET=tetgen`, for comparison), in both the open-source and the hosted editions.

## Licensing and repository rules

- **The core is open source under MIT OR Apache-2.0**: every crate in this repository, the mesher
  included. The same code also runs as a hosted, commercial service; the permissive licences allow
  that without any obligation to publish the service's own code.
- **Vortek Studio and the hosted service's private parts are closed source**, in their own
  repositories, built on the crates here.
- **Dependencies must be permissive** (MIT, Apache-2.0, BSD, ISC, Zlib, MPL-2.0). `deny.toml`
  enforces this: no GPL, LGPL or AGPL code is linked.
- **OpenFOAM is GPL and only ever runs as a separate program.** It is never linked into Vortek.
  If a self-hosting bundle ships OpenFOAM, its source goes with it.
- **TetGen is AGPL.** It is never linked; the mesher can start it as an external program for
  comparison only (see above). The hosted service must not install it.
- **"OpenFOAM" is a trademark of OpenCFD Ltd.** The product may say "uses OpenFOAM®" with the
  usual non-endorsement notice, but never carry the name.
- **Nothing secret goes into git history:** no keys, customer data or internal figures. Secrets
  come from the environment.

## Roadmap

0. **Foundation:** this workspace and the dictionary parser (done). Then `case.toml`, the foamer
   port onto the validated templates, the mesher as a library, edit tracking, and the command line
   end to end.
1. **Native client on Linux:** the viewport, picking parts for boundary conditions, live residuals,
   and the refinement loop.
2. **`vortek serve`:** the browser client is the WebAssembly build. This tests the protocol under
   real conditions.
3. **Hosted service:** accounts, sandboxed workers, storage and billing.

## Open questions

- Default inlet turbulence. The Ahmed values (k = 0.06, omega = 45) were guesses. A default derived
  from an intensity and a length scale based on the geometry is needed.
- The minimum ESI OpenFOAM version to support.
