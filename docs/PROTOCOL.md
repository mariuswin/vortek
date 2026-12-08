# The Vortek protocol

Everything Vortek does goes through one small protocol: commands in, events
out, as JSON. Vortek Studio speaks it (with the engine in the same process),
`vortek protocol` speaks it on standard input and output (for scripts and AI
agents), `vortek serve` speaks it over a WebSocket (for the browser
and the hosted service), and `vortek mcp` offers it as tools of the
Model Context Protocol. The types are in `crates/vortek-protocol`.

Try it:

```sh
vortek protocol <<'EOF'
{"id":1,"command":"open","dir":"/home/me/cases/ahmed"}
{"id":2,"command":"start","job":{"kind":"run"}}
EOF
```

One message per line. Every command carries an `id`; the events it causes
carry it as `reply_to`. Events without `reply_to` come on their own: the case
changed on disk, results of a run going on.

## The case

A case is a folder with a `case.toml`, the truth about it. Clients read the
settings from the file's text (`state.text`); the case model
(`crates/vortek-case`) knows their meaning and defaults. Changes are edits of
that file. The engine writes every OpenFOAM file from it when the case is set
up.

Every state has a `revision`. An edit names the revision it was made on in
`base`; if the file changed since (by hand, in Studio, by another agent), the
edit is rejected rather than overwriting the other change. Get the state again
and make the edit anew. Without `base` an edit applies to whatever is there.

## Commands

| command | fields | answered with |
|---|---|---|
| `open` | `dir`: the case folder, on the machine the engine runs on | `state`, `geometry`, `results` |
| `create` | `dir`: a folder without a case, `files`, `around`: a box this many times the geometry's size, or `null` for flow inside | as `open`, or `rejected` |
| `get_state` | | `state` |
| `get_geometry` | | `geometry` |
| `get_results` | | `results` |
| `edit` | `base`, `edits`: a list, applied all or none | `state` or `rejected` |
| `replace` | `base`, `text`: the whole `case.toml` | `state` or `rejected` |
| `start` | `job` | `job_started`, `job_*` events, `job_finished` |
| `stop` | | the job's `job_finished` |
| `get_mesh` | | `mesh` |
| `get_cut` | `axis` (0 x, 1 y, 2 z), `position` | `cut` |

Edits; keys go from the top of `case.toml`, values are TOML as written in
the file (so a string carries its quotes):

```json
{"op":"set","keys":["run","iterations"],"value":"3000"}
{"op":"set","keys":["boundary","inlet","velocity"],"value":"\"(40 0 0) m/s\""}
{"op":"set_table","keys":["boundary","outlet"],"entries":[["type","\"pressure-outlet\""]]}
{"op":"remove","keys":["run","processes"]}
```

A new case takes its geometry files by name, with either a `path` on the
engine's machine or the `data`, base64 (a browser's upload). Through `vortek
serve` both the folder and the paths have to lie in the folder it serves.

```json
{"id":1,"command":"create","dir":"duct","around":null,
 "files":[{"name":"duct.stl","path":"/data/duct.stl"},{"name":"lid.stl","data":"c29saWQgbGlk..."}]}
```

Jobs, one at a time:

```json
{"kind":"mesh"}
{"kind":"setup","force":false}
{"kind":"run"}
{"kind":"refine","factor":2.0,"yplus":null,"map":true,"then_run":true}
```

`setup` keeps files changed by hand unless `force`; `run` sets the case up
first the same way, so a client need not.

The engine reads a mesh for `get_mesh` and `get_cut` from a compact file it
writes when meshing (`.vortek/mesh.view`), and lets it go when nobody has
asked for a minute; a client asks for one cut at a time, the next when the
last has come. A `run` goes on from the
latest saved time; `stop` ends it, and the next `run` goes on again.

## Events

| event | fields |
|---|---|
| `state` | `dir`, `name`, `revision`, `text` (the `case.toml`), `problem` (why the case cannot be meshed, if so), `parts` (every part a condition can be set on), `sizes` (what the mesher derives, in metres, by name) or `sizes_problem`, `sizes_warning` (what is off about them, if anything), `bad_faces` (of the mesh, if any), `cells` (of the mesh, if any), `job` (running, if any) |
| `geometry` | `parts`, `points`, `triangles`, `triangle_part`, `domain_box` (lowest and highest corner of the box round the geometry, if any) |
| `mesh` | the boundary faces: `patches`, `points`, `face_start`, `face_points` (face `i` is `face_points[face_start[i]..face_start[i+1]]`), `face_patch`; `cells`, `bounds`, and `bad`: the worst faces, `position` and `angle` (none for a face failing the pyramid test) |
| `cut` | `axis`, `position`, `points` (in the plane: the two axes after `axis` in turn), `segments` (pairs of points), `cell_start` (cell `i`'s segments are `segments[cell_start[i]..cell_start[i+1]]`), `cell_kind` (0 hex, 1 layer, 2 polyhedron; +64 next to a face over 70 degrees, +128 next to one failing the pyramid test) |
| `results` | `steps` (time and initial residuals per field), `forces` (per `[forces.<name>]`: `patches`, `summary` with `cd`, `cl`, their means over the last third and the range of Cd, and the history as `columns` and `rows`) |
| `rejected` | `reason` |
| `job_started` | `job` |
| `job_stage` | `stage`: "wall", "layers", "hex core", ..., "solver" |
| `job_log` | `line` of the job's report |
| `job_progress` | `step`: `time` and `residuals` of one time step |
| `job_finished` | `job`, `ok`, `summary` (or why it failed) |

A typical agent loop: `open`, read `state` (parts without a condition show
in `parts` but not in the case's `[boundary]` tables), `edit` until the case
says what is wanted, `start` mesh, setup and run, follow `job_progress`, and
read `results` at the end.
