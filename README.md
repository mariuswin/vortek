# Vortek

A CFD suite built on OpenFOAM: geometry in, mesh, set-up, run and results
out, from a small native client (also in the browser) and a command line.

Early development. [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) describes
the design and the decisions behind it.

## Layout

| path | contents |
|---|---|
| `crates/vortek-foam` | OpenFOAM input and output; so far a lossless dictionary parser and editor |
| `crates/vortek-case` | the case model: `case.toml` read and edited without losing comments, values with units, boundary conditions in physical terms |
| `docs/ARCHITECTURE.md` | the design |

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

Proprietary, all rights reserved; see [LICENSE](LICENSE).
