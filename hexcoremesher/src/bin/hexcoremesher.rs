//! The mesher, from the command line: one closed surface in, an OpenFOAM
//! mesh out.
//!
//!     hexcoremesher <surface.stl> [first_layer_height] [options]
//!
//! `hexcoremesher --help` lists the options. The surface is an STL file
//! (ascii or binary, plain or gzipped); in a checkout of the repository it
//! can also be the name of a reference geometry in
//! `tests/reference/geometries`, e.g. `sphere` or `simpleCar`. The first
//! layer height defaults to 1/250 of the body size; everything else comes
//! from the defaults in `MeshSettings`.
//!
//! By default the flow is inside the surface (a duct, a manifold, a tunnel
//! or box round a model): the mesher finds a point in the fluid itself, by
//! sampling and ray casting, and meshes the region around it. Bodies inside
//! an outer surface are fine: the fluid is what lies inside the outer
//! surface and outside them. For flow round a body, `--outside` builds a
//! box round it, given by two corners or as a factor of the body size; its
//! six sides become the patches `box_xmin` ... `box_zmax`. With `--tet
//! tetgen` the gap is filled by TetGen instead of our own tet mesher; it has
//! to be on the PATH then, or named by the TETGEN environment variable.
//!
//! Output goes to `<name>/` in the current folder (`examples/mesh.rs`, the
//! same program for development, uses `tests/output/<name>/`), or to the
//! folder given with `-o`:
//!
//! - `mesh/`       the OpenFOAM case (open `mesh/case.foam` in ParaView,
//!                 or run `checkMesh` inside `mesh/`); the field
//!                 `cellKind` says which cells are hexes (0), layers (1)
//!                 and polyhedra (2)
//! - `wall.png`    the remeshed wall
//! - `parts_*.png` cuts through the pieces before they are joined: hex core
//!                 blue, prism layers red, tets of the gap green
//! - `mesh_*.png`  the same cuts through the finished mesh

use hexcoremesher::pipeline::{self, MeshError, MeshInput, Outside, Print, Refinement, YPlusSizing};
use hexcoremesher::refine::{CellSamples, WallShear};
use hexcoremesher::{debug, foam, layers, stl, tetfill};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// The options, for `--help`.
pub const USAGE: &str = "\
usage: hexcoremesher <surface.stl> [first_layer_height] [options]

Meshes the flow inside a closed surface (or round it, with --outside): a hex
core, prism layers on the walls and polyhedra between them, written as an
OpenFOAM case. The first layer height defaults to 1/250 of the body size.

options:
  -o, --output DIR          write the case to DIR (default: ./<name>)
      --out NAME            name of the output folder (default: the file's)
      --outside X,Y,Z X,Y,Z flow round the surface, in a box with these corners;
                            its sides become patches box_xmin ... box_zmax
      --outside F           the same in a cube F times the body size
      --inside X,Y,Z        a point in the fluid (default: found by itself)
      --layers A,B          prism layers only on these parts (STL solids;
                            default all, but not the --outside box)
      --bare-coarsening N   walls without layers N octree levels coarser
      --layer-offset M      face, node or smooth (default face)
      --noisy-surface       for scanned or iso-surface STLs full of slivers
      --tilt X              tilt of hex faces at level steps (0.25)
      --gap-tilt X          tilt of hex faces towards the polyhedra (0.4)
      --peel N              hex cells kept free next to the layers
      --refine-from RUN     refine from a first OpenFOAM run (see README)
      --refine-factor F     cell count growth when refining (2)
      --yplus-from RUN      size the layers for a target y+ from a run ...
      --yplus Y             ... with this y+
      --tet M               tet mesher for the gap: own (default) or tetgen
      --no-optimise         skip the quality pass
  -h, --help                this text
  -V, --version             the version

TetGen must be on the PATH (or named by the TETGEN environment variable).
";

fn main() {
    if let Err(e) = run(Path::new(".")) {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}

/// The whole program; cases go to `default_root/<name>` unless `-o` says
/// otherwise.
pub fn run(default_root: &Path) -> Result<(), Box<dyn std::error::Error>> {
    // Positional arguments, and the point for internal flow.
    let mut args: Vec<String> = Vec::new();
    let mut inside: Option<[f64; 3]> = None;
    let mut skip_optimise = false;
    let mut peel: Option<u32> = None;
    let mut layer_parts: Option<Vec<String>> = None;
    let mut outside: Option<Outside> = None;
    let mut bare_coarsening: Option<u32> = None;
    let mut out_name: Option<String> = None;
    let mut tilt: Option<f64> = None;
    let mut gap_tilt: Option<f64> = None;
    let mut layer_offset: Option<layers::LayerOffset> = None;
    let mut noisy_surface = false;
    let mut tet_mesher: Option<hexcoremesher::settings::TetMesher> = None;
    let mut output: Option<PathBuf> = None;
    let mut refine_from: Option<std::path::PathBuf> = None;
    let mut refine_factor = 2.0;
    let mut yplus_from: Option<std::path::PathBuf> = None;
    let mut yplus: Option<f64> = None;
    let mut it = std::env::args().skip(1);
    while let Some(a) = it.next() {
        if a == "-h" || a == "--help" {
            print!("{USAGE}");
            return Ok(());
        } else if a == "-V" || a == "--version" {
            println!("hexcoremesher {}", env!("CARGO_PKG_VERSION"));
            return Ok(());
        } else if a == "-o" || a == "--output" {
            output = it.next().map(PathBuf::from);
        } else if a == "--layers" {
            layer_parts = Some(it.next().unwrap_or_default().split(',').map(|x| x.trim().to_string()).collect::<Vec<_>>());
        } else if a == "--peel" {
            peel = Some(it.next().unwrap_or_default().parse()?);
        } else if a == "--refine-from" {
            refine_from = it.next().map(std::path::PathBuf::from);
        } else if a == "--yplus-from" {
            yplus_from = it.next().map(std::path::PathBuf::from);
        } else if a == "--yplus" {
            yplus = Some(it.next().unwrap_or_default().parse()?);
        } else if a == "--refine-factor" {
            refine_factor = it.next().unwrap_or_default().parse()?;
        } else if a == "--tilt" {
            tilt = Some(it.next().unwrap_or_default().parse()?);
        } else if a == "--tet" {
            tet_mesher = Some(it.next().unwrap_or_default().parse::<hexcoremesher::settings::TetMesher>()?);
        } else if a == "--noisy-surface" {
            noisy_surface = true;
        } else if a == "--layer-offset" {
            layer_offset = Some(it.next().unwrap_or_default().parse::<layers::LayerOffset>()?);
        } else if a == "--gap-tilt" {
            gap_tilt = Some(it.next().unwrap_or_default().parse()?);
        } else if a == "--out" {
            out_name = it.next();
        } else if a == "--bare-coarsening" {
            bare_coarsening = Some(it.next().unwrap_or_default().parse()?);
        } else if a == "--outside" {
            let first = it.next().unwrap_or_default();
            outside = Some(if first.contains(',') {
                let second = it.next().unwrap_or_default();
                Outside::Corners(point(&first, "--outside")?, point(&second, "--outside")?)
            } else {
                Outside::Factor(first.parse().map_err(|_| "--outside wants two corners x,y,z x,y,z or one factor")?)
            });
        } else if a == "--no-optimise" {
            skip_optimise = true;
        } else if a == "--inside" {
            inside = Some(point(&it.next().unwrap_or_default(), "--inside")?);
        } else if a.starts_with('-') && a.parse::<f64>().is_err() {
            return Err(format!("unknown option {a}; see --help").into());
        } else {
            args.push(a);
        }
    }
    let Some(geometry) = args.first() else {
        eprint!("{USAGE}");
        std::process::exit(2);
    };
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let (path, name) = resolve(root, geometry)?;
    let mesher = hexcoremesher::settings::TetMesher::resolve(tet_mesher.unwrap_or(hexcoremesher::settings::TetMesher::Own))?;
    if mesher == hexcoremesher::settings::TetMesher::TetGen {
        tetfill::check_tetgen()?;
    }
    // A refined mesh does not overwrite the one it was refined from, unless
    // asked to by name.
    let name = match out_name {
        Some(n) => n,
        None if refine_from.is_some() => format!("{name}_refined"),
        None => name,
    };
    let out = output.unwrap_or_else(|| default_root.join(&name));
    std::fs::create_dir_all(&out)?;
    let started = Instant::now();

    // The mesher's input: the surface, and what the options say.
    let (surface, loaded) = stl::read_stl_file(&path)?;
    let mut input = MeshInput::new(name, surface, loaded);
    input.options.first_layer_height = args.get(1).map(|s| s.parse()).transpose()?;
    input.outside = outside;
    input.fluid_point = inside;
    input.layer_parts = layer_parts;
    let options = &mut input.options;
    if let Some(p) = peel {
        options.advanced.peel_layers = p;
    }
    if let Some(b) = bare_coarsening {
        options.advanced.bare_coarsening = b;
        options.auto_bare_coarsening = false;
    }
    if let Some(x) = tilt {
        options.advanced.level_step_tilt = x;
    }
    if let Some(x) = gap_tilt {
        options.advanced.gap_tilt = x;
    }
    if let Some(x) = layer_offset {
        options.advanced.layer_offset = x;
    }
    options.advanced.tet_mesher = mesher;
    options.noisy_surface = noisy_surface;
    options.optimise = !skip_optimise;
    if let Some(run) = &refine_from {
        input.refinement = Some(Refinement { cells: CellSamples::from_run(run)?, factor: refine_factor, fixed_eps: None, source: run.display().to_string() });
    }
    input.yplus = match (&yplus_from, yplus) {
        (Some(run), Some(yplus)) => Some(YPlusSizing { yplus, shear: WallShear::from_run(run)?, local_delta: None, source: run.display().to_string() }),
        (Some(_), None) | (None, Some(_)) => return Err("--yplus-from and --yplus go together".into()),
        _ => None,
    };

    let done = pipeline::mesh(input, &out.join("tetgen"), &mut Print).map_err(cli_error)?;

    let mesh = &done.mesh;
    foam::write_case(&out.join("mesh"), mesh)?;
    foam::write_cell_kind(&out.join("mesh"), mesh, done.dual.core_cells, done.dual.layer_cells)?;

    let (size, centre) = (done.bounds.size(), done.bounds.center());
    let pieces = &done.pieces;
    debug::render_surface_png(&out.join("wall.png"), &pieces.wall, [-1.0, -0.7, -0.5], 1200, 900)?;
    for (axis, tag) in [(1usize, "y"), (2, "z")] {
        let (ua, va) = [(1, 2), (0, 2), (0, 1)][axis];
        let half = 0.52 * size;
        let cut_at = centre[axis] + 1e-7 * size; // just off the octree planes
        let window = ((centre[ua] - half, centre[ua] + half), (centre[va] - half, centre[va] + half));
        debug::slice_meshes_png(
            &out.join(format!("parts_{tag}.png")),
            &[(&pieces.core, [30, 60, 140]), (&pieces.layers, [190, 40, 40]), (&pieces.tets, [30, 140, 60])],
            axis,
            cut_at,
            window.0,
            window.1,
            1200,
        )?;
        debug::slice_meshes_png(&out.join(format!("mesh_{tag}.png")), &[(mesh, [20, 20, 30])], axis, cut_at, window.0, window.1, 1200)?;
    }
    println!("\ndone in {:.1?}, written to {}", started.elapsed(), out.display());
    Ok(())
}

/// The mesher's errors, in terms of this program's options.
fn cli_error(e: MeshError) -> Box<dyn std::error::Error> {
    match e {
        MeshError::BoxTooSmall { .. } => format!("--outside: {e}").into(),
        MeshError::UnknownPart { .. } => format!("--layers: {e}").into(),
        MeshError::NoFluidPoint => {
            "found no point inside the surface: it is probably not closed (or the fluid is very thin; give a point with --inside)".into()
        }
        e => e.into(),
    }
}

/// A path to an STL file, or the name of a reference geometry.
fn resolve(root: &Path, arg: &str) -> Result<(PathBuf, String), Box<dyn std::error::Error>> {
    let given = PathBuf::from(arg);
    let path = if given.is_file() {
        given
    } else {
        let reference = root.join("tests/reference/geometries").join(format!("{arg}.stl.gz"));
        if !reference.is_file() {
            return Err(format!("{arg}: no such file").into());
        }
        reference
    };
    let file = path.file_name().unwrap().to_string_lossy();
    let name = file.trim_end_matches(".gz").trim_end_matches(".stl").trim_end_matches(".STL").to_string();
    Ok((path, name))
}

fn point(s: &str, opt: &str) -> Result<[f64; 3], Box<dyn std::error::Error>> {
    let v: Vec<f64> = s.split(',').map(|x| x.trim().parse()).collect::<Result<_, _>>().map_err(|_| format!("{opt} wants three numbers, x,y,z"))?;
    let [x, y, z] = v[..] else { return Err(format!("{opt} wants three numbers, x,y,z").into()) };
    Ok([x, y, z])
}
