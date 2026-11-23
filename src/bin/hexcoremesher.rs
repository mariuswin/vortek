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
//! By default the flow is outside the surface: the body sits in the middle
//! of a cube four times its size, and a corner of that cube is in the
//! fluid. With `--inside x,y,z` the flow is inside the surface instead (a
//! duct, a box around a model) and the given point must lie in the fluid.
//! TetGen has to be on the PATH, or named by the TETGEN environment
//! variable.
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

use hexcoremesher::bvh::TriangleBvh;
use hexcoremesher::classify;
use hexcoremesher::inside::{InsideOracle, Side};
use hexcoremesher::orthotree::Orthotree;
use hexcoremesher::settings::{MeshSettings, Sizing};
use hexcoremesher::{check, debug, dual, foam, layers, optimize, polymesh, remesh, stl, tetfill, Aabb};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// The options, for `--help`.
pub const USAGE: &str = "\
usage: hexcoremesher <surface.stl> [first_layer_height] [options]

Meshes the flow round (or, with --inside, in) a closed surface: a hex core,
prism layers on the walls and polyhedra between them, written as an
OpenFOAM case. The first layer height defaults to 1/250 of the body size.

options:
  -o, --output DIR          write the case to DIR (default: ./<name>)
      --out NAME            name of the output folder (default: the file's)
      --inside X,Y,Z        flow inside the surface; the point is in the fluid
      --layers A,B          prism layers only on these parts (STL solids)
      --domain F            external flow: domain cube F times the body (4)
      --bare-coarsening N   walls without layers N octree levels coarser
      --layer-offset M      face, node or smooth (default smooth)
      --noisy-surface       for scanned or iso-surface STLs full of slivers
      --tilt X              tilt of hex faces at level steps (0.25)
      --gap-tilt X          tilt of hex faces towards the polyhedra (0.4)
      --peel N              hex cells kept free next to the layers
      --refine-from RUN     refine from a first OpenFOAM run (see README)
      --refine-factor F     cell count growth when refining (2)
      --yplus-from RUN      size the layers for a target y+ from a run ...
      --yplus Y             ... with this y+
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
    let mut domain_factor: Option<f64> = None;
    let mut bare_coarsening: Option<u32> = None;
    let mut out_name: Option<String> = None;
    let mut tilt: Option<f64> = None;
    let mut gap_tilt: Option<f64> = None;
    let mut layer_offset: Option<layers::LayerOffset> = None;
    let mut noisy_surface = false;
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
        } else if a == "--domain" {
            domain_factor = Some(it.next().unwrap_or_default().parse()?);
        } else if a == "--no-optimise" {
            skip_optimise = true;
        } else if a == "--inside" {
            let v: Vec<f64> = it.next().unwrap_or_default().split(',').map(|x| x.trim().parse()).collect::<Result<_, _>>()?;
            let [x, y, z] = v[..] else { return Err("--inside wants three numbers, x,y,z".into()) };
            inside = Some([x, y, z]);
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
    tetfill::check_tetgen()?;
    // A refined mesh does not overwrite the one it was refined from, unless
    // asked to by name.
    let name = match (out_name, domain_factor) {
        (Some(n), _) => n,
        (None, d) => {
            let base = match d {
                Some(d) => format!("{name}_domain{d}"),
                None => name,
            };
            if refine_from.is_some() { format!("{base}_refined") } else { base }
        }
    };
    let out = output.unwrap_or_else(|| default_root.join(&name));
    std::fs::create_dir_all(&out)?;
    let started = Instant::now();

    // Settings: one number from the user, the rest derived.
    let (input, loaded) = stl::read_stl_file(&path)?;
    let bb = input.bbox().ok_or("the STL file has no triangles")?;
    let (size, centre) = (bb.size(), bb.center());
    // External flow: a cube four times the body (or `--domain` times).
    // Internal flow: a cube just around the surface, everything outside it
    // is solid anyway.
    let factor = if inside.is_some() { 1.02 } else { domain_factor.unwrap_or(4.0) };
    let domain = Aabb::from_center_size(centre, [factor * size; 3]);
    let first: f64 = args.get(1).map(|s| s.parse()).transpose()?.unwrap_or(size / 250.0);
    let mut settings = MeshSettings::new(first);
    if let Some(p) = peel {
        settings.advanced.peel_layers = p;
    }
    if let Some(b) = bare_coarsening {
        settings.advanced.bare_coarsening = b;
    }
    if let Some(x) = tilt {
        settings.advanced.level_step_tilt = x;
    }
    if let Some(x) = gap_tilt {
        settings.advanced.gap_tilt = x;
    }
    if let Some(x) = layer_offset {
        settings.advanced.layer_offset = x;
    }
    let sizing = Sizing::derive(&settings, domain.size())?;
    println!("{name}: {} triangles, first layer {first:.3e}\n{sizing}\n", input.num_tris());

    // Parts with layers (all of them by default).
    let layered_parts: Vec<bool> = match &layer_parts {
        None => vec![true; loaded.part_names.len()],
        Some(names) => {
            for n in names {
                if !loaded.part_names.contains(n) {
                    return Err(format!("--layers: no part called {n}; the parts are {:?}", loaded.part_names).into());
                }
            }
            loaded.part_names.iter().map(|n| names.contains(n)).collect()
        }
    };

    // Refinement from a solution: target sizes from a first run.
    let field = match &refine_from {
        Some(run) => {
            let input_part = |want: bool| {
                TriangleBvh::build(&stl::TriSurface {
                    points: input.points.clone(),
                    tris: input.tris.iter().zip(&loaded.parts).filter(|(_, &p)| layered_parts[p as usize] == want).map(|(t, _)| *t).collect(),
                })
            };
            let (layered_in, bare_in) = (input_part(true), input_part(false));
            // Next to walls with layers the core is carved away for layers
            // and transition; a cell there gains nothing from a finer
            // octree. Walls without layers follow the field (the octree
            // down to them, and their triangles), except in the cells
            // touching them, whose gradient is the wall's own shear.
            let refinable = |p: [f64; 3], h: f64| {
                let near = |bvh: &TriangleBvh, d: f64| bvh.closest_point_within(p, d).is_some();
                !near(&layered_in, sizing.keep_out + 2.0 * sizing.wall_cell + h) && !near(&bare_in, 0.75 * h)
            };
            let f = hexcoremesher::refine::SizeField::from_run(run, domain.min, domain.size(), sizing.wall_level, sizing.wall_cell, refine_factor, refinable)?;
            println!("refinement from {}: {}", run.display(), f.report);
            Some(f)
        }
        None => None,
    };

    // 1. Wall: heal and remesh, finer on parts with layers than without.
    let t = Instant::now();
    let mut remesh_settings = remesh::RemeshSettings::new(sizing.surface_size);
    remesh_settings.part_target = layered_parts.iter().map(|&l| if l { sizing.surface_size } else { sizing.bare_surface_size }).collect();
    // Columns sliding along an unlayered part push it back: keep it fine
    // for a keep-out distance before it coarsens.
    remesh_settings.fine_near = sizing.keep_out;
    remesh_settings.noisy_input = noisy_surface;
    if let Some(f) = &field {
        // Triangles as much smaller than the cells as elsewhere.
        let ratio = sizing.bare_surface_size / sizing.bare_cell;
        remesh_settings.size_sources = f.sources.iter().map(|&(p, t)| (p, ratio * t)).collect();
    }
    let (mut wall, parts, rs) = remesh::remesh_parts(&input, &loaded.parts, &remesh_settings);
    // The remesher points the normals out of the enclosed volume. Layers
    // grow along them, so for internal flow they have to point inwards.
    if inside.is_some() {
        for t in &mut wall.tris {
            t.swap(1, 2);
        }
    }
    step(
        "wall",
        t,
        format!(
            "{} triangles, {:.0}% of edges within 20% of target, smallest angle {:.1} deg, {} folds, {} flat triangles and {} doubled points removed, {} jagged feature edges dropped{}",
            rs.n_tris,
            100.0 * rs.frac_in_band,
            rs.min_angle_deg,
            rs.folds,
            rs.caps_removed,
            rs.points_merged,
            rs.jagged_dropped,
            if rs.noisy_input { ", noisy input (full of slivers)" } else { "" }
        ),
    );

    // 2. Prism layers, on the chosen parts.
    let t = Instant::now();
    let layered: Vec<bool> = parts.iter().map(|&p| layered_parts[p as usize]).collect();
    // First layer from a target y+ and a first solution's wall shear: the
    // stack gets thinner where the wall shear is high.
    let shear = match (&yplus_from, yplus) {
        (Some(run), Some(_)) => Some(hexcoremesher::refine::WallShear::from_run(run)?),
        (Some(_), None) | (None, Some(_)) => return Err("--yplus-from and --yplus go together".into()),
        _ => None,
    };
    let yplus_scale = |p: [f64; 3]| -> f64 {
        match (&shear, yplus) {
            (Some(sh), Some(yp)) => (sh.first_height(p, yp) / first).min(1.0),
            _ => 1.0,
        }
    };
    if let (Some(sh), Some(yp)) = (&shear, yplus) {
        let f: Vec<f64> = wall.points.iter().map(|&p| yplus_scale(p)).collect();
        let thinned = f.iter().filter(|&&x| x < 0.999).count();
        let min = f.iter().copied().fold(1.0, f64::min);
        println!("y+ {yp} from the wall shear of {} (nu {:e}): {thinned} of {} wall points get a thinner stack, down to {min:.2}", yplus_from.as_ref().unwrap().display(), sh.nu, f.len());
    }
    let (lay, lrep) = layers::grow_on_scaled(
        &wall,
        &layers::LayerSpec::from_settings(&settings),
        &layered,
        if shear.is_some() { Some(&yplus_scale) } else { None },
    );
    let layer_mesh = layers::layer_mesh(&lay);
    step(
        "layers",
        t,
        format!(
            "{} prisms, {} invalid, {} vertices compressed, {} sliding along unlayered parts, {} where the top crosses itself, {} node offset",
            lrep.n_prisms, lrep.n_bad_prisms, lrep.n_compressed, lrep.n_sliding, lrep.n_top_crossings, lrep.n_node_fallback
        ),
    );

    if lrep.n_bad_prisms > 0 || lrep.shrink_folds > 0 {
        println!("{lrep}");
    }

    // 3. Hex core: refine, find the fluid, carve room for layers and transition.
    let t = Instant::now();
    let wall_bvh = TriangleBvh::build(&wall);
    let top_bvh = TriangleBvh::build(&lay.top_surface());
    let part_surface = |want: bool| stl::TriSurface {
        points: wall.points.clone(),
        tris: wall.tris.iter().zip(&layered).filter(|(_, &l)| l == want).map(|(t, _)| *t).collect(),
    };
    let layered_bvh = TriangleBvh::build(&part_surface(true));
    let bare_bvh = TriangleBvh::build(&part_surface(false));
    let mut tree = classify::refine_near_surfaces(&domain, &layered_bvh, Some(&bare_bvh), field.as_ref(), &sizing);
    let cut = classify::mark_cut(&tree, &wall_bvh);
    let corner = [domain.min[0] + 0.01 * size, domain.min[1] + 0.01 * size, domain.min[2] + 0.01 * size];
    let material_point = inside.unwrap_or(corner);
    // External flow: if the body's centre is clearly inside it, the flood
    // must never reach it. Internal flow: the domain corner is outside.
    let must_be_solid = match inside {
        Some(_) => vec![corner],
        None => match InsideOracle::from_surface(&wall).classify(centre) {
            Side::Inside => vec![centre],
            _ => vec![],
        },
    };
    let mut class = classify::flood_fill(&tree, &Orthotree::build(&tree), &cut, material_point, &must_be_solid)?;
    // The core keeps the layer stack plus a cell away from walls with
    // layers, one cell from walls without, and one cell from the layer top.
    // From walls without layers, a cell's distance is counted in its own
    // size: where the cells there are finer than elsewhere on those walls
    // (near the layered walls, or refined from a solution), so is the band.
    classify::carve_gap_local(
        &tree,
        &[
            (&layered_bvh, sizing.keep_out, 0.0),
            (&bare_bvh, sizing.bare_clearance, settings.advanced.peel_layers as f64),
            (&top_bvh, sizing.top_clearance, 0.0),
        ],
        &mut class,
    );
    classify::coarsen_solid(&mut tree, &mut class, sizing.balance);
    let core = polymesh::core_mesh(&tree, &Orthotree::build(&tree), &class);
    step("hex core", t, format!("{} hexes", core.n_cells));

    // 4. Fill the gap between layers and core with tets.
    let t = Instant::now();
    let boundary = tetfill::gap_boundary(&core, &lay, &layer_mesh, inside.is_some());
    let fill = tetfill::run_tetgen(&boundary, &out.join("tetgen"), 1.3)?;
    let tet_mesh = tetfill::tet_mesh(&fill);
    step("gap fill", t, format!("{} tets", fill.tets.len()));
    {
        // Flat tets by where their corners come from: c core, l layer.
        let mut flat: std::collections::BTreeMap<String, usize> = Default::default();
        for (ti, tet) in fill.tets.iter().enumerate() {
            if tetfill::tet_min_dihedral_deg(&fill, ti) < 10.0 {
                let mut k: Vec<char> = tet
                    .iter()
                    .map(|&n| match fill.source[n as usize] {
                        tetfill::Source::Core(_) => 'c',
                        tetfill::Source::Layer(_) => 'l',
                        tetfill::Source::Steiner => 's',
                    })
                    .collect();
                k.sort();
                *flat.entry(k.into_iter().collect()).or_insert(0) += 1;
            }
        }
        println!("            tets under 10 deg by corners: {flat:?}");
    }

    // 5. Turn tets and prisms into polyhedra and join everything.
    let t = Instant::now();
    let (mut mesh, drep) = dual::assemble(&core, &lay, &fill, &parts, &loaded.part_names, settings.advanced.gap_tilt)?;
    let open = dual::open_cell_edges(&mesh);
    if !open.is_empty() {
        println!("WARNING: {} cells do not close (first {}); please report this case", open.len(), open[0].0);
        if std::env::var("HCM_OPEN").is_ok() {
            let ft = drep.core_cells + drep.layer_cells;
            for &(c, (a, b)) in open.iter().take(6) {
                let info = if c >= ft { format!("{:?}", drep.trans_info[c - ft]) } else { "core/layer".into() };
                println!("OPEN cell {c} {info} edge {a}-{b} at {:.5?} {:.5?}", mesh.points[a as usize], mesh.points[b as usize]);
                for (f, pts) in mesh.faces.iter().enumerate() {
                    let on = (0..pts.len()).any(|i| {
                        let (x, y) = (pts[i], pts[(i + 1) % pts.len()]);
                        (x, y) == (a, b) || (x, y) == (b, a)
                    });
                    let mine = mesh.owner[f] as usize == c || (f < mesh.neighbour.len() && mesh.neighbour[f] as usize == c);
                    if on && mine {
                        let nb = if f < mesh.neighbour.len() { mesh.neighbour[f] as i64 } else { -1 };
                        let other = if mesh.owner[f] as usize == c { nb } else { mesh.owner[f] as i64 };
                        let oi = if other >= ft as i64 { format!("{:?}", drep.trans_info[other as usize - ft]) } else { format!("{other}") };
                        println!("   face {f} {} owner {} other {other} {oi} pts {:?}", dual::FACE_KINDS[drep.face_kind[f] as usize], mesh.owner[f], pts);
                    }
                }
            }
        }
    }
    step(
        "polyhedra",
        t,
        format!("{} cells ({} hex, {} layer, {} transition)", mesh.n_cells, drep.core_cells, drep.layer_cells, drep.transition_cells),
    );

    // 6a. Tilt the faces between hexes of different size.
    if settings.advanced.level_step_tilt > 0.0 {
        let t = Instant::now();
        let step_faces = |mesh: &polymesh::PolyMesh| {
            let g = check::geometry(mesh);
            let (mut n, mut sum) = (0usize, 0.0);
            for f in 0..mesh.neighbour.len() {
                let (o, nb) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
                let (vo, vn) = (g.cell_volumes[o], g.cell_volumes[nb]);
                if o >= drep.core_cells || nb >= drep.core_cells || vo.max(vn) < 4.0 * vo.min(vn) {
                    continue;
                }
                let d = hexcoremesher::geom::sub(g.cell_centres[nb], g.cell_centres[o]);
                let a = g.face_areas[f];
                n += 1;
                sum += (hexcoremesher::geom::dot(d, a) / (hexcoremesher::geom::norm(d) * hexcoremesher::geom::norm(a))).clamp(-1.0, 1.0).acos().to_degrees();
            }
            (n, sum / n.max(1) as f64)
        };
        let before = step_faces(&mesh);
        let treated = optimize::tilt_level_steps(&mut mesh, drep.core_cells, settings.advanced.level_step_tilt);
        let after = step_faces(&mesh);
        step(
            "hex steps",
            t,
            format!("{treated} coarse faces tilted; {} faces between hexes of different size, mean {:.1} -> {:.1} deg", before.0, before.1, after.1),
        );
    }

    // 6. Quality pass on the transition cells.
    let t = Instant::now();
    let first_transition = drep.core_cells + drep.layer_cells;
    let mergeable: Vec<bool> = (0..mesh.n_cells).map(|c| c >= first_transition).collect();
    if !skip_optimise {
        let orep = optimize::optimize(&mut mesh, &drep.free_points, &mergeable, 10);
        step("quality", t, format!("{} points moved, {} cell pairs merged", orep.points_moved, orep.merged_cells));
    }

    // Check and write.
    let report = check::check(&mesh);
    let q = check::quality(&mesh, &check::geometry(&mesh));
    println!("\n{report}");
    println!(
        "non-orthogonality max {:.1} mean {:.1} deg, skewness max {:.2}, failed face pyramids {}, failed face tets {}, not decomposable {}",
        q.max_non_ortho_deg,
        q.mean_non_ortho_deg,
        q.max_skewness,
        q.bad_pyramid_faces.len(),
        q.bad_face_tets.len(),
        q.undecomposable_faces.len()
    );
    {
        let kind = |c: u32| {
            let c = c as usize;
            if c < drep.core_cells { "hex" } else if c < first_transition { "layer" } else { "poly" }
        };
        let mut by: std::collections::BTreeMap<String, usize> = Default::default();
        for &f in &q.undecomposable_faces {
            let n = if f < mesh.neighbour.len() { kind(mesh.neighbour[f]) } else { "boundary" };
            let free = mesh.faces[f].iter().any(|&p| drep.free_points[p as usize]);
            *by.entry(format!("{}-{}{}", kind(mesh.owner[f]), n, if free { "" } else { " (fixed)" })).or_insert(0) += 1;
        }
        if !by.is_empty() {
            println!("not decomposable by cells: {by:?}");
        }
        // Volume jumps: which kinds of cell meet at them.
        let g = check::geometry(&mesh);
        let mut jumps: std::collections::BTreeMap<String, usize> = Default::default();
        let mut mild: std::collections::BTreeMap<String, usize> = Default::default();
        for f in 0..mesh.neighbour.len() {
            let (vo, vn) = (g.cell_volumes[mesh.owner[f] as usize], g.cell_volumes[mesh.neighbour[f] as usize]);
            let r = vo.min(vn) / vo.max(vn);
            if r < 0.1 {
                let mut pair = [kind(mesh.owner[f]), kind(mesh.neighbour[f])];
                pair.sort();
                *mild.entry(pair.join("-")).or_insert(0) += 1;
                if r < 0.01 {
                    *jumps.entry(pair.join("-")).or_insert(0) += 1;
                }
            }
        }
        println!(
            "volume ratio across faces: worst {:.1e}, {} below 0.1 {mild:?}, {} below 0.01 {jumps:?}",
            q.min_volume_ratio,
            q.n_volume_ratio_01,
            q.volume_jump_faces.len()
        );
    }
    if skip_optimise && !q.bad_face_tets.is_empty() {
        // Face indices still match the dual's tags only without the quality
        // pass (it can merge cells).
        let mut by: std::collections::BTreeMap<&str, usize> = Default::default();
        for &f in &q.bad_face_tets {
            *by.entry(dual::FACE_KINDS[drep.face_kind[f] as usize]).or_insert(0) += 1;
        }
        println!("failed face tets by how the face was made: {by:?}");
        let mut nodes: std::collections::BTreeMap<String, usize> = Default::default();
        let label = |c: u32| -> String {
            let c = c as usize;
            if c < drep.core_cells {
                "hex".into()
            } else if c < first_transition {
                "layer".into()
            } else {
                let (_, sectors, k) = drep.trans_info[c - first_transition];
                format!("{}{}", k, if sectors > 1 { "*" } else { "" })
            }
        };
        for &f in &q.bad_face_tets {
            if f < mesh.neighbour.len() {
                let mut pair = [label(mesh.owner[f]), label(mesh.neighbour[f])];
                pair.sort();
                *nodes.entry(pair.join("-")).or_insert(0) += 1;
            }
        }
        println!("  by node kind of the two cells (c core, l layer top, s interior, * split): {nodes:?}");
        let mut skew: std::collections::BTreeMap<String, usize> = Default::default();
        for &f in &q.skew_faces {
            let n = if f < mesh.neighbour.len() { label(mesh.neighbour[f]) } else { "boundary".into() };
            let mut pair = [label(mesh.owner[f]), n];
            pair.sort();
            *skew.entry(format!("{} {}", dual::FACE_KINDS[drep.face_kind[f] as usize], pair.join("-"))).or_insert(0) += 1;
        }
        println!("  skewness over 4 by face and cells: {skew:?}");
    }
    if !q.bad_pyramid_faces.is_empty() || q.max_non_ortho_deg > 70.0 {
        // Where the trouble is: which kinds of cell meet at the bad faces,
        // and a few places.
        let kind = |c: u32| {
            let c = c as usize;
            if c < drep.core_cells {
                "hex"
            } else if c < first_transition {
                "layer"
            } else {
                "poly"
            }
        };
        let g = check::geometry(&mesh);
        let mut by: std::collections::BTreeMap<String, usize> = Default::default();
        let mut bad: Vec<usize> = q.bad_pyramid_faces.clone();
        bad.extend(&q.severe_non_ortho_faces);
        bad.sort_unstable();
        bad.dedup();
        for &f in &bad {
            let n = if f < mesh.neighbour.len() { kind(mesh.neighbour[f]) } else { "boundary" };
            *by.entry(format!("{}-{}", kind(mesh.owner[f]), n)).or_insert(0) += 1;
        }
        println!("bad faces (pyramid or > 70 deg) by cells: {by:?}");
        // Non-orthogonality by kinds of cell: count, mean, faces above 40.
        let mut stats: std::collections::BTreeMap<String, (usize, f64, usize)> = Default::default();
        for f in 0..mesh.neighbour.len() {
            let (o, n) = (mesh.owner[f], mesh.neighbour[f]);
            let d = hexcoremesher::geom::sub(g.cell_centres[n as usize], g.cell_centres[o as usize]);
            let a = g.face_areas[f];
            let ang = (hexcoremesher::geom::dot(a, d) / (hexcoremesher::geom::norm(a) * hexcoremesher::geom::norm(d)).max(1e-300)).clamp(-1.0, 1.0).acos().to_degrees();
            let (k1, k2) = (kind(o), kind(n));
            let key = if k1 <= k2 { format!("{k1}-{k2}") } else { format!("{k2}-{k1}") };
            let e = stats.entry(key).or_insert((0, 0.0, 0));
            e.0 += 1;
            e.1 += ang;
            e.2 += (ang > 40.0) as usize;
        }
        let parts: Vec<String> = stats.iter().map(|(k, (n, s, b))| format!("{k} {n} mean {:.1} >40: {b}", s / *n as f64)).collect();
        println!("non-orthogonality by cells: {}", parts.join(", "));
        if std::env::var("HCM_LBAD").is_ok() {
            let mut bad: Vec<usize> = bad.clone();
            bad.extend(&q.skew_faces);
            for &f in bad.iter().take(12) {
                if f >= mesh.neighbour.len() { continue; }
                let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
                let a = g.face_areas[f];
                let d = hexcoremesher::geom::sub(g.cell_centres[n], g.cell_centres[o]);
                let ang = (hexcoremesher::geom::dot(a, d) / (hexcoremesher::geom::norm(a) * hexcoremesher::geom::norm(d))).acos().to_degrees();
                println!("LBAD {f} {} pts {} ang {ang:.0} fc {:.4?} nrm {:.2?} co {:.4?} vo {:.2e} cn {:.4?} vn {:.2e}", dual::FACE_KINDS[drep.face_kind[f] as usize], mesh.faces[f].len(), g.face_centres[f], hexcoremesher::geom::normalize(a).unwrap_or([0.0;3]), g.cell_centres[o], g.cell_volumes[o], g.cell_centres[n], g.cell_volumes[n]);
                let ft = drep.core_cells + drep.layer_cells;
                if n >= ft && n - ft < drep.trans_info.len() {
                    let (node, secs, k) = drep.trans_info[n - ft];
                    let nf = mesh.owner.iter().filter(|&&c| c as usize == n).count() + mesh.neighbour.iter().filter(|&&c| c as usize == n).count();
                    println!("     neighbour cell {n}: node {node} kind {k}, {secs} sectors, {nf} faces");
                }
            }
        }
        for &f in bad.iter().step_by((bad.len() / 8).max(1)).take(8) {
            let c = g.face_centres[f];
            println!("   at [{:.4}, {:.4}, {:.4}]", c[0], c[1], c[2]);
        }
    }
    foam::write_case(&out.join("mesh"), &mesh)?;
    foam::write_cell_kind(&out.join("mesh"), &mesh, drep.core_cells, drep.layer_cells)?;

    debug::render_surface_png(&out.join("wall.png"), &wall, [-1.0, -0.7, -0.5], 1200, 900)?;
    for (axis, tag) in [(1usize, "y"), (2, "z")] {
        let (ua, va) = [(1, 2), (0, 2), (0, 1)][axis];
        let half = if inside.is_some() { 0.52 } else { 0.7 } * size;
        let cut_at = centre[axis] + 1e-7 * size; // just off the octree planes
        let window = ((centre[ua] - half, centre[ua] + half), (centre[va] - half, centre[va] + half));
        debug::slice_meshes_png(
            &out.join(format!("parts_{tag}.png")),
            &[(&core, [30, 60, 140]), (&layer_mesh, [190, 40, 40]), (&tet_mesh, [30, 140, 60])],
            axis,
            cut_at,
            window.0,
            window.1,
            1200,
        )?;
        debug::slice_meshes_png(&out.join(format!("mesh_{tag}.png")), &[(&mesh, [20, 20, 30])], axis, cut_at, window.0, window.1, 1200)?;
    }
    println!("\ndone in {:.1?}, written to {}", started.elapsed(), out.display());
    Ok(())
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

fn step(what: &str, since: Instant, detail: String) {
    println!("{what:>10}  {:>7.2?}  {detail}", since.elapsed());
}
