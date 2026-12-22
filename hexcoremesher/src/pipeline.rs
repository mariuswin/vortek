//! The whole mesher as one call: a closed surface in, a mesh out.
//!
//! [`mesh`] runs every step (wall, layers, hex core, gap fill, polyhedra,
//! quality) and returns the mesh together with what it is made of and how
//! good it is. It writes nothing but TetGen's files, into a folder the
//! caller names; [`crate::foam`] writes the result as an OpenFOAM case.
//! What the command line prints goes through an [`Observer`], which can
//! also stop the mesher between steps.
//!
//! [`plan`] gives the settings and sizes the mesher would use, without
//! meshing: cheap and free of files and threads, for showing them while
//! the user types.

use std::path::Path;
use std::time::{Duration, Instant};

use crate::bvh::TriangleBvh;
use crate::orthotree::Orthotree;
use crate::polymesh::{PatchKind, PolyMesh};
use crate::refine::{CellSamples, FieldError, LocalDelta, SizeField, WallShear};
use crate::settings::{Advanced, MeshSettings, SettingsError, Sizing};
use crate::{check, classify, dual, layers, optimize, polymesh, remesh, stl, tetfill, Aabb};

/// Where the fluid is when it is not inside the surface.
#[derive(Clone, Debug, PartialEq)]
pub enum Outside {
    /// In a box with these two corners.
    Corners([f64; 3], [f64; 3]),
    /// In a cube this many times the size of the surface, round its centre.
    Factor(f64),
}

/// What to mesh, and how.
#[derive(Clone, Debug)]
pub struct MeshInput {
    /// The name the report uses.
    pub name: String,
    pub surface: stl::TriSurface,
    /// The part of every triangle, an index into `part_names`.
    pub parts: Vec<u32>,
    pub part_names: Vec<String>,
    /// Flow round the surface, in a box whose six sides become the parts
    /// `box_xmin` ... `box_zmax`. `None`: the flow is inside the surface.
    pub outside: Option<Outside>,
    /// A point in the fluid. `None`: found by sampling and ray casting.
    pub fluid_point: Option<[f64; 3]>,
    /// The parts with prism layers. `None`: every part of the surface, but
    /// not the box.
    pub layer_parts: Option<Vec<String>>,
    /// Patch types by part name. Parts not named here are guessed: walls
    /// if they have layers, plain patches if not.
    pub patch_kinds: Vec<(String, PatchKind)>,
    pub options: Options,
    /// Refinement from a first solution.
    pub refinement: Option<Refinement>,
    /// The first layer from a target y+ and a first solution's wall shear.
    pub yplus: Option<YPlusSizing>,
}

impl MeshInput {
    /// A surface as the STL reader returns it, flow inside, default options.
    pub fn new(name: impl Into<String>, surface: stl::TriSurface, loaded: stl::LoadStats) -> MeshInput {
        MeshInput {
            name: name.into(),
            surface,
            parts: loaded.parts,
            part_names: loaded.part_names,
            outside: None,
            fluid_point: None,
            layer_parts: None,
            patch_kinds: Vec::new(),
            options: Options::default(),
            refinement: None,
            yplus: None,
        }
    }
}

/// The settings, as far as they are not derived.
#[derive(Clone, Debug)]
pub struct Options {
    /// Height of the first prism layer. `None`: 1/250 of the surface's
    /// size, but at most a twentieth of the fluid point's distance from the
    /// wall, so that the layers fit in thin fluid.
    pub first_layer_height: Option<f64>,
    pub layers: u32,
    pub growth: f64,
    pub max_cell_size: Option<f64>,
    pub advanced: Advanced,
    /// With a box round the surface, make the walls without layers coarser
    /// by as much as the box allows (about a sixteenth of its smallest
    /// side), in place of `advanced.bare_coarsening`.
    pub auto_bare_coarsening: bool,
    /// For scanned or iso-surface STLs full of slivers.
    pub noisy_surface: bool,
    /// The quality pass at the end.
    pub optimise: bool,
}

impl Default for Options {
    fn default() -> Options {
        let s = MeshSettings::new(1.0);
        Options {
            first_layer_height: None,
            layers: s.layers,
            growth: s.growth,
            max_cell_size: s.max_cell_size,
            advanced: s.advanced,
            auto_bare_coarsening: true,
            noisy_surface: false,
            optimise: true,
        }
    }
}

/// Refinement from a first solution.
#[derive(Clone, Debug)]
pub struct Refinement {
    /// The cells of the first run's mesh.
    pub cells: CellSamples,
    /// How many times more cells to aim for.
    pub factor: f64,
    /// Optional fixed dimensionless threshold `eps` (overrides `factor` when set).
    pub fixed_eps: Option<f64>,
    /// Where the cells come from, for the report.
    pub source: String,
}

/// The first layer from a target y+ and a first solution's wall shear,
/// wherever that is thinner than the first layer asked for.
#[derive(Clone, Debug)]
pub struct YPlusSizing {
    pub yplus: f64,
    pub shear: WallShear,
    /// Optional per-point local boundary-layer thickness δ99(p, n) estimated
    /// from the previous solution's total-pressure loss field.
    pub local_delta: Option<LocalDelta>,
    /// Where the shear comes from, for the report.
    pub source: String,
}

/// The steps of the mesher, in order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stage {
    Wall,
    Layers,
    HexCore,
    GapFill,
    Polyhedra,
    HexSteps,
    Quality,
}

impl Stage {
    pub fn name(self) -> &'static str {
        match self {
            Stage::Wall => "wall",
            Stage::Layers => "layers",
            Stage::HexCore => "hex core",
            Stage::GapFill => "gap fill",
            Stage::Polyhedra => "polyhedra",
            Stage::HexSteps => "hex steps",
            Stage::Quality => "quality",
        }
    }
}

/// Follows the mesher as it works.
pub trait Observer {
    /// A step starts.
    fn start(&mut self, _stage: Stage) {}
    /// A step is done: how long it took and what it made.
    fn step(&mut self, _stage: Stage, _elapsed: Duration, _detail: &str) {}
    /// A line of the report, as the command line prints it (it may hold
    /// line breaks).
    fn log(&mut self, _line: &str) {}
    /// Asked before every step; `true` stops the mesher with
    /// [`MeshError::Cancelled`]. A step itself is not interrupted.
    fn cancelled(&self) -> bool {
        false
    }
}

/// Follows nothing.
impl Observer for () {}

/// Prints the report the way the command line does.
pub struct Print;

impl Observer for Print {
    fn step(&mut self, stage: Stage, elapsed: Duration, detail: &str) {
        println!("{:>10}  {elapsed:>7.2?}  {detail}", stage.name());
    }

    fn log(&mut self, line: &str) {
        println!("{line}");
    }
}

#[derive(Debug)]
pub enum MeshError {
    NoTriangles,
    /// The box asked for does not contain the surface.
    BoxTooSmall { lo: [f64; 3], hi: [f64; 3], surface: Aabb },
    /// No fluid point was given and none was found: the surface is
    /// probably not closed, or the fluid is very thin.
    NoFluidPoint,
    /// A part named in the input (layers, patch types) does not exist.
    UnknownPart { name: String, parts: Vec<String> },
    Settings(SettingsError),
    Refinement(FieldError),
    /// Finding the fluid failed; [`classify::FillError::Leaked`] says
    /// where the flood fill got out through a hole in the surface.
    Fluid(classify::FillError),
    TetGen(tetfill::FillError),
    /// Our tet mesher could not fill the gap.
    TetFill(String),
    /// Joining the pieces failed: somewhere the layer top touched the core.
    Assemble(String),
    Cancelled,
}

impl std::fmt::Display for MeshError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            MeshError::NoTriangles => write!(f, "the STL file has no triangles"),
            MeshError::BoxTooSmall { lo, hi, surface } => write!(
                f,
                "the box {lo:?} to {hi:?} does not contain the surface ({:?} to {:?})",
                surface.min, surface.max
            ),
            MeshError::NoFluidPoint => write!(
                f,
                "found no point inside the surface: it is probably not closed (or the fluid is very thin; give a point in the fluid)"
            ),
            MeshError::UnknownPart { name, parts } => write!(f, "no part called {name}; the parts are {parts:?}"),
            MeshError::Settings(e) => write!(f, "{e}"),
            MeshError::Refinement(e) => write!(f, "{e}"),
            MeshError::Fluid(e) => write!(f, "{e}"),
            MeshError::TetGen(e) => write!(f, "{e}"),
            MeshError::TetFill(e) => write!(f, "filling the gap with tets: {e}"),
            MeshError::Assemble(e) => write!(f, "{e}"),
            MeshError::Cancelled => write!(f, "cancelled"),
        }
    }
}

impl std::error::Error for MeshError {}

impl From<SettingsError> for MeshError {
    fn from(e: SettingsError) -> MeshError {
        MeshError::Settings(e)
    }
}

/// The settings and sizes for a mesh, before meshing.
#[derive(Clone, Debug)]
pub struct Plan {
    pub settings: MeshSettings,
    pub sizing: Sizing,
    /// The octree's root cube.
    pub domain: Aabb,
    /// The default first layer height, if it was lowered to fit the fluid.
    pub first_clamped_from: Option<f64>,
}

impl Plan {
    /// What is off about the sizes, if anything: layers whose top is
    /// thicker than the cells next to it, which happens when a given first
    /// layer height meets a smaller `max_cell_size`.
    pub fn warning(&self) -> Option<String> {
        let (top, cell) = (self.sizing.top_layer_height, self.sizing.wall_cell);
        (top > cell).then(|| {
            format!(
                "the top layer ({top:.3e}) is thicker than the cells next to it ({cell:.3e}); \
                 lower the first layer height or the number of layers, or allow larger cells"
            )
        })
    }
}

/// The settings and derived sizes the mesher would use for a surface with
/// this bounding box. `clearance`, the distance from the fluid point to
/// the wall, lowers the default first layer height as [`mesh`] does; with
/// `None` it is not lowered. Touches no files, threads or processes.
pub fn plan(surface: &Aabb, outside: Option<&Outside>, options: &Options, clearance: Option<f64>) -> Result<Plan, MeshError> {
    let corners = outside.map(|o| box_corners(surface, o)).transpose()?;
    let bounds = corners.map_or(*surface, |(lo, hi)| Aabb { min: lo, max: hi });
    let domain = Aabb::from_center_size(bounds.center(), [1.02 * bounds.size(); 3]);
    plan_in(surface, corners, domain, options, clearance.unwrap_or(f64::INFINITY))
}

fn box_corners(surface: &Aabb, outside: &Outside) -> Result<([f64; 3], [f64; 3]), MeshError> {
    let (lo, hi) = match *outside {
        Outside::Corners(a, b) => ([0, 1, 2].map(|i| a[i].min(b[i])), [0, 1, 2].map(|i| a[i].max(b[i]))),
        Outside::Factor(f) => {
            let half = 0.5 * f * surface.size();
            let c = surface.center();
            ([0, 1, 2].map(|i| c[i] - half), [0, 1, 2].map(|i| c[i] + half))
        }
    };
    if (0..3).any(|i| lo[i] >= surface.min[i] || hi[i] <= surface.max[i]) {
        return Err(MeshError::BoxTooSmall { lo, hi, surface: *surface });
    }
    Ok((lo, hi))
}

fn plan_in(
    body: &Aabb,
    corners: Option<([f64; 3], [f64; 3])>,
    domain: Aabb,
    options: &Options,
    clearance: f64,
) -> Result<Plan, MeshError> {
    // Keep the automatic layer stack at most 20% of the fluid clearance
    // (at most 10% of channel width per wall), whatever the layer count.
    let stack_factor = if (options.growth - 1.0).abs() < 1e-12 {
        options.layers as f64
    } else {
        (options.growth.powi(options.layers as i32) - 1.0) / (options.growth - 1.0)
    };
    let default = body.size() / 250.0;
    let mut first = options.first_layer_height.unwrap_or(default);
    let mut first_clamped_from = None;
    let fits = if clearance.is_finite() && stack_factor > 0.0 {
        (0.20 * clearance) / stack_factor
    } else {
        f64::INFINITY
    };
    if options.first_layer_height.is_none() && first > fits {
        first = fits;
        first_clamped_from = Some(default);
    }
    let mut settings = MeshSettings::new(first);
    settings.layers = options.layers;
    settings.growth = options.growth;
    settings.max_cell_size = options.max_cell_size;
    settings.advanced = options.advanced.clone();
    // A first layer nobody asked for follows the cells: the top layer is
    // made exactly transition_ratio of the cell next to it, whatever level
    // the rounding or max_cell_size put that cell on. Halved, a level
    // finer, while it does not fit the fluid.
    if options.first_layer_height.is_none() {
        let cell = Sizing::derive(&settings, domain.size())?.wall_cell;
        let per_top = settings.growth.powi(settings.layers as i32 - 1);
        let mut h1 = settings.advanced.transition_ratio * cell / per_top;
        if fits > 0.0 {
            while h1 > fits {
                h1 *= 0.5;
            }
        }
        settings.first_layer_height = h1;
    }
    // The box round the body need not be as fine as the body: as coarse as
    // about a sixteenth of its smallest side, unless asked otherwise.
    if let (Some((lo, hi)), true) = (corners, options.auto_bare_coarsening) {
        let extent = (0..3).map(|i| hi[i] - lo[i]).fold(f64::INFINITY, f64::min);
        let wall_cell = Sizing::derive(&settings, domain.size())?.wall_cell;
        let levels = ((extent / 16.0) / wall_cell).log2().floor();
        settings.advanced.bare_coarsening = levels.clamp(0.0, 6.0) as u32;
    }
    let sizing = Sizing::derive(&settings, domain.size())?;
    Ok(Plan { settings, sizing, domain, first_clamped_from })
}

/// The pieces before they were joined, for pictures.
pub struct Pieces {
    /// The remeshed wall, facing the fluid.
    pub wall: stl::TriSurface,
    pub core: PolyMesh,
    pub layers: PolyMesh,
    pub tets: PolyMesh,
}

/// A finished mesh and what went into it.
pub struct MeshOutput {
    pub mesh: PolyMesh,
    /// Cells `0..dual.core_cells` are hexes, the next `dual.layer_cells`
    /// are prism layers, the rest transition polyhedra.
    pub dual: dual::DualReport,
    pub settings: MeshSettings,
    pub sizing: Sizing,
    pub fluid_point: [f64; 3],
    /// The surface, with the box round it if there is one.
    pub bounds: Aabb,
    pub wall_report: remesh::RemeshStats,
    pub layer_report: layers::LayerReport,
    /// Validity, OpenFOAM style.
    pub check: check::CheckReport,
    /// The numbers checkMesh reports: non-orthogonality, skewness, ...
    pub quality: check::Quality,
    pub pieces: Pieces,
}

/// Meshes the fluid inside `input.surface` (or round it, in a box). TetGen
/// works in `workdir`.
pub fn mesh(input: MeshInput, workdir: &Path, obs: &mut dyn Observer) -> Result<MeshOutput, MeshError> {
    let MeshInput {
        name,
        surface: mut input,
        parts: mut input_parts,
        mut part_names,
        outside,
        fluid_point,
        layer_parts,
        patch_kinds,
        options,
        refinement,
        yplus,
    } = input;
    let body_bb = input.bbox().ok_or(MeshError::NoTriangles)?;
    // Flow round the body: a box round it becomes part of the surface, and
    // the space between the two is meshed like any other inside.
    let n_body_parts = part_names.len();
    let corners = outside.as_ref().map(|o| box_corners(&body_bb, o)).transpose()?;
    if let Some((lo, hi)) = corners {
        add_box(&mut input, &mut input_parts, &mut part_names, lo, hi);
    }
    let bb = input.bbox().ok_or(MeshError::NoTriangles)?;
    let (size, centre) = (bb.size(), bb.center());
    // A cube just round the surface: everything outside it is solid anyway.
    let domain = Aabb::from_center_size(centre, [1.02 * size; 3]);
    // The point the fluid is flooded from, and its distance to the wall:
    // a lower bound on how thick the fluid is.
    let material_point = match fluid_point {
        Some(p) => p,
        None => crate::inside::find_fluid_point(&input, 4000).ok_or(MeshError::NoFluidPoint)?.0,
    };
    let clearance = TriangleBvh::build(&input).closest_point(material_point).map_or(f64::INFINITY, |h| h.dist2.sqrt());
    let plan = plan_in(&body_bb, corners, domain, &options, clearance)?;
    let (settings, sizing) = (plan.settings, plan.sizing);
    let first = settings.first_layer_height;
    if let Some(default) = plan.first_clamped_from {
        obs.log(&format!("fluid only {clearance:.3e} from the wall there; first layer {first:.3e} instead of {default:.3e}"));
    }
    obs.log(&format!(
        "{name}: {} triangles, first layer {first:.3e}, fluid from [{:.4}, {:.4}, {:.4}]\n{sizing}\n",
        input.num_tris(),
        material_point[0],
        material_point[1],
        material_point[2]
    ));

    // Parts with layers (all of them by default).
    let unknown = |n: &String| MeshError::UnknownPart { name: n.clone(), parts: part_names.clone() };
    let layered_parts: Vec<bool> = match &layer_parts {
        // All parts of the surface, not the box round it.
        None => (0..part_names.len()).map(|p| p < n_body_parts).collect(),
        Some(names) => {
            if let Some(n) = names.iter().find(|n| !part_names.contains(n)) {
                return Err(unknown(n));
            }
            part_names.iter().map(|n| names.contains(n)).collect()
        }
    };
    if let Some((n, _)) = patch_kinds.iter().find(|(n, _)| !part_names.contains(n)) {
        return Err(unknown(n));
    }

    // Refinement from a solution: target sizes from a first run.
    let mut field = match &refinement {
        Some(r) => {
            let input_part = |want: bool| {
                TriangleBvh::build(&stl::TriSurface {
                    points: input.points.clone(),
                    tris: input.tris.iter().zip(&input_parts).filter(|(_, &p)| layered_parts[p as usize] == want).map(|(t, _)| *t).collect(),
                })
            };
            let (layered_in, bare_in) = (input_part(true), input_part(false));
            // Next to walls with layers, exclude cells strictly inside the
            // prism boundary layer (whose wall-normal shear is large by
            // definition) rather than the full global keep_out, so narrow
            // internal constrictions (orifices, valves, underbody gaps) keep
            // their core and free-shear flow indicators instead of discarding
            // them.
            let wall_excl = if yplus.as_ref().is_some_and(|y| y.local_delta.is_some()) {
                sizing.stack_height + 0.5 * sizing.wall_cell
            } else {
                sizing.stack_height
            };
            let refinable = |p: [f64; 3], h: f64| {
                let near = |bvh: &TriangleBvh, d: f64| bvh.closest_point_within(p, d).is_some();
                !near(&layered_in, wall_excl) && !near(&bare_in, 0.75 * h)
            };
            let core_max_level = (sizing.wall_level + 2).min(crate::octree::MORTON_BITS);
            let core_min_size = domain.size() / (1u64 << core_max_level) as f64;
            let f = SizeField::from_samples_with_eps(
                &r.cells,
                domain.min,
                domain.size(),
                core_max_level,
                core_min_size,
                sizing.coarse_cell,
                r.factor,
                r.fixed_eps,
                refinable,
            )
            .map_err(MeshError::Refinement)?;
            obs.log(&format!("refinement from {}: {}", r.source, f.report));
            Some(f)
        }
        None => None,
    };

    // 1. Wall: heal and remesh, finer on parts with layers than without.
    let t = begin(obs, Stage::Wall)?;
    let mut remesh_settings = remesh::RemeshSettings::new(sizing.surface_size);
    remesh_settings.part_target = layered_parts.iter().map(|&l| if l { sizing.surface_size } else { sizing.bare_surface_size }).collect();
    // Columns sliding along an unlayered part push it back: keep it fine
    // for a keep-out distance before it coarsens.
    remesh_settings.fine_near = sizing.keep_out;
    remesh_settings.noisy_input = options.noisy_surface;
    if let Some(f) = &field {
        // Triangles refine smoothly under refined hex zones so narrow
        // constrictions and sharp features (e.g. orifice lips) match the
        // refined hex core instead of meeting fine hexes with coarse wall
        // triangles.
        let ratio = sizing.bare_surface_size / sizing.bare_cell;
        let core_max_level = (sizing.wall_level + 2).min(crate::octree::MORTON_BITS);
        let core_min_size = domain.size() / (1u64 << core_max_level) as f64;
        let min_surf = if yplus.as_ref().is_some_and(|y| y.local_delta.is_some()) {
            0.5 * sizing.surface_size
        } else {
            (0.25 * sizing.surface_size).max(core_min_size)
        };
        remesh_settings.size_sources = f.sources.iter().map(|&(p, t)| (p, (ratio * t).max(min_surf))).collect();
    }
    let (mut wall, parts, rs) = remesh::remesh_parts(&input, &input_parts, &remesh_settings);
    // Layers grow along the normals: every piece of the wall faces the
    // fluid (inwards on an outer surface, outwards on a body inside it).
    crate::inside::orient_into_fluid(&mut wall);
    obs.step(
        Stage::Wall,
        t.elapsed(),
        &format!(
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
    let t = begin(obs, Stage::Layers)?;
    let mut parts = parts;
    let layered: Vec<bool> = parts.iter().map(|&p| layered_parts[p as usize]).collect();
    let room = crate::fan::room_behind_fans(&mut wall, &mut parts, &layered);
    if room > 0 {
        obs.log(&format!("            {room} unlayered edges split behind fans that end on them"));
    }
    let layered: Vec<bool> = parts.iter().map(|&p| layered_parts[p as usize]).collect();
    let spec = layers::LayerSpec::from_settings(&settings);
    let (lay, lrep) = match &yplus {
        Some(y) => {
            let target_h1 = |p: [f64; 3]| y.shear.first_height(p, y.yplus);
            let hs: Vec<f64> = wall.points.iter().map(|&p| target_h1(p)).filter(|h| h.is_finite()).collect();
            let refined = hs.iter().filter(|&&h| h < 0.999 * first).count();
            let min_h1 = hs.iter().copied().fold(first, f64::min);
            if let Some(ld) = &y.local_delta {
                let core_max_level = (sizing.wall_level + 2).min(crate::octree::MORTON_BITS);
                let core_min_size = domain.size() / (1u64 << core_max_level) as f64;
                let band = layers::LayerBand::for_yplus(y.yplus);
                obs.log(&format!(
                    "y+ {} + volume-capped local δ99 from {} (nu {:e}, δ_min {:.1} mm, cap {:.1} mm, ΔCp0 thr {:.3}, handoff 0.75*h_core): {refined} of {} wall points refine h1 locally down to {min_h1:.3e} m",
                    y.yplus,
                    y.source,
                    y.shear.nu,
                    ld.delta_min * 1e3,
                    ld.delta_cap * 1e3,
                    ld.edge_threshold,
                    wall.points.len()
                ));
                let target_stack = |p: [f64; 3], n: [f64; 3]| {
                    ld.delta_at_with_field(
                        p,
                        n,
                        field.as_ref(),
                        sizing.coarse_level,
                        core_min_size,
                        sizing.wall_cell,
                        settings.layers as usize,
                        settings.growth,
                        0.75,
                    )
                };
                layers::grow_on_local(&wall, &spec, &layered, &target_h1, &target_stack, band)
            } else {
                obs.log(&format!(
                    "y+ {} from the wall shear of {} (nu {:e}): {refined} of {} wall points refine h1 locally down to {min_h1:.3e} m (smooth stack)",
                    y.yplus,
                    y.source,
                    y.shear.nu,
                    wall.points.len()
                ));
                layers::grow_on_first_height(&wall, &spec, &layered, &target_h1)
            }
        }
        None => layers::grow_on(&wall, &spec, &layered),
    };
    if yplus.as_ref().is_some_and(|y| y.local_delta.is_some()) {
        let (_, mut hs, _) = lay.layered_wall_and_heights();
        if !hs.is_empty() {
            hs.sort_by(f64::total_cmp);
            let q = |f: f64| hs[((hs.len() - 1) as f64 * f).round() as usize] * 1e3;
            obs.log(&format!(
                "local prism stack height quantiles: min {:.1} mm, p10 {:.1} mm, median {:.1} mm, p90 {:.1} mm, max {:.1} mm",
                q(0.0), q(0.10), q(0.50), q(0.90), q(1.0)
            ));
        }
    }
    let layer_mesh = layers::layer_mesh(&lay);
    obs.step(
        Stage::Layers,
        t.elapsed(),
        &format!(
            "{} prisms, {} invalid, {} vertices compressed, {} sliding along unlayered parts, {} where the top crosses itself, {} under a flat top, {} node offset",
            lrep.n_prisms, lrep.n_bad_prisms, lrep.n_compressed, lrep.n_sliding, lrep.n_top_crossings, lrep.n_flat_tops, lrep.n_node_fallback
        ),
    );

    if lrep.n_bad_prisms > 0 || lrep.shrink_folds > 0 {
        obs.log(&lrep.to_string());
    }

    // 3. Hex core: refine, find the fluid, carve room for layers and transition.
    let t = begin(obs, Stage::HexCore)?;
    let wall_bvh = TriangleBvh::build(&wall);
    let top_bvh = TriangleBvh::build(&lay.top_surface());
    let part_surface = |want: bool| stl::TriSurface {
        points: wall.points.clone(),
        tris: wall.tris.iter().zip(&layered).filter(|(_, &l)| l == want).map(|(t, _)| *t).collect(),
    };
    let layered_bvh = TriangleBvh::build(&part_surface(true));
    let bare_bvh = TriangleBvh::build(&part_surface(false));
    // Bidirectional layer-to-core coupling: where the outermost prism layer is
    // thinner than 0.5 * wall_cell, refine the adjacent octree cells down to
    // <= 2 * h_top (clamped to core_min_size) so transition polies never jump
    // abruptly in volume above thin boundary-layer stacks.
    if yplus.as_ref().is_some_and(|y| y.local_delta.is_some()) {
        if let Some(ref mut f) = field {
            let core_max_level = (sizing.wall_level + 2).min(crate::octree::MORTON_BITS);
            let core_min_size = domain.size() / (1u64 << core_max_level) as f64;
            let top_heights = lay.top_surface_and_last_layer_heights();
            let mut coupled = 0usize;
            for (q_top, h_top, e_tri) in top_heights {
                // Keep hex cells outside thin prism tops <= 2 * h_top, while
                // never forcing hexes finer than 0.5 * local_tri_edge (avoiding
                // tiny hexes meeting wide prism-top triangles).
                let min_match = core_min_size.max(0.5 * e_tri);
                let h_core_cap = (2.0 * h_top).clamp(min_match, sizing.wall_cell);
                if h_core_cap < 0.99 * sizing.wall_cell {
                    f.add_target_region(q_top, h_core_cap, 2.0 * h_core_cap);
                    coupled += 1;
                }
            }
            if coupled > 0 {
                obs.log(&format!(
                    "bidirectional BL->core transition: {coupled} top faces refined adjacent hex core to <= 2*h_top"
                ));
            }
        }
    }
    let mut tree = classify::refine_near_surfaces(&domain, &layered_bvh, Some(&bare_bvh), field.as_ref(), &sizing);
    let cut = classify::mark_cut(&tree, &wall_bvh);
    let corner = [domain.min[0] + 0.01 * size, domain.min[1] + 0.01 * size, domain.min[2] + 0.01 * size];
    // The domain's corner lies outside the surface: the flood must never
    // reach it.
    let must_be_solid = vec![corner];
    let mut class =
        classify::flood_fill(&tree, &Orthotree::build(&tree), &cut, material_point, &must_be_solid).map_err(MeshError::Fluid)?;
    // The core keeps the layer stack plus a cell away from walls with
    // layers, one cell from walls without, and one cell from the layer top.
    // From walls without layers, a cell's distance is counted in its own
    // size: where the cells there are finer than elsewhere on those walls
    // (near the layered walls, or refined from a solution), so is the band.
    if field.is_some() || yplus.as_ref().is_some_and(|y| y.local_delta.is_some()) {
        let (lay_wall, tri_stack, tri_edge) = lay.layered_wall_and_heights();
        let lay_wall_bvh = TriangleBvh::build(&lay_wall);
        let max_stack = tri_stack.iter().copied().fold(0.0f64, f64::max).max(sizing.stack_height);
        let peel = settings.advanced.peel_layers as f64;
        classify::carve_gap_local_wall(&tree, &lay_wall_bvh, &tri_stack, &tri_edge, max_stack, sizing.top_clearance, peel, &mut class);
        let zero_stack = vec![0.0; tri_edge.len()];
        classify::carve_gap_local_wall(&tree, &top_bvh, &zero_stack, &tri_edge, 0.0, sizing.top_clearance, peel, &mut class);
        classify::carve_gap_local(
            &tree,
            &[(&bare_bvh, sizing.bare_clearance, peel)],
            &mut class,
        );
    } else {
        classify::carve_gap_local(
            &tree,
            &[
                (&layered_bvh, sizing.keep_out, 0.0),
                (&bare_bvh, sizing.bare_clearance, settings.advanced.peel_layers as f64),
                (&top_bvh, sizing.top_clearance, 0.0),
            ],
            &mut class,
        );
    }
    classify::coarsen_solid(&mut tree, &mut class, sizing.balance);
    let core = polymesh::core_mesh(&tree, &Orthotree::build(&tree), &class);
    obs.step(Stage::HexCore, t.elapsed(), &format!("{} hexes", core.n_cells));

    // 4. Fill the gap between layers and core with tets.
    let t = begin(obs, Stage::GapFill)?;
    let boundary = tetfill::gap_boundary(&core, &lay, &layer_mesh);
    let mesher = crate::settings::TetMesher::resolve(settings.advanced.tet_mesher).map_err(MeshError::TetFill)?;
    let fill = match mesher {
        crate::settings::TetMesher::TetGen => tetfill::run_tetgen(&boundary, workdir, 1.3).map_err(MeshError::TetGen)?,
        crate::settings::TetMesher::Own => {
            if std::env::var_os("HCM_KEEP_GAP").is_some() {
                let _ = std::fs::create_dir_all(workdir);
                let _ = tetfill::write_poly(&workdir.join("gap.poly"), &boundary);
            }
            let (fill, report) = crate::tet::fill(&boundary, Some(&crate::tet::refine::Quality::default())).map_err(|e| {
                // The boundary, to look at what went wrong (as TetGen's input).
                let _ = std::fs::create_dir_all(workdir);
                let poly = workdir.join("gap.poly");
                match tetfill::write_poly(&poly, &boundary) {
                    Ok(()) => MeshError::TetFill(format!("{e} (the boundary is in {})", poly.display())),
                    Err(_) => MeshError::TetFill(e),
                }
            })?;
            let r = &report.recovery;
            obs.log(&format!(
                "            own tet mesher: {} of {} missing boundary edges and {} of {} faces recovered, {} points added for it; {:?}; {:?}",
                r.segments_recovered,
                r.segments_missing,
                r.faces_recovered,
                r.faces_missing,
                r.steiner_points,
                report.refine,
                report.improve
            ));
            fill
        }
    };
    let tet_mesh = tetfill::tet_mesh(&fill);
    obs.step(Stage::GapFill, t.elapsed(), &format!("{} tets", fill.tets.len()));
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
        obs.log(&format!("            tets under 10 deg by corners: {flat:?}"));
    }

    // 5. Turn tets and prisms into polyhedra and join everything.
    let t = begin(obs, Stage::Polyhedra)?;
    let (mut mesh, drep) =
        dual::assemble(&core, &lay, &fill, &parts, &part_names, settings.advanced.gap_tilt).map_err(MeshError::Assemble)?;
    let open = dual::open_cell_edges(&mesh);
    if !open.is_empty() {
        obs.log(&format!("WARNING: {} cells do not close (first {}); please report this case", open.len(), open[0].0));
        if std::env::var("HCM_OPEN").is_ok() {
            let ft = drep.core_cells + drep.layer_cells;
            for &(c, (a, b)) in open.iter().take(6) {
                let info = if c >= ft { format!("{:?}", drep.trans_info[c - ft]) } else { "core/layer".into() };
                obs.log(&format!("OPEN cell {c} {info} edge {a}-{b} at {:.5?} {:.5?}", mesh.points[a as usize], mesh.points[b as usize]));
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
                        obs.log(&format!(
                            "   face {f} {} owner {} other {other} {oi} pts {:?}",
                            dual::FACE_KINDS[drep.face_kind[f] as usize],
                            mesh.owner[f],
                            pts
                        ));
                    }
                }
            }
        }
    }
    // Patch types asked for by name; the rest keep the guess.
    for (name, kind) in &patch_kinds {
        for p in mesh.patches.iter_mut().filter(|p| &p.name == name) {
            p.kind = *kind;
        }
    }
    obs.step(
        Stage::Polyhedra,
        t.elapsed(),
        &format!("{} cells ({} hex, {} layer, {} transition)", mesh.n_cells, drep.core_cells, drep.layer_cells, drep.transition_cells),
    );

    // 6a. Tilt the faces between hexes of different size.
    if settings.advanced.level_step_tilt > 0.0 {
        let t = begin(obs, Stage::HexSteps)?;
        let step_faces = |mesh: &PolyMesh| {
            let g = check::geometry(mesh);
            let (mut n, mut sum) = (0usize, 0.0);
            for f in 0..mesh.neighbour.len() {
                let (o, nb) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
                let (vo, vn) = (g.cell_volumes[o], g.cell_volumes[nb]);
                if o >= drep.core_cells || nb >= drep.core_cells || vo.max(vn) < 4.0 * vo.min(vn) {
                    continue;
                }
                let d = crate::geom::sub(g.cell_centres[nb], g.cell_centres[o]);
                let a = g.face_areas[f];
                n += 1;
                sum += (crate::geom::dot(d, a) / (crate::geom::norm(d) * crate::geom::norm(a))).clamp(-1.0, 1.0).acos().to_degrees();
            }
            (n, sum / n.max(1) as f64)
        };
        let before = step_faces(&mesh);
        let treated = optimize::tilt_level_steps(&mut mesh, drep.core_cells, settings.advanced.level_step_tilt);
        let after = step_faces(&mesh);
        obs.step(
            Stage::HexSteps,
            t.elapsed(),
            &format!("{treated} coarse faces tilted; {} faces between hexes of different size, mean {:.1} -> {:.1} deg", before.0, before.1, after.1),
        );
    }

    // 6. Quality pass on the transition cells.
    let first_transition = drep.core_cells + drep.layer_cells;
    let mergeable: Vec<bool> = (0..mesh.n_cells).map(|c| c >= first_transition).collect();
    if options.optimise {
        let t = begin(obs, Stage::Quality)?;
        let orep = optimize::optimize(&mut mesh, &drep.free_points, &mergeable, 10);
        obs.step(Stage::Quality, t.elapsed(), &format!("{} points moved, {} cell pairs merged, {} faces stuck in the pyramid test", orep.points_moved, orep.merged_cells, orep.stuck));
    }

    // Check.
    let report = check::check(&mesh);
    let q = check::quality(&mesh, &check::geometry(&mesh));
    obs.log(&format!("\n{report}"));
    obs.log(&format!(
        "non-orthogonality max {:.1} mean {:.1} deg, skewness max {:.2}, failed face pyramids {}, failed face tets {}, not decomposable {}",
        q.max_non_ortho_deg,
        q.mean_non_ortho_deg,
        q.max_skewness,
        q.bad_pyramid_faces.len(),
        q.bad_face_tets.len(),
        q.undecomposable_faces.len()
    ));
    if let Some(f) = q.max_non_ortho_face {
        let c = check::face_centre_area(&mesh.points, &mesh.faces[f]).0;
        obs.log(&format!(
            "worst non-orthogonality at [{:.4}, {:.4}, {:.4}], a {} face",
            c[0],
            c[1],
            c[2],
            dual::FACE_KINDS.get(drep.face_kind.get(f).copied().unwrap_or(u8::MAX) as usize).unwrap_or(&"?")
        ));
    }
    diagnose(&mesh, &drep, &q, !options.optimise, obs);

    Ok(MeshOutput {
        mesh,
        dual: drep,
        settings,
        sizing,
        fluid_point: material_point,
        bounds: bb,
        wall_report: rs,
        layer_report: lrep,
        check: report,
        quality: q,
        pieces: Pieces { wall, core, layers: layer_mesh, tets: tet_mesh },
    })
}

/// Checks for cancelling, tells the observer, and starts the clock.
fn begin(obs: &mut dyn Observer, stage: Stage) -> Result<Instant, MeshError> {
    if obs.cancelled() {
        return Err(MeshError::Cancelled);
    }
    obs.start(stage);
    Ok(Instant::now())
}

/// Where the trouble is in a finished mesh, by kinds of cell, for the
/// report.
fn diagnose(mesh: &PolyMesh, drep: &dual::DualReport, q: &check::Quality, skipped_optimise: bool, obs: &mut dyn Observer) {
    let first_transition = drep.core_cells + drep.layer_cells;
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
            obs.log(&format!("not decomposable by cells: {by:?}"));
        }
        // Volume jumps: which kinds of cell meet at them.
        let g = check::geometry(mesh);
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
        obs.log(&format!(
            "volume ratio across faces: worst {:.1e}, {} below 0.1 {mild:?}, {} below 0.01 {jumps:?}",
            q.min_volume_ratio,
            q.n_volume_ratio_01,
            q.volume_jump_faces.len()
        ));
        // Non-orthogonality by the kinds of cell on either side.
        let mut stats: std::collections::BTreeMap<String, (usize, f64, usize)> = Default::default();
        for f in 0..mesh.neighbour.len() {
            let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
            let d = crate::geom::sub(g.cell_centres[n], g.cell_centres[o]);
            let a = g.face_areas[f];
            let ang = (crate::geom::dot(a, d) / (crate::geom::norm(a) * crate::geom::norm(d)).max(1e-300)).clamp(-1.0, 1.0).acos().to_degrees();
            let mut pair = [kind(o as u32), kind(n as u32)];
            pair.sort();
            let e = stats.entry(pair.join("-")).or_insert((0, 0.0, 0));
            e.0 += 1;
            e.1 += ang;
            e.2 += (ang > 40.0) as usize;
        }
        let parts: Vec<String> = stats.iter().map(|(k, (n, s, b))| format!("{k} {n} mean {:.1} >40: {b}", s / *n as f64)).collect();
        obs.log(&format!("non-orthogonality by cells: {}", parts.join(", ")));
    }
    if skipped_optimise && !q.bad_face_tets.is_empty() {
        // Face indices still match the dual's tags only without the quality
        // pass (it can merge cells).
        let mut by: std::collections::BTreeMap<&str, usize> = Default::default();
        for &f in &q.bad_face_tets {
            *by.entry(dual::FACE_KINDS[drep.face_kind[f] as usize]).or_insert(0) += 1;
        }
        obs.log(&format!("failed face tets by how the face was made: {by:?}"));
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
        obs.log(&format!("  by node kind of the two cells (c core, l layer top, s interior, * split): {nodes:?}"));
        let mut skew: std::collections::BTreeMap<String, usize> = Default::default();
        for &f in &q.skew_faces {
            let n = if f < mesh.neighbour.len() { label(mesh.neighbour[f]) } else { "boundary".into() };
            let mut pair = [label(mesh.owner[f]), n];
            pair.sort();
            *skew.entry(format!("{} {}", dual::FACE_KINDS[drep.face_kind[f] as usize], pair.join("-"))).or_insert(0) += 1;
        }
        obs.log(&format!("  skewness over 4 by face and cells: {skew:?}"));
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
        let g = check::geometry(mesh);
        let mut by: std::collections::BTreeMap<String, usize> = Default::default();
        let mut bad: Vec<usize> = q.bad_pyramid_faces.clone();
        bad.extend(&q.severe_non_ortho_faces);
        bad.sort_unstable();
        bad.dedup();
        for &f in &bad {
            let n = if f < mesh.neighbour.len() { kind(mesh.neighbour[f]) } else { "boundary" };
            *by.entry(format!("{}-{}", kind(mesh.owner[f]), n)).or_insert(0) += 1;
        }
        obs.log(&format!("bad faces (pyramid or > 70 deg) by cells: {by:?}"));
        if let Ok(which) = std::env::var("HCM_LBAD") {
            // `pyramids`: every face that fails the pyramid test; else the
            // first 40 bad or skewed faces.
            let mut bad: Vec<usize> = bad.clone();
            bad.extend(&q.skew_faces);
            if which == "pyramids" {
                bad = q.bad_pyramid_faces.clone();
            }
            let take = if which == "pyramids" { bad.len() } else { 40 };
            for &f in bad.iter().take(take) {
                if f >= mesh.neighbour.len() {
                    continue;
                }
                let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
                let a = g.face_areas[f];
                let d = crate::geom::sub(g.cell_centres[n], g.cell_centres[o]);
                let ang = (crate::geom::dot(a, d) / (crate::geom::norm(a) * crate::geom::norm(d))).acos().to_degrees();
                obs.log(&format!(
                    "LBAD {f} {} pts {} ang {ang:.0} fc {:.4?} nrm {:.2?} co {:.4?} vo {:.2e} cn {:.4?} vn {:.2e}",
                    dual::FACE_KINDS[drep.face_kind[f] as usize],
                    mesh.faces[f].len(),
                    g.face_centres[f],
                    crate::geom::normalize(a).unwrap_or([0.0; 3]),
                    g.cell_centres[o],
                    g.cell_volumes[o],
                    g.cell_centres[n],
                    g.cell_volumes[n]
                ));
                let ft = drep.core_cells + drep.layer_cells;
                if o >= ft && o - ft < drep.trans_info.len() {
                    let (node, secs, k) = drep.trans_info[o - ft];
                    let nf = mesh.owner.iter().filter(|&&c| c as usize == o).count()
                        + mesh.neighbour.iter().filter(|&&c| c as usize == o).count();
                    obs.log(&format!("     owner cell {o}: node {node} kind {k}, {secs} sectors, {nf} faces"));
                } else {
                    obs.log(&format!("     owner cell {o}: {}", if o < drep.core_cells { "core" } else { "layer" }));
                }
                if n >= ft && n - ft < drep.trans_info.len() {
                    let (node, secs, k) = drep.trans_info[n - ft];
                    let nf = mesh.owner.iter().filter(|&&c| c as usize == n).count()
                        + mesh.neighbour.iter().filter(|&&c| c as usize == n).count();
                    obs.log(&format!("     neighbour cell {n}: node {node} kind {k}, {secs} sectors, {nf} faces"));
                }
            }
        }
        for &f in bad.iter().step_by((bad.len() / 8).max(1)).take(8) {
            let c = g.face_centres[f];
            obs.log(&format!("   at [{:.4}, {:.4}, {:.4}]", c[0], c[1], c[2]));
        }
    }
}

/// A box from `lo` to `hi` as six new parts, `box_xmin` ... `box_zmax`,
/// two triangles a side, normals out of the box.
fn add_box(s: &mut stl::TriSurface, parts: &mut Vec<u32>, names: &mut Vec<String>, lo: [f64; 3], hi: [f64; 3]) {
    let corner = |i: usize| [if i & 1 == 0 { lo[0] } else { hi[0] }, if i & 2 == 0 { lo[1] } else { hi[1] }, if i & 4 == 0 { lo[2] } else { hi[2] }];
    let base = s.points.len() as u32;
    s.points.extend((0..8).map(corner));
    // Each side wound so that its normal points out of the box.
    let sides: [(&str, [u32; 4]); 6] = [
        ("box_xmin", [0, 4, 6, 2]),
        ("box_xmax", [1, 3, 7, 5]),
        ("box_ymin", [0, 1, 5, 4]),
        ("box_ymax", [2, 6, 7, 3]),
        ("box_zmin", [0, 2, 3, 1]),
        ("box_zmax", [4, 5, 7, 6]),
    ];
    for (name, q) in sides {
        let p = names.len() as u32;
        names.push(name.to_string());
        s.tris.push([base + q[0], base + q[1], base + q[2]]);
        s.tris.push([base + q[0], base + q[2], base + q[3]]);
        parts.extend([p, p]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plan_derives_sizes_without_a_mesh() {
        let body = Aabb::new([0.0; 3], [1.0; 3]);
        let p = plan(&body, None, &Options::default(), None).unwrap();
        // About 1/250 of the body, made to fit the cells: the top layer is
        // half the cell at the wall.
        let h1 = p.settings.first_layer_height;
        assert!(h1 > 0.7 / 250.0 && h1 < 1.42 / 250.0, "{h1}");
        assert!((p.sizing.top_layer_height / p.sizing.wall_cell - 0.5).abs() < 1e-12);
        assert!(p.first_clamped_from.is_none() && p.warning().is_none());
        assert!(p.sizing.wall_cell > 0.0 && p.sizing.wall_cell < p.domain.size());

        // Thin fluid lowers the default first layer, not a given one.
        let p = plan(&body, None, &Options::default(), Some(0.02)).unwrap();
        assert!(p.settings.first_layer_height <= 0.001);
        assert!((p.sizing.top_layer_height / p.sizing.wall_cell - 0.5).abs() < 1e-12);
        assert_eq!(p.first_clamped_from, Some(1.0 / 250.0));
        let given = Options { first_layer_height: Some(0.003), ..Options::default() };
        assert_eq!(plan(&body, None, &given, Some(0.02)).unwrap().settings.first_layer_height, 0.003);
    }

    #[test]
    fn layers_follow_smaller_cells_unless_given() {
        let body = Aabb::new([0.0; 3], [1.0; 3]);
        // Cells far below what the default layers would want.
        let fine = Options { max_cell_size: Some(0.005), ..Options::default() };
        let p = plan(&body, None, &fine, None).unwrap();
        assert!(p.sizing.wall_cell <= 0.005);
        assert!((p.sizing.top_layer_height / p.sizing.wall_cell - 0.5).abs() < 1e-12);
        assert!(p.warning().is_none());
        // A given first layer stays, and is warned about.
        let given = Options { first_layer_height: Some(0.004), ..fine };
        let p = plan(&body, None, &given, None).unwrap();
        assert_eq!(p.settings.first_layer_height, 0.004);
        assert!(p.warning().is_some());
    }

    #[test]
    fn plan_with_a_box() {
        let body = Aabb::new([0.0; 3], [1.0; 3]);
        let p = plan(&body, Some(&Outside::Factor(4.0)), &Options::default(), None).unwrap();
        assert_eq!(p.domain.size(), 1.02 * 4.0);
        // The box's walls get coarser than the body's.
        assert!(p.settings.advanced.bare_coarsening > 0);
        let fixed = Options { auto_bare_coarsening: false, ..Options::default() };
        assert_eq!(plan(&body, Some(&Outside::Factor(4.0)), &fixed, None).unwrap().settings.advanced.bare_coarsening, 0);
        // A box that does not contain the body is refused.
        let small = Outside::Corners([0.1; 3], [2.0; 3]);
        assert!(matches!(plan(&body, Some(&small), &Options::default(), None), Err(MeshError::BoxTooSmall { .. })));
    }

    #[test]
    fn cancelled_before_the_first_step() {
        struct Stop;
        impl Observer for Stop {
            fn cancelled(&self) -> bool {
                true
            }
        }
        // A small closed surface: a tetrahedron.
        let surface = stl::TriSurface {
            points: vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            tris: vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]],
        };
        let loaded = stl::LoadStats { parts: vec![0; 4], part_names: vec!["body".into()], ..Default::default() };
        let mut input = MeshInput::new("tet", surface, loaded);
        input.outside = Some(Outside::Factor(4.0));
        let dir = std::env::temp_dir().join(format!("hcm-cancel-{}", std::process::id()));
        assert!(matches!(mesh(input, &dir, &mut Stop), Err(MeshError::Cancelled)));
    }
}
