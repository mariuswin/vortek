//! Meshing a case with the poly-hexcore mesher.
//!
//! What the case says goes to the mesher: the box round the geometry, the
//! fluid point, the first layer height and the layers. Layers grow on the
//! parts named in `layers_on`, or else on the no-slip walls (on every part
//! if the case has no boundary conditions yet). Patch types follow the
//! boundary conditions: walls are `wall`, symmetry planes `symmetry`, the
//! rest `patch`.
//!
//! A new mesh makes earlier results meaningless, so they are removed.

use hexcoremesher::foam;
use hexcoremesher::pipeline::{self, MeshInput, Observer, Outside, Refinement, YPlusSizing};
use hexcoremesher::polymesh::PatchKind;
use hexcoremesher::stl::LoadStats;
use vortek_case::model::glob;
use vortek_case::{Around, Boundary, Case, Inflow, Mesher, Turbulence, WallTreatment};

use crate::{EngineError, Project, geometry, io, message};

/// The sides of the box round the geometry, as the mesher names them.
pub const BOX_SIDES: [&str; 6] = ["box_xmin", "box_xmax", "box_ymin", "box_ymax", "box_zmin", "box_zmax"];

/// What came out.
#[derive(Clone, Debug)]
pub struct MeshSummary {
    pub cells: usize,
    pub hexes: usize,
    pub layer_cells: usize,
    pub polyhedra: usize,
    pub max_non_ortho_deg: f64,
    pub max_skewness: f64,
    /// Faces checkMesh would report as failed pyramids; must be none.
    pub bad_pyramids: usize,
    /// Patches with their types.
    pub patches: Vec<(String, &'static str)>,
    /// Result folders of the old mesh that were removed.
    pub removed_results: Vec<String>,
}

fn kind_of(boundary: &Boundary) -> PatchKind {
    match boundary {
        Boundary::Wall => PatchKind::Wall,
        Boundary::Symmetry => PatchKind::Symmetry,
        _ => PatchKind::Patch,
    }
}

pub(crate) fn stack_factor(layers: u32, growth: f64) -> f64 {
    if (growth - 1.0).abs() < 1e-12 {
        layers as f64
    } else {
        (growth.powi(layers as i32) - 1.0) / (growth - 1.0)
    }
}

/// Flow speed from the case's freestream or velocity inlets, if any.
pub(crate) fn reference_speed(case: &Case) -> Option<f64> {
    let norm = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if let Some(v) = case.boundaries.values().find_map(|b| match b {
        Boundary::Freestream { velocity, .. } => Some(norm(*velocity)),
        _ => None,
    }) && v > 0.0
    {
        return Some(v);
    }
    let speed = case
        .boundaries
        .values()
        .filter_map(|b| match b {
            Boundary::VelocityInlet { inflow: Inflow::Speed(s), .. } => Some(s.abs()),
            Boundary::VelocityInlet { inflow: Inflow::Velocity(v), .. } => Some(norm(*v)),
            _ => None,
        })
        .fold(0.0f64, f64::max);
    (speed > 0.0).then_some(speed)
}

/// Characteristic dimensions of the geometry:
/// `(re_length, stream_length, min_extent, domain_size)`.
pub(crate) fn scales(case: &Case, bounds: &hexcoremesher::Aabb) -> (f64, f64, f64, f64) {
    let mut ext = [0, 1, 2].map(|i| (bounds.max[i] - bounds.min[i]).max(0.0));
    ext.sort_by(f64::total_cmp);
    let min_ext = ext[0].max(1e-12);
    let stream = ext[2].max(1e-12);
    let external = case.domain.around.is_some();
    let re_len = if external {
        stream
    } else if ext[0] + ext[1] > 0.0 {
        // Hydraulic diameter proxy for a duct cross-section.
        2.0 * ext[0] * ext[1] / (ext[0] + ext[1])
    } else {
        stream
    };
    let domain_size = match &case.domain.around {
        Some(Around::Factor(f)) => 1.02 * f * stream,
        Some(Around::Box { min, max }) => {
            1.02 * [0, 1, 2].map(|i| (max.0[i] - min.0[i]).abs()).into_iter().fold(0.0f64, f64::max).max(stream)
        }
        None => 1.02 * stream,
    };
    (re_len, stream, min_ext, domain_size)
}

/// Layer count, growth and first-layer height for the first (unrefined) mesh.
/// Always uses 3 lean layers by default, with an analytical y+ ≈ 50 estimate
/// for turbulent flows capped so the stack never swallows a channel.
pub(crate) fn initial_layer_plan(case: &Case, bounds: &hexcoremesher::Aabb) -> (u32, f64, Option<f64>) {
    let (default_layers, default_growth) = WallTreatment::initial_layers();
    let layers = case.mesh.layers.unwrap_or(default_layers);
    let growth = case.mesh.layer_growth.unwrap_or(default_growth);
    if let Some(h1) = case.mesh.first_layer_height {
        return (layers, growth, Some(h1.0));
    }
    if case.physics.turbulence == Turbulence::Laminar {
        return (layers, growth, None);
    }
    let Some(u) = reference_speed(case) else {
        return (layers, growth, None);
    };
    let (re_len, stream, min_ext, domain_size) = scales(case, bounds);
    let nu = case.physics.fluid.kinematic_viscosity();
    let re = u * re_len / nu;
    if !(re > 2000.0) {
        return (layers, growth, None);
    }
    // Schlichting turbulent skin-friction correlation for initial y+ ≈ 50.
    let cf = (2.0 * re.log10() - 0.65).powf(-2.3);
    let u_tau = u * (0.5 * cf).sqrt();
    let h1_phys = 2.0 * WallTreatment::WallFunctions.yplus() * nu / u_tau;

    let sf = stack_factor(layers, growth);
    let top_factor = growth.powi(layers.saturating_sub(1) as i32);
    let stack_cap = if case.domain.around.is_some() { 0.05 * stream } else { 0.10 * min_ext };
    let max_cell = case.mesh.max_cell_size.map_or(domain_size / 16.0, |l| l.0);
    let h1_max = (stack_cap / sf).min(0.5 * max_cell / top_factor);
    let h1_min = (re_len / 1500.0).min(h1_max);
    let h1 = h1_phys.clamp(h1_min, h1_max);
    (layers, growth, Some(h1))
}

/// Layer count, growth, base first-layer height and target boundary-layer
/// thickness for a refined mesh from the previous run's wall shear.
fn refined_layer_plan(
    case: &Case,
    bounds: &hexcoremesher::Aabb,
    yplus: &YPlusSizing,
) -> Option<(u32, f64, f64, f64)> {
    let u_tau_med = yplus.shear.u_tau_quantile(0.50)?;
    let u_tau_low = yplus.shear.u_tau_quantile(0.20).unwrap_or(u_tau_med);
    let resolved = yplus.yplus <= 5.0;
    let growth = case.mesh.layer_growth.unwrap_or(if resolved { 1.15 } else { 1.2 });
    let nu = yplus.shear.nu;

    // `hexcoremesher` scales locally by `(first_height(p) / h1_base).min(1.0)`.
    // Basing `h1_base` on the 20th-percentile shear lets 80% of wall faces hit
    // exact local y+ while preventing stagnation regions from blowing up.
    let u_tau_base = u_tau_low.max(u_tau_med / 3.0);
    let h1_med = 2.0 * yplus.yplus * nu / u_tau_med;
    let mut h1_base = 2.0 * yplus.yplus * nu / u_tau_base;

    let (_, stream, min_ext, domain_size) = scales(case, bounds);
    let u = reference_speed(case).unwrap_or(20.0 * u_tau_med);
    let re_l = (u * stream / nu).max(1000.0);
    // Turbulent boundary-layer thickness δ99, capped so opposite walls never collide.
    let delta_99 = 0.37 * stream * re_l.powf(-0.2);
    let delta_cap = if case.domain.around.is_some() {
        0.10 * stream
    } else if resolved {
        // Keep internal stacks <= 12% of the narrowest duct dimension per wall
        // (<= 24% combined) so sliding inlet/outlet corners never fold and the
        // core keeps plenty of room to refine.
        0.12 * min_ext
    } else {
        0.10 * min_ext
    };
    let target_delta = delta_99.min(delta_cap);

    // Solve h1_med * (r^N - 1) / (r - 1) >= target_delta for N.
    let computed_layers = if (growth - 1.0).abs() < 1e-12 {
        (target_delta / h1_med).ceil() as u32
    } else {
        let arg = 1.0 + target_delta * (growth - 1.0) / h1_med;
        (arg.ln() / growth.ln()).ceil().max(1.0) as u32
    };
    // Never force 15+ layers on a low-Re flow where y+ = 1 already spans the
    // boundary layer in fewer layers (forcing too many layers squashes h1
    // below the peak-shear target and bloats the stack).
    let (lo_n, hi_n) = if resolved { (5, 40) } else { (3, 8) };
    let layers = case.mesh.layers.unwrap_or_else(|| computed_layers.clamp(lo_n, hi_n));

    if let Some(h1) = case.mesh.first_layer_height {
        h1_base = h1.0;
    } else {
        let sf = stack_factor(layers, growth);
        let top_factor = growth.powi(layers.saturating_sub(1) as i32);
        let max_cell = case.mesh.max_cell_size.map_or(domain_size / 16.0, |l| l.0);
        let h1_max = (delta_cap / sf).min(0.5 * max_cell / top_factor);
        if h1_base > h1_max && h1_max > 0.0 {
            h1_base = h1_max;
        }
    }
    Some((layers, growth, h1_base, target_delta))
}

/// The settings and derived sizes the mesher will use for the case's
/// geometry, which has these bounds: quick, without meshing.
pub fn plan(case: &vortek_case::Case, bounds: &hexcoremesher::Aabb) -> Result<pipeline::Plan, EngineError> {
    let outside = case.domain.around.as_ref().map(|a| match a {
        Around::Factor(f) => Outside::Factor(*f),
        Around::Box { min, max } => Outside::Corners(min.0, max.0),
    });
    let (layers, growth, first_layer_height) = initial_layer_plan(case, bounds);
    let mut options = pipeline::Options { first_layer_height, layers, growth, ..Default::default() };
    options.max_cell_size = case.mesh.max_cell_size.map(|l| l.0);
    if let Some(n) = case.mesh.bare_coarsening {
        options.advanced.bare_coarsening = n;
        options.auto_bare_coarsening = false;
    }
    pipeline::plan(bounds, outside.as_ref(), &options, None).map_err(|e| message(e.to_string()))
}

pub fn mesh(project: &Project, observer: &mut dyn Observer) -> Result<MeshSummary, EngineError> {
    mesh_with(project, observer, None, None)
}

/// [`mesh`], refined from a first solution and with layers sized for a
/// y+ from its wall shear, where given.
pub fn mesh_with(
    project: &Project,
    observer: &mut dyn Observer,
    refinement: Option<Refinement>,
    yplus: Option<YPlusSizing>,
) -> Result<MeshSummary, EngineError> {
    let case = project.case();
    if case.mesh.mesher == Mesher::Snappy {
        return crate::snappy::mesh(project, observer, refinement, yplus);
    }
    let g = geometry::load(project)?;
    let bounds = g.surface.bbox();
    let mut parts = g.part_names.clone();
    let loaded = LoadStats { parts: g.parts, part_names: g.part_names, ..Default::default() };
    let mut input = MeshInput::new(project.name(), g.surface, loaded);
    input.outside = case.domain.around.as_ref().map(|a| match a {
        Around::Factor(f) => Outside::Factor(*f),
        Around::Box { min, max } => Outside::Corners(min.0, max.0),
    });
    if input.outside.is_some() {
        parts.extend(BOX_SIDES.iter().map(|s| (*s).to_owned()));
    }
    input.fluid_point = case.domain.fluid_point.map(|p| p.0);
    let options = &mut input.options;
    if let (Some(y), Some(b)) = (&yplus, &bounds)
        && let Some((layers, growth, h1, target_delta)) = refined_layer_plan(case, b, y)
    {
        options.layers = layers;
        options.growth = growth;
        options.first_layer_height = Some(h1);
        let stack = h1 * stack_factor(layers, growth);
        let mode = if y.yplus <= 5.0 { "wall-resolved" } else { "wall-functions" };
        observer.log(&format!(
            "boundary layer ({mode}, y+ {:.0}): h1 {:.3e} m, {layers} layers at {growth}, stack {:.3e} m (target δ {:.3e} m)",
            y.yplus, h1, stack, target_delta
        ));
    } else if let Some(b) = &bounds {
        let (layers, growth, h1) = initial_layer_plan(case, b);
        options.layers = layers;
        options.growth = growth;
        options.first_layer_height = h1;
    } else {
        let (default_layers, default_growth) = WallTreatment::initial_layers();
        options.layers = case.mesh.layers.unwrap_or(default_layers);
        options.growth = case.mesh.layer_growth.unwrap_or(default_growth);
        options.first_layer_height = case.mesh.first_layer_height.map(|l| l.0);
    }
    options.max_cell_size = case.mesh.max_cell_size.map(|l| l.0);
    if let Some(n) = case.mesh.bare_coarsening {
        options.advanced.bare_coarsening = n;
        options.auto_bare_coarsening = false;
    }

    if let Some(p) = case.mesh.layers_on.iter().flatten().find(|p| !parts.iter().any(|n| glob(p, n))) {
        return Err(message(format!("layers_on: `{p}` matches no part; the parts are {}", parts.join(", "))));
    }
    input.layer_parts = if case.mesh.layers_on.is_none() && case.boundaries.is_empty() {
        None
    } else {
        Some(parts.iter().filter(|n| case.has_layers(n)).cloned().collect())
    };
    input.refinement = refinement;
    input.yplus = yplus;
    input.patch_kinds =
        parts.iter().filter_map(|n| case.boundary_for(n).map(|(_, b)| (n.clone(), kind_of(b)))).collect();

    let work = project.path(".vortek/tetgen");
    std::fs::create_dir_all(&work).map_err(io(&work))?;
    let done = pipeline::mesh(input, &work, observer).map_err(|e| message(e.to_string()))?;

    let removed_results = remove_results(project)?;
    let poly = project.path("constant/polyMesh");
    if poly.exists() {
        std::fs::remove_dir_all(&poly).map_err(io(&poly))?;
    }
    foam::write_poly_mesh(&poly, &done.mesh).map_err(io(&poly))?;
    let d = &done.dual;
    // For viewers, while the mesh is at hand: reading it back from
    // constant/polyMesh would cost seconds each time.
    crate::meshview::write(
        project,
        &done.mesh,
        d.core_cells,
        d.layer_cells,
        &done.quality.bad_pyramid_faces,
        &done.quality.severe_non_ortho_faces,
    )?;

    Ok(MeshSummary {
        cells: done.mesh.n_cells,
        hexes: d.core_cells,
        layer_cells: d.layer_cells,
        polyhedra: done.mesh.n_cells - d.core_cells - d.layer_cells,
        max_non_ortho_deg: done.quality.max_non_ortho_deg,
        max_skewness: done.quality.max_skewness,
        bad_pyramids: done.quality.bad_pyramid_faces.len(),
        patches: done.mesh.patches.iter().map(|p| (p.name.clone(), p.kind.openfoam_type())).collect(),
        removed_results,
    })
}

/// Removes time folders after 0 and the processor folders: results of a
/// mesh that is gone.
pub(crate) fn remove_results(project: &Project) -> Result<Vec<String>, EngineError> {
    let mut removed = Vec::new();
    let Ok(entries) = std::fs::read_dir(&project.dir) else { return Ok(removed) };
    for entry in entries.flatten() {
        let name = entry.file_name().to_string_lossy().into_owned();
        let is_time = name.parse::<f64>().is_ok_and(|t| t > 0.0);
        if (is_time || name.starts_with("processor")) && entry.path().is_dir() {
            std::fs::remove_dir_all(entry.path()).map_err(io(&entry.path()))?;
            removed.push(name);
        }
    }
    removed.sort();
    // Solver logs, postProcessing and preparation logs belong to the old run too.
    for name in ["log.simpleFoam", "log.pimpleFoam"] {
        let p = project.dir.join(name);
        if p.is_file() {
            std::fs::remove_file(&p).map_err(io(&p))?;
        }
    }
    let post = project.dir.join("postProcessing");
    if post.is_dir() {
        std::fs::remove_dir_all(&post).map_err(io(&post))?;
    }
    crate::run::remove_preparation_logs(&project.dir)?;
    Ok(removed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use hexcoremesher::Aabb;
    use hexcoremesher::refine::WallShear;
    use vortek_case::CaseFile;

    fn parse(toml: &str) -> Case {
        CaseFile::parse(toml).unwrap().case().clone()
    }

    #[test]
    fn initial_duct_uses_three_lean_layers() {
        let case = parse(
            "[physics]\nturbulence = \"kOmegaSST\"\nfluid = \"air\"\n\
             [boundary.inlet]\ntype = \"velocity-inlet\"\nvelocity = \"10 m/s\"\n\
             [boundary.outlet]\ntype = \"pressure-outlet\"\n\
             [boundary.wall]\ntype = \"wall\"\n",
        );
        // 50 mm × 100 mm × 500 mm duct.
        let bounds = Aabb::new([0.0, 0.0, 0.0], [0.5, 0.1, 0.05]);
        let (layers, growth, h1) = initial_layer_plan(&case, &bounds);
        assert_eq!(layers, 3);
        assert_eq!(growth, 1.2);
        let h1 = h1.expect("physics-estimated first layer");
        let stack = h1 * stack_factor(layers, growth);
        // Never eats more than 10% of the 50 mm height per wall.
        assert!(stack <= 0.10 * 0.05 + 1e-12, "stack {stack} too thick");
        assert!(stack > 0.001, "stack {stack} unreasonably thin");
    }

    #[test]
    fn refined_stack_adapts_to_wall_functions_and_wall_resolved() {
        let case = parse(
            "[physics]\nturbulence = \"kOmegaSST\"\nfluid = \"air\"\n\
             [boundary.inlet]\ntype = \"velocity-inlet\"\nvelocity = \"20 m/s\"\n\
             [boundary.outlet]\ntype = \"pressure-outlet\"\n\
             [boundary.wall]\ntype = \"wall\"\n",
        );
        let bounds = Aabb::new([0.0, 0.0, 0.0], [0.5, 0.1, 0.05]);
        let nu = case.physics.fluid.kinematic_viscosity();
        // Realistic u_tau ~ 1.0 m/s -> kinematic wallShearStress ~ u_tau^2 = 1.0 m^2/s^2.
        let pts = vec![[0.1, 0.0, 0.0], [0.2, 0.0, 0.0], [0.3, 0.0, 0.0], [0.4, 0.0, 0.0]];
        let tau = vec![[0.64, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.21, 0.0, 0.0]];
        let shear = WallShear::from_faces(pts, &tau, nu);

        let wf = YPlusSizing { yplus: 50.0, shear: shear.clone(), source: "test".into() };
        let (n_wf, g_wf, h1_wf, _) = refined_layer_plan(&case, &bounds, &wf).unwrap();
        assert!((3..=8).contains(&n_wf), "wf layers {n_wf}");
        assert_eq!(g_wf, 1.2);
        assert!(h1_wf * stack_factor(n_wf, g_wf) <= 0.15 * 0.05 + 1e-12);

        let wr = YPlusSizing { yplus: 1.0, shear, source: "test".into() };
        let (n_wr, g_wr, h1_wr, target_delta) = refined_layer_plan(&case, &bounds, &wr).unwrap();
        assert!((15..=40).contains(&n_wr), "wr layers {n_wr}");
        assert_eq!(g_wr, 1.15);
        assert!(h1_wr < 0.0001, "wr h1 {h1_wr} should be sub-0.1mm for y+~1");
        let stack_wr = h1_wr * stack_factor(n_wr, g_wr);
        assert!(stack_wr >= 0.8 * target_delta, "wr stack {stack_wr} should capture target delta {target_delta}");
        assert!(stack_wr <= 0.22 * 0.05 + 1e-12, "wr stack {stack_wr} must not swallow duct");
    }
}
