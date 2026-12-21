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
    if (growth - 1.0).abs() < 1e-12 { layers as f64 } else { (growth.powi(layers as i32) - 1.0) / (growth - 1.0) }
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
    if re.is_nan() || re <= 2000.0 {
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

/// Chooses an automatic target `y+` for wall functions biased toward the
/// **upper valid end of the log-law band (`[30, 300]`)** to minimize cell count
/// while keeping high-shear regions below `y+ ≈ 300` and the first cell inside
/// the log-law fraction of δ99 (`y1 <= 0.12 * delta`).
pub(crate) fn auto_wall_function_yplus(
    case: &Case,
    bounds: &hexcoremesher::Aabb,
    shear: &hexcoremesher::refine::WallShear,
) -> f64 {
    let Some(u_tau_med) = shear.u_tau_quantile(0.50) else {
        return WallTreatment::WallFunctions.yplus();
    };
    let u_tau_hi = shear.u_tau_quantile(0.95).unwrap_or(u_tau_med);
    let nu = shear.nu;
    let (_, stream, min_ext, _) = scales(case, bounds);
    let u = reference_speed(case).unwrap_or(20.0 * u_tau_med);
    let re_l = (u * stream / nu).max(1000.0);
    let delta_99 = 0.37 * stream * re_l.powf(-0.2);
    let delta_cap = if case.domain.around.is_some() { 0.10 * stream } else { 0.10 * min_ext };
    let target_delta = delta_99.min(delta_cap);

    // Keep 95th-percentile high-shear zones safely under y+ ~ 300, and keep
    // the first cell centre inside the log-law sublayer (<= 12% of δ99).
    let shear_spread = (u_tau_hi / u_tau_med).max(1.25);
    let y_peak_cap = 260.0 / shear_spread;
    let y_bl_cap = 0.12 * target_delta * u_tau_med / nu;
    y_peak_cap.min(y_bl_cap).clamp(50.0, 200.0).round()
}

/// Acceptable growth-ratio band `(lo, nominal, hi)` and layer-count bounds
/// `(lo_n, hi_n)` for a refined boundary layer.
///
/// Wall-resolved (`y+ <= 5`, targeting `y+ <= 1`) uses a gentler growth band
/// (`1.15–1.20`) and up to 40 layers to span the viscous sublayer through
/// δ99. Wall-functions (`y+` in `30–300`) uses `1.15–1.25` and up to 14 layers
/// so high-Re external bodies still cover δ99 without over-thick stacks.
pub(crate) fn layer_regime(yplus: f64) -> (bool, (f64, f64, f64), (u32, u32)) {
    if yplus <= 5.0 {
        (true, (1.15, 1.15, 1.20), (5, 40))
    } else {
        (false, (1.15, 1.20, 1.25), (3, 14))
    }
}

/// Solves `stack_factor(layers, g) == target_ratio` for `g` in `[g_lo, g_hi]`,
/// rounded to 3 decimal places.
pub(crate) fn solve_growth_for_ratio(layers: u32, target_ratio: f64, g_lo: f64, g_hi: f64) -> f64 {
    if layers <= 1 || stack_factor(layers, g_lo) >= target_ratio {
        return g_lo;
    }
    if stack_factor(layers, g_hi) <= target_ratio {
        return g_hi;
    }
    let (mut lo, mut hi) = (g_lo, g_hi);
    for _ in 0..40 {
        let mid = 0.5 * (lo + hi);
        if stack_factor(layers, mid) < target_ratio {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let g = (0.5 * (lo + hi) * 1000.0).round() / 1000.0;
    g.clamp(g_lo, g_hi)
}

/// Layer count, growth, base first-layer height and target boundary-layer
/// thickness for a refined mesh from the previous run's wall shear.
///
/// Solves `(layers, growth)` directly against `h1_base` (the actual uniform
/// outer-stack base height used by `hexcoremesher`) within the CFD-valid growth
/// band for the active wall regime so the full stack matches δ99 without
/// overshooting it, median-shear faces can still reach δ99 within local growth
/// limits, and the top layer transitions smoothly to the adjacent core cell.
fn refined_layer_plan(case: &Case, bounds: &hexcoremesher::Aabb, yplus: &YPlusSizing) -> Option<(u32, f64, f64, f64)> {
    const MAX_LOCAL_GROWTH: f64 = 1.45;

    let u_tau_med = yplus.shear.u_tau_quantile(0.50)?;
    let u_tau_low = yplus.shear.u_tau_quantile(0.20).unwrap_or(u_tau_med);
    let (resolved, (g_lo, g_nom, g_hi), (lo_n, hi_n)) = layer_regime(yplus.yplus);
    let nu = yplus.shear.nu;

    // `hexcoremesher` scales locally by `(first_height(p) / h1_base).min(1.0)`.
    // Basing `h1_base` on the 20th-percentile shear lets 80% of wall faces hit
    // exact local y+ while preventing stagnation regions from blowing up.
    let u_tau_base = u_tau_low.max(u_tau_med / 3.0);
    let h1_med = 2.0 * yplus.yplus * nu / u_tau_med;
    let mut h1_base = case.mesh.first_layer_height.map_or(2.0 * yplus.yplus * nu / u_tau_base, |l| l.0);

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
    let target_delta = match &yplus.local_delta {
        Some(ld) => (1.25 * delta_99).min(ld.delta_cap).min(delta_cap),
        None => delta_99.min(delta_cap),
    };
    let max_cell = case.mesh.max_cell_size.map_or(domain_size / 16.0, |l| l.0);
    let coarse_level = (domain_size / max_cell).log2().ceil().max(0.0);
    let target_ratio = target_delta / h1_base;

    let score_candidate = |n: u32, g: f64| -> f64 {
        let stack = h1_base * stack_factor(n, g);
        let top = h1_base * g.powi(n.saturating_sub(1) as i32);
        let mut cost = (stack / target_delta).ln().abs();
        if stack > delta_cap {
            cost += 2.0 * (stack / delta_cap).ln();
        }
        if top > 0.5 * max_cell {
            cost += 2.0 * (top / (0.5 * max_cell)).ln();
        }
        // Check that median-shear faces (h1_med <= h1_base) can still reach
        // target_delta within hexcoremesher's local growth cap.
        let med_cov = (h1_med * stack_factor(n, MAX_LOCAL_GROWTH.max(g)) / target_delta).min(1.0);
        cost += 0.5 * (1.0 - med_cov);
        // Prefer smooth growth near the regime's nominal value when multiple
        // (n, g) pairs hit target_delta equally well.
        let g_span = (g_hi - g_lo).max(1e-6);
        cost += 0.15 * ((g - g_nom) / g_span).abs();
        // Tie-break towards clean 1:2 transition into the nearest octree wall cell.
        let wall_level = (domain_size / (2.0 * top).max(1e-12)).log2().round().max(coarse_level);
        let wall_cell = domain_size / 2.0_f64.powf(wall_level);
        cost += 0.05 * (top / (0.5 * wall_cell)).ln().abs();
        cost
    };

    let (layers, growth) = match (case.mesh.layers, case.mesh.layer_growth) {
        (Some(n), Some(g)) => (n, g),
        (Some(n), None) => (n, solve_growth_for_ratio(n, target_ratio, g_lo, g_hi)),
        (None, Some(g)) => {
            let mut best = (lo_n, f64::INFINITY);
            for n in lo_n..=hi_n {
                let c = score_candidate(n, g);
                if c < best.1 {
                    best = (n, c);
                }
            }
            (best.0, g)
        }
        (None, None) => {
            let mut best = (lo_n, g_nom, f64::INFINITY);
            for n in lo_n..=hi_n {
                let g = solve_growth_for_ratio(n, target_ratio, g_lo, g_hi);
                let c = score_candidate(n, g);
                if c < best.2 {
                    best = (n, g, c);
                }
            }
            (best.0, best.1)
        }
    };

    if case.mesh.first_layer_height.is_none() {
        let sf = stack_factor(layers, growth);
        let top_factor = growth.powi(layers.saturating_sub(1) as i32);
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
        if y.yplus > 1.5 && y.yplus < 30.0 {
            observer.log(&format!(
                "warning: target y+ {:.1} lies in the buffer layer (use y+ <= 1 for wall-resolved or 30..300 for wall functions)",
                y.yplus
            ));
        }
        options.layers = layers;
        options.growth = growth;
        options.first_layer_height = Some(h1);
        let stack = h1 * stack_factor(layers, growth);
        let mode = if y.yplus <= 5.0 { "wall-resolved" } else { "wall-functions" };
        observer.log(&format!(
            "boundary layer ({mode}, y+ {:.0}): h1 {:.3e} m, {layers} layers at {growth:.3}, stack {:.3e} m (target δ {:.3e} m)",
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

        let wf = YPlusSizing { yplus: 50.0, shear: shear.clone(), local_delta: None, source: "test".into() };
        let (n_wf, g_wf, h1_wf, _) = refined_layer_plan(&case, &bounds, &wf).unwrap();
        assert!((3..=14).contains(&n_wf), "wf layers {n_wf}");
        assert!((1.15..=1.25).contains(&g_wf), "wf growth {g_wf} outside [1.15, 1.25]");
        assert!(h1_wf * stack_factor(n_wf, g_wf) <= 0.10 * 0.05 + 1e-12);

        let wr = YPlusSizing { yplus: 1.0, shear, local_delta: None, source: "test".into() };
        let (n_wr, g_wr, h1_wr, target_delta) = refined_layer_plan(&case, &bounds, &wr).unwrap();
        assert!((15..=40).contains(&n_wr), "wr layers {n_wr}");
        assert!((1.15..=1.20).contains(&g_wr), "wr growth {g_wr} outside [1.15, 1.20]");
        assert!(h1_wr < 0.0001, "wr h1 {h1_wr} should be sub-0.1mm for y+~1");
        let stack_wr = h1_wr * stack_factor(n_wr, g_wr);
        assert!(
            (0.90 * target_delta..=1.10 * target_delta).contains(&stack_wr),
            "wr stack {stack_wr} should closely match target delta {target_delta}"
        );
        assert!(stack_wr <= 0.12 * 0.05 + 1e-12, "wr stack {stack_wr} must not exceed internal duct cap");
    }

    #[test]
    fn refined_stack_matches_delta99_for_external_aero() {
        // MotorBike scale (~2 m at 20 m/s) and DrivAer scale (~4.6 m at 38.9 m/s)
        // with realistic ~2x shear spread between 20th percentile and median.
        for (name, len, speed, u_tau_low, u_tau_med) in [
            ("motorBike", 2.0, 20.0, 0.48, 0.90),
            ("DrivAer", 4.6, 38.9, 0.85, 1.55),
        ] {
            let toml = format!(
                "[domain]\naround = {{ factor = 6 }}\n\
                 [physics]\nturbulence = \"kOmegaSST\"\nfluid = \"air\"\n\
                 [boundary.box_xmin]\ntype = \"velocity-inlet\"\nvelocity = \"{speed} m/s\"\n\
                 [boundary.box_xmax]\ntype = \"pressure-outlet\"\n\
                 [boundary.body]\ntype = \"wall\"\n"
            );
            let case = parse(&toml);
            let bounds = Aabb::new([0.0, -0.4 * len, 0.0], [len, 0.4 * len, 0.35 * len]);
            let nu = case.physics.fluid.kinematic_viscosity();
            let pts = (0..5).map(|i| [0.2 * len * i as f64, 0.0, 0.0]).collect();
            let tau: Vec<[f64; 3]> = [u_tau_low, u_tau_low, u_tau_med, u_tau_med, 1.3 * u_tau_med]
                .into_iter()
                .map(|ut| [ut * ut, 0.0, 0.0])
                .collect();
            let shear = WallShear::from_faces(pts, &tau, nu);

            // Wall functions (y+ = 50): stack hits delta_99 without 2x overshoot or under-coverage.
            let wf = YPlusSizing { yplus: 50.0, shear: shear.clone(), local_delta: None, source: "test".into() };
            let (n_wf, g_wf, h1_wf, delta_wf) = refined_layer_plan(&case, &bounds, &wf).unwrap();
            let stack_wf = h1_wf * stack_factor(n_wf, g_wf);
            assert!((5..=14).contains(&n_wf), "{name} wf layers {n_wf}");
            assert!((1.15..=1.25).contains(&g_wf), "{name} wf growth {g_wf}");
            assert!(
                (0.85 * delta_wf..=1.15 * delta_wf).contains(&stack_wf),
                "{name} wf stack {stack_wf:.4e} vs target delta {delta_wf:.4e} (N={n_wf}, g={g_wf}, h1={h1_wf:.4e})"
            );

            // Wall resolved (y+ = 1): full delta_99 captured with smooth growth in [1.15, 1.20].
            let wr = YPlusSizing { yplus: 1.0, shear: shear.clone(), local_delta: None, source: "test".into() };
            let (n_wr, g_wr, h1_wr, delta_wr) = refined_layer_plan(&case, &bounds, &wr).unwrap();
            let stack_wr = h1_wr * stack_factor(n_wr, g_wr);
            assert!((15..=40).contains(&n_wr), "{name} wr layers {n_wr}");
            assert!((1.15..=1.20).contains(&g_wr), "{name} wr growth {g_wr}");
            assert!(h1_wr < 1e-4, "{name} wr h1 {h1_wr:.4e} should be sub-0.1mm");
            assert!(
                (0.90 * delta_wr..=1.15 * delta_wr).contains(&stack_wr),
                "{name} wr stack {stack_wr:.4e} vs target delta {delta_wr:.4e} (N={n_wr}, g={g_wr}, h1={h1_wr:.4e})"
            );

            // Auto wall-function band targeting picks the upper valid [30, 300] range
            // to use fewer layers while keeping high-shear faces under ~300.
            let y_auto = auto_wall_function_yplus(&case, &bounds, &shear);
            assert!((100.0..=200.0).contains(&y_auto), "{name} auto WF y+ {y_auto} should sit in upper valid band");
            let wf_auto = YPlusSizing { yplus: y_auto, shear, local_delta: None, source: "test".into() };
            let (n_auto, g_auto, h1_auto, delta_auto) = refined_layer_plan(&case, &bounds, &wf_auto).unwrap();
            assert!(n_auto <= n_wf, "{name} upper-band WF ({n_auto}) should use no more layers than y+=50 ({n_wf})");
            let stack_auto = h1_auto * stack_factor(n_auto, g_auto);
            assert!(
                (0.85 * delta_auto..=1.35 * delta_auto).contains(&stack_auto),
                "{name} auto WF stack {stack_auto:.4e} vs target delta {delta_auto:.4e}"
            );
        }
    }
}
