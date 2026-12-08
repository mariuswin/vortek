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
use vortek_case::{Around, Boundary, Mesher};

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

/// The settings and derived sizes the mesher will use for the case's
/// geometry, which has these bounds: quick, without meshing.
pub fn plan(case: &vortek_case::Case, bounds: &hexcoremesher::Aabb) -> Result<pipeline::Plan, EngineError> {
    let outside = case.domain.around.as_ref().map(|a| match a {
        Around::Factor(f) => Outside::Factor(*f),
        Around::Box { min, max } => Outside::Corners(min.0, max.0),
    });
    let mut options =
        pipeline::Options { first_layer_height: case.mesh.first_layer_height.map(|l| l.0), ..Default::default() };
    let treatment = case.physics.wall_treatment;
    let (default_layers, default_growth) = treatment.layer_defaults();
    options.layers = case.mesh.layers.unwrap_or(default_layers);
    options.growth = case.mesh.layer_growth.unwrap_or(default_growth);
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
        return Err(message("meshing with snappyHexMesh is not supported yet; use mesher = \"hexcore\""));
    }
    let g = geometry::load(project)?;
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
    options.first_layer_height = case.mesh.first_layer_height.map(|l| l.0);
    let (default_layers, default_growth) = case.physics.wall_treatment.layer_defaults();
    options.layers = case.mesh.layers.unwrap_or(default_layers);
    options.growth = case.mesh.layer_growth.unwrap_or(default_growth);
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
    // Getting ready to run belongs to the results too.
    crate::run::remove_preparation_logs(&project.dir)?;
    Ok(removed)
}
