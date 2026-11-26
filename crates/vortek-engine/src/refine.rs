//! Refinement from a solution: a new mesh, finer where the flow needs it,
//! that starts from the old solution.
//!
//! One round:
//!
//! 1. the solver's `-postProcess` writes cell centres, cell volumes and
//!    `grad(U)` at the last time (and the wall shear stress, for sizing the
//!    layers for a y+);
//! 2. they are read and handed to the mesher, which refines the hex core
//!    where `|grad U|` times the cell size is large, until the cell count
//!    grows by about the factor asked for;
//! 3. the old result is kept as a small case in `.vortek/previous` (mesh,
//!    last time, force histories, logs);
//! 4. the case is meshed and set up again, and the old solution is mapped
//!    onto the new mesh as the initial fields (`mapFields`), so the next
//!    run does not start from uniform flow.

use std::path::Path;

use hexcoremesher::pipeline::{Observer, Refinement, YPlusSizing};
use hexcoremesher::refine::{CellSamples, WallShear};
use vortek_foam::field::{Field, read_field};

use crate::mesh::{MeshSummary, mesh_with};
use crate::run::{latest_time, launcher, read_dict, run_logged};
use crate::tracking::{self, WriteReport};
use crate::{EngineError, Project, io, message, setup};

/// Where the old result goes.
pub const PREVIOUS: &str = ".vortek/previous";

#[derive(Clone, Debug)]
pub struct RefineOptions {
    /// How many times more cells to aim for.
    pub factor: f64,
    /// Size the first layer for this y+ from the old run's wall shear,
    /// wherever that is thinner than the first layer asked for.
    pub yplus: Option<f64>,
    /// Start from the old solution, mapped onto the new mesh.
    pub map: bool,
}

impl Default for RefineOptions {
    fn default() -> RefineOptions {
        RefineOptions { factor: 2.0, yplus: None, map: true }
    }
}

#[derive(Clone, Debug)]
pub struct RefineReport {
    /// The time of the solution refined from.
    pub from_time: String,
    pub cells_before: usize,
    pub mesh: MeshSummary,
    pub setup: WriteReport,
    pub mapped: bool,
}

fn read(path: &Path) -> Result<Field, EngineError> {
    let bytes = std::fs::read(path).map_err(io(path))?;
    read_field(&bytes).map_err(|e| message(format!("{}: {e}", path.display())))
}

/// Cell centres, volumes and `|grad U|` of the solution in `time`.
pub fn cell_samples(time: &Path) -> Result<CellSamples, EngineError> {
    let (c, v, g) = (read(&time.join("C"))?, read(&time.join("V"))?, read(&time.join("grad(U)"))?);
    let volumes = v.internal.expand(1);
    let n = volumes.len();
    let centres = c.internal.expand(n);
    let grad = g.internal.expand(n);
    if c.components != 3 || g.components != 9 || centres.len() != 3 * n || grad.len() != 9 * n {
        return Err(message(format!("{}: C, V and grad(U) do not fit together", time.display())));
    }
    Ok(CellSamples {
        centres: centres.chunks_exact(3).map(|p| [p[0], p[1], p[2]]).collect(),
        volumes,
        grad_u: grad.chunks_exact(9).map(|t| t.iter().map(|x| x * x).sum::<f64>().sqrt()).collect(),
    })
}

/// The wall shear stress on the wall patches of the solution in `time`,
/// at the face centres.
pub fn wall_shear(project: &Project, time: &Path) -> Result<WallShear, EngineError> {
    let boundary = project.path("constant/polyMesh/boundary");
    let text = std::fs::read_to_string(&boundary).map_err(io(&boundary))?;
    let patches =
        vortek_foam::boundary::read_boundary(&text).map_err(|e| message(format!("{}: {e}", boundary.display())))?;
    let (c, tau) = (read(&time.join("C"))?, read(&time.join("wallShearStress"))?);
    let (mut points, mut shear) = (Vec::new(), Vec::new());
    for p in patches.iter().filter(|p| p.kind == "wall" && p.n_faces > 0) {
        let (Some(centres), Some(t)) = (c.patch(&p.name), tau.patch(&p.name)) else { continue };
        let (centres, t) = (centres.expand(p.n_faces), t.expand(p.n_faces));
        points.extend(centres.chunks_exact(3).map(|x| [x[0], x[1], x[2]]));
        shear.extend(t.chunks_exact(3).map(|x| [x[0], x[1], x[2]]));
    }
    if points.is_empty() {
        return Err(message("no wall shear stress on any wall of the old solution"));
    }
    Ok(WallShear::from_faces(points, &shear, project.case().physics.fluid.kinematic_viscosity()))
}

fn move_into(from: &Path, to: &Path) -> Result<(), EngineError> {
    if from.exists() {
        if let Some(parent) = to.parent() {
            std::fs::create_dir_all(parent).map_err(io(parent))?;
        }
        std::fs::rename(from, to).map_err(io(from))?;
    }
    Ok(())
}

/// The old result as a case of its own: mesh, set-up, the last time.
fn set_aside(project: &Project, time: &str) -> Result<(), EngineError> {
    let dir = &project.dir;
    let prev = project.path(PREVIOUS);
    if prev.exists() {
        std::fs::remove_dir_all(&prev).map_err(io(&prev))?;
    }
    std::fs::create_dir_all(prev.join("system")).map_err(io(&prev))?;
    // Only the fields the set-up makes are worth mapping; the exported
    // ones (C, V, grad(U), ...) would turn up as fields of the new case.
    let keep: Vec<String> = std::fs::read_dir(dir.join("0"))
        .map_err(io(&dir.join("0")))?
        .flatten()
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .collect();
    let t = dir.join(time);
    for e in std::fs::read_dir(&t).map_err(io(&t))?.flatten() {
        let name = e.file_name().to_string_lossy().into_owned();
        if e.path().is_file() && !keep.contains(&name) {
            std::fs::remove_file(e.path()).map_err(io(&e.path()))?;
        }
    }
    move_into(&t, &prev.join(time))?;
    move_into(&dir.join("constant/polyMesh"), &prev.join("constant/polyMesh"))?;
    move_into(&dir.join("postProcessing"), &prev.join("postProcessing"))?;
    for f in ["controlDict", "fvSchemes", "fvSolution"] {
        let from = dir.join("system").join(f);
        std::fs::copy(&from, prev.join("system").join(f)).map_err(io(&from))?;
    }
    for e in std::fs::read_dir(dir).map_err(io(dir))?.flatten() {
        let name = e.file_name().to_string_lossy().into_owned();
        // OpenFOAM's logs; not those of whoever called Vortek.
        if name.starts_with("log.") && !name.starts_with("log.vortek") {
            move_into(&e.path(), &prev.join(&name))?;
        }
    }
    Ok(())
}

/// Puts the old result back where it was, after a round that failed.
fn restore(project: &Project, time: &str) -> Result<(), EngineError> {
    let dir = &project.dir;
    let prev = project.path(PREVIOUS);
    let poly = dir.join("constant/polyMesh");
    if poly.exists() {
        std::fs::remove_dir_all(&poly).map_err(io(&poly))?;
    }
    move_into(&prev.join("constant/polyMesh"), &poly)?;
    move_into(&prev.join(time), &dir.join(time))?;
    move_into(&prev.join("postProcessing"), &dir.join("postProcessing"))?;
    for e in std::fs::read_dir(&prev).map_err(io(&prev))?.flatten() {
        let name = e.file_name().to_string_lossy().into_owned();
        if name.starts_with("log.") {
            move_into(&e.path(), &dir.join(&name))?;
        }
    }
    std::fs::remove_dir_all(&prev).map_err(io(&prev))
}

/// One round of refinement; the case is then ready to run.
pub fn refine(
    project: &Project,
    options: &RefineOptions,
    observer: &mut dyn Observer,
) -> Result<RefineReport, EngineError> {
    let dir = &project.dir;
    let time = latest_time(dir).ok_or_else(|| message("no solution to refine from: run the case first"))?;
    let control = read_dict(&dir.join("system/controlDict"))?;
    let solver = control
        .get("application")
        .map(|e| control.value_text(e))
        .ok_or_else(|| message("system/controlDict names no application"))?;
    let launcher = launcher(&solver)?;

    // 1. What the mesher needs from the solution.
    // Several functions go in one -funcs; of several -func, only the last counts.
    let funcs = if options.yplus.is_some() {
        "(writeCellCentres writeCellVolumes grad(U) wallShearStress)"
    } else {
        "(writeCellCentres writeCellVolumes grad(U))"
    };
    run_logged(
        &launcher,
        dir,
        "export",
        &solver,
        &["-postProcess", "-latestTime", "-funcs", funcs],
        false,
        None,
        |_| {},
    )?;

    // 2. Read it.
    let t = dir.join(&time);
    let cells = cell_samples(&t)?;
    let cells_before = cells.volumes.len();
    let source = format!("the solution at {time}");
    let yplus = match options.yplus {
        Some(y) => Some(YPlusSizing { yplus: y, shear: wall_shear(project, &t)?, source: source.clone() }),
        None => None,
    };

    // 3. Keep the old result, 4. mesh and set up again.
    set_aside(project, &time)?;
    let refinement = Refinement { cells, factor: options.factor, source };
    let mesh = match mesh_with(project, observer, Some(refinement), yplus) {
        Ok(m) => m,
        Err(e) => {
            // The case stays as it was: old mesh, old solution.
            restore(project, &time)?;
            return Err(message(format!("{e}\nthe refined mesh failed; the case is as it was before")));
        }
    };
    let setup = setup(project, false)?;

    // 5. Start from the old solution.
    if options.map {
        run_logged(
            &launcher,
            dir,
            "mapFields",
            "mapFields",
            &[PREVIOUS, "-consistent", "-sourceTime", "latestTime"],
            false,
            None,
            |_| {},
        )?;
        let fields: Vec<String> = std::fs::read_dir(dir.join("0"))
            .map_err(io(&dir.join("0")))?
            .flatten()
            .filter(|e| e.path().is_file())
            .map(|e| format!("0/{}", e.file_name().to_string_lossy()))
            .collect();
        tracking::record(dir, &fields)?;
    }
    Ok(RefineReport { from_time: time, cells_before, mesh, setup, mapped: options.map })
}
