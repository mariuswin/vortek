//! Refinement from a solution: a new mesh, finer where the flow needs it,
//! that starts from the old solution.
//!
//! One round:
//!
//! 1. the solver's `-postProcess` writes cell centres, cell volumes and
//!    `grad(U)` at the last time (and the wall shear stress, for sizing the
//!    layers for a y+), in parallel if the case is decomposed;
//! 2. they are read and handed to the mesher, which refines the hex core
//!    where `|grad U|` times the cell size is large, until the cell count
//!    grows by about the factor asked for;
//! 3. the old result is kept as a small case in `.vortek/previous` (mesh,
//!    initial fields, last time or processor folders, force histories,
//!    logs);
//! 4. the case is meshed and set up again, got ready to run (`Allrun.pre
//!    -mapped`: decomposed and renumbered, no potential flow), and the old
//!    solution is mapped onto it as the initial fields, so the next run
//!    does not start from uniform flow: `mapFieldsPar` in parallel when
//!    both are decomposed the same number of ways, else `mapFields`, which
//!    reads and writes decomposed cases as they are.

use std::path::{Path, PathBuf};

use hexcoremesher::pipeline::{Observer, Refinement, YPlusSizing};
use hexcoremesher::refine::{CellSamples, LocalDelta, WallShear};
use vortek_case::{Turbulence, WallTreatment};
use vortek_foam::field::{Field, read_field};

use crate::mesh::{MeshSummary, mesh_with};
use crate::run::{latest_time, launcher, processor_dirs, read_dict, run_script, with_run_functions};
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

/// Where a solution's time folders are: the processor folders of a
/// decomposed case, else the case folder itself.
fn solution_roots(dir: &Path) -> Vec<PathBuf> {
    let p = processor_dirs(dir);
    if p.is_empty() { vec![dir.to_path_buf()] } else { p }
}

/// Cell centres, volumes and `|grad U|` of the solution at `time`, from all
/// processor folders of a decomposed case (the samples' order does not
/// matter).
pub fn cell_samples(dir: &Path, time: &str) -> Result<CellSamples, EngineError> {
    let mut all = CellSamples { centres: Vec::new(), volumes: Vec::new(), grad_u: Vec::new() };
    for root in solution_roots(dir) {
        let t = root.join(time);
        let (c, v, g) = (read(&t.join("C"))?, read(&t.join("V"))?, read(&t.join("grad(U)"))?);
        let volumes = v.internal.expand(1);
        let n = volumes.len();
        let centres = c.internal.expand(n);
        let grad = g.internal.expand(n);
        if c.components != 3 || g.components != 9 || centres.len() != 3 * n || grad.len() != 9 * n {
            return Err(message(format!("{}: C, V and grad(U) do not fit together", t.display())));
        }
        all.centres.extend(centres.as_chunks::<3>().0.iter().copied());
        all.volumes.extend(volumes);
        all.grad_u.extend(grad.as_chunks::<9>().0.iter().map(|t| t.iter().map(|x| x * x).sum::<f64>().sqrt()));
    }
    Ok(all)
}

/// Experimental indicator selector controlled by `VORTEK_INDICATOR` (`v`, `p`,
/// `vp`, `vp_near`, `cp0`, `gp0`, `p0g`, `h`, `l`, `g`). Defaults to `"v"` (`|grad U| / U_ref`).
fn cell_samples_for(dir: &Path, time: &str, project: &Project, indicator: &str) -> Result<CellSamples, EngineError> {
    let mut all = cell_samples(dir, time)?;
    let n = all.centres.len();
    let u_ref = crate::mesh::reference_speed(project.case()).unwrap_or(1.0).max(1e-6);
    if indicator == "v" {
        for g in &mut all.grad_u {
            *g /= u_ref;
        }
        return Ok(all);
    }
    let need_gp = matches!(indicator, "p" | "vp" | "vp_near" | "cp0" | "gp0" | "p0g");
    let need_up = matches!(indicator, "cp0" | "gp0" | "p0g");
    let need_grad_p0 = matches!(indicator, "gp0" | "p0g");
    let need_ko = indicator == "l";
    let mut grad_p_all = Vec::new();
    let mut grad_p0_all = Vec::new();
    let mut u_mag2_all = Vec::new();
    let mut p_all = Vec::new();
    let mut k_all = Vec::new();
    let mut omega_all = Vec::new();
    if need_gp || need_up || need_ko {
        for root in solution_roots(dir) {
            let t = root.join(time);
            let count = read(&t.join("V"))?.internal.expand(1).len();
            let gp_raw = if need_gp { Some(read(&t.join("grad(p)"))?.internal.expand(count)) } else { None };
            let u_raw = if need_up { Some(read(&t.join("U"))?.internal.expand(count)) } else { None };
            let gu_raw = if need_grad_p0 { Some(read(&t.join("grad(U)"))?.internal.expand(count)) } else { None };
            if let Some(gp) = &gp_raw {
                grad_p_all.extend(gp.as_chunks::<3>().0.iter().map(|p| (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt()));
            }
            if let Some(u) = &u_raw {
                u_mag2_all.extend(u.as_chunks::<3>().0.iter().map(|v| v[0] * v[0] + v[1] * v[1] + v[2] * v[2]));
                if indicator == "cp0" {
                    p_all.extend(read(&t.join("p"))?.internal.expand(count));
                }
            }
            if let (Some(gp), Some(u), Some(gu)) = (&gp_raw, &u_raw, &gu_raw) {
                // OpenFOAM grad(U) is row-major T_ij = dU_j / dx_i, so
                // grad(p0)_i = grad(p)_i + sum_j T_ij * U_j.
                let gp_v = gp.as_chunks::<3>().0;
                let u_v = u.as_chunks::<3>().0;
                let gu_t = gu.as_chunks::<9>().0;
                for i in 0..count {
                    let uv = u_v[i];
                    let tv = gu_t[i];
                    let g0 = gp_v[i][0] + tv[0] * uv[0] + tv[1] * uv[1] + tv[2] * uv[2];
                    let g1 = gp_v[i][1] + tv[3] * uv[0] + tv[4] * uv[1] + tv[5] * uv[2];
                    let g2 = gp_v[i][2] + tv[6] * uv[0] + tv[7] * uv[1] + tv[8] * uv[2];
                    grad_p0_all.push((g0 * g0 + g1 * g1 + g2 * g2).sqrt());
                }
            }
            if need_ko {
                k_all.extend(read(&t.join("k"))?.internal.expand(count));
                omega_all.extend(read(&t.join("omega"))?.internal.expand(count));
            }
        }
    }
    let q_ref = 0.5 * u_ref * u_ref;
    let external = project.case().domain.around.is_some();
    let body_bb = crate::geometry::load(project).ok().and_then(|g| g.surface.bbox());
    let l_char = body_bb.map_or(1.0, |bb| crate::mesh::scales(project.case(), &bb).0).max(1e-6);
    let dist_to_body = |p: [f64; 3]| -> (f64, f64) {
        match body_bb {
            Some(bb) => (bb.dist2_to_point(p).sqrt(), bb.size().max(1e-6)),
            None => (0.0, 1.0),
        }
    };
    match indicator {
        "p" => {
            for i in 0..n {
                all.grad_u[i] = grad_p_all[i] / q_ref;
            }
        }
        "vp" => {
            for i in 0..n {
                let gv = all.grad_u[i] / u_ref;
                let gp = 2.0 * grad_p_all[i] / q_ref;
                all.grad_u[i] = gv.max(gp);
            }
        }
        "vp_near" => {
            for i in 0..n {
                let gv = all.grad_u[i] / u_ref;
                let gp = 2.0 * grad_p_all[i] / q_ref;
                let (d, l_body) = dist_to_body(all.centres[i]);
                let w = 1.0 / (1.0 + (d / (1.5 * l_body)).powi(2));
                all.grad_u[i] = gv.max(gp) * w;
            }
        }
        "cp0" => {
            // Combined shear + pressure gradient + total-pressure-loss wake indicator.
            // External flow: p0_ref = q_ref (p_inf = 0). Internal flow: p0_ref = 98th
            // percentile of p + 0.5|U|^2 (inlet total pressure).
            let p0_ref = if external {
                q_ref
            } else {
                let mut sp0: Vec<f64> = (0..n)
                    .map(|i| p_all[i] + 0.5 * u_mag2_all[i])
                    .filter(|x| x.is_finite())
                    .collect();
                sp0.sort_by(f64::total_cmp);
                if sp0.is_empty() { q_ref } else { sp0[((sp0.len() - 1) as f64 * 0.98).round() as usize] }
            };
            for i in 0..n {
                let gv = all.grad_u[i] / u_ref;
                let gp = 2.0 * grad_p_all[i] / q_ref;
                let p0 = p_all[i] + 0.5 * u_mag2_all[i];
                let dcp0 = ((p0_ref - p0) / q_ref).clamp(0.0, 2.0);
                let (d, l_body) = dist_to_body(all.centres[i]);
                let l_wake = if external { l_body } else { l_char };
                let wake = 4.0 * dcp0 / l_wake;
                let w = 1.0 / (1.0 + (d / (2.0 * l_body)).powi(2));
                all.grad_u[i] = gv.max(gp).max(wake) * w;
            }
        }
        "gp0" => {
            // Local total-pressure-loss gradient + shear:
            // grad(p0) = grad(p) + (grad U) . U vanishes in inviscid acceleration AND
            // in recovered straight-pipe flow, peaking precisely where irreversible
            // loss and vorticity (u x omega) are active.
            for i in 0..n {
                let gv = all.grad_u[i] / u_ref;
                let gp0 = 2.0 * grad_p0_all[i] / q_ref;
                let (d, l_body) = dist_to_body(all.centres[i]);
                let w = 1.0 / (1.0 + (d / (2.0 * l_body)).powi(2));
                all.grad_u[i] = gv.max(gp0) * w;
            }
        }
        "p0g" => {
            // Pure local total-pressure gradient: 2 |grad(p0)| / q_ref.
            for i in 0..n {
                let gp0 = 2.0 * grad_p0_all[i] / q_ref;
                let (d, l_body) = dist_to_body(all.centres[i]);
                let w = 1.0 / (1.0 + (d / (2.0 * l_body)).powi(2));
                all.grad_u[i] = gp0 * w;
            }
        }
        "l" => {
            let bstar_q = 0.09f64.powf(0.25);
            for i in 0..n {
                let k = k_all[i].max(0.0);
                let om = omega_all[i].max(0.0);
                let lt = if om > 1e-12 && k > 1e-12 { k.sqrt() / (bstar_q * om) } else { f64::INFINITY };
                all.grad_u[i] = if lt.is_finite() && lt > 1e-9 { 1.0 / lt } else { 0.0 };
            }
        }
        "g" => {
            for i in 0..n {
                let (d, l_body) = dist_to_body(all.centres[i]);
                all.grad_u[i] = 1.0 / (d + 0.05 * l_body);
            }
        }
        "h" => {
            let hs: Vec<f64> = all.volumes.iter().map(|&v| v.max(1e-18).cbrt()).collect();
            let mut h_med = hs.clone();
            h_med.sort_by(f64::total_cmp);
            let cell = (2.0 * h_med[h_med.len() / 2]).max(1e-4);
            let mut grid: std::collections::HashMap<(i32, i32, i32), Vec<usize>> = std::collections::HashMap::new();
            let key = |p: [f64; 3]| ((p[0] / cell).floor() as i32, (p[1] / cell).floor() as i32, (p[2] / cell).floor() as i32);
            for (i, &p) in all.centres.iter().enumerate() {
                grid.entry(key(p)).or_default().push(i);
            }
            let raw = all.grad_u.clone();
            for i in 0..n {
                let pi = all.centres[i];
                let gi = raw[i];
                let hi = hs[i];
                let (kx, ky, kz) = key(pi);
                let mut h2_max = 0.0f64;
                let r_lim2 = (3.0 * hi).max(cell).powi(2);
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        for dz in -1..=1 {
                            if let Some(list) = grid.get(&(kx + dx, ky + dy, kz + dz)) {
                                for &j in list {
                                    if j == i {
                                        continue;
                                    }
                                    let pj = all.centres[j];
                                    let d2 = (pi[0] - pj[0]).powi(2) + (pi[1] - pj[1]).powi(2) + (pi[2] - pj[2]).powi(2);
                                    if d2 > 1e-16 && d2 <= r_lim2 {
                                        let curv = (raw[j] - gi).abs() / d2.sqrt();
                                        if curv > h2_max {
                                            h2_max = curv;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                all.grad_u[i] = (h2_max / u_ref).sqrt();
            }
        }
        other => return Err(message(format!("unknown VORTEK_INDICATOR `{other}` (expected v, p, vp, vp_near, cp0, gp0, p0g, h, l, g)"))),
    }
    Ok(all)
}

/// Estimates per-point local boundary-layer thickness δ99(p, n) from the
/// coarse solution's total-pressure loss ΔCp0 = (p0_ref - (p + 0.5|U|^2)) / q_ref,
/// carrying the volume refinement indicator per cell so the stack height is
/// bounded by the volume refinement rule at the top layer instead of a brute
/// flat-plate ceiling.
fn build_local_delta(
    dir: &Path,
    time: &str,
    project: &Project,
    cells: &CellSamples,
) -> Result<Option<LocalDelta>, EngineError> {
    let case = project.case();
    let Some(bounds) = crate::geometry::load(project).ok().and_then(|g| g.surface.bbox()) else {
        return Ok(None);
    };
    let u_ref = crate::mesh::reference_speed(case).unwrap_or(1.0).max(1e-6);
    let q_ref = 0.5 * u_ref * u_ref;
    let (_, stream, min_ext, _) = crate::mesh::scales(case, &bounds);
    // Purely geometric sanity bounds (no flat-plate δ99 cap).
    let delta_cap = if case.domain.around.is_some() { 0.10 * stream } else { 0.10 * min_ext };
    let delta_min = (0.0025 * stream).min(0.25 * delta_cap).max(1e-5);
    let edge_thr = std::env::var("VORTEK_LOCAL_DELTA_THRESH")
        .ok()
        .and_then(|s| s.parse::<f64>().ok())
        .filter(|v| v.is_finite() && *v > 0.0)
        .unwrap_or(0.05);

    let mut all_p0 = Vec::with_capacity(cells.centres.len());
    for root in solution_roots(dir) {
        let t = root.join(time);
        let volumes = read(&t.join("V"))?.internal.expand(1);
        let n = volumes.len();
        let u = read(&t.join("U"))?.internal.expand(n);
        let p = read(&t.join("p"))?.internal.expand(n);
        if u.len() != 3 * n || p.len() != n {
            continue;
        }
        let u_vecs = u.as_chunks::<3>().0;
        for i in 0..n {
            all_p0.push(p[i] + 0.5 * (u_vecs[i][0].powi(2) + u_vecs[i][1].powi(2) + u_vecs[i][2].powi(2)));
        }
    }
    let n = cells.centres.len().min(cells.volumes.len()).min(cells.grad_u.len()).min(all_p0.len());
    if n == 0 {
        return Ok(None);
    }
    let mut sorted_p0: Vec<f64> = all_p0[..n].iter().copied().filter(|x| x.is_finite()).collect();
    sorted_p0.sort_by(f64::total_cmp);
    let p0_ref = sorted_p0[((sorted_p0.len() - 1) as f64 * 0.98).round() as usize];

    let margin = 1.5 * delta_cap;
    let mut near_c = Vec::new();
    let mut near_v = Vec::new();
    let mut near_dcp0 = Vec::new();
    let mut near_ind = Vec::new();
    for i in 0..n {
        let pt = cells.centres[i];
        if pt[0] >= bounds.min[0] - margin
            && pt[0] <= bounds.max[0] + margin
            && pt[1] >= bounds.min[1] - margin
            && pt[1] <= bounds.max[1] + margin
            && pt[2] >= bounds.min[2] - margin
            && pt[2] <= bounds.max[2] + margin
        {
            let dcp0 = ((p0_ref - all_p0[i]) / q_ref).clamp(0.0, 2.0);
            near_c.push(pt);
            near_v.push(cells.volumes[i]);
            near_dcp0.push(dcp0);
            near_ind.push(cells.grad_u[i]);
        }
    }
    if near_c.is_empty() {
        return Ok(None);
    }
    Ok(Some(LocalDelta::from_cells(near_c, &near_v, near_dcp0, near_ind, delta_min, delta_cap, edge_thr)))
}

/// The wall shear stress on the wall patches of the solution in `time`,
/// at the face centres.
pub fn wall_shear(project: &Project, time: &str) -> Result<WallShear, EngineError> {
    let (mut points, mut shear) = (Vec::new(), Vec::new());
    for root in solution_roots(&project.dir) {
        let boundary = root.join("constant/polyMesh/boundary");
        let text = std::fs::read_to_string(&boundary).map_err(io(&boundary))?;
        let patches =
            vortek_foam::boundary::read_boundary(&text).map_err(|e| message(format!("{}: {e}", boundary.display())))?;
        let t = root.join(time);
        let (c, tau) = (read(&t.join("C"))?, read(&t.join("wallShearStress"))?);
        for p in patches.iter().filter(|p| p.kind == "wall" && p.n_faces > 0) {
            let (Some(centres), Some(tv)) = (c.patch(&p.name), tau.patch(&p.name)) else { continue };
            let (centres, tv) = (centres.expand(p.n_faces), tv.expand(p.n_faces));
            points.extend(centres.as_chunks::<3>().0.iter().copied());
            shear.extend(tv.as_chunks::<3>().0.iter().copied());
        }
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
    // ones (C, V, grad(U), ...) would turn up as fields of the new case,
    // and so would a flux a potential flow left behind. What the set-up
    // makes is what the manifest says it wrote.
    let keep: Vec<String> =
        crate::tracking::read_manifest(dir).keys().filter(|k| k.starts_with("0/")).map(|k| k[2..].to_owned()).collect();
    let keep = if keep.is_empty() {
        std::fs::read_dir(dir.join("0"))
            .map(|d| d.flatten().map(|e| e.file_name().to_string_lossy().into_owned()).collect())
            .unwrap_or_default()
    } else {
        keep
    };
    for root in solution_roots(dir) {
        let t = root.join(time);
        for e in std::fs::read_dir(&t).map_err(io(&t))?.flatten() {
            let name = e.file_name().to_string_lossy().into_owned();
            if e.path().is_file() && !keep.contains(&name) {
                std::fs::remove_file(e.path()).map_err(io(&e.path()))?;
            }
        }
        if root == *dir {
            move_into(&t, &prev.join(time))?;
        } else {
            // A processor folder goes whole: its mesh and its times.
            move_into(&root, &prev.join(root.file_name().unwrap_or_default()))?;
        }
    }
    // The initial fields belong to the old result too: a run's preparation
    // (a potential flow's U, p, phi) sits in them, sized for the old mesh,
    // and the new set-up writes fresh ones anyway.
    move_into(&dir.join("0"), &prev.join("0"))?;
    move_into(&dir.join("constant/polyMesh"), &prev.join("constant/polyMesh"))?;
    move_into(&dir.join("postProcessing"), &prev.join("postProcessing"))?;
    for f in ["controlDict", "fvSchemes", "fvSolution", "decomposeParDict"] {
        let from = dir.join("system").join(f);
        if from.is_file() {
            std::fs::copy(&from, prev.join("system").join(f)).map_err(io(&from))?;
        }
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
    let fresh = dir.join("0");
    if fresh.exists() {
        std::fs::remove_dir_all(&fresh).map_err(io(&fresh))?;
    }
    move_into(&prev.join("0"), &fresh)?;
    move_into(&prev.join(time), &dir.join(time))?;
    for p in processor_dirs(&prev) {
        move_into(&p, &dir.join(p.file_name().unwrap_or_default()))?;
    }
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
    let pieces = processor_dirs(dir).len();
    let decomposed = pieces > 0;
    let time = if decomposed { latest_time(&dir.join("processor0")) } else { latest_time(dir) }
        .ok_or_else(|| message("no solution to refine from: run the case first"))?;
    let control = read_dict(&dir.join("system/controlDict"))?;
    let solver = control
        .get("application")
        .map(|e| control.value_text(e))
        .ok_or_else(|| message("system/controlDict names no application"))?;
    let launcher = launcher(&solver)?;
    // OpenFOAM's RunFunctions, in parallel on a decomposed case.
    let run_fn = |name: &str, cmd: String| {
        run_script(
            &launcher,
            dir,
            "sh",
            &["-c", &with_run_functions(&cmd)],
            &dir.join(format!("log.Allrun.{name}")),
            None,
            None,
            |_| {},
        )
    };

    // 1. What the mesher needs from the solution.
    // Several functions go in one -funcs; of several -func, only the last counts.
    // A y+ from the wall treatment sizes the first layer, unless the case
    // asks for one itself or the flags say no.
    let case = project.case();
    let auto_yplus = options.yplus.is_none()
        && case.mesh.first_layer_height.is_none()
        && case.physics.turbulence != Turbulence::Laminar;
    let need_shear = options.yplus.is_some() || auto_yplus;
    let indicator = std::env::var("VORTEK_INDICATOR").unwrap_or_else(|_| "v".to_owned());
    let need_gp = matches!(indicator.as_str(), "p" | "vp" | "vp_near" | "cp0" | "gp0" | "p0g");
    let mut func_list = vec!["writeCellCentres", "writeCellVolumes", "grad(U)"];
    if need_gp {
        func_list.push("grad(p)");
    }
    if need_shear {
        func_list.push("wallShearStress");
    }
    let funcs = format!("({})", func_list.join(" "));
    // As many processes as there are pieces, whatever the set-up says now.
    let run = if decomposed { format!("runParallel -np {pieces}") } else { "runApplication".to_owned() };
    run_fn("export", format!("{run} -s export -o {solver} -postProcess -latestTime -funcs '{funcs}'"))?;

    // 2. Read it.
    let cells = cell_samples_for(dir, &time, project, &indicator)?;
    let cells_before = cells.volumes.len();
    let source = format!("the solution at {time}");
    let yplus = if need_shear {
        let shear = wall_shear(project, &time)?;
        let y = if let Some(explicit) = options.yplus {
            explicit
        } else if case.physics.wall_treatment == WallTreatment::WallFunctions {
            crate::geometry::load(project)
                .ok()
                .and_then(|g| g.surface.bbox())
                .map_or_else(|| case.physics.wall_treatment.yplus(), |b| crate::mesh::auto_wall_function_yplus(case, &b, &shear))
        } else {
            case.physics.wall_treatment.yplus()
        };
        let local_delta = if std::env::var("VORTEK_LOCAL_DELTA").is_ok_and(|v| v == "1" || v.eq_ignore_ascii_case("true")) {
            build_local_delta(dir, &time, project, &cells)?
        } else {
            None
        };
        Some(YPlusSizing { yplus: y, shear, local_delta, source: source.clone() })
    } else {
        None
    };

    // 3. Keep the old result, 4. mesh and set up again.
    set_aside(project, &time)?;
    let fixed_eps = std::env::var("VORTEK_EPS")
        .ok()
        .and_then(|s| s.parse::<f64>().ok())
        .filter(|e| e.is_finite() && *e > 0.0);
    let refinement = Refinement { cells, factor: options.factor, fixed_eps, source };
    let mesh = match mesh_with(project, observer, Some(refinement), yplus) {
        Ok(m) => m,
        Err(e) => {
            // The case stays as it was: old mesh, old solution.
            restore(project, &time)?;
            return Err(message(format!("{e}\nthe refined mesh failed; the case is as it was before")));
        }
    };
    // The set-up whole, whatever the case's fields say: the old solution is
    // safe in `previous`, and what the run left in `0/` (a potential flow
    // written by `Allrun.pre`) is not a hand edit, whatever the manifest
    // thinks.
    let setup = setup(project, true)?;

    // 5. Start from the old solution: the new case got ready to run (without
    // a potential flow), then the old solution mapped onto it.
    if options.map {
        let pieces = |d: &Path| -> usize {
            read_dict(&d.join("system/decomposeParDict"))
                .ok()
                .and_then(|x| x.get("numberOfSubdomains").and_then(|e| x.value_text(e).parse::<usize>().ok()))
                .unwrap_or(1)
                .max(1)
        };
        let prev = project.path(PREVIOUS);
        let (from, to) = (if processor_dirs(&prev).is_empty() { 1 } else { pieces(&prev) }, pieces(dir));
        run_script(&launcher, dir, "./Allrun.pre", &["-mapped"], &dir.join("log.Allrun.pre"), None, None, |_| {})?;
        let map = if from > 1 && from == to {
            format!("runParallel -o mapFieldsPar {PREVIOUS} -consistent -sourceTime latestTime")
        } else {
            format!(
                "runApplication -o mapFields {PREVIOUS} -consistent -sourceTime latestTime{}{}",
                if from > 1 { " -parallelSource" } else { "" },
                if to > 1 { " -parallelTarget" } else { "" }
            )
        };
        run_fn("map", map)?;
        if to == 1 {
            // The mapped fields are the case's own initial fields now, not
            // hand edits.
            let fields: Vec<String> = std::fs::read_dir(dir.join("0"))
                .map_err(io(&dir.join("0")))?
                .flatten()
                .filter(|e| e.path().is_file())
                .map(|e| format!("0/{}", e.file_name().to_string_lossy()))
                .collect();
            tracking::record(dir, &fields)?;
        }
    }
    Ok(RefineReport { from_time: time, cells_before, mesh, setup, mapped: options.map })
}
