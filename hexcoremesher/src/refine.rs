//! Refinement from a solution: read the velocity gradient of a finished
//! run and turn it into a target cell size for remeshing.
//!
//! The criterion is the one that came out best in the user's comparison of
//! refinement rules for steady RANS (velocity gradient times cell size,
//! `|grad U| * sqrt(A)` in 2D): a cell is too big where the velocity
//! changes a lot across it. Here, in 3D, the indicator of a cell is
//! `|grad U| h` with `h` the cube root of its volume, and the target size
//! makes it the same everywhere: `h_target = eps / |grad U|`, never below
//! the finest hex cell. `eps` is chosen so that the number of cells grows
//! by a given factor. Only refinement: cells already smaller than their
//! target stay as they are.
//!
//! The fields come from OpenFOAM's `postProcess` as text (cell centres
//! `C`, volumes `V`, `grad(U)`); `validation/export-fields.sh` writes them.

use crate::HashMap;
use std::path::Path;

#[derive(Debug)]
pub enum FieldError {
    Io(std::io::Error),
    Format(String),
}

impl std::fmt::Display for FieldError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FieldError::Io(e) => write!(f, "{e}"),
            FieldError::Format(s) => write!(f, "{s}"),
        }
    }
}

impl std::error::Error for FieldError {}

/// The values of an OpenFOAM volume field in text form, `n` numbers per
/// cell (1 scalar, 3 vector, 9 tensor).
pub fn read_internal_field(path: &Path, n: usize) -> Result<Vec<f64>, FieldError> {
    let text = std::fs::read_to_string(path).map_err(FieldError::Io)?;
    let bad = |what: &str| FieldError::Format(format!("{}: {what}", path.display()));
    let start = text.find("internalField").ok_or_else(|| bad("no internalField"))?;
    let rest = &text[start + "internalField".len()..];
    let rest = rest.trim_start();
    if rest.starts_with("uniform") {
        return Err(bad("uniform field, nothing to refine on"));
    }
    // nonuniform List<type> <count> ( ... )
    let open = rest.find('(').ok_or_else(|| bad("no list"))?;
    let count: usize = rest[..open]
        .split_whitespace()
        .last()
        .and_then(|w| w.parse().ok())
        .ok_or_else(|| bad("no list length"))?;
    let mut values = Vec::with_capacity(count * n);
    let body = &rest[open + 1..];
    for tok in body.split(|c: char| c.is_whitespace() || c == '(' || c == ')') {
        if values.len() == count * n {
            break;
        }
        if tok.is_empty() {
            continue;
        }
        values.push(tok.parse::<f64>().map_err(|_| bad(&format!("not a number: {tok}")))?);
    }
    if values.len() != count * n {
        return Err(bad(&format!("expected {} numbers, found {}", count * n, values.len())));
    }
    Ok(values)
}

/// The latest time directory of a run that has the exported fields.
pub fn latest_time_with_fields(run: &Path) -> Option<std::path::PathBuf> {
    let mut times: Vec<(f64, std::path::PathBuf)> = std::fs::read_dir(run)
        .ok()?
        .filter_map(|e| e.ok())
        .filter_map(|e| {
            let name = e.file_name().into_string().ok()?;
            let t: f64 = name.parse().ok()?;
            Some((t, e.path()))
        })
        .filter(|(_, p)| p.join("C").is_file() && p.join("V").is_file() && p.join("grad(U)").is_file())
        .collect();
    times.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    times.pop().map(|(_, p)| p)
}

/// Target cell sizes at points, binned per octree level so that the octree
/// can ask "what is the smallest target inside this cell?" in one lookup.
pub struct SizeField {
    origin: [f64; 3],
    root_size: f64,
    max_level: u32,
    /// Per level: smallest target among the samples in each cell.
    levels: Vec<HashMap<[u32; 3], f64>>,
    /// The samples whose target is finer than the coarse background size.
    pub sources: Vec<([f64; 3], f64)>,
    pub report: RefineReport,
}

#[derive(Clone, Debug, Default)]
pub struct RefineReport {
    pub samples: usize,
    pub eps: f64,
    /// Cells the old mesh had, and about how many it would have with the
    /// target sizes (before octree levels round them).
    pub cells_before: usize,
    pub cells_estimate: f64,
    /// Samples whose target is below their current size.
    pub refined_samples: usize,
    /// Samples whose target is above their current size (coarsened).
    pub coarsened_samples: usize,
}

impl std::fmt::Display for RefineReport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} cells of the old mesh, {} refined, {} coarsened; |grad U| h = {:.3e}, about {:.0} cells",
            self.samples, self.refined_samples, self.coarsened_samples, self.eps, self.cells_estimate
        )
    }
}

/// The cells of a first run's mesh, as much as refinement needs of them:
/// centre, volume and the magnitude of the velocity gradient.
#[derive(Clone, Debug, Default)]
pub struct CellSamples {
    pub centres: Vec<[f64; 3]>,
    pub volumes: Vec<f64>,
    /// `|grad U|` per cell (the Frobenius norm of the gradient tensor).
    pub grad_u: Vec<f64>,
}

impl CellSamples {
    /// From the exported fields of `run`, the latest time that has `C`, `V`
    /// and `grad(U)` (`validation/export-fields.sh` writes them).
    pub fn from_run(run: &Path) -> Result<CellSamples, FieldError> {
        let time = latest_time_with_fields(run).ok_or_else(|| {
            FieldError::Format(format!("{}: no time directory with C, V and grad(U); run validation/export-fields.sh on it first", run.display()))
        })?;
        let c = read_internal_field(&time.join("C"), 3)?;
        let v = read_internal_field(&time.join("V"), 1)?;
        let g = read_internal_field(&time.join("grad(U)"), 9)?;
        let n = v.len();
        if c.len() != 3 * n || g.len() != 9 * n {
            return Err(FieldError::Format("C, V and grad(U) have different lengths".into()));
        }
        Ok(CellSamples {
            centres: (0..n).map(|i| [c[3 * i], c[3 * i + 1], c[3 * i + 2]]).collect(),
            volumes: v,
            grad_u: (0..n).map(|i| g[9 * i..9 * i + 9].iter().map(|x| x * x).sum::<f64>().sqrt()).collect(),
        })
    }
}

impl SizeField {
    /// From the exported fields of `run`; see [`SizeField::from_samples`].
    pub fn from_run(
        run: &Path,
        origin: [f64; 3],
        root_size: f64,
        max_level: u32,
        min_size: f64,
        max_size: f64,
        factor: f64,
        refinable: impl Fn([f64; 3], f64) -> bool,
    ) -> Result<SizeField, FieldError> {
        SizeField::from_samples(&CellSamples::from_run(run)?, origin, root_size, max_level, min_size, max_size, factor, refinable)
    }

    /// From the cells of a first run, for an octree with this root cube and
    /// finest level. Builds a full fresh size field: cells in high-gradient
    /// core regions refine down to `min_size` (which may be finer than
    /// `wall_cell`), while uniform/quiet regions coarsen up to `max_size`,
    /// targeting `factor * old_cells` overall.
    ///
    /// `refinable(point, size)` says whether a cell lies in the free core
    /// (outside the wall-layer transition band).
    pub fn from_samples(
        cells: &CellSamples,
        origin: [f64; 3],
        root_size: f64,
        max_level: u32,
        min_size: f64,
        max_size: f64,
        factor: f64,
        refinable: impl Fn([f64; 3], f64) -> bool,
    ) -> Result<SizeField, FieldError> {
        SizeField::from_samples_with_eps(cells, origin, root_size, max_level, min_size, max_size, factor, None, refinable)
    }

    /// Like [`SizeField::from_samples`], optionally pinning the dimensionless
    /// threshold `fixed_eps` directly instead of solving for a cell-growth
    /// `factor`.
    #[allow(clippy::too_many_arguments)]
    pub fn from_samples_with_eps(
        cells: &CellSamples,
        origin: [f64; 3],
        root_size: f64,
        max_level: u32,
        min_size: f64,
        max_size: f64,
        factor: f64,
        fixed_eps: Option<f64>,
        refinable: impl Fn([f64; 3], f64) -> bool,
    ) -> Result<SizeField, FieldError> {
        let n = cells.volumes.len();
        if cells.centres.len() != n || cells.grad_u.len() != n {
            return Err(FieldError::Format("cell centres, volumes and velocity gradients differ in number".into()));
        }
        let max_size = max_size.max(min_size);
        let grad = &cells.grad_u;
        let h: Vec<f64> = cells.volumes.iter().map(|&x| x.max(0.0).cbrt()).collect();
        let usable: Vec<bool> = (0..n).map(|i| refinable(cells.centres[i], h[i])).collect();
        // Usable core cells get a fresh target in [min_size, max_size]: high
        // |grad U| refines, low |grad U| coarsens (freeing budget for wakes
        // and shear layers). Cells in the wall band keep their count.
        let target = |eps: f64, i: usize| {
            if !usable[i] {
                f64::INFINITY
            } else if grad[i] > 0.0 {
                (eps / grad[i]).clamp(min_size, max_size)
            } else {
                max_size
            }
        };
        let count = |eps: f64| {
            (0..n)
                .map(|i| if usable[i] { (h[i] / target(eps, i)).powi(3) } else { 1.0 })
                .sum::<f64>()
        };
        let eps = if let Some(e) = fixed_eps.filter(|e| e.is_finite() && *e > 0.0) {
            e
        } else {
            let want = factor.max(0.25) * n as f64;
            // Bisection in log space: count falls as eps grows.
            let (mut lo, mut hi) = (1e-12f64, 1e12f64);
            for _ in 0..200 {
                let mid = (lo * hi).sqrt();
                if count(mid) > want {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            hi
        };
        let mut report = RefineReport {
            samples: n,
            eps,
            cells_before: n,
            cells_estimate: count(eps),
            refined_samples: 0,
            coarsened_samples: 0,
        };
        let mut levels: Vec<HashMap<[u32; 3], f64>> = vec![HashMap::default(); max_level as usize + 1];
        let mut sources = Vec::new();
        for i in 0..n {
            if !usable[i] {
                continue;
            }
            let t = target(eps, i);
            if t < h[i] {
                report.refined_samples += 1;
            } else if t > h[i] {
                report.coarsened_samples += 1;
            }
            let p = cells.centres[i];
            if t < max_size {
                sources.push((p, t));
            }
            for (l, map) in levels.iter_mut().enumerate() {
                let Some(key) = key_at(origin, root_size, l as u32, p) else { break };
                let e = map.entry(key).or_insert(f64::INFINITY);
                *e = e.min(t);
            }
        }
        Ok(SizeField { origin, root_size, max_level, levels, sources, report })
    }

    pub fn max_level(&self) -> u32 {
        self.max_level
    }

    /// Smallest target among the samples inside the octree cell at `level`
    /// that contains `centre` (model coordinates).
    pub fn min_target(&self, level: u32, centre: [f64; 3]) -> f64 {
        let Some(map) = self.levels.get(level as usize) else { return f64::INFINITY };
        key_at(self.origin, self.root_size, level, centre).and_then(|k| map.get(&k).copied()).unwrap_or(f64::INFINITY)
    }

    /// The octree cell size that the volume refinement rule will produce at `q`
    /// (bounded above by `wall_cell`).
    pub fn octree_cell_size_at(&self, q: [f64; 3], coarse_level: u32, wall_cell: f64) -> f64 {
        let mut l = coarse_level.min(self.max_level);
        let mut s = self.root_size / (1u64 << l) as f64;
        while l < self.max_level && s > self.min_target(l, q) {
            l += 1;
            s *= 0.5;
        }
        s.min(wall_cell)
    }

    /// Lowers the target cell size inside a box of half-width `radius` around
    /// `p` to at most `target` across all octree levels whose cell size exceeds
    /// `target`. Used for bidirectional layer-to-core coupling so hexes and
    /// transition polyhedra outside thin prism stacks refine smoothly down to
    /// `<= 2 * h_top`.
    pub fn add_target_region(&mut self, p: [f64; 3], target: f64, radius: f64) {
        if !(target > 0.0 && target.is_finite()) {
            return;
        }
        let r = radius.max(0.0);
        for (l, map) in self.levels.iter_mut().enumerate() {
            let cells = (1u64 << l) as f64;
            let h_l = self.root_size / cells;
            if h_l <= target {
                break;
            }
            let mut lo = [0u32; 3];
            let mut hi = [0u32; 3];
            let mut ok = true;
            for a in 0..3 {
                let u0 = ((p[a] - r - self.origin[a]) / self.root_size * cells).floor();
                let u1 = ((p[a] + r - self.origin[a]) / self.root_size * cells).floor();
                if u1 < 0.0 || u0 >= cells {
                    ok = false;
                    break;
                }
                lo[a] = u0.clamp(0.0, cells - 1.0) as u32;
                hi[a] = u1.clamp(0.0, cells - 1.0) as u32;
            }
            if !ok {
                continue;
            }
            for ix in lo[0]..=hi[0] {
                for iy in lo[1]..=hi[1] {
                    for iz in lo[2]..=hi[2] {
                        let e = map.entry([ix, iy, iz]).or_insert(f64::INFINITY);
                        if target < *e {
                            *e = target;
                        }
                    }
                }
            }
        }
    }
}

fn key_at(origin: [f64; 3], root_size: f64, level: u32, p: [f64; 3]) -> Option<[u32; 3]> {
    let cells = (1u64 << level) as f64;
    let mut k = [0u32; 3];
    for i in 0..3 {
        let u = (p[i] - origin[i]) / root_size * cells;
        if !(u >= 0.0 && u < cells) {
            return None;
        }
        k[i] = u as u32;
    }
    Some(k)
}

/// The values of one patch in the `boundaryField` of an OpenFOAM field in
/// text form, `n` numbers per face; `None` if the patch has no list there.
pub fn read_patch_values(path: &Path, patch: &str, n: usize) -> Result<Option<Vec<f64>>, FieldError> {
    let text = std::fs::read_to_string(path).map_err(FieldError::Io)?;
    let Some(bf) = text.find("boundaryField") else { return Ok(None) };
    let text = &text[bf..];
    // The patch entry: its name alone on a line, then a block.
    let mut at = None;
    for (i, line) in text.lines().scan(0usize, |pos, l| {
        let here = *pos;
        *pos += l.len() + 1;
        Some((here, l))
    }) {
        if line.trim() == patch {
            at = Some(i);
            break;
        }
    }
    let Some(at) = at else { return Ok(None) };
    let block = &text[at..];
    let Some(v) = block.find("value") else { return Ok(None) };
    let end = block.find('}').unwrap_or(block.len());
    if v > end {
        return Ok(None);
    }
    let rest = &block[v + "value".len()..];
    if !rest.trim_start().starts_with("nonuniform") {
        return Ok(None);
    }
    let open = rest.find('(').ok_or_else(|| FieldError::Format(format!("{}: {patch}: no list", path.display())))?;
    let count: usize = rest[..open].split_whitespace().last().and_then(|w| w.parse().ok()).unwrap_or(0);
    let mut values = Vec::with_capacity(count * n);
    for tok in rest[open + 1..].split(|c: char| c.is_whitespace() || c == '(' || c == ')') {
        if values.len() == count * n {
            break;
        }
        if !tok.is_empty() {
            values.push(tok.parse::<f64>().map_err(|_| FieldError::Format(format!("{}: {patch}: not a number: {tok}", path.display())))?);
        }
    }
    Ok((values.len() == count * n).then_some(values))
}

/// Kinematic viscosity from a run's `constant/transportProperties`.
pub fn read_nu(run: &Path) -> Option<f64> {
    let text = std::fs::read_to_string(run.join("constant/transportProperties")).ok()?;
    let line = text.lines().find(|l| l.trim_start().starts_with("nu ") || l.trim_start().starts_with("nu\t"))?;
    line.trim_end().trim_end_matches(';').split_whitespace().last()?.parse().ok()
}

/// Friction velocity on the walls of a finished run, for choosing the
/// first layer height from a target y+: `u_tau = sqrt(|tau_w|)` at the
/// wall face centres (OpenFOAM's `wallShearStress` is kinematic), looked
/// up by nearest face.
#[derive(Clone, Debug)]
pub struct WallShear {
    pub points: Vec<[f64; 3]>,
    pub u_tau: Vec<f64>,
    grid: HashMap<[i64; 3], Vec<u32>>,
    cell: f64,
    pub nu: f64,
}

impl WallShear {
    /// From `wallShearStress` and `C` in the run's latest time that has
    /// both (`validation/export-fields.sh` writes them).
    pub fn from_run(run: &Path) -> Result<WallShear, FieldError> {
        let nu = read_nu(run).ok_or_else(|| FieldError::Format(format!("{}: no nu in constant/transportProperties", run.display())))?;
        let time = latest_time_with_fields(run)
            .filter(|t| t.join("wallShearStress").is_file())
            .ok_or_else(|| FieldError::Format(format!("{}: no wallShearStress; run validation/export-fields.sh on it first", run.display())))?;
        let boundary = std::fs::read_to_string(run.join("constant/polyMesh/boundary")).map_err(FieldError::Io)?;
        // Wall patches: a name line followed by a block with type wall.
        let lines: Vec<&str> = boundary.lines().collect();
        let mut walls = Vec::new();
        for i in 0..lines.len().saturating_sub(2) {
            let name = lines[i].trim();
            if lines[i + 1].trim() == "{" && lines[i + 2].split_whitespace().collect::<Vec<_>>() == ["type", "wall;"] && !name.is_empty() {
                walls.push(name.to_string());
            }
        }
        let mut points = Vec::new();
        let mut shear = Vec::new();
        for w in &walls {
            let (Some(c), Some(t)) = (read_patch_values(&time.join("C"), w, 3)?, read_patch_values(&time.join("wallShearStress"), w, 3)?) else {
                continue;
            };
            for i in 0..c.len() / 3 {
                points.push([c[3 * i], c[3 * i + 1], c[3 * i + 2]]);
                shear.push([t[3 * i], t[3 * i + 1], t[3 * i + 2]]);
            }
        }
        if points.is_empty() {
            return Err(FieldError::Format(format!("{}: no wall shear stress on any wall", run.display())));
        }
        Ok(WallShear::from_faces(points, &shear, nu))
    }

    /// From the centres of wall faces, the kinematic wall shear stress on
    /// each (OpenFOAM's `wallShearStress`), and the kinematic viscosity.
    pub fn from_faces(points: Vec<[f64; 3]>, shear: &[[f64; 3]], nu: f64) -> WallShear {
        let u_tau = shear.iter().map(|t| (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt().sqrt()).collect();
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in &points {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let extent = (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max).max(1e-12);
        // About a few faces per grid cell on a surface.
        let cell = extent / (points.len() as f64).sqrt().max(1.0) * 2.0;
        let mut grid: HashMap<[i64; 3], Vec<u32>> = HashMap::default();
        for (i, p) in points.iter().enumerate() {
            grid.entry(p.map(|x| (x / cell).floor() as i64)).or_default().push(i as u32);
        }
        WallShear { points, u_tau, grid, cell, nu }
    }

    /// Friction velocity at the wall face nearest to `p`.
    pub fn u_tau_at(&self, p: [f64; 3]) -> f64 {
        let c = p.map(|x| (x / self.cell).floor() as i64);
        let mut best = (f64::INFINITY, 0.0);
        for r in 0..64i64 {
            for dx in -r..=r {
                for dy in -r..=r {
                    for dz in -r..=r {
                        if dx.abs().max(dy.abs()).max(dz.abs()) != r {
                            continue;
                        }
                        if let Some(list) = self.grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) {
                            for &i in list {
                                let q = self.points[i as usize];
                                let d = (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>();
                                if d < best.0 {
                                    best = (d, self.u_tau[i as usize]);
                                }
                            }
                        }
                    }
                }
            }
            // Anything in a further ring is at least r cells away.
            if best.0.is_finite() && best.0.sqrt() <= r as f64 * self.cell {
                break;
            }
        }
        best.1
    }

    /// First layer height for `yplus` at `p`. OpenFOAM measures y+ at the
    /// first cell centre, half the cell's height above the wall.
    pub fn first_height(&self, p: [f64; 3], yplus: f64) -> f64 {
        let ut = self.u_tau_at(p);
        if ut > 0.0 { 2.0 * yplus * self.nu / ut } else { f64::INFINITY }
    }

    /// Friction velocity at quantile `q` (0..=1) of all positive wall-face
    /// values (e.g. 0.5 for median, 0.2 for low-shear faces).
    pub fn u_tau_quantile(&self, q: f64) -> Option<f64> {
        let mut pos: Vec<f64> = self.u_tau.iter().copied().filter(|&u| u > 0.0 && u.is_finite()).collect();
        if pos.is_empty() {
            return None;
        }
        pos.sort_by(f64::total_cmp);
        let idx = ((pos.len() - 1) as f64 * q.clamp(0.0, 1.0)).round() as usize;
        Some(pos[idx])
    }
}

/// Local boundary-layer thickness δ99(p, n) estimated from the total-pressure
/// loss `ΔCp0 = (p0_ref - (p + 0.5 |U|^2)) / q_ref` of a previous flow run,
/// bounded by the volume refinement rule's local cell size `h_core(q)` at the
/// top of the layer stack rather than a brute flat-plate constant.
#[derive(Clone, Debug)]
pub struct LocalDelta {
    centres: Vec<[f64; 3]>,
    h: Vec<f64>,
    dcp0: Vec<f64>,
    indicator: Vec<f64>,
    grid: HashMap<[i64; 3], Vec<u32>>,
    cell: f64,
    pub delta_min: f64,
    /// Geometric safety ceiling only (e.g. 10% of body/duct extent).
    pub delta_cap: f64,
    pub edge_threshold: f64,
}

impl LocalDelta {
    /// Builds a spatial index over near-wall fluid cells with precomputed
    /// normalized total-pressure loss `dcp0` and volume refinement `indicator`.
    pub fn from_cells(
        centres: Vec<[f64; 3]>,
        volumes: &[f64],
        dcp0: Vec<f64>,
        indicator: Vec<f64>,
        delta_min: f64,
        delta_cap: f64,
        edge_threshold: f64,
    ) -> LocalDelta {
        let delta_cap = delta_cap.max(1e-6);
        let delta_min = delta_min.clamp(1e-6, delta_cap);
        let h: Vec<f64> = volumes.iter().map(|&v| v.max(1e-18).cbrt()).collect();
        let mut h_sorted = h.clone();
        h_sorted.sort_by(f64::total_cmp);
        let h_p75 = h_sorted.get(((h_sorted.len().saturating_sub(1)) as f64 * 0.75).round() as usize).copied().unwrap_or(0.0);
        let cell = (0.40 * delta_cap).max(2.5 * h_p75).max(1e-4);
        let mut grid: HashMap<[i64; 3], Vec<u32>> = HashMap::default();
        for (i, p) in centres.iter().enumerate() {
            if dcp0.get(i).is_some_and(|v| v.is_finite()) {
                grid.entry(p.map(|x| (x / cell).floor() as i64)).or_default().push(i as u32);
            }
        }
        LocalDelta { centres, h, dcp0, indicator, grid, cell, delta_min, delta_cap, edge_threshold }
    }

    /// Inverse-distance-weighted `(ΔCp0, indicator)` at sample point `q`,
    /// restricted to fluid cells on the outward side of the wall plane `(p, n)`.
    fn sample_at(&self, p: [f64; 3], n: [f64; 3], q: [f64; 3]) -> Option<(f64, f64)> {
        let key = q.map(|x| (x / self.cell).floor() as i64);
        let mut w_sum = 0.0f64;
        let mut v_sum = 0.0f64;
        let mut ind_sum = 0.0f64;
        let mut best_d2 = f64::INFINITY;
        let mut best_val = (0.0f64, 0.0f64);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(list) = self.grid.get(&[key[0] + dx, key[1] + dy, key[2] + dz]) else {
                        continue;
                    };
                    for &idx in list {
                        let i = idx as usize;
                        let c = self.centres[i];
                        // Stay strictly on the fluid side of the wall tangent plane.
                        let dn = (c[0] - p[0]) * n[0] + (c[1] - p[1]) * n[1] + (c[2] - p[2]) * n[2];
                        if dn <= 0.0 {
                            continue;
                        }
                        let ind_i = self.indicator.get(i).copied().filter(|x| x.is_finite() && *x > 0.0).unwrap_or(0.0);
                        let d2 = (c[0] - q[0]).powi(2) + (c[1] - q[1]).powi(2) + (c[2] - q[2]).powi(2);
                        if d2 < best_d2 {
                            best_d2 = d2;
                            best_val = (self.dcp0[i], ind_i);
                        }
                        let r = (1.5 * self.h[i]).max(self.cell);
                        if d2 <= r * r {
                            let eps = (0.25 * self.h[i]).max(1e-6);
                            let w = 1.0 / (d2 + eps * eps);
                            w_sum += w;
                            v_sum += w * self.dcp0[i];
                            ind_sum += w * ind_i;
                        }
                    }
                }
            }
        }
        if w_sum > 0.0 {
            Some((v_sum / w_sum, ind_sum / w_sum))
        } else if best_d2.is_finite() {
            Some(best_val)
        } else {
            None
        }
    }

    /// Estimates local boundary-layer thickness at wall point `p` along unit
    /// fluid normal `n`, stopping wherever EITHER `ΔCp0` reaches the inviscid
    /// edge OR the outermost prism layer thickness reaches
    /// `handoff_ratio * h_core(q)` from the volume refinement field.
    #[allow(clippy::too_many_arguments)]
    pub fn delta_at_with_field(
        &self,
        p: [f64; 3],
        n: [f64; 3],
        field: Option<&SizeField>,
        coarse_level: u32,
        core_min_size: f64,
        wall_cell: f64,
        n_layers: usize,
        r_nom: f64,
        handoff_ratio: f64,
    ) -> f64 {
        const N_STEPS: usize = 32;
        let top_frac = if n_layers <= 1 {
            1.0
        } else if (r_nom - 1.0).abs() < 1e-12 {
            1.0 / n_layers as f64
        } else {
            let r_pow = r_nom.powi((n_layers - 1) as i32);
            let sum = (r_nom.powi(n_layers as i32) - 1.0) / (r_nom - 1.0);
            r_pow / sum
        };
        let s0 = 0.5 * self.delta_min;
        let s1 = self.delta_cap;
        let mut s_vals = [0.0f64; N_STEPS];
        let mut v_vals = [0.0f64; N_STEPS];
        let mut h_core = [wall_cell; N_STEPS];
        let mut valid = [false; N_STEPS];
        for k in 0..N_STEPS {
            let s = s0 + (k as f64 / (N_STEPS - 1) as f64) * (s1 - s0);
            s_vals[k] = s;
            let q = [p[0] + s * n[0], p[1] + s * n[1], p[2] + s * n[2]];
            if let Some((v, _)) = self.sample_at(p, n, q) {
                v_vals[k] = v;
                valid[k] = true;
            }
            // Query h_core(q) solely from the freestream octree SizeField
            // (which already excludes the wall-shear band via `refinable`),
            // NOT `eps / ind` evaluated inside the boundary layer itself.
            if let Some(f) = field {
                h_core[k] = f.octree_cell_size_at(q, coarse_level, wall_cell).max(core_min_size);
            }
        }
        let thr = self.edge_threshold;
        // Bidirectional floor on the last prism layer: keep `h_top >= 0.35 * core_min_size`
        // so the volume jump from last layer to the finest octree core stays smooth.
        let floor_from_core = if field.is_some() {
            (0.35 * core_min_size / top_frac).min(self.delta_cap)
        } else {
            0.0
        };
        let eff_min = self.delta_min.max(floor_from_core).min(self.delta_cap);
        // Thin BL (e.g. stagnation nose): innermost stations are already inviscid.
        if (!valid[0] || v_vals[0] < thr) && (!valid[1] || v_vals[1] < thr) {
            return eff_min;
        }
        let mut s_edge = self.delta_cap;
        for k in 1..N_STEPS {
            // 1. Volume-field handoff ceiling: stop when top prism layer reaches
            //    `handoff_ratio * h_core(q)` demanded by the refinement rule.
            let h_top_k = s_vals[k] * top_frac;
            let lim_k = handoff_ratio * h_core[k];
            if h_top_k >= lim_k {
                let h_top_prev = s_vals[k - 1] * top_frac;
                let lim_prev = handoff_ratio * h_core[k - 1];
                let d_prev = lim_prev - h_top_prev;
                let d_curr = h_top_k - lim_k;
                let frac = if d_prev + d_curr > 1e-12 { (d_prev / (d_prev + d_curr)).clamp(0.0, 1.0) } else { 0.0 };
                let s_hand = s_vals[k - 1] + frac * (s_vals[k] - s_vals[k - 1]);
                s_edge = s_edge.min(s_hand);
                break;
            }
            // 2. Inviscid BL edge: ΔCp0 falls below threshold.
            if !valid[k] {
                continue;
            }
            let next_below = k + 1 >= N_STEPS || !valid[k + 1] || v_vals[k + 1] < thr;
            if v_vals[k] < thr && next_below {
                let v_prev = v_vals[k - 1];
                let dv = (v_prev - v_vals[k]).max(1e-9);
                let frac = ((v_prev - thr) / dv).clamp(0.0, 1.0);
                let edge = s_vals[k - 1] + frac * (s_vals[k] - s_vals[k - 1]);
                s_edge = s_edge.min(edge);
                break;
            }
        }
        s_edge.clamp(eff_min, self.delta_cap)
    }

    /// Convenience wrapper without a volume size field (uses `delta_cap` only).
    pub fn delta_at(&self, p: [f64; 3], n: [f64; 3]) -> f64 {
        self.delta_at_with_field(p, n, None, 0, 1e-6, self.delta_cap * 10.0, 6, 1.2, 1e6)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_an_openfoam_list() {
        let dir = std::env::temp_dir().join(format!("hcm-field-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("U");
        std::fs::write(
            &p,
            "FoamFile { class volVectorField; }\ndimensions [0 1 -1 0 0 0 0];\n\ninternalField   nonuniform List<vector> \n2\n(\n(1 2 3)\n(4.5 -6e-1 7)\n)\n;\nboundaryField { }\n",
        )
        .unwrap();
        assert_eq!(read_internal_field(&p, 3).unwrap(), vec![1.0, 2.0, 3.0, 4.5, -0.6, 7.0]);
        let q = dir.join("T");
        std::fs::write(
            &q,
            "internalField uniform (0 0 0);\nboundaryField\n{\n    inlet\n    {\n        type fixedValue;\n        value uniform (1 0 0);\n    }\n    body\n    {\n        type calculated;\n        value nonuniform List<vector> \n2\n(\n(0 3 4)\n(1 0 0)\n)\n;\n    }\n}\n",
        )
        .unwrap();
        assert_eq!(read_patch_values(&q, "body", 3).unwrap(), Some(vec![0.0, 3.0, 4.0, 1.0, 0.0, 0.0]));
        assert_eq!(read_patch_values(&q, "inlet", 3).unwrap(), None);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn size_field_refines_high_grad_and_coarsens_quiet_cells() {
        // Two core cells of size 0.1: one in a high-shear wake, one nearly uniform.
        let cells = CellSamples {
            centres: vec![[0.25, 0.5, 0.5], [0.75, 0.5, 0.5]],
            volumes: vec![0.001, 0.001],
            grad_u: vec![100.0, 0.01],
        };
        let field = SizeField::from_samples(&cells, [0.0; 3], 1.0, 6, 1.0 / 64.0, 0.25, 2.0, |_, _| true).unwrap();
        assert_eq!(field.max_level(), 6);
        assert_eq!(field.report.refined_samples, 1);
        assert_eq!(field.report.coarsened_samples, 1);
        let wake = field.min_target(3, [0.25, 0.5, 0.5]);
        let quiet = field.min_target(3, [0.75, 0.5, 0.5]);
        assert!(wake < 0.1, "wake target {wake} should refine");
        assert!(quiet > 0.1, "quiet target {quiet} should coarsen");
    }

    #[test]
    fn local_delta_distinguishes_thin_nose_from_thick_rear_bl() {
        let mut centres = Vec::new();
        let mut volumes = Vec::new();
        let mut dcp0 = Vec::new();
        // Flat plate along x in [0, 4], z = 0, fluid above z > 0.
        // Boundary layer grows linearly from 0.015 m at x=0 to 0.085 m at x=4.
        for ix in 0..40 {
            let x = 0.05 + ix as f64 * 0.10;
            let delta_true = 0.015 + 0.070 * (x / 4.0);
            for iz in 0..25 {
                let z = 0.004 + iz as f64 * 0.006;
                centres.push([x, 0.0, z]);
                volumes.push(0.01 * 0.01 * 0.006);
                let val = if z < delta_true { (1.0 - z / delta_true).powi(2) } else { 0.0 };
                dcp0.push(val);
            }
        }
        let ind = vec![0.0; centres.len()];
        let ld = LocalDelta::from_cells(centres, &volumes, dcp0, ind, 0.012, 0.100, 0.05);
        let d_nose = ld.delta_at([0.1, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let d_mid = ld.delta_at([2.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        let d_rear = ld.delta_at([3.9, 0.0, 0.0], [0.0, 0.0, 1.0]);
        assert!(d_nose < 0.025, "nose delta {d_nose:.4} should be thin");
        assert!(d_mid > d_nose + 0.015, "mid delta {d_mid:.4} should exceed nose {d_nose:.4}");
        assert!(d_rear > d_mid + 0.015, "rear delta {d_rear:.4} should exceed mid {d_mid:.4}");
        assert!(d_rear <= 0.100, "rear delta {d_rear:.4} must respect cap");

        // Separated wake (dcp0 = 1.0 everywhere) should be bounded cleanly by
        // the volume refinement field's local cell size rather than hitting delta_cap.
        let wake_c: Vec<[f64; 3]> = (0..25).map(|iz| [0.5, 0.5, 0.004 + iz as f64 * 0.008]).collect();
        let wake_v = vec![0.008f64.powi(3); 25];
        let wake_dcp0 = vec![1.0; 25];
        // eps = 0.05, indicator = 10.0 -> h_core = 0.005 m -> h_top <= 0.75 * 0.005 = 0.00375 m -> stack ~ 0.015 m.
        let wake_ind = vec![10.0; 25];
        let ld_wake = LocalDelta::from_cells(wake_c.clone(), &wake_v, wake_dcp0, wake_ind.clone(), 0.004, 0.200, 0.05);
        let samples = CellSamples { centres: wake_c, volumes: wake_v, grad_u: wake_ind };
        let sf = SizeField::from_samples_with_eps(&samples, [0.0; 3], 1.0, 8, 0.002, 0.1, 2.0, Some(0.05), |_, _| true).unwrap();
        let d_wake = ld_wake.delta_at_with_field([0.5, 0.5, 0.0], [0.0, 0.0, 1.0], Some(&sf), 3, 0.002, 0.02, 6, 1.2, 0.75);
        assert!(d_wake < 0.025, "wake stack {d_wake:.4} should be capped by volume h_core (~15 mm), not 200 mm cap");
        assert!(d_wake > 0.008, "wake stack {d_wake:.4} should stay well-proportioned");
    }
}
