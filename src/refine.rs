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
        let eps = hi;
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
}
