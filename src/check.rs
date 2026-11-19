//! Topology and geometry checks on a `PolyMesh` (milestone M2.5).
//!
//! Meant to run after every stage in tests, so it reports instead of
//! panicking. The checks are the ones OpenFOAM's checkMesh would fail on,
//! plus orientation consistency, which checkMesh only sees indirectly:
//!
//! - layout: owner/neighbour sizes, owner < neighbour, upper-triangular
//!   order, patches contiguous after the internal faces
//! - faces: at least three distinct, valid points
//! - cells: closed (outward area vectors sum to zero), every edge used by
//!   exactly two of the cell's faces in opposite directions, positive volume
//! - boundary: every boundary edge shared by exactly two boundary faces
//!   (2-manifold boundary), no unused points

use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::polymesh::PolyMesh;
use std::collections::HashMap;

const MAX_LISTED: usize = 20;

#[derive(Debug, Default)]
pub struct CheckReport {
    pub n_points: usize,
    pub n_faces: usize,
    pub n_internal_faces: usize,
    pub n_cells: usize,
    /// Faces per point count, e.g. how many quads, how many 5- or 8-gons.
    pub face_sizes: std::collections::BTreeMap<usize, usize>,
    pub min_volume: f64,
    pub total_volume: f64,
    /// Largest |sum of outward areas| / sum of |areas| over all cells.
    pub max_open_ratio: f64,
    pub n_errors: usize,
    /// The first few errors in full.
    pub errors: Vec<String>,
}

impl CheckReport {
    pub fn is_ok(&self) -> bool {
        self.n_errors == 0
    }

    fn error(&mut self, msg: String) {
        self.n_errors += 1;
        if self.errors.len() < MAX_LISTED {
            self.errors.push(msg);
        }
    }
}

impl std::fmt::Display for CheckReport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(
            f,
            "points {}  faces {} (internal {})  cells {}",
            self.n_points, self.n_faces, self.n_internal_faces, self.n_cells
        )?;
        writeln!(f, "face sizes {:?}", self.face_sizes)?;
        writeln!(
            f,
            "volume total {:.6e} min {:.3e}  max open ratio {:.1e}",
            self.total_volume, self.min_volume, self.max_open_ratio
        )?;
        if self.is_ok() {
            write!(f, "mesh OK")
        } else {
            writeln!(f, "{} errors, first ones:", self.n_errors)?;
            for e in &self.errors {
                writeln!(f, "  {e}")?;
            }
            Ok(())
        }
    }
}

/// Newell area vector of a polygon (half the sum of edge cross products).
pub fn face_area(points: &[[f64; 3]], face: &[u32]) -> [f64; 3] {
    let o = points[face[0] as usize];
    let mut a = [0.0; 3];
    for k in 1..face.len().saturating_sub(1) {
        let p = sub(points[face[k] as usize], o);
        let q = sub(points[face[k + 1] as usize], o);
        a = add(a, cross(p, q));
    }
    scale(a, 0.5)
}

fn face_centre(points: &[[f64; 3]], face: &[u32]) -> [f64; 3] {
    let mut c = [0.0; 3];
    for &p in face {
        c = add(c, points[p as usize]);
    }
    scale(c, 1.0 / face.len() as f64)
}

pub fn check(mesh: &PolyMesh) -> CheckReport {
    let mut r = CheckReport {
        n_points: mesh.points.len(),
        n_faces: mesh.faces.len(),
        n_internal_faces: mesh.neighbour.len(),
        n_cells: mesh.n_cells,
        min_volume: f64::INFINITY,
        ..Default::default()
    };
    let nf = mesh.faces.len();
    let ni = mesh.neighbour.len();
    let np = mesh.points.len() as u32;
    let nc = mesh.n_cells as u32;

    // Layout.
    if mesh.owner.len() != nf {
        r.error(format!("owner has {} entries for {nf} faces", mesh.owner.len()));
        return r;
    }
    if ni > nf {
        r.error(format!("{ni} neighbours for {nf} faces"));
        return r;
    }
    let mut prev = (0u32, 0u32);
    for f in 0..ni {
        let (o, n) = (mesh.owner[f], mesh.neighbour[f]);
        if o >= nc || n >= nc {
            r.error(format!("face {f}: owner {o} / neighbour {n} out of range"));
        } else if o >= n {
            r.error(format!("face {f}: owner {o} not below neighbour {n}"));
        } else if (o, n) <= prev && f > 0 {
            r.error(format!("face {f}: ({o},{n}) breaks upper-triangular order after {prev:?}"));
        }
        prev = (o, n);
    }
    for f in ni..nf {
        if mesh.owner[f] >= nc {
            r.error(format!("boundary face {f}: owner {} out of range", mesh.owner[f]));
        }
    }
    let mut next = ni;
    for p in &mesh.patches {
        if p.start != next {
            r.error(format!("patch {} starts at {} instead of {next}", p.name, p.start));
        }
        next = p.start + p.size;
    }
    if next != nf {
        r.error(format!("patches end at face {next}, mesh has {nf}"));
    }

    // Faces.
    let mut used = vec![false; mesh.points.len()];
    for (f, face) in mesh.faces.iter().enumerate() {
        *r.face_sizes.entry(face.len()).or_insert(0) += 1;
        if face.len() < 3 {
            r.error(format!("face {f} has {} points", face.len()));
        }
        let mut seen = face.clone();
        seen.sort_unstable();
        seen.dedup();
        if seen.len() != face.len() {
            r.error(format!("face {f} repeats a point: {face:?}"));
        }
        for &p in face {
            if p >= np {
                r.error(format!("face {f}: point {p} out of range"));
            } else {
                used[p as usize] = true;
            }
        }
    }
    if !r.is_ok() {
        return r; // geometry on broken indices only produces noise
    }
    let unused = used.iter().filter(|u| !**u).count();
    if unused > 0 {
        r.error(format!("{unused} points not used by any face"));
    }

    // Cells: faces with orientation (+1 owner, -1 neighbour).
    let mut cell_faces: Vec<Vec<(usize, bool)>> = vec![Vec::new(); mesh.n_cells];
    for f in 0..nf {
        cell_faces[mesh.owner[f] as usize].push((f, true));
        if f < ni {
            cell_faces[mesh.neighbour[f] as usize].push((f, false));
        }
    }
    let mut edges: HashMap<(u32, u32), i32> = HashMap::new();
    for (c, faces) in cell_faces.iter().enumerate() {
        if faces.len() < 4 {
            r.error(format!("cell {c} has only {} faces", faces.len()));
            continue;
        }
        let o = mesh.points[mesh.faces[faces[0].0][0] as usize];
        let mut sum = [0.0; 3];
        let mut mag = 0.0;
        let mut vol = 0.0;
        edges.clear();
        for &(f, out) in faces {
            let face = &mesh.faces[f];
            let mut a = face_area(&mesh.points, face);
            if !out {
                a = scale(a, -1.0);
            }
            sum = add(sum, a);
            mag += norm(a);
            vol += dot(sub(face_centre(&mesh.points, face), o), a) / 3.0;
            // Directed edges, as seen from outside this cell.
            for k in 0..face.len() {
                let (mut p, mut q) = (face[k], face[(k + 1) % face.len()]);
                if !out {
                    std::mem::swap(&mut p, &mut q);
                }
                let (key, sign) = if p < q { ((p, q), 1) } else { ((q, p), -1) };
                let e = edges.entry(key).or_insert(0);
                // Encode: count in the upper bits, orientation sum in the
                // lower ones. Both must come out as "two uses, sum zero".
                *e += 1000 + sign;
            }
        }
        let open = norm(sum) / mag.max(f64::MIN_POSITIVE);
        r.max_open_ratio = r.max_open_ratio.max(open);
        if open > 1e-9 {
            r.error(format!("cell {c} is not closed: open ratio {open:.2e}"));
        }
        for (&(p, q), &e) in edges.iter() {
            if e != 2000 {
                r.error(format!(
                    "cell {c}: edge {p}-{q} used {} times, orientation sum {}",
                    (e + 500).div_euclid(1000),
                    e - 1000 * (e + 500).div_euclid(1000)
                ));
                break;
            }
        }
        if !(vol > 0.0) {
            r.error(format!("cell {c} has volume {vol:e}"));
        }
        r.min_volume = r.min_volume.min(vol);
        r.total_volume += vol;
    }

    // Boundary manifoldness.
    let mut bedges: HashMap<(u32, u32), u32> = HashMap::new();
    for face in &mesh.faces[ni..] {
        for k in 0..face.len() {
            let (p, q) = (face[k], face[(k + 1) % face.len()]);
            *bedges.entry((p.min(q), p.max(q))).or_insert(0) += 1;
        }
    }
    let bad = bedges.values().filter(|&&n| n != 2).count();
    if bad > 0 {
        r.error(format!("{bad} boundary edges not shared by exactly two boundary faces"));
    }
    r
}
