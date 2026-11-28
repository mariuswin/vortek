//! Topology and geometry checks on a `PolyMesh`.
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
use crate::HashMap;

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
        } else if (o, n) < prev && f > 0 {
            // Equal pairs are fine: two cells may share several faces
            // (a core hex whose two split faces border the same dual cell).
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
    let mut edges: HashMap<(u32, u32), i32> = HashMap::default();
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
            // Where it is: the mean of its face centres.
            let at = faces.iter().fold([0.0; 3], |s, &(f, _)| add(s, face_centre(&mesh.points, &mesh.faces[f])));
            let at = scale(at, 1.0 / faces.len() as f64);
            r.error(format!("cell {c} at [{:.4}, {:.4}, {:.4}] is not closed: open ratio {open:.2e}", at[0], at[1], at[2]));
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
    let mut bedges: HashMap<(u32, u32), u32> = HashMap::default();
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

/// Geometry as OpenFOAM computes it, and the checks that depend on it.
/// Face centre and area: triangle fan around the point average, area
/// weighted. Cell centre: pyramids on the faces around the average of the
/// face centres, volume weighted (primitiveMeshFaceCentresAndAreas /
/// primitiveMeshCellCentresAndVols).
pub struct Geometry {
    pub face_centres: Vec<[f64; 3]>,
    pub face_areas: Vec<[f64; 3]>,
    pub cell_centres: Vec<[f64; 3]>,
    pub cell_volumes: Vec<f64>,
}

/// Face centre and area vector, OpenFOAM style.
pub fn face_centre_area(points: &[[f64; 3]], face: &[u32]) -> ([f64; 3], [f64; 3]) {
    let pos: Vec<[f64; 3]> = face.iter().map(|&i| points[i as usize]).collect();
    face_centre_area_of(&pos)
}

/// `face_centre_area` of the polygon `pos` (its points in order).
pub fn face_centre_area_of(pos: &[[f64; 3]]) -> ([f64; 3], [f64; 3]) {
    let n = pos.len();
    let mut est = [0.0; 3];
    for &p in pos {
        est = add(est, p);
    }
    est = scale(est, 1.0 / n as f64);
    let (mut sum_n, mut sum_a, mut sum_ac) = ([0.0; 3], 0.0, [0.0; 3]);
    for k in 0..n {
        let (a, b) = (pos[k], pos[(k + 1) % n]);
        let nn = cross(sub(b, a), sub(est, a));
        let m = norm(nn);
        sum_n = add(sum_n, nn);
        sum_a += m;
        sum_ac = add(sum_ac, scale(add(add(a, b), est), m));
    }
    let c = if sum_a > 0.0 { scale(sum_ac, 1.0 / (3.0 * sum_a)) } else { est };
    (c, scale(sum_n, 0.5))
}

/// Cell centre and volume from its faces as (centre, area, +1 if the area
/// points out of the cell else -1), OpenFOAM style.
pub fn cell_centre_volume(faces: &[([f64; 3], [f64; 3], f64)]) -> ([f64; 3], f64) {
    let mut est = [0.0; 3];
    for f in faces {
        est = add(est, f.0);
    }
    est = scale(est, 1.0 / faces.len().max(1) as f64);
    let (mut cc, mut vol) = ([0.0; 3], 0.0);
    for &(fc, fa, sign) in faces {
        let v3 = sign * dot(fa, sub(fc, est));
        cc = add(cc, scale(add(scale(fc, 0.75), scale(est, 0.25)), v3));
        vol += v3;
    }
    let c = if vol.abs() > 0.0 { scale(cc, 1.0 / vol) } else { est };
    (c, vol / 3.0)
}

pub fn geometry(mesh: &PolyMesh) -> Geometry {
    let nf = mesh.faces.len();
    let mut fc = Vec::with_capacity(nf);
    let mut fa = Vec::with_capacity(nf);
    for face in &mesh.faces {
        let (c, a) = face_centre_area(&mesh.points, face);
        fc.push(c);
        fa.push(a);
    }
    let nc = mesh.n_cells;
    let mut est = vec![[0.0; 3]; nc];
    let mut cnt = vec![0usize; nc];
    let ni = mesh.neighbour.len();
    for f in 0..nf {
        let o = mesh.owner[f] as usize;
        est[o] = add(est[o], fc[f]);
        cnt[o] += 1;
        if f < ni {
            let n = mesh.neighbour[f] as usize;
            est[n] = add(est[n], fc[f]);
            cnt[n] += 1;
        }
    }
    for c in 0..nc {
        est[c] = scale(est[c], 1.0 / cnt[c].max(1) as f64);
    }
    let mut cc = vec![[0.0; 3]; nc];
    let mut vol = vec![0.0; nc];
    let add_pyr = |c: usize, f: usize, sign: f64, cc: &mut Vec<[f64; 3]>, vol: &mut Vec<f64>| {
        let v3 = sign * dot(fa[f], sub(fc[f], est[c]));
        let pc = add(scale(fc[f], 0.75), scale(est[c], 0.25));
        cc[c] = add(cc[c], scale(pc, v3));
        vol[c] += v3;
    };
    for f in 0..nf {
        add_pyr(mesh.owner[f] as usize, f, 1.0, &mut cc, &mut vol);
        if f < ni {
            add_pyr(mesh.neighbour[f] as usize, f, -1.0, &mut cc, &mut vol);
        }
    }
    for c in 0..nc {
        cc[c] = if vol[c].abs() > 0.0 { scale(cc[c], 1.0 / vol[c]) } else { est[c] };
        vol[c] /= 3.0;
    }
    Geometry { face_centres: fc, face_areas: fa, cell_centres: cc, cell_volumes: vol }
}

#[derive(Debug, Default)]
pub struct Quality {
    pub max_non_ortho_deg: f64,
    /// The face with the largest non-orthogonality.
    pub max_non_ortho_face: Option<usize>,
    pub mean_non_ortho_deg: f64,
    pub n_non_ortho_70: usize,
    /// Faces whose owner centre is not behind them or whose neighbour
    /// centre is not in front (checkMesh "face pyramids").
    pub bad_pyramid_faces: Vec<usize>,
    /// Faces with non-orthogonality above 70 degrees.
    pub severe_non_ortho_faces: Vec<usize>,
    /// OpenFOAM skewness: distance from the face centre to where the line
    /// between the cell centres crosses the face plane, over the face's
    /// extent in that direction (at least 0.2 of the centre distance).
    pub max_skewness: f64,
    pub mean_skewness: f64,
    /// Faces above checkMesh's limit of 4.
    pub n_skew_4: usize,
    pub skew_faces: Vec<usize>,
    /// Faces whose fan of triangles around the face centre does not face
    /// away from the owner centre and towards the neighbour centre: folded
    /// faces, and cells poking through faces (tangled geometry).
    pub bad_face_tets: Vec<usize>,
    /// Faces OpenFOAM and ParaView cannot decompose into tets
    /// (`foam_face_decomposable`); `checkMesh -allGeometry` "face tets".
    pub undecomposable_faces: Vec<usize>,
    /// Volume of the smaller cell over the larger across a face: the
    /// worst, how many internal faces are below 0.1, and the faces below
    /// 0.01 (checkMesh -allGeometry "small volume ratio").
    pub min_volume_ratio: f64,
    pub n_volume_ratio_01: usize,
    pub volume_jump_faces: Vec<usize>,
}

/// OpenFOAM's tet decomposition of a face (`polyMeshTetDecomposition`):
/// a fan from one of the face's own points, each triangle joined to the
/// cell centre. Works if some base point gives positive tets for the
/// owner and the neighbour alike. ParaView cuts polyhedra up the same way,
/// so a face that fails here shows up there as a hole in the cell.
pub fn foam_face_decomposable(points: &[[f64; 3]], face: &[u32], co: [f64; 3], cn: Option<[f64; 3]>) -> bool {
    let pos: Vec<[f64; 3]> = face.iter().map(|&i| points[i as usize]).collect();
    foam_decomposable_of(&pos, co, cn)
}

/// `foam_face_decomposable` of the polygon `pos` (its points in order).
pub fn foam_decomposable_of(pos: &[[f64; 3]], co: [f64; 3], cn: Option<[f64; 3]>) -> bool {
    let n = pos.len();
    if n == 3 {
        let tn = cross(sub(pos[1], pos[0]), sub(pos[2], pos[0]));
        let ok_o = tet_quality(tn, pos[0], co) > MIN_TET_QUALITY;
        return ok_o && cn.map_or(true, |cn| -tet_quality(tn, pos[0], cn) > MIN_TET_QUALITY);
    }
    (0..n).any(|base| {
        let b = pos[base];
        (1..n - 1).all(|k| {
            let a = pos[(base + k) % n];
            let c = pos[(base + k + 1) % n];
            let tn = cross(sub(a, b), sub(c, b));
            tet_quality(tn, b, co) > MIN_TET_QUALITY && cn.map_or(true, |cn| -tet_quality(tn, b, cn) > MIN_TET_QUALITY)
        })
    })
}

/// OpenFOAM's `polyMeshTetDecomposition::minTetQuality`.
const MIN_TET_QUALITY: f64 = 1e-15;

/// Signed volume of the tet (centre, triangle) over the cube of its
/// triangle's size: scale free, positive when the triangle's normal `tn`
/// (twice its area) points away from `centre`.
fn tet_quality(tn: [f64; 3], on_tri: [f64; 3], centre: [f64; 3]) -> f64 {
    let a = norm(tn);
    if a == 0.0 {
        return 0.0;
    }
    dot(tn, sub(on_tri, centre)) / (a * a.sqrt())
}

pub fn quality(mesh: &PolyMesh, g: &Geometry) -> Quality {
    let mut q = Quality::default();
    let ni = mesh.neighbour.len();
    let mut sum = 0.0;
    for f in 0..mesh.faces.len() {
        let o = mesh.owner[f] as usize;
        let a = g.face_areas[f];
        let small = 1e-12 * norm(a) * norm(a).sqrt();
        let mut ok = dot(a, sub(g.face_centres[f], g.cell_centres[o])) > small;
        if f < ni {
            let n = mesh.neighbour[f] as usize;
            ok &= dot(a, sub(g.cell_centres[n], g.face_centres[f])) > small;
            let d = sub(g.cell_centres[n], g.cell_centres[o]);
            let c = dot(d, a) / (norm(d) * norm(a)).max(f64::MIN_POSITIVE);
            let ang = c.clamp(-1.0, 1.0).acos().to_degrees();
            sum += ang;
            if ang > q.max_non_ortho_deg {
                q.max_non_ortho_deg = ang;
                q.max_non_ortho_face = Some(f);
            }
            if ang > 70.0 {
                q.n_non_ortho_70 += 1;
                q.severe_non_ortho_faces.push(f);
            }
        }
        if !ok {
            q.bad_pyramid_faces.push(f);
        }
    }
    q.mean_non_ortho_deg = sum / ni.max(1) as f64;

    q.min_volume_ratio = 1.0;
    for f in 0..ni {
        let (vo, vn) = (g.cell_volumes[mesh.owner[f] as usize], g.cell_volumes[mesh.neighbour[f] as usize]);
        let r = vo.min(vn) / vo.max(vn).max(f64::MIN_POSITIVE);
        q.min_volume_ratio = q.min_volume_ratio.min(r);
        if r < 0.1 {
            q.n_volume_ratio_01 += 1;
        }
        if r < 0.01 {
            q.volume_jump_faces.push(f);
        }
    }

    let mut ssum = 0.0;
    for f in 0..mesh.faces.len() {
        let Some(n) = crate::geom::normalize(g.face_areas[f]) else { continue };
        let fc = g.face_centres[f];
        let co = g.cell_centres[mesh.owner[f] as usize];
        // OpenFOAM faceSkewness / boundaryFaceSkewness.
        let a = g.face_areas[f];
        let cpf = sub(fc, co);
        let d = if f < ni {
            sub(g.cell_centres[mesh.neighbour[f] as usize], co)
        } else {
            scale(n, dot(n, cpf))
        };
        let sv = sub(cpf, scale(d, dot(a, cpf) / (dot(a, d) + 1e-300)));
        let sv_hat = scale(sv, 1.0 / (norm(sv) + 1e-300));
        let mut fd = 0.2 * norm(d) + 1e-300;
        for &p in &mesh.faces[f] {
            fd = fd.max(dot(sv_hat, sub(mesh.points[p as usize], fc)).abs());
        }
        let skew = norm(sv) / fd;
        ssum += skew;
        q.max_skewness = q.max_skewness.max(skew);
        if skew > 4.0 {
            q.n_skew_4 += 1;
            q.skew_faces.push(f);
        }
    }
    q.mean_skewness = ssum / mesh.faces.len().max(1) as f64;

    for f in 0..mesh.faces.len() {
        let co = g.cell_centres[mesh.owner[f] as usize];
        let cn = (f < ni).then(|| g.cell_centres[mesh.neighbour[f] as usize]);
        if crate::optimize::face_tet_failures(&mesh.points, &mesh.faces[f], g.face_centres[f], co, cn) > 0 {
            q.bad_face_tets.push(f);
        }
        if !foam_face_decomposable(&mesh.points, &mesh.faces[f], co, cn) {
            q.undecomposable_faces.push(f);
        }
    }
    q
}
