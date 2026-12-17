//! Quality pass: move free points to lower the worst
//! non-orthogonality and skewness, and to repair face pyramids.
//!
//! Solver stability is the goal (docs/DESIGN.md "Quality goals"), so the
//! measures are checkMesh's, computed the same way: per face the larger of
//! its non-orthogonality (degrees) and `SKEW_WEIGHT` times its skewness,
//! and whether a neighbouring cell centre lies on the wrong side of it
//! (face pyramids). A move wins if it removes pyramid failures without
//! pushing the local worst metric past `METRIC_CAP`, or keeps them and
//! lowers the energy: the sum of m^2 + (m - 35)^4 over the faces (steep
//! above 35, so the worst faces dominate without dragging the bulk up).
//! A second, minimax phase then works on what is left: it may lower the
//! worst face at the cost of its neighbours, which frees single stuck
//! faces; by then there are few, so the damage stays local.
//!
//! Only points marked free move (the dual's points strictly inside the
//! transition region), so no boundary, wall, layer or core point changes.
//! Each free point that touches a face scoring above `TARGET` tries a
//! pattern search: steps along the axes and towards the centroid of its
//! neighbours, at shrinking sizes, judged over all faces of the cells
//! around the point.

use crate::check::{cell_centre_volume, face_centre_area};
use crate::geom::{add, dot, norm, scale, sub};
use crate::polymesh::PolyMesh;

const SKEW_WEIGHT: f64 = 15.0;
const PYRAMID_PENALTY: f64 = 1000.0;
/// Points are only worked on if a face near them scores above this.
const TARGET: f64 = 50.0;
const MIN_AREA_FRACTION: f64 = 0.05;
/// A point may end up at most this many of its shortest initial edges away
/// from where it started. Without a cap a point can wander step by step,
/// each step looking fine locally, right through a wall.
const MAX_SHIFT: f64 = 0.5;
const METRIC_CAP: f64 = 65.0;
const ENERGY_KNEE: f64 = 35.0;

#[derive(Debug, Default)]
pub struct OptReport {
    pub rounds: usize,
    pub points_moved: usize,
    pub worst_before: f64,
    pub worst_after: f64,
    pub bad_before: usize,
    pub bad_after: usize,
    /// Transition cell pairs merged to remove stuck pyramid failures.
    pub merged_cells: usize,
    /// Faces whose pyramid test still fails at the end.
    pub stuck: usize,
}

/// Triangles of the fan around `fc` that face the wrong way: towards the
/// owner centre `co`, or away from the neighbour centre `cn`.
pub fn face_tet_failures(points: &[[f64; 3]], face: &[u32], fc: [f64; 3], co: [f64; 3], cn: Option<[f64; 3]>) -> u32 {
    let pos: Vec<[f64; 3]> = face.iter().map(|&i| points[i as usize]).collect();
    face_tet_failures_of(&pos, fc, co, cn)
}

/// `face_tet_failures` of the polygon `pos` (its points in order).
pub fn face_tet_failures_of(pos: &[[f64; 3]], fc: [f64; 3], co: [f64; 3], cn: Option<[f64; 3]>) -> u32 {
    let mut bad = 0;
    for k in 0..pos.len() {
        let (a, b) = (pos[k], pos[(k + 1) % pos.len()]);
        let tn = crate::geom::cross(sub(a, fc), sub(b, fc));
        if dot(tn, sub(fc, co)) <= 0.0 {
            bad += 1;
        }
        if let Some(cn) = cn {
            if dot(tn, sub(cn, fc)) <= 0.0 {
                bad += 1;
            }
        }
    }
    bad
}

/// Per-face energy: quadratic in the metric, plus a steep quartic above
/// `ENERGY_KNEE`, so the worst faces dominate but raising many faces to
/// buy a sliver on one is never a win.
fn energy(m: f64) -> f64 {
    let over = (m - ENERGY_KNEE).max(0.0);
    m * m + over * over * over * over
}

struct Csr {
    start: Vec<usize>,
    items: Vec<u32>,
}

impl Csr {
    fn build(n: usize, pairs: impl Iterator<Item = (usize, u32)> + Clone) -> Csr {
        let mut start = vec![0usize; n + 1];
        for (i, _) in pairs.clone() {
            start[i + 1] += 1;
        }
        for i in 0..n {
            start[i + 1] += start[i];
        }
        let mut fill = start.clone();
        let mut items = vec![0u32; start[n]];
        for (i, x) in pairs {
            items[fill[i]] = x;
            fill[i] += 1;
        }
        Csr { start, items }
    }
    fn of(&self, i: usize) -> &[u32] {
        &self.items[self.start[i]..self.start[i + 1]]
    }
}

struct State<'a> {
    mesh: &'a mut PolyMesh,
    /// Where each point started, and how far it may go from there.
    origin: Vec<[f64; 3]>,
    reach: Vec<f64>,
    /// Face area magnitudes before the pass; a face may not shrink below
    /// `MIN_AREA_FRACTION` of it (squeezed faces pass the angle tests).
    area0: Vec<f64>,
    fc: Vec<[f64; 3]>,
    fa: Vec<[f64; 3]>,
    cc: Vec<[f64; 3]>,
    cell_faces: Csr,
    point_faces: Csr,
}

/// One point at a trial position, and what that changes: the centres
/// and areas of its faces and the centres of its cells.
struct Over {
    p: usize,
    pos: [f64; 3],
    faces: Vec<(usize, [f64; 3], [f64; 3])>,
    cells: Vec<(usize, [f64; 3])>,
}

impl Over {
    fn face(&self, f: usize) -> Option<([f64; 3], [f64; 3])> {
        self.faces.iter().find(|x| x.0 == f).map(|x| (x.1, x.2))
    }
    fn cell(&self, c: usize) -> Option<[f64; 3]> {
        self.cells.iter().find(|x| x.0 == c).map(|x| x.1)
    }
}

impl<'a> State<'a> {
    fn new(mesh: &'a mut PolyMesh) -> Self {
        let nf = mesh.faces.len();
        let nc = mesh.n_cells;
        let ni = mesh.neighbour.len();
        let cell_faces = {
            let owner = mesh.owner.clone();
            let nb = mesh.neighbour.clone();
            let pairs = (0..nf)
                .map(move |f| (owner[f] as usize, f as u32))
                .chain((0..ni).map(move |f| (nb[f] as usize, f as u32)));
            Csr::build(nc, pairs)
        };
        let point_faces = {
            let faces = mesh.faces.clone();
            let np = mesh.points.len();
            let pairs = faces
                .iter()
                .enumerate()
                .flat_map(|(f, pts)| pts.iter().map(move |&p| (p as usize, f as u32)))
                .collect::<Vec<_>>();
            Csr::build(np, pairs.into_iter())
        };
        let g = crate::check::geometry(mesh);
        let area0 = g.face_areas.iter().map(|a| norm(*a)).collect();
        let origin = mesh.points.clone();
        let mut reach = vec![f64::INFINITY; mesh.points.len()];
        for face in &mesh.faces {
            for k in 0..face.len() {
                let (a, b) = (face[k] as usize, face[(k + 1) % face.len()] as usize);
                let l = norm(sub(mesh.points[a], mesh.points[b]));
                reach[a] = reach[a].min(MAX_SHIFT * l);
                reach[b] = reach[b].min(MAX_SHIFT * l);
            }
        }
        State { mesh, origin, reach, area0, fc: g.face_centres, fa: g.face_areas, cc: g.cell_centres, cell_faces, point_faces }
    }

    /// Pattern search for a better place for point `p`: steps along the
    /// axes and towards the centroid of its neighbours, at shrinking
    /// sizes, judged over all faces of the cells around it. Phase 0 lowers
    /// the energy, phase 1 the worst face. Points whose faces are all fine
    /// already are left alone unless `always`. Changes nothing: trial
    /// positions go into an overlay, so searches for points that do not
    /// see each other's cells can run at the same time. Returns the new
    /// position if it found a better one.
    fn search(&self, p: usize, phase: usize, always: bool) -> Option<[f64; 3]> {
        let (cells, faces) = self.neighbourhood(p);
        let start = self.mesh.points[p];
        let mut best = self.local(&faces, None);
        if !always && best.0 == 0 && best.1 <= TARGET {
            return None;
        }
        // Step scale: the shortest edge at this point.
        let mut h = f64::INFINITY;
        let mut nbr_sum = [0.0; 3];
        let mut nbr_n = 0.0;
        for &f in self.point_faces.of(p) {
            let face = &self.mesh.faces[f as usize];
            let k = face.iter().position(|&x| x as usize == p).unwrap();
            for q in [face[(k + 1) % face.len()], face[(k + face.len() - 1) % face.len()]] {
                let d = norm(sub(self.mesh.points[q as usize], start));
                h = h.min(d);
                nbr_sum = add(nbr_sum, self.mesh.points[q as usize]);
                nbr_n += 1.0;
            }
        }
        if !h.is_finite() || h <= 0.0 {
            return None;
        }
        let towards = sub(scale(nbr_sum, 1.0 / nbr_n), start);
        let mut dirs: Vec<[f64; 3]> = vec![
            [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, -1.0],
        ];
        if let Some(t) = crate::geom::normalize(towards) {
            dirs.insert(0, t);
        }
        let mut ov = Over { p, pos: start, faces: Vec::new(), cells: Vec::new() };
        let mut pos = start;
        for step in [0.3, 0.15, 0.07, 0.03] {
            let mut again = true;
            while again {
                again = false;
                for d in &dirs {
                    let trial = add(pos, scale(*d, step * h));
                    if norm(sub(trial, self.origin[p])) > self.reach[p] {
                        continue;
                    }
                    self.trial(&mut ov, trial, &cells);
                    let w = self.local(&faces, Some(&ov));
                    // Fewer pyramid failures wins, as long as it does
                    // not buy a bad angle; otherwise lower energy
                    // (phase 0) or a lower worst metric, energy as
                    // tie-break (phase 1).
                    let fewer = w.0 < best.0 && w.1 <= best.1.max(METRIC_CAP);
                    let better = fewer
                        || (w.0 == best.0
                            && if phase == 0 {
                                w.2 < best.2 * (1.0 - 1e-12)
                            } else {
                                w.1 < best.1 - 1e-9 || (w.1 <= best.1 + 1e-9 && w.2 < best.2 * (1.0 - 1e-12))
                            });
                    if better {
                        best = w;
                        pos = trial;
                        again = true;
                        break;
                    }
                }
            }
        }
        (pos != start).then_some(pos)
    }

    /// Fill the overlay `ov` for point `ov.p` at `to`: the centres and
    /// areas of its faces, and the centres of its cells.
    fn trial(&self, ov: &mut Over, to: [f64; 3], cells: &[usize]) {
        ov.pos = to;
        ov.faces.clear();
        let mut buf: Vec<[f64; 3]> = Vec::new();
        for &f in self.point_faces.of(ov.p) {
            let f = f as usize;
            buf.clear();
            buf.extend(self.mesh.faces[f].iter().map(|&q| if q as usize == ov.p { to } else { self.mesh.points[q as usize] }));
            let (c, a) = crate::check::face_centre_area_of(&buf);
            ov.faces.push((f, c, a));
        }
        ov.cells.clear();
        for &c in cells {
            let centre = self.cell_centre(c, Some(ov));
            ov.cells.push((c, centre));
        }
    }

    fn cell_centre(&self, c: usize, ov: Option<&Over>) -> [f64; 3] {
        let faces: Vec<([f64; 3], [f64; 3], f64)> = self
            .cell_faces
            .of(c)
            .iter()
            .map(|&f| {
                let f = f as usize;
                let sign = if self.mesh.owner[f] as usize == c { 1.0 } else { -1.0 };
                let (fc, fa) = ov.and_then(|o| o.face(f)).unwrap_or((self.fc[f], self.fa[f]));
                (fc, fa, sign)
            })
            .collect();
        cell_centre_volume(&faces).0
    }

    /// Move `p` to `to` for good and refresh everything that depends on it.
    fn place(&mut self, p: usize, to: [f64; 3]) {
        let (cells, _) = self.neighbourhood(p);
        self.mesh.points[p] = to;
        for i in 0..self.point_faces.of(p).len() {
            let f = self.point_faces.of(p)[i] as usize;
            let (c, a) = face_centre_area(&self.mesh.points, &self.mesh.faces[f]);
            self.fc[f] = c;
            self.fa[f] = a;
        }
        for &c in &cells {
            self.cc[c] = self.cell_centre(c, None);
        }
    }

    /// Combined score (pyramid penalty included), for picking bad faces.
    fn score(&self, f: usize) -> f64 {
        let (pyr, tets, m) = self.score_parts(f, None);
        PYRAMID_PENALTY * (pyr + tets) as f64 + m
    }

    /// (failed pyramid sides, failed face tets, max of non-orthogonality
    /// and weighted skewness), seen through the overlay if there is one.
    fn score_parts(&self, f: usize, ov: Option<&Over>) -> (u32, u32, f64) {
        let (fc, a) = ov.and_then(|o| o.face(f)).unwrap_or((self.fc[f], self.fa[f]));
        let am = norm(a);
        if am <= MIN_AREA_FRACTION * self.area0[f] {
            return (2, 0, 90.0);
        }
        let centre = |c: usize| ov.and_then(|o| o.cell(c)).unwrap_or(self.cc[c]);
        let pos: Vec<[f64; 3]> = self.mesh.faces[f]
            .iter()
            .map(|&q| match ov {
                Some(o) if q as usize == o.p => o.pos,
                _ => self.mesh.points[q as usize],
            })
            .collect();
        let n = scale(a, 1.0 / am);
        let co = centre(self.mesh.owner[f] as usize);
        let ni = self.mesh.neighbour.len();
        let mut pen = 0u32;
        if dot(sub(fc, co), n) <= 0.0 {
            pen += 1;
        }
        let cn = (f < ni).then(|| centre(self.mesh.neighbour[f] as usize));
        if let Some(cn) = cn {
            if dot(sub(cn, fc), n) <= 0.0 {
                pen += 1;
            }
        }
        // Face tets: the fan of triangles around the face centre must face
        // away from the owner centre and towards the neighbour centre. A
        // cell that pokes through a face, or a face folded over itself,
        // fails this even where the angles look fine.
        let mut tets = face_tet_failures_of(&pos, fc, co, cn);
        // And OpenFOAM's own decomposition, a fan from one of the face's
        // corners: what checkMesh tests and ParaView draws.
        if tets == 0 && !crate::check::foam_decomposable_of(&pos, co, cn) {
            tets = 1;
        }
        let d = match cn {
            Some(cn) => sub(cn, co),
            None => scale(n, dot(n, sub(fc, co))),
        };
        let angle = if f < ni {
            (dot(d, n) / norm(d).max(1e-300)).clamp(-1.0, 1.0).acos().to_degrees()
        } else {
            0.0
        };
        // OpenFOAM skewness.
        let cpf = sub(fc, co);
        let sv = sub(cpf, scale(d, dot(a, cpf) / (dot(a, d) + 1e-300)));
        let sv_hat = scale(sv, 1.0 / (norm(sv) + 1e-300));
        let mut fd = 0.2 * norm(d) + 1e-300;
        for &q in &pos {
            fd = fd.max(dot(sv_hat, sub(q, fc)).abs());
        }
        let skew = norm(sv) / fd;
        (pen, tets, angle.max(SKEW_WEIGHT * skew))
    }

    /// Cells touched by moving point `p`, and every face of those cells.
    fn neighbourhood(&self, p: usize) -> (Vec<usize>, Vec<usize>) {
        let mut cells: Vec<usize> = Vec::new();
        for &f in self.point_faces.of(p) {
            let f = f as usize;
            cells.push(self.mesh.owner[f] as usize);
            if f < self.mesh.neighbour.len() {
                cells.push(self.mesh.neighbour[f] as usize);
            }
        }
        cells.sort_unstable();
        cells.dedup();
        let mut faces: Vec<usize> = cells.iter().flat_map(|&c| self.cell_faces.of(c).iter().map(|&f| f as usize)).collect();
        faces.sort_unstable();
        faces.dedup();
        (cells, faces)
    }

    /// Cells whose state a search for `p` reads: its own cells and their
    /// neighbours across faces (whose centres the face tests use).
    fn reads(&self, p: usize) -> Vec<usize> {
        let (cells, faces) = self.neighbourhood(p);
        let mut out = cells;
        let ni = self.mesh.neighbour.len();
        for f in faces {
            out.push(self.mesh.owner[f] as usize);
            if f < ni {
                out.push(self.mesh.neighbour[f] as usize);
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Over `faces`: failed pyramid sides, worst metric, energy.
    fn local(&self, faces: &[usize], ov: Option<&Over>) -> (u32, f64, f64) {
        let (mut pyr, mut worst, mut e) = (0u32, 0.0f64, 0.0);
        for &f in faces {
            let (p, t, m) = self.score_parts(f, ov);
            pyr += p + t;
            worst = worst.max(m);
            e += energy(m);
        }
        (pyr, worst, e)
    }
}

/// Hex points where cells of different octree levels meet: used by core
/// cells only (the first `n_core` cells), of clearly different sizes, and
/// on no boundary face. Next to the gap and on the outer boundary the
/// hexes stay as they are.
pub fn level_step_points(mesh: &PolyMesh, n_core: usize) -> Vec<usize> {
    let g = crate::check::geometry(mesh);
    let np = mesh.points.len();
    let ni = mesh.neighbour.len();
    let mut smallest = vec![f64::INFINITY; np];
    let mut largest = vec![0.0f64; np];
    let mut ok = vec![true; np];
    for (f, face) in mesh.faces.iter().enumerate() {
        let cells = [Some(mesh.owner[f] as usize), (f < ni).then(|| mesh.neighbour[f] as usize)];
        for &p in face {
            let p = p as usize;
            if f >= ni {
                ok[p] = false;
            }
            for c in cells.into_iter().flatten() {
                if c >= n_core {
                    ok[p] = false;
                }
                smallest[p] = smallest[p].min(g.cell_volumes[c]);
                largest[p] = largest[p].max(g.cell_volumes[c]);
            }
        }
    }
    // One level is a factor of eight in volume.
    (0..np).filter(|&p| ok[p] && largest[p] > 4.0 * smallest[p]).collect()
}

/// Tilt the faces between hexes of different octree levels.
///
/// A coarse hex meets four fine ones across one of its faces. The line
/// from its centre to a fine cell's centre leans 25 degrees against their
/// common quarter face, every time. Here the hanging point in the middle
/// of the coarse face moves `tilt` fine-cell edges towards the fine cells,
/// and the four hanging points on its edges half as far. The quarter faces
/// stay flat and lean towards that line; the coarse cell gets a shallow
/// pyramid on that side. The same move at every level step, so the mesh
/// stays regular. Returns the number of coarse faces treated.
///
/// Only points that hexes alone use are moved (`level_step_points`).
pub fn tilt_level_steps(mesh: &mut PolyMesh, n_core: usize, tilt: f64) -> usize {
    let g = crate::check::geometry(mesh);
    let ni = mesh.neighbour.len();
    let mut movable = vec![false; mesh.points.len()];
    for p in level_step_points(mesh, n_core) {
        movable[p] = true;
    }
    // Faces between a coarse and a fine hex, by coarse cell and side.
    const AXES: [[f64; 3]; 6] = [[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, -1.0]];
    let mut groups: std::collections::BTreeMap<(usize, usize), Vec<usize>> = Default::default();
    for f in 0..ni {
        let (o, n) = (mesh.owner[f] as usize, mesh.neighbour[f] as usize);
        if o >= n_core || n >= n_core {
            continue;
        }
        let (vo, vn) = (g.cell_volumes[o], g.cell_volumes[n]);
        if vo.max(vn) < 4.0 * vo.min(vn) {
            continue;
        }
        // From the coarse cell to the fine one.
        let (coarse, out) = if vo > vn { (o, g.face_areas[f]) } else { (n, scale(g.face_areas[f], -1.0)) };
        let side = (0..6).max_by(|&a, &b| dot(out, AXES[a]).partial_cmp(&dot(out, AXES[b])).unwrap()).unwrap();
        groups.entry((coarse, side)).or_default().push(f);
    }
    // Per point and direction the largest shift asked for; a point on a
    // corner of the interface is pushed both ways.
    let mut shift: crate::HashMap<(u32, usize), f64> = crate::HashMap::default();
    let mut treated = 0;
    for (&(_, side), faces) in &groups {
        if faces.len() != 4 {
            continue;
        }
        let mut count: crate::HashMap<u32, u32> = crate::HashMap::default();
        for &f in faces {
            for &p in &mesh.faces[f] {
                *count.entry(p).or_insert(0) += 1;
            }
        }
        let h = norm(g.face_areas[faces[0]]).sqrt();
        let Some((&centre, _)) = count.iter().find(|(_, &c)| c == 4) else { continue };
        if !movable[centre as usize] {
            continue;
        }
        treated += 1;
        for (&p, &c) in &count {
            let amount = match c {
                4 => tilt * h,
                2 => 0.5 * tilt * h,
                _ => continue,
            };
            if movable[p as usize] {
                let e = shift.entry((p, side)).or_insert(0.0);
                *e = e.max(amount);
            }
        }
    }
    let mut moves: Vec<((u32, usize), f64)> = shift.into_iter().collect();
    moves.sort_by(|a, b| a.0.cmp(&b.0));
    for ((p, side), amount) in moves {
        mesh.points[p as usize] = add(mesh.points[p as usize], scale(AXES[side], amount));
    }
    treated
}

/// Optimise, then merge the two cells on either side of every face whose
/// pyramid test still fails, if both are `mergeable` (transition cells),
/// and optimise again; up to three times. The union of two neighbouring
/// cells is a closed polyhedron, and the failing face is gone with it.
pub fn optimize(mesh: &mut PolyMesh, free: &[bool], mergeable: &[bool], max_rounds: usize) -> OptReport {
    // All cores, or HCM_THREADS (several meshes at once, as tools/stress.sh runs them).
    let threads = std::env::var("HCM_THREADS")
        .ok()
        .and_then(|s| s.parse::<usize>().ok())
        .unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1))
        .max(1);
    optimize_threads(mesh, free, mergeable, max_rounds, threads)
}

/// `optimize` on a given number of threads; the result does not depend on
/// it.
pub fn optimize_threads(mesh: &mut PolyMesh, free: &[bool], mergeable: &[bool], max_rounds: usize, threads: usize) -> OptReport {
    let mut free = free.to_vec();
    let mut mergeable = mergeable.to_vec();
    let mut rep = OptReport::default();
    let mut stuck = optimize_pass(mesh, &free, max_rounds, &mut rep, true, threads);
    // A merge is a last resort: the union of two cells is not convex, its
    // centre can land on the wrong side of other faces, and a round of
    // merges can leave more stuck faces than it removed (on the refined
    // Ahmed body 8, then 13, then more, ending in cells of 50 faces). Up
    // to three rounds, and the mesh ends as it was after the round with
    // the fewest stuck faces (merges counted up to there).
    let mut best: Option<(usize, PolyMesh, f64, usize, usize, usize, usize)> = None;
    for attempt in 1..=3 {
        let pairs = mergeable_pairs(mesh, &stuck, &mergeable);
        if pairs.is_empty() {
            break;
        }
        if std::env::var_os("HCM_STUCK").is_some() {
            for &(o, n) in &pairs {
                eprintln!("HCM_STUCK round {attempt}: cells {o} and {n}");
            }
        }
        if best.as_ref().is_none_or(|b| stuck.len() < b.0) {
            best = Some((stuck.len(), mesh.clone(), rep.worst_after, rep.bad_after, rep.points_moved, rep.rounds, rep.merged_cells));
        }
        merge_cells(mesh, &mut free, &mut mergeable, &pairs);
        rep.merged_cells += pairs.len();
        stuck = optimize_pass(mesh, &free, max_rounds, &mut rep, false, threads);
    }
    if let Some((n, m, worst, bad, moved, rounds, merged)) = best {
        if n < stuck.len() {
            *mesh = m;
            (rep.worst_after, rep.bad_after, rep.points_moved, rep.rounds, rep.merged_cells) = (worst, bad, moved, rounds, merged);
            rep.stuck = n;
            return rep;
        }
    }
    rep.stuck = stuck.len();
    rep
}

/// The stuck pairs that can be merged: both transition cells, and the
/// union of each group of cells joined by them a closed manifold (every
/// edge used by exactly two of its faces). Two cells that share a face and
/// also touch along another edge would make that edge used four times.
fn mergeable_pairs(mesh: &PolyMesh, stuck: &[(u32, u32)], mergeable: &[bool]) -> Vec<(u32, u32)> {
    let ni = mesh.neighbour.len();
    let pairs: Vec<(u32, u32)> = stuck.iter().copied().filter(|&(o, n)| mergeable[o as usize] && mergeable[n as usize]).collect();
    // Groups of cells, by union-find over the pairs.
    let mut parent: crate::HashMap<u32, u32> = crate::HashMap::default();
    fn root(p: &mut crate::HashMap<u32, u32>, x: u32) -> u32 {
        let mut r = x;
        while let Some(&q) = p.get(&r) {
            if q == r {
                break;
            }
            r = q;
        }
        p.insert(x, r);
        r
    }
    for &(o, n) in &pairs {
        parent.entry(o).or_insert(o);
        parent.entry(n).or_insert(n);
        let (ro, rn) = (root(&mut parent, o), root(&mut parent, n));
        if ro != rn {
            parent.insert(ro.max(rn), ro.min(rn));
        }
    }
    let cells: Vec<u32> = parent.keys().copied().collect();
    let group: crate::HashMap<u32, u32> = cells.iter().map(|&c| (c, root(&mut parent, c))).collect();
    // Edge uses of each group's union: faces of its cells, but not those
    // between two of them.
    let mut uses: crate::HashMap<u32, crate::HashMap<(u32, u32), u32>> = crate::HashMap::default();
    for f in 0..mesh.faces.len() {
        let go = group.get(&mesh.owner[f]).copied();
        let gn = if f < ni { group.get(&mesh.neighbour[f]).copied() } else { None };
        if go.is_some() && go == gn {
            continue;
        }
        for g in [go, gn].into_iter().flatten() {
            let e = uses.entry(g).or_default();
            let pts = &mesh.faces[f];
            for i in 0..pts.len() {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                *e.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
    }
    pairs.into_iter().filter(|&(o, _)| uses.get(&group[&o]).is_some_and(|e| e.values().all(|&u| u == 2))).collect()
}

fn merge_cells(mesh: &mut PolyMesh, free: &mut Vec<bool>, mergeable: &mut Vec<bool>, pairs: &[(u32, u32)]) {
    let nc = mesh.n_cells;
    let mut parent: Vec<usize> = (0..nc).collect();
    fn root(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    for &(a, b) in pairs {
        let (ra, rb) = (root(&mut parent, a as usize), root(&mut parent, b as usize));
        if ra != rb {
            parent[ra.max(rb)] = ra.min(rb);
        }
    }
    let mut new_id = vec![u32::MAX; nc];
    let mut n = 0u32;
    let mut new_mergeable = Vec::new();
    for c in 0..nc {
        let r = root(&mut parent, c);
        if new_id[r] == u32::MAX {
            new_id[r] = n;
            new_mergeable.push(mergeable[r]);
            n += 1;
        }
        new_id[c] = new_id[r];
    }
    let patches: Vec<(&str, crate::polymesh::PatchKind)> = mesh.patches.iter().map(|p| (p.name.as_str(), p.kind)).collect();
    let mut b = crate::polymesh::Builder::new(&patches);
    let ni = mesh.neighbour.len();
    // Points still in use, compacted.
    let mut used = vec![u32::MAX; mesh.points.len()];
    let mut points = Vec::new();
    let mut new_free = Vec::new();
    for f in 0..mesh.faces.len() {
        let o = new_id[mesh.owner[f] as usize];
        let nb = (f < ni).then(|| new_id[mesh.neighbour[f] as usize]);
        if nb == Some(o) {
            continue;
        }
        let pts: Vec<u32> = mesh.faces[f]
            .iter()
            .map(|&p| {
                if used[p as usize] == u32::MAX {
                    used[p as usize] = points.len() as u32;
                    points.push(mesh.points[p as usize]);
                    new_free.push(free[p as usize]);
                }
                used[p as usize]
            })
            .collect();
        match nb {
            Some(nb) => b.internal(pts, o, nb),
            None => {
                let patch = mesh.patches.iter().position(|p| (p.start..p.start + p.size).contains(&f)).unwrap();
                b.boundary(pts, o, patch);
            }
        }
    }
    *mesh = b.finish(points, n as usize);
    *free = new_free;
    *mergeable = new_mergeable;
}

/// One optimisation run; returns the cell pairs of internal faces whose
/// pyramid test still fails.
fn optimize_pass(mesh: &mut PolyMesh, free: &[bool], max_rounds: usize, rep: &mut OptReport, first: bool, threads: usize) -> Vec<(u32, u32)> {
    let nf = mesh.faces.len();
    let ni = mesh.neighbour.len();
    let mut st = State::new(mesh);

    if first {
        let all_scores: Vec<f64> = (0..nf).map(|f| st.score(f)).collect();
        rep.worst_before = all_scores.iter().copied().fold(0.0, f64::max);
        rep.bad_before = all_scores.iter().filter(|&&s| s > TARGET).count();
    }

    let mut moved = vec![false; st.mesh.points.len()];
    // Scores are kept and refreshed only round points that moved: a move
    // changes the faces of the cells around the point and nothing else.
    let mut scores: Vec<f64> = (0..nf).map(|f| st.score(f)).collect();
    // Phase 0: energy, for the whole tail. Phase 1: minimax, for what is
    // left (single stuck faces need moves that lower the worst face even
    // if its neighbours rise; with few faces left that stays local).
    for phase in 0..2 {
    for _round in 0..max_rounds {
        // Free points on bad faces, worst first.
        let mut cand: Vec<(f64, usize)> = Vec::new();
        for f in 0..nf {
            let s = scores[f];
            if s > TARGET {
                // The face's own points and the free points of its cells.
                let mut pts: Vec<usize> = st.mesh.faces[f].iter().map(|&p| p as usize).collect();
                for c in [Some(st.mesh.owner[f] as usize), (f < ni).then(|| st.mesh.neighbour[f] as usize)].into_iter().flatten() {
                    for &g in st.cell_faces.of(c) {
                        pts.extend(st.mesh.faces[g as usize].iter().map(|&p| p as usize));
                    }
                }
                for p in pts {
                    if free[p] {
                        cand.push((s, p));
                    }
                }
            }
        }
        if cand.is_empty() {
            break;
        }
        cand.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
        let mut seen = vec![false; st.mesh.points.len()];
        let order: Vec<usize> = cand.into_iter().filter_map(|(_, p)| (!std::mem::replace(&mut seen[p], true)).then_some(p)).collect();
        // Worst first, in batches of points whose searches cannot see each
        // other (no cell read by two of them), each batch searched on all
        // threads and then applied. The result does not depend on the
        // number of threads.
        let reads: Vec<Vec<usize>> = order.iter().map(|&p| st.reads(p)).collect();
        let mut done = vec![false; order.len()];
        let mut stamp = vec![0u32; st.mesh.n_cells];
        let mut epoch = 0u32;
        let mut first_open = 0;
        let mut improved = 0;
        loop {
            epoch += 1;
            let mut batch: Vec<usize> = Vec::new();
            while first_open < order.len() && done[first_open] {
                first_open += 1;
            }
            for k in first_open..order.len() {
                if done[k] || reads[k].iter().any(|&c| stamp[c] == epoch) {
                    continue;
                }
                for &c in &reads[k] {
                    stamp[c] = epoch;
                }
                done[k] = true;
                batch.push(order[k]);
            }
            if batch.is_empty() {
                break;
            }
            let found: Vec<Option<[f64; 3]>> = if batch.len() < 4 || threads == 1 {
                batch.iter().map(|&p| st.search(p, phase, false)).collect()
            } else {
                // Threads take points one at a time: searches differ a lot
                // in cost.
                let st_ref = &st;
                let batch_ref = &batch;
                let next = std::sync::atomic::AtomicUsize::new(0);
                let next_ref = &next;
                let mut out: Vec<(usize, Option<[f64; 3]>)> = std::thread::scope(|scope| {
                    let handles: Vec<_> = (0..threads.min(batch.len()))
                        .map(|_| {
                            scope.spawn(move || {
                                let mut mine = Vec::new();
                                loop {
                                    let i = next_ref.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                    if i >= batch_ref.len() {
                                        break;
                                    }
                                    mine.push((i, st_ref.search(batch_ref[i], phase, false)));
                                }
                                mine
                            })
                        })
                        .collect();
                    handles.into_iter().flat_map(|h| h.join().unwrap()).collect()
                });
                out.sort_unstable_by_key(|x| x.0);
                out.into_iter().map(|x| x.1).collect()
            };
            for (&p, to) in batch.iter().zip(found) {
                if let Some(to) = to {
                    st.place(p, to);
                    improved += 1;
                    moved[p] = true;
                    for f in st.neighbourhood(p).1 {
                        scores[f] = st.score(f);
                    }
                }
            }
        }
        rep.rounds += 1;
        if improved == 0 {
            break;
        }
    }
    }
    let all_scores = scores;
    rep.worst_after = all_scores.iter().copied().fold(0.0, f64::max);
    rep.bad_after = all_scores.iter().filter(|&&s| s > TARGET).count();
    rep.points_moved += moved.iter().filter(|&&m| m).count();
    (0..ni)
        .filter(|&f| st.score_parts(f, None).0 > 0)
        .map(|f| (st.mesh.owner[f], st.mesh.neighbour[f]))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::polymesh::{Builder, PatchKind};

    /// An n x n x n grid of unit hexes, the inner points pushed about
    /// (pseudo-randomly, the same every time) so that faces score badly.
    /// Returns the mesh and which points are free.
    fn scrambled_grid(n: usize) -> (PolyMesh, Vec<bool>) {
        let m = n + 1;
        let id = |i: usize, j: usize, k: usize| ((i * m + j) * m + k) as u32;
        let cell = |i: usize, j: usize, k: usize| ((i * n + j) * n + k) as u32;
        let mut points = Vec::new();
        let mut free = Vec::new();
        let mut seed = 12345u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        for i in 0..m {
            for j in 0..m {
                for k in 0..m {
                    let inner = i > 0 && j > 0 && k > 0 && i < n && j < n && k < n;
                    // A zigzag shear (faces tilted 40 degrees and more) and some noise.
                    let zig = if (j + k) % 2 == 0 { 0.4 } else { -0.4 };
                    let d = if inner { [zig + 0.2 * rnd(), 0.3 * rnd(), 0.3 * rnd()] } else { [0.0; 3] };
                    points.push([i as f64 + d[0], j as f64 + d[1], k as f64 + d[2]]);
                    free.push(inner);
                }
            }
        }
        let mut b = Builder::new(&[("all", PatchKind::Patch)]);
        // Faces normal to x, y and z; each quad is wound to point along +axis.
        for axis in 0..3 {
            for a in 0..=n {
                for u in 0..n {
                    for v in 0..n {
                        let at = |a: usize, u: usize, v: usize| match axis {
                            0 => (a, u, v),
                            1 => (v, a, u),
                            _ => (u, v, a),
                        };
                        let p = |du: usize, dv: usize| {
                            let (i, j, k) = at(a, u + du, v + dv);
                            id(i, j, k)
                        };
                        let quad = vec![p(0, 0), p(1, 0), p(1, 1), p(0, 1)];
                        let lo = (a > 0).then(|| {
                            let (i, j, k) = at(a - 1, u, v);
                            cell(i, j, k)
                        });
                        let hi = (a < n).then(|| {
                            let (i, j, k) = at(a, u, v);
                            cell(i, j, k)
                        });
                        match (lo, hi) {
                            (Some(l), Some(h)) => b.internal(quad, l, h),
                            (Some(l), None) => b.boundary(quad, l, 0),
                            (None, Some(h)) => {
                                let mut q = quad;
                                q.reverse();
                                b.boundary(q, h, 0)
                            }
                            (None, None) => unreachable!(),
                        }
                    }
                }
            }
        }
        (b.finish(points, n * n * n), free)
    }

    #[test]
    fn grid_fixture_is_valid() {
        let (mesh, _) = scrambled_grid(4);
        let r = crate::check::check(&mesh);
        assert!(r.is_ok(), "{r}");
        assert!((r.total_volume - 64.0).abs() < 1e-9, "{}", r.total_volume);
    }

    #[test]
    fn threads_do_not_change_the_result() {
        let (mut one, free) = scrambled_grid(8);
        let mut four = one.clone();
        let mergeable = vec![false; one.n_cells];
        let r1 = optimize_threads(&mut one, &free, &mergeable, 10, 1);
        let r4 = optimize_threads(&mut four, &free, &mergeable, 10, 4);
        assert!(r1.points_moved > 0, "nothing to do: {r1:?}");
        assert!(r1.worst_after < r1.worst_before, "{r1:?}");
        assert_eq!(r1.points_moved, r4.points_moved);
        // Bit for bit.
        assert_eq!(one.points, four.points);
        assert!(crate::check::check(&four).is_ok());
    }
}
