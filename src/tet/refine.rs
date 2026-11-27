//! Quality: points added inside the gap until its tets are good enough.
//!
//! Delaunay refinement, constrained by the gap's boundary (Shewchuk; Si,
//! as in TetGen's `-q`): a bad tet's circumcentre goes in as a new point,
//! the tets whose circumsphere holds it come out, and the hole is filled
//! as a star from it. Two things are different from refinement without a
//! boundary:
//!
//! - The cavity never crosses a boundary face, and the circumcentre must
//!   be reachable from its tet without crossing one; otherwise it lies
//!   outside the gap, or behind a part of it, and is not used.
//! - No point goes on the boundary (as TetGen's `-Y`). A circumcentre in
//!   the diametral sphere of a boundary face would be one, or close to it,
//!   so it is not used either; the bad tet stays. These are the tets whose
//!   corners all lie on the boundary, close together.
//!
//! Bad means a radius-edge ratio (circumradius over shortest edge) above
//! the bound, or a dihedral angle below it.

use super::delaunay::{Delaunay, NONE, Tet};
use super::predicates::orient;
use super::recover::{face_key, Locked};
use crate::geom::{cross, dot, norm, sub};

/// When a tet is good enough.
#[derive(Clone, Copy, Debug)]
pub struct Quality {
    /// Circumradius over shortest edge, at most (TetGen's `-q`; a regular
    /// tet has 0.61).
    pub radius_edge: f64,
    /// Dihedral angles, at least, in degrees.
    pub min_dihedral_deg: f64,
    /// Points added, at most, per boundary point: a guard, not a target.
    pub max_points_per_boundary_point: f64,
    /// Rounds of smoothing the added points for the dual (`tet::smooth`).
    pub smoothing_rounds: usize,
}

impl Default for Quality {
    fn default() -> Quality {
        Quality { radius_edge: 1.3, min_dihedral_deg: 10.0, max_points_per_boundary_point: 10.0, smoothing_rounds: 8 }
    }
}

/// What refinement did.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RefineReport {
    pub added: usize,
    /// Circumcentres not used: beyond a boundary face, in a boundary
    /// face's diametral sphere, or not seeing their whole cavity.
    pub outside: usize,
    pub encroaching: usize,
    pub hidden: usize,
    /// Bad tets left at the end.
    pub bad_left: usize,
}

/// The centre of the sphere through `p`, if the tet is not flat.
pub fn circumcentre(p: [[f64; 3]; 4]) -> Option<[f64; 3]> {
    let (u, v, w) = (sub(p[1], p[0]), sub(p[2], p[0]), sub(p[3], p[0]));
    let (vw, wu, uv) = (cross(v, w), cross(w, u), cross(u, v));
    let den = 2.0 * dot(u, vw);
    if den == 0.0 || !den.is_finite() {
        return None;
    }
    let (a, b, c) = (dot(u, u), dot(v, v), dot(w, w));
    let x = [0, 1, 2].map(|k| p[0][k] + (a * vw[k] + b * wu[k] + c * uv[k]) / den);
    x.iter().all(|c| c.is_finite()).then_some(x)
}

/// Circumradius over shortest edge.
pub fn radius_edge(p: [[f64; 3]; 4]) -> f64 {
    let Some(c) = circumcentre(p) else { return f64::INFINITY };
    let r = norm(sub(c, p[0]));
    let mut shortest = f64::INFINITY;
    for i in 0..4 {
        for j in i + 1..4 {
            shortest = shortest.min(norm(sub(p[i], p[j])));
        }
    }
    r / shortest
}

/// The smallest dihedral angle, in degrees.
pub fn min_dihedral_deg(p: [[f64; 3]; 4]) -> f64 {
    let mut worst = 180.0f64;
    for (i, j) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
        let o: Vec<usize> = (0..4).filter(|&k| k != i && k != j).collect();
        let e = sub(p[j], p[i]);
        let n1 = cross(e, sub(p[o[0]], p[i]));
        let n2 = cross(e, sub(p[o[1]], p[i]));
        let c = dot(n1, n2) / (norm(n1) * norm(n2));
        worst = worst.min(c.clamp(-1.0, 1.0).acos().to_degrees());
    }
    worst
}

/// Why a point did not go in.
enum Reject {
    Encroaching,
    Hidden,
}

impl Delaunay {
    fn corners(&self, t: u32) -> [[f64; 3]; 4] {
        self.tets[t as usize].v.map(|v| self.points[v as usize])
    }

    /// Removes every tet but `keep`: their faces towards the others become
    /// the mesh's boundary.
    pub fn keep_only(&mut self, keep: &[u32]) {
        let mut kept = vec![false; self.tets.len()];
        for &t in keep {
            kept[t as usize] = true;
        }
        for t in 0..self.tets.len() {
            if self.alive[t] && !kept[t] {
                self.kill_tet(t as u32);
            }
        }
        for &t in keep {
            let tet = &mut self.tets[t as usize];
            for k in 0..4 {
                if tet.n[k] != NONE && !kept[tet.n[k] as usize] {
                    tet.n[k] = NONE;
                }
            }
        }
        for &t in keep {
            for v in self.tets[t as usize].v {
                self.vtet[v as usize] = t;
            }
        }
    }

    fn constrained(&self, t: u32, k: usize, locked: &Locked) -> bool {
        let tet = self.tets[t as usize];
        if tet.n[k] == NONE {
            return true;
        }
        let f: Vec<u32> = (0..4).filter(|&i| i != k).map(|i| tet.v[i]).collect();
        locked.faces.contains(&face_key(f[0], f[1], f[2]))
    }

    /// The tet holding `p`, walking from `from` without crossing the
    /// boundary; `None` if the boundary is in the way.
    fn walk_inside(&mut self, from: u32, p: &[f64; 3], locked: &Locked) -> Option<u32> {
        let mut t = from;
        for _ in 0..100_000 {
            let tet = self.tets[t as usize];
            let start = (self.next_random() % 4) as usize;
            let mut moved = false;
            for i in 0..4 {
                let k = (start + i) % 4;
                let mut q = tet.v.map(|v| &self.points[v as usize]);
                q[k] = p;
                if orient(q[0], q[1], q[2], q[3]) < 0.0 {
                    if self.constrained(t, k, locked) {
                        return None;
                    }
                    t = tet.n[k];
                    moved = true;
                    break;
                }
            }
            if !moved {
                return Some(t);
            }
        }
        None
    }

    /// Inserts point `p`, in tet `start`, with a cavity that stops at the
    /// boundary; returns the new tets.
    fn insert_inside(&mut self, p: u32, start: u32, locked: &Locked) -> Result<Vec<u32>, Reject> {
        let pp = self.points[p as usize];
        let mut cavity = vec![start];
        let mut in_cav: crate::HashSet<u32> = crate::HashSet::default();
        let mut tested: crate::HashSet<u32> = crate::HashSet::default();
        in_cav.insert(start);
        tested.insert(start);
        let mut i = 0;
        while i < cavity.len() {
            let t = cavity[i];
            i += 1;
            for k in 0..4 {
                if self.constrained(t, k, locked) {
                    continue;
                }
                let nb = self.tets[t as usize].n[k];
                if tested.insert(nb) && self.in_circumsphere(nb, p) {
                    in_cav.insert(nb);
                    cavity.push(nb);
                }
            }
        }
        let mut boundary: Vec<(u32, usize)> = Vec::new();
        for &t in &cavity {
            for k in 0..4 {
                if self.constrained(t, k, locked) || !in_cav.contains(&self.tets[t as usize].n[k]) {
                    boundary.push((t, k));
                }
            }
        }
        for &(t, k) in &boundary {
            let tet = self.tets[t as usize];
            let mut v = tet.v;
            v[k] = p;
            let q = v.map(|x| &self.points[x as usize]);
            if orient(q[0], q[1], q[2], q[3]) <= 0.0 {
                return Err(Reject::Hidden);
            }
            if self.constrained(t, k, locked) {
                // In the face's diametral sphere?
                let f: Vec<[f64; 3]> = (0..4).filter(|&i| i != k).map(|i| self.points[tet.v[i] as usize]).collect();
                let (a, b, c) = (f[0], f[1], f[2]);
                let (u, w) = (sub(b, a), sub(c, a));
                let n = cross(u, w);
                let nn = dot(n, n);
                if nn > 0.0 {
                    let (uu, ww) = (dot(u, u), dot(w, w));
                    let x = cross(n, u);
                    let y = cross(w, n);
                    let centre = [0, 1, 2].map(|i| a[i] + (ww * x[i] + uu * y[i]) / (2.0 * nn));
                    let r = norm(sub(a, centre));
                    if norm(sub(pp, centre)) < r {
                        return Err(Reject::Encroaching);
                    }
                }
            }
        }
        // The new tets, as in Bowyer-Watson.
        let mut new = Vec::with_capacity(boundary.len());
        let mut open: Vec<((u32, u32), u32, usize)> = Vec::new();
        for &(t, k) in &boundary {
            let old = self.tets[t as usize];
            let mut v = old.v;
            v[k] = p;
            let outside = old.n[k];
            let nt = self.new_tet(Tet { v, n: [NONE; 4] });
            self.tets[nt as usize].n[k] = outside;
            if outside != NONE {
                let o = &mut self.tets[outside as usize];
                for m in 0..4 {
                    if o.n[m] == t {
                        o.n[m] = nt;
                    }
                }
            }
            for j in 0..4 {
                if j == k {
                    continue;
                }
                let mut e = [0u32; 2];
                let mut ne = 0;
                for m in 0..4 {
                    if m != j && m != k {
                        e[ne] = v[m];
                        ne += 1;
                    }
                }
                let key = (e[0].min(e[1]), e[0].max(e[1]));
                match open.iter().position(|(k2, _, _)| *k2 == key) {
                    Some(at) => {
                        let (_, other, oj) = open.swap_remove(at);
                        self.tets[nt as usize].n[j] = other;
                        self.tets[other as usize].n[oj] = nt;
                    }
                    None => open.push((key, nt, j)),
                }
            }
            new.push(nt);
        }
        debug_assert!(open.is_empty(), "a cavity that does not close");
        for &t in &cavity {
            self.kill_tet(t);
        }
        for &t in &new {
            for v in self.tets[t as usize].v {
                self.vtet[v as usize] = t;
            }
        }
        Ok(new)
    }
}

/// Refines the mesh `d` (the gap's tets only, see
/// [`Delaunay::keep_only`]) until its tets meet `q`, where points may go.
pub fn refine(d: &mut Delaunay, locked: &Locked, q: &Quality) -> RefineReport {
    let mut report = RefineReport::default();
    let bad = |d: &Delaunay, t: u32| {
        let p = d.corners(t);
        radius_edge(p) > q.radius_edge || min_dihedral_deg(p) < q.min_dihedral_deg
    };
    let mut queue: std::collections::VecDeque<(u32, [u32; 4])> = (0..d.tets.len() as u32)
        .filter(|&t| d.alive[t as usize] && bad(d, t))
        .map(|t| (t, d.tets[t as usize].v))
        .collect();
    let limit = (q.max_points_per_boundary_point * d.n_input() as f64) as usize;
    while let Some((t, v)) = queue.pop_front() {
        if !d.alive[t as usize] || d.tets[t as usize].v != v || !bad(d, t) {
            continue;
        }
        if report.added >= limit {
            break;
        }
        let Some(c) = circumcentre(d.corners(t)) else { continue };
        let Some(start) = d.walk_inside(t, &c, locked) else {
            report.outside += 1;
            continue;
        };
        let id = d.add_point(c);
        match d.insert_inside(id, start, locked) {
            Ok(new) => {
                report.added += 1;
                for nt in new {
                    queue.push_back((nt, d.tets[nt as usize].v));
                }
            }
            Err(r) => {
                d.points.pop();
                d.vtet.pop();
                match r {
                    Reject::Encroaching => report.encroaching += 1,
                    Reject::Hidden => report.hidden += 1,
                }
            }
        }
    }
    report.bad_left = (0..d.tets.len() as u32).filter(|&t| d.alive[t as usize] && bad(d, t)).count();
    report
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn measures_of_a_regular_tet() {
        let p = [[1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]];
        let c = circumcentre(p).unwrap();
        assert!(norm(c) < 1e-12);
        assert!((radius_edge(p) - (6.0f64).sqrt() / 4.0).abs() < 1e-12);
        assert!((min_dihedral_deg(p) - (1.0f64 / 3.0).acos().to_degrees()).abs() < 1e-9);
    }

    #[test]
    fn a_cube_filled_and_refined() {
        // The cube's surface, finely triangulated on each face, and nothing
        // inside: refinement must add points inside only, and leave the
        // volume and the boundary as they were.
        let n = 4;
        let mut points: Vec<[f64; 3]> = Vec::new();
        let mut index = std::collections::HashMap::new();
        let mut id = |p: [i32; 3], points: &mut Vec<[f64; 3]>| {
            *index.entry(p).or_insert_with(|| {
                points.push(p.map(|x| x as f64 / n as f64));
                (points.len() - 1) as u32
            })
        };
        let mut facets = Vec::new();
        for axis in 0..3 {
            for side in [0, n] {
                for i in 0..n {
                    for j in 0..n {
                        let at = |a: i32, b: i32| {
                            let mut p = [0; 3];
                            p[axis] = side;
                            p[(axis + 1) % 3] = a;
                            p[(axis + 2) % 3] = b;
                            p
                        };
                        let q = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)].map(|p| id(p, &mut points));
                        facets.push(vec![q[0], q[1], q[2]]);
                        facets.push(vec![q[0], q[2], q[3]]);
                    }
                }
            }
        }
        let nb = points.len();
        let mut d = Delaunay::new(&points).unwrap();
        let (locked, rep) = super::super::recover::recover(&mut d, &facets);
        assert!(rep.failed_faces.is_empty());
        let inside = super::super::recover::inside(&mut d, &[], &locked);
        d.keep_only(&inside);
        let r = refine(&mut d, &locked, &Quality::default());
        assert!(r.added > 0, "{r:?}");
        let mut vol = 0.0;
        for t in 0..d.tets.len() {
            if d.alive[t] {
                let p = d.corners(t as u32);
                let (u, v, w) = (sub(p[0], p[3]), sub(p[1], p[3]), sub(p[2], p[3]));
                let six = dot(u, cross(v, w));
                assert!(six > 0.0);
                vol += six / 6.0;
            }
        }
        assert!((vol - 1.0).abs() < 1e-9, "volume {vol}");
        for f in &facets {
            assert!(d.find_face(f[0], f[1], f[2]).is_some());
        }
        // Points added strictly inside.
        for p in &d.points[nb + 4..] {
            assert!(p.iter().all(|&x| x > 0.0 && x < 1.0), "{p:?}");
        }
        assert!(r.bad_left < 30, "{r:?}");
    }
}
