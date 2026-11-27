//! The added points made regular, for the dual's sake.
//!
//! The transition cells are the median dual of the tets: the face between
//! the cells of the ends of an edge is the ring of tet centroids round it,
//! and it stands square on the edge when the tets round it are regular.
//! Circumcentres put in one by one give good tets but an irregular point
//! cloud, and the faces lean (on the car, by 14 degrees on average between
//! added points, against 10 for TetGen's mesh).
//!
//! What straightens them is optimal Delaunay smoothing (Chen and Xu;
//! Alliez et al., "Variational tetrahedral meshing", 2005): every added
//! point moves to the volume-weighted mean of the circumcentres of its
//! tets, then flips make the mesh Delaunay again, and that a few times
//! over. Boundary points stay put. A tet with a face on the boundary
//! counts with its centroid instead of its circumcentre, which may lie
//! outside the gap. A move is made only if all the point's tets stay
//! positive.
//!
//! The flips (Lawson's, constrained): a face whose far corner lies in the
//! other tet's circumsphere is flipped, 2-3 if the line between the far
//! corners goes through it, else 3-2 if one of its edges has just three
//! tets round it; never a boundary face or edge.

use super::delaunay::{Delaunay, NONE};
use super::recover::{face_key, Locked};
use super::refine::circumcentre;

/// What [`smooth`] did.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SmoothReport {
    pub rounds: usize,
    pub moved: usize,
    pub flips: usize,
}

fn volume(p: [[f64; 3]; 4]) -> f64 {
    let s = |x: [f64; 3], y: [f64; 3]| [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
    let (u, v, w) = (s(p[0], p[3]), s(p[1], p[3]), s(p[2], p[3]));
    (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0])) / 6.0
}

impl Delaunay {
    fn has_boundary_face(&self, t: u32, locked: &Locked) -> bool {
        let tet = self.tets[t as usize];
        (0..4).any(|k| {
            tet.n[k] == NONE || {
                let f: Vec<u32> = (0..4).filter(|&i| i != k).map(|i| tet.v[i]).collect();
                locked.faces.contains(&face_key(f[0], f[1], f[2]))
            }
        })
    }

    /// Moves `v` towards the volume-weighted mean of its tets'
    /// circumcentres; returns whether it moved.
    fn odt_move(&mut self, v: u32, locked: &Locked) -> bool {
        let star = self.star(v);
        if star.is_empty() {
            return false;
        }
        let (mut sum, mut total) = ([0.0; 3], 0.0);
        for &t in &star {
            let p = self.tets[t as usize].v.map(|i| self.points[i as usize]);
            let w = volume(p);
            let c = if self.has_boundary_face(t, locked) {
                None
            } else {
                circumcentre(p)
            };
            let c = c.unwrap_or_else(|| [0, 1, 2].map(|k| (p[0][k] + p[1][k] + p[2][k] + p[3][k]) / 4.0));
            for k in 0..3 {
                sum[k] += w * c[k];
            }
            total += w;
        }
        if total <= 0.0 {
            return false;
        }
        let target = sum.map(|x| x / total);
        let here = self.points[v as usize];
        for f in [1.0, 0.5, 0.25] {
            self.points[v as usize] = [0, 1, 2].map(|k| here[k] + f * (target[k] - here[k]));
            if star.iter().all(|&t| self.orient_tet(t) > 0.0) {
                return true;
            }
        }
        self.points[v as usize] = here;
        false
    }

    fn orient_tet(&self, t: u32) -> f64 {
        let p = self.tets[t as usize].v.map(|i| &self.points[i as usize]);
        super::predicates::orient(p[0], p[1], p[2], p[3])
    }

    /// Lawson's flips until no face (but boundary ones and those no flip
    /// can mend) has a far corner in the other tet's circumsphere.
    pub fn make_delaunay(&mut self, locked: &Locked) -> usize {
        let mut flips = 0;
        let mut queue: Vec<(u32, [u32; 4])> =
            (0..self.tets.len() as u32).filter(|&t| self.alive[t as usize]).map(|t| (t, self.tets[t as usize].v)).collect();
        let mut budget = 20 * queue.len() + 1000;
        while let Some((t, v)) = queue.pop() {
            if budget == 0 {
                break;
            }
            budget -= 1;
            if !self.alive[t as usize] || self.tets[t as usize].v != v {
                continue;
            }
            for k in 0..4 {
                let nb = self.tets[t as usize].n[k];
                if nb == NONE {
                    continue;
                }
                let f: Vec<u32> = (0..4).filter(|&i| i != k).map(|i| v[i]).collect();
                if locked.faces.contains(&face_key(f[0], f[1], f[2])) {
                    continue;
                }
                let Some(&q) = self.tets[nb as usize].v.iter().find(|x| !f.contains(x)) else { continue };
                if !self.in_circumsphere(t, q) {
                    continue;
                }
                let p = v[k];
                // 2-3: `[f0, f1, f2, p]` is `t` itself when f is taken in
                // the order that keeps it positive.
                let mut face = [0u32; 3];
                let order: [usize; 3] = match k {
                    0 => [1, 3, 2],
                    1 => [0, 2, 3],
                    2 => [0, 3, 1],
                    _ => [0, 1, 2],
                };
                for (i, &o) in order.iter().enumerate() {
                    face[i] = v[o];
                }
                let new: Vec<[u32; 4]> = (0..3).map(|i| [face[i], face[(i + 1) % 3], q, p]).collect();
                let bad: Vec<usize> = (0..3).filter(|&i| self.orient_v4(new[i]) <= 0.0).collect();
                let made = if bad.is_empty() {
                    self.replace(&[t, nb], &new, locked).then(|| self.newest(3))
                } else if bad.len() == 1 {
                    // 3-2 round the edge of the face the line misses.
                    let i = bad[0];
                    let (a, b) = (face[i], face[(i + 1) % 3]);
                    self.flip32(a, b, locked)
                } else {
                    None
                };
                if let Some(ts) = made {
                    flips += 1;
                    for nt in ts {
                        queue.push((nt, self.tets[nt as usize].v));
                    }
                    break;
                }
            }
        }
        flips
    }

    fn orient_v4(&self, v: [u32; 4]) -> f64 {
        let p = v.map(|i| &self.points[i as usize]);
        super::predicates::orient(p[0], p[1], p[2], p[3])
    }

    /// The tets the last replacement made.
    fn newest(&self, _n: usize) -> Vec<u32> {
        self.last_new.clone()
    }

    /// The 3-2 flip round edge `a`-`b`, if it has exactly three tets.
    fn flip32(&mut self, a: u32, b: u32, locked: &Locked) -> Option<Vec<u32>> {
        if locked.edges.contains(&super::recover::edge_key(a, b)) {
            return None;
        }
        let (tets, ring) = self.edge_ring(a, b)?;
        if tets.len() != 3 {
            return None;
        }
        let (x, y, z) = (ring[0], ring[1], ring[2]);
        let new = [[y, x, z, a], [x, y, z, b]];
        if new.iter().any(|&w| self.orient_v4(w) <= 0.0) {
            return None;
        }
        self.replace(&tets, &new, locked).then(|| self.newest(2))
    }
}

/// `rounds` rounds of moving the points from `movable` on, each followed
/// by flips back to Delaunay.
pub fn smooth(d: &mut Delaunay, locked: &Locked, movable: usize, rounds: usize) -> SmoothReport {
    let mut report = SmoothReport { flips: d.make_delaunay(locked), ..Default::default() };
    for _ in 0..rounds {
        let mut moved = 0;
        for v in movable..d.points.len() {
            if d.odt_move(v as u32, locked) {
                moved += 1;
            }
        }
        report.moved += moved;
        report.flips += d.make_delaunay(locked);
        report.rounds += 1;
    }
    report
}
