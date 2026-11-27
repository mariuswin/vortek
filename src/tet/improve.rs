//! Slivers out: local changes that raise the smallest dihedral angle.
//!
//! Refinement cannot reach a sliver whose circumcentre lies outside the
//! gap or on its boundary; typically four boundary points close together
//! on a nearly flat stretch of the layer top. What can:
//!
//! - **Edge removal**: the `n` tets round an edge replaced by `2n - 4`
//!   tets on the best triangulation of the ring of points round it (the
//!   3-2 and 4-4 flips are the smallest cases). The best is found by
//!   dynamic programming over the ring (Shewchuk, "Two discrete optimization
//!   algorithms for the topological improvement of tetrahedral meshes").
//! - **Face flips**: two tets on a face replaced by three round the edge
//!   between their far corners (2-3).
//! - **Smoothing**: a point added by the mesher moved towards the middle
//!   of its neighbours; boundary points never move.
//!
//! A change is made only if the smallest dihedral angle of the tets it
//! makes is larger than that of the tets it takes out, and never through
//! the boundary: no boundary face or edge is touched.

use super::delaunay::{Delaunay, NONE};
use super::recover::{edge_key, face_key, Locked};
use super::refine::min_dihedral_deg;

/// What [`improve`] did.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ImproveReport {
    pub edge_removals: usize,
    pub face_flips: usize,
    pub smoothed: usize,
    /// Tets under the angle at the start and at the end.
    pub bad_before: usize,
    pub bad_after: usize,
}

impl Delaunay {
    fn quality(&self, v: [u32; 4]) -> f64 {
        if self.orient_v(v) <= 0.0 {
            return -1.0;
        }
        min_dihedral_deg(v.map(|i| self.points[i as usize]))
    }

    fn orient_v(&self, v: [u32; 4]) -> f64 {
        let p = v.map(|i| &self.points[i as usize]);
        super::predicates::orient(p[0], p[1], p[2], p[3])
    }

    /// The tets round the edge `a`-`b` in order, and the ring of points
    /// round it, oriented so that `[a, b, r[i], r[i + 1]]` is positive;
    /// `None` if the edge is on the boundary of the mesh.
    pub(crate) fn edge_ring(&self, a: u32, b: u32) -> Option<(Vec<u32>, Vec<u32>)> {
        let first = self.star(a).into_iter().find(|&t| self.tets[t as usize].v.contains(&b))?;
        let mut tets = vec![first];
        let others = |t: u32| -> [u32; 2] {
            let v = self.tets[t as usize].v;
            let o: Vec<u32> = v.iter().copied().filter(|&x| x != a && x != b).collect();
            [o[0], o[1]]
        };
        let [c, d] = others(first);
        let mut ring = vec![c, d];
        // Across the face opposite `prev`, the next tet has `cur` and a new
        // ring point.
        let (mut t, mut prev, mut cur) = (first, c, d);
        loop {
            let tet = self.tets[t as usize];
            let k = tet.v.iter().position(|&x| x == prev)?;
            let next = tet.n[k];
            if next == NONE {
                return None;
            }
            if next == first {
                break;
            }
            let [x, y] = others(next);
            let new = if x == cur {
                y
            } else if y == cur {
                x
            } else {
                return None;
            };
            tets.push(next);
            if new != ring[0] {
                ring.push(new);
            }
            (prev, cur, t) = (cur, new, next);
            if tets.len() > 64 {
                return None;
            }
        }
        if ring.len() != tets.len() {
            return None;
        }
        if self.orient_v([a, b, ring[0], ring[1]]) < 0.0 {
            ring.reverse();
        }
        Some((tets, ring))
    }

    /// The best replacement for the tets round edge `a`-`b`, and its
    /// quality, by dynamic programming over triangulations of the ring.
    fn remove_edge_plan(&self, a: u32, b: u32, ring: &[u32]) -> Option<(Vec<[u32; 4]>, f64)> {
        let n = ring.len();
        if !(3..=12).contains(&n) {
            return None;
        }
        // Tets for the ring triangle (i, j, k), i < j < k, and their quality.
        let tri = |i: usize, j: usize, k: usize| -> f64 {
            let (x, y, z) = (ring[i], ring[j], ring[k]);
            self.quality([y, x, z, a]).min(self.quality([x, y, z, b]))
        };
        // best[i][j]: the best triangulation of the ring from i to j.
        let mut best = vec![vec![f64::INFINITY; n]; n];
        let mut pick = vec![vec![usize::MAX; n]; n];
        for len in 2..n {
            for i in 0..n - len {
                let j = i + len;
                let mut b = -1.0f64;
                for k in i + 1..j {
                    let q = best[i][k].min(best[k][j]).min(tri(i, k, j));
                    if q > b {
                        b = q;
                        pick[i][j] = k;
                    }
                }
                best[i][j] = b;
            }
        }
        if best[0][n - 1] <= 0.0 {
            return None;
        }
        let mut out = Vec::new();
        let mut stack = vec![(0, n - 1)];
        while let Some((i, j)) = stack.pop() {
            if j < i + 2 {
                continue;
            }
            let k = pick[i][j];
            let (x, y, z) = (ring[i], ring[k], ring[j]);
            out.push([y, x, z, a]);
            out.push([x, y, z, b]);
            stack.push((i, k));
            stack.push((k, j));
        }
        Some((out, best[0][n - 1]))
    }

    fn try_remove_edge(&mut self, a: u32, b: u32, locked: &Locked) -> bool {
        if locked.edges.contains(&edge_key(a, b)) {
            return false;
        }
        let Some((tets, ring)) = self.edge_ring(a, b) else { return false };
        let old = tets.iter().map(|&t| self.quality(self.tets[t as usize].v)).fold(f64::INFINITY, f64::min);
        let Some((new, q)) = self.remove_edge_plan(a, b, &ring) else { return false };
        q > old + 1e-9 && self.replace(&tets, &new, locked)
    }

    fn try_flip23(&mut self, t: u32, k: usize, locked: &Locked) -> bool {
        let tet = self.tets[t as usize];
        let u = tet.n[k];
        if u == NONE {
            return false;
        }
        let f: Vec<u32> = (0..4).filter(|&i| i != k).map(|i| tet.v[i]).collect();
        if locked.faces.contains(&face_key(f[0], f[1], f[2])) {
            return false;
        }
        let p = tet.v[k];
        let other = self.tets[u as usize].v;
        let Some(&q) = other.iter().find(|x| !f.contains(x)) else { return false };
        let old = self.quality(tet.v).min(self.quality(other));
        let mut new = Vec::new();
        for (x, y) in [(f[0], f[1]), (f[1], f[2]), (f[2], f[0])] {
            let w = if self.orient_v([x, y, p, q]) > 0.0 { [x, y, p, q] } else { [y, x, p, q] };
            new.push(w);
        }
        let q_new = new.iter().map(|&w| self.quality(w)).fold(f64::INFINITY, f64::min);
        q_new > old + 1e-9 && self.replace(&[t, u], &new, locked)
    }

    /// Moves the point `v` (not on the boundary) towards the middle of its
    /// neighbours, if that makes its worst tet better.
    fn try_smooth(&mut self, v: u32) -> bool {
        let star = self.star(v);
        if star.is_empty() {
            return false;
        }
        let worst = |d: &Delaunay| star.iter().map(|&t| d.quality(d.tets[t as usize].v)).fold(f64::INFINITY, f64::min);
        let old = worst(self);
        let mut nb: Vec<u32> = star.iter().flat_map(|&t| self.tets[t as usize].v).filter(|&x| x != v).collect();
        nb.sort_unstable();
        nb.dedup();
        let mut m = [0.0; 3];
        for &x in &nb {
            for k in 0..3 {
                m[k] += self.points[x as usize][k] / nb.len() as f64;
            }
        }
        let here = self.points[v as usize];
        for f in [1.0, 0.5, 0.25, 0.1] {
            self.points[v as usize] = [0, 1, 2].map(|k| here[k] + f * (m[k] - here[k]));
            if worst(self) > old + 1e-9 {
                return true;
            }
        }
        self.points[v as usize] = here;
        false
    }
}

/// Improves the tets of `d` with a dihedral angle under `min_deg`, in up
/// to `sweeps` passes. Points from `movable` on may be moved.
pub fn improve(d: &mut Delaunay, locked: &Locked, movable: usize, min_deg: f64, sweeps: usize) -> ImproveReport {
    let mut report = ImproveReport::default();
    let bad = |d: &Delaunay| -> Vec<(u32, [u32; 4])> {
        (0..d.tets.len() as u32)
            .filter(|&t| d.alive[t as usize] && d.quality(d.tets[t as usize].v) < min_deg)
            .map(|t| (t, d.tets[t as usize].v))
            .collect()
    };
    let mut list = bad(d);
    report.bad_before = list.len();
    for _ in 0..sweeps {
        let mut changed = 0;
        for &(t, v) in &list {
            if !d.alive[t as usize] || d.tets[t as usize].v != v || d.quality(v) >= min_deg {
                continue;
            }
            let mut done = false;
            for (i, j) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
                if d.try_remove_edge(v[i], v[j], locked) {
                    report.edge_removals += 1;
                    done = true;
                    break;
                }
            }
            if !done {
                for k in 0..4 {
                    if d.try_flip23(t, k, locked) {
                        report.face_flips += 1;
                        done = true;
                        break;
                    }
                }
            }
            if !done {
                for &x in &v {
                    if x as usize >= movable && d.try_smooth(x) {
                        report.smoothed += 1;
                        done = true;
                        break;
                    }
                }
            }
            changed += done as usize;
        }
        list = bad(d);
        if changed == 0 {
            break;
        }
    }
    report.bad_after = list.len();
    report
}
