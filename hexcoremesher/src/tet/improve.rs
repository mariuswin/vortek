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
use super::recover::{edge_key, Locked};
use super::refine::min_dihedral_deg;
use crate::geom::{dot, sub};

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
        if self.is_boundary_face(t, k, &locked.faces) {
            return false;
        }
        let f: Vec<u32> = (0..4).filter(|&i| i != k).map(|i| tet.v[i]).collect();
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

/// What [`straighten_runs`] did.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RunReport {
    /// Boundary edges whose dual face leaned more than the threshold, before
    /// and after; the worst lean before and after, in degrees.
    pub bad_before: usize,
    pub bad_after: usize,
    pub worst_before: f64,
    pub worst_after: f64,
    pub flips: usize,
}

impl Delaunay {
    /// The tets round the boundary edge `a`-`b`, in order from one boundary
    /// face to the other, with the third corners of those two faces; `None`
    /// if the edge has tets all round it.
    pub(crate) fn edge_run(&self, a: u32, b: u32) -> Option<(Vec<u32>, u32, u32)> {
        let first = self.star(a).into_iter().find(|&t| self.tets[t as usize].v.contains(&b))?;
        let others = |t: u32| -> [u32; 2] {
            let v = self.tets[t as usize].v;
            let mut o = [0; 2];
            let mut n = 0;
            for x in v {
                if x != a && x != b {
                    o[n] = x;
                    n += 1;
                }
            }
            o
        };
        // From `first`, away from corner `from`: the tets met, and the third
        // corner of the boundary face where it stops.
        let walk = |from: u32| -> Option<(Vec<u32>, u32)> {
            let (mut t, mut came) = (first, from);
            let mut seq = Vec::new();
            for _ in 0..256 {
                let tet = self.tets[t as usize];
                let k = tet.v.iter().position(|&x| x == came)?;
                let [x, y] = others(t);
                let ahead = if x == came { y } else { x };
                let nb = tet.n[k];
                if nb == NONE {
                    return Some((seq, ahead));
                }
                if nb == first {
                    return None;
                }
                seq.push(nb);
                (t, came) = (nb, ahead);
            }
            None
        };
        let [c, d] = others(first);
        let (fwd, end_fwd) = walk(c)?;
        let (bwd, end_bwd) = walk(d)?;
        let mut run: Vec<u32> = bwd.into_iter().rev().collect();
        run.push(first);
        run.extend(fwd);
        Some((run, end_bwd, end_fwd))
    }

    /// How far the dual face of the boundary edge `a`-`b` leans against the
    /// edge, in degrees: the polygon of the edge's midpoint, the centroid of
    /// the boundary face at one end of its run, the tets' centroids, and the
    /// boundary face at the other end (as `dual.rs` builds it).
    pub(crate) fn run_tilt(&self, a: u32, b: u32) -> Option<f64> {
        let (run, s, e) = self.edge_run(a, b)?;
        let p = |i: u32| self.points[i as usize];
        let mean = |ps: &[[f64; 3]]| {
            let n = ps.len() as f64;
            [0, 1, 2].map(|k| ps.iter().map(|q| q[k]).sum::<f64>() / n)
        };
        let m = mean(&[p(a), p(b)]);
        let mut poly = vec![mean(&[p(a), p(b), p(s)])];
        for &t in &run {
            poly.push(mean(&self.tets[t as usize].v.map(p)));
        }
        poly.push(mean(&[p(a), p(b), p(e)]));
        let mut area = [0.0; 3];
        let mut prev = m;
        for q in poly.iter().chain(std::iter::once(&m)) {
            let (u, v) = (sub(prev, m), sub(*q, m));
            area = [area[0] + u[1] * v[2] - u[2] * v[1], area[1] + u[2] * v[0] - u[0] * v[2], area[2] + u[0] * v[1] - u[1] * v[0]];
            prev = *q;
        }
        let edge = sub(p(b), p(a));
        let c = dot(area, edge).abs() / (dot(area, area).sqrt() * dot(edge, edge).sqrt());
        c.is_finite().then(|| c.clamp(-1.0, 1.0).acos().to_degrees())
    }

    /// The worst lean of the boundary edges among the edges of `tets`.
    fn worst_run_tilt(&self, tets: &[[u32; 4]], locked: &Locked) -> f64 {
        let mut worst = 0.0f64;
        let mut seen: crate::HashSet<(u32, u32)> = crate::HashSet::default();
        for v in tets {
            for i in 0..4 {
                for j in i + 1..4 {
                    let e = edge_key(v[i], v[j]);
                    if locked.edges.contains(&e) && seen.insert(e) {
                        worst = worst.max(self.run_tilt(e.0, e.1).unwrap_or(0.0));
                    }
                }
            }
        }
        worst
    }

    /// Replaces `old` (tets) by `new` if the boundary edges round them lean
    /// less afterwards and the tets do not get much worse; otherwise puts
    /// them back. Returns whether the change stayed.
    fn try_for_runs(&mut self, old: &[u32], new: &[[u32; 4]], locked: &Locked, floor_deg: f64) -> bool {
        let old_v: Vec<[u32; 4]> = old.iter().map(|&t| self.tets[t as usize].v).collect();
        let q_old = old_v.iter().map(|&v| self.quality(v)).fold(f64::INFINITY, f64::min);
        let q_new = new.iter().map(|&v| self.quality(v)).fold(f64::INFINITY, f64::min);
        if q_new < q_old.min(floor_deg) {
            return false;
        }
        let mut all = old_v.clone();
        all.extend_from_slice(new);
        let before = self.worst_run_tilt(&all, locked);
        if !self.replace(old, new, locked) {
            return false;
        }
        let after = self.worst_run_tilt(&all, locked);
        if after < before - 0.1 {
            return true;
        }
        let made = self.last_new.clone();
        let back = self.replace(&made, &old_v, locked);
        debug_assert!(back, "undoing a flip");
        false
    }
}

/// Flips round the boundary edges whose dual face leans more than
/// `threshold_deg` against them. In a gap much thinner than its edges are
/// long the tets round a boundary edge are flat and reach along it; the
/// face through their centroids then lies almost in the boundary, and the
/// quality pass later cannot stand it up again by moving points (pyramid
/// failures where an Ahmed stilt meets the body). Tried: 2-3 flips and edge
/// removals among the tets round the edge; kept if the worst lean round
/// them goes down and no tet gets worse than `floor_deg` (or than the worst
/// it replaces).
pub fn straighten_runs(d: &mut Delaunay, locked: &Locked, threshold_deg: f64, floor_deg: f64) -> RunReport {
    let mut report = RunReport::default();
    let mut edges: Vec<(f64, (u32, u32))> =
        locked.edges.iter().filter_map(|&(a, b)| d.run_tilt(a, b).map(|t| (t, (a, b)))).filter(|x| x.0 > threshold_deg).collect();
    edges.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap().then(x.1.cmp(&y.1)));
    report.bad_before = edges.len();
    report.worst_before = edges.first().map_or(0.0, |x| x.0);
    for &(_, (a, b)) in &edges {
        for _ in 0..8 {
            if d.run_tilt(a, b).is_none_or(|t| t <= threshold_deg) {
                break;
            }
            let Some((run, _, _)) = d.edge_run(a, b) else { break };
            let mut done = false;
            'candidates: for &t in &run {
                if !d.alive[t as usize] {
                    continue;
                }
                let v = d.tets[t as usize].v;
                for (i, j) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
                    let (x, y) = (v[i], v[j]);
                    if locked.edges.contains(&edge_key(x, y)) {
                        continue;
                    }
                    let Some((tets, ring)) = d.edge_ring(x, y) else { continue };
                    let Some((new, _)) = d.remove_edge_plan(x, y, &ring) else { continue };
                    if d.try_for_runs(&tets, &new, locked, floor_deg) {
                        done = true;
                        break 'candidates;
                    }
                }
                for k in 0..4 {
                    let u = d.tets[t as usize].n[k];
                    if u == NONE {
                        continue;
                    }
                    if d.is_boundary_face(t, k, &locked.faces) {
                        continue;
                    }
                    let f: Vec<u32> = (0..4).filter(|&i| i != k).map(|i| v[i]).collect();
                    let p = v[k];
                    let Some(&q) = d.tets[u as usize].v.iter().find(|x| !f.contains(x)) else { continue };
                    let new: Vec<[u32; 4]> = [(f[0], f[1]), (f[1], f[2]), (f[2], f[0])]
                        .iter()
                        .map(|&(x, y)| if d.orient_v([x, y, p, q]) > 0.0 { [x, y, p, q] } else { [y, x, p, q] })
                        .collect();
                    if new.iter().any(|&w| d.orient_v(w) <= 0.0) {
                        continue;
                    }
                    if d.try_for_runs(&[t, u], &new, locked, floor_deg) {
                        done = true;
                        break 'candidates;
                    }
                }
            }
            if !done {
                break;
            }
            report.flips += 1;
        }
    }
    if std::env::var_os("HCM_TETDEBUG").is_some() {
        let mut worst: Vec<(f64, (u32, u32))> = locked.edges.iter().filter_map(|&(a, b)| d.run_tilt(a, b).map(|t| (t, (a, b)))).filter(|x| x.0 > 85.0).collect();
        worst.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap());
        for &(tilt, (a, b)) in worst.iter().take(3) {
            let (run, s, e) = d.edge_run(a, b).unwrap();
            let p = |i: u32| d.points[i as usize];
            eprintln!("run {a}-{b} leans {tilt:.1}: a {:.5?} b {:.5?}, ends {s} {:.5?} and {e} {:.5?}", p(a), p(b), p(s), p(e));
            for t in run {
                let o: Vec<u32> = d.tets[t as usize].v.iter().copied().filter(|&x| x != a && x != b).collect();
                eprintln!("   tet with {} {:.5?} and {} {:.5?}, {:.1} deg", o[0], p(o[0]), o[1], p(o[1]), d.quality(d.tets[t as usize].v));
            }
        }
    }
    let left: Vec<f64> = locked.edges.iter().filter_map(|&(a, b)| d.run_tilt(a, b)).filter(|&t| t > threshold_deg).collect();
    report.bad_after = left.len();
    report.worst_after = left.iter().copied().fold(0.0, f64::max);
    report
}
