//! Boundary recovery: the gap's facets restored in the Delaunay mesh of
//! its points, without adding points on them.
//!
//! The Delaunay mesh of the boundary points already has almost all of the
//! boundary: on the reference cases every core polygon, and all but 0.05 to
//! 1.7 percent of the layer-top and wall triangles. What is missing is a
//! sparse, local repair:
//!
//! - **A missing edge** `ab`: the tets the segment passes through are
//!   taken out, and the hole is filled again as a star from `a` (or `b`),
//!   which has the edge. If that star is not valid, the hole grows by the
//!   tets behind the faces `a` cannot see, and it is tried again. This
//!   adds no points, and restores most edges.
//! - **What is still missing**, as patches: the missing triangles, joined
//!   across the edges the mesh lacks. The tets meeting a patch are taken
//!   out; the patch's rim cuts the hole's boundary in two, one piece on
//!   each side, and each side closes up with the patch into a polyhedron.
//!   Each is filled as a star from one of its corners or, failing that,
//!   from a point added inside it; if no candidate sees a side whole, the
//!   hole grows on that side by the tets behind the faces the best one
//!   cannot see. Edges on a nearly flat stretch of the surface, with
//!   points close by on both sides, need this: a star from an end of the
//!   edge would be flat on one side or the other.
//!
//! Every replacement is checked before it is made, exactly: positive tets
//! only; every face of a new tet either on the hole's boundary, on the
//! side the old tet was, or shared with one other new tet on its other
//! side; every boundary face used once; no recovered edge or face and no
//! point lost. Positive tets glued like that tile the hole exactly once.
//! A replacement that fails a check is dropped and the next variant tried.

use super::delaunay::{Delaunay, NONE, Tet};
use super::predicates::orient;
use crate::{HashMap, HashSet};

pub fn face_key(a: u32, b: u32, c: u32) -> [u32; 3] {
    let mut k = [a, b, c];
    k.sort_unstable();
    k
}

pub fn edge_key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// The corners of face `k` of a tet: all but corner `k`.
fn face_of(v: [u32; 4], k: usize) -> [u32; 3] {
    let mut f = [0; 3];
    let mut n = 0;
    for (i, &x) in v.iter().enumerate() {
        if i != k {
            f[n] = x;
            n += 1;
        }
    }
    f
}

/// Face `k` of the positive tet `v`, ordered so that its corner `k` sees
/// it clockwise: `[f0, f1, f2, v[k]]` is positive too.
fn oriented_face(v: [u32; 4], k: usize) -> [u32; 3] {
    match k {
        0 => [v[1], v[3], v[2]],
        1 => [v[0], v[2], v[3]],
        2 => [v[0], v[3], v[1]],
        _ => [v[0], v[1], v[2]],
    }
}

/// Edges and faces that later changes must keep.
#[derive(Default, Debug)]
pub struct Locked {
    pub edges: HashSet<(u32, u32)>,
    pub faces: HashSet<[u32; 3]>,
}

/// What recovery did.
#[derive(Default, Debug, Clone, PartialEq, Eq)]
pub struct RecoveryReport {
    pub segments_missing: usize,
    pub segments_recovered: usize,
    pub faces_missing: usize,
    pub faces_recovered: usize,
    pub steiner_points: usize,
    /// Segments and faces that could not be recovered.
    pub failed_segments: Vec<(u32, u32)>,
    pub failed_faces: Vec<[u32; 3]>,
}

impl Delaunay {
    fn pt(&self, i: u32) -> &[f64; 3] {
        &self.points[i as usize]
    }

    fn orient4(&self, v: [u32; 4]) -> f64 {
        orient(self.pt(v[0]), self.pt(v[1]), self.pt(v[2]), self.pt(v[3]))
    }

    /// Replaces the tets `cavity` by tets with the corners `new`, if that is
    /// a valid local change (see the module notes); returns whether it was
    /// made.
    pub fn replace(&mut self, cavity: &[u32], new: &[[u32; 4]], locked: &Locked) -> bool {
        self.try_replace(cavity, new, locked).is_ok()
    }

    /// [`Delaunay::replace`], saying which check failed.
    pub fn try_replace(&mut self, cavity: &[u32], new: &[[u32; 4]], locked: &Locked) -> Result<(), &'static str> {
        if new.iter().any(|&w| self.orient4(w) <= 0.0) {
            return Err("a tet that is not positive");
        }
        let in_cavity: HashSet<u32> = cavity.iter().copied().collect();
        // The hole's boundary: each face with the tet outside it (and the
        // cavity tet inside, to repoint the outside one).
        let mut boundary: HashMap<[u32; 3], (u32, u32, u32)> = HashMap::default();
        let mut internal: Vec<[u32; 3]> = Vec::new();
        let (mut cav_edges, mut cav_points): (HashSet<(u32, u32)>, HashSet<u32>) = Default::default();
        for &t in cavity {
            let tet = self.tets[t as usize];
            for k in 0..4 {
                let nb = tet.n[k];
                let f = face_of(tet.v, k);
                let key = face_key(f[0], f[1], f[2]);
                if nb != NONE && in_cavity.contains(&nb) {
                    internal.push(key);
                } else if boundary.insert(key, (nb, t, tet.v[k])).is_some() {
                    return Err("a boundary face twice");
                }
                cav_points.insert(tet.v[k]);
                for j in k + 1..4 {
                    cav_edges.insert(edge_key(tet.v[k], tet.v[j]));
                }
            }
        }
        // Every face of the new tets is either a boundary face (once) or
        // shared with exactly one other new tet.
        enum Link {
            Outside(u32, u32),
            Inside(usize, usize),
        }
        let mut links: Vec<(usize, usize, Link)> = Vec::with_capacity(4 * new.len());
        let mut open: HashMap<[u32; 3], (usize, usize)> = HashMap::default();
        let mut used: HashSet<[u32; 3]> = HashSet::default();
        let (mut new_faces, mut new_edges, mut new_points): (HashSet<[u32; 3]>, HashSet<(u32, u32)>, HashSet<u32>) =
            Default::default();
        for (i, w) in new.iter().enumerate() {
            for k in 0..4 {
                let f = face_of(*w, k);
                let key = face_key(f[0], f[1], f[2]);
                new_faces.insert(key);
                new_points.insert(w[k]);
                for j in k + 1..4 {
                    new_edges.insert(edge_key(w[k], w[j]));
                }
                if let Some(&(nb, old, old_apex)) = boundary.get(&key) {
                    if !used.insert(key) {
                        return Err("a boundary face used twice");
                    }
                    // On the hole's side of the face, as the old tet was.
                    let mut q = *w;
                    q[k] = old_apex;
                    if self.orient4(q) <= 0.0 {
                        return Err("a new tet outside the hole");
                    }
                    links.push((i, k, Link::Outside(nb, old)));
                } else if let Some((j, kk)) = open.remove(&key) {
                    // Two new tets on either side of the face they share.
                    let mut q = *w;
                    q[k] = new[j][kk];
                    if self.orient4(q) >= 0.0 {
                        return Err("two new tets on the same side of a face");
                    }
                    links.push((i, k, Link::Inside(j, kk)));
                } else {
                    open.insert(key, (i, k));
                }
            }
        }
        if !open.is_empty() {
            return Err("faces of new tets left unmatched");
        }
        if used.len() != boundary.len() {
            return Err("boundary faces not covered");
        }
        // Nothing lost: points, locked edges and faces.
        if !cav_points.iter().all(|p| new_points.contains(p)) {
            return Err("a point lost");
        }
        if internal.iter().any(|f| locked.faces.contains(f) && !new_faces.contains(f)) {
            return Err("a locked face lost");
        }
        if cav_edges.iter().any(|e| locked.edges.contains(e) && !new_edges.contains(e)) {
            return Err("a locked edge lost");
        }
        // Make it so.
        let ids: Vec<u32> = new.iter().map(|&v| self.new_tet(Tet { v, n: [NONE; 4] })).collect();
        for (i, k, link) in links {
            match link {
                Link::Outside(nb, old) => {
                    self.tets[ids[i] as usize].n[k] = nb;
                    if nb != NONE {
                        for m in 0..4 {
                            if self.tets[nb as usize].n[m] == old {
                                self.tets[nb as usize].n[m] = ids[i];
                            }
                        }
                    }
                }
                Link::Inside(j, kk) => {
                    self.tets[ids[i] as usize].n[k] = ids[j];
                    self.tets[ids[j] as usize].n[kk] = ids[i];
                }
            }
        }
        for &t in cavity {
            self.kill_tet(t);
        }
        // `kill_tet` freed the cavity's slots after the new tets took
        // theirs; refresh the corners' tets in case one pointed at the hole.
        for &id in &ids {
            for v in self.tets[id as usize].v {
                self.vtet[v as usize] = id;
            }
        }
        self.last_new = ids;
        Ok(())
    }

    /// The tets the open segment `a`-`b` meets anywhere but at its ends:
    /// through a face, an edge or along a face it lies in. Exact.
    fn segment_cavity(&self, a: u32, b: u32) -> Vec<u32> {
        let (pa, pb) = (*self.pt(a), *self.pt(b));
        let meets_face = |f: [u32; 3]| -> bool {
            let [x, y, z] = f.map(|i| *self.pt(i));
            let (oa, ob) = (orient(&x, &y, &z, &pa), orient(&x, &y, &z, &pb));
            if oa != 0.0 || ob != 0.0 {
                // Crossing the plane strictly between the ends, inside the
                // closed triangle.
                if oa * ob >= 0.0 {
                    return false;
                }
                let o = [orient(&pa, &pb, &x, &y), orient(&pa, &pb, &y, &z), orient(&pa, &pb, &z, &x)];
                return o.iter().all(|&v| v >= 0.0) || o.iter().all(|&v| v <= 0.0);
            }
            // The segment lies in the face's plane: does it cross one of
            // its edges? Orientations seen from a point off the plane.
            let n = {
                let u = [y[0] - x[0], y[1] - x[1], y[2] - x[2]];
                let v = [z[0] - x[0], z[1] - x[1], z[2] - x[2]];
                [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
            };
            let q = [x[0] + n[0], x[1] + n[1], x[2] + n[2]];
            let o2 = |p: &[f64; 3], r: &[f64; 3], s: &[f64; 3]| orient(&q, p, r, s);
            [(x, y), (y, z), (z, x)].iter().any(|(u, v)| {
                let (d1, d2) = (o2(&pa, &pb, u), o2(&pa, &pb, v));
                let (d3, d4) = (o2(u, v, &pa), o2(u, v, &pb));
                d1 * d2 < 0.0 && d3 * d4 < 0.0
            })
        };
        let meets = |t: u32| -> bool {
            let v = self.tets[t as usize].v;
            (0..4).any(|k| meets_face(face_of(v, k)))
        };
        let mut cav: Vec<u32> = self.star(a).into_iter().filter(|&t| meets(t)).collect();
        let mut seen: HashSet<u32> = cav.iter().copied().collect();
        let mut i = 0;
        while i < cav.len() {
            let t = self.tets[cav[i] as usize];
            i += 1;
            for nb in t.n {
                if nb != NONE && seen.insert(nb) && meets(nb) {
                    cav.push(nb);
                }
            }
        }
        cav
    }

    /// The tets for the hole `cavity` as a star from `apex`: every
    /// boundary face that does not have the apex, with the apex.
    fn star_fill(&self, cavity: &HashSet<u32>, apex: u32) -> Vec<[u32; 4]> {
        let mut out = Vec::new();
        for &t in cavity {
            let tet = self.tets[t as usize];
            for k in 0..4 {
                let nb = tet.n[k];
                if (nb == NONE || !cavity.contains(&nb)) && !face_of(tet.v, k).contains(&apex) {
                    let mut w = tet.v;
                    w[k] = apex;
                    out.push(w);
                }
            }
        }
        out
    }

    /// Adds the tets behind the boundary faces of `cavity` that `apex`
    /// does not see (and that are not locked); returns whether it grew.
    fn grow(&self, cavity: &mut HashSet<u32>, apex: u32, locked: &Locked) -> bool {
        let mut add = Vec::new();
        for &t in cavity.iter() {
            let tet = self.tets[t as usize];
            for k in 0..4 {
                let nb = tet.n[k];
                let f = face_of(tet.v, k);
                if nb == NONE || cavity.contains(&nb) || f.contains(&apex) || locked.faces.contains(&face_key(f[0], f[1], f[2])) {
                    continue;
                }
                let mut w = tet.v;
                w[k] = apex;
                if self.orient4(w) <= 0.0 {
                    add.push(nb);
                }
            }
        }
        let before = cavity.len();
        cavity.extend(add);
        cavity.len() > before
    }

    /// Restores the edge `a`-`b`; returns whether the mesh has it now.
    pub fn recover_segment(&mut self, a: u32, b: u32, locked: &Locked) -> bool {
        if self.has_edge(a, b) {
            return true;
        }
        let seed = self.segment_cavity(a, b);
        if seed.is_empty() {
            return false;
        }
        let debug = std::env::var("HCM_TETDEBUG").is_ok();
        for apex in [a, b] {
            let mut cav: HashSet<u32> = seed.iter().copied().collect();
            for round in 0..12 {
                let new = self.star_fill(&cav, apex);
                let list: Vec<u32> = cav.iter().copied().collect();
                match self.try_replace(&list, &new, locked) {
                    Ok(()) if self.has_edge(a, b) => return true,
                    Ok(()) => {
                        if debug {
                            eprintln!("segment {a}-{b} apex {apex} round {round}: replaced but no edge");
                        }
                        return false;
                    }
                    Err(e) => {
                        if debug {
                            eprintln!("segment {a}-{b} apex {apex} round {round}: {} tets, {e}", cav.len());
                        }
                    }
                }
                if !self.grow(&mut cav, apex, locked) {
                    break;
                }
            }
        }
        false
    }

    /// The tets whose inside meets a patch of triangles: an edge of theirs
    /// crosses one of them, or one of the patch's edges the mesh lacks
    /// passes through them.
    fn patch_cavity(&self, tris: &[[u32; 3]], missing: &[(u32, u32)]) -> Vec<u32> {
        let crosses = |t: u32| -> bool {
            let v = self.tets[t as usize].v;
            tris.iter().any(|tri| {
                let [x, y, z] = tri.map(|k| self.pt(k));
                let s = v.map(|i| orient(x, y, z, self.pt(i)));
                if !(s.iter().any(|&w| w > 0.0) && s.iter().any(|&w| w < 0.0)) {
                    return false;
                }
                (0..4).any(|i| {
                    (i + 1..4).any(|j| {
                        s[i] * s[j] < 0.0 && {
                            let (p, r) = (self.pt(v[i]), self.pt(v[j]));
                            let o = [orient(p, r, x, y), orient(p, r, y, z), orient(p, r, z, x)];
                            o.iter().all(|&w| w >= 0.0) || o.iter().all(|&w| w <= 0.0)
                        }
                    })
                })
            })
        };
        let mut in_cav: HashSet<u32> = HashSet::default();
        let mut tested: HashSet<u32> = HashSet::default();
        let mut cav = Vec::new();
        for &(a, b) in missing {
            for t in self.segment_cavity(a, b) {
                if in_cav.insert(t) {
                    cav.push(t);
                }
            }
        }
        for tri in tris {
            for &v in tri {
                for t in self.star(v) {
                    if !in_cav.contains(&t) && tested.insert(t) && crosses(t) {
                        in_cav.insert(t);
                        cav.push(t);
                    }
                }
            }
        }
        let mut i = 0;
        while i < cav.len() {
            let t = cav[i];
            i += 1;
            for nb in self.tets[t as usize].n {
                if nb != NONE && !in_cav.contains(&nb) && tested.insert(nb) && crosses(nb) {
                    in_cav.insert(nb);
                    cav.push(nb);
                }
            }
        }
        cav
    }

    /// Restores a patch of triangles, joined by edges the mesh may lack:
    /// the tets meeting it are taken out, the patch splits their hole in
    /// two, and each side is filled as a star from one of its corners or
    /// from a point added inside it.
    pub fn recover_patch(&mut self, tris: &[[u32; 3]], locked: &Locked, report: &mut RecoveryReport) -> Result<(), &'static str> {
        if tris.iter().all(|t| self.find_face(t[0], t[1], t[2]).is_some()) {
            return Ok(());
        }
        // The patch oriented consistently, so that one side is "below"
        // every triangle of it.
        let mut by_edge: HashMap<(u32, u32), Vec<usize>> = HashMap::default();
        for (i, t) in tris.iter().enumerate() {
            for j in 0..3 {
                by_edge.entry(edge_key(t[j], t[(j + 1) % 3])).or_default().push(i);
            }
        }
        if by_edge.values().any(|v| v.len() > 2) {
            return Err("a patch edge with more than two triangles");
        }
        let mut tri: Vec<[u32; 3]> = tris.to_vec();
        let mut done = vec![false; tri.len()];
        let mut queue = vec![0];
        done[0] = true;
        while let Some(i) = queue.pop() {
            let t = tri[i];
            for j in 0..3 {
                let (a, b) = (t[j], t[(j + 1) % 3]);
                for &o in &by_edge[&edge_key(a, b)] {
                    if o == i {
                        continue;
                    }
                    // `o` must run the edge the other way, b to a.
                    let u = tri[o];
                    let same = (0..3).any(|k| u[k] == a && u[(k + 1) % 3] == b);
                    if done[o] {
                        if same {
                            return Err("a patch that cannot be oriented");
                        }
                    } else {
                        if same {
                            tri[o] = [u[1], u[0], u[2]];
                        }
                        done[o] = true;
                        queue.push(o);
                    }
                }
            }
        }
        if done.iter().any(|d| !d) {
            return Err("a patch in pieces");
        }
        let missing: Vec<(u32, u32)> = by_edge.keys().filter(|e| !self.has_edge(e.0, e.1)).copied().collect();
        if missing.iter().any(|e| by_edge[e].len() < 2) {
            return Err("a missing edge on the patch's rim");
        }
        let mut cav = self.patch_cavity(&tri, &missing);
        if cav.is_empty() {
            return Err("nothing meets the patch");
        }
        // A side no one point sees whole grows by the tets behind the faces
        // the best candidate cannot see, and it is tried again.
        for _ in 0..8 {
            match self.fill_patch(&tri, &by_edge, &cav, locked, report) {
                Ok(()) => return Ok(()),
                Err(PatchFail::Grow(more)) => {
                    for t in more {
                        if !cav.contains(&t) {
                            cav.push(t);
                        }
                    }
                }
                Err(PatchFail::Give(e)) => return Err(e),
            }
        }
        Err("no apex for one side, however grown")
    }

    /// [`Delaunay::recover_patch`] for one hole `cav` around the oriented
    /// patch `tri`.
    fn fill_patch(
        &mut self,
        tri: &[[u32; 3]],
        by_edge: &HashMap<(u32, u32), Vec<usize>>,
        cav: &[u32],
        locked: &Locked,
        report: &mut RecoveryReport,
    ) -> Result<(), PatchFail> {
        let in_cav: HashSet<u32> = cav.iter().copied().collect();
        // The hole's boundary faces, in the pieces the patch's edges cut
        // them into: there must be two, one on each side.
        let mut faces: Vec<(u32, usize, [u32; 3])> = Vec::new();
        for &t in cav {
            let tet = self.tets[t as usize];
            for k in 0..4 {
                if tet.n[k] == NONE || !in_cav.contains(&tet.n[k]) {
                    faces.push((t, k, face_of(tet.v, k)));
                }
            }
        }
        let mut across: HashMap<(u32, u32), Vec<usize>> = HashMap::default();
        for (i, f) in faces.iter().enumerate() {
            for j in 0..3 {
                let e = edge_key(f.2[j], f.2[(j + 1) % 3]);
                if !by_edge.contains_key(&e) {
                    across.entry(e).or_default().push(i);
                }
            }
        }
        let mut side = vec![usize::MAX; faces.len()];
        let mut sides = 0;
        for s in 0..faces.len() {
            if side[s] != usize::MAX {
                continue;
            }
            side[s] = sides;
            let mut stack = vec![s];
            while let Some(i) = stack.pop() {
                let f = faces[i].2;
                for j in 0..3 {
                    if let Some(next) = across.get(&edge_key(f[j], f[(j + 1) % 3])) {
                        for &o in next {
                            if side[o] == usize::MAX {
                                side[o] = sides;
                                stack.push(o);
                            }
                        }
                    }
                }
            }
            sides += 1;
        }
        if sides != 2 {
            return Err(PatchFail::Give("the patch does not cut its hole in two"));
        }
        // Which way round the patch goes into each side's tets: side `s`
        // and the patch must close into one surface, so along a rim edge
        // the side's face there and the patch triangle run opposite ways.
        // `below[s]`: the side's apex sees the patch's triangles as
        // oriented in `tri` clockwise, i.e. `[t0, t1, t2, apex]` positive.
        let mut below: [Option<bool>; 2] = [None, None];
        for (i, &(t, k, _)) in faces.iter().enumerate() {
            let f = oriented_face(self.tets[t as usize].v, k);
            for j in 0..3 {
                let (u, v) = (f[j], f[(j + 1) % 3]);
                let Some(on) = by_edge.get(&edge_key(u, v)) else { continue };
                if on.len() != 1 {
                    continue;
                }
                let p = tri[on[0]];
                let same = (0..3).any(|m| p[m] == u && p[(m + 1) % 3] == v);
                // The face is seen clockwise from inside the hole, as the
                // apex must see the patch's triangle; opposite ways round
                // the edge means `tri`'s order.
                let want = !same;
                match below[side[i]] {
                    None => below[side[i]] = Some(want),
                    Some(w) if w != want => return Err(PatchFail::Give("the sides do not close up with the patch")),
                    _ => {}
                }
            }
        }
        let (Some(b0), Some(b1)) = (below[0], below[1]) else {
            return Err(PatchFail::Give("a side that does not reach the patch's rim"));
        };
        if b0 == b1 {
            return Err(PatchFail::Give("both sides on the same side of the patch"));
        }
        // The tets for side `s` as a star from the point `id`.
        let star = |d: &Delaunay, s: usize, id: u32| -> Option<Vec<[u32; 4]>> {
            let mut out = Vec::new();
            for (i, &(t, k, f)) in faces.iter().enumerate() {
                if side[i] != s || f.contains(&id) {
                    continue;
                }
                let mut w = d.tets[t as usize].v;
                w[k] = id;
                if d.orient4(w) <= 0.0 {
                    return None;
                }
                out.push(w);
            }
            for t in tri {
                if t.contains(&id) {
                    continue;
                }
                let w = if below[s] == Some(true) { [t[0], t[1], t[2], id] } else { [t[1], t[0], t[2], id] };
                if d.orient4(w) <= 0.0 {
                    return None;
                }
                out.push(w);
            }
            Some(out)
        };
        // Candidate apexes per side: its corners, then points between the
        // patch and the side's corners, then points off the patch along
        // its normal.
        let (centre, normal, size) = {
            let (mut c, mut n, mut area, mut len, mut edges) = ([0.0; 3], [0.0; 3], 0.0, 0.0, 0);
            for t in tri {
                let [x, y, z] = t.map(|i| *self.pt(i));
                let u = [y[0] - x[0], y[1] - x[1], y[2] - x[2]];
                let v = [z[0] - x[0], z[1] - x[1], z[2] - x[2]];
                let m = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
                let a = 0.5 * (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt();
                for k in 0..3 {
                    c[k] += a * (x[k] + y[k] + z[k]) / 3.0;
                    n[k] += m[k];
                }
                area += a;
                for (p, q) in [(x, y), (y, z), (z, x)] {
                    len += ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
                    edges += 1;
                }
            }
            let nn = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt().max(f64::MIN_POSITIVE);
            (c.map(|x| x / area.max(f64::MIN_POSITIVE)), n.map(|x| x / nn), len / edges as f64)
        };
        let on_patch: HashSet<u32> = tri.iter().flatten().copied().collect();
        // Per side, the first apexes that work: corners, then new points.
        enum Apex {
            Corner(u32),
            New([f64; 3]),
        }
        let mut found: [Vec<Apex>; 2] = Default::default();
        // What keeps a point from seeing side `s`: the tets behind the
        // faces it does not see, or `None` if the patch or a locked face
        // is in the way.
        let blocked = |d: &Delaunay, s: usize, id: u32| -> Option<Vec<u32>> {
            for t in tri {
                if t.contains(&id) {
                    continue;
                }
                let w = if below[s] == Some(true) { [t[0], t[1], t[2], id] } else { [t[1], t[0], t[2], id] };
                if d.orient4(w) <= 0.0 {
                    return None;
                }
            }
            let mut out = Vec::new();
            for (i, &(t, k, f)) in faces.iter().enumerate() {
                if side[i] != s || f.contains(&id) {
                    continue;
                }
                let tet = d.tets[t as usize];
                let mut w = tet.v;
                w[k] = id;
                if d.orient4(w) <= 0.0 {
                    if tet.n[k] == NONE || locked.faces.contains(&face_key(f[0], f[1], f[2])) {
                        return None;
                    }
                    out.push(tet.n[k]);
                }
            }
            Some(out)
        };
        let mut grow: Option<Vec<u32>> = None;
        for s in 0..2 {
            let mut best: Option<Vec<u32>> = None;
            let mut consider = |b: Option<Vec<u32>>| {
                if let Some(b) = b {
                    if best.as_ref().is_none_or(|x| b.len() < x.len()) {
                        best = Some(b);
                    }
                }
            };
            let mut corners: Vec<u32> = Vec::new();
            for (i, f) in faces.iter().enumerate() {
                if side[i] == s {
                    for &x in &f.2 {
                        if !corners.contains(&x) {
                            corners.push(x);
                        }
                    }
                }
            }
            for &v in &corners {
                if found[s].len() < 2 && star(self, s, v).is_some() {
                    found[s].push(Apex::Corner(v));
                }
            }
            if !found[s].is_empty() {
                continue;
            }
            for &v in &corners {
                consider(blocked(self, s, v));
            }
            let off: Vec<u32> = corners.iter().copied().filter(|v| !on_patch.contains(v)).collect();
            let mut m = [0.0; 3];
            for &v in &off {
                for k in 0..3 {
                    m[k] += self.pt(v)[k] / off.len().max(1) as f64;
                }
            }
            let mut points = Vec::new();
            if !off.is_empty() {
                for f in [0.5, 0.25, 0.1, 0.75, 0.03] {
                    points.push([0, 1, 2].map(|k| centre[k] + f * (m[k] - centre[k])));
                }
            }
            // `below` is the side the normal points away from (a, b, c
            // counterclockwise seen from where the normal points).
            let sign = if below[s] == Some(true) { -1.0 } else { 1.0 };
            for f in [0.3, 0.1, 0.03, 1.0, 0.01] {
                points.push([0, 1, 2].map(|k| centre[k] + sign * f * size * normal[k]));
            }
            for p in points {
                let id = self.add_point(p);
                let ok = star(self, s, id).is_some();
                if !ok {
                    consider(blocked(self, s, id));
                }
                self.points.pop();
                self.vtet.pop();
                if ok && found[s].len() < 2 {
                    found[s].push(Apex::New(p));
                }
            }
            if found[s].is_empty() {
                match best {
                    Some(b) if !b.is_empty() => grow.get_or_insert_with(Vec::new).extend(b),
                    _ => return Err(PatchFail::Give("no apex for one side")),
                }
            }
        }
        if let Some(g) = grow {
            return Err(PatchFail::Grow(g));
        }
        let mut last = "no apex for one side";
        for a in &found[0] {
            for b in &found[1] {
                let mut added = 0;
                let mut id = |d: &mut Delaunay, x: &Apex| match *x {
                    Apex::Corner(v) => v,
                    Apex::New(p) => {
                        added += 1;
                        d.add_point(p)
                    }
                };
                let (ia, ib) = (id(self, a), id(self, b));
                let mut new = star(self, 0, ia).expect("checked");
                new.extend(star(self, 1, ib).expect("checked"));
                match self.try_replace(cav, &new, locked) {
                    Ok(()) => {
                        report.steiner_points += added;
                        return Ok(());
                    }
                    Err(e) => {
                        last = e;
                        for _ in 0..added {
                            self.points.pop();
                            self.vtet.pop();
                        }
                    }
                }
            }
        }
        Err(PatchFail::Give(last))
    }
}

/// Why [`Delaunay::fill_patch`] did not fill: grow the hole by these tets,
/// or give up.
enum PatchFail {
    Grow(Vec<u32>),
    Give(&'static str),
}

/// Triangles of a convex polygon, by cutting off ears with the best
/// smallest angle; collinear points (hanging nodes) are allowed.
pub fn triangulate(points: &[[f64; 3]], poly: &[u32]) -> Vec<[u32; 3]> {
    let mut left: Vec<u32> = poly.to_vec();
    let mut out = Vec::new();
    let angle = |a: [f64; 3], b: [f64; 3], c: [f64; 3]| -> f64 {
        let u = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
        let v = [c[0] - b[0], c[1] - b[1], c[2] - b[2]];
        let dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        let x = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt().atan2(dot)
    };
    while left.len() > 3 {
        let n = left.len();
        let mut best = (0, -1.0);
        for i in 0..n {
            let (a, b, c) = (left[(i + n - 1) % n], left[i], left[(i + 1) % n]);
            let (pa, pb, pc) = (points[a as usize], points[b as usize], points[c as usize]);
            // An ear at a collinear point would be flat.
            let m = angle(pa, pb, pc).min(angle(pb, pc, pa)).min(angle(pc, pa, pb));
            if angle(pa, pb, pc) < std::f64::consts::PI - 1e-9 && m > best.1 {
                best = (i, m);
            }
        }
        let i = best.0;
        out.push([left[(i + n - 1) % n], left[i], left[(i + 1) % n]]);
        left.remove(i);
    }
    out.push([left[0], left[1], left[2]]);
    out
}

/// Restores `facets` (polygons by point index) in `d`: every facet tiled
/// by tet faces. Returns what must stay from now on, and a report.
pub fn recover(d: &mut Delaunay, facets: &[Vec<u32>]) -> (Locked, RecoveryReport) {
    let mut report = RecoveryReport::default();
    let mut locked = Locked::default();
    // The faces the mesh has now, to see which facets it tiles already.
    let mut faces: HashSet<[u32; 3]> = HashSet::default();
    for (t, tet) in d.tets.iter().enumerate() {
        if d.alive[t] {
            for k in 0..4 {
                let f = face_of(tet.v, k);
                faces.insert(face_key(f[0], f[1], f[2]));
            }
        }
    }
    let area = |p: &[[f64; 3]], a: u32, b: u32, c: u32| {
        let (a, b, c) = (p[a as usize], p[b as usize], p[c as usize]);
        let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let x = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        0.5 * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
    };
    // The triangles each facet needs: those that tile it now, if any do,
    // else a triangulation of our own.
    let mut need: Vec<[u32; 3]> = Vec::new();
    for f in facets {
        if f.len() == 3 {
            need.push([f[0], f[1], f[2]]);
            continue;
        }
        let whole: f64 = (1..f.len() - 1).map(|i| area(&d.points, f[0], f[i], f[i + 1])).sum();
        let mut tiles = Vec::new();
        let mut tiled = 0.0;
        for i in 0..f.len() {
            for j in i + 1..f.len() {
                for k in j + 1..f.len() {
                    if faces.contains(&face_key(f[i], f[j], f[k])) {
                        tiles.push([f[i], f[j], f[k]]);
                        tiled += area(&d.points, f[i], f[j], f[k]);
                    }
                }
            }
        }
        if (tiled - whole).abs() <= 1e-9 * whole {
            need.extend(tiles);
        } else {
            need.extend(triangulate(&d.points, f));
        }
    }
    for t in &need {
        for i in 0..3 {
            locked.edges.insert(edge_key(t[i], t[(i + 1) % 3]));
        }
    }
    let need_keys: HashSet<[u32; 3]> = need.iter().map(|t| face_key(t[0], t[1], t[2])).collect();
    // What the mesh has, by one pass over its tets; between passes only
    // what was missing is asked about, by local searches.
    let (mut have_faces, mut have_edges) = present(d, &need_keys, &locked.edges);
    report.segments_missing = locked.edges.len() - have_edges.len();
    report.faces_missing = need.iter().filter(|t| !faces.contains(&face_key(t[0], t[1], t[2]))).count();
    for t in &need {
        if faces.contains(&face_key(t[0], t[1], t[2])) {
            locked.faces.insert(face_key(t[0], t[1], t[2]));
        }
    }
    // Edges as stars from an end, then what is still missing as patches
    // of triangles joined by missing edges; a few rounds, in case a repair
    // undid another.
    let mut edges: Vec<(u32, u32)> = locked.edges.iter().copied().collect();
    edges.sort_unstable();
    let debug = std::env::var("HCM_TETDEBUG").is_ok();
    for _ in 0..3 {
        for &(a, b) in &edges {
            if !have_edges.contains(&(a, b)) && !d.has_edge(a, b) {
                d.recover_segment(a, b, &locked);
            }
        }
        let missing: Vec<[u32; 3]> = need
            .iter()
            .filter(|t| !have_faces.contains(&face_key(t[0], t[1], t[2])) && d.find_face(t[0], t[1], t[2]).is_none())
            .copied()
            .collect();
        let mut by_edge: HashMap<(u32, u32), Vec<usize>> = HashMap::default();
        for (i, t) in missing.iter().enumerate() {
            for j in 0..3 {
                by_edge.entry(edge_key(t[j], t[(j + 1) % 3])).or_default().push(i);
            }
        }
        let mut done = vec![false; missing.len()];
        for i in 0..missing.len() {
            if done[i] {
                continue;
            }
            let mut patch = vec![missing[i]];
            done[i] = true;
            let mut k = 0;
            while k < patch.len() {
                let t = patch[k];
                k += 1;
                for j in 0..3 {
                    let e = edge_key(t[j], t[(j + 1) % 3]);
                    if d.has_edge(e.0, e.1) {
                        continue;
                    }
                    for &o in &by_edge[&e] {
                        if !done[o] {
                            done[o] = true;
                            patch.push(missing[o]);
                        }
                    }
                }
            }
            match d.recover_patch(&patch, &locked, &mut report) {
                Ok(()) => {
                    for t in &patch {
                        locked.faces.insert(face_key(t[0], t[1], t[2]));
                    }
                }
                Err(e) => {
                    if debug {
                        eprintln!("patch of {} triangles {:?}: {e}", patch.len(), &patch[..patch.len().min(4)]);
                    }
                }
            }
        }
        // Faces a segment's repair brought back count as well.
        (have_faces, have_edges) = present(d, &need_keys, &locked.edges);
        locked.faces.extend(have_faces.iter().copied());
        report.failed_segments = edges.iter().filter(|e| !have_edges.contains(e)).copied().collect();
        report.failed_faces = need.iter().map(|t| face_key(t[0], t[1], t[2])).filter(|k| !have_faces.contains(k)).collect();
        if report.failed_segments.is_empty() && report.failed_faces.is_empty() {
            break;
        }
    }
    report.segments_recovered = report.segments_missing - report.failed_segments.len();
    report.faces_recovered = report.faces_missing - report.failed_faces.len();
    (locked, report)
}

/// Which of `faces` and `edges` the mesh has, by one pass over its tets.
fn present(d: &Delaunay, faces: &HashSet<[u32; 3]>, edges: &HashSet<(u32, u32)>) -> (HashSet<[u32; 3]>, HashSet<(u32, u32)>) {
    let mut f_out: HashSet<[u32; 3]> = HashSet::default();
    let mut e_out: HashSet<(u32, u32)> = HashSet::default();
    for (t, tet) in d.tets.iter().enumerate() {
        if !d.alive[t] {
            continue;
        }
        let v = tet.v;
        for k in 0..4 {
            let f = face_of(v, k);
            let key = face_key(f[0], f[1], f[2]);
            if faces.contains(&key) {
                f_out.insert(key);
            }
        }
        for i in 0..4 {
            for j in i + 1..4 {
                let e = edge_key(v[i], v[j]);
                if edges.contains(&e) {
                    e_out.insert(e);
                }
            }
        }
    }
    (f_out, e_out)
}

/// The tets inside the gap: everything the far points or a hole point
/// reaches without crossing a locked face is outside.
pub fn inside(d: &mut Delaunay, holes: &[[f64; 3]], locked: &Locked) -> Vec<u32> {
    let mut out = vec![false; d.tets.len()];
    let mut stack: Vec<u32> = (0..d.tets.len() as u32)
        .filter(|&t| d.alive[t as usize] && d.tets[t as usize].v.iter().any(|&v| d.is_far(v)))
        .collect();
    for h in holes {
        stack.push(d.locate(h));
    }
    while let Some(t) = stack.pop() {
        if out[t as usize] {
            continue;
        }
        out[t as usize] = true;
        let tet = d.tets[t as usize];
        for k in 0..4 {
            let nb = tet.n[k];
            let f = face_of(tet.v, k);
            if nb != NONE && !out[nb as usize] && !locked.faces.contains(&face_key(f[0], f[1], f[2])) {
                stack.push(nb);
            }
        }
    }
    (0..d.tets.len() as u32).filter(|&t| d.alive[t as usize] && !out[t as usize]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Six times the volume of a positive tet.
    fn volume6(p: &[[f64; 3]], v: [u32; 4]) -> f64 {
        let [a, b, c, d] = v.map(|i| p[i as usize]);
        let s = |x: [f64; 3], y: [f64; 3]| [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
        let (u, w, z) = (s(a, d), s(b, d), s(c, d));
        u[0] * (w[1] * z[2] - w[2] * z[1]) - u[1] * (w[0] * z[2] - w[2] * z[0]) + u[2] * (w[0] * z[1] - w[1] * z[0])
    }

    /// The unit cube's surface as twelve triangles, the diagonal of each
    /// face chosen by `flip`, and some points inside.
    fn cube(flip: bool) -> (Vec<[f64; 3]>, Vec<Vec<u32>>) {
        let mut p: Vec<[f64; 3]> = (0..8).map(|i| [(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64]).collect();
        p.extend([[0.3, 0.4, 0.5], [0.7, 0.6, 0.2], [0.5, 0.2, 0.8], [0.2, 0.8, 0.3]]);
        let quads = [[0u32, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
        let mut facets = Vec::new();
        for q in quads {
            if flip {
                facets.push(vec![q[0], q[1], q[2]]);
                facets.push(vec![q[0], q[2], q[3]]);
            } else {
                facets.push(vec![q[1], q[2], q[3]]);
                facets.push(vec![q[1], q[3], q[0]]);
            }
        }
        (p, facets)
    }

    #[test]
    fn the_cube_surface_whichever_the_diagonals() {
        for flip in [false, true] {
            let (p, facets) = cube(flip);
            let mut d = Delaunay::new(&p).unwrap();
            let (locked, report) = recover(&mut d, &facets);
            assert!(report.failed_segments.is_empty() && report.failed_faces.is_empty(), "{report:?}");
            for f in &facets {
                assert!(d.find_face(f[0], f[1], f[2]).is_some(), "{f:?} missing");
            }
            // Inside: exactly the cube's volume, positive tets only.
            let tets = inside(&mut d, &[], &locked);
            let vol: f64 = tets.iter().map(|&t| volume6(&d.points, d.tets[t as usize].v) / 6.0).sum();
            assert!((vol - 1.0).abs() < 1e-9, "flip {flip}: volume {vol} {report:?}");
            assert!(tets.iter().all(|&t| d.orient4(d.tets[t as usize].v) > 0.0));
        }
    }

    #[test]
    fn convex_polygons_with_hanging_nodes() {
        // A square with points on two of its edges.
        let p = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.5, 0.0]];
        let tris = triangulate(&p, &[0, 1, 2, 3, 4, 5]);
        assert_eq!(tris.len(), 4);
        let area: f64 = tris
            .iter()
            .map(|t| {
                let (a, b, c) = (p[t[0] as usize], p[t[1] as usize], p[t[2] as usize]);
                0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs()
            })
            .collect::<Vec<_>>()
            .iter()
            .inspect(|&&a| assert!(a > 1e-12, "a flat triangle"))
            .sum();
        assert!((area - 1.0).abs() < 1e-12);
    }
}

