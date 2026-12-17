//! Delaunay tetrahedralisation, built by inserting points one by one
//! (Bowyer and Watson).
//!
//! Each new point is located by walking from tet to tet towards it; the
//! tets whose circumsphere contains it (the cavity) are removed and the
//! hole is filled with tets from its boundary faces to the point. All
//! decisions use the exact predicates, with ties broken by symbolic
//! perturbation, so the result is the unique Delaunay mesh of a slightly
//! perturbed point set: no flat tets, also on a regular grid.
//!
//! Four far-away points around everything start it off and are removed at
//! the end, with every tet that uses them.
//!
//! Points go in in a biased randomised order (rounds of doubling size,
//! each sorted along a space-filling curve): random enough to keep the
//! cavities small, local enough to keep the walks short. The order is
//! fixed, so the same input gives the same mesh.

use super::predicates::{insphere_sos, orient};

pub const NONE: u32 = u32::MAX;

/// A tet: four corners with `orient(v0, v1, v2, v3) > 0`, and across the
/// face opposite each corner, the neighbouring tet (or [`NONE`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Tet {
    pub v: [u32; 4],
    pub n: [u32; 4],
}

#[derive(Debug, Clone, PartialEq)]
pub enum DelaunayError {
    /// Two input points at the same place.
    Duplicate(u32, u32),
    /// A cavity that did not see its point from every side; cannot happen
    /// with exact predicates, so it means a bug.
    Inconsistent(u32),
}

impl std::fmt::Display for DelaunayError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DelaunayError::Duplicate(a, b) => write!(f, "points {a} and {b} coincide"),
            DelaunayError::Inconsistent(p) => write!(f, "inserting point {p} left an inconsistent cavity"),
        }
    }
}

impl std::error::Error for DelaunayError {}

#[derive(Clone)]
pub struct Delaunay {
    /// The input points, then the four far-away ones.
    pub points: Vec<[f64; 3]>,
    pub tets: Vec<Tet>,
    pub alive: Vec<bool>,
    /// Per point, a live tet that has it as a corner.
    pub vtet: Vec<u32>,
    free: Vec<u32>,
    hint: u32,
    n_input: usize,
    rng: u64,
    /// Per tet: `2 * pass` if tested outside the cavity of insertion
    /// number `pass`, `2 * pass + 1` if inside.
    stamp: Vec<u64>,
    pass: u64,
    // Buffers kept between insertions.
    cavity: Vec<u32>,
    boundary: Vec<(u32, usize)>,
    open_edges: Vec<((u32, u32), u32, usize)>,
    /// The tets the last local replacement made (`recover::try_replace`).
    pub(crate) last_new: Vec<u32>,
    /// Only the gap's tets are left (`Delaunay::keep_only`): every boundary
    /// face, and only those, has no tet behind it.
    pub(crate) trimmed: bool,
}

impl Delaunay {
    /// The Delaunay tetrahedralisation of `points`, the four far-away
    /// points still in (see [`Delaunay::without_far_points`]).
    pub fn new(points: &[[f64; 3]]) -> Result<Delaunay, DelaunayError> {
        let n = points.len();
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in points {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        if n == 0 {
            lo = [0.0; 3];
            hi = [1.0; 3];
        }
        let c = [0, 1, 2].map(|k| 0.5 * (lo[k] + hi[k]));
        // Far enough that no circumsphere of tets near the hull reaches
        // them, short of four nearly coplanar points a billionth of the
        // size apart; the predicates are exact at any distance.
        let s = (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max).max(1e-30) * 1e9;
        let mut all = points.to_vec();
        // A big tet round the box: its corners far out in four directions.
        all.push([c[0] - s, c[1] - s, c[2] - s]);
        all.push([c[0] + 3.0 * s, c[1] - s, c[2] - s]);
        all.push([c[0] - s, c[1] + 3.0 * s, c[2] - s]);
        all.push([c[0] - s, c[1] - s, c[2] + 3.0 * s]);
        let far = [n as u32, n as u32 + 1, n as u32 + 2, n as u32 + 3];
        let mut v = far;
        if orient(&all[v[0] as usize], &all[v[1] as usize], &all[v[2] as usize], &all[v[3] as usize]) < 0.0 {
            v.swap(0, 1);
        }
        let mut d = Delaunay {
            points: all,
            tets: vec![Tet { v, n: [NONE; 4] }],
            alive: vec![true],
            vtet: vec![0; n + 4],
            free: Vec::new(),
            hint: 0,
            n_input: n,
            rng: 0x9e37_79b9_7f4a_7c15,
            stamp: vec![0],
            pass: 0,
            cavity: Vec::new(),
            boundary: Vec::new(),
            open_edges: Vec::new(),
            last_new: Vec::new(),
            trimmed: false,
        };
        for p in insertion_order(points) {
            d.insert(p)?;
        }
        Ok(d)
    }

    pub(crate) fn next_random(&mut self) -> u64 {
        self.rng ^= self.rng << 13;
        self.rng ^= self.rng >> 7;
        self.rng ^= self.rng << 17;
        self.rng
    }

    fn p(&self, i: u32) -> &[f64; 3] {
        &self.points[i as usize]
    }

    /// Is the point `p` strictly inside the circumsphere of tet `t`
    /// (perturbed, so never on it)?
    pub fn in_circumsphere(&self, t: u32, p: u32) -> bool {
        let v = self.tets[t as usize].v;
        insphere_sos([self.p(v[0]), self.p(v[1]), self.p(v[2]), self.p(v[3]), self.p(p)], [v[0], v[1], v[2], v[3], p]) > 0.0
    }

    /// A tet that contains point `p` (inside or on its boundary), found by
    /// walking from the last tet made. Each step crosses a face the point
    /// lies beyond; the faces are tried from a random one on, which keeps
    /// the walk from going round in circles.
    pub fn locate(&mut self, p: &[f64; 3]) -> u32 {
        let mut t = self.hint;
        if !self.alive[t as usize] {
            t = self.alive.iter().position(|&a| a).expect("a live tet") as u32;
        }
        'walk: loop {
            let tet = self.tets[t as usize];
            let start = (self.next_random() % 4) as usize;
            for k in 0..4 {
                let i = (start + k) % 4;
                let mut q = tet.v.map(|v| self.p(v));
                q[i] = p;
                if orient(q[0], q[1], q[2], q[3]) < 0.0 {
                    let next = tet.n[i];
                    if next != NONE {
                        t = next;
                        continue 'walk;
                    }
                }
            }
            return t;
        }
    }

    pub(crate) fn new_tet(&mut self, tet: Tet) -> u32 {
        let i = match self.free.pop() {
            Some(i) => {
                self.tets[i as usize] = tet;
                self.alive[i as usize] = true;
                i
            }
            None => {
                self.tets.push(tet);
                self.alive.push(true);
                self.stamp.push(0);
                (self.tets.len() - 1) as u32
            }
        };
        for v in tet.v {
            self.vtet[v as usize] = i;
        }
        i
    }

    /// Frees a tet's slot; its corners' `vtet` must be set elsewhere.
    pub(crate) fn kill_tet(&mut self, t: u32) {
        self.alive[t as usize] = false;
        self.free.push(t);
    }

    /// A new point, not yet in any tet.
    pub(crate) fn add_point(&mut self, p: [f64; 3]) -> u32 {
        self.points.push(p);
        self.vtet.push(NONE);
        (self.points.len() - 1) as u32
    }

    /// The live tets that have `v` as a corner.
    pub fn star(&self, v: u32) -> Vec<u32> {
        let mut start = self.vtet[v as usize];
        if start == NONE || !self.alive[start as usize] || !self.tets[start as usize].v.contains(&v) {
            match (0..self.tets.len()).find(|&t| self.alive[t] && self.tets[t].v.contains(&v)) {
                Some(t) => start = t as u32,
                None => return Vec::new(),
            }
        }
        let mut out = vec![start];
        let mut i = 0;
        while i < out.len() {
            let t = self.tets[out[i] as usize];
            i += 1;
            for k in 0..4 {
                let nb = t.n[k];
                if t.v[k] != v && nb != NONE && self.tets[nb as usize].v.contains(&v) && !out.contains(&nb) {
                    out.push(nb);
                }
            }
        }
        out
    }

    /// Is `a`-`b` an edge of the mesh?
    pub fn has_edge(&self, a: u32, b: u32) -> bool {
        self.star(a).iter().any(|&t| self.tets[t as usize].v.contains(&b))
    }

    /// A tet with face `a`, `b`, `c`, if the mesh has that face.
    pub fn find_face(&self, a: u32, b: u32, c: u32) -> Option<u32> {
        self.star(a).into_iter().find(|&t| {
            let v = self.tets[t as usize].v;
            v.contains(&b) && v.contains(&c)
        })
    }

    /// Is face `k` of tet `t` one that must stay: on the gap's boundary
    /// (with only the gap left, simply one without a tet behind it), or a
    /// recovered face.
    pub(crate) fn is_boundary_face(&self, t: u32, k: usize, faces: &crate::HashSet<[u32; 3]>) -> bool {
        let tet = &self.tets[t as usize];
        if tet.n[k] == NONE {
            return true;
        }
        if self.trimmed {
            return false;
        }
        let mut f = [0u32; 3];
        let mut m = 0;
        for (i, &x) in tet.v.iter().enumerate() {
            if i != k {
                f[m] = x;
                m += 1;
            }
        }
        f.sort_unstable();
        faces.contains(&f)
    }

    /// Inserts point `p` (an index into `points`).
    pub fn insert(&mut self, p: u32) -> Result<(), DelaunayError> {
        let pp = *self.p(p);
        let start = self.locate(&pp);
        if let Some(&v) = self.tets[start as usize].v.iter().find(|&&v| self.points[v as usize] == pp) {
            return Err(DelaunayError::Duplicate(v, p));
        }
        // The cavity: every tet whose circumsphere holds the point,
        // reached through tets that do. The tet holding it always does.
        self.pass += 1;
        let (outside, inside) = (2 * self.pass, 2 * self.pass + 1);
        let mut cavity = std::mem::take(&mut self.cavity);
        let mut boundary = std::mem::take(&mut self.boundary);
        let mut edges = std::mem::take(&mut self.open_edges);
        cavity.clear();
        boundary.clear();
        edges.clear();
        cavity.push(start);
        self.stamp[start as usize] = inside;
        let mut i = 0;
        while i < cavity.len() {
            let t = cavity[i];
            i += 1;
            for k in 0..4 {
                let nb = self.tets[t as usize].n[k];
                let is_inside = nb != NONE && {
                    let st = self.stamp[nb as usize];
                    if st == inside || st == outside {
                        st == inside
                    } else {
                        let yes = self.in_circumsphere(nb, p);
                        self.stamp[nb as usize] = if yes { inside } else { outside };
                        if yes {
                            cavity.push(nb);
                        }
                        yes
                    }
                };
                if !is_inside {
                    boundary.push((t, k));
                }
            }
        }
        // New tets: every boundary face with the point, which must see it
        // from the inside.
        let mut last = NONE;
        for &(t, k) in &boundary {
            let old = self.tets[t as usize];
            let mut v = old.v;
            v[k] = p;
            let q = v.map(|x| self.p(x));
            if orient(q[0], q[1], q[2], q[3]) <= 0.0 {
                return Err(DelaunayError::Inconsistent(p));
            }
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
            // The three faces through the point join it to the other new
            // tets, matched by the edge of the boundary face they contain.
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
                // Few open edges at a time: a linear search beats hashing.
                match edges.iter().position(|(k2, _, _)| *k2 == key) {
                    Some(at) => {
                        let (_, other, oj) = edges.swap_remove(at);
                        self.tets[nt as usize].n[j] = other;
                        self.tets[other as usize].n[oj] = nt;
                    }
                    None => edges.push((key, nt, j)),
                }
            }
            last = nt;
        }
        // The cavity's slots are freed only now, after the new tets took
        // theirs, so that no new tet overwrites one still being read.
        for &t in &cavity {
            self.alive[t as usize] = false;
        }
        self.free.extend(cavity.iter().copied());
        self.hint = last;
        self.cavity = cavity;
        self.boundary = boundary;
        self.open_edges = edges;
        Ok(())
    }

    pub fn n_input(&self) -> usize {
        self.n_input
    }

    /// Is `v` one of the four far-away points?
    pub fn is_far(&self, v: u32) -> bool {
        (self.n_input..self.n_input + 4).contains(&(v as usize))
    }

    /// The tets that use input points only: the Delaunay mesh of the
    /// input, which fills its convex hull.
    pub fn without_far_points(&self) -> Vec<[u32; 4]> {
        (0..self.tets.len())
            .filter(|&t| self.alive[t] && !self.tets[t].v.iter().any(|&v| self.is_far(v)))
            .map(|t| self.tets[t].v)
            .collect()
    }
}

/// Biased randomised insertion order: points go into rounds by a fixed
/// pseudo-random draw (half of what is left each time, so rounds double in
/// size), and each round is sorted along a Morton curve.
fn insertion_order(points: &[[f64; 3]]) -> Vec<u32> {
    let n = points.len();
    if n == 0 {
        return Vec::new();
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in points {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let size = (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max).max(1e-300);
    let morton = |p: &[f64; 3]| -> u64 {
        let mut key = 0u64;
        let q = [0, 1, 2].map(|k| (((p[k] - lo[k]) / size) * ((1u64 << 21) - 1) as f64) as u64);
        for bit in (0..21).rev() {
            for qk in q {
                key = (key << 1) | ((qk >> bit) & 1);
            }
        }
        key
    };
    // Round of each point: the number of fair coin flips before heads,
    // drawn from a fixed sequence; the largest round goes last.
    let mut seed = 0x2545_f491_4f6c_dd1du64;
    let mut round = vec![0u32; n];
    for r in round.iter_mut() {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        *r = seed.trailing_zeros().min(30);
    }
    let mut order: Vec<u32> = (0..n as u32).collect();
    order.sort_by_key(|&i| (std::cmp::Reverse(round[i as usize]), morton(&points[i as usize]), i));
    order
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tet::predicates::{insphere_sos, orient};

    fn volume(p: &[[f64; 3]], t: [u32; 4]) -> f64 {
        let [a, b, c, d] = t.map(|i| p[i as usize]);
        let s = |x: [f64; 3], y: [f64; 3]| [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
        let (u, v, w) = (s(a, d), s(b, d), s(c, d));
        (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0])) / 6.0
    }

    /// Positive tets (exactly), filling the unit cube, every face shared
    /// with the neighbour that points back, and no point inside any tet's
    /// (perturbed) circumsphere.
    fn check(points: &[[f64; 3]]) -> usize {
        let d = Delaunay::new(points).unwrap();
        let tets = d.without_far_points();
        let total: f64 = tets.iter().map(|&t| volume(points, t)).sum();
        for &t in &tets {
            let q = t.map(|i| &points[i as usize]);
            assert!(orient(q[0], q[1], q[2], q[3]) > 0.0, "a flat or inverted tet {t:?}");
        }
        assert!((total - 1.0).abs() < 1e-9, "volume {total}");
        for (t, tet) in d.tets.iter().enumerate() {
            if !d.alive[t] {
                continue;
            }
            for k in 0..4 {
                let nb = tet.n[k];
                if nb != NONE {
                    assert!(d.alive[nb as usize]);
                    assert_eq!(d.tets[nb as usize].n.iter().filter(|&&x| x == t as u32).count(), 1);
                }
            }
        }
        for (t, tet) in d.tets.iter().enumerate() {
            if !d.alive[t] || tet.v.iter().any(|&v| d.is_far(v)) {
                continue;
            }
            let q = tet.v.map(|v| &d.points[v as usize]);
            for p in 0..points.len() as u32 {
                if tet.v.contains(&p) {
                    continue;
                }
                let s = insphere_sos([q[0], q[1], q[2], q[3], &d.points[p as usize]], [tet.v[0], tet.v[1], tet.v[2], tet.v[3], p]);
                assert!(s < 0.0, "point {p} inside the circumsphere of {:?}", tet.v);
            }
        }
        tets.len()
    }

    fn corners() -> Vec<[f64; 3]> {
        (0..8).map(|i| [(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64]).collect()
    }

    #[test]
    fn random_points_in_a_cube() {
        let mut p = corners();
        let mut seed = 7u64;
        for _ in 0..400 {
            let mut r = || {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                (seed % 1_000_003) as f64 / 1_000_003.0
            };
            p.push([r(), r(), r()]);
        }
        assert!(check(&p) > 1000);
    }

    #[test]
    fn a_regular_grid_full_of_ties() {
        // Every cell's eight corners are cospherical, every face's four
        // coplanar: only the tie-break makes this a valid mesh.
        let n = 6;
        let mut p = Vec::new();
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    p.push([i as f64 / (n - 1) as f64, j as f64 / (n - 1) as f64, k as f64 / (n - 1) as f64]);
                }
            }
        }
        // A cube cut into 5 or 6 tets per cell.
        let tets = check(&p);
        assert!(tets >= 5 * 125, "{tets}");
    }

    #[test]
    fn points_on_a_sphere_and_its_centre() {
        // All cospherical but the centre, plus the cube's corners.
        let mut p = corners();
        for i in 0..12 {
            for j in 0..6 {
                let (a, b) = (i as f64 * std::f64::consts::TAU / 12.0, (j as f64 + 0.5) * std::f64::consts::PI / 6.0);
                p.push([0.5 + 0.4 * b.sin() * a.cos(), 0.5 + 0.4 * b.sin() * a.sin(), 0.5 + 0.4 * b.cos()]);
            }
        }
        p.push([0.5, 0.5, 0.5]);
        check(&p);
    }

    #[test]
    fn duplicates_are_reported() {
        let mut p = corners();
        p.push([0.5, 0.5, 0.5]);
        p.push([0.5, 0.5, 0.5]);
        assert!(matches!(Delaunay::new(&p), Err(DelaunayError::Duplicate(_, _))));
    }

    #[test]
    #[ignore = "timing: cargo test --release -- --ignored --nocapture"]
    fn many_points() {
        let mut p = corners();
        let mut seed = 3u64;
        for _ in 0..300_000 {
            let mut r = || {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                (seed >> 11) as f64 / (1u64 << 53) as f64
            };
            p.push([r(), r(), r()]);
        }
        let t = std::time::Instant::now();
        let d = Delaunay::new(&p).unwrap();
        println!("{} points, {} tets in {:.2?}", p.len(), d.without_far_points().len(), t.elapsed());
    }
}
