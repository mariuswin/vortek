//! Deciding what is inside the geometry and what is not.
//!
//! The octree asks this for every leaf, so it has to be cheap and it has to
//! be right at the edges. Plan (see docs/DESIGN.md): a few rays per point in
//! fixed directions, majority vote, and if the vote is close treat the point
//! as unreliable instead of guessing. Unreliable points near the surface do
//! not matter much, those cells get cut anyway, but a wrong answer in the
//! middle of the domain would put a hole in the mesh.

use crate::bvh::TriangleBvh;

/// The ray directions the vote uses. Fixed on purpose: deterministic and no
/// random number generator to thread through the whole pipeline.
///
/// They are deliberately not axis aligned. An axis aligned ray slides along
/// flat faces of boxy geometry, and shared edges are the classic source of
/// double counted crossings.
const RAY_DIRS: [[f64; 3]; 5] = [
    [0.3176, 0.6423, 0.6983],
    [-0.8021, 0.2834, 0.5241],
    [0.4891, -0.7355, 0.4692],
    [-0.4373, -0.3801, 0.8155],
    [0.6211, 0.5122, -0.5934],
];

/// What the oracle thinks about a point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    Inside,
    Outside,
    /// Rays disagreed, or too many of them passed close to an edge. Happens
    /// mostly for points right on the surface.
    Ambiguous,
}

pub struct InsideOracle {
    bvh: TriangleBvh,
    /// Distance below which a hit is considered "grazing" and the ray is not
    /// counted. Scaled by the surface size at build time.
    graze_eps: f64,
}

impl InsideOracle {
    pub fn new(bvh: TriangleBvh) -> Self {
        let graze_eps = 1e-9;
        Self { bvh, graze_eps }
    }

    /// Build from a surface, picking a tolerance from its size.
    pub fn from_surface(surface: &crate::stl::TriSurface) -> Self {
        let bvh = TriangleBvh::build(surface);
        let diag = surface
            .bbox()
            .map(|b| {
                let d = [b.max[0] - b.min[0], b.max[1] - b.min[1], b.max[2] - b.min[2]];
                (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
            })
            .unwrap_or(1.0);
        Self {
            bvh,
            graze_eps: 1e-6 * diag.max(1e-12),
        }
    }

    pub fn bvh(&self) -> &TriangleBvh {
        &self.bvh
    }

    /// Majority vote over the fixed ray directions.
    pub fn classify(&self, p: [f64; 3]) -> Side {
        if self.bvh.is_empty() {
            return Side::Outside;
        }
        let mut inside = 0;
        let mut outside = 0;
        for d in RAY_DIRS.iter() {
            if self.ray_crossings_parity(p, *d) {
                inside += 1;
            } else {
                outside += 1;
            }
        }
        // Two of five disagreeing is too close to call: on a real surface
        // this is where rays graze edges. Caller decides, the octree treats
        // it as a cut cell.
        if inside == 0 {
            Side::Outside
        } else if outside == 0 {
            Side::Inside
        } else {
            Side::Ambiguous
        }
    }

    /// True if the ray crosses the surface an odd number of times.
    fn ray_crossings_parity(&self, origin: [f64; 3], dir: [f64; 3]) -> bool {
        // Offset the origin slightly backwards along the ray so points that
        // sit exactly on a face do not count that face as a crossing.
        let back = crate::geom::scale(dir, -self.graze_eps);
        let o = crate::geom::add(origin, back);
        self.bvh.count_ray_hits(o, dir) % 2 == 1
    }

    pub fn is_inside(&self, p: [f64; 3]) -> bool {
        self.classify(p) == Side::Inside
    }
}

/// A point in the fluid of a closed surface: inside it, as far from the
/// wall as `samples` pseudo-random points in its bounding box can find (the
/// same points every time). In a surface with pieces nested in each other
/// (a box round a body) "inside" counts crossings, so it is the space
/// between them. `None` if no sample was clearly inside: the surface is
/// not closed, or the fluid is too thin to hit. Returns the point and its
/// distance to the wall, a lower bound on how thick the fluid is.
pub fn find_fluid_point(surface: &crate::stl::TriSurface, samples: usize) -> Option<([f64; 3], f64)> {
    let oracle = InsideOracle::from_surface(surface);
    let bb = surface.bbox()?;
    let mut seed = 0x2545_F491_4F6C_DD1Du64;
    let mut rnd = || {
        seed ^= seed >> 12;
        seed ^= seed << 25;
        seed ^= seed >> 27;
        (seed.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut best: Option<([f64; 3], f64)> = None;
    for _ in 0..samples {
        let p = [0, 1, 2].map(|i| bb.min[i] + (0.02 + 0.96 * rnd()) * (bb.max[i] - bb.min[i]));
        if oracle.classify(p) != Side::Inside {
            continue;
        }
        let d = oracle.bvh().closest_point(p).map_or(0.0, |h| h.dist2);
        if best.map_or(true, |(_, b)| d > b) {
            best = Some((p, d));
        }
    }
    best.map(|(p, d)| (p, d.sqrt()))
}

/// Turn every connected piece of a closed surface so that its normals point
/// into the fluid (where `InsideOracle` says inside: inside an outer
/// surface, outside the bodies within it). Layers grow along the normals.
/// Each piece is decided at its largest triangles, from a point just off
/// them. Returns how many pieces were turned.
pub fn orient_into_fluid(s: &mut crate::stl::TriSurface) -> usize {
    use crate::geom::{add, cross, norm, scale, sub};
    let oracle = InsideOracle::from_surface(s);
    let n = s.points.len();
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    for t in &s.tris {
        for k in 1..3 {
            let (a, b) = (find(&mut parent, t[0] as usize), find(&mut parent, t[k] as usize));
            parent[a] = b;
        }
    }
    let mut pieces: crate::HashMap<usize, Vec<usize>> = crate::HashMap::default();
    for (i, t) in s.tris.iter().enumerate() {
        pieces.entry(find(&mut parent, t[0] as usize)).or_default().push(i);
    }
    let mut keys: Vec<usize> = pieces.keys().copied().collect();
    keys.sort_unstable();
    let mut turned = 0;
    for k in keys {
        let mut tris = pieces[&k].clone();
        let area = |t: usize| {
            let [a, b, c] = s.triangle(t);
            norm(cross(sub(b, a), sub(c, a)))
        };
        tris.sort_by(|&x, &y| area(y).partial_cmp(&area(x)).unwrap());
        // Votes from the largest few triangles; ambiguous ones abstain.
        let (mut into, mut away) = (0, 0);
        for &t in tris.iter().take(7) {
            let [a, b, c] = s.triangle(t);
            let nrm = cross(sub(b, a), sub(c, a));
            let l = norm(nrm);
            if l == 0.0 {
                continue;
            }
            let centre = scale(add(add(a, b), c), 1.0 / 3.0);
            let off = 0.05 * l.sqrt();
            match oracle.classify(add(centre, scale(nrm, off / l))) {
                Side::Inside => into += 1,
                Side::Outside => away += 1,
                Side::Ambiguous => {}
            }
        }
        if away > into {
            for &t in &pieces[&k] {
                s.tris[t].swap(1, 2);
            }
            turned += 1;
        }
    }
    turned
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stl::TriSurface;

    /// Closed unit cube from 0..1, all twelve triangles, outward winding.
    fn unit_cube_surface() -> TriSurface {
        let corners = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        let quads = [
            [0, 3, 2, 1], // z = 0, outward -z
            [4, 5, 6, 7], // z = 1, outward +z
            [0, 1, 5, 4], // y = 0, outward -y
            [2, 3, 7, 6], // y = 1, outward +y
            [0, 4, 7, 3], // x = 0, outward -x
            [1, 2, 6, 5], // x = 1, outward +x
        ];
        let mut tris = Vec::new();
        for q in quads.iter() {
            tris.push([q[0] as u32, q[1] as u32, q[2] as u32]);
            tris.push([q[0] as u32, q[2] as u32, q[3] as u32]);
        }
        TriSurface {
            points: corners.to_vec(),
            tris,
        }
    }

    #[test]
    fn cube_inside_outside() {
        let oracle = InsideOracle::from_surface(&unit_cube_surface());
        assert_eq!(oracle.classify([0.5, 0.5, 0.5]), Side::Inside);
        assert_eq!(oracle.classify([0.1, 0.9, 0.3]), Side::Inside);
        assert_eq!(oracle.classify([2.0, 0.5, 0.5]), Side::Outside);
        assert_eq!(oracle.classify([-0.5, -0.5, -0.5]), Side::Outside);
    }

    #[test]
    fn cube_is_robust_away_from_faces() {
        // Points near faces and edges but not on them must still vote
        // clearly; this is the case that eats naive ray casting.
        let oracle = InsideOracle::from_surface(&unit_cube_surface());
        for p in [
            [0.001, 0.5, 0.5],
            [0.999, 0.5, 0.5],
            [0.5, 0.5, 0.001],
            [0.001, 0.001, 0.001],
            [0.999, 0.999, 0.999],
        ] {
            assert_eq!(oracle.classify(p), Side::Inside, "point {p:?}");
        }
    }

    #[test]
    fn empty_surface_is_all_outside() {
        let oracle = InsideOracle::from_surface(&TriSurface::default());
        assert_eq!(oracle.classify([0.0; 3]), Side::Outside);
    }
}
