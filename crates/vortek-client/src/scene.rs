//! What the viewport shows: the case's geometry, triangle by triangle, with
//! the part of each, and the box round it when the flow is outside.

use glam::Vec3;
use vortek_protocol::Geometry;

pub struct Scene {
    /// Three corners per triangle.
    pub corners: Vec<[Vec3; 3]>,
    /// The part of each triangle.
    pub part: Vec<u32>,
    pub part_names: Vec<String>,
    pub min: Vec3,
    pub max: Vec3,
    /// The box the mesher puts round the geometry, if any.
    pub domain_box: Option<(Vec3, Vec3)>,
    /// Parts that enclose the rest (a tunnel round a car): drawn cut away,
    /// only their far side, so that the view looks into them.
    pub outer: Vec<bool>,
    /// What the camera frames: the parts inside an enclosure, or all.
    pub focus: (Vec3, Vec3),
}

/// An edge the view outlines, with the normals of the triangles on either
/// side (the same twice on a border) and the part it belongs to.
pub struct Edge {
    pub a: Vec3,
    pub b: Vec3,
    pub n1: Vec3,
    pub n2: Vec3,
    pub part: u32,
}

/// Triangles meeting at more than this angle make a crease worth a line.
const CREASE_DEG: f32 = 30.0;

/// How a part is drawn.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Show {
    Whole,
    /// Only the faces turned away from the camera.
    FarSide,
    Hidden,
}

impl Scene {
    pub fn new(g: &Geometry) -> Scene {
        let domain_box = g.domain_box;
        let p = |i: u32| Vec3::from_array(g.points[i as usize]);
        let corners: Vec<[Vec3; 3]> = g.triangles.iter().map(|t| [p(t[0]), p(t[1]), p(t[2])]).collect();
        let (mut min, mut max) = (Vec3::splat(f32::INFINITY), Vec3::splat(f32::NEG_INFINITY));
        for c in corners.iter().flatten() {
            min = min.min(*c);
            max = max.max(*c);
        }
        let to = |a: [f64; 3]| Vec3::new(a[0] as f32, a[1] as f32, a[2] as f32);
        // Bounds per part; a part reaching three or more faces of the whole
        // geometry's box encloses the others (only in internal flow: with a
        // box round the geometry, the geometry is what is inside).
        let n = g.parts.len();
        let mut lo = vec![Vec3::splat(f32::INFINITY); n];
        let mut hi = vec![Vec3::splat(f32::NEG_INFINITY); n];
        for (tri, &p) in corners.iter().zip(&g.triangle_part) {
            for c in tri {
                lo[p as usize] = lo[p as usize].min(*c);
                hi[p as usize] = hi[p as usize].max(*c);
            }
        }
        let tol = 1e-4 * (max - min).length();
        // The sides of the whole box a part reaches, by axis.
        let reaches = |p: usize| -> Vec<usize> {
            (0..3)
                .filter(|&k| (lo[p][k] - min[k]).abs() < tol)
                .chain((0..3).filter(|&k| (hi[p][k] - max[k]).abs() < tol))
                .collect()
        };
        // Something to look into: a part off the box's sides, or standing
        // on one (stilts on a floor), but not lying flat in it (an inlet).
        let inside = |p: usize| {
            let r = reaches(p);
            r.len() <= 1 && r.iter().all(|&k| hi[p][k] - lo[p][k] > tol)
        };
        let something_inside = (0..n).any(inside);
        let outer: Vec<bool> =
            (0..n).map(|p| domain_box.is_none() && something_inside && reaches(p).len() >= 3 && !inside(p)).collect();
        let mut focus = (Vec3::splat(f32::INFINITY), Vec3::splat(f32::NEG_INFINITY));
        for p in (0..n).filter(|&p| !outer[p]) {
            focus = (focus.0.min(lo[p]), focus.1.max(hi[p]));
        }
        if !focus.0.is_finite() {
            focus = (min, max);
        }
        Scene {
            corners,
            part: g.triangle_part.clone(),
            part_names: g.parts.clone(),
            min,
            max,
            domain_box: domain_box.map(|(lo, hi)| (to(lo), to(hi))),
            outer,
            focus,
        }
    }

    /// The edges that give the shape away: creases, borders, and where
    /// two parts meet. Triangles of either winding count the same.
    pub fn feature_edges(&self) -> Vec<Edge> {
        let key = |p: Vec3| p.to_array().map(f32::to_bits);
        let mut sides: std::collections::HashMap<([u32; 3], [u32; 3]), Vec<usize>> = Default::default();
        for (t, tri) in self.corners.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (key(tri[k]), key(tri[(k + 1) % 3]));
                sides.entry(if a < b { (a, b) } else { (b, a) }).or_default().push(t);
            }
        }
        let normal = |t: usize| {
            let c = self.corners[t];
            (c[1] - c[0]).cross(c[2] - c[0]).normalize_or_zero()
        };
        let cos = CREASE_DEG.to_radians().cos();
        let mut out = Vec::new();
        for ((a, b), tris) in sides {
            let (a, b) = (Vec3::from_array(a.map(f32::from_bits)), Vec3::from_array(b.map(f32::from_bits)));
            let t1 = tris[0];
            let t2 = tris.get(1).copied().unwrap_or(t1);
            let (n1, n2) = (normal(t1), normal(t2));
            let feature = tris.len() != 2 || self.part[t1] != self.part[t2] || n1.dot(n2).abs() < cos;
            if feature {
                out.push(Edge { a, b, n1, n2, part: self.part[t1] });
            }
        }
        out
    }

    /// The middle of what the camera frames.
    pub fn centre(&self) -> Vec3 {
        0.5 * (self.focus.0 + self.focus.1)
    }

    /// The size of what the camera frames.
    pub fn radius(&self) -> f32 {
        (0.5 * (self.focus.1 - self.focus.0).length()).max(1e-6)
    }

    /// How each part is drawn by default.
    pub fn default_show(&self) -> Vec<Show> {
        self.outer.iter().map(|&o| if o { Show::FarSide } else { Show::Whole }).collect()
    }

    /// The part a ray hits first among those drawn, and how far along.
    pub fn pick(&self, origin: Vec3, dir: Vec3, show: &[Show]) -> Option<(usize, f32)> {
        let mut best: Option<(usize, f32)> = None;
        for (i, [a, b, c]) in self.corners.iter().enumerate() {
            let mode = show.get(self.part[i] as usize).copied().unwrap_or(Show::Whole);
            // Moeller-Trumbore.
            let (e1, e2) = (*b - *a, *c - *a);
            if mode == Show::Hidden || (mode == Show::FarSide && e1.cross(e2).dot(dir) < 0.0) {
                continue;
            }
            let h = dir.cross(e2);
            let det = e1.dot(h);
            if det.abs() < 1e-12 {
                continue;
            }
            let f = 1.0 / det;
            let s = origin - *a;
            let u = f * s.dot(h);
            if !(0.0..=1.0).contains(&u) {
                continue;
            }
            let q = s.cross(e1);
            let v = f * dir.dot(q);
            if v < 0.0 || u + v > 1.0 {
                continue;
            }
            let t = f * e2.dot(q);
            if t > 0.0 && best.is_none_or(|(_, bt)| t < bt) {
                best = Some((self.part[i] as usize, t));
            }
        }
        best
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 12 triangles of a box, or of the faces of it that `keep` keeps
    /// (by index: -x, +x, -y, +y, -z, +z), all of part `part`.
    fn cuboid(g: &mut Geometry, lo: [f32; 3], hi: [f32; 3], part: u32, keep: &[usize]) {
        let c = |i: usize| {
            [
                if i & 1 == 0 { lo[0] } else { hi[0] },
                if i & 2 == 0 { lo[1] } else { hi[1] },
                if i & 4 == 0 { lo[2] } else { hi[2] },
            ]
        };
        let faces = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
        for &f in keep {
            let base = g.points.len() as u32;
            g.points.extend(faces[f].map(c));
            g.triangles.extend([[base, base + 1, base + 2], [base, base + 2, base + 3]]);
            g.triangle_part.extend([part, part]);
        }
    }

    #[test]
    fn only_what_encloses_something_is_cut_away() {
        // A duct: walls round, an inlet and an outlet lying flat in its ends.
        let mut duct = Geometry { parts: vec!["walls".into(), "inlet".into(), "outlet".into()], ..Default::default() };
        cuboid(&mut duct, [0.0; 3], [4.0, 1.0, 1.0], 0, &[2, 3, 4, 5]);
        cuboid(&mut duct, [0.0; 3], [4.0, 1.0, 1.0], 1, &[0]);
        cuboid(&mut duct, [0.0; 3], [4.0, 1.0, 1.0], 2, &[1]);
        assert_eq!(Scene::new(&duct).outer, [false, false, false]);

        // A tunnel round a body on stilts: the tunnel is cut away.
        let mut tunnel = Geometry {
            parts: vec!["walls".into(), "floor".into(), "inlet".into(), "body".into(), "stilts".into()],
            ..Default::default()
        };
        cuboid(&mut tunnel, [0.0; 3], [10.0, 4.0, 4.0], 0, &[2, 3, 5]);
        cuboid(&mut tunnel, [0.0; 3], [10.0, 4.0, 4.0], 1, &[4]);
        cuboid(&mut tunnel, [0.0; 3], [10.0, 4.0, 4.0], 2, &[0]);
        cuboid(&mut tunnel, [3.0, 1.0, 0.5], [6.0, 3.0, 1.5], 3, &[0, 1, 2, 3, 4, 5]);
        cuboid(&mut tunnel, [4.0, 1.9, 0.0], [4.2, 2.1, 0.5], 4, &[0, 1, 2, 3]);
        let s = Scene::new(&tunnel);
        assert_eq!(s.outer, [true, true, true, false, false]);
    }
}
