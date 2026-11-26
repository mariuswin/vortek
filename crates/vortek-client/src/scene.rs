//! What the viewport shows: the case's geometry, triangle by triangle, with
//! the part of each, and the box round it when the flow is outside.

use glam::Vec3;
use vortek_engine::geometry::Geometry;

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

/// How a part is drawn.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Show {
    Whole,
    /// Only the faces turned away from the camera.
    FarSide,
    Hidden,
}

impl Scene {
    pub fn new(g: &Geometry, domain_box: Option<([f64; 3], [f64; 3])>) -> Scene {
        let p = |i: u32| {
            let v = g.surface.points[i as usize];
            Vec3::new(v[0] as f32, v[1] as f32, v[2] as f32)
        };
        let corners: Vec<[Vec3; 3]> = g.surface.tris.iter().map(|t| [p(t[0]), p(t[1]), p(t[2])]).collect();
        let (mut min, mut max) = (Vec3::splat(f32::INFINITY), Vec3::splat(f32::NEG_INFINITY));
        for c in corners.iter().flatten() {
            min = min.min(*c);
            max = max.max(*c);
        }
        let to = |a: [f64; 3]| Vec3::new(a[0] as f32, a[1] as f32, a[2] as f32);
        // Bounds per part; a part reaching three or more faces of the whole
        // geometry's box encloses the others (only in internal flow: with a
        // box round the geometry, the geometry is what is inside).
        let n = g.part_names.len();
        let mut lo = vec![Vec3::splat(f32::INFINITY); n];
        let mut hi = vec![Vec3::splat(f32::NEG_INFINITY); n];
        for (tri, &p) in corners.iter().zip(&g.parts) {
            for c in tri {
                lo[p as usize] = lo[p as usize].min(*c);
                hi[p as usize] = hi[p as usize].max(*c);
            }
        }
        let tol = 1e-4 * (max - min).length();
        let outer: Vec<bool> = (0..n)
            .map(|p| {
                domain_box.is_none() && n > 1 && {
                    let faces = (0..3).filter(|&k| (lo[p][k] - min[k]).abs() < tol).count()
                        + (0..3).filter(|&k| (hi[p][k] - max[k]).abs() < tol).count();
                    faces >= 3
                }
            })
            .collect();
        let mut focus = (Vec3::splat(f32::INFINITY), Vec3::splat(f32::NEG_INFINITY));
        for p in (0..n).filter(|&p| !outer[p]) {
            focus = (focus.0.min(lo[p]), focus.1.max(hi[p]));
        }
        if !focus.0.is_finite() {
            focus = (min, max);
        }
        Scene {
            corners,
            part: g.parts.clone(),
            part_names: g.part_names.clone(),
            min,
            max,
            domain_box: domain_box.map(|(lo, hi)| (to(lo), to(hi))),
            outer,
            focus,
        }
    }

    /// The middle of what the camera frames.
    pub fn centre(&self) -> Vec3 {
        0.5 * (self.focus.0 + self.focus.1)
    }

    /// The size of what the camera frames.
    pub fn radius(&self) -> f32 {
        (0.5 * (self.focus.1 - self.focus.0).length()).max(1e-6)
    }

    /// The size of everything, for the depth range.
    pub fn extent(&self) -> f32 {
        (0.5 * (self.max - self.min).length()).max(1e-6)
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
