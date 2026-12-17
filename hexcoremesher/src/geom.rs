//! Small geometry helpers shared by every stage.
//!
//! Kept deliberately tiny and dependency-free. If we later want a real linear
//! algebra crate this module is the only place that has to change.

use crate::Aabb;

/// Unit normal of a triangle, right hand rule with the winding `(a, b, c) -> ...`
/// returns triangles with outward normals.
pub fn triangle_normal(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> [f64; 3] {
    let u = sub(b, a);
    let v = sub(c, a);
    let n = cross(u, v);
    let len = norm(n);
    if len == 0.0 {
        // Degenerate triangle. Caller has to reject these (STL healing), the
        // octree classification would otherwise treat the cell as ambiguous.
        [0.0, 0.0, 0.0]
    } else {
        [n[0] / len, n[1] / len, n[2] / len]
    }
}

/// Twice the triangle area, i.e. the length of the unnormalised normal.
pub fn triangle_area2(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    norm(cross(sub(b, a), sub(c, a)))
}

pub fn triangle_aabb(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> Aabb {
    Aabb::new(
        [
            a[0].min(b[0]).min(c[0]),
            a[1].min(b[1]).min(c[1]),
            a[2].min(b[2]).min(c[2]),
        ],
        [
            a[0].max(b[0]).max(c[0]),
            a[1].max(b[1]).max(c[1]),
            a[2].max(b[2]).max(c[2]),
        ],
    )
}

/// Möller–Trumbore. Returns the ray parameter `t` for a hit, or `None`.
///
/// Intersections in the backward direction and hits on the region behind the
/// origin are rejected, which is what the inside/outside cast wants: count
/// how often a ray to infinity crosses the surface.
pub fn ray_triangle_hit(origin: [f64; 3], dir: [f64; 3], a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> Option<f64> {
    const EPS: f64 = 1e-12;
    let e1 = sub(b, a);
    let e2 = sub(c, a);
    let pvec = cross(dir, e2);
    let det = dot(e1, pvec);
    if det.abs() < EPS {
        return None;
    }
    let inv_det = 1.0 / det;
    let tvec = sub(origin, a);
    let u = dot(tvec, pvec) * inv_det;
    if !(0.0..=1.0).contains(&u) {
        return None;
    }
    let qvec = cross(tvec, e1);
    let v = dot(dir, qvec) * inv_det;
    if v < 0.0 || u + v > 1.0 {
        return None;
    }
    let t = dot(e2, qvec) * inv_det;
    if t > EPS {
        Some(t)
    } else {
        None
    }
}

/// Does the triangle touch the closed box? Separating axis test after
/// Akenine-Möller ("Fast 3D triangle-box overlap testing", 2001): the three
/// box axes, the triangle normal, and the nine cross products of box axes
/// with triangle edges. Touching counts as overlapping, so a triangle lying
/// exactly in a face of the box touches it; flood fill relies on that.
pub fn triangle_box_overlap(t: &[[f64; 3]; 3], b: &Aabb) -> bool {
    let c = b.center();
    let h = [
        0.5 * (b.max[0] - b.min[0]),
        0.5 * (b.max[1] - b.min[1]),
        0.5 * (b.max[2] - b.min[2]),
    ];
    let v = [sub(t[0], c), sub(t[1], c), sub(t[2], c)];

    // Box axes: plain interval test.
    for i in 0..3 {
        let lo = v[0][i].min(v[1][i]).min(v[2][i]);
        let hi = v[0][i].max(v[1][i]).max(v[2][i]);
        if lo > h[i] || hi < -h[i] {
            return false;
        }
    }

    let e = [sub(v[1], v[0]), sub(v[2], v[1]), sub(v[0], v[2])];

    // Triangle plane.
    let n = cross(e[0], e[1]);
    let d = dot(n, v[0]);
    let r = h[0] * n[0].abs() + h[1] * n[1].abs() + h[2] * n[2].abs();
    if d.abs() > r {
        return false;
    }

    // Box axis x triangle edge.
    for edge in &e {
        for i in 0..3 {
            let mut axis = [0.0; 3];
            axis[i] = 1.0;
            let a = cross(axis, *edge);
            let p = [dot(a, v[0]), dot(a, v[1]), dot(a, v[2])];
            let r = h[0] * a[0].abs() + h[1] * a[1].abs() + h[2] * a[2].abs();
            let lo = p[0].min(p[1]).min(p[2]);
            let hi = p[0].max(p[1]).max(p[2]);
            if lo > r || hi < -r {
                return false;
            }
        }
    }
    true
}

pub fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

/// Normalise, returning `None` instead of a NaN for zero length vectors.
pub fn normalize(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm(a);
    if n > 0.0 {
        Some([a[0] / n, a[1] / n, a[2] / n])
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normal_follows_winding() {
        let a = [0.0, 0.0, 0.0];
        let b = [1.0, 0.0, 0.0];
        let c = [0.0, 1.0, 0.0];
        assert_eq!(triangle_normal(a, b, c), [0.0, 0.0, 1.0]);
        assert_eq!(triangle_normal(a, c, b), [0.0, 0.0, -1.0]);
    }

    #[test]
    fn degenerate_triangle_has_no_normal() {
        let a = [0.0, 0.0, 0.0];
        let b = [1.0, 1.0, 1.0];
        let c = [2.0, 2.0, 2.0];
        assert_eq!(triangle_normal(a, b, c), [0.0, 0.0, 0.0]);
        assert_eq!(triangle_area2(a, b, c), 0.0);
    }

    #[test]
    fn ray_hits_triangle_once() {
        let a = [-1.0, -1.0, 0.0];
        let b = [1.0, -1.0, 0.0];
        let c = [0.0, 1.0, 0.0];
        let hit = ray_triangle_hit([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], a, b, c);
        assert!((hit.unwrap() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn ray_misses_outside_and_behind() {
        let a = [-1.0, -1.0, 0.0];
        let b = [1.0, -1.0, 0.0];
        let c = [0.0, 1.0, 0.0];
        // parallel ray next to the triangle
        assert!(ray_triangle_hit([5.0, 0.0, -1.0], [0.0, 0.0, 1.0], a, b, c).is_none());
        // pointing away from the plane
        assert!(ray_triangle_hit([0.0, 0.0, -1.0], [0.0, 0.0, -1.0], a, b, c).is_none());
    }

    #[test]
    fn slanted_triangle_misses_box_its_aabb_overlaps() {
        // The case the AABB prefilter gets wrong: a big diagonal triangle
        // whose bounding box swallows the unit box, while the triangle
        // itself passes well clear of it.
        let t = [[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0]]; // plane x+y+z=3
        let b = Aabb::new([0.0; 3], [0.9; 3]); // far corner sums to 2.7
        assert!(triangle_aabb(t[0], t[1], t[2]).overlaps(&b));
        assert!(!triangle_box_overlap(&t, &b));
        // Grow the box past the plane and it hits.
        assert!(triangle_box_overlap(&t, &Aabb::new([0.0; 3], [1.1; 3])));
    }

    #[test]
    fn triangle_box_edge_axis_matters() {
        // Triangle in the plane z = 0.5, which cuts the box, and its
        // projections overlap the box on all three axes; only the axis
        // z x hypotenuse = (1,1,0) separates it (x+y >= 2.1 vs box <= 2).
        let b = Aabb::new([0.0; 3], [1.0; 3]);
        let t = [[1.6, 0.5, 0.5], [0.5, 1.6, 0.5], [1.6, 1.6, 0.5]];
        assert!(!triangle_box_overlap(&t, &b));
        // Pull the hypotenuse in to x+y = 1.9 and it reaches the corner.
        let t = [[1.4, 0.5, 0.5], [0.5, 1.4, 0.5], [1.4, 1.4, 0.5]];
        assert!(triangle_box_overlap(&t, &b));
    }

    #[test]
    fn triangle_box_touching_counts() {
        let b = Aabb::new([0.0; 3], [1.0; 3]);
        // In the face x = 1.
        let t = [[1.0, 0.2, 0.2], [1.0, 0.8, 0.2], [1.0, 0.2, 0.8]];
        assert!(triangle_box_overlap(&t, &b));
        // Just outside it.
        let t = [[1.001, 0.2, 0.2], [1.001, 0.8, 0.2], [1.001, 0.2, 0.8]];
        assert!(!triangle_box_overlap(&t, &b));
        // Triangle fully inside, and box fully inside triangle.
        let t = [[0.2, 0.2, 0.5], [0.8, 0.2, 0.5], [0.2, 0.8, 0.5]];
        assert!(triangle_box_overlap(&t, &b));
        let t = [[-10.0, -10.0, 0.5], [10.0, -10.0, 0.5], [0.0, 10.0, 0.5]];
        assert!(triangle_box_overlap(&t, &b));
    }

    #[test]
    fn triangle_aabb_covers_vertices() {
        let bb = triangle_aabb([1.0, -2.0, 0.0], [0.0, 0.0, 3.0], [-1.0, 1.0, 0.0]);
        assert_eq!(bb.min, [-1.0, -2.0, 0.0]);
        assert_eq!(bb.max, [1.0, 1.0, 3.0]);
    }
}
