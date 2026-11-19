//! Bounding volume hierarchy over the surface triangles.
//!
//! Every stage that has to ask "how far is this cell from the surface" or
//! "does this ray cross the geometry" goes through here. Built with a median
//! split on the longest axis, which is not the fanciest BVH but is simple
//! enough to trust and good enough for the cell counts we are dealing with
//! (tens of thousands of triangles).

use crate::geom;
use crate::stl::TriSurface;
use crate::Aabb;

/// One node of the tree. Leaves store a contiguous run of `indices`.
#[derive(Clone, Debug)]
struct Node {
    bbox: Aabb,
    /// Range into `indices` for leaves; 0 for inner nodes.
    start: u32,
    count: u32,
    /// Index of the two children for inner nodes, both `start` and `count`
    /// zero otherwise. Children are always allocated in pairs.
    left: u32,
    right: u32,
}

const LEAF_SIZE: usize = 4;

/// Closest point on the surface to a query point.
#[derive(Clone, Copy, Debug)]
pub struct SurfaceHit {
    pub point: [f64; 3],
    pub dist2: f64,
    /// Triangle index in the surface.
    pub tri: usize,
}

pub struct TriangleBvh {
    nodes: Vec<Node>,
    indices: Vec<u32>,
    /// Triangle corners, copied out of the surface so queries do not chase
    /// the index indirection.
    tri_points: Vec<[[f64; 3]; 3]>,
}

impl TriangleBvh {
    pub fn build(surface: &TriSurface) -> Self {
        let tri_points: Vec<[[f64; 3]; 3]> =
            (0..surface.num_tris()).map(|i| surface.triangle(i)).collect();
        let tri_boxes: Vec<Aabb> = tri_points
            .iter()
            .map(|t| geom::triangle_aabb(t[0], t[1], t[2]))
            .collect();

        let mut indices: Vec<u32> = (0..tri_points.len() as u32).collect();
        let mut nodes = Vec::with_capacity(2 * tri_points.len() / LEAF_SIZE + 8);
        if !indices.is_empty() {
            let n = indices.len();
            build_recursive(&mut nodes, &mut indices, &tri_boxes, &tri_points, 0, n);
        }

        Self {
            nodes,
            indices,
            tri_points,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    pub fn num_tris(&self) -> usize {
        self.tri_points.len()
    }

    /// Closest point on the surface. `None` only for an empty tree.
    pub fn closest_point(&self, p: [f64; 3]) -> Option<SurfaceHit> {
        self.closest_point_within(p, f64::INFINITY)
    }

    /// Closest point on the surface if it is nearer than `max_dist`.
    /// Starting with the radius as the bound prunes almost the whole tree
    /// for far-away queries, which is most of an octree.
    pub fn closest_point_within(&self, p: [f64; 3], max_dist: f64) -> Option<SurfaceHit> {
        if self.nodes.is_empty() {
            return None;
        }
        let mut best = SurfaceHit {
            point: [0.0; 3],
            dist2: max_dist * max_dist,
            tri: usize::MAX,
        };
        let mut stack: Vec<u32> = Vec::with_capacity(64);
        stack.push(0);
        while let Some(n) = stack.pop() {
            let node = &self.nodes[n as usize];
            // Skip whole subtree if its box is already further than the
            // current best.
            if node.bbox.dist2_to_point(p) >= best.dist2 {
                continue;
            }
            if node.count == 0 {
                stack.push(node.left);
                stack.push(node.right);
                continue;
            }
            for &ti in &self.indices[node.start as usize..(node.start + node.count) as usize] {
                let t = &self.tri_points[ti as usize];
                let (cp, d2) = closest_point_on_triangle(p, t[0], t[1], t[2]);
                if d2 < best.dist2 {
                    best = SurfaceHit {
                        point: cp,
                        dist2: d2,
                        tri: ti as usize,
                    };
                }
            }
        }
        if best.tri == usize::MAX {
            None
        } else {
            Some(best)
        }
    }

    /// Number of geometry crossings along the ray from `origin` in direction
    /// `dir`. Direction does not have to be normalised for counting, but it
    /// must not be zero.
    pub fn count_ray_hits(&self, origin: [f64; 3], dir: [f64; 3]) -> usize {
        if self.nodes.is_empty() {
            return 0;
        }
        let inv = [1.0 / dir[0], 1.0 / dir[1], 1.0 / dir[2]];
        let mut count = 0;
        let mut stack: Vec<u32> = Vec::with_capacity(64);
        stack.push(0);
        while let Some(n) = stack.pop() {
            let node = &self.nodes[n as usize];
            if !ray_hits_box(origin, inv, &node.bbox) {
                continue;
            }
            if node.count == 0 {
                stack.push(node.left);
                stack.push(node.right);
                continue;
            }
            for &ti in &self.indices[node.start as usize..(node.start + node.count) as usize] {
                let t = &self.tri_points[ti as usize];
                if geom::ray_triangle_hit(origin, dir, t[0], t[1], t[2]).is_some() {
                    count += 1;
                }
            }
        }
        count
    }

    /// Distance along the ray to the nearest crossing with the surface,
    /// if any lies within `max_t` (in units of `dir`).
    pub fn first_ray_hit(&self, origin: [f64; 3], dir: [f64; 3], max_t: f64) -> Option<f64> {
        if self.nodes.is_empty() {
            return None;
        }
        let inv = [1.0 / dir[0], 1.0 / dir[1], 1.0 / dir[2]];
        let mut best = max_t;
        let mut found = false;
        let mut stack: Vec<u32> = Vec::with_capacity(64);
        stack.push(0);
        while let Some(n) = stack.pop() {
            let node = &self.nodes[n as usize];
            if !ray_hits_box_within(origin, inv, &node.bbox, best) {
                continue;
            }
            if node.count == 0 {
                stack.push(node.left);
                stack.push(node.right);
                continue;
            }
            for &ti in &self.indices[node.start as usize..(node.start + node.count) as usize] {
                let t = &self.tri_points[ti as usize];
                if let Some(h) = geom::ray_triangle_hit(origin, dir, t[0], t[1], t[2]) {
                    if h < best {
                        best = h;
                        found = true;
                    }
                }
            }
        }
        found.then_some(best)
    }

    /// All triangles touching the closed box `q` (exact test, not just the
    /// triangle's bounding box). Used when a cell needs the raw triangles
    /// intersecting it, not just a distance.
    pub fn triangles_in(&self, q: &Aabb, out: &mut Vec<usize>) {
        out.clear();
        if self.nodes.is_empty() {
            return;
        }
        let mut stack: Vec<u32> = Vec::with_capacity(64);
        stack.push(0);
        while let Some(n) = stack.pop() {
            let node = &self.nodes[n as usize];
            if !node.bbox.overlaps(q) {
                continue;
            }
            if node.count == 0 {
                stack.push(node.left);
                stack.push(node.right);
                continue;
            }
            for &ti in &self.indices[node.start as usize..(node.start + node.count) as usize] {
                let t = &self.tri_points[ti as usize];
                if geom::triangle_box_overlap(t, q) {
                    out.push(ti as usize);
                }
            }
        }
    }

    /// Does any triangle touch the closed box `q`? Cheaper than
    /// `triangles_in` when the answer is all that matters.
    pub fn any_in(&self, q: &Aabb) -> bool {
        if self.nodes.is_empty() {
            return false;
        }
        let mut stack: Vec<u32> = Vec::with_capacity(64);
        stack.push(0);
        while let Some(n) = stack.pop() {
            let node = &self.nodes[n as usize];
            if !node.bbox.overlaps(q) {
                continue;
            }
            if node.count == 0 {
                stack.push(node.left);
                stack.push(node.right);
                continue;
            }
            for &ti in &self.indices[node.start as usize..(node.start + node.count) as usize] {
                let t = &self.tri_points[ti as usize];
                if geom::triangle_box_overlap(t, q) {
                    return true;
                }
            }
        }
        false
    }

    pub fn tri(&self, i: usize) -> [[f64; 3]; 3] {
        self.tri_points[i]
    }
}

fn build_recursive(
    nodes: &mut Vec<Node>,
    indices: &mut [u32],
    tri_boxes: &[Aabb],
    tri_points: &[[[f64; 3]; 3]],
    start: usize,
    end: usize,
) -> u32 {
    let my_index = nodes.len() as u32;
    let mut bbox = tri_boxes[indices[start] as usize];
    for &ti in &indices[start..end] {
        let b = tri_boxes[ti as usize];
        for i in 0..3 {
            bbox.min[i] = bbox.min[i].min(b.min[i]);
            bbox.max[i] = bbox.max[i].max(b.max[i]);
        }
    }

    let count = end - start;
    if count <= LEAF_SIZE {
        nodes.push(Node {
            bbox,
            start: start as u32,
            count: count as u32,
            left: 0,
            right: 0,
        });
        return my_index;
    }

    // Median split on the longest axis of the centroid spread. Cheaper than
    // a SAH build and plenty good for surface triangles, which are
    // reasonably uniform in size.
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for &ti in &indices[start..end] {
        let t = &tri_points[ti as usize];
        let c = [
            (t[0][0] + t[1][0] + t[2][0]) / 3.0,
            (t[0][1] + t[1][1] + t[2][1]) / 3.0,
            (t[0][2] + t[1][2] + t[2][2]) / 3.0,
        ];
        for i in 0..3 {
            lo[i] = lo[i].min(c[i]);
            hi[i] = hi[i].max(c[i]);
        }
    }
    let extent = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    let axis = if extent[0] >= extent[1] && extent[0] >= extent[2] {
        0
    } else if extent[1] >= extent[2] {
        1
    } else {
        2
    };

    let mid = start + count / 2;
    indices[start..end].select_nth_unstable_by(count / 2, |&a, &b| {
        let ca = centroid(&tri_points[a as usize])[axis];
        let cb = centroid(&tri_points[b as usize])[axis];
        ca.partial_cmp(&cb).unwrap_or(std::cmp::Ordering::Equal)
    });

    // Reserve the slot first so children get their real indices.
    nodes.push(Node {
        bbox,
        start: 0,
        count: 0,
        left: 0,
        right: 0,
    });
    let left = build_recursive(nodes, indices, tri_boxes, tri_points, start, mid);
    let right = build_recursive(nodes, indices, tri_boxes, tri_points, mid, end);
    nodes[my_index as usize].left = left;
    nodes[my_index as usize].right = right;
    my_index
}

fn centroid(t: &[[f64; 3]; 3]) -> [f64; 3] {
    [
        (t[0][0] + t[1][0] + t[2][0]) / 3.0,
        (t[0][1] + t[1][1] + t[2][1]) / 3.0,
        (t[0][2] + t[1][2] + t[2][2]) / 3.0,
    ]
}

/// Slab test for an axis aligned ray against a box. `inv_dir` is precomputed
/// so we do not divide per node.
fn ray_hits_box(origin: [f64; 3], inv_dir: [f64; 3], b: &Aabb) -> bool {
    let mut tmin = 0.0f64;
    let mut tmax = f64::INFINITY;
    for i in 0..3 {
        let t1 = (b.min[i] - origin[i]) * inv_dir[i];
        let t2 = (b.max[i] - origin[i]) * inv_dir[i];
        let (near, far) = if t1 <= t2 { (t1, t2) } else { (t2, t1) };
        tmin = tmin.max(near);
        tmax = tmax.min(far);
        if tmin > tmax {
            return false;
        }
    }
    true
}

/// Slab test limited to ray parameters in `[0, max_t]`.
fn ray_hits_box_within(origin: [f64; 3], inv_dir: [f64; 3], b: &Aabb, max_t: f64) -> bool {
    let mut tmin = 0.0f64;
    let mut tmax = max_t;
    for i in 0..3 {
        let t1 = (b.min[i] - origin[i]) * inv_dir[i];
        let t2 = (b.max[i] - origin[i]) * inv_dir[i];
        let (near, far) = if t1 <= t2 { (t1, t2) } else { (t2, t1) };
        tmin = tmin.max(near);
        tmax = tmax.min(far);
        if tmin > tmax {
            return false;
        }
    }
    true
}

/// Closest point on triangle to `p`, using the usual region test
/// (Ericson, Real-Time Collision Detection, 5.1.5). Returns the point and its
/// squared distance.
pub fn closest_point_on_triangle(
    p: [f64; 3],
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
) -> ([f64; 3], f64) {
    let ab = geom::sub(b, a);
    let ac = geom::sub(c, a);
    let ap = geom::sub(p, a);
    let d1 = geom::dot(ab, ap);
    let d2 = geom::dot(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return (a, geom::dot(ap, ap));
    }

    let bp = geom::sub(p, b);
    let d3 = geom::dot(ab, bp);
    let d4 = geom::dot(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return (b, geom::dot(bp, bp));
    }

    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        let q = geom::add(a, geom::scale(ab, v));
        let d = geom::sub(p, q);
        return (q, geom::dot(d, d));
    }

    let cp = geom::sub(p, c);
    let d5 = geom::dot(ab, cp);
    let d6 = geom::dot(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return (c, geom::dot(cp, cp));
    }

    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        let q = geom::add(a, geom::scale(ac, w));
        let d = geom::sub(p, q);
        return (q, geom::dot(d, d));
    }

    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        let bc = geom::sub(c, b);
        let q = geom::add(b, geom::scale(bc, w));
        let d = geom::sub(p, q);
        return (q, geom::dot(d, d));
    }

    // Inside the triangle: barycentric coordinates.
    let denom = 1.0 / (va + vb + vc);
    let v = vb * denom;
    let w = vc * denom;
    let q = geom::add(a, geom::add(geom::scale(ab, v), geom::scale(ac, w)));
    let d = geom::sub(p, q);
    (q, geom::dot(d, d))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stl::TriSurface;

    fn two_triangles() -> TriSurface {
        TriSurface {
            points: vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                // second one far away in +x
                [10.0, 0.0, 0.0],
                [11.0, 0.0, 0.0],
                [10.0, 1.0, 0.0],
            ],
            tris: vec![[0, 1, 2], [3, 4, 5]],
        }
    }

    #[test]
    fn closest_point_picks_nearer_triangle() {
        let bvh = TriangleBvh::build(&two_triangles());
        let hit = bvh.closest_point([0.2, 0.2, 5.0]).unwrap();
        assert_eq!(hit.tri, 0);
        assert!((hit.dist2.sqrt() - 5.0).abs() < 1e-12);

        let hit = bvh.closest_point([10.2, 0.2, 2.0]).unwrap();
        assert_eq!(hit.tri, 1);
        assert!((hit.dist2.sqrt() - 2.0).abs() < 1e-12);
    }

    #[test]
    fn closest_point_on_plane_face() {
        let (q, d2) = closest_point_on_triangle(
            [0.25, 0.25, -3.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        );
        assert!((d2 - 9.0).abs() < 1e-12);
        assert_eq!(q, [0.25, 0.25, 0.0]);
    }

    #[test]
    fn closest_point_lands_on_edges_and_corners() {
        let a = [0.0, 0.0, 0.0];
        let b = [1.0, 0.0, 0.0];
        let c = [0.0, 1.0, 0.0];

        // Outside vertex a
        let (q, _) = closest_point_on_triangle([-1.0, -1.0, 0.0], a, b, c);
        assert_eq!(q, a);
        // Outside edge ab
        let (q, _) = closest_point_on_triangle([0.5, -1.0, 0.0], a, b, c);
        assert_eq!(q, [0.5, 0.0, 0.0]);
        // Outside edge ac
        let (q, _) = closest_point_on_triangle([-1.0, 0.5, 0.0], a, b, c);
        assert_eq!(q, [0.0, 0.5, 0.0]);
        // Outside hypotenuse bc
        let (q, _) = closest_point_on_triangle([1.0, 1.0, 0.0], a, b, c);
        assert!((q[0] - 0.5).abs() < 1e-12 && (q[1] - 0.5).abs() < 1e-12);
    }

    #[test]
    fn ray_count_on_two_triangles() {
        let bvh = TriangleBvh::build(&two_triangles());
        // Down the z axis through triangle 0 only
        assert_eq!(bvh.count_ray_hits([0.1, 0.1, -1.0], [0.0, 0.0, 1.0]), 1);
        // Misses both
        assert_eq!(bvh.count_ray_hits([0.1, 0.1, 1.0], [0.0, 0.0, 1.0]), 0);
        // Diagonal that goes through neither
        assert_eq!(bvh.count_ray_hits([5.0, 5.0, -1.0], [0.0, 0.0, 1.0]), 0);
    }

    #[test]
    fn first_ray_hit_finds_the_nearer_triangle() {
        let mut s = two_triangles();
        // A second triangle stacked above triangle 0 at z = 2.
        s.points.extend([[0.0, 0.0, 2.0], [1.0, 0.0, 2.0], [0.0, 1.0, 2.0]]);
        s.tris.push([6, 7, 8]);
        let bvh = TriangleBvh::build(&s);
        let h = bvh.first_ray_hit([0.1, 0.1, -1.0], [0.0, 0.0, 1.0], f64::INFINITY).unwrap();
        assert!((h - 1.0).abs() < 1e-12);
        let h = bvh.first_ray_hit([0.1, 0.1, 0.5], [0.0, 0.0, 1.0], f64::INFINITY).unwrap();
        assert!((h - 1.5).abs() < 1e-12);
        assert!(bvh.first_ray_hit([0.1, 0.1, 0.5], [0.0, 0.0, 1.0], 1.0).is_none());
    }

    #[test]
    fn empty_surface_is_safe() {
        let bvh = TriangleBvh::build(&TriSurface::default());
        assert!(bvh.is_empty());
        assert!(bvh.closest_point([0.0; 3]).is_none());
        assert_eq!(bvh.count_ray_hits([0.0; 3], [1.0, 0.0, 0.0]), 0);
        assert!(!bvh.any_in(&Aabb::new([-1.0; 3], [1.0; 3])));
    }

    #[test]
    fn triangles_in_box() {
        let bvh = TriangleBvh::build(&two_triangles());
        let mut out = Vec::new();
        bvh.triangles_in(&Aabb::new([-0.5; 3], [1.5, 1.5, 0.5]), &mut out);
        assert_eq!(out.len(), 1);
        assert_eq!(out[0], 0);

        bvh.triangles_in(&Aabb::new([-1.0; 3], [20.0, 20.0, 1.0]), &mut out);
        assert_eq!(out.len(), 2);
    }
}
