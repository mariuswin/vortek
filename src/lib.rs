//! A hexahedral-dominant volume mesher.
//!
//! The overall plan lives in `docs/DESIGN.md`. Short version: refine a
//! Cartesian octree against the input surface, keep the untouched leaves as
//! the hex core, and use the band of deleted cells next to the surface for
//! prism layers plus a polyhedral transition. Nothing gets snapped; if a
//! hex core cell is in the way of the geometry it is removed, not deformed.

pub mod geom;
pub mod stl;
pub mod bvh;
pub mod inside;
pub mod octree;
pub mod orthotree;
pub mod classify;
pub mod debug;
pub mod settings;
pub mod polymesh;
pub mod check;
pub mod foam;
pub mod remesh;
pub mod heal;
pub mod wrap;
pub mod fan;
pub mod refine;
pub mod layers;
pub mod tet;
pub mod tetfill;
pub mod dual;
pub mod optimize;
pub mod pipeline;

/// Hash map with a fixed hasher. The standard one seeds its hasher randomly
/// per process, so iterating over it visits entries in a different order on
/// every run, and so would the mesher's decisions. The same input has to
/// give the same mesh, so the crate uses this everywhere.
pub type HashMap<K, V> = std::collections::HashMap<K, V, FixedState>;
/// Hash set with a fixed hasher, see [`HashMap`].
pub type HashSet<K> = std::collections::HashSet<K, FixedState>;
pub type FixedState = std::hash::BuildHasherDefault<std::collections::hash_map::DefaultHasher>;

/// Axis-aligned bounding box. Used all over the place (octree leaves, triangle
/// query acceleration), so it stays a plain `Copy` type rather than being
/// wrapped in something clever.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Aabb {
    pub min: [f64; 3],
    pub max: [f64; 3],
}

impl Aabb {
    pub fn new(min: [f64; 3], max: [f64; 3]) -> Self {
        debug_assert!(min[0] <= max[0] && min[1] <= max[1] && min[2] <= max[2]);
        Self { min, max }
    }

    pub fn from_center_size(center: [f64; 3], size: [f64; 3]) -> Self {
        let half = [size[0] * 0.5, size[1] * 0.5, size[2] * 0.5];
        Self {
            min: [
                center[0] - half[0],
                center[1] - half[1],
                center[2] - half[2],
            ],
            max: [
                center[0] + half[0],
                center[1] + half[1],
                center[2] + half[2],
            ],
        }
    }

    pub fn center(&self) -> [f64; 3] {
        [
            0.5 * (self.min[0] + self.max[0]),
            0.5 * (self.min[1] + self.max[1]),
            0.5 * (self.min[2] + self.max[2]),
        ]
    }

    /// Longest edge. Octree cell measure for refinement decisions.
    pub fn size(&self) -> f64 {
        let d = [
            self.max[0] - self.min[0],
            self.max[1] - self.min[1],
            self.max[2] - self.min[2],
        ];
        d[0].max(d[1]).max(d[2])
    }

    pub fn overlaps(&self, other: &Aabb) -> bool {
        self.min[0] <= other.max[0]
            && self.max[0] >= other.min[0]
            && self.min[1] <= other.max[1]
            && self.max[1] >= other.min[1]
            && self.min[2] <= other.max[2]
            && self.max[2] >= other.min[2]
    }

    /// Squared distance from a point to the box. Zero inside.
    pub fn dist2_to_point(&self, p: [f64; 3]) -> f64 {
        let mut acc = 0.0;
        for i in 0..3 {
            let d = if p[i] < self.min[i] {
                self.min[i] - p[i]
            } else if p[i] > self.max[i] {
                p[i] - self.max[i]
            } else {
                0.0
            };
            acc += d * d;
        }
        acc
    }

    pub fn contains_point(&self, p: [f64; 3]) -> bool {
        self.dist2_to_point(p) == 0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn center_size_roundtrip() {
        let b = Aabb::from_center_size([1.0, 2.0, 3.0], [2.0, 4.0, 6.0]);
        assert_eq!(b.min, [0.0, 0.0, 0.0]);
        assert_eq!(b.max, [2.0, 4.0, 6.0]);
        assert_eq!(b.center(), [1.0, 2.0, 3.0]);
        assert_eq!(b.size(), 6.0);
    }

    #[test]
    fn touching_boxes_overlap() {
        // Shared face counts as overlapping; octree cells need that so the
        // neighbour search does not skip touching leaves.
        let a = Aabb::new([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        let b = Aabb::new([1.0, 0.0, 0.0], [2.0, 1.0, 1.0]);
        assert!(a.overlaps(&b));
    }

    #[test]
    fn point_distance_is_zero_inside() {
        let b = Aabb::new([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        assert_eq!(b.dist2_to_point([0.5, 0.5, 0.5]), 0.0);
        assert_eq!(b.dist2_to_point([3.0, 0.5, 0.5]), 4.0);
        assert!(b.contains_point([1.0, 1.0, 1.0]));
    }
}
