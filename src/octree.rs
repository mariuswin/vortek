//! The refinement octree.
//!
//! Flat by design: cells live in a vector keyed by Morton code, no pointers,
//! no parent/child references. Children are found by appending the three
//! bits for an octant, so refinement and neighbour lookup are pure index
//! arithmetic. This is what makes the parallel pass later a matter of
//! splitting the vector, not rewriting the data structure.
//!
//! Coordinates are `[0, 2^max_level)` integer units on a cube. The cube is
//! sized to hold the surface, padded outward.
//!
//! Each cell carries its level as a field rather than deriving it from the
//! key at every use. The key is still what identifies the cell; the level is
//! just a copy of a bit of information that would otherwise need unpacking
//! in the octree's hottest loops.

use crate::Aabb;

/// Bits per Morton coordinate. 21 bits is the usual choice because the full
/// interleaved key still fits in 63 bits; it allows 2^21 cells per axis which
/// is far more than we will ever need.
pub const MORTON_BITS: u32 = 21;
/// Largest cube side, in integer units.
const WORLD_SIZE: u64 = 1 << MORTON_BITS;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct MortonKey(pub u64);

impl MortonKey {
    pub fn from_xyz(x: u32, y: u32, z: u32) -> Self {
        debug_assert!((x as u64) < WORLD_SIZE && (y as u64) < WORLD_SIZE && (z as u64) < WORLD_SIZE);
        MortonKey(spread(x as u64) | (spread(y as u64) << 1) | (spread(z as u64) << 2))
    }

    pub fn xyz(self) -> (u32, u32, u32) {
        (
            compact(self.0) as u32,
            compact(self.0 >> 1) as u32,
            compact(self.0 >> 2) as u32,
        )
    }

    /// Refinement level, read off the highest nonzero coordinate.
    ///
    /// A cell at level L has coordinates in `[0, 2^L)`, so the level is one
    /// more than the bit position of the largest coordinate. Taking the
    /// highest set bit of the interleaved key instead looks tempting and is
    /// wrong: the key says which bits are set, not which coordinate the top
    /// bit belongs to.
    ///
    /// Level 0 is special: its single cell is the degenerate key `(0,0,0)`,
    /// which is indistinguishable from its first child by coordinate alone.
    /// The octant argument in `child()` therefore carries the new level, and
    /// the key keeps it.
    pub fn level(self) -> u32 {
        if self.0 == 0 {
            return 0;
        }
        let (x, y, z) = self.xyz();
        let max_coord = x.max(y).max(z);
        u32::BITS - max_coord.leading_zeros()
    }

    pub fn child(self, octant: u8) -> MortonKey {
        debug_assert!(octant < 8);
        let (x, y, z) = self.xyz();
        let cx = (x << 1) | (octant & 1) as u32;
        let cy = (y << 1) | ((octant >> 1) & 1) as u32;
        let cz = (z << 1) | ((octant >> 2) & 1) as u32;
        let key = MortonKey::from_xyz(cx, cy, cz);
        // First child of the root. Its coordinates say nothing, so store the
        // level explicitly; see `level()`. All other cells are unambiguous.
        if cx == 0 && cy == 0 && cz == 0 {
            MortonKey(key.0 | 1)
        } else {
            key
        }
    }

    pub fn parent(self) -> Option<MortonKey> {
        if self.level() == 0 {
            None
        } else {
            let (x, y, z) = self.xyz();
            let key = MortonKey::from_xyz(x >> 1, y >> 1, z >> 1);
            // Undo the marker the first child of the root carries, otherwise
            // the root and its first child would not compare equal.
            if x <= 1 && y <= 1 && z <= 1 {
                Some(MortonKey(key.0 & !1))
            } else {
                Some(key)
            }
        }
    }
}

/// Spread the low 21 bits of `v` so each lands in every third bit.
///
/// Written as the plain per-bit loop rather than the famous sequence of
/// magic masks: 63 primes the compiler unrolls just as well, and one table
/// you can read beats five constants you have to trust.
const fn spread(mut v: u64) -> u64 {
    let mut out = 0u64;
    let mut bit = 0;
    while v != 0 {
        out |= (v & 1) << (3 * bit);
        v >>= 1;
        bit += 1;
    }
    out
}

/// Inverse of `spread`.
const fn compact(v: u64) -> u64 {
    let mut out = 0u64;
    let mut bit = 0;
    while bit < 21 {
        out |= ((v >> (3 * bit)) & 1) << bit;
        bit += 1;
    }
    out
}

/// A cell in the tree, addressed by its Morton key.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cell {
    pub key: MortonKey,
    /// Lower corner in integer units on the root cube.
    pub origin: [u32; 3],
    /// Side length in integer units, `WORLD_SIZE >> level`.
    pub size: u32,
    level: u32,
}

impl Cell {
    #[inline]
    pub fn level(&self) -> u32 {
        self.level
    }

    /// Bounding box in the root cube's integer units.
    #[inline]
    pub fn int_bbox(&self) -> ([u64; 3], [u64; 3]) {
        let o = [self.origin[0] as u64, self.origin[1] as u64, self.origin[2] as u64];
        let s = self.size as u64;
        (o, [o[0] + s, o[1] + s, o[2] + s])
    }
}

/// A set of cells at mixed levels, keyed by Morton code.
pub struct Octree {
    cells: Vec<Cell>,
    /// Sorted keys for lookups.
    keys: Vec<MortonKey>,
    max_level: u32,
    /// World size of the root cube in model units.
    pub origin: [f64; 3],
    pub root_size: f64,
}

impl Octree {
    pub fn new(root_bbox: &Aabb, max_level: u32) -> Self {
        assert!(max_level <= MORTON_BITS, "max level above {MORTON_BITS}");
        // Make the root a cube, the Morton key needs it.
        let size = root_bbox.size();
        let center = root_bbox.center();
        let origin = [
            center[0] - size * 0.5,
            center[1] - size * 0.5,
            center[2] - size * 0.5,
        ];
        let root = Cell {
            key: MortonKey::from_xyz(0, 0, 0),
            origin: [0, 0, 0],
            size: WORLD_SIZE as u32,
            level: 0,
        };
        Octree {
            cells: vec![root],
            keys: vec![root.key],
            max_level,
            origin,
            root_size: size,
        }
    }

    pub fn max_level(&self) -> u32 {
        self.max_level
    }

    pub fn num_cells(&self) -> usize {
        self.cells.len()
    }

    pub fn cells(&self) -> &[Cell] {
        &self.cells
    }

    /// Side length of a cell in model units.
    pub fn cell_size(&self, cell: &Cell) -> f64 {
        self.root_size * (cell.size as f64) / (WORLD_SIZE as f64)
    }

    /// Cell corners in model units.
    pub fn cell_bbox(&self, cell: &Cell) -> Aabb {
        // Work in integer units first, convert once. `root_size` already
        // belongs to the whole root cube, so the per-axis scale is
        // `root_size / WORLD_SIZE` and nothing else.
        let scale = self.root_size / WORLD_SIZE as f64;
        let (lo, hi) = cell.int_bbox();
        Aabb::new(
            [
                self.origin[0] + lo[0] as f64 * scale,
                self.origin[1] + lo[1] as f64 * scale,
                self.origin[2] + lo[2] as f64 * scale,
            ],
            [
                self.origin[0] + hi[0] as f64 * scale,
                self.origin[1] + hi[1] as f64 * scale,
                self.origin[2] + hi[2] as f64 * scale,
            ],
        )
    }

    pub fn cell_center(&self, cell: &Cell) -> [f64; 3] {
        self.cell_bbox(cell).center()
    }

    pub fn find(&self, key: MortonKey) -> Option<&Cell> {
        self.keys.binary_search(&key).ok().map(|i| &self.cells[i])
    }

    /// Replace a leaf with its eight children.
    fn refine_leaf(&mut self, index: usize) {
        let leaf = self.cells[index];
        debug_assert!(leaf.level() < self.max_level);
        self.cells.swap_remove(index);
        self.keys.swap_remove(index);
        let half = leaf.size / 2;
        for octant in 0..8u8 {
            let origin = [
                leaf.origin[0] + if octant & 1 != 0 { half } else { 0 },
                leaf.origin[1] + if octant & 2 != 0 { half } else { 0 },
                leaf.origin[2] + if octant & 4 != 0 { half } else { 0 },
            ];
            let key = leaf.key.child(octant);
            debug_assert_eq!(key.level(), leaf.level() + 1);
            let child = Cell {
                key,
                origin,
                size: half,
                level: leaf.level() + 1,
            };
            self.cells.push(child);
            self.keys.push(child.key);
        }
    }

    fn sort(&mut self) {
        let mut order: Vec<usize> = (0..self.cells.len()).collect();
        order.sort_unstable_by_key(|&i| self.keys[i]);
        self.cells = order.iter().map(|&i| self.cells[i]).collect();
        self.keys = order.iter().map(|&i| self.keys[i]).collect();
    }
}

/// Build the octree from a refinement predicate.
///
/// The predicate is asked, per cell, whether it wants to be split. Cells are
/// visited level by level so a cell is never refined twice in one pass and
/// the result does not depend on visit order.
pub fn build(root_bbox: &Aabb, max_level: u32, wants_refine: impl Fn(&Octree, &Cell) -> bool) -> Octree {
    let mut tree = Octree::new(root_bbox, max_level);
    for level in 0..max_level {
        // Collect first, split after: the predicate takes the tree by
        // reference and refining mutates it.
        let mut to_split = Vec::new();
        {
            let snapshot: Vec<(usize, Cell)> = tree
                .cells
                .iter()
                .copied()
                .enumerate()
                .filter(|(_, c)| c.level() == level)
                .collect();
            for (i, cell) in snapshot {
                if wants_refine(&tree, &cell) {
                    to_split.push(i);
                }
            }
        }
        // Split in reverse index order so indices stay valid with swap_remove.
        to_split.sort_unstable();
        for &i in to_split.iter().rev() {
            tree.refine_leaf(i);
        }
        tree.sort();
    }
    tree
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn morton_roundtrip() {
        for &(x, y, z) in &[(0u32, 0u32, 0u32), (1, 2, 4), (1023, 512, 7), (2047, 2047, 2047)] {
            let k = MortonKey::from_xyz(x, y, z);
            assert_eq!(k.xyz(), (x, y, z), "coords ({x},{y},{z})");
        }
    }

    #[test]
    fn child_and_parent() {
        let root = MortonKey::from_xyz(0, 0, 0);
        for octant in 0..8u8 {
            let c = root.child(octant);
            assert_eq!(c.level(), 1);
            assert_eq!(c.parent(), Some(root));
        }
        assert_eq!(root.parent(), None);
        // Octant bits map to x, y, z in that order.
        assert_eq!(root.child(5).xyz(), (1, 0, 1));
    }

    #[test]
    fn refine_one_cell_gives_eight() {
        let bb = Aabb::new([0.0; 3], [1.0; 3]);
        let tree = build(&bb, 3, |_, cell| cell.level() == 0);
        assert_eq!(tree.num_cells(), 8);
        for c in tree.cells() {
            assert_eq!(c.level(), 1);
        }
    }

    #[test]
    fn cell_bboxes_match_the_model_box() {
        let bb = Aabb::new([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
        let tree = build(&bb, 2, |_, cell| cell.level() == 0);
        // The root cube is the padded box itself, so level 1 cells are 1 unit.
        for c in tree.cells() {
            let b = tree.cell_bbox(c);
            assert!((b.size() - 1.0).abs() < 1e-12, "{b:?}");
        }
        let all: Vec<Aabb> = tree.cells().iter().map(|c| tree.cell_bbox(c)).collect();
        let lo = all.iter().fold([f64::INFINITY; 3], |m, b| {
            [m[0].min(b.min[0]), m[1].min(b.min[1]), m[2].min(b.min[2])]
        });
        let hi = all.iter().fold([f64::NEG_INFINITY; 3], |m, b| {
            [m[0].max(b.max[0]), m[1].max(b.max[1]), m[2].max(b.max[2])]
        });
        assert!((lo[0] - 0.0).abs() < 1e-12);
        assert!((hi[0] - 2.0).abs() < 1e-12);
    }

    #[test]
    fn cells_partition_the_root_cube() {
        // Total volume of the leaves must add up to the cube no matter how
        // mixed the levels are.
        let bb = Aabb::new([0.0; 3], [1.0; 3]);
        // Root and two of its children get split, the rest of the octants
        // stay coarse.
        let tree = build(&bb, 4, |_, cell| {
            cell.level() == 0 || (cell.level() == 1 && cell.origin[0] == 0)
        });
        let vol: f64 = tree
            .cells()
            .iter()
            .map(|c| tree.cell_size(c).powi(3))
            .sum();
        assert!((vol - 1.0).abs() < 1e-12, "volume {vol}");
        // Mixed levels really came out.
        let levels: std::collections::BTreeSet<u32> =
            tree.cells().iter().map(|c| c.level()).collect();
        assert!(levels.len() > 1, "levels {levels:?}");
    }

    #[test]
    fn lookup_survives_refinement() {
        let bb = Aabb::new([0.0; 3], [1.0; 3]);
        let tree = build(&bb, 3, |_, cell| cell.level() == 0 || cell.level() == 1);
        // The whole point of keeping the key vector sorted is binary search
        // in `find`, so check it still is after all the swap_remove/sort
        // churn during refinement.
        let keys: Vec<MortonKey> = tree.cells().iter().map(|c| c.key).collect();
        let mut sorted = keys.clone();
        sorted.sort_unstable();
        assert_eq!(keys, sorted, "cells and keys got out of sync");
        for c in tree.cells() {
            assert!(tree.find(c.key).is_some(), "key {:?} not found", c.key);
        }
    }

    #[test]
    fn no_cell_exceeds_max_level() {
        let bb = Aabb::new([0.0; 3], [1.0; 3]);
        let tree = build(&bb, 2, |_, _| true);
        for c in tree.cells() {
            assert!(c.level() <= 2);
        }
        // Fully refined to level 2 means 4^2 cells per axis, 64 per face.
        assert_eq!(tree.num_cells(), 64);
    }
}




