//! The refinement octree.
//!
//! Flat by design: the leaves live in one vector sorted by key, no pointers,
//! no parent/child references. Refinement and neighbour lookup are index
//! arithmetic plus binary search. This is what makes the parallel pass later
//! a matter of splitting the vector, not rewriting the data structure.
//!
//! Coordinates are integer units on a cube of side `WORLD_SIZE`. The cube is
//! the caller's bounding box made cubic around its centre; pad the box before
//! passing it in if the surface must not touch the outer faces.
//!
//! ## Keys
//!
//! A key is the Morton code of the cell's lower corner ("anchor") at full
//! resolution, plus the level. Interleaving the coordinates at the cell's own
//! level instead looks attractive and does not work: level-1 cell (1,0,0)
//! and level-2 cell (1,0,0) are different cells with the same code. The
//! anchor alone is not enough either, since a cell shares it with its first
//! child, hence the level next to it.
//!
//! Ordering by (code, level) is a depth-first preorder: a cell sorts directly
//! before its first descendant, and all descendants of a cell occupy the
//! contiguous code range `[code, code + size^3)`. Both facts are used by
//! `leaf_containing` and `descendants`.

use crate::Aabb;

/// Bits per Morton coordinate. 21 bits keep the interleaved code in 63 bits.
pub const MORTON_BITS: u32 = 21;
/// Side of the root cube, in integer units.
pub const WORLD_SIZE: u64 = 1 << MORTON_BITS;

/// Cell identifier. Field order matters: the derived `Ord` compares the code
/// first and the level second, which gives the preorder described above.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct MortonKey {
    code: u64,
    level: u8,
}

impl MortonKey {
    pub const ROOT: MortonKey = MortonKey { code: 0, level: 0 };

    /// Key of the cell with lower corner `anchor` (integer units) at `level`.
    /// The anchor has to be aligned to the cell size of that level.
    pub fn new(anchor: [u32; 3], level: u32) -> Self {
        assert!(level <= MORTON_BITS, "level {level} above {MORTON_BITS}");
        let size = (WORLD_SIZE >> level) as u32;
        debug_assert!(
            anchor.iter().all(|&a| (a as u64) < WORLD_SIZE && a % size == 0),
            "anchor {anchor:?} not aligned to level {level}"
        );
        MortonKey {
            code: interleave(anchor),
            level: level as u8,
        }
    }

    /// Key from coordinates counted in cells of `level`, i.e. in
    /// `[0, 2^level)`. Convenient for tests and debugging.
    pub fn from_cell_coords(level: u32, c: [u32; 3]) -> Self {
        let shift = MORTON_BITS - level;
        MortonKey::new([c[0] << shift, c[1] << shift, c[2] << shift], level)
    }

    pub fn code(self) -> u64 {
        self.code
    }

    pub fn level(self) -> u32 {
        self.level as u32
    }

    /// Lower corner in integer units.
    pub fn anchor(self) -> [u32; 3] {
        deinterleave(self.code)
    }

    /// Side length in integer units.
    pub fn size(self) -> u32 {
        (WORLD_SIZE >> self.level) as u32
    }

    /// Code of the last cell of the finest level inside this one.
    pub fn last_code(self) -> u64 {
        let s = self.size() as u64;
        self.code + s * s * s - 1
    }

    /// Octant bits map to x, y, z in that order.
    pub fn child(self, octant: u8) -> MortonKey {
        debug_assert!(octant < 8);
        debug_assert!(self.level() < MORTON_BITS);
        let half = self.size() / 2;
        let a = self.anchor();
        MortonKey::new(
            [
                a[0] + if octant & 1 != 0 { half } else { 0 },
                a[1] + if octant & 2 != 0 { half } else { 0 },
                a[2] + if octant & 4 != 0 { half } else { 0 },
            ],
            self.level() + 1,
        )
    }

    pub fn parent(self) -> Option<MortonKey> {
        if self.level == 0 {
            return None;
        }
        let psize = self.size() * 2;
        let mask = !(psize - 1);
        let a = self.anchor();
        Some(MortonKey::new(
            [a[0] & mask, a[1] & mask, a[2] & mask],
            self.level() - 1,
        ))
    }

    /// Is `other` this cell or one of its descendants?
    pub fn contains(self, other: MortonKey) -> bool {
        other.level >= self.level && other.code >= self.code && other.code <= self.last_code()
    }

    /// Does the cell contain the integer point `p` (half-open box)?
    pub fn contains_point(self, p: [u32; 3]) -> bool {
        let a = self.anchor();
        let s = self.size() as u64;
        (0..3).all(|i| p[i] >= a[i] && (p[i] as u64) < a[i] as u64 + s)
    }
}

/// Spread the low 21 bits of `v` so each lands in every third bit.
///
/// Written as the plain per-bit loop rather than the famous sequence of
/// magic masks; swap it out if it ever shows up in a profile.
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
    while bit < MORTON_BITS {
        out |= ((v >> (3 * bit)) & 1) << bit;
        bit += 1;
    }
    out
}

fn interleave(p: [u32; 3]) -> u64 {
    spread(p[0] as u64) | (spread(p[1] as u64) << 1) | (spread(p[2] as u64) << 2)
}

fn deinterleave(code: u64) -> [u32; 3] {
    [
        compact(code) as u32,
        compact(code >> 1) as u32,
        compact(code >> 2) as u32,
    ]
}

/// A leaf of the tree. Everything but the key is derived from it and only
/// cached because the hot loops want it without decoding.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cell {
    pub key: MortonKey,
    /// Lower corner in integer units on the root cube.
    pub origin: [u32; 3],
    /// Side length in integer units, `WORLD_SIZE >> level`.
    pub size: u32,
}

impl Cell {
    pub fn from_key(key: MortonKey) -> Self {
        Cell {
            key,
            origin: key.anchor(),
            size: key.size(),
        }
    }

    #[inline]
    pub fn level(&self) -> u32 {
        self.key.level()
    }

    /// Bounding box in the root cube's integer units. `u64` because the
    /// upper corner of a cell on the outer face is `WORLD_SIZE` itself.
    #[inline]
    pub fn int_bbox(&self) -> ([u64; 3], [u64; 3]) {
        let o = [self.origin[0] as u64, self.origin[1] as u64, self.origin[2] as u64];
        let s = self.size as u64;
        (o, [o[0] + s, o[1] + s, o[2] + s])
    }
}

/// The leaves of an octree, sorted by key. Together they always partition
/// the root cube.
pub struct Octree {
    cells: Vec<Cell>,
    max_level: u32,
    /// Lower corner of the root cube in model units.
    pub origin: [f64; 3],
    /// Side of the root cube in model units.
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
        Octree {
            cells: vec![Cell::from_key(MortonKey::ROOT)],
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

    /// Index of the leaf with exactly this key.
    pub fn find(&self, key: MortonKey) -> Option<usize> {
        self.cells.binary_search_by_key(&key, |c| c.key).ok()
    }

    /// Index of the leaf containing the integer point `p`.
    ///
    /// The containing leaf is the last one whose key is `<=` the point's
    /// finest-level key: any leaf sorting between the two would have its
    /// anchor inside the containing leaf, which disjoint leaves cannot.
    pub fn leaf_containing(&self, p: [u32; 3]) -> Option<usize> {
        if p.iter().any(|&c| c as u64 >= WORLD_SIZE) {
            return None;
        }
        let probe = MortonKey {
            code: interleave(p),
            level: u8::MAX,
        };
        let i = self.cells.partition_point(|c| c.key <= probe);
        let i = i.checked_sub(1)?;
        debug_assert!(self.cells[i].key.contains_point(p));
        Some(i)
    }

    /// Index range of the leaves inside the region of `key` (which need not
    /// be a leaf itself). Empty if a coarser leaf covers the region.
    pub fn descendants(&self, key: MortonKey) -> std::ops::Range<usize> {
        let lo = self.cells.partition_point(|c| c.key < key);
        let last = key.last_code();
        let hi = lo + self.cells[lo..].partition_point(|c| c.key.code <= last);
        lo..hi
    }

    /// Replace each listed leaf with its eight children. Leaves already at
    /// `max_level` are left alone. Indices may repeat and come in any order.
    ///
    /// Children of a leaf occupy exactly the leaf's slot in the preorder, so
    /// emitting them in octant order keeps the vector sorted without a sort.
    pub fn refine_leaves(&mut self, indices: &[usize]) -> usize {
        let mut mark = vec![false; self.cells.len()];
        let mut count = 0;
        for &i in indices {
            if !mark[i] && self.cells[i].level() < self.max_level {
                mark[i] = true;
                count += 1;
            }
        }
        if count == 0 {
            return 0;
        }
        let mut out = Vec::with_capacity(self.cells.len() + 7 * count);
        for (cell, &m) in self.cells.iter().zip(mark.iter()) {
            if m {
                for octant in 0..8u8 {
                    out.push(Cell::from_key(cell.key.child(octant)));
                }
            } else {
                out.push(*cell);
            }
        }
        self.cells = out;
        debug_assert!(self.cells.windows(2).all(|w| w[0].key < w[1].key));
        count
    }
}

impl Octree {
    /// Replace complete sibling groups by their parent. `first[k]` is the
    /// index of the octant-0 child of a parent whose eight children are all
    /// leaves (they sit at `first[k]..first[k] + 8`). Returns, for every new
    /// leaf, the index of one old leaf it came from, so per-leaf data can be
    /// carried over.
    pub fn merge_siblings(&mut self, first: &[usize]) -> Vec<usize> {
        let mut starts = first.to_vec();
        starts.sort_unstable();
        starts.dedup();
        let mut out = Vec::with_capacity(self.cells.len());
        let mut from = Vec::with_capacity(self.cells.len());
        let mut s = 0;
        let mut i = 0;
        while i < self.cells.len() {
            if s < starts.len() && starts[s] == i {
                let parent = self.cells[i].key.parent().expect("root has no siblings");
                debug_assert!((0..8).all(|o| self.cells[i + o as usize].key == parent.child(o)));
                out.push(Cell::from_key(parent));
                from.push(i);
                i += 8;
                s += 1;
            } else {
                out.push(self.cells[i]);
                from.push(i);
                i += 1;
            }
        }
        self.cells = out;
        from
    }
}

/// Build the octree from a refinement predicate.
///
/// The predicate is asked, per leaf, whether it wants to be split. Leaves are
/// visited level by level so a cell is never refined twice in one pass and
/// the result does not depend on visit order.
pub fn build(root_bbox: &Aabb, max_level: u32, wants_refine: impl Fn(&Octree, &Cell) -> bool) -> Octree {
    let mut tree = Octree::new(root_bbox, max_level);
    for level in 0..max_level {
        let to_split: Vec<usize> = tree
            .cells
            .iter()
            .enumerate()
            .filter(|(_, c)| c.level() == level && wants_refine(&tree, c))
            .map(|(i, _)| i)
            .collect();
        tree.refine_leaves(&to_split);
    }
    tree
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit_box() -> Aabb {
        Aabb::new([0.0; 3], [1.0; 3])
    }

    /// Refine towards the low corner down to `max_level`: the most lopsided
    /// tree there is, good for catching ordering mistakes.
    fn corner_tree(max_level: u32) -> Octree {
        build(&unit_box(), max_level, |_, c| c.origin == [0, 0, 0])
    }

    #[test]
    fn morton_roundtrip() {
        for &(x, y, z) in &[(0u32, 0u32, 0u32), (1, 2, 4), (1023, 512, 7), (2047, 2047, 2047)] {
            assert_eq!(deinterleave(interleave([x, y, z])), [x, y, z]);
        }
    }

    #[test]
    fn child_and_parent() {
        let root = MortonKey::ROOT;
        let kids: Vec<MortonKey> = (0..8).map(|o| root.child(o)).collect();
        for (o, c) in kids.iter().enumerate() {
            assert_eq!(c.level(), 1);
            assert_eq!(c.parent(), Some(root));
            assert!(root.contains(*c));
            // Grandchildren round-trip as well.
            for g in 0..8 {
                assert_eq!(c.child(g).parent(), Some(*c), "octant {o}/{g}");
            }
        }
        assert_eq!(root.parent(), None);
        assert_eq!(root.child(5), MortonKey::from_cell_coords(1, [1, 0, 1]));
    }

    #[test]
    fn keys_of_different_cells_differ() {
        // The bug that started the re-keying: octant 0 and 1 of the root
        // shared a key, and so did level-1 (1,0,0) and level-2 (1,0,0).
        let root = MortonKey::ROOT;
        let mut all = vec![root];
        for o in 0..8 {
            let c = root.child(o);
            all.push(c);
            for g in 0..8 {
                all.push(c.child(g));
            }
        }
        let n = all.len();
        all.sort();
        all.dedup();
        assert_eq!(all.len(), n);
        assert_ne!(
            MortonKey::from_cell_coords(1, [1, 0, 0]),
            MortonKey::from_cell_coords(2, [1, 0, 0])
        );
    }

    #[test]
    fn preorder_sorts_parent_before_children() {
        let p = MortonKey::from_cell_coords(1, [1, 1, 0]);
        for o in 0..8 {
            assert!(p < p.child(o));
            assert!(p.contains(p.child(o)));
        }
        let next = MortonKey::from_cell_coords(1, [0, 0, 1]);
        assert!(p.child(7) < next, "children must sort before the next sibling");
        assert!(!p.contains(next));
    }

    #[test]
    fn refine_one_cell_gives_eight() {
        let tree = build(&unit_box(), 3, |_, cell| cell.level() == 0);
        assert_eq!(tree.num_cells(), 8);
        for c in tree.cells() {
            assert_eq!(c.level(), 1);
        }
    }

    #[test]
    fn cell_bboxes_match_the_model_box() {
        let bb = Aabb::new([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
        let tree = build(&bb, 2, |_, cell| cell.level() == 0);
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
        assert_eq!(lo, [0.0; 3]);
        assert_eq!(hi, [2.0; 3]);
    }

    #[test]
    fn cells_partition_the_root_cube() {
        let tree = build(&unit_box(), 4, |_, cell| {
            cell.level() == 0 || (cell.level() == 1 && cell.origin[0] == 0) || cell.origin == [0, 0, 0]
        });
        let vol: f64 = tree.cells().iter().map(|c| tree.cell_size(c).powi(3)).sum();
        assert!((vol - 1.0).abs() < 1e-12, "volume {vol}");
        let levels: std::collections::BTreeSet<u32> = tree.cells().iter().map(|c| c.level()).collect();
        assert!(levels.len() > 1, "levels {levels:?}");
        // Pairwise disjoint: no leaf contains another.
        for a in tree.cells() {
            for b in tree.cells() {
                if a.key != b.key {
                    assert!(!a.key.contains(b.key), "{a:?} contains {b:?}");
                }
            }
        }
    }

    #[test]
    fn lookup_survives_refinement() {
        let tree = corner_tree(5);
        assert!(tree.cells().windows(2).all(|w| w[0].key < w[1].key));
        for (i, c) in tree.cells().iter().enumerate() {
            assert_eq!(tree.find(c.key), Some(i));
            assert_eq!(c.origin, c.key.anchor());
        }
        // A key that is not a leaf (the refined corner cell) is not found.
        assert_eq!(tree.find(MortonKey::from_cell_coords(1, [0, 0, 0])), None);
    }

    #[test]
    fn leaf_containing_agrees_with_brute_force() {
        let tree = corner_tree(5);
        let step = (WORLD_SIZE / 37) as u32; // not a power of two on purpose
        for x in (0..WORLD_SIZE as u32).step_by(step as usize) {
            for y in (0..WORLD_SIZE as u32).step_by(step as usize * 3) {
                for z in [0u32, 1, step, (WORLD_SIZE - 1) as u32] {
                    let p = [x, y, z];
                    let expect = tree.cells().iter().position(|c| c.key.contains_point(p));
                    assert_eq!(tree.leaf_containing(p), expect, "point {p:?}");
                }
            }
        }
        assert_eq!(tree.leaf_containing([WORLD_SIZE as u32, 0, 0]), None);
    }

    #[test]
    fn descendants_range() {
        let tree = corner_tree(4);
        let corner = MortonKey::from_cell_coords(1, [0, 0, 0]);
        let r = tree.descendants(corner);
        // Level 1 corner refined down to 4: 7 + 7 + 8 leaves inside it.
        assert_eq!(r.len(), 22);
        for i in r.clone() {
            assert!(corner.contains(tree.cells()[i].key));
        }
        // Region of a leaf is just that leaf; region inside a leaf is empty.
        let leaf = MortonKey::from_cell_coords(1, [1, 1, 1]);
        assert_eq!(tree.descendants(leaf).len(), 1);
        assert_eq!(tree.descendants(leaf.child(0)).len(), 0);
    }

    #[test]
    fn no_cell_exceeds_max_level() {
        let tree = build(&unit_box(), 2, |_, _| true);
        for c in tree.cells() {
            assert!(c.level() <= 2);
        }
        assert_eq!(tree.num_cells(), 64);
    }
}
