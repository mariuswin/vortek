//! Turning the octree into something you can actually mesh with.
//!
//! Two jobs live here:
//!
//! 1. Neighbour lookup: given a leaf, find what is on the other side of each
//!    of its six faces. That is "a leaf of the same size" in the bulk of the
//!    mesh, and near refinements either one bigger leaf or a set of smaller
//!    ones (the hanging-node situation the transition stage absorbs).
//! 2. Balancing: no leaf may be more than one level finer than a neighbour.
//!
//! Both work on leaf indices into `Octree::cells()` and only stay valid
//! until the tree is refined again.

use crate::octree::{Cell, MortonKey, Octree, WORLD_SIZE};

/// Face directions as (axis, sign). Index order is +x, -x, +y, -y, +z, -z.
pub const FACE_DIRS: [[i64; 3]; 6] = [
    [1, 0, 0],
    [-1, 0, 0],
    [0, 1, 0],
    [0, -1, 0],
    [0, 0, 1],
    [0, 0, -1],
];

/// Index of the opposite face direction.
pub fn opposite(dir: usize) -> usize {
    dir ^ 1
}

/// What sits across one face of a leaf. Indices are leaf indices.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FaceNeighbour {
    /// Outside the root cube: a domain boundary patch.
    Boundary,
    /// One leaf of the same size.
    Same(usize),
    /// One bigger leaf; this cell's face is part of its face.
    Coarser(usize),
    /// Several smaller leaves together cover this cell's face. Under 2:1
    /// face balance there are exactly four.
    Finer(Vec<usize>),
}

/// Face neighbour table of a whole tree.
pub struct Orthotree {
    /// For each leaf index, six entries in `FACE_DIRS` order.
    pub faces: Vec<[FaceNeighbour; 6]>,
}

impl Orthotree {
    pub fn build(tree: &Octree) -> Self {
        let faces = (0..tree.num_cells())
            .map(|i| std::array::from_fn(|d| face_neighbour(tree, i, d)))
            .collect();
        Self { faces }
    }

    pub fn neighbour_of(&self, index: usize, dir: usize) -> &FaceNeighbour {
        &self.faces[index][dir]
    }
}

/// Anchor of the same-size cell offset by `off` (each component -1, 0 or 1)
/// from `cell`, or `None` if that lies outside the root cube.
fn offset_anchor(cell: &Cell, off: [i64; 3]) -> Option<[u32; 3]> {
    let mut a = cell.origin;
    for i in 0..3 {
        let v = a[i] as i64 + off[i] * cell.size as i64;
        if v < 0 || v as u64 >= WORLD_SIZE {
            return None;
        }
        a[i] = v as u32;
    }
    Some(a)
}

/// Whether any of the 26 leaves around leaf `index` (across faces,
/// edges and corners) is bigger than it.
pub fn has_coarser_neighbour(tree: &Octree, index: usize) -> bool {
    let cell = &tree.cells()[index];
    for dx in -1i64..=1 {
        for dy in -1i64..=1 {
            for dz in -1i64..=1 {
                if (dx, dy, dz) == (0, 0, 0) {
                    continue;
                }
                if let Some(anchor) = offset_anchor(cell, [dx, dy, dz]) {
                    if let Some(j) = tree.leaf_containing(anchor) {
                        if tree.cells()[j].level() < cell.level() {
                            return true;
                        }
                    }
                }
            }
        }
    }
    false
}

/// Neighbour of leaf `index` across face `dir`.
///
/// Look at the same-size region across the face. Whatever leaf contains its
/// anchor is either that region exactly, or bigger (then it covers the whole
/// face, cells are aligned), or smaller (then the region is subdivided and we
/// collect the leaves inside it that touch the face).
pub fn face_neighbour(tree: &Octree, index: usize, dir: usize) -> FaceNeighbour {
    let cell = &tree.cells()[index];
    let off = FACE_DIRS[dir];
    let Some(anchor) = offset_anchor(cell, off) else {
        return FaceNeighbour::Boundary;
    };
    let j = tree
        .leaf_containing(anchor)
        .expect("leaves partition the root cube");
    let other = &tree.cells()[j];
    if other.level() == cell.level() {
        return FaceNeighbour::Same(j);
    }
    if other.level() < cell.level() {
        return FaceNeighbour::Coarser(j);
    }

    let axis = off.iter().position(|&o| o != 0).unwrap();
    // The plane shared with `cell`, in integer units.
    let plane = if off[axis] > 0 {
        cell.origin[axis] as u64 + cell.size as u64
    } else {
        cell.origin[axis] as u64
    };
    let region = MortonKey::new(anchor, cell.level());
    let touching = tree
        .descendants(region)
        .filter(|&k| {
            let (lo, hi) = tree.cells()[k].int_bbox();
            if off[axis] > 0 {
                lo[axis] == plane
            } else {
                hi[axis] == plane
            }
        })
        .collect();
    FaceNeighbour::Finer(touching)
}

/// Which neighbours the 2:1 rule looks at.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BalanceKind {
    /// Across faces only. Enough for a valid polyMesh.
    Face,
    /// Across faces, edges and corners. Fewer distinct staircase shapes at
    /// the edge of the core, which the transition stage appreciates.
    Full,
}

pub fn balance_offsets(kind: BalanceKind) -> Vec<[i64; 3]> {
    let mut out = Vec::new();
    for x in -1..=1i64 {
        for y in -1..=1i64 {
            for z in -1..=1i64 {
                let nonzero = (x != 0) as u32 + (y != 0) as u32 + (z != 0) as u32;
                let wanted = match kind {
                    BalanceKind::Face => nonzero == 1,
                    BalanceKind::Full => nonzero >= 1,
                };
                if wanted {
                    out.push([x, y, z]);
                }
            }
        }
    }
    out
}

/// Enforce the 2:1 rule: no leaf may be more than one level finer than a
/// neighbour (of the given kind). Returns the number of leaves split.
///
/// For every leaf look at the same-size region across each face (edge,
/// corner). If a leaf two or more levels coarser covers it, that coarse leaf
/// is the one to split. Repeat until nothing changes. Only leaves at least
/// two levels above some other leaf are ever split, so this never goes
/// beyond the finest level already present and always terminates.
pub fn balance(tree: &mut Octree, kind: BalanceKind) -> usize {
    let offsets = balance_offsets(kind);
    let mut total = 0;
    loop {
        let mut split = Vec::new();
        for cell in tree.cells() {
            for &off in &offsets {
                let Some(anchor) = offset_anchor(cell, off) else {
                    continue;
                };
                let j = tree.leaf_containing(anchor).expect("leaves partition the root cube");
                if tree.cells()[j].level() + 1 < cell.level() {
                    split.push(j);
                }
            }
        }
        if split.is_empty() {
            return total;
        }
        let n = tree.refine_leaves(&split);
        debug_assert!(n > 0, "balance found violations but split nothing");
        total += n;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Aabb;

    fn box_tree(max_level: u32, refine: impl Fn(&Cell) -> bool) -> Octree {
        crate::octree::build(&Aabb::new([0.0; 3], [1.0; 3]), max_level, |_, c| refine(c))
    }

    /// Refined hard towards a point just below the x = 1/2 plane: before
    /// balancing, a level-1 cell faces level-`max` cells across that plane.
    /// (Refining towards a corner of the root would not do; that tree is
    /// balanced by construction.)
    fn spike_tree(max_level: u32) -> Octree {
        let w = WORLD_SIZE as u32;
        let p = [w / 2 - 1, w / 3, w / 3];
        box_tree(max_level, move |c| c.key.contains_point(p))
    }

    fn face_area(c: &Cell) -> u64 {
        (c.size as u64) * (c.size as u64)
    }

    /// Neighbour relations must be mutual and cover each face exactly.
    fn check_consistent(tree: &Octree, ortho: &Orthotree) {
        for (i, faces) in ortho.faces.iter().enumerate() {
            let me = &tree.cells()[i];
            for (d, f) in faces.iter().enumerate() {
                let back = opposite(d);
                match f {
                    FaceNeighbour::Boundary => {}
                    FaceNeighbour::Same(j) => {
                        assert_eq!(ortho.faces[*j][back], FaceNeighbour::Same(i));
                    }
                    FaceNeighbour::Coarser(j) => {
                        assert!(tree.cells()[*j].level() < me.level());
                        match &ortho.faces[*j][back] {
                            FaceNeighbour::Finer(list) => assert!(list.contains(&i)),
                            other => panic!("cell {i} sees coarser {j}, which sees {other:?}"),
                        }
                    }
                    FaceNeighbour::Finer(list) => {
                        let area: u64 = list.iter().map(|&k| face_area(&tree.cells()[k])).sum();
                        assert_eq!(area, face_area(me), "cell {i} dir {d}: finer leaves do not tile the face");
                        for &k in list {
                            assert_eq!(ortho.faces[k][back], FaceNeighbour::Coarser(i));
                        }
                    }
                }
            }
        }
    }

    /// Brute force: do two leaves touch (face, edge or corner)?
    fn touch(a: &Cell, b: &Cell) -> (bool, bool) {
        let (alo, ahi) = a.int_bbox();
        let (blo, bhi) = b.int_bbox();
        let mut shared_dims = 0;
        for i in 0..3 {
            if alo[i] > bhi[i] || blo[i] > ahi[i] {
                return (false, false);
            }
            if alo[i] < bhi[i] && blo[i] < ahi[i] {
                shared_dims += 1; // overlap of positive length
            }
        }
        (true, shared_dims == 2)
    }

    fn max_jump(tree: &Octree, faces_only: bool) -> u32 {
        let mut worst = 0;
        for a in tree.cells() {
            for b in tree.cells() {
                let (touching, face) = touch(a, b);
                if a.key != b.key && touching && (face || !faces_only) {
                    worst = worst.max(a.level().abs_diff(b.level()));
                }
            }
        }
        worst
    }

    #[test]
    fn single_leaf_has_six_boundaries() {
        let tree = box_tree(2, |_| false);
        let ortho = Orthotree::build(&tree);
        assert_eq!(tree.num_cells(), 1);
        for d in 0..6 {
            assert_eq!(ortho.faces[0][d], FaceNeighbour::Boundary);
        }
    }

    #[test]
    fn uniform_level_one_neighbours() {
        let tree = box_tree(2, |c| c.level() == 0);
        let ortho = Orthotree::build(&tree);
        assert_eq!(tree.num_cells(), 8);
        for (i, faces) in ortho.faces.iter().enumerate() {
            let boundary = faces.iter().filter(|f| **f == FaceNeighbour::Boundary).count();
            let same = faces.iter().filter(|f| matches!(f, FaceNeighbour::Same(_))).count();
            // Corner cells of a 2x2x2 block: 3 faces outside, 3 inside.
            assert_eq!((boundary, same), (3, 3), "cell {i}");
        }
        check_consistent(&tree, &ortho);
    }

    #[test]
    fn refinement_gives_coarser_and_finer_sides() {
        let mut tree = box_tree(3, |c| c.level() == 0);
        let i = tree.find(MortonKey::from_cell_coords(1, [1, 0, 0])).unwrap();
        tree.refine_leaves(&[i]);
        let ortho = Orthotree::build(&tree);

        // The -x side of the refined block faces the untouched (0,0,0) cell.
        let big = tree.find(MortonKey::from_cell_coords(1, [0, 0, 0])).unwrap();
        match &ortho.faces[big][0] {
            FaceNeighbour::Finer(list) => assert_eq!(list.len(), 4),
            other => panic!("expected four finer leaves, got {other:?}"),
        }
        let small = tree.find(MortonKey::from_cell_coords(2, [2, 0, 0])).unwrap();
        assert_eq!(ortho.faces[small][1], FaceNeighbour::Coarser(big));
        check_consistent(&tree, &ortho);
    }

    #[test]
    fn unbalanced_tree_neighbours_are_consistent() {
        // Finer lists with mixed levels behind one face.
        let tree = spike_tree(5);
        let ortho = Orthotree::build(&tree);
        check_consistent(&tree, &ortho);
    }

    #[test]
    fn face_balance_removes_face_jumps() {
        let mut tree = spike_tree(5);
        assert!(max_jump(&tree, true) > 1, "test setup has nothing to fix");
        let split = balance(&mut tree, BalanceKind::Face);
        assert!(split > 0);
        assert!(max_jump(&tree, true) <= 1);
        let ortho = Orthotree::build(&tree);
        check_consistent(&tree, &ortho);
        // Under face balance a Finer face is always exactly four leaves.
        for faces in &ortho.faces {
            for f in faces {
                if let FaceNeighbour::Finer(list) = f {
                    assert_eq!(list.len(), 4);
                }
            }
        }
    }

    #[test]
    fn full_balance_removes_edge_and_corner_jumps() {
        let mut tree = spike_tree(5);
        balance(&mut tree, BalanceKind::Face);
        let face_only = tree.num_cells();
        let mut tree = spike_tree(5);
        balance(&mut tree, BalanceKind::Full);
        assert!(max_jump(&tree, false) <= 1);
        assert!(tree.num_cells() >= face_only);
        // Balancing a balanced tree is a no-op.
        assert_eq!(balance(&mut tree, BalanceKind::Full), 0);
    }

    #[test]
    fn balance_stops_at_max_level() {
        // Refined everywhere to max level: nothing to do, and no endless loop.
        let mut tree = box_tree(3, |_| true);
        assert_eq!(balance(&mut tree, BalanceKind::Full), 0);
    }
}
