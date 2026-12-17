//! The mesh in OpenFOAM's polyMesh layout, and building it from the hex core.
//!
//! Layout (same as OpenFOAM): faces are point lists ordered so the right-hand
//! normal points out of the owner. Internal faces come first, sorted by
//! owner then neighbour, with owner < neighbour. Boundary faces follow,
//! grouped by patch.
//!
//! Building the core: every face is emitted at the size of the smaller of
//! the two cells it separates, so a coarse cell next to finer ones simply
//! has more faces. Hanging nodes: any mesh point lying on a face's edge is
//! inserted into that face, so every cell edge is split the same way in all
//! faces that use it. That is what turns a 2:1 hex core into valid
//! polyhedra without any special cases.

use crate::classify::CellClass;
use crate::octree::{Cell, Octree};
use crate::orthotree::{opposite, FaceNeighbour, Orthotree, FACE_DIRS};
use crate::HashMap;

/// The OpenFOAM type of a patch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PatchKind {
    Patch,
    Wall,
    /// A symmetry plane (OpenFOAM's `symmetry`, which also takes patches
    /// that are not quite flat).
    Symmetry,
}

impl PatchKind {
    /// The name OpenFOAM gives the type.
    pub fn openfoam_type(self) -> &'static str {
        match self {
            PatchKind::Patch => "patch",
            PatchKind::Wall => "wall",
            PatchKind::Symmetry => "symmetry",
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Patch {
    pub name: String,
    pub kind: PatchKind,
    pub start: usize,
    pub size: usize,
}

#[derive(Clone, Debug, Default)]
pub struct PolyMesh {
    pub points: Vec<[f64; 3]>,
    pub faces: Vec<Vec<u32>>,
    pub owner: Vec<u32>,
    /// One entry per internal face.
    pub neighbour: Vec<u32>,
    pub patches: Vec<Patch>,
    pub n_cells: usize,
}

impl PolyMesh {
    pub fn n_internal_faces(&self) -> usize {
        self.neighbour.len()
    }
}

/// Patch indices used by `core_mesh`.
pub const PATCH_DOMAIN: usize = 0;
pub const PATCH_GAP: usize = 1;

/// Corners of the face of `cell` in direction `dir`, ordered so the normal
/// points along `dir` (out of the cell).
fn face_quad(cell: &Cell, dir: usize) -> [[u32; 3]; 4] {
    let axis = dir / 2;
    let positive = FACE_DIRS[dir][axis] > 0;
    let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
    let (lo, hi) = cell.int_bbox();
    let plane = if positive { hi[axis] } else { lo[axis] };
    let p = |uu: u64, vv: u64| {
        let mut q = [0u32; 3];
        q[axis] = plane as u32;
        q[u] = uu as u32;
        q[v] = vv as u32;
        q
    };
    // e_u x e_v = e_axis for cyclic (axis, u, v).
    let quad = [p(lo[u], lo[v]), p(hi[u], lo[v]), p(hi[u], hi[v]), p(lo[u], hi[v])];
    if positive {
        quad
    } else {
        [quad[0], quad[3], quad[2], quad[1]]
    }
}

struct RawFace {
    quad: [[u32; 3]; 4],
    from: u32,
    to: Option<u32>,
    patch: usize,
}

/// Points sorted along every axis-parallel line they sit on, for finding
/// hanging nodes on an edge with a binary search.
struct Lines {
    lines: HashMap<(u8, u32, u32), Vec<u32>>,
}

impl Lines {
    fn new(points: &[[u32; 3]]) -> Self {
        let mut lines: HashMap<(u8, u32, u32), Vec<u32>> = HashMap::default();
        for p in points {
            for a in 0..3 {
                let (u, v) = ((a + 1) % 3, (a + 2) % 3);
                lines.entry((a as u8, p[u], p[v])).or_default().push(p[a]);
            }
        }
        for l in lines.values_mut() {
            l.sort_unstable();
            l.dedup();
        }
        Lines { lines }
    }

    /// Points strictly between `a` and `b` (axis-parallel), in order from a.
    fn between(&self, a: [u32; 3], b: [u32; 3], out: &mut Vec<[u32; 3]>) {
        let axis = (0..3).find(|&i| a[i] != b[i]).expect("degenerate edge");
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        let Some(line) = self.lines.get(&(axis as u8, a[u], a[v])) else {
            return;
        };
        let (lo, hi) = (a[axis].min(b[axis]), a[axis].max(b[axis]));
        let start = line.partition_point(|&x| x <= lo);
        let end = line.partition_point(|&x| x < hi);
        let mk = |x: u32| {
            let mut p = a;
            p[axis] = x;
            p
        };
        if a[axis] < b[axis] {
            for &x in &line[start..end] {
                out.push(mk(x));
            }
        } else {
            for &x in line[start..end].iter().rev() {
                out.push(mk(x));
            }
        }
    }
}

/// The hex core as a polyMesh. Patches: `domain` (outer faces of the root
/// cube) and `gap` (faces towards gap, cut or solid leaves; this is where
/// the transition fill will attach).
pub fn core_mesh(tree: &Octree, ortho: &Orthotree, class: &[CellClass]) -> PolyMesh {
    let cells = tree.cells();
    let mut cell_id = vec![u32::MAX; cells.len()];
    let mut n_cells = 0u32;
    for (i, c) in class.iter().enumerate() {
        if *c == CellClass::Core {
            cell_id[i] = n_cells;
            n_cells += 1;
        }
    }
    let is_core = |i: usize| cell_id[i] != u32::MAX;

    // Pass 1: faces as integer quads.
    let mut raw = Vec::new();
    for i in 0..cells.len() {
        if !is_core(i) {
            continue;
        }
        let me = cell_id[i];
        for d in 0..6 {
            let own = || face_quad(&cells[i], d);
            let boundary = |patch| RawFace { quad: own(), from: me, to: None, patch };
            match &ortho.faces[i][d] {
                FaceNeighbour::Boundary => raw.push(boundary(PATCH_DOMAIN)),
                FaceNeighbour::Same(j) | FaceNeighbour::Coarser(j) => {
                    let j = *j;
                    let same = matches!(ortho.faces[i][d], FaceNeighbour::Same(_));
                    if !is_core(j) {
                        raw.push(boundary(PATCH_GAP));
                    } else if !same || i < j {
                        // Same-size pairs once; small-big pairs from the small side.
                        raw.push(RawFace { quad: own(), from: me, to: Some(cell_id[j]), patch: usize::MAX });
                    }
                }
                FaceNeighbour::Finer(list) => {
                    // Core pieces are emitted by the small cells; the rest
                    // become gap faces of this cell.
                    for &k in list {
                        if !is_core(k) {
                            let q = face_quad(&cells[k], opposite(d));
                            raw.push(RawFace {
                                quad: [q[0], q[3], q[2], q[1]],
                                from: me,
                                to: None,
                                patch: PATCH_GAP,
                            });
                        }
                    }
                }
            }
        }
    }

    // Points: every quad corner.
    let mut point_id: HashMap<[u32; 3], u32> = HashMap::default();
    let mut int_points: Vec<[u32; 3]> = Vec::new();
    for f in &raw {
        for p in f.quad {
            point_id.entry(p).or_insert_with(|| {
                int_points.push(p);
                (int_points.len() - 1) as u32
            });
        }
    }
    let lines = Lines::new(&int_points);

    // Pass 2: polygons with hanging nodes.
    let mut b = Builder::new(&[("domain", PatchKind::Patch), ("gap", PatchKind::Wall)]);
    let mut buf = Vec::new();
    for f in raw {
        let mut pts = Vec::with_capacity(8);
        for k in 0..4 {
            let a = f.quad[k];
            let q = f.quad[(k + 1) % 4];
            pts.push(point_id[&a]);
            buf.clear();
            lines.between(a, q, &mut buf);
            pts.extend(buf.iter().map(|p| point_id[p]));
        }
        match f.to {
            Some(t) => b.internal(pts, f.from, t),
            None => b.boundary(pts, f.from, f.patch),
        }
    }

    let scale = tree.root_size / crate::octree::WORLD_SIZE as f64;
    let points = int_points
        .iter()
        .map(|p| {
            [
                tree.origin[0] + p[0] as f64 * scale,
                tree.origin[1] + p[1] as f64 * scale,
                tree.origin[2] + p[2] as f64 * scale,
            ]
        })
        .collect();
    b.finish(points, n_cells as usize)
}

/// Remove points that sit on a single edge between two others: they are
/// only kinks in that edge, and every face through them zig-zags. In the
/// dual these are the centroids of interior tet faces, and without them
/// the dual faces run straight from tet centroid to tet centroid, much
/// flatter. Only points with `removable[p]` go, and only where every face
/// keeps at least three points. Points no face uses are dropped as well.
/// Points are renumbered; `keep` maps old
/// point indices to new ones (`u32::MAX` for removed).
pub fn drop_edge_kinks(mesh: &mut PolyMesh, removable: &[bool]) -> Vec<u32> {
    let np = mesh.points.len();
    let mut nbrs: Vec<[u32; 3]> = vec![[u32::MAX; 3]; np];
    let mut degree = vec![0u8; np];
    let note = |a: u32, b: u32, nbrs: &mut Vec<[u32; 3]>, degree: &mut Vec<u8>| {
        let (ai, d) = (a as usize, degree[a as usize] as usize);
        if nbrs[ai][..d.min(3)].contains(&b) {
            return;
        }
        if d < 3 {
            nbrs[ai][d] = b;
        }
        degree[ai] = degree[ai].saturating_add(1).min(3);
    };
    for f in &mesh.faces {
        for k in 0..f.len() {
            let (a, b) = (f[k], f[(k + 1) % f.len()]);
            note(a, b, &mut nbrs, &mut degree);
            note(b, a, &mut nbrs, &mut degree);
        }
    }
    // Points no face uses any more go too.
    let mut drop: Vec<bool> = (0..np).map(|p| degree[p] == 0 || (removable[p] && degree[p] == 2)).collect();
    // A face must keep three points; give a point back if it would not.
    for f in &mesh.faces {
        let left = f.iter().filter(|&&p| !drop[p as usize]).count();
        if left < 3 {
            for &p in f {
                drop[p as usize] = false;
            }
        }
    }
    let mut keep = vec![u32::MAX; np];
    let mut points = Vec::with_capacity(np);
    for p in 0..np {
        if !drop[p] {
            keep[p] = points.len() as u32;
            points.push(mesh.points[p]);
        }
    }
    for f in &mut mesh.faces {
        f.retain(|&p| !drop[p as usize]);
        for p in f.iter_mut() {
            *p = keep[*p as usize];
        }
    }
    mesh.points = points;
    keep
}

/// Collects faces in any order and sorts them into polyMesh layout.
pub struct Builder {
    faces: Vec<(Vec<u32>, u32, Option<u32>, usize)>,
    patches: Vec<(String, PatchKind)>,
    /// Optional per-face tag for diagnostics, set with `tag`.
    tags: Vec<u8>,
    current_tag: u8,
}

/// A face without repeated neighbouring points and without spikes (a point
/// visited and left the same way, `x y x`), or `None` if fewer than three
/// points are left. Where layer columns fan round a sharp edge, faces at
/// the wall run together into edges and points, and the two halves of a
/// strip quad share their centre, which turns the face across its diagonal
/// into a spike.
fn squeeze(mut pts: Vec<u32>) -> Option<Vec<u32>> {
    loop {
        pts.dedup();
        while pts.len() > 1 && pts.first() == pts.last() {
            pts.pop();
        }
        let n = pts.len();
        if n < 3 {
            return None;
        }
        let Some(i) = (0..n).find(|&i| pts[(i + n - 1) % n] == pts[(i + 1) % n]) else {
            return Some(pts);
        };
        // Drop the tip and one copy of the point it hangs off.
        let (a, b) = (i, (i + 1) % n);
        let (hi, lo) = (a.max(b), a.min(b));
        pts.remove(hi);
        pts.remove(lo);
    }
}

impl Builder {
    pub fn new(patches: &[(&str, PatchKind)]) -> Self {
        Builder {
            faces: Vec::new(),
            patches: patches.iter().map(|(n, k)| (n.to_string(), *k)).collect(),
            tags: Vec::new(),
            current_tag: 0,
        }
    }

    /// Tag the faces added from now on (diagnostics only).
    pub fn tag(&mut self, t: u8) {
        self.current_tag = t;
    }

    /// Face between cells `from` and `to`, points ordered so the normal
    /// points out of `from`. Flipped here if `from` is not the owner.
    pub fn internal(&mut self, pts: Vec<u32>, from: u32, to: u32) {
        debug_assert_ne!(from, to);
        let Some(mut pts) = squeeze(pts) else { return };
        if to < from {
            pts.reverse();
            self.faces.push((pts, to, Some(from), usize::MAX));
        } else {
            self.faces.push((pts, from, Some(to), usize::MAX));
        }
        self.tags.push(self.current_tag);
    }

    /// Boundary face of `owner`, normal pointing out of it.
    pub fn boundary(&mut self, pts: Vec<u32>, owner: u32, patch: usize) {
        debug_assert!(patch < self.patches.len());
        let Some(pts) = squeeze(pts) else { return };
        self.faces.push((pts, owner, None, patch));
        self.tags.push(self.current_tag);
    }

    pub fn finish(self, points: Vec<[f64; 3]>, n_cells: usize) -> PolyMesh {
        self.finish_tagged(points, n_cells).0
    }

    /// `finish`, plus the tags in final face order.
    pub fn finish_tagged(mut self, points: Vec<[f64; 3]>, n_cells: usize) -> (PolyMesh, Vec<u8>) {
        let mut order: Vec<usize> = (0..self.faces.len()).collect();
        order.sort_by_key(|&i| {
            let f = &self.faces[i];
            match f.2 {
                Some(n) => (0usize, f.1, n, i),
                None => (1 + f.3, f.1, 0, i),
            }
        });
        let tags: Vec<u8> = order.iter().map(|&i| self.tags[i]).collect();
        let mut slots: Vec<Option<(Vec<u32>, u32, Option<u32>, usize)>> = self.faces.drain(..).map(Some).collect();
        self.faces = order.iter().map(|&i| slots[i].take().unwrap()).collect();
        let n_internal = self.faces.iter().filter(|f| f.2.is_some()).count();
        let mut patches: Vec<Patch> = self
            .patches
            .into_iter()
            .map(|(name, kind)| Patch { name, kind, start: 0, size: 0 })
            .collect();
        for f in &self.faces[n_internal..] {
            patches[f.3].size += 1;
        }
        let mut start = n_internal;
        for p in &mut patches {
            p.start = start;
            start += p.size;
        }
        let mesh = PolyMesh {
            points,
            owner: self.faces.iter().map(|f| f.1).collect(),
            neighbour: self.faces[..n_internal].iter().map(|f| f.2.unwrap()).collect(),
            faces: self.faces.into_iter().map(|f| f.0).collect(),
            patches,
            n_cells,
        };
        (mesh, tags)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kinks_go_corners_stay() {
        // Two cells: unit cubes side by side, with an extra point in the
        // middle of the top edge of the shared face (a kink, degree 2) and
        // one in the middle of the shared face's bottom edge that is not
        // removable.
        let mut pts: Vec<[f64; 3]> = Vec::new();
        for x in 0..3 {
            for y in 0..2 {
                for z in 0..2 {
                    pts.push([x as f64, y as f64, z as f64]);
                }
            }
        }
        let id = |x: u32, y: u32, z: u32| x * 4 + y * 2 + z;
        pts.push([1.0, 0.5, 1.0]); // 12: on edge (1,0,1)-(1,1,1)
        let mut b = Builder::new(&[("all", PatchKind::Patch)]);
        b.internal(vec![id(1, 0, 0), id(1, 1, 0), id(1, 1, 1), 12, id(1, 0, 1)], 0, 1);
        for (c, x0) in [(0u32, 0u32), (1, 1)] {
            let x1 = x0 + 1;
            if x0 == 0 {
                b.boundary(vec![id(0, 0, 0), id(0, 0, 1), id(0, 1, 1), id(0, 1, 0)], c, 0);
            } else {
                b.boundary(vec![id(2, 0, 0), id(2, 1, 0), id(2, 1, 1), id(2, 0, 1)], c, 0);
            }
            b.boundary(vec![id(x0, 0, 0), id(x1, 0, 0), id(x1, 0, 1), id(x0, 0, 1)], c, 0);
            b.boundary(vec![id(x0, 1, 0), id(x0, 1, 1), id(x1, 1, 1), id(x1, 1, 0)], c, 0);
            b.boundary(vec![id(x0, 0, 0), id(x0, 1, 0), id(x1, 1, 0), id(x1, 0, 0)], c, 0);
            let top = if x0 == 0 {
                vec![id(0, 0, 1), id(1, 0, 1), 12, id(1, 1, 1), id(0, 1, 1)]
            } else {
                vec![id(1, 0, 1), id(2, 0, 1), id(2, 1, 1), id(1, 1, 1), 12]
            };
            b.boundary(top, c, 0);
        }
        let mut mesh = b.finish(pts, 2);
        assert!(crate::check::check(&mesh).is_ok());
        let mut removable = vec![false; 13];
        removable[12] = true;
        removable[id(1, 0, 1) as usize] = true; // a corner: degree 3, stays
        let keep = drop_edge_kinks(&mut mesh, &removable);
        assert_eq!(keep[12], u32::MAX);
        assert_ne!(keep[id(1, 0, 1) as usize], u32::MAX);
        assert_eq!(mesh.points.len(), 12);
        assert!(mesh.faces.iter().all(|f| f.len() == 4));
        assert!(crate::check::check(&mesh).is_ok());
    }
    use crate::check::check;
    use crate::orthotree::{balance, BalanceKind};
    use crate::Aabb;

    fn all_core(tree: &Octree) -> Vec<CellClass> {
        vec![CellClass::Core; tree.num_cells()]
    }

    fn mesh_of(tree: &Octree, class: &[CellClass]) -> PolyMesh {
        core_mesh(tree, &Orthotree::build(tree), class)
    }

    #[test]
    fn uniform_block() {
        let tree = crate::octree::build(&Aabb::new([0.0; 3], [1.0; 3]), 2, |_, _| true);
        let mesh = mesh_of(&tree, &all_core(&tree));
        let r = check(&mesh);
        assert!(r.is_ok(), "{r}");
        // 4x4x4 hexes: 3*4*4*3 internal faces, 6*16 boundary faces, 5^3 points.
        assert_eq!(mesh.n_cells, 64);
        assert_eq!(mesh.n_internal_faces(), 144);
        assert_eq!(mesh.faces.len() - 144, 96);
        assert_eq!(mesh.points.len(), 125);
        assert!((r.total_volume - 1.0).abs() < 1e-12);
    }

    #[test]
    fn hanging_nodes_make_valid_polyhedra() {
        let w = crate::octree::WORLD_SIZE as u32;
        let p = [w / 2 - 1, w / 3, w / 3];
        let mut tree = crate::octree::build(&Aabb::new([0.0; 3], [1.0; 3]), 5, |_, c| c.key.contains_point(p));
        for kind in [BalanceKind::Face, BalanceKind::Full] {
            balance(&mut tree, kind);
            let mesh = mesh_of(&tree, &all_core(&tree));
            let r = check(&mesh);
            assert!(r.is_ok(), "{kind:?}: {r}");
            assert!((r.total_volume - 1.0).abs() < 1e-12);
            // Coarse cells next to fine ones carry hanging nodes.
            assert!(r.face_sizes.keys().any(|&n| n > 4), "{:?}", r.face_sizes);
        }
    }

    #[test]
    fn core_with_a_hole_has_gap_patch() {
        // Knock out the leaves around the centre; their faces become `gap`.
        let tree = crate::octree::build(&Aabb::new([0.0; 3], [1.0; 3]), 3, |_, c| c.level() < 2 || c.origin == [0; 3]);
        let class: Vec<CellClass> = tree
            .cells()
            .iter()
            .map(|c| {
                let ctr = tree.cell_center(c);
                if (0..3).all(|i| (ctr[i] - 0.5).abs() < 0.3) {
                    CellClass::Gap
                } else {
                    CellClass::Core
                }
            })
            .collect();
        let mesh = mesh_of(&tree, &class);
        let r = check(&mesh);
        assert!(r.is_ok(), "{r}");
        assert!(mesh.patches[PATCH_GAP].size > 0);
        // 16 quads per side of the cube, but the refined corner cell puts
        // four instead of one on each of its three outer faces.
        assert_eq!(mesh.patches[PATCH_DOMAIN].size, 6 * 16 + 3 * 3);
    }
}
