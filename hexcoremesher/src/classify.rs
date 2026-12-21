//! Which octree leaves become hex core.
//!
//! Three steps, see docs/DESIGN.md pipeline 5-8:
//!
//! 1. `refine_near_surface`: a sizing rule that refines towards the surface
//!    with a band that scales with each level's cell size, so the grading
//!    away from the wall comes out by itself.
//! 2. `flood_fill`: leaves touched by the surface are `Cut`. Starting from a
//!    material point, flood across faces shared by two uncut leaves; what is
//!    reached is fluid, the rest is `Solid`. Sound for closed surfaces: the
//!    segment between two adjacent uncut leaves stays inside their closed
//!    boxes, which no triangle touches, so the flood never crosses the
//!    surface. On an open surface the flood leaks through holes larger than
//!    the local cells; `solid_points` turns that into an error.
//! 3. `carve_gap`: fluid leaves within a keep-out distance of the surface are
//!    moved to `Gap`. That is the room for the layers and the transition.

use crate::bvh::TriangleBvh;
use crate::octree::{Octree, WORLD_SIZE};
use crate::orthotree::{FaceNeighbour, Orthotree};
use crate::Aabb;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CellClass {
    /// Fluid, far enough from the wall: becomes a hex.
    Core,
    /// Fluid, but within the keep-out distance: removed, the gap is
    /// meshed by layers and the transition fill.
    Gap,
    /// Touched by the surface.
    Cut,
    /// Not reachable from the material point.
    Solid,
}

#[derive(Clone, Debug, PartialEq)]
pub enum FillError {
    /// The material point is outside the root cube.
    SeedOutsideDomain([f64; 3]),
    /// The material point sits in a leaf the surface touches; move it away
    /// from the wall or refine less there.
    SeedInCutCell([f64; 3]),
    /// The flood reached a point that was declared solid: the surface has a
    /// hole bigger than the cells around it.
    Leaked([f64; 3]),
}

impl std::fmt::Display for FillError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FillError::SeedOutsideDomain(p) => write!(f, "material point {p:?} is outside the octree domain"),
            FillError::SeedInCutCell(p) => write!(f, "material point {p:?} lies in a cell the surface touches"),
            FillError::Leaked(p) => write!(f, "flood fill leaked into {p:?}, which should be solid: surface has a hole"),
        }
    }
}

impl std::error::Error for FillError {}

/// Is the surface possibly closer than `limit` to some point of `bbox`?
/// Uses centre distance minus half the diagonal, a lower bound on the true
/// box distance: cheap, and it errs towards "close". The query radius is
/// capped, so boxes far from the surface cost next to nothing.
fn box_closer_than(bvh: &TriangleBvh, bbox: &Aabb, limit: f64) -> bool {
    let c = bbox.center();
    let half_diag = 0.5
        * ((bbox.max[0] - bbox.min[0]).powi(2)
            + (bbox.max[1] - bbox.min[1]).powi(2)
            + (bbox.max[2] - bbox.min[2]).powi(2))
        .sqrt();
    limit + half_diag > 0.0 && bvh.closest_point_within(c, limit + half_diag).is_some()
}

/// Build the octree for `sizing`: everything down to the coarse level,
/// then towards the surface down to the wall level, then balance.
///
/// Buffer layers: beyond the keep-out distance we want `b` cells of the
/// wall size, then `b` cells of twice that, and so on. Level `l` therefore
/// has to reach out to `keep_out + b * (h_W + 2 h_W + ... + h_l)`, which is
/// `keep_out + b * (2 h_l - h_W)`. A cell of size `s = 2 h_l` is split when
/// it comes closer than `keep_out + b * (s - h_W)`. The distance used is a
/// lower bound, so bands come out a little wider, never narrower.
pub fn refine_near_surface(root: &Aabb, bvh: &TriangleBvh, sizing: &crate::settings::Sizing) -> Octree {
    refine_near_surfaces(root, bvh, None, None, sizing)
}

/// `refine_near_surface`, with walls that carry no layers (`bare`) only
/// refined down to the coarser `bare_level`.
///
/// With a `field` (refinement from a solution), a cell is also split while
/// it is bigger than the smallest target size inside it.
pub fn refine_near_surfaces(
    root: &Aabb,
    layered: &TriangleBvh,
    bare: Option<&TriangleBvh>,
    field: Option<&crate::refine::SizeField>,
    sizing: &crate::settings::Sizing,
) -> Octree {
    let b = sizing.buffer_layers as f64;
    let max_level = field.map_or(sizing.wall_level, |f| f.max_level().max(sizing.wall_level));
    let mut tree = crate::octree::build(root, max_level, |t, c| {
        if c.level() < sizing.coarse_level {
            return true;
        }
        let s = t.cell_size(c);
        let bb = t.cell_bbox(c);
        if c.level() < sizing.wall_level
            && box_closer_than(layered, &bb, sizing.keep_out + b * (s - sizing.wall_cell))
        {
            return true;
        }
        if let Some(field) = field {
            if s > field.min_target(c.level(), bb.center()) {
                return true;
            }
        }
        match bare {
            Some(bare) if c.level() < sizing.bare_level => {
                box_closer_than(bare, &bb, sizing.keep_out + b * (s - sizing.bare_cell))
            }
            _ => false,
        }
    });
    crate::orthotree::balance(&mut tree, sizing.balance);
    tree
}

/// Leaves touched by the surface. The box is grown by a hair so a triangle
/// lying in a cell face is seen by the cells on both sides even after
/// rounding.
pub fn mark_cut(tree: &Octree, bvh: &TriangleBvh) -> Vec<bool> {
    let eps = 1e-9 * tree.root_size;
    tree.cells()
        .iter()
        .map(|c| {
            let mut bb = tree.cell_bbox(c);
            for i in 0..3 {
                bb.min[i] -= eps;
                bb.max[i] += eps;
            }
            bvh.any_in(&bb)
        })
        .collect()
}

/// Integer point of the root cube for a model point, `None` if outside.
pub fn to_int_point(tree: &Octree, p: [f64; 3]) -> Option<[u32; 3]> {
    let mut out = [0u32; 3];
    for i in 0..3 {
        let u = (p[i] - tree.origin[i]) / tree.root_size * WORLD_SIZE as f64;
        if !(u >= 0.0 && u < WORLD_SIZE as f64) {
            return None;
        }
        out[i] = u as u32;
    }
    Some(out)
}

/// Flood fill from `seed`. Returns `Core` for reached leaves, `Cut` and
/// `Solid` for the others. `solid_points` must not be reached.
pub fn flood_fill(
    tree: &Octree,
    ortho: &Orthotree,
    cut: &[bool],
    seed: [f64; 3],
    solid_points: &[[f64; 3]],
) -> Result<Vec<CellClass>, FillError> {
    let start = to_int_point(tree, seed)
        .and_then(|p| tree.leaf_containing(p))
        .ok_or(FillError::SeedOutsideDomain(seed))?;
    if cut[start] {
        return Err(FillError::SeedInCutCell(seed));
    }

    let mut class: Vec<CellClass> = cut
        .iter()
        .map(|&c| if c { CellClass::Cut } else { CellClass::Solid })
        .collect();
    class[start] = CellClass::Core;
    let mut stack = vec![start];
    let visit = |j: usize, class: &mut Vec<CellClass>, stack: &mut Vec<usize>| {
        if class[j] == CellClass::Solid {
            class[j] = CellClass::Core;
            stack.push(j);
        }
    };
    while let Some(i) = stack.pop() {
        for f in ortho.faces[i].iter() {
            match f {
                FaceNeighbour::Boundary => {}
                FaceNeighbour::Same(j) | FaceNeighbour::Coarser(j) => visit(*j, &mut class, &mut stack),
                FaceNeighbour::Finer(list) => {
                    for &j in list {
                        visit(j, &mut class, &mut stack);
                    }
                }
            }
        }
    }

    for &p in solid_points {
        if let Some(i) = to_int_point(tree, p).and_then(|q| tree.leaf_containing(q)) {
            if class[i] == CellClass::Core {
                return Err(FillError::Leaked(p));
            }
        }
    }
    Ok(class)
}

/// Move fluid leaves closer than `keep_out` to the surface into the gap.
/// Uses the conservative box distance, so it may carve slightly more than
/// asked, never less. Returns how many leaves were carved.
pub fn carve_gap(tree: &Octree, bvh: &TriangleBvh, class: &mut [CellClass], keep_out: f64) -> usize {
    carve_gap_multi(tree, &[(bvh, keep_out)], class)
}

/// `carve_gap` against several surfaces at once, each with its own
/// distance. Used with the wall (layer stack + peel) and the layer top
/// (peel only): at convex corners the stretched layer top reaches further
/// out than the stack height, and the core must clear it too.
pub fn carve_gap_multi(tree: &Octree, surfaces: &[(&TriangleBvh, f64)], class: &mut [CellClass]) -> usize {
    let with_cells: Vec<(&TriangleBvh, f64, f64)> = surfaces.iter().map(|&(b, d)| (b, d, 0.0)).collect();
    carve_gap_local(tree, &with_cells, class)
}

/// `carve_gap_multi` where a surface's distance can be counted in cells:
/// `(surface, d, k)` carves within `min(d, k * cell size)` of it (within
/// `d` if `k` is 0). For walls without layers, whose neighbouring cells
/// may be finer than the size the distance was set for.
pub fn carve_gap_local(tree: &Octree, surfaces: &[(&TriangleBvh, f64, f64)], class: &mut [CellClass]) -> usize {
    let mut n = 0;
    for (i, c) in tree.cells().iter().enumerate() {
        if class[i] != CellClass::Core {
            continue;
        }
        let bb = tree.cell_bbox(c);
        // In cells, of the coarsest neighbour: a fine cell beside a
        // carved coarse one would otherwise stick out into the gap, with
        // gap on two sides (failed face pyramids on the Ahmed floor).
        let size = || {
            tree.cell_size(c) * if crate::orthotree::has_coarser_neighbour(tree, i) { 2.0 } else { 1.0 }
        };
        if surfaces.iter().any(|&(bvh, d, k)| box_closer_than(bvh, &bb, if k > 0.0 { d.min(k * size()) } else { d })) {
            class[i] = CellClass::Gap;
            n += 1;
        }
    }
    n
}

/// Like `carve_gap` for a layered wall (or its top surface) whose extruded
/// stack height varies per triangle (`tri_stack[t]`): carves fluid cells
/// closer than `tri_stack[t] + clamp(peel_layers * local_cell_size, tri_edge[t], top_clearance)`.
/// Never pinching the transition gap below `1.0 * tri_edge[t]` avoids forcing
/// dense tiny Steiner tets into a narrow slot above wide prism-top triangles.
#[allow(clippy::too_many_arguments)]
pub fn carve_gap_local_wall(
    tree: &Octree,
    surface_bvh: &TriangleBvh,
    tri_stack: &[f64],
    tri_edge: &[f64],
    max_stack: f64,
    top_clearance: f64,
    peel_layers: f64,
    class: &mut [CellClass],
) -> usize {
    let mut n = 0;
    let search_cap = max_stack + top_clearance;
    for (i, c) in tree.cells().iter().enumerate() {
        if class[i] != CellClass::Core {
            continue;
        }
        let bb = tree.cell_bbox(c);
        let center = bb.center();
        let half_diag = 0.5
            * ((bb.max[0] - bb.min[0]).powi(2)
                + (bb.max[1] - bb.min[1]).powi(2)
                + (bb.max[2] - bb.min[2]).powi(2))
            .sqrt();
        let local_size = tree.cell_size(c) * if crate::orthotree::has_coarser_neighbour(tree, i) { 2.0 } else { 1.0 };
        if let Some(hit) = surface_bvh.closest_point_within(center, search_cap + half_diag) {
            let local_h = tri_stack.get(hit.tri).copied().unwrap_or(max_stack);
            let min_clear = tri_edge.get(hit.tri).copied().unwrap_or(0.0);
            let clearance = if peel_layers > 0.0 {
                top_clearance.min(peel_layers * local_size).max(min_clear)
            } else {
                top_clearance.max(min_clear)
            };
            if hit.dist2.sqrt() <= local_h + clearance + half_diag {
                class[i] = CellClass::Gap;
                n += 1;
            }
        }
    }
    n
}

/// Merge sibling groups of solid leaves back into their parents, as far as
/// the 2:1 rule (`kind`) allows. Refinement uses unsigned distance, so it
/// refines the inside of the body just as finely as the outside; this
/// gives most of that back. Returns the number of merges; the neighbour
/// table has to be rebuilt afterwards.
pub fn coarsen_solid(tree: &mut Octree, class: &mut Vec<CellClass>, kind: crate::orthotree::BalanceKind) -> usize {
    use crate::octree::MortonKey;
    let offsets = crate::orthotree::balance_offsets(kind);
    let mut total = 0;
    loop {
        let cells = tree.cells();
        let mut starts = Vec::new();
        let mut i = 0;
        while i + 8 <= cells.len() {
            let Some(parent) = cells[i].key.parent() else { break };
            let group = cells[i].key == parent.child(0)
                && (0..8).all(|o| cells[i + o].key == parent.child(o as u8) && class[i + o] == CellClass::Solid);
            if !group {
                i += 1;
                continue;
            }
            // Would the parent be more than one level coarser than a leaf
            // it touches?
            let p = crate::octree::Cell::from_key(parent);
            let (plo, phi) = p.int_bbox();
            let ok = offsets.iter().all(|off| {
                let mut a = [0u32; 3];
                for d in 0..3 {
                    let v = p.origin[d] as i64 + off[d] * p.size as i64;
                    if v < 0 || v as u64 >= WORLD_SIZE {
                        return true;
                    }
                    a[d] = v as u32;
                }
                let region = MortonKey::new(a, parent.level());
                tree.descendants(region).all(|k| {
                    let c = &cells[k];
                    let (lo, hi) = c.int_bbox();
                    let touches = (0..3).all(|d| lo[d] <= phi[d] && plo[d] <= hi[d]);
                    !touches || c.level() <= parent.level() + 1
                })
            });
            if ok {
                starts.push(i);
                i += 8;
            } else {
                i += 1;
            }
        }
        if starts.is_empty() {
            return total;
        }
        total += starts.len();
        let from = tree.merge_siblings(&starts);
        *class = from.iter().map(|&k| class[k]).collect();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orthotree::BalanceKind;
    use crate::settings::Sizing;
    use crate::stl::TriSurface;

    /// Closed axis-aligned box surface, outward winding.
    fn box_surface(lo: [f64; 3], hi: [f64; 3]) -> TriSurface {
        let c = |x: usize, y: usize, z: usize| {
            [
                if x == 0 { lo[0] } else { hi[0] },
                if y == 0 { lo[1] } else { hi[1] },
                if z == 0 { lo[2] } else { hi[2] },
            ]
        };
        let corners = vec![
            c(0, 0, 0), c(1, 0, 0), c(1, 1, 0), c(0, 1, 0),
            c(0, 0, 1), c(1, 0, 1), c(1, 1, 1), c(0, 1, 1),
        ];
        let quads = [
            [0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4],
            [2, 3, 7, 6], [0, 4, 7, 3], [1, 2, 6, 5],
        ];
        let mut tris = Vec::new();
        for q in quads {
            tris.push([q[0], q[1], q[2]]);
            tris.push([q[0], q[2], q[3]]);
        }
        TriSurface { points: corners, tris }
    }

    fn setup(surface: &TriSurface) -> (Octree, TriangleBvh, Orthotree, Vec<bool>) {
        let bvh = TriangleBvh::build(surface);
        let root = Aabb::new([-2.0; 3], [2.0; 3]);
        // Level-5 wall cells (4/32 = 0.125), nothing carved by default.
        let sizing = Sizing {
            top_layer_height: 0.0,
            stack_height: 0.0,
            wall_level: 5,
            wall_cell: 0.125,
            coarse_level: 2,
            coarse_cell: 1.0,
            keep_out: 0.0,
            top_clearance: 0.0,
            buffer_layers: 1,
            balance: BalanceKind::Full,
            surface_size: 0.125,
            bare_level: 5,
            bare_cell: 0.125,
            bare_surface_size: 0.125,
            bare_clearance: 0.0,
        };
        let tree = refine_near_surface(&root, &bvh, &sizing);
        let ortho = Orthotree::build(&tree);
        let cut = mark_cut(&tree, &bvh);
        (tree, bvh, ortho, cut)
    }

    #[test]
    fn box_inside_is_solid_outside_is_fluid() {
        // Box faces off the octree planes, so cells are really cut.
        let s = box_surface([-0.63, -0.41, -0.52], [0.57, 0.49, 0.38]);
        let (tree, _bvh, ortho, cut) = setup(&s);
        let class = flood_fill(&tree, &ortho, &cut, [1.9, 1.9, 1.9], &[[0.0; 3]]).unwrap();

        let mut counts = crate::HashMap::default();
        for (c, k) in tree.cells().iter().zip(class.iter()) {
            *counts.entry(*k).or_insert(0) += 1;
            let center = tree.cell_center(c);
            let inside = (0..3).all(|i| center[i] > s.points[0][i] && center[i] < s.points[6][i]);
            match k {
                CellClass::Core => assert!(!inside, "fluid cell inside the box: {center:?}"),
                CellClass::Solid => assert!(inside, "solid cell outside the box: {center:?}"),
                _ => {}
            }
        }
        assert!(counts[&CellClass::Solid] > 0 && counts[&CellClass::Core] > 0 && counts[&CellClass::Cut] > 0);
    }

    #[test]
    fn surface_on_cell_faces_still_seals() {
        // Box faces exactly on octree planes: no cell is cut through its
        // interior, only touched on a face. Both sides must count as cut or
        // the flood would walk straight through the wall.
        let s = box_surface([-0.5; 3], [0.5; 3]);
        let (tree, _bvh, ortho, cut) = setup(&s);
        let class = flood_fill(&tree, &ortho, &cut, [1.9, 1.9, 1.9], &[[0.0; 3]]).unwrap();
        assert!(class.contains(&CellClass::Solid));
    }

    #[test]
    fn hole_in_surface_is_reported_as_leak() {
        let mut s = box_surface([-0.63, -0.41, -0.52], [0.57, 0.49, 0.38]);
        s.tris.truncate(10); // drop the +x face: a hole the size of a face
        let (tree, _bvh, ortho, cut) = setup(&s);
        let err = flood_fill(&tree, &ortho, &cut, [1.9, 1.9, 1.9], &[[0.0; 3]]).unwrap_err();
        assert_eq!(err, FillError::Leaked([0.0; 3]));
    }

    #[test]
    fn bad_seeds() {
        let s = box_surface([-0.63, -0.41, -0.52], [0.57, 0.49, 0.38]);
        let (tree, _bvh, ortho, cut) = setup(&s);
        assert!(matches!(
            flood_fill(&tree, &ortho, &cut, [5.0, 0.0, 0.0], &[]),
            Err(FillError::SeedOutsideDomain(_))
        ));
        assert!(matches!(
            flood_fill(&tree, &ortho, &cut, [0.57, 0.0, 0.0], &[]),
            Err(FillError::SeedInCutCell(_))
        ));
    }

    #[test]
    fn carved_core_keeps_its_distance() {
        let s = box_surface([-0.63, -0.41, -0.52], [0.57, 0.49, 0.38]);
        let (tree, bvh, ortho, cut) = setup(&s);
        let mut class = flood_fill(&tree, &ortho, &cut, [1.9, 1.9, 1.9], &[]).unwrap();
        let keep = 0.1;
        let n = carve_gap(&tree, &bvh, &mut class, keep);
        assert!(n > 0);
        for (c, k) in tree.cells().iter().zip(class.iter()) {
            if *k == CellClass::Core {
                // Every corner of a core cell is at least `keep` away.
                let bb = tree.cell_bbox(c);
                for corner in 0..8 {
                    let p = [
                        if corner & 1 == 0 { bb.min[0] } else { bb.max[0] },
                        if corner & 2 == 0 { bb.min[1] } else { bb.max[1] },
                        if corner & 4 == 0 { bb.min[2] } else { bb.max[2] },
                    ];
                    let d = bvh.closest_point(p).unwrap().dist2.sqrt();
                    assert!(d >= keep, "core corner {p:?} only {d} from the wall");
                }
            }
        }
    }

    #[test]
    fn coarsening_solid_keeps_everything_valid() {
        let s = box_surface([-0.63, -0.41, -0.52], [0.57, 0.49, 0.38]);
        let (mut tree, _bvh, ortho, cut) = setup(&s);
        let mut class = flood_fill(&tree, &ortho, &cut, [1.9, 1.9, 1.9], &[]).unwrap();
        let before = tree.num_cells();
        let solid_before = class.iter().filter(|&&k| k == CellClass::Solid).count();
        let fluid: Vec<_> = tree.cells().iter().zip(&class).filter(|(_, k)| **k != CellClass::Solid).map(|(c, k)| (c.key, *k)).collect();

        let merges = coarsen_solid(&mut tree, &mut class, BalanceKind::Full);
        assert!(merges > 0);
        let solid_after = class.iter().filter(|&&k| k == CellClass::Solid).count();
        // Small test body: most solid leaves sit next to cut ones, so only
        // a part can go. The sphere example shows the real effect.
        assert!(solid_after < solid_before * 3 / 4, "{solid_before} -> {solid_after}");
        assert_eq!(tree.num_cells(), before - 7 * merges);
        // Non-solid leaves untouched, tree still a partition, still balanced.
        let after: Vec<_> = tree.cells().iter().zip(&class).filter(|(_, k)| **k != CellClass::Solid).map(|(c, k)| (c.key, *k)).collect();
        assert_eq!(fluid, after);
        let vol: f64 = tree.cells().iter().map(|c| tree.cell_size(c).powi(3)).sum();
        assert!((vol - 64.0).abs() < 1e-9);
        assert_eq!(crate::orthotree::balance(&mut tree, BalanceKind::Full), 0);
    }
}
