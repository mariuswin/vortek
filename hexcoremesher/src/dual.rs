//! Dual conversion and assembly into one poly-hexcore mesh.
//!
//! Three kinds of cells, one polyMesh:
//!
//! - **Core**: the hexes, unchanged in shape. Their faces towards the gap
//!   are replaced by dual pieces, so one hex face can border several
//!   transition cells. Edge midpoints this puts on core edges are inserted
//!   into the neighbouring core faces, the same way hanging nodes are.
//! - **Layers**: poly-prism columns. The cross-section of the column of wall
//!   vertex `v` is its median-dual polygon (centroids of the triangles
//!   around `v`, midpoints of its edges), lifted level by level.
//! - **Transition**: the median dual of the tet fill.
//!
//! ## How the transition is built
//!
//! Every tet is cut into four *corner regions*, one per node (barycentric
//! subdivision: node, edge midpoints, face centroids, tet centroid). A
//! transition cell is a set of corner regions of one node. Faces are the
//! quads between corner regions of different cells, merged per cell pair.
//! At the end the centroids of interior tet faces are dropped again: they
//! only put kinks into the edges between tet centroids, and the faces come
//! out much flatter without them.
//!
//! An interior node gets one cell. A boundary node gets one cell per
//! *sector*: the boundary triangles around it, grouped across every edge
//! except reflex ones (the fill wraps around them) bent by more than
//! `SECTOR_ANGLE`. Without that split, a core
//! node on a convex staircase edge would get one cell wrapped around the
//! hex edge, L-shaped and with its centre outside some of its faces
//! (checkMesh "face pyramids"). Corner regions are given to the sector
//! of their boundary triangle if they have one, else to the sector whose
//! normal points most towards the tet.
//!
//! Sharp wall edges: a wall vertex on two or more of them gets its column
//! cross-section split into sectors through the vertex itself, so the
//! wall keeps its edges and corners exactly.

use crate::geom::{add, cross, dot, normalize, scale, sub};

/// How far a tet's point of the dual moves from the tet's centroid towards
/// its circumcentre: all the way for a tet with only added points as
/// corners, `VORONOI_BOUNDARY` of the way for one touching the boundary,
/// and never more than `VORONOI_MARGIN` of the way to where the segment
/// leaves the tet. With circumcentres the faces between cells stand square
/// on the edges, as in a Voronoi diagram (the added points are smoothed
/// towards that already, `tet::smooth`). Circumcentres of tets on the
/// boundary often lie far outside them, and all the way there the cells
/// fold (the quality pass then merged hundreds of cells on the car); the
/// margin keeps two tets' points from meeting on their shared face. On
/// the reference cases the mean non-orthogonality falls by a fifth to a
/// third (car 8.0 to 5.9 degrees, ONERA M6 7.8 to 5.4), the maximum stays.
const VORONOI_INTERIOR: f64 = 1.0;
const VORONOI_BOUNDARY: f64 = 0.6;
const VORONOI_MARGIN: f64 = 0.7;
use crate::layers::Layers;
use crate::polymesh::{Builder, PatchKind, PolyMesh, PATCH_DOMAIN, PATCH_GAP};
use crate::tetfill::{Source, TetFill};
use crate::HashMap;

const NONE: u32 = u32::MAX;
/// Quads towards a wall patch carry `TO_PATCH - patch` as their "to" cell.
const TO_PATCH: u32 = u32::MAX - 1;
const SECTOR_ANGLE_DEG: f64 = 45.0;
/// Wall edges sharper than this are kept in the poly-prism columns.
const WALL_FEATURE_ANGLE_DEG: f64 = 45.0;

pub const PATCH_OUT_DOMAIN: usize = 0;
/// The patch of the first part (the only one for a single-part wall).
pub const PATCH_OUT_WALL: usize = 1;

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Key {
    Core(u32),
    /// Layer level, wall vertex.
    LayerVertex(u32, u32),
    /// Layer level, wall triangle.
    LayerCentroid(u32, u32),
    /// Layer level, sorted wall edge.
    LayerMid(u32, u32, u32),
    TetCentroid(u32),
    FaceCentroid(u32),
    EdgeMid(u32),
}

struct Points {
    pos: Vec<[f64; 3]>,
    id: HashMap<Key, u32>,
}

impl Points {
    fn get(&mut self, k: Key, at: impl FnOnce() -> [f64; 3]) -> u32 {
        if let Some(&i) = self.id.get(&k) {
            return i;
        }
        self.pos.push(at());
        let i = (self.pos.len() - 1) as u32;
        self.id.insert(k, i);
        i
    }
}

fn centroid(ps: &[[f64; 3]]) -> [f64; 3] {
    let mut c = [0.0; 3];
    for p in ps {
        c = add(c, *p);
    }
    scale(c, 1.0 / ps.len() as f64)
}

fn sorted2(a: u32, b: u32) -> (u32, u32) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

fn sorted3(mut t: [u32; 3]) -> [u32; 3] {
    t.sort_unstable();
    t
}

/// Split triangles `(x, y)` around a centre (each meaning centre -> x -> y,
/// consistently wound) into fans where each `y` is the next `x`. Returns
/// (indices in fan order, closed). `None` if two triangles share an `x`,
/// i.e. the quads do not form simple fans.
fn fans(tris: &[(u32, u32)]) -> Option<Vec<(Vec<usize>, bool)>> {
    let mut by_x: HashMap<u32, usize> = HashMap::default();
    for (i, &(x, _)) in tris.iter().enumerate() {
        if by_x.insert(x, i).is_some() {
            return None;
        }
    }
    let mut ys = crate::HashSet::default();
    for t in tris {
        if !ys.insert(t.1) {
            return None;
        }
    }
    let mut used = vec![false; tris.len()];
    let mut out = Vec::new();
    let walk = |start: usize, used: &mut Vec<bool>| {
        let mut order = vec![start];
        used[start] = true;
        let mut cur = start;
        loop {
            match by_x.get(&tris[cur].1) {
                Some(&n) if n == start => return (order, true),
                Some(&n) if !used[n] => {
                    used[n] = true;
                    order.push(n);
                    cur = n;
                }
                _ => return (order, false),
            }
        }
    };
    for i in 0..tris.len() {
        if !used[i] && !ys.contains(&tris[i].0) {
            out.push(walk(i, &mut used));
        }
    }
    for i in 0..tris.len() {
        if !used[i] {
            out.push(walk(i, &mut used));
        }
    }
    Some(out)
}

/// Names for `DualReport::face_kind`.
pub const FACE_KINDS: [&str; 6] = ["core", "layer", "boundary-quad", "sector-separator", "edge-ring", "edge-run"];

#[derive(Default)]
pub struct DualReport {
    /// Per face of the result: how it was made (see `FACE_KINDS`).
    pub face_kind: Vec<u8>,
    /// Per point of the result: inside the transition region, free to move
    /// for the quality pass without changing any boundary or interface.
    pub free_points: Vec<bool>,
    /// For every transition cell (index minus core and layer cells): its
    /// node, how many sectors that node has, and the node's kind
    /// ('c' core, 'l' layer top, 's' Steiner).
    pub trans_info: Vec<(u32, u8, char)>,
    pub core_cells: usize,
    pub layer_cells: usize,
    pub transition_cells: usize,
    /// Boundary nodes whose dual cell was split into sectors.
    pub split_nodes: usize,
    /// Midpoints inserted into core faces next to split ones.
    pub core_midpoints_inserted: usize,
    /// Quad groups that were not simple fans and went out quad by quad.
    pub fan_fallbacks: usize,
    /// Wall vertices whose column cross-section is split at sharp edges.
    pub wall_sector_vertices: usize,
    /// Pairs of sector cells merged because they met in a pinch.
    pub pinch_merges: usize,
}

/// A corner-region quad `[a, m(a,x), c(F), m(a,y)]` waiting to be merged:
/// node `a`, the other two face nodes wound so that `a -> x -> y` points
/// out of the first cell of the pair, and the face.
struct Quad {
    x: u32,
    y: u32,
    f: u32,
}

fn cell_of_corner(corner_cell: &[[u32; 4]], tets: &[[u32; 4]], t: u32, a: u32) -> u32 {
    let i = tets[t as usize].iter().position(|&x| x == a).unwrap();
    corner_cell[t as usize][i]
}

/// Join hex core, layers and the dual of the tet fill into one mesh.
/// `parts[t]` names the part of every wall triangle (an index into
/// `part_names`); every part becomes a patch, after `domain`.
/// Fails if the gap fill's boundary does not separate the core from the
/// layers (a boundary triangle with points of both): somewhere the layer
/// top touched the core.
pub fn assemble(
    core: &PolyMesh,
    layers: &Layers,
    fill: &TetFill,
    parts: &[u32],
    part_names: &[String],
    gap_tilt: f64,
) -> Result<(PolyMesh, DualReport), String> {
    let mut rep = DualReport::default();
    let wall = &layers.wall;
    let nv = wall.points.len() as u32;
    let nl = layers.n_layers as u32;
    let lpos = |k: u32, v: u32| layers.points[(k * nv + v) as usize];
    let npos = |n: u32| fill.points[n as usize];

    // ---- tet topology
    let nt = fill.tets.len();
    let mut face_id: HashMap<[u32; 3], u32> = HashMap::with_capacity_and_hasher(2 * nt, Default::default());
    let mut face_tets: Vec<[u32; 2]> = Vec::with_capacity(2 * nt);
    let mut face_nodes: Vec<[u32; 3]> = Vec::with_capacity(2 * nt);
    let mut tet_faces = vec![[0u32; 4]; nt];
    let mut edge_id: HashMap<(u32, u32), u32> = HashMap::with_capacity_and_hasher(2 * nt, Default::default());
    let mut edge_tets: Vec<Vec<u32>> = Vec::new();
    for (t, tet) in fill.tets.iter().enumerate() {
        for skip in 0..4 {
            let f: Vec<u32> = (0..4).filter(|&i| i != skip).map(|i| tet[i]).collect();
            let key = sorted3([f[0], f[1], f[2]]);
            let id = *face_id.entry(key).or_insert_with(|| {
                face_tets.push([NONE, NONE]);
                face_nodes.push(key);
                (face_tets.len() - 1) as u32
            });
            let slot = &mut face_tets[id as usize];
            if slot[0] == NONE {
                slot[0] = t as u32;
            } else {
                slot[1] = t as u32;
            }
            tet_faces[t][skip] = id;
        }
        for i in 0..4 {
            for j in i + 1..4 {
                let e = *edge_id.entry(sorted2(tet[i], tet[j])).or_insert_with(|| {
                    edge_tets.push(Vec::new());
                    (edge_tets.len() - 1) as u32
                });
                edge_tets[e as usize].push(t as u32);
            }
        }
    }
    let is_bface = |f: u32| face_tets[f as usize][1] == NONE;
    let mut edge_on_boundary = vec![false; edge_tets.len()];
    for (f, nodes) in face_nodes.iter().enumerate() {
        if is_bface(f as u32) {
            for (a, b) in [(0, 1), (1, 2), (0, 2)] {
                edge_on_boundary[edge_id[&sorted2(nodes[a], nodes[b])] as usize] = true;
            }
        }
    }
    let tet_centre = |t: u32| centroid(&fill.tets[t as usize].map(npos));
    // Where a tet's point of the dual goes: from its centroid towards its
    // circumcentre (see `VORONOI_INTERIOR`).
    let tet_point = |t: u32| -> [f64; 3] {
        let p = fill.tets[t as usize].map(npos);
        let g = centroid(&p);
        let inner = fill.tets[t as usize].iter().all(|&v| fill.source[v as usize] == Source::Steiner);
        let voronoi = if inner { VORONOI_INTERIOR } else { VORONOI_BOUNDARY };
        let Some(c) = crate::tet::refine::circumcentre(p) else { return g };
        let vol = |a: [f64; 3], b: [f64; 3], cc: [f64; 3], d: [f64; 3]| dot(sub(a, d), cross(sub(b, d), sub(cc, d)));
        let total = vol(p[0], p[1], p[2], p[3]);
        if total == 0.0 {
            return g;
        }
        let bary = [vol(c, p[1], p[2], p[3]), vol(p[0], c, p[2], p[3]), vol(p[0], p[1], c, p[3]), vol(p[0], p[1], p[2], c)].map(|x| x / total);
        // Where the segment from the centroid leaves the tet; stop short of
        // it by the margin, so that two tets' points never meet on their
        // shared face.
        let mut exit = f64::INFINITY;
        for b in bary {
            if b < 0.0 {
                exit = exit.min(0.25 / (0.25 - b));
            }
        }
        let lam = voronoi.min(VORONOI_MARGIN * exit);
        add(g, scale(sub(c, g), lam))
    };

    // Tets around every edge in order, as faces F0, T1, F1, ..., Tk, Fk.
    // Boundary edges start and end on a boundary face; for interior edges
    // Fk == F0.
    // Rings of tets around each tet edge, with the faces between them. An
    // interior edge has one closed ring; a boundary edge one open ring
    // from boundary face to boundary face, or more where the core boundary
    // is not manifold: two hexes touching only along an edge, with the gap
    // on both other sides, give two rings round that edge.
    let rings: Vec<Vec<(Vec<u32>, Vec<u32>)>> = {
        let mut by_id: Vec<(u32, u32)> = vec![(0, 0); edge_tets.len()];
        for (&k, &e) in &edge_id {
            by_id[e as usize] = k;
        }
        by_id
            .iter()
            .enumerate()
            .map(|(e, &(a, c))| {
                let tets = &edge_tets[e];
                let faces_with = |t: u32| -> [u32; 2] {
                    let mut out = [NONE; 2];
                    let mut n = 0;
                    for &f in &tet_faces[t as usize] {
                        let fnodes = face_nodes[f as usize];
                        if fnodes.contains(&a) && fnodes.contains(&c) {
                            out[n] = f;
                            n += 1;
                        }
                    }
                    out
                };
                let starts: Vec<(u32, u32)> = if edge_on_boundary[e] {
                    tets.iter().flat_map(|&t| faces_with(t).map(|f| (t, f))).filter(|&(_, f)| f != NONE && is_bface(f)).collect()
                } else {
                    vec![(tets[0], faces_with(tets[0])[0])]
                };
                assert!(!starts.is_empty(), "boundary edge without boundary face");
                let mut used: Vec<u32> = Vec::new();
                let mut out = Vec::new();
                for (t0, f0) in starts {
                    if used.contains(&f0) {
                        continue;
                    }
                    let (mut t, mut f) = (t0, f0);
                    let first = f;
                    let mut ring_faces = vec![f];
                    let mut ring_tets = Vec::new();
                    for _ in 0..=tets.len() {
                        ring_tets.push(t);
                        let fs = faces_with(t);
                        let nf = if fs[0] == f { fs[1] } else { fs[0] };
                        ring_faces.push(nf);
                        if nf == first {
                            break;
                        }
                        let ft = face_tets[nf as usize];
                        if ft[1] == NONE {
                            break;
                        }
                        t = if ft[0] == t { ft[1] } else { ft[0] };
                        f = nf;
                    }
                    used.push(first);
                    used.push(*ring_faces.last().unwrap());
                    out.push((ring_tets, ring_faces));
                }
                out
            })
            .collect()
    };

    // ---- correspondences
    let top_base = nl * nv;
    let layer_vertex = |node: u32| match fill.source[node as usize] {
        Source::Layer(p) if p >= top_base => Some(p - top_base),
        _ => None,
    };
    let mut core_node: HashMap<u32, u32> = HashMap::default();
    for (n, s) in fill.source.iter().enumerate() {
        if let Source::Core(p) = *s {
            core_node.insert(p, n as u32);
        }
    }
    let mut wall_tri: HashMap<[u32; 3], u32> = HashMap::default();
    for (t, tri) in wall.tris.iter().enumerate() {
        wall_tri.insert(sorted3(*tri), t as u32);
    }
    let gap = &core.patches[PATCH_GAP];
    let mut faces_of_point: HashMap<u32, Vec<u32>> = HashMap::default();
    for f in gap.start..gap.start + gap.size {
        for &p in &core.faces[f] {
            faces_of_point.entry(p).or_default().push(f as u32);
        }
    }

    // ---- boundary triangles: what is on the other side, and which way is in
    struct BFace {
        tet: u32,
        /// Unit normal pointing into the fill.
        n_in: [f64; 3],
        /// Core face index, or wall triangle for the layer top.
        core_face: u32,
        wall_tri: u32,
    }
    let mut bfaces: HashMap<u32, BFace> = HashMap::default();
    for (f, n) in face_nodes.iter().enumerate() {
        let f = f as u32;
        if !is_bface(f) {
            continue;
        }
        let tet = face_tets[f as usize][0];
        let p = n.map(npos);
        let nn = normalize(cross(sub(p[1], p[0]), sub(p[2], p[0]))).unwrap_or([0.0; 3]);
        let mut bf = BFace { tet, n_in: nn, core_face: NONE, wall_tri: NONE };
        let vs: Vec<Option<u32>> = n.iter().map(|&x| layer_vertex(x)).collect();
        if let [Some(a), Some(b), Some(c)] = vs[..] {
            bf.wall_tri = wall_tri[&sorted3([a, b, c])];
        } else {
            let at = centroid(&p);
            let cps = n
                .iter()
                .map(|&x| match fill.source[x as usize] {
                    Source::Core(p) => Ok(p),
                    _ => Err(format!("the gap fill's boundary has a triangle with points of both the hex core and the layer top, at {at:.4?}: the layers reach the core there")),
                })
                .collect::<Result<Vec<u32>, String>>()?;
            bf.core_face = *faces_of_point[&cps[0]]
                .iter()
                .find(|q| cps[1..].iter().all(|p| faces_of_point[p].contains(q)))
                .ok_or_else(|| format!("a boundary triangle of the gap fill at {at:.4?} lies in no hex core face"))?;
        }
        // Which way is in, from what the triangle lies on: a layer top faces
        // up its columns (the lifted wall triangle, in the wall's order),
        // a hex face out of its hex. Not from the tet behind it: a tet of
        // four points on a flat stretch of the layer top lies in that
        // plane, its centre on the face, and the side it is on is a toss
        // (the node then looks folded, is split into sectors, and one of
        // them comes out flat).
        let reference = if bf.wall_tri != NONE {
            let tri = wall.tris[bf.wall_tri as usize];
            let q = tri.map(|v| lpos(nl, v));
            cross(sub(q[1], q[0]), sub(q[2], q[0]))
        } else {
            let poly = &core.faces[bf.core_face as usize];
            crate::check::face_area(&core.points, poly)
        };
        let side = dot(bf.n_in, reference);
        if side < 0.0 || (side == 0.0 && dot(bf.n_in, sub(tet_centre(tet), centroid(&p))) < 0.0) {
            bf.n_in = scale(bf.n_in, -1.0);
        }
        bfaces.insert(f, bf);
    }

    // ---- sectors and cells
    let n_core = core.n_cells as u32;
    // Wall fans and sharp wall edges. A wall vertex on two or more
    // sharp edges gets one column per sector between them: its cross
    // section runs through the vertex, so the wall keeps its edges, and
    // each column stays a straight slab (a single column folded round the
    // edge would be L-shaped, centroid outside its own faces).
    // Only layered triangles carry columns. A vertex on the border to an
    // unlayered part has an open fan; its cross-sections run through the
    // vertex, like those split at a sharp edge.
    let mut around: Vec<Vec<(u32, u32, u32)>> = vec![Vec::new(); nv as usize];
    for (t, tri) in wall.tris.iter().enumerate() {
        if !layers.layered[t] {
            continue;
        }
        for i in 0..3 {
            around[tri[i] as usize].push((tri[(i + 1) % 3], tri[(i + 2) % 3], t as u32));
        }
    }
    let mut edge_tris: HashMap<(u32, u32), Vec<u32>> = HashMap::default();
    for (t, tri) in wall.tris.iter().enumerate() {
        for i in 0..3 {
            edge_tris.entry(sorted2(tri[i], tri[(i + 1) % 3])).or_default().push(t as u32);
        }
    }
    let cos_feat = WALL_FEATURE_ANGLE_DEG.to_radians().cos();
    let wall_feature: crate::HashSet<(u32, u32)> = edge_tris
        .iter()
        .filter(|(_, ts)| {
            ts.len() == 2
                && !ts.iter().any(|&t| layers.fan_tri[t as usize])
                && dot(
                    wall.normal(ts[0] as usize).unwrap_or([0.0; 3]),
                    wall.normal(ts[1] as usize).unwrap_or([0.0; 3]),
                ) < cos_feat
        })
        .map(|(&e, _)| e)
        .collect();
    let mut col_order: Vec<Vec<usize>> = Vec::with_capacity(nv as usize);
    let mut col_sectors: Vec<Vec<Vec<usize>>> = Vec::with_capacity(nv as usize);
    let mut col_open: Vec<bool> = Vec::with_capacity(nv as usize);
    let mut wall_sector: HashMap<(u32, u32), u32> = HashMap::default();
    for v in 0..nv {
        let tris = &around[v as usize];
        if tris.is_empty() {
            col_order.push(Vec::new());
            col_sectors.push(Vec::new());
            col_open.push(false);
            continue;
        }
        let pairs: Vec<(u32, u32)> = tris.iter().map(|t| (t.0, t.1)).collect();
        let (mut order, open) = match fans(&pairs).as_deref() {
            Some([(order, closed)]) => (order.clone(), !closed),
            _ => panic!("wall vertex {v}: its layered triangles do not form one fan"),
        };
        let is_feat = |i: usize| wall_feature.contains(&sorted2(v, tris[i].0));
        let n_feat = order.iter().filter(|&&i| is_feat(i)).count();
        let sectors: Vec<Vec<usize>> = if open {
            // From the open start, a new sector at every sharp edge inside.
            let mut out: Vec<Vec<usize>> = vec![Vec::new()];
            for (j, &i) in order.iter().enumerate() {
                if j > 0 && is_feat(i) {
                    out.push(Vec::new());
                }
                out.last_mut().unwrap().push(i);
            }
            out
        } else if n_feat >= 2 {
            let s0 = order.iter().position(|&i| is_feat(i)).unwrap();
            order.rotate_left(s0);
            let mut out: Vec<Vec<usize>> = Vec::new();
            for &i in &order {
                if is_feat(i) {
                    out.push(Vec::new());
                }
                out.last_mut().unwrap().push(i);
            }
            out
        } else {
            vec![order.clone()]
        };
        for (si, sec) in sectors.iter().enumerate() {
            for &i in sec {
                wall_sector.insert((v, tris[i].2), si as u32);
            }
        }
        rep.wall_sector_vertices += (sectors.len() > 1) as usize;
        col_order.push(order);
        col_sectors.push(sectors);
        col_open.push(open);
    }
    let mut col_base = Vec::with_capacity(nv as usize);
    let mut n_col = 0u32;
    for secs in &col_sectors {
        col_base.push(n_col);
        n_col += secs.len() as u32;
    }
    let n_layer = nl * n_col;
    let layer_cell = |k: u32, v: u32, s: u32| n_core + k * n_col + col_base[v as usize] + s;
    let mut node_bfaces: Vec<Vec<u32>> = vec![Vec::new(); fill.points.len()];
    let mut bkeys: Vec<u32> = bfaces.keys().copied().collect();
    bkeys.sort_unstable();
    for &f in &bkeys {
        for &a in &face_nodes[f as usize] {
            node_bfaces[a as usize].push(f);
        }
    }
    let cos_sector = SECTOR_ANGLE_DEG.to_radians().cos();
    let mut next_cell = n_core + n_layer;
    // Per node: (sector normal, cell). Per (bface, node): sector index.
    let mut node_sectors: Vec<Vec<([f64; 3], u32)>> = vec![Vec::new(); fill.points.len()];
    let mut bface_sector: HashMap<(u32, u32), usize> = HashMap::default();
    for a in 0..fill.points.len() as u32 {
        let bf = &node_bfaces[a as usize];
        if bf.is_empty() {
            node_sectors[a as usize].push(([0.0; 3], next_cell));
            next_cell += 1;
            continue;
        }
        // Union boundary triangles around `a` across gently bent edges.
        let mut parent: Vec<usize> = (0..bf.len()).collect();
        fn root(p: &mut [usize], mut x: usize) -> usize {
            while p[x] != x {
                p[x] = p[p[x]];
                x = p[x];
            }
            x
        }
        let mut by_edge: HashMap<u32, Vec<usize>> = HashMap::default();
        for (i, &f) in bf.iter().enumerate() {
            for &x in &face_nodes[f as usize] {
                if x != a {
                    by_edge.entry(x).or_default().push(i);
                }
            }
        }
        // Only reflex edges split: there the fill wraps around a convex
        // edge of the boundary (a protruding hex edge) and one cell would
        // be L-shaped. A concave edge (a notch) holds a convex cell
        // already; splitting it would only make two thin wedges.
        for (&x, list) in &by_edge {
            for w in list.windows(2) {
                let (f0, f1) = (bf[w[0]], bf[w[1]]);
                let n0 = bfaces[&f0].n_in;
                let far = *face_nodes[f1 as usize].iter().find(|&&y| y != a && y != x).unwrap();
                let reflex = dot(n0, sub(npos(far), npos(a))) < 0.0;
                if !reflex || dot(n0, bfaces[&f1].n_in) > cos_sector {
                    let (r0, r1) = (root(&mut parent, w[0]), root(&mut parent, w[1]));
                    parent[r0] = r1;
                }
            }
        }
        let mut sector_of_root: HashMap<usize, usize> = HashMap::default();
        let mut normals: Vec<[f64; 3]> = Vec::new();
        for i in 0..bf.len() {
            let r = root(&mut parent, i);
            let s = *sector_of_root.entry(r).or_insert_with(|| {
                normals.push([0.0; 3]);
                normals.len() - 1
            });
            normals[s] = add(normals[s], bfaces[&bf[i]].n_in);
            bface_sector.insert((bf[i], a), s);
        }
        if normals.len() > 1 {
            rep.split_nodes += 1;
        }
        for n in normals {
            node_sectors[a as usize].push((normalize(n).unwrap_or([0.0; 3]), next_cell));
            next_cell += 1;
        }
    }
    let n_cells = next_cell as usize;
    rep.core_cells = n_core as usize;
    rep.layer_cells = n_layer as usize;
    rep.transition_cells = n_cells - (n_core + n_layer) as usize;

    // Cell of each corner region. Single-sector nodes are trivial. For a
    // split node the sectors are grown breadth-first over the tets around
    // the node, across faces that contain it, seeded with the tets that
    // carry each sector's boundary triangles. A tet reached by several
    // sectors in the same ring goes to the one whose normal faces it best.
    // Growing keeps every sector one face-connected piece, so no cell
    // touches itself along an edge; seeding keeps every boundary quad with
    // the sector of its own boundary triangle, so the cell lies in front
    // of the core face it touches. (Tried and dropped: a purely geometric
    // rule per tet, which leaves sectors in pieces, and giving core
    // corners to gap-side cells, which makes jagged cells.)
    let mut corner_cell = vec![[NONE; 4]; nt];
    let mut node_tets: Vec<Vec<u32>> = vec![Vec::new(); fill.points.len()];
    for (t, tet) in fill.tets.iter().enumerate() {
        for (i, &a) in tet.iter().enumerate() {
            let sectors = &node_sectors[a as usize];
            if sectors.len() == 1 {
                corner_cell[t][i] = sectors[0].1;
            } else {
                node_tets[a as usize].push(t as u32);
            }
        }
    }
    for a in 0..fill.points.len() as u32 {
        let around = &node_tets[a as usize];
        if around.is_empty() {
            continue;
        }
        let sectors = &node_sectors[a as usize];
        let pa = npos(a);
        let local: HashMap<u32, usize> = around.iter().enumerate().map(|(i, &t)| (t, i)).collect();
        let best_of = |options: &mut dyn Iterator<Item = usize>, t: u32| -> usize {
            let dir = sub(tet_centre(t), pa);
            options
                .max_by(|&p, &q| dot(sectors[p].0, dir).partial_cmp(&dot(sectors[q].0, dir)).unwrap())
                .unwrap()
        };
        let mut sector = vec![usize::MAX; around.len()];
        let mut queue = Vec::new();
        for (i, &t) in around.iter().enumerate() {
            let own: Vec<usize> = tet_faces[t as usize]
                .iter()
                .filter(|f| bfaces.contains_key(f) && face_nodes[**f as usize].contains(&a))
                .map(|f| bface_sector[&(*f, a)])
                .collect();
            if !own.is_empty() {
                sector[i] = best_of(&mut own.into_iter(), t);
                queue.push(i);
            }
        }
        while !queue.is_empty() {
            let mut offers: HashMap<usize, Vec<usize>> = HashMap::default();
            for &i in &queue {
                let t = around[i];
                for &f in &tet_faces[t as usize] {
                    if !face_nodes[f as usize].contains(&a) {
                        continue;
                    }
                    let [t1, t2] = face_tets[f as usize];
                    let other = if t1 == t { t2 } else { t1 };
                    if other == NONE {
                        continue;
                    }
                    let j = local[&other];
                    if sector[j] == usize::MAX {
                        offers.entry(j).or_default().push(sector[i]);
                    }
                }
            }
            let mut keys: Vec<usize> = offers.keys().copied().collect();
            keys.sort_unstable();
            queue = keys;
            for &j in &queue {
                sector[j] = best_of(&mut offers[&j].iter().copied(), around[j]);
            }
        }
        for (i, &t) in around.iter().enumerate() {
            let k = fill.tets[t as usize].iter().position(|&x| x == a).unwrap();
            corner_cell[t as usize][k] = sectors[sector[i]].1;
        }
    }

    // Align sector boundaries of neighbouring split nodes. Around an edge
    // (a, c) the pair (cell of a, cell of c) changes from tet to tet; if a
    // run of a single tet differs from both neighbours, the two nodes switch
    // sectors one tet apart and that tet becomes a sliver face. Move the
    // corner of one endpoint to the sector its neighbour run uses, if that
    // is a sector of the same node and the move keeps that node's sectors
    // connected around the edge.
    let mut edge_ends: Vec<(u32, u32)> = vec![(0, 0); edge_tets.len()];
    for (&k, &e) in &edge_id {
        edge_ends[e as usize] = k;
    }
    let mut cell_node: HashMap<u32, u32> = HashMap::default();
    for (a, secs) in node_sectors.iter().enumerate() {
        for &(_, c) in secs {
            cell_node.insert(c, a as u32);
        }
    }
    let corner = |cc: &Vec<[u32; 4]>, t: u32, a: u32| cell_of_corner(cc, &fill.tets, t, a);
    for _round in 0..10 {
        let mut moved = 0;
        for (e, (ring, _)) in rings.iter().enumerate().flat_map(|(e, list)| list.iter().map(move |r| (e, r))) {
            let (a, c) = edge_ends[e];
            if node_sectors[a as usize].len() < 2 && node_sectors[c as usize].len() < 2 {
                continue;
            }
            let k = ring.len();
            let closed = !edge_on_boundary[e];
            if k < 3 {
                continue;
            }
            for i in 0..k {
                if !closed && (i == 0 || i == k - 1) {
                    continue;
                }
                let (tp, t, tn) = (ring[(i + k - 1) % k], ring[i], ring[(i + 1) % k]);
                let pair = |x: u32, cc: &Vec<[u32; 4]>| (corner(cc, x, a), corner(cc, x, c));
                let (pp, pc, pn) = (pair(tp, &corner_cell), pair(t, &corner_cell), pair(tn, &corner_cell));
                if pc == pp || pc == pn {
                    continue;
                }
                // Candidates: make `t` equal to its previous or next run by
                // changing exactly one endpoint.
                let mut fix = None;
                for target in [pp, pn] {
                    if target.0 == pc.0 && target.1 != pc.1 && cell_node.get(&target.1) == Some(&c) {
                        fix = Some((c, target.1));
                    } else if target.1 == pc.1 && target.0 != pc.0 && cell_node.get(&target.0) == Some(&a) {
                        fix = Some((a, target.0));
                    }
                    if fix.is_some() {
                        break;
                    }
                }
                if let Some((node, cell)) = fix {
                    let j = fill.tets[t as usize].iter().position(|&x| x == node).unwrap();
                    corner_cell[t as usize][j] = cell;
                    moved += 1;
                }
            }
        }
        if moved == 0 {
            break;
        }
    }

    // Two sectors of one node may still meet in a pinched pattern (their
    // separating quads around the node do not form simple fans). Rare;
    // merge the two sectors into one cell and look again.
    for _round in 0..20 {
        let mut groups: HashMap<(u32, u32, u32), Vec<(u32, u32)>> = HashMap::default();
        for (f, nodes) in face_nodes.iter().enumerate() {
            let [t1, t2] = face_tets[f];
            if t2 == NONE {
                continue;
            }
            for i in 0..3 {
                let (a, x, y) = (nodes[i], nodes[(i + 1) % 3], nodes[(i + 2) % 3]);
                let (c1, c2) = (cell_of_corner(&corner_cell, &fill.tets, t1, a), cell_of_corner(&corner_cell, &fill.tets, t2, a));
                if c1 == c2 {
                    continue;
                }
                let (lo, hi, tf, tt) = if c1 < c2 { (c1, c2, t1, t2) } else { (c2, c1, t2, t1) };
                let dir = sub(tet_centre(tt), tet_centre(tf));
                let n = cross(sub(npos(x), npos(a)), sub(npos(y), npos(a)));
                let xy = if dot(n, dir) >= 0.0 { (x, y) } else { (y, x) };
                groups.entry((a, lo, hi)).or_default().push(xy);
            }
        }
        let mut merges: Vec<(u32, u32, u32)> = groups
            .iter()
            .filter(|(_, v)| fans(v).is_none())
            .map(|(&k, _)| k)
            .collect();
        if merges.is_empty() {
            break;
        }
        merges.sort_unstable();
        let mut done = crate::HashSet::default();
        for (a, keep, gone) in merges {
            if !done.insert(a) {
                continue; // one merge per node per round
            }
            for &t in &node_tets[a as usize] {
                let i = fill.tets[t as usize].iter().position(|&x| x == a).unwrap();
                if corner_cell[t as usize][i] == gone {
                    corner_cell[t as usize][i] = keep;
                }
            }
            rep.pinch_merges += 1;
        }
    }

    // Sectors that received no corner region (their triangles all sit in
    // tets claimed by a neighbouring sector) are dropped; renumber.
    let first_trans = n_core + n_layer;
    let mut renum = vec![NONE; n_cells - first_trans as usize];
    let mut used = 0u32;
    for cc in corner_cell.iter_mut() {
        for c in cc.iter_mut() {
            let slot = &mut renum[(*c - first_trans) as usize];
            if *slot == NONE {
                *slot = first_trans + used;
                used += 1;
            }
            *c = *slot;
        }
    }
    let n_cells = (first_trans + used) as usize;
    rep.transition_cells = used as usize;
    rep.trans_info = vec![(NONE, 0, '?'); used as usize];
    for a in 0..fill.points.len() {
        for &(_, c) in &node_sectors[a] {
            let r = renum[(c - first_trans) as usize];
            if r != NONE {
                let k = match fill.source[a] {
                    Source::Core(_) => 'c',
                    Source::Layer(_) => 'l',
                    Source::Steiner => 's',
                };
                rep.trans_info[(r - first_trans) as usize] = (a as u32, node_sectors[a].len() as u8, k);
            }
        }
    }
    let cell_at = |t: u32, a: u32| {
        let i = fill.tets[t as usize].iter().position(|&x| x == a).unwrap();
        corner_cell[t as usize][i]
    };

    // ---- points
    let mut pts = Points { pos: Vec::new(), id: HashMap::default() };
    // On the wall (level 0) the copies of a vertex at a fan are one point,
    // and so are the points derived from them.
    let org = |v: u32| layers.origin_vertex[v as usize];
    let layer_v = |pts: &mut Points, k: u32, v: u32| {
        let v = if k == 0 { org(v) } else { v };
        pts.get(Key::LayerVertex(k, v), || lpos(k, v))
    };
    let layer_m = |pts: &mut Points, k: u32, a: u32, b: u32| {
        let (a, b) = if k == 0 { (org(a), org(b)) } else { (a, b) };
        if a == b {
            return pts.get(Key::LayerVertex(k, a), || lpos(k, a));
        }
        let (a, b) = sorted2(a, b);
        pts.get(Key::LayerMid(k, a, b), || centroid(&[lpos(k, a), lpos(k, b)]))
    };
    let layer_c = |pts: &mut Points, k: u32, t: u32| {
        let tri = wall.tris[t as usize];
        if k == 0 && layers.fan_tri[t as usize] {
            // A fan triangle on the wall is an edge or a point.
            let mut o = tri.map(org).to_vec();
            o.sort_unstable();
            o.dedup();
            return match o[..] {
                [a] => layer_m(pts, 0, a, a),
                [a, b] => layer_m(pts, 0, a, b),
                _ => pts.get(Key::LayerCentroid(k, t), || centroid(&[lpos(k, tri[0]), lpos(k, tri[1]), lpos(k, tri[2])])),
            };
        }
        let q = layers.partner[t as usize];
        if q != NONE {
            // One centre for both halves of a strip quad.
            let mut c: Vec<u32> = tri.to_vec();
            c.extend(wall.tris[q as usize]);
            c.sort_unstable();
            c.dedup();
            let ps: Vec<[f64; 3]> = c.iter().map(|&v| lpos(k, v)).collect();
            return pts.get(Key::LayerCentroid(k, t.min(q)), || centroid(&ps));
        }
        pts.get(Key::LayerCentroid(k, t), || centroid(&[lpos(k, tri[0]), lpos(k, tri[1]), lpos(k, tri[2])]))
    };
    let face_c = |pts: &mut Points, f: u32| -> u32 {
        if let Some(bf) = bfaces.get(&f) {
            if bf.wall_tri != NONE {
                return layer_c(pts, nl, bf.wall_tri);
            }
        }
        let n = face_nodes[f as usize];
        pts.get(Key::FaceCentroid(f), || centroid(&n.map(npos)))
    };
    let edge_m = |pts: &mut Points, a: u32, b: u32| -> u32 {
        if let (Some(va), Some(vb)) = (layer_vertex(a), layer_vertex(b)) {
            if edge_on_boundary[edge_id[&sorted2(a, b)] as usize] {
                return layer_m(pts, nl, va, vb);
            }
        }
        let e = edge_id[&sorted2(a, b)];
        pts.get(Key::EdgeMid(e), || centroid(&[npos(a), npos(b)]))
    };
    let node_p = |pts: &mut Points, a: u32| -> u32 {
        match fill.source[a as usize] {
            Source::Core(p) => pts.get(Key::Core(p), || core.points[p as usize]),
            Source::Layer(p) => pts.get(Key::LayerVertex(nl, p - top_base), || npos(a)),
            Source::Steiner => panic!("Steiner point needed as a face corner"),
        }
    };
    let tet_c = |pts: &mut Points, t: u32| pts.get(Key::TetCentroid(t), || tet_point(t));

    // Patches: the domain, then one per part; parts with layers are walls.
    let mut patch_list: Vec<(&str, PatchKind)> = vec![("domain", PatchKind::Patch)];
    for (i, name) in part_names.iter().enumerate() {
        let layered = parts.iter().zip(&layers.layered).any(|(&p, &l)| p as usize == i && l);
        patch_list.push((name.as_str(), if layered { PatchKind::Wall } else { PatchKind::Patch }));
    }
    let patch_of = |t: u32| 1 + parts[layers.origin_tri[t as usize] as usize] as usize;
    let mut b = Builder::new(&patch_list);

    // ---- core faces other than the gap, with midpoints where a core edge
    // was split by the dual.
    b.tag(0);
    for f in 0..core.faces.len() {
        if (gap.start..gap.start + gap.size).contains(&f) {
            continue;
        }
        let poly = &core.faces[f];
        let mut out = Vec::with_capacity(poly.len() + 2);
        for k in 0..poly.len() {
            let (p, q) = (poly[k], poly[(k + 1) % poly.len()]);
            out.push(pts.get(Key::Core(p), || core.points[p as usize]));
            if let (Some(&np), Some(&nq)) = (core_node.get(&p), core_node.get(&q)) {
                if let Some(&e) = edge_id.get(&sorted2(np, nq)) {
                    if edge_on_boundary[e as usize] {
                        out.push(edge_m(&mut pts, np, nq));
                        rep.core_midpoints_inserted += 1;
                    }
                }
            }
        }
        if f < core.n_internal_faces() {
            b.internal(out, core.owner[f], core.neighbour[f]);
        } else {
            debug_assert!(f >= core.patches[PATCH_DOMAIN].start);
            b.boundary(out, core.owner[f], PATCH_OUT_DOMAIN);
        }
    }

    // ---- layer columns (their tops come with the boundary quads below)
    //
    // Every layer face is wound from the wall's topology, not from where
    // its points ended up: the wall triangles face the fluid, and the
    // fans round a vertex run the way they do, so a cross-section in fan
    // order faces up its column, and a side face's way round follows
    // from which way its triangle runs along the edge. Next to concave
    // edges the columns lean and the cross-sections of the upper levels
    // are squeezed and sheared; a winding from their normal could come
    // out backwards and leave a cell open.
    b.tag(1);
    // Does triangle `t` run along the edge from `v` to `w`?
    let runs = |t: u32, v: u32, w: u32| {
        let tri = wall.tris[t as usize];
        (0..3).any(|i| tri[i] == v && tri[(i + 1) % 3] == w)
    };
    for v in 0..nv {
        let tris = &around[v as usize];
        let order = &col_order[v as usize];
        let sectors = &col_sectors[v as usize];
        if sectors.is_empty() {
            continue;
        }
        for k in 0..nl {
            if sectors.len() == 1 && !col_open[v as usize] {
                let wall_patch = patch_of(tris[order[0]].2);
                let mut poly = Vec::with_capacity(2 * order.len());
                for &i in order {
                    let (x, _, t) = tris[i];
                    poly.push(layer_m(&mut pts, k, v, x));
                    poly.push(layer_c(&mut pts, k, t));
                }
                if k == 0 {
                    // A fan column stands on an edge: no wall face.
                    if order.iter().all(|&i| layers.fan_tri[tris[i].2 as usize]) {
                        continue;
                    }
                    let mut down = poly;
                    down.reverse();
                    b.boundary(down, layer_cell(0, v, 0), wall_patch);
                } else {
                    b.internal(poly, layer_cell(k - 1, v, 0), layer_cell(k, v, 0));
                }
                continue;
            }
            for (si, sec) in sectors.iter().enumerate() {
                let si = si as u32;
                let mut poly = vec![layer_v(&mut pts, k, v)];
                for &i in sec {
                    let (x, _, t) = tris[i];
                    poly.push(layer_m(&mut pts, k, v, x));
                    poly.push(layer_c(&mut pts, k, t));
                }
                let last = tris[*sec.last().unwrap()].1;
                poly.push(layer_m(&mut pts, k, v, last));
                if k == 0 {
                    if sec.iter().all(|&i| layers.fan_tri[tris[i].2 as usize]) {
                        continue;
                    }
                    let mut down = poly;
                    down.reverse();
                    b.boundary(down, layer_cell(0, v, si), patch_of(tris[sec[0]].2));
                } else {
                    b.internal(poly, layer_cell(k - 1, v, si), layer_cell(k, v, si));
                }
            }
        }
    }
    // Side faces, once per wall edge. Across a sharp edge the hexagon is
    // split into one quad per side, and split columns get a separator face
    // [v, m, m', v'] running up along the edge between their sectors.
    let mut wall_edges: Vec<(u32, u32)> = edge_tris.keys().copied().collect();
    wall_edges.sort_unstable();
    for (v, w) in wall_edges {
        let all = &edge_tris[&(v, w)];
        let ts: Vec<u32> = all.iter().copied().filter(|&t| layers.layered[t as usize]).collect();
        let sv = |u: u32, t: u32| wall_sector[&(u, t)];
        if ts.len() == 1 {
            // Border to an unlayered part: a quad between the two columns
            // on the layered side, and a boundary face of each column on
            // the unlayered part, which the columns slide along.
            let t = ts[0];
            let Some(&other) = all.iter().find(|&&o| !layers.layered[o as usize]) else { continue };
            for k in 0..nl {
                let mut poly = vec![
                    layer_c(&mut pts, k, t),
                    layer_m(&mut pts, k, v, w),
                    layer_m(&mut pts, k + 1, v, w),
                    layer_c(&mut pts, k + 1, t),
                ];
                if runs(t, v, w) {
                    poly.reverse();
                }
                b.internal(poly, layer_cell(k, v, sv(v, t)), layer_cell(k, w, sv(w, t)));
                for u in [v, w] {
                    // Out of the column, away from its triangle.
                    let mut poly = vec![
                        layer_v(&mut pts, k, u),
                        layer_m(&mut pts, k, v, w),
                        layer_m(&mut pts, k + 1, v, w),
                        layer_v(&mut pts, k + 1, u),
                    ];
                    if (u == v) != runs(t, v, w) {
                        poly.reverse();
                    }
                    b.boundary(poly, layer_cell(k, u, sv(u, t)), patch_of(other));
                }
            }
            continue;
        }
        if ts.len() != 2 {
            continue;
        }
        let (t0, t1) = (ts[0], ts[1]);
        let sharp = wall_feature.contains(&(v, w));
        for k in 0..nl {
            // From the column of v to that of w: reversed where the path
            // from the first triangle's centre runs the other way round.
            if !sharp {
                let mut poly = vec![
                    layer_c(&mut pts, k, t0),
                    layer_m(&mut pts, k, v, w),
                    layer_c(&mut pts, k, t1),
                    layer_c(&mut pts, k + 1, t1),
                    layer_m(&mut pts, k + 1, v, w),
                    layer_c(&mut pts, k + 1, t0),
                ];
                if runs(t0, v, w) {
                    poly.reverse();
                }
                b.internal(poly, layer_cell(k, v, sv(v, t0)), layer_cell(k, w, sv(w, t0)));
                continue;
            }
            for t in [t0, t1] {
                let mut poly = vec![
                    layer_c(&mut pts, k, t),
                    layer_m(&mut pts, k, v, w),
                    layer_m(&mut pts, k + 1, v, w),
                    layer_c(&mut pts, k + 1, t),
                ];
                if runs(t, v, w) {
                    poly.reverse();
                }
                b.internal(poly, layer_cell(k, v, sv(v, t)), layer_cell(k, w, sv(w, t)));
            }
            for u in [v, w] {
                let (s0, s1) = (sv(u, t0), sv(u, t1));
                if layer_cell(k, u, s0) == layer_cell(k, u, s1) {
                    continue;
                }
                // From the sector of t0 to that of t1.
                let mut poly = vec![
                    layer_v(&mut pts, k, u),
                    layer_m(&mut pts, k, v, w),
                    layer_m(&mut pts, k + 1, v, w),
                    layer_v(&mut pts, k + 1, u),
                ];
                if (u == v) != runs(t0, v, w) {
                    poly.reverse();
                }
                b.internal(poly, layer_cell(k, u, s0), layer_cell(k, u, s1));
            }
        }
    }

    // ---- corner-region quads on tet faces: boundary ones (towards core or
    // layers) and interior ones between two sectors of the same node.
    // Key: (node, from cell, to cell); quads wound out of `from`.
    let mut quads: HashMap<(u32, u32, u32), Vec<Quad>> = HashMap::default();
    // Which way round a face (a, x, y) of tet `t` faces out of `t`, from
    // the order of the tet's corners: the fill's tets all run the same
    // way, which their signed volumes, summed, say. The centroid of a
    // sliver lies all but on its own faces (four points of the layer top
    // nearly in a plane), and a test against it would wind neighbouring
    // quads round a node either way and leave the cell open.
    let way = {
        let total: f64 = fill
            .tets
            .iter()
            .map(|t| {
                let p = t.map(npos);
                dot(sub(p[1], p[0]), cross(sub(p[2], p[0]), sub(p[3], p[0])))
            })
            .sum();
        if total >= 0.0 { 1.0 } else { -1.0 }
    };
    // The sign of the volume of tet `t` with its corners in the order `o`.
    let signed = |t: u32, o: [u32; 4]| {
        let tet = fill.tets[t as usize];
        let at = |v: u32| tet.iter().position(|&w| w == v).unwrap();
        let perm = o.map(at);
        let inversions = (0..4).flat_map(|i| (i + 1..4).map(move |j| (i, j))).filter(|&(i, j)| perm[i] > perm[j]).count();
        if inversions % 2 == 0 { way } else { -way }
    };
    let wind = |a: u32, x: u32, y: u32, t: u32| {
        let d = *fill.tets[t as usize].iter().find(|&&v| v != a && v != x && v != y).unwrap();
        // (a, x, y, d) with a positive volume has d in front of (a, x, y),
        // so (a, x, y) faces into the tet.
        if signed(t, [a, x, y, d]) > 0.0 { (y, x) } else { (x, y) }
    };
    for (f, nodes) in face_nodes.iter().enumerate() {
        let f = f as u32;
        for i in 0..3 {
            let (a, x, y) = (nodes[i], nodes[(i + 1) % 3], nodes[(i + 2) % 3]);
            if let Some(bf) = bfaces.get(&f) {
                let from = cell_at(bf.tet, a);
                let to = if bf.wall_tri != NONE && layers.layered[bf.wall_tri as usize] {
                    let v = layer_vertex(a).unwrap();
                    layer_cell(nl - 1, v, wall_sector[&(v, bf.wall_tri)])
                } else if bf.wall_tri != NONE {
                    // A wall without layers: boundary of the transition cell.
                    TO_PATCH - patch_of(bf.wall_tri) as u32
                } else {
                    core.owner[bf.core_face as usize]
                };
                let (x, y) = wind(a, x, y, bf.tet);
                quads.entry((a, from, to)).or_default().push(Quad { x, y, f });
            } else {
                let [t1, t2] = face_tets[f as usize];
                let (c1, c2) = (cell_at(t1, a), cell_at(t2, a));
                if c1 != c2 {
                    let (from, to, tf) = if c1 < c2 { (c1, c2, t1) } else { (c2, c1, t2) };
                    let (x, y) = wind(a, x, y, tf);
                    quads.entry((a, from, to)).or_default().push(Quad { x, y, f });
                }
            }
        }
    }
    let mut qkeys: Vec<(u32, u32, u32)> = quads.keys().copied().collect();
    qkeys.sort_unstable();
    for key in qkeys {
        let (a, from, to) = key;
        let list = &quads[&key];
        let pairs: Vec<(u32, u32)> = list.iter().map(|q| (q.x, q.y)).collect();
        let groups = match fans(&pairs) {
            Some(g) => g,
            None => {
                rep.fan_fallbacks += 1;
                (0..list.len()).map(|i| (vec![i], false)).collect()
            }
        };
        for (order, closed) in groups {
            let mut poly = Vec::with_capacity(2 * order.len() + 2);
            if !closed {
                poly.push(node_p(&mut pts, a));
            }
            for &i in &order {
                poly.push(edge_m(&mut pts, a, list[i].x));
                poly.push(face_c(&mut pts, list[i].f));
            }
            if !closed {
                poly.push(edge_m(&mut pts, a, list[*order.last().unwrap()].y));
            }
            // Winding already points out of `from`.
            b.tag(if to < first_trans || to > TO_PATCH - 4096 { 2 } else { 3 });
            if to > TO_PATCH - 4096 {
                b.boundary(poly, from, (TO_PATCH - to) as usize);
            } else {
                b.internal(poly, from, to);
            }
        }
    }

    // ---- dual faces around tet edges, split where the cell pair changes
    let mut edges: Vec<((u32, u32), u32)> = edge_id.iter().map(|(&k, &e)| (k, e)).collect();
    edges.sort_unstable();
    for ((a, c), e) in edges {
        let boundary = edge_on_boundary[e as usize];
        for (ring_tets, ring_faces) in &rings[e as usize] {
            let pair = |t: u32| (cell_at(t, a), cell_at(t, c));
            let k = ring_tets.len();
            // Which way the ring turns round a -> c: the sign of the volume
            // of its first tet, with its corners as (a, c, then the one on
            // the face before it, then the one on the face after it), from
            // the tet's corner order alone. A face that follows the ring
            // then points along a -> c or against it, whatever its shape;
            // its own normal can flip where it is squashed flat, and a sum
            // of volumes over a ring of slivers on the layer top can too.
            let third = |f: u32| *face_nodes[f as usize].iter().find(|&&v| v != a && v != c).unwrap();
            let turn = signed(ring_tets[0], [a, c, third(ring_faces[0]), third(ring_faces[1])]);
            let wind = |mut poly: Vec<u32>| {
                if turn < 0.0 {
                    poly.reverse();
                }
                poly
            };
            let all_same = ring_tets.iter().all(|&t| pair(t) == pair(ring_tets[0]));
            if !boundary && all_same {
                let (from, to) = pair(ring_tets[0]);
                if from == to {
                    continue;
                }
                let mut poly = Vec::with_capacity(2 * k);
                for i in 0..k {
                    poly.push(face_c(&mut pts, ring_faces[i]));
                    poly.push(tet_c(&mut pts, ring_tets[i]));
                }
                b.tag(4);
                b.internal(wind(poly), from, to);
                continue;
            }
            // Runs of equal pairs; for a closed ring start at a change.
            let start = if boundary { 0 } else { (0..k).find(|&i| pair(ring_tets[i]) != pair(ring_tets[(i + k - 1) % k])).unwrap() };
            let mut i = 0;
            while i < k {
                let s = (start + i) % k;
                let p = pair(ring_tets[s]);
                let mut j = i;
                while j < k && pair(ring_tets[(start + j) % k]) == p {
                    j += 1;
                }
                if p.0 != p.1 {
                    let mut poly = vec![edge_m(&mut pts, a, c), face_c(&mut pts, ring_faces[s])];
                    for jj in i..j {
                        let tj = (start + jj) % k;
                        poly.push(tet_c(&mut pts, ring_tets[tj]));
                        poly.push(face_c(&mut pts, ring_faces[tj + 1]));
                    }
                    b.tag(5);
                    b.internal(wind(poly), p.0, p.1);
                }
                i = j;
            }
        }
    }

    // Tilt the hex faces towards the transition cells. A transition cell
    // stands on a hex corner, so the line from a hex centre to it leans
    // about 40 degrees against the quarter of the hex face between them.
    // On flat stretches of the interface the hex corners and the midpoints
    // of hex edges sink `gap_tilt` hex edges into the core; the points
    // inside the hex face (triangle centroids, the diagonal's midpoint)
    // stay. Each hex face becomes a shallow pyramid whose quarters lean
    // towards their cells. Only points on the core's surface move, and only into the core, so
    // the transition cells only grow at their base. (Moving the dual
    // points in the fill along with their nodes brought the tet centroids
    // over a hex face down to the face's centre and turned cells inside
    // out.)
    if gap_tilt > 0.0 {
        let mut domain_point = vec![false; core.points.len()];
        let dom = &core.patches[PATCH_DOMAIN];
        for f in dom.start..dom.start + dom.size {
            for &p in &core.faces[f] {
                domain_point[p as usize] = true;
            }
        }
        let mut hex_edge: crate::HashSet<(u32, u32)> = Default::default();
        let mut hex_len: HashMap<u32, f64> = HashMap::default();
        for f in gap.start..gap.start + gap.size {
            let poly = &core.faces[f];
            for k in 0..poly.len() {
                let (p, q) = (poly[k], poly[(k + 1) % poly.len()]);
                hex_edge.insert(sorted2(p, q));
                let l = crate::geom::norm(sub(core.points[p as usize], core.points[q as usize]));
                for x in [p, q] {
                    let e = hex_len.entry(x).or_insert(f64::INFINITY);
                    *e = e.min(l);
                }
            }
        }
        let core_of = |n: u32| match fill.source[n as usize] {
            Source::Core(p) => Some(p),
            _ => None,
        };
        // Displacement per fill node.
        let mut disp: HashMap<u32, [f64; 3]> = HashMap::default();
        for (&p, &a) in &core_node {
            if domain_point[p as usize] || node_sectors[a as usize].len() != 1 {
                continue;
            }
            let bf = &node_bfaces[a as usize];
            let Some(&f0) = bf.first() else { continue };
            let n0 = bfaces[&f0].n_in;
            if bf.iter().any(|f| dot(bfaces[f].n_in, n0) < 0.999) {
                continue;
            }
            let Some(&h) = hex_len.get(&p) else { continue };
            disp.insert(a, scale(n0, -gap_tilt * h));
        }
        let d_of = |n: u32| disp.get(&n).copied().unwrap_or([0.0; 3]);
        let mean = |ns: &[u32]| scale(ns.iter().fold([0.0; 3], |acc, &n| add(acc, d_of(n))), 1.0 / ns.len() as f64);
        for (k, &i) in &pts.id {
            let d = match *k {
                Key::Core(p) => core_node.get(&p).map(|&a| d_of(a)).unwrap_or([0.0; 3]),
                Key::EdgeMid(e) => {
                    let (a, c) = edge_ends[e as usize];
                    let on_hex_edge = match (core_of(a), core_of(c)) {
                        (Some(p), Some(q)) => hex_edge.contains(&sorted2(p, q)),
                        _ => false,
                    };
                    if on_hex_edge { mean(&[a, c]) } else { [0.0; 3] }
                }
                _ => [0.0; 3],
            };
            pts.pos[i as usize] = add(pts.pos[i as usize], d);
        }
    }

    // Points the quality pass may move: everything the dual created strictly
    // inside the transition region, and the hex core's side of the
    // interface (its corners, and the edge midpoints and face centroids
    // the dual put on its faces). Moving those tilts the hex faces towards
    // the transition cells, and pulls a protruding hex corner back where a
    // transition cell's centre would end up behind the face. Nothing on
    // the walls, the layer top or the outer boundary moves.
    // (`inner`: the first kind only, which are also the kinks dropped below.)
    let on_core = |n: u32| matches!(fill.source[n as usize], Source::Core(_));
    let mut inner = vec![false; pts.pos.len()];
    let mut free = vec![false; pts.pos.len()];
    for (k, &i) in &pts.id {
        inner[i as usize] = match *k {
            Key::TetCentroid(_) => true,
            Key::FaceCentroid(f) => !is_bface(f),
            Key::EdgeMid(e) => !edge_on_boundary[e as usize],
            _ => false,
        };
        free[i as usize] = inner[i as usize]
            || match *k {
                Key::FaceCentroid(f) => bfaces[&f].core_face != NONE,
                Key::EdgeMid(e) => {
                    let (a, c) = edge_ends[e as usize];
                    on_core(a) && on_core(c)
                }
                Key::Core(p) => faces_of_point.contains_key(&p),
                _ => false,
            };
    }
    let (mut mesh, kinds) = b.finish_tagged(pts.pos, n_cells);
    for f in mesh.neighbour.len()..mesh.faces.len() {
        for &p in &mesh.faces[f] {
            free[p as usize] = false;
        }
    }
    rep.face_kind = kinds;
    // The centroids of interior tet faces are only kinks in the edges
    // between tet centroids; with them every dual face zig-zags, and
    // OpenFOAM and ParaView cannot cut it into tets (on the car 23,000
    // faces, against 300 without them).
    let keep = crate::polymesh::drop_edge_kinks(&mut mesh, &inner);
    rep.free_points = vec![false; mesh.points.len()];
    for (old, &new) in keep.iter().enumerate() {
        if new != u32::MAX {
            rep.free_points[new as usize] = free[old];
        }
    }
    Ok((mesh, rep))
}

/// Cells whose faces do not close: an edge that their faces, each wound
/// out of the cell, do not run along as often one way as the other. None
/// in a correct mesh; a check. (A cell that wraps round a hex edge from
/// both sides uses that edge four times, twice each way, which is fine.)
pub fn open_cells(mesh: &PolyMesh) -> Vec<usize> {
    open_cell_edges(mesh).into_iter().map(|(c, _)| c).collect()
}

/// `open_cells`, each with one edge where it does not close.
pub fn open_cell_edges(mesh: &PolyMesh) -> Vec<(usize, (u32, u32))> {
    let mut edges: Vec<HashMap<(u32, u32), i32>> = vec![HashMap::default(); mesh.n_cells];
    for (f, pts) in mesh.faces.iter().enumerate() {
        let mut cells = vec![(mesh.owner[f] as usize, 1)];
        if f < mesh.neighbour.len() {
            cells.push((mesh.neighbour[f] as usize, -1));
        }
        for i in 0..pts.len() {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            let dir = if a < b { 1 } else { -1 };
            for &(c, side) in &cells {
                *edges[c].entry((a.min(b), a.max(b))).or_insert(0) += dir * side;
            }
        }
    }
    (0..mesh.n_cells)
        .filter_map(|c| edges[c].iter().find(|(_, &n)| n != 0).map(|(&e, _)| (c, e)))
        .collect()
}

impl std::fmt::Debug for DualReport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "cells: core {} layer {} transition {}; {} split nodes, {} core midpoints, {} fan fallbacks, {} wall sector vertices, {} pinch merges",
            self.core_cells,
            self.layer_cells,
            self.transition_cells,
            self.split_nodes,
            self.core_midpoints_inserted,
            self.fan_fallbacks,
            self.wall_sector_vertices,
            self.pinch_merges
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fans_closed_open_and_broken() {
        // Closed fan around a centre: 1->2->3->1.
        let f = fans(&[(1, 2), (3, 1), (2, 3)]).unwrap();
        assert_eq!(f.len(), 1);
        assert!(f[0].1);
        assert_eq!(f[0].0.len(), 3);
        // Two open fans: 1->2->3 and 7->8.
        let f = fans(&[(2, 3), (7, 8), (1, 2)]).unwrap();
        assert_eq!(f.len(), 2);
        assert!(f.iter().all(|g| !g.1));
        assert_eq!(f.iter().map(|g| g.0.len()).sum::<usize>(), 3);
        // Two triangles leaving from the same edge: not a fan.
        assert!(fans(&[(1, 2), (1, 3)]).is_none());
        assert!(fans(&[(1, 3), (2, 3)]).is_none());
    }

    #[test]
    fn open_cells_sees_a_face_wound_the_wrong_way() {
        // One unit cube, every face pointing out of it.
        use crate::polymesh::{Builder, PatchKind};
        let pts: Vec<[f64; 3]> = (0..8).map(|i| [(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64]).collect();
        let quads = [[0u32, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
        let build = |flip: usize| {
            let mut b = Builder::new(&[("all", PatchKind::Patch)]);
            for (i, q) in quads.iter().enumerate() {
                let mut q = q.to_vec();
                if i == flip {
                    q.reverse();
                }
                b.boundary(q, 0, 0);
            }
            b.finish(pts.clone(), 1)
        };
        assert!(open_cells(&build(usize::MAX)).is_empty());
        // Each edge of the flipped face is still used twice, but both
        // times in the same direction: counting alone would miss it.
        assert_eq!(open_cells(&build(2)), vec![0]);
    }

}
