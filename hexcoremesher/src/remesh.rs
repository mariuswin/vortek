//! Isotropic surface remeshing.
//!
//! Botsch & Kobbelt, "A remeshing approach to multiresolution modeling"
//! (2004): repeat split long edges, collapse short ones, flip for valence 6,
//! smooth tangentially and project back onto the input. Target length `L`,
//! edges are kept in `[4/5 L, 4/3 L]`.
//!
//! Sharp edges (dihedral angle above `feature_angle_deg`) and open
//! boundaries are features. Vertices on exactly two feature edges slide
//! along them; any other vertex touching a feature edge is a corner and does
//! not move. Feature edges are never flipped, collapses only run along them,
//! and splitting one makes a new feature vertex.
//!
//! Edges get shorter where the surface bends tightly: a rounded wingtip or
//! a leading edge whose radius is close to the target length would
//! otherwise be cut across by single triangles, and the layers grown from
//! them fold. The local length is `CURVATURE_ANGLE` times the radius of
//! curvature, but no less than `min_size_ratio` of the target, and it
//! grows by at most `SIZE_GRADING` per unit distance.
//!
//! Every operation works on an independent set: a pass picks operations
//! whose one-rings do not overlap, applies them, and rebuilds the adjacency.
//! Slower than a half-edge structure, but there is no incremental
//! bookkeeping to get wrong.

use crate::bvh::TriangleBvh;
use crate::geom::{add, cross, dot, norm, normalize, scale, sub};
use crate::stl::TriSurface;
use crate::{HashMap, HashSet};

const NONE: u32 = u32::MAX;
/// Turn of the surface normal along one edge, in radians (about 20 deg):
/// a half circle gets nine edges.
const CURVATURE_ANGLE: f64 = 0.35;
/// How fast the edge length may grow away from a tight bend.
const SIZE_GRADING: f64 = 0.3;

#[derive(Clone, Debug)]
pub struct RemeshSettings {
    /// Target edge length.
    pub target: f64,
    /// Rounds of split/collapse/flip/smooth. Default 10.
    pub iterations: u32,
    /// Dihedral angle above which an edge counts as sharp. Default 20: the
    /// slant edge of the Ahmed body bends by 25 degrees, and a rounded
    /// one changes the flow completely.
    pub feature_angle_deg: f64,
    /// The input is full of slivers (scanned, or an iso-surface): their
    /// normals are noise. Then slivers get no say in the shape checks, and
    /// the curvature comes from area-weighted, smoothed normals, ignoring
    /// edges far below the target. Off by default: on clean CAD input it
    /// changes the result a little, not always for the better.
    pub noisy_input: bool,
    /// Smallest edge length in tight bends, as a fraction of the target.
    /// Default 1/8; 1 gives a uniform mesh.
    pub min_size_ratio: f64,
    /// Target per part, for `remesh_parts` (empty: `target` everywhere).
    /// Where parts of different targets meet, the edges grade from one to
    /// the other.
    pub part_target: Vec<f64>,
    /// A coarser part keeps the finest target wherever a part with that
    /// target is closer than this, and grows from there: where the two
    /// meet (room for layer columns sliding along an unlayered part) and
    /// where they only face each other (a tunnel floor under a car, or the
    /// cells on the two sides of the narrow space differ hundreds of times
    /// in size).
    pub fine_near: f64,
    /// Points with a size of their own: within reach the edges are no
    /// longer than that size plus the grading times the distance
    /// (refinement from a solution, on walls the octree refines next to).
    pub size_sources: Vec<([f64; 3], f64)>,
}

impl RemeshSettings {
    pub fn new(target: f64) -> Self {
        RemeshSettings {
            target,
            iterations: 10,
            feature_angle_deg: 20.0,
            noisy_input: false,
            min_size_ratio: 0.125,
            part_target: Vec::new(),
            fine_near: 0.0,
            size_sources: Vec::new(),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Smooth,
    Feature,
    Corner,
}

/// Merge coincident STL vertices (within `tol`) and drop triangles that
/// collapse in the process.
pub fn weld(surface: &TriSurface, tol: f64) -> TriSurface {
    weld_keep(surface, tol).0
}

/// `weld`, and for every triangle of the result the index of the input
/// triangle it came from.
pub fn weld_keep(surface: &TriSurface, tol: f64) -> (TriSurface, Vec<usize>) {
    let mut map: HashMap<[i64; 3], u32> = HashMap::default();
    let mut points = Vec::new();
    let mut remap = Vec::with_capacity(surface.points.len());
    for p in &surface.points {
        let key = [
            (p[0] / tol).round() as i64,
            (p[1] / tol).round() as i64,
            (p[2] / tol).round() as i64,
        ];
        let id = *map.entry(key).or_insert_with(|| {
            points.push(*p);
            (points.len() - 1) as u32
        });
        remap.push(id);
    }
    let mut tris = Vec::with_capacity(surface.tris.len());
    let mut kept = Vec::with_capacity(surface.tris.len());
    for (i, t) in surface.tris.iter().enumerate() {
        let t = [remap[t[0] as usize], remap[t[1] as usize], remap[t[2] as usize]];
        if t[0] != t[1] && t[1] != t[2] && t[0] != t[2] {
            tris.push(t);
            kept.push(i);
        }
    }
    (TriSurface { points, tris }, kept)
}

/// Merge the ends of edges shorter than `tol`, drop the triangles that
/// collapse, and pairs of triangles that end up on the same three points.
/// If that leaves an edge with more than two triangles, nothing is merged.
/// Returns the surface, its parts, and how many points were merged away.
fn merge_coincident(s: &TriSurface, parts: &[u32], tol: f64) -> (TriSurface, Vec<u32>, usize) {
    let n = s.points.len();
    let mut parent: Vec<u32> = (0..n as u32).collect();
    fn root(p: &mut [u32], mut x: u32) -> u32 {
        while p[x as usize] != x {
            p[x as usize] = p[p[x as usize] as usize];
            x = p[x as usize];
        }
        x
    }
    let mut merged = 0;
    for t in &s.tris {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            if norm(sub(s.points[a as usize], s.points[b as usize])) < tol {
                let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
                if ra != rb {
                    parent[ra.max(rb) as usize] = ra.min(rb);
                    merged += 1;
                }
            }
        }
    }
    if merged == 0 {
        return (s.clone(), parts.to_vec(), 0);
    }
    let mut tris = Vec::new();
    let mut tparts = Vec::new();
    let mut seen: HashMap<[u32; 3], usize> = HashMap::default();
    let mut drop = Vec::new();
    for (i, t) in s.tris.iter().enumerate() {
        let r = t.map(|v| root(&mut parent, v));
        if r[0] == r[1] || r[1] == r[2] || r[0] == r[2] {
            continue;
        }
        let mut key = r;
        key.sort_unstable();
        if let Some(&j) = seen.get(&key) {
            drop.push(j);
            continue;
        }
        seen.insert(key, tris.len());
        tris.push(r);
        tparts.push(parts[i]);
    }
    drop.sort_unstable();
    for j in drop.into_iter().rev() {
        tris.remove(j);
        tparts.remove(j);
    }
    let mut uses: HashMap<(u32, u32), u32> = HashMap::default();
    for t in &tris {
        for k in 0..3 {
            *uses.entry(ek(t[k], t[(k + 1) % 3])).or_insert(0) += 1;
        }
    }
    if uses.values().any(|&u| u > 2) {
        return (s.clone(), parts.to_vec(), 0);
    }
    // Compact the points.
    let mut new_id = vec![u32::MAX; n];
    let mut points = Vec::new();
    for t in &mut tris {
        for v in t.iter_mut() {
            if new_id[*v as usize] == u32::MAX {
                new_id[*v as usize] = points.len() as u32;
                points.push(s.points[*v as usize]);
            }
            *v = new_id[*v as usize];
        }
    }
    (TriSurface { points, tris }, tparts, merged)
}

/// Runs of feature edges shorter than this many target lengths, with weak
/// ends (sharp turns or loose ends), are noise: the zigzag of a jagged
/// crease, or sharp edges between slivers.
const JAGGED_RUN: f64 = 3.0;

/// Drop the zigzag of jagged creases from the features.
///
/// The features split into runs at every vertex where they branch, end, or
/// turn by more than the feature angle. A crease from CAD gives long runs
/// between real corners; a crease that zigzags (an iso-surface, a scan, a
/// coarse export) gives short runs that turn sharply at both ends, and
/// slivers give isolated sharp edges with two loose ends. Those are
/// dropped: the remesher would have to keep every turn as a fixed
/// corner and could not clean up between them (folds, angles of zero).
/// The surface there is remeshed as smooth, which rounds the crease by
/// about a target length. Open edges and part borders always stay. Repeats
/// until nothing changes, as dropping a run can join two others. Returns
/// how many edges were dropped.
fn drop_jagged_features(
    pos: &[[f64; 3]],
    feat: &mut HashSet<(u32, u32)>,
    protected: &HashSet<(u32, u32)>,
    target: &[f64],
    feature_angle: f64,
) -> usize {
    let mut dropped = 0;
    for _ in 0..5 {
        let mut nb: HashMap<u32, Vec<u32>> = HashMap::default();
        for &(a, b) in feat.iter() {
            nb.entry(a).or_default().push(b);
            nb.entry(b).or_default().push(a);
        }
        // Where a run ends, and whether that end is a sharp turn (the
        // only kind of end a zigzag has).
        let kink = |v: u32| -> bool {
            let n = &nb[&v];
            if n.len() != 2 {
                return false;
            }
            let d0 = normalize(sub(pos[n[0] as usize], pos[v as usize]));
            let d1 = normalize(sub(pos[v as usize], pos[n[1] as usize]));
            matches!((d0, d1), (Some(d0), Some(d1)) if dot(d0, d1) < feature_angle.cos())
        };
        let is_end = |v: u32| nb[&v].len() != 2 || kink(v);
        if std::env::var("HCM_FEAT").is_ok() {
            let mut deg: std::collections::BTreeMap<usize, usize> = Default::default();
            let mut kinks = 0;
            for (&v, n) in &nb {
                *deg.entry(n.len()).or_insert(0) += 1;
                kinks += kink(v) as usize;
            }
            let mean_len: f64 = feat.iter().map(|&(a, b)| norm(sub(pos[a as usize], pos[b as usize]))).sum::<f64>() / feat.len().max(1) as f64;
            let t = target.iter().copied().fold(f64::INFINITY, f64::min);
            eprintln!("FEAT edges {} mean length {:.2} targets, vertex degrees {deg:?}, kinks {kinks}, protected {}", feat.len(), mean_len / t, feat.iter().filter(|e| protected.contains(e)).count());
        }
        let mut seen: HashSet<(u32, u32)> = HashSet::default();
        let mut drop: Vec<(u32, u32)> = Vec::new();
        let starts: Vec<u32> = {
            let mut v: Vec<u32> = nb.keys().copied().filter(|&v| is_end(v)).collect();
            v.sort_unstable();
            v
        };
        for s in starts {
            for &first in &nb[&s] {
                if seen.contains(&ek(s, first)) {
                    continue;
                }
                let (mut prev, mut cur) = (s, first);
                let mut run = vec![ek(s, first)];
                let mut length = norm(sub(pos[s as usize], pos[first as usize]));
                while !is_end(cur) {
                    let next = *nb[&cur].iter().find(|&&x| x != prev).unwrap();
                    run.push(ek(cur, next));
                    length += norm(sub(pos[cur as usize], pos[next as usize]));
                    prev = cur;
                    cur = next;
                    if cur == s {
                        break;
                    }
                }
                for &e in &run {
                    seen.insert(e);
                }
                let size = target[s as usize].min(target[cur as usize]);
                // Noise: a short run that turns sharply at both ends (a
                // zigzag), or one or two edges with a loose end (a sharp
                // edge between slivers, whose normals mean nothing). A
                // longer run with loose ends is a real edge that fades out
                // (the ONERA wing's root near the leading edge); junctions
                // are real corners.
                let weak = |v: u32| kink(v) || nb[&v].len() == 1;
                let loose = nb[&s].len() == 1 || nb[&cur].len() == 1;
                let noise = weak(s) && weak(cur) && (if loose { run.len() <= 2 } else { true });
                if noise && cur != s && length < JAGGED_RUN * size && !run.iter().any(|e| protected.contains(e)) {
                    drop.extend(run);
                }
            }
        }
        if drop.is_empty() {
            break;
        }
        for e in drop {
            if feat.remove(&e) {
                dropped += 1;
                if std::env::var("HCM_FEAT").is_ok() {
                    eprintln!("FEAT dropped {:?} - {:?}", pos[e.0 as usize], pos[e.1 as usize]);
                }
            }
        }
    }
    dropped
}

fn ek(a: u32, b: u32) -> (u32, u32) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

/// Height below this fraction of the longest edge: a sliver, whose normal
/// means nothing.
const SLIVER: f64 = 0.01;

fn is_sliver(p: &[[f64; 3]], t: [u32; 3]) -> bool {
    let area2 = norm(tri_normal(p, t));
    let longest = (0..3).map(|k| norm(sub(p[t[k] as usize], p[t[(k + 1) % 3] as usize]))).fold(0.0, f64::max);
    // height = area2 / longest
    area2 < SLIVER * longest * longest
}

fn tri_normal(p: &[[f64; 3]], t: [u32; 3]) -> [f64; 3] {
    let a = p[t[0] as usize];
    cross(sub(p[t[1] as usize], a), sub(p[t[2] as usize], a))
}

fn third(t: [u32; 3], a: u32, b: u32) -> u32 {
    *t.iter().find(|&&x| x != a && x != b).unwrap()
}

/// Rotate `t` so that it starts with the edge {a, b} in its own direction.
fn rotate_to_edge(t: [u32; 3], a: u32, b: u32) -> [u32; 3] {
    for k in 0..3 {
        let (p, q) = (t[k], t[(k + 1) % 3]);
        if (p == a && q == b) || (p == b && q == a) {
            return [p, q, t[(k + 2) % 3]];
        }
    }
    unreachable!("edge not in triangle")
}

#[derive(Clone, Copy)]
struct EdgeTris {
    t: [u32; 2],
    n: u8,
}

struct Adj {
    start: Vec<usize>,
    vt: Vec<u32>,
    edges: HashMap<(u32, u32), EdgeTris>,
}

impl Adj {
    fn build(nv: usize, tris: &[[u32; 3]]) -> Adj {
        let mut start = vec![0usize; nv + 1];
        for t in tris {
            for &v in t {
                start[v as usize + 1] += 1;
            }
        }
        for i in 0..nv {
            start[i + 1] += start[i];
        }
        let mut fill = start.clone();
        let mut vt = vec![0u32; start[nv]];
        let mut edges: HashMap<(u32, u32), EdgeTris> = HashMap::with_capacity_and_hasher(tris.len() * 3 / 2, Default::default());
        for (ti, t) in tris.iter().enumerate() {
            for k in 0..3 {
                let v = t[k] as usize;
                vt[fill[v]] = ti as u32;
                fill[v] += 1;
                let e = edges.entry(ek(t[k], t[(k + 1) % 3])).or_insert(EdgeTris { t: [NONE; 2], n: 0 });
                if (e.n as usize) < 2 {
                    e.t[e.n as usize] = ti as u32;
                }
                e.n = e.n.saturating_add(1);
            }
        }
        Adj { start, vt, edges }
    }

    fn tris_of(&self, v: u32) -> &[u32] {
        &self.vt[self.start[v as usize]..self.start[v as usize + 1]]
    }

    fn ring(&self, tris: &[[u32; 3]], v: u32) -> Vec<u32> {
        let mut r: Vec<u32> = self
            .tris_of(v)
            .iter()
            .flat_map(|&t| tris[t as usize])
            .filter(|&x| x != v)
            .collect();
        r.sort_unstable();
        r.dedup();
        r
    }
}

struct Work {
    pos: Vec<[f64; 3]>,
    kind: Vec<Kind>,
    tris: Vec<[u32; 3]>,
    feat: HashSet<(u32, u32)>,
    /// Target edge length at each vertex.
    size: Vec<f64>,
    /// Target length at the input's vertices and the input's triangles,
    /// looked up through the input BVH: inside a triangle the size grows
    /// away from each corner as fast as the grading allows.
    in_size: Vec<f64>,
    in_points: Vec<[f64; 3]>,
    in_tris: Vec<[u32; 3]>,
    /// ... never above the target of the triangle's part.
    in_tri_target: Vec<f64>,
    /// Whether parts have different targets. Only then does the size grow
    /// inside an input triangle; with one target everywhere a triangle
    /// takes the smallest size of its corners, which keeps a trailing edge
    /// on a symmetry plane well resolved.
    graded: bool,
    /// The parts with the finest target, and that target: within
    /// `fine_near` of them every other part keeps it, then grows.
    fine_parts: Option<TriangleBvh>,
    fine_target: f64,
    fine_near: f64,
    sources: SizeSources,
    /// The input is full of slivers (an iso-surface, a scan): their
    /// normals are noise, so they get no say in the shape checks.
    noisy: bool,
}

/// Exact branch-and-bound BVH over size sources `(q, s)` answering
/// `min_i (s_i + SIZE_GRADING * |p - q_i|)` in O(log N) instead of scanning
/// hundreds of thousands of volume cells in a single coarse grid bucket.
struct SizeSourceNode {
    bb: crate::Aabb,
    min_s: f64,
    left: u32,
    right: u32,
    start: u32,
    len: u32,
}

struct SizeSources {
    points: Vec<([f64; 3], f64)>,
    nodes: Vec<SizeSourceNode>,
}

impl SizeSources {
    const LEAF: usize = 16;

    /// Sources finer than `coarsest` (the largest target anywhere; a
    /// source reaches until it has grown to that).
    fn new(points: &[([f64; 3], f64)], coarsest: f64) -> Self {
        let mut pts: Vec<([f64; 3], f64)> = points.iter().copied().filter(|&(_, s)| s > 0.0 && s < coarsest).collect();
        let mut nodes = Vec::new();
        if !pts.is_empty() {
            let len = pts.len();
            Self::build(&mut pts, &mut nodes, 0, len);
        }
        SizeSources { points: pts, nodes }
    }

    fn build(pts: &mut [([f64; 3], f64)], nodes: &mut Vec<SizeSourceNode>, start: usize, end: usize) -> u32 {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        let mut min_s = f64::INFINITY;
        for &(p, s) in &pts[start..end] {
            for a in 0..3 {
                lo[a] = lo[a].min(p[a]);
                hi[a] = hi[a].max(p[a]);
            }
            min_s = min_s.min(s);
        }
        let bb = crate::Aabb { min: lo, max: hi };
        let idx = nodes.len() as u32;
        let count = end - start;
        nodes.push(SizeSourceNode { bb, min_s, left: NONE, right: NONE, start: start as u32, len: count as u32 });
        if count <= Self::LEAF {
            return idx;
        }
        let ext = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
        let axis = if ext[0] >= ext[1] && ext[0] >= ext[2] {
            0
        } else if ext[1] >= ext[2] {
            1
        } else {
            2
        };
        let mid = start + count / 2;
        pts[start..end].select_nth_unstable_by(mid - start, |a, b| a.0[axis].total_cmp(&b.0[axis]));
        let left = Self::build(pts, nodes, start, mid);
        let right = Self::build(pts, nodes, mid, end);
        nodes[idx as usize].left = left;
        nodes[idx as usize].right = right;
        nodes[idx as usize].len = 0;
        idx
    }

    fn size_at(&self, p: [f64; 3]) -> f64 {
        if self.nodes.is_empty() {
            return f64::INFINITY;
        }
        let mut best = f64::INFINITY;
        let mut stack = [0u32; 64];
        let mut sp = 1usize;
        stack[0] = 0;
        while sp > 0 {
            sp -= 1;
            let n = &self.nodes[stack[sp] as usize];
            let lb = n.min_s + SIZE_GRADING * n.bb.dist2_to_point(p).sqrt();
            if lb >= best {
                continue;
            }
            if n.len > 0 {
                let s = n.start as usize;
                for &(q, sq) in &self.points[s..s + n.len as usize] {
                    if sq < best {
                        let cand = sq + SIZE_GRADING * norm(sub(p, q));
                        if cand < best {
                            best = cand;
                        }
                    }
                }
            } else {
                let l = n.left;
                let r = n.right;
                let nl = &self.nodes[l as usize];
                let nr = &self.nodes[r as usize];
                let lbl = nl.min_s + SIZE_GRADING * nl.bb.dist2_to_point(p).sqrt();
                let lbr = nr.min_s + SIZE_GRADING * nr.bb.dist2_to_point(p).sqrt();
                // Visit tighter lower bound first so `best` shrinks fast.
                if lbl < lbr {
                    if lbr < best {
                        stack[sp] = r;
                        sp += 1;
                    }
                    if lbl < best {
                        stack[sp] = l;
                        sp += 1;
                    }
                } else {
                    if lbl < best {
                        stack[sp] = l;
                        sp += 1;
                    }
                    if lbr < best {
                        stack[sp] = r;
                        sp += 1;
                    }
                }
            }
        }
        best
    }
}

/// Summary of a remeshed surface, against the target length.
#[derive(Clone, Debug)]
pub struct RemeshStats {
    pub n_verts: usize,
    pub n_tris: usize,
    pub n_feature_edges: usize,
    pub min_angle_deg: f64,
    pub max_angle_deg: f64,
    /// Fraction of triangles with a smallest angle below 30 degrees.
    pub frac_below_30: f64,
    /// Edge length / target: min, mean, max.
    pub edge_ratio: [f64; 3],
    /// Fraction of edges within [4/5, 4/3] of the target.
    pub frac_in_band: f64,
    /// Vertex valence histogram (index = valence, capped at 12).
    pub valence: Vec<usize>,
    /// Largest distance from an input vertex to the result: how much of
    /// the input shape (mainly sharp edges and corners) got lost.
    pub max_input_deviation: f64,
    /// Edges between two triangles facing almost opposite ways (folds).
    /// Must be zero; layers cannot grow from a folded wall.
    pub folds: usize,
    /// Flat triangles removed from the result (`heal::remove_caps`).
    pub caps_removed: usize,
    /// Points of the result merged with another at the same place.
    pub points_merged: usize,
    /// Input feature edges dropped as the zigzag of a jagged crease.
    pub jagged_dropped: usize,
    /// The input was full of slivers and got the noise-robust treatment.
    pub noisy_input: bool,
    /// What the orientation fix on the input did.
    pub orient: crate::heal::OrientStats,
}

impl std::fmt::Display for RemeshStats {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(
            f,
            "{} verts, {} tris, {} feature edges",
            self.n_verts, self.n_tris, self.n_feature_edges
        )?;
        writeln!(
            f,
            "angles {:.1}..{:.1} deg, {:.2}% of tris below 30 deg",
            self.min_angle_deg,
            self.max_angle_deg,
            100.0 * self.frac_below_30
        )?;
        writeln!(
            f,
            "edge/target min {:.2} mean {:.2} max {:.2}, {:.1}% in [0.8, 1.33]",
            self.edge_ratio[0],
            self.edge_ratio[1],
            self.edge_ratio[2],
            100.0 * self.frac_in_band
        )?;
        let v: Vec<String> = self
            .valence
            .iter()
            .enumerate()
            .filter(|(_, n)| **n > 0)
            .map(|(k, n)| format!("{k}:{n}"))
            .collect();
        writeln!(f, "valence {}", v.join(" "))?;
        writeln!(f, "max input deviation {:.3e}, {} folds", self.max_input_deviation, self.folds)?;
        write!(
            f,
            "input: {} pieces, {} triangles re-wound, {} pieces turned inside out",
            self.orient.components, self.orient.flipped_inconsistent, self.orient.flipped_components
        )
    }
}

/// Remesh `input` (an STL soup or indexed surface) to `settings.target`.
pub fn remesh(input: &TriSurface, settings: &RemeshSettings) -> (TriSurface, RemeshStats) {
    let (out, _, stats) = remesh_parts(input, &vec![0; input.num_tris()], settings);
    (out, stats)
}

/// `remesh` for a surface made of parts (`parts[t]` for every input
/// triangle). Borders between parts are kept as sharp edges, and the part
/// of every output triangle is returned alongside.
pub fn remesh_parts(input: &TriSurface, parts: &[u32], settings: &RemeshSettings) -> (TriSurface, Vec<u32>, RemeshStats) {
    let bb = input.bbox().expect("empty surface");
    let (mut welded, kept) = weld_keep(input, 1e-9 * bb.size());
    let mut welded_parts: Vec<u32> = kept.iter().map(|&i| parts[i]).collect();
    let orient = crate::heal::orient_outward(&mut welded);
    crate::heal::remove_caps(&mut welded, &mut welded_parts);
    let bvh = TriangleBvh::build(&welded);
    let l = settings.target;

    // Features on the input.
    let cos_feat = settings.feature_angle_deg.to_radians().cos();
    let adj = Adj::build(welded.points.len(), &welded.tris);
    let mut feat = HashSet::default();
    let mut segments = Vec::new();
    for (&(a, b), e) in &adj.edges {
        let sharp = if e.n != 2 {
            true
        } else if welded_parts[e.t[0] as usize] != welded_parts[e.t[1] as usize] {
            true
        } else {
            let n0 = normalize(tri_normal(&welded.points, welded.tris[e.t[0] as usize]));
            let n1 = normalize(tri_normal(&welded.points, welded.tris[e.t[1] as usize]));
            match (n0, n1) {
                (Some(n0), Some(n1)) => dot(n0, n1) < cos_feat,
                _ => true,
            }
        };
        if sharp {
            feat.insert((a, b));
            segments.push([welded.points[a as usize], welded.points[b as usize]]);
        }
    }

    let mut vtarget = vec![f64::INFINITY; welded.points.len()];
    for (t, tri) in welded.tris.iter().enumerate() {
        let target = settings.part_target.get(welded_parts[t] as usize).copied().unwrap_or(l);
        for &v in tri {
            vtarget[v as usize] = vtarget[v as usize].min(target);
        }
    }
    for x in &mut vtarget {
        if !x.is_finite() {
            *x = l;
        }
    }
    let mut protected: HashSet<(u32, u32)> = HashSet::default();
    for (&(a, b), e) in &adj.edges {
        if e.n != 2 || welded_parts[e.t[0] as usize] != welded_parts[e.t[1] as usize] {
            protected.insert((a, b));
        }
    }
    let jagged = drop_jagged_features(&welded.points, &mut feat, &protected, &vtarget, settings.feature_angle_deg.to_radians());
    // Noisy input (`RemeshSettings::noisy_input`) gets the noise-robust
    // treatment; clean input is remeshed as before (those rules changed
    // clean CAD walls a little, and not always for the better). The share
    // of slivers does not tell the two apart: long thin triangles on flat
    // faces are harmless (the Ahmed body's input has 11%, a blob from
    // marching tetrahedra 0.6%).
    let noisy = settings.noisy_input;
    let vsize = curvature_sizes(&welded, &adj, &feat, &vtarget, settings.min_size_ratio * l, noisy);

    let mut w = Work {
        pos: welded.points.clone(),
        kind: vec![Kind::Smooth; welded.points.len()],
        tris: welded.tris.clone(),
        feat,
        size: vsize.clone(),
        in_size: vsize,
        in_points: welded.points.clone(),
        in_tris: welded.tris.clone(),
        graded: settings.part_target.iter().any(|&t| t != settings.part_target.first().copied().unwrap_or(l)),
        fine_parts: None,
        fine_target: l,
        fine_near: settings.fine_near,
        sources: SizeSources::new(&settings.size_sources, settings.part_target.iter().copied().fold(l, f64::max)),
        in_tri_target: (0..welded.tris.len()).map(|t| settings.part_target.get(welded_parts[t] as usize).copied().unwrap_or(l)).collect(),
        noisy,
    };
    if w.graded && settings.fine_near > 0.0 {
        let finest = settings.part_target.iter().copied().fold(f64::INFINITY, f64::min);
        let fine = TriSurface {
            points: welded.points.clone(),
            tris: (0..welded.tris.len()).filter(|&t| w.in_tri_target[t] <= finest).map(|t| welded.tris[t]).collect(),
        };
        if fine.num_tris() > 0 {
            w.fine_parts = Some(TriangleBvh::build(&fine));
            w.fine_target = finest;
        }
    }
    w.classify_vertices();
    w.mark_extra_corners(&adj, settings.feature_angle_deg.to_radians());
    w.flip_flat_to_delaunay();
    if std::env::var("HCM_FEAT").is_ok() {
        let corners = w.kind.iter().filter(|k| matches!(k, Kind::Corner)).count();
        let feats = w.kind.iter().filter(|k| matches!(k, Kind::Feature)).count();
        let mut short = 0;
        let mut min_angle = 180.0f64;
        for t in &w.tris {
            for k in 0..3 {
                let p = w.pos[t[k] as usize];
                let a = sub(w.pos[t[(k + 1) % 3] as usize], p);
                let b = sub(w.pos[t[(k + 2) % 3] as usize], p);
                min_angle = min_angle.min((dot(a, b) / (norm(a) * norm(b))).clamp(-1.0, 1.0).acos().to_degrees());
                if norm(a) < 0.05 * l {
                    short += 1;
                }
            }
        }
        eprintln!("FEAT input: {} points, {} triangles, {corners} corners, {feats} on features, {short} half-edges below 0.05 target, smallest angle {min_angle:.2} deg", w.pos.len(), w.tris.len());
    }

    let check = std::env::var_os("HCM_RCHK").is_some();
    let defects = |w: &Work| {
        let mut seen: crate::HashMap<[u32; 3], u32> = crate::HashMap::default();
        let mut edges: crate::HashMap<(u32, u32), u32> = crate::HashMap::default();
        for t in &w.tris {
            let mut k = *t;
            k.sort_unstable();
            *seen.entry(k).or_insert(0) += 1;
            for i in 0..3 {
                *edges.entry(ek(t[i], t[(i + 1) % 3])).or_insert(0) += 1;
            }
        }
        let adj = Adj::build(w.pos.len(), &w.tris);
        let folds = adj
            .edges
            .values()
            .filter(|e| e.n == 2)
            .filter(|e| {
                match (normalize(tri_normal(&w.pos, w.tris[e.t[0] as usize])), normalize(tri_normal(&w.pos, w.tris[e.t[1] as usize]))) {
                    (Some(a), Some(b)) => dot(a, b) < -0.9,
                    _ => false,
                }
            })
            .count();
        (seen.values().filter(|&&n| n > 1).count(), edges.values().filter(|&&n| n > 2).count(), folds)
    };
    let seg_bvh = {
        let mut pts = Vec::with_capacity(segments.len() * 2);
        let mut tris = Vec::with_capacity(segments.len());
        for s in &segments {
            let i = pts.len() as u32;
            pts.push(s[0]);
            pts.push(s[1]);
            tris.push([i, i + 1, i + 1]);
        }
        TriangleBvh::build(&TriSurface { points: pts, tris })
    };

    w.refresh_sizes(&bvh);
    for it in 0..settings.iterations {
        let mut last = if check { defects(&w) } else { (0, 0, 0) };
        let timing = std::env::var_os("HCM_RTIME").is_some();
        let t_op = std::cell::Cell::new(std::time::Instant::now());
        let mut report = |w: &Work, op: &str| {
            if timing {
                eprintln!("HCM_RTIME iteration {it} {op}: {:.2?}, {} triangles", t_op.get().elapsed(), w.tris.len());
                t_op.set(std::time::Instant::now());
            }
            if check {
                let d = defects(w);
                if d != last {
                    println!("HCM_RCHK iteration {it} after {op}: duplicate triangles {}, non-manifold edges {}, folds {}", d.0, d.1, d.2);
                    last = d;
                }
            }
        };
        w.split_long(&bvh);
        report(&w, "split");
        w.flip_flat_to_delaunay();
        report(&w, "flat flips");
        w.swap_caps();
        report(&w, "swap caps");
        w.collapse_short();
        report(&w, "collapse");
        w.flip_for_valence();
        report(&w, "flip");
        w.smooth_and_project(&bvh, &seg_bvh);
        report(&w, "smooth");
        w.refresh_sizes(&bvh);
    }
    w.unfold(&bvh);
    if check {
        // The worst triangles, and their corner kinds.
        let mut worst: Vec<(f64, [u32; 3])> = w
            .tris
            .iter()
            .map(|&t| {
                let a = (0..3)
                    .map(|k| {
                        let p = w.pos[t[k] as usize];
                        let (u, v) = (sub(w.pos[t[(k + 1) % 3] as usize], p), sub(w.pos[t[(k + 2) % 3] as usize], p));
                        (dot(u, v) / (norm(u) * norm(v))).clamp(-1.0, 1.0).acos().to_degrees()
                    })
                    .fold(180.0, f64::min);
                (a, t)
            })
            .collect();
        worst.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
        for &(a, t) in worst.iter().take(8) {
            println!(
                "HCM_RCHK sliver {a:.2} deg at {:.4?}, kinds {:?}",
                w.pos[t[0] as usize],
                t.map(|v| w.kind[v as usize])
            );
        }
    }
    if check {
        // Where the folds off feature edges are, and the sizes there.
        let adj = Adj::build(w.pos.len(), &w.tris);
        let mut n = 0;
        for (&(a, b), e) in &adj.edges {
            if e.n != 2 {
                continue;
            }
            let (t0, t1) = (w.tris[e.t[0] as usize], w.tris[e.t[1] as usize]);
            if w.feat.contains(&(a, b)) {
                continue;
            }
            if let (Some(x), Some(y)) = (normalize(tri_normal(&w.pos, t0)), normalize(tri_normal(&w.pos, t1))) {
                if dot(x, y) < -0.9 {
                    n += 1;
                    if n <= 12 {
                        let l = w.len(a, b);
                        println!(
                            "HCM_RCHK fold at {:.4?}: edge {l:.3e}, sizes {:.3e} {:.3e}, kinds {:?} {:?}, triangles {t0:?} {t1:?}",
                            w.pos[a as usize], w.size[a as usize], w.size[b as usize], w.kind[a as usize], w.kind[b as usize]
                        );
                    }
                }
            }
        }
    }
    w.compact();

    let out = TriSurface {
        points: w.pos.clone(),
        tris: w.tris.clone(),
    };
    let mut stats = w.stats(&welded);
    stats.orient = orient;
    // Part of each output triangle. Part borders are feature edges of the
    // result, so the triangles between feature edges form patches that lie
    // in exactly one part. Every triangle votes with the part of the input
    // triangle nearest its centroid, and each patch takes the majority: a
    // single vote can be wrong (a sliver in a narrow corner whose centroid
    // is closer to the other part), a patch hardly.
    let votes: Vec<u32> = (0..out.num_tris())
        .map(|t| {
            let [a, b, c] = out.triangle(t);
            let ctr = scale(add(add(a, b), c), 1.0 / 3.0);
            bvh.closest_point(ctr).map_or(0, |h| welded_parts[h.tri])
        })
        .collect();
    let nt = out.num_tris();
    let mut parent: Vec<usize> = (0..nt).collect();
    fn root(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut by_edge: HashMap<(u32, u32), Vec<usize>> = HashMap::default();
    for (t, tri) in out.tris.iter().enumerate() {
        for k in 0..3 {
            by_edge.entry(ek(tri[k], tri[(k + 1) % 3])).or_default().push(t);
        }
    }
    for (e, ts) in &by_edge {
        if ts.len() == 2 && !w.feat.contains(e) {
            let (a, b) = (root(&mut parent, ts[0]), root(&mut parent, ts[1]));
            parent[a] = b;
        }
    }
    let mut tally: HashMap<(usize, u32), usize> = HashMap::default();
    for t in 0..nt {
        *tally.entry((root(&mut parent, t), votes[t])).or_insert(0) += 1;
    }
    let mut winner: HashMap<usize, (usize, u32)> = HashMap::default();
    for (&(r, part), &n) in &tally {
        let e = winner.entry(r).or_insert((n, part));
        if (n, std::cmp::Reverse(part)) > (e.0, std::cmp::Reverse(e.1)) {
            *e = (n, part);
        }
    }
    let mut out_parts: Vec<u32> = (0..nt).map(|t| winner[&root(&mut parent, t)].1).collect();
    // Flat triangles can survive between feature vertices the remesher may
    // not move (a jagged crease in the input); a prism grown on one is
    // invalid at any height.
    let mut out = out;
    stats.caps_removed = crate::heal::remove_caps(&mut out, &mut out_parts);
    // Edges of zero length can survive too (the collapse refuses edges whose
    // triangles are already degenerate); merging their ends changes no
    // geometry.
    let (o2, p2, merged) = merge_coincident(&out, &out_parts, 1e-9 * bb.size());
    if merged > 0 {
        out = o2;
        out_parts = p2;
        stats.caps_removed += crate::heal::remove_caps(&mut out, &mut out_parts);
    }
    stats.points_merged = merged;
    stats.jagged_dropped = jagged;
    stats.noisy_input = w.noisy;
    (out, out_parts, stats)
}

impl Work {
    fn classify_vertices(&mut self) {
        let mut count = vec![0u32; self.pos.len()];
        for &(a, b) in &self.feat {
            count[a as usize] += 1;
            count[b as usize] += 1;
        }
        for (k, c) in self.kind.iter_mut().zip(count) {
            *k = match c {
                0 => Kind::Smooth,
                2 => Kind::Feature,
                _ => Kind::Corner,
            };
        }
    }

    /// Corners that the edge test alone misses:
    /// - tips: the angles around a vertex fall well short of 360 degrees
    ///   (a cone apex), even though no single edge is sharp;
    /// - kinks: a vertex on exactly two feature edges that meet at an angle.
    ///
    /// Only called on the input, where `adj` is valid.
    fn mark_extra_corners(&mut self, adj: &Adj, feature_angle: f64) {
        const TIP_DEFICIT: f64 = 1.0; // radians, about 57 degrees
        let mut angle_sum = vec![0.0f64; self.pos.len()];
        for t in &self.tris {
            for k in 0..3 {
                let p = self.pos[t[k] as usize];
                let a = sub(self.pos[t[(k + 1) % 3] as usize], p);
                let b = sub(self.pos[t[(k + 2) % 3] as usize], p);
                angle_sum[t[k] as usize] += (dot(a, b) / (norm(a) * norm(b))).clamp(-1.0, 1.0).acos();
            }
        }
        let mut feat_nb: HashMap<u32, Vec<u32>> = HashMap::default();
        for &(a, b) in &self.feat {
            feat_nb.entry(a).or_default().push(b);
            feat_nb.entry(b).or_default().push(a);
        }
        for v in 0..self.pos.len() {
            match self.kind[v] {
                Kind::Smooth => {
                    let closed = adj.tris_of(v as u32).len() > 0;
                    if closed && 2.0 * std::f64::consts::PI - angle_sum[v] > TIP_DEFICIT {
                        self.kind[v] = Kind::Corner;
                    }
                }
                Kind::Feature => {
                    let nb = &feat_nb[&(v as u32)];
                    let d0 = normalize(sub(self.pos[nb[0] as usize], self.pos[v]));
                    let d1 = normalize(sub(self.pos[v], self.pos[nb[1] as usize]));
                    if let (Some(d0), Some(d1)) = (d0, d1) {
                        // Straight line: d0 == d1. Kink: they turn.
                        if dot(d0, d1) < feature_angle.cos() {
                            self.kind[v] = Kind::Corner;
                        }
                    }
                }
                Kind::Corner => {}
            }
        }
    }

    fn len(&self, a: u32, b: u32) -> f64 {
        norm(sub(self.pos[a as usize], self.pos[b as usize]))
    }

    /// Edge length over the local target.
    fn rel(&self, a: u32, b: u32) -> f64 {
        self.len(a, b) / (0.5 * (self.size[a as usize] + self.size[b as usize]))
    }

    fn size_at(&self, bvh: &TriangleBvh, p: [f64; 3]) -> f64 {
        bvh.closest_point(p).map_or(f64::INFINITY, |h| {
            if !self.graded {
                return self.in_tris[h.tri].iter().map(|&v| self.in_size[v as usize]).fold(self.in_tri_target[h.tri], f64::min).min(self.sources.size_at(h.point));
            }
            self.in_tris[h.tri]
                .iter()
                .map(|&v| self.in_size[v as usize] + SIZE_GRADING * norm(sub(h.point, self.in_points[v as usize])))
                .fold(self.in_tri_target[h.tri], f64::min)
                .min(self.near_fine_size(h.point, self.in_tri_target[h.tri]))
                .min(self.sources.size_at(h.point))
        })
    }

    /// Size at `p` on a part of target `own` from how close the finest
    /// parts are: their target within `fine_near`, then growing.
    fn near_fine_size(&self, p: [f64; 3], own: f64) -> f64 {
        let Some(fine) = &self.fine_parts else { return f64::INFINITY };
        if own <= self.fine_target {
            return f64::INFINITY;
        }
        // Further away than this the part's own target is smaller anyway.
        let reach = self.fine_near + (own - self.fine_target) / SIZE_GRADING;
        match fine.closest_point_within(p, reach) {
            Some(h) => self.fine_target + SIZE_GRADING * (h.dist2.sqrt() - self.fine_near).max(0.0),
            None => f64::INFINITY,
        }
    }

    fn refresh_sizes(&mut self, bvh: &TriangleBvh) {
        for v in 0..self.pos.len() {
            self.size[v] = self.size_at(bvh, self.pos[v]);
        }
    }

    fn split_long(&mut self, bvh: &TriangleBvh) {
        for pass in 0..64 {
            let adj = Adj::build(self.pos.len(), &self.tris);
            let mut long: Vec<((u32, u32), f64, f64)> = adj
                .edges
                .iter()
                .filter(|(_, e)| e.n <= 2)
                .map(|(&k, _)| (k, self.len(k.0, k.1), self.rel(k.0, k.1)))
                .filter(|&(_, _, d)| d > 4.0 / 3.0)
                .collect();
            if long.is_empty() {
                return;
            }
            // Split longest physical edges first (Rivara longest-edge order):
            // under steep adaptive size fields, sorting by `rel = len / size`
            // alone splits short edges in fine regions 10+ times before long
            // edges to coarse corners, creating needle fans whose floating-point
            // normals flip and fold.
            long.sort_by(|x, y| y.1.partial_cmp(&x.1).unwrap().then(y.2.partial_cmp(&x.2).unwrap()).then(x.0.cmp(&y.0)));
            // A split only rewrites the edge's own triangles, so it is safe
            // as long as neither was rewritten earlier in this pass.
            let mut changed = vec![false; self.tris.len()];
            let mut split_any = false;
            for ((a, b), ab_len, _) in long {
                let e = adj.edges[&(a, b)];
                let ts: Vec<u32> = e.t.iter().copied().filter(|&t| t != NONE).collect();
                if ts.iter().any(|&t| changed[t as usize]) {
                    continue;
                }
                // Defer splitting an edge if an incident triangle has a much
                // longer edge that also exceeds the split threshold (so the
                // longer edge bisects first).
                let has_much_longer = ts.iter().any(|&t| {
                    let tri = self.tris[t as usize];
                    (0..3).any(|k| {
                        let (u, v) = (tri[k], tri[(k + 1) % 3]);
                        ek(u, v) != ek(a, b)
                            && self.len(u, v) > 1.2 * ab_len
                            && self.rel(u, v) > 4.0 / 3.0
                    })
                });
                if has_much_longer {
                    continue;
                }
                for &t in &ts {
                    changed[t as usize] = true;
                }
                let m = self.pos.len() as u32;
                let mid = scale(add(self.pos[a as usize], self.pos[b as usize]), 0.5);
                self.size.push(self.size_at(bvh, mid));
                self.pos.push(mid);
                if self.feat.remove(&(a, b)) {
                    self.kind.push(Kind::Feature);
                    self.feat.insert(ek(a, m));
                    self.feat.insert(ek(m, b));
                } else {
                    self.kind.push(Kind::Smooth);
                }
                for t in ts {
                    let [p, q, r] = rotate_to_edge(self.tris[t as usize], a, b);
                    self.tris[t as usize] = [p, m, r];
                    self.tris.push([m, q, r]);
                    changed.push(true);
                }
                split_any = true;
            }
            if !split_any {
                return;
            }
            // Keep flat faces (tunnel floors, box walls) Delaunay as refinement
            // cascades down across large size ratios instead of accumulating
            // sliver strips across 64 unchecked passes.
            if pass % 2 == 1 {
                self.flip_flat_to_delaunay();
            }
        }
    }

    /// Swap away flat triangles: one corner (nearly) on the opposite edge.
    /// Splitting makes them out of needle-shaped input triangles, whose
    /// width shrinks to nothing towards the tip while the pieces stay one
    /// target length long. Their normals mean nothing, so the checks of
    /// collapse, flip and smoothing cannot be trusted next to them. The
    /// long edge goes, and the neighbour across it is split at the corner
    /// instead.
    fn swap_caps(&mut self) {
        for _pass in 0..8 {
            let adj = Adj::build(self.pos.len(), &self.tris);
            let mut touched = vec![false; self.tris.len()];
            // Edges made by swaps in this pass: `adj` does not know them,
            // and making one twice gives two triangles on the same three
            // points (a fold TetGen refuses).
            let mut made: crate::HashSet<(u32, u32)> = crate::HashSet::default();
            let mut any = false;
            for t in 0..self.tris.len() {
                if touched[t] {
                    continue;
                }
                let tri = self.tris[t];
                let len = [self.len(tri[0], tri[1]), self.len(tri[1], tri[2]), self.len(tri[2], tri[0])];
                let k = (0..3).max_by(|&a, &b| len[a].partial_cmp(&len[b]).unwrap()).unwrap();
                let shortest = len.iter().copied().fold(f64::INFINITY, f64::min);
                if norm(tri_normal(&self.pos, tri)) > 1e-4 * len[k] * len[k] || shortest < 0.1 * len[k] {
                    continue;
                }
                let (a, b, r) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
                if self.feat.contains(&ek(a, b)) {
                    continue;
                }
                let e = adj.edges[&ek(a, b)];
                if e.n != 2 {
                    continue;
                }
                let n = if e.t[0] as usize == t { e.t[1] } else { e.t[0] } as usize;
                if touched[n] {
                    continue;
                }
                let d = third(self.tris[n], a, b);
                if d == r || adj.edges.contains_key(&ek(r, d)) || made.contains(&ek(r, d)) {
                    continue;
                }
                // The neighbour (b, a, d), split at r: both halves must
                // face the way it did.
                let Some(old) = normalize(tri_normal(&self.pos, self.tris[n])) else { continue };
                let (t1, t2) = ([b, r, d], [r, a, d]);
                let ok = [t1, t2].iter().all(|&x| normalize(tri_normal(&self.pos, x)).is_some_and(|m| dot(m, old) > 0.9));
                if !ok {
                    continue;
                }
                self.tris[n] = t1;
                self.tris[t] = t2;
                made.insert(ek(r, d));
                touched[t] = true;
                touched[n] = true;
                any = true;
            }
            if !any {
                return;
            }
        }
    }

    /// Can `u` be collapsed into `v`, and where does the merged vertex go?
    fn collapse_target(&self, adj: &Adj, u: u32, v: u32, ring_u: &[u32], ring_v: &[u32]) -> Option<[f64; 3]> {
        let (ku, kv) = (self.kind[u as usize], self.kind[v as usize]);
        match ku {
            Kind::Corner => return None,
            Kind::Feature if !self.feat.contains(&ek(u, v)) => return None,
            _ => {}
        }
        let e = adj.edges.get(&ek(u, v))?;
        if e.n > 2 {
            return None;
        }
        // Link condition: the common neighbours are exactly the vertices
        // opposite the edge.
        let mut opposite: Vec<u32> = e
            .t
            .iter()
            .filter(|&&t| t != NONE)
            .map(|&t| third(self.tris[t as usize], u, v))
            .collect();
        opposite.sort_unstable();
        let common: Vec<u32> = ring_u.iter().copied().filter(|x| ring_v.binary_search(x).is_ok()).collect();
        if common != opposite {
            return None;
        }
        if ring_u.len() + ring_v.len() < 7 {
            return None; // would leave a tetrahedron-like remnant
        }

        let target = if ku == Kind::Smooth && kv == Kind::Smooth {
            scale(add(self.pos[u as usize], self.pos[v as usize]), 0.5)
        } else {
            self.pos[v as usize]
        };
        for &x in ring_u.iter().chain(ring_v) {
            let hi = 4.0 / 3.0 * 0.5 * (self.size[x as usize] + self.size[v as usize]);
            if x != u && x != v && norm(sub(self.pos[x as usize], target)) > hi {
                return None;
            }
        }
        // No triangle may flip or degenerate.
        for &t in adj.tris_of(u).iter().chain(adj.tris_of(v)) {
            let tri = self.tris[t as usize];
            if tri.contains(&u) && tri.contains(&v) {
                continue;
            }
            let old = tri_normal(&self.pos, tri);
            let p = |k: u32| if k == u || k == v { target } else { self.pos[k as usize] };
            let new = cross(sub(p(tri[1]), p(tri[0])), sub(p(tri[2]), p(tri[0])));
            // A triangle that is flat already (or a sliver, whose normal is
            // noise) has no say: refusing on its account would keep every
            // defect next to it for good.
            if self.noisy && is_sliver(&self.pos, tri) {
                continue;
            }
            let Some(o) = normalize(old) else { continue };
            let Some(n) = normalize(new) else { return None };
            if dot(o, n) < 0.5 {
                return None;
            }
        }
        Some(target)
    }

    fn collapse_short(&mut self) {
        for _pass in 0..64 {
            let adj = Adj::build(self.pos.len(), &self.tris);
            let mut short: Vec<((u32, u32), f64)> = adj
                .edges
                .iter()
                .map(|(&k, _)| (k, self.rel(k.0, k.1)))
                .filter(|&(_, d)| d < 0.8)
                .collect();
            if short.is_empty() {
                return;
            }
            short.sort_by(|x, y| x.1.partial_cmp(&y.1).unwrap().then(x.0.cmp(&y.0)));
            let mut touched = vec![false; self.pos.len()];
            let mut dead = vec![false; self.tris.len()];
            let mut any = false;
            for ((a, b), _) in short {
                if touched[a as usize] || touched[b as usize] {
                    continue;
                }
                let ring_a = adj.ring(&self.tris, a);
                let ring_b = adj.ring(&self.tris, b);
                if ring_a.iter().chain(&ring_b).any(|&x| touched[x as usize]) {
                    continue;
                }
                let (u, v, target, ring_u) = if let Some(t) = self.collapse_target(&adj, a, b, &ring_a, &ring_b) {
                    (a, b, t, &ring_a)
                } else if let Some(t) = self.collapse_target(&adj, b, a, &ring_b, &ring_a) {
                    (b, a, t, &ring_b)
                } else {
                    continue;
                };
                for &t in adj.tris_of(u) {
                    let tri = &mut self.tris[t as usize];
                    if tri.contains(&v) {
                        dead[t as usize] = true;
                    } else {
                        for x in tri.iter_mut() {
                            if *x == u {
                                *x = v;
                            }
                        }
                    }
                }
                self.pos[v as usize] = target;
                self.size[v as usize] = self.size[v as usize].min(self.size[u as usize]);
                // Feature edges of u now end at v.
                for &x in ring_u {
                    if self.feat.remove(&ek(u, x)) && x != v {
                        self.feat.insert(ek(v, x));
                    }
                }
                for &x in ring_a.iter().chain(&ring_b) {
                    touched[x as usize] = true;
                }
                touched[a as usize] = true;
                touched[b as usize] = true;
                any = true;
            }
            let mut k = 0;
            self.tris.retain(|_| {
                k += 1;
                !dead[k - 1]
            });
            if !any {
                return;
            }
        }
    }

    fn flip_for_valence(&mut self) {
        for _pass in 0..8 {
            let adj = Adj::build(self.pos.len(), &self.tris);
            let valence: Vec<i32> = (0..self.pos.len() as u32).map(|v| adj.ring(&self.tris, v).len() as i32).collect();
            let target = |v: u32| if self.kind[v as usize] == Kind::Smooth { 6 } else { 4 };
            let mut touched = vec![false; self.pos.len()];
            let mut keys: Vec<(u32, u32)> = adj.edges.keys().copied().collect();
            keys.sort_unstable();
            let mut any = false;
            for (a, b) in keys {
                let e = adj.edges[&(a, b)];
                // Untouched endpoints guarantee both triangles are still
                // the ones in `adj`; check before looking inside them.
                if e.n != 2 || self.feat.contains(&(a, b)) || touched[a as usize] || touched[b as usize] {
                    continue;
                }
                let t0 = rotate_to_edge(self.tris[e.t[0] as usize], a, b);
                let t1 = rotate_to_edge(self.tris[e.t[1] as usize], a, b);
                let (p, q, c) = (t0[0], t0[1], t0[2]);
                let d = t1[2];
                if [p, q, c, d].iter().any(|&x| touched[x as usize]) || c == d {
                    continue;
                }
                if adj.edges.contains_key(&ek(c, d)) {
                    continue;
                }
                let dev = |v: u32, delta: i32| (valence[v as usize] + delta - target(v)).pow(2);
                let before = dev(p, 0) + dev(q, 0) + dev(c, 0) + dev(d, 0);
                let after = dev(p, -1) + dev(q, -1) + dev(c, 1) + dev(d, 1);
                if after >= before || valence[p as usize] <= 3 || valence[q as usize] <= 3 {
                    continue;
                }
                // t0 = p->q->c, t1 = q->p->d. New: p->d->c and d->q->c.
                let n0 = tri_normal(&self.pos, [p, q, c]);
                let n1 = tri_normal(&self.pos, [q, p, d]);
                let m0 = tri_normal(&self.pos, [p, d, c]);
                let m1 = tri_normal(&self.pos, [d, q, c]);
                let avg = normalize(add(n0, n1));
                let ok = match (avg, normalize(m0), normalize(m1)) {
                    (Some(avg), Some(m0), Some(m1)) => dot(avg, m0) > 0.8 && dot(avg, m1) > 0.8,
                    _ => false,
                };
                if !ok {
                    continue;
                }
                self.tris[e.t[0] as usize] = [p, d, c];
                self.tris[e.t[1] as usize] = [d, q, c];
                for x in [p, q, c, d] {
                    touched[x as usize] = true;
                }
                any = true;
            }
            if !any {
                return;
            }
        }
    }

    fn smooth_and_project(&mut self, bvh: &TriangleBvh, seg_bvh: &TriangleBvh) {
        let adj = Adj::build(self.pos.len(), &self.tris);
        let mut feat_nb: HashMap<u32, Vec<u32>> = HashMap::default();
        for &(a, b) in &self.feat {
            feat_nb.entry(a).or_default().push(b);
            feat_nb.entry(b).or_default().push(a);
        }
        // Gauss-Seidel: each vertex moves in place, and only if no triangle
        // around it flips or degenerates. Without the check a vertex next to
        // a fixed corner can be pushed past the opposite edge, folding a
        // triangle over its neighbours.
        for v in 0..self.pos.len() as u32 {
            let p = self.pos[v as usize];
            let target = match self.kind[v as usize] {
                Kind::Corner => continue,
                Kind::Feature => {
                    let Some(nb) = feat_nb.get(&v).filter(|nb| nb.len() == 2) else {
                        continue;
                    };
                    let mid = scale(add(self.pos[nb[0] as usize], self.pos[nb[1] as usize]), 0.5);
                    seg_bvh.closest_point(mid).map_or(mid, |h| h.point)
                }
                Kind::Smooth => {
                    let ring = adj.ring(&self.tris, v);
                    if ring.is_empty() {
                        continue;
                    }
                    let mut c = [0.0; 3];
                    for &x in &ring {
                        c = add(c, self.pos[x as usize]);
                    }
                    c = scale(c, 1.0 / ring.len() as f64);
                    let mut n = [0.0; 3];
                    for &t in adj.tris_of(v) {
                        n = add(n, tri_normal(&self.pos, self.tris[t as usize]));
                    }
                    let Some(n) = normalize(n) else { continue };
                    let d = sub(c, p);
                    let moved = add(p, sub(d, scale(n, dot(n, d))));
                    match bvh.closest_point(moved) {
                        Some(hit) => hit.point,
                        None => continue,
                    }
                }
            };
            // Slivers count as flat: their normal is noise.
            let before: Vec<Option<[f64; 3]>> = adj
                .tris_of(v)
                .iter()
                .map(|&t| if self.noisy && is_sliver(&self.pos, self.tris[t as usize]) { None } else { normalize(tri_normal(&self.pos, self.tris[t as usize])) })
                .collect();
            self.pos[v as usize] = target;
            let ok = adj.tris_of(v).iter().zip(&before).all(|(&t, b)| {
                match (normalize(tri_normal(&self.pos, self.tris[t as usize])), b) {
                    (Some(a), Some(b)) => dot(a, *b) > 0.5,
                    // Flat before: any move is allowed.
                    (_, None) => true,
                    _ => false,
                }
            });
            if !ok {
                self.pos[v as usize] = p;
            }
        }
    }

    /// Flat stretches made Delaunay by flips, before remeshing and after
    /// every round of splits. CAD exports triangulate a flat face as fans
    /// from its corners (the Ahmed tunnel floor: needles 4 m long and a
    /// millimetre wide); a refined size field cuts them into strips of
    /// slivers faster than the other steps mend them, and folds stay (the
    /// Ahmed body refined by 1.8: 3373 folds before). It also helps where
    /// nothing is refined: walls without layers come out without the
    /// slivers that the transition cells pay for (blob and cone: 50 and 52
    /// degrees max non-orthogonality instead of 78 and 71). Only the
    /// working triangles change: points are put back on the input as it
    /// was.
    fn flip_flat_to_delaunay(&mut self) -> usize {
        let angle = |p: [f64; 3], a: [f64; 3], b: [f64; 3]| {
            let (u, v) = (sub(a, p), sub(b, p));
            (dot(u, v) / (norm(u) * norm(v))).clamp(-1.0, 1.0).acos()
        };
        // Within a degree of flat: floors and box walls, and the flat
        // stretches of a body.
        let flat = 1.0f64.to_radians().cos();
        // Edge to its two triangles, kept up to date flip by flip.
        let mut at: HashMap<(u32, u32), [u32; 2]> = HashMap::with_capacity_and_hasher(self.tris.len() * 3 / 2, Default::default());
        let mut bad: HashSet<(u32, u32)> = HashSet::default();
        for (ti, t) in self.tris.iter().enumerate() {
            for k in 0..3 {
                let e = ek(t[k], t[(k + 1) % 3]);
                match at.get_mut(&e) {
                    None => {
                        at.insert(e, [ti as u32, NONE]);
                    }
                    Some(x) if x[1] == NONE => x[1] = ti as u32,
                    Some(_) => {
                        bad.insert(e);
                    }
                }
            }
        }
        let mut queue: Vec<(u32, u32)> = at.keys().copied().collect();
        queue.sort_unstable();
        let mut budget = 20 * queue.len() + 1000;
        let mut flips = 0;
        while let Some((a, b)) = queue.pop() {
            if budget == 0 {
                break;
            }
            budget -= 1;
            if bad.contains(&(a, b)) || self.feat.contains(&(a, b)) {
                continue;
            }
            let Some(&[i, j]) = at.get(&(a, b)) else { continue };
            if j == NONE {
                continue;
            }
            let (i, j) = (i as usize, j as usize);
            let t0 = rotate_to_edge(self.tris[i], a, b);
            let t1 = rotate_to_edge(self.tris[j], a, b);
            let (p, q, c) = (t0[0], t0[1], t0[2]);
            let d = t1[2];
            if t1[0] != q || t1[1] != p || c == d || at.contains_key(&ek(c, d)) {
                continue;
            }
            // Never at a corner (a trailing edge's end on a box wall, a box
            // corner): the triangles round it are left as they are.
            if [p, q, c, d].iter().any(|&x| self.kind[x as usize] == Kind::Corner) {
                continue;
            }
            let pos = |x: u32| self.pos[x as usize];
            let (Some(n0), Some(n1)) = (normalize(tri_normal(&self.pos, [p, q, c])), normalize(tri_normal(&self.pos, [q, p, d]))) else {
                continue;
            };
            if dot(n0, n1) < flat {
                continue;
            }
            // Delaunay in the plane: the angles facing the edge add up to
            // at most half a turn.
            if angle(pos(c), pos(p), pos(q)) + angle(pos(d), pos(p), pos(q)) <= std::f64::consts::PI + 1e-9 {
                continue;
            }
            let (m0, m1) = ([p, d, c], [d, q, c]);
            let ok = [m0, m1].iter().all(|&m| normalize(tri_normal(&self.pos, m)).is_some_and(|m| dot(m, n0) > 0.99));
            if !ok {
                continue;
            }
            self.tris[i] = m0;
            self.tris[j] = m1;
            at.remove(&(a, b));
            at.insert(ek(c, d), [i as u32, j as u32]);
            // p-d moves from j to i, q-c from i to j.
            for (e, from, to) in [(ek(p, d), j, i), (ek(q, c), i, j)] {
                if let Some(x) = at.get_mut(&e) {
                    for y in x.iter_mut() {
                        if *y == from as u32 {
                            *y = to as u32;
                        }
                    }
                }
            }
            queue.extend([ek(p, d), ek(d, q), ek(q, c), ek(c, p)]);
            flips += 1;
        }
        flips
    }

    /// Triangles facing against the input under them are folded over
    /// their neighbours (strong grading, from refinement, can push a
    /// vertex out of its own ring, and the checks of every step then keep
    /// the fold, since undoing it turns a normal round as well). A free
    /// vertex of such a triangle moves to the middle of its ring, put back
    /// on the surface, if every triangle round it then faces the right way.
    fn unfold(&mut self, bvh: &TriangleBvh) {
        let input_normal = |w: &Work, p: [f64; 3]| -> Option<[f64; 3]> {
            let hit = bvh.closest_point(p)?;
            let t = w.in_tris[hit.tri];
            normalize(tri_normal(&w.in_points, t))
        };
        let facing = |w: &Work, t: [u32; 3]| -> bool {
            let c = scale(add(add(w.pos[t[0] as usize], w.pos[t[1] as usize]), w.pos[t[2] as usize]), 1.0 / 3.0);
            match (normalize(tri_normal(&w.pos, t)), input_normal(w, c)) {
                (Some(n), Some(m)) => dot(n, m) > 0.5,
                _ => false,
            }
        };
        for _round in 0..10 {
            let adj = Adj::build(self.pos.len(), &self.tris);
            let wrong: Vec<usize> = (0..self.tris.len())
                .filter(|&t| !(self.noisy && is_sliver(&self.pos, self.tris[t])) && !facing(self, self.tris[t]))
                .collect();
            if wrong.is_empty() {
                return;
            }
            let mut moved = 0;
            for t in wrong {
                for v in self.tris[t] {
                    if self.kind[v as usize] != Kind::Smooth {
                        continue;
                    }
                    let ring = adj.ring(&self.tris, v);
                    if ring.is_empty() {
                        continue;
                    }
                    let mut c = [0.0; 3];
                    for &x in &ring {
                        c = add(c, self.pos[x as usize]);
                    }
                    c = scale(c, 1.0 / ring.len() as f64);
                    let Some(hit) = bvh.closest_point(c) else { continue };
                    let here = self.pos[v as usize];
                    self.pos[v as usize] = hit.point;
                    if adj.tris_of(v).iter().all(|&x| facing(self, self.tris[x as usize])) {
                        moved += 1;
                        break;
                    }
                    self.pos[v as usize] = here;
                }
            }
            if moved == 0 {
                return;
            }
        }
    }

    fn compact(&mut self) {
        let mut id = vec![NONE; self.pos.len()];
        let mut pos = Vec::new();
        let mut kind = Vec::new();
        let mut size = Vec::new();
        for t in &mut self.tris {
            for v in t.iter_mut() {
                if id[*v as usize] == NONE {
                    id[*v as usize] = pos.len() as u32;
                    pos.push(self.pos[*v as usize]);
                    kind.push(self.kind[*v as usize]);
                    size.push(self.size[*v as usize]);
                }
                *v = id[*v as usize];
            }
        }
        self.feat = self
            .feat
            .iter()
            .filter(|(a, b)| id[*a as usize] != NONE && id[*b as usize] != NONE)
            .map(|&(a, b)| ek(id[a as usize], id[b as usize]))
            .collect();
        self.pos = pos;
        self.kind = kind;
        self.size = size;
    }

    fn stats(&self, input: &TriSurface) -> RemeshStats {
        let adj = Adj::build(self.pos.len(), &self.tris);
        let mut min_a: f64 = 180.0;
        let mut max_a: f64 = 0.0;
        let mut below = 0usize;
        for t in &self.tris {
            let mut tri_min: f64 = 180.0;
            for k in 0..3 {
                let p = self.pos[t[k] as usize];
                let a = sub(self.pos[t[(k + 1) % 3] as usize], p);
                let b = sub(self.pos[t[(k + 2) % 3] as usize], p);
                let ang = (dot(a, b) / (norm(a) * norm(b))).clamp(-1.0, 1.0).acos().to_degrees();
                tri_min = tri_min.min(ang);
                max_a = max_a.max(ang);
            }
            min_a = min_a.min(tri_min);
            if tri_min < 30.0 {
                below += 1;
            }
        }
        let lens: Vec<f64> = adj.edges.keys().map(|&(a, b)| self.rel(a, b)).collect();
        let n_e = lens.len().max(1) as f64;
        let in_band = lens.iter().filter(|&&r| (0.8..=4.0 / 3.0).contains(&r)).count();
        let folds = adj
            .edges
            .values()
            .filter(|e| e.n == 2)
            .filter(|e| {
                match (normalize(tri_normal(&self.pos, self.tris[e.t[0] as usize])), normalize(tri_normal(&self.pos, self.tris[e.t[1] as usize]))) {
                    (Some(a), Some(b)) => dot(a, b) < -0.9,
                    _ => true,
                }
            })
            .count();
        let mut valence = vec![0usize; 13];
        for v in 0..self.pos.len() as u32 {
            valence[adj.ring(&self.tris, v).len().min(12)] += 1;
        }
        let result = TriSurface {
            points: self.pos.clone(),
            tris: self.tris.clone(),
        };
        let out_bvh = TriangleBvh::build(&result);
        let dev = input
            .points
            .iter()
            .filter_map(|&p| out_bvh.closest_point(p))
            .map(|h| h.dist2.sqrt())
            .fold(0.0, f64::max);
        RemeshStats {
            caps_removed: 0,
            points_merged: 0,
            jagged_dropped: 0,
            noisy_input: false,
            n_verts: self.pos.len(),
            n_tris: self.tris.len(),
            n_feature_edges: self.feat.len(),
            min_angle_deg: min_a,
            max_angle_deg: max_a,
            frac_below_30: below as f64 / self.tris.len().max(1) as f64,
            edge_ratio: [
                lens.iter().copied().fold(f64::INFINITY, f64::min),
                lens.iter().sum::<f64>() / n_e,
                lens.iter().copied().fold(0.0, f64::max),
            ],
            frac_in_band: in_band as f64 / n_e,
            valence,
            max_input_deviation: dev,
            folds,
            orient: crate::heal::OrientStats::default(),
        }
    }
}

/// Target edge length per input vertex: `CURVATURE_ANGLE` over the
/// curvature along each smooth edge (the turn of the vertex normals over
/// its length; triangle normals are too noisy on sliver-ridden STL
/// files), clamped to `[min_ratio, 1] * target`
/// and graded by `SIZE_GRADING`. Sharp edges are features and say nothing
/// about curvature.
/// Edges shorter than this fraction of the target do not count for the
/// curvature (`curvature_sizes`).
const MIN_CURVATURE_EDGE: f64 = 0.05;

fn curvature_sizes(s: &TriSurface, adj: &Adj, feat: &HashSet<(u32, u32)>, target: &[f64], floor: f64, noisy: bool) -> Vec<f64> {
    let mut size = target.to_vec();
    let curvature = target.iter().any(|&t| floor < t);
    let p = |v: u32| s.points[v as usize];
    // Vertex normals, weighted by angle; vertices on sharp edges have none
    // that means anything. On noisy input weighted by area instead and
    // averaged over the one-ring: by angle, a sliver, with an angle of
    // nearly 180 degrees at one corner, gave that vertex its own random
    // normal, and the surface looked tightly bent at every sliver (dense
    // patches of tiny triangles all over a smooth iso-surface).
    let mut on_feat = vec![false; s.points.len()];
    for &(a, b) in feat {
        on_feat[a as usize] = true;
        on_feat[b as usize] = true;
    }
    let mut vn = vec![[0.0; 3]; s.points.len()];
    for t in &s.tris {
        if noisy {
            let n = tri_normal(&s.points, *t);
            for k in 0..3 {
                vn[t[k] as usize] = add(vn[t[k] as usize], n);
            }
            continue;
        }
        let Some(n) = normalize(tri_normal(&s.points, *t)) else { continue };
        for k in 0..3 {
            let o = p(t[k]);
            let (Some(e1), Some(e2)) = (normalize(sub(p(t[(k + 1) % 3]), o)), normalize(sub(p(t[(k + 2) % 3]), o))) else {
                continue;
            };
            let ang = dot(e1, e2).clamp(-1.0, 1.0).acos();
            vn[t[k] as usize] = add(vn[t[k] as usize], scale(n, ang));
        }
    }
    if noisy {
        let mut sum = vn.clone();
        for (&(a, b), e) in &adj.edges {
            // Not from points on sharp edges: their normal mixes both
            // sides, and spread to the neighbours it made them look tightly
            // bent (2.5 million triangles on the ONERA wing instead of
            // 110,000).
            if e.n == 2 && !on_feat[a as usize] && !on_feat[b as usize] {
                sum[a as usize] = add(sum[a as usize], vn[b as usize]);
                sum[b as usize] = add(sum[b as usize], vn[a as usize]);
            }
        }
        vn = sum;
    }
    for (&(a, b), e) in &adj.edges {
        if e.n != 2 || on_feat[a as usize] || on_feat[b as usize] {
            continue;
        }
        let (Some(na), Some(nb)) = (normalize(vn[a as usize]), normalize(vn[b as usize])) else {
            continue;
        };
        let turn = dot(na, nb).clamp(-1.0, 1.0).acos();
        if turn < 1e-6 {
            continue;
        }
        // An edge far below the target length says nothing about the bend
        // at that scale: the curvature, turn over length, is the ratio of
        // two noisy small numbers (slivers of an iso-surface).
        if noisy && norm(sub(p(b), p(a))) < MIN_CURVATURE_EDGE * target[a as usize].min(target[b as usize]) {
            continue;
        }
        if !curvature {
            break;
        }
        let h = (CURVATURE_ANGLE * norm(sub(p(b), p(a))) / turn).max(floor);
        for v in [a, b] {
            size[v as usize] = size[v as usize].min(h);
        }
    }
    // Grade: Dijkstra from the small sizes outwards.
    let mut nb: Vec<Vec<u32>> = vec![Vec::new(); s.points.len()];
    for &(a, b) in adj.edges.keys() {
        nb[a as usize].push(b);
        nb[b as usize].push(a);
    }
    let mut heap: std::collections::BinaryHeap<(std::cmp::Reverse<u64>, u32)> =
        (0..s.points.len() as u32).map(|v| (std::cmp::Reverse(size[v as usize].to_bits()), v)).collect();
    while let Some((std::cmp::Reverse(bits), v)) = heap.pop() {
        if f64::from_bits(bits) > size[v as usize] {
            continue;
        }
        for &w in &nb[v as usize] {
            let h = size[v as usize] + SIZE_GRADING * norm(sub(p(w), p(v)));
            if h < size[w as usize] {
                size[w as usize] = h;
                heap.push((std::cmp::Reverse(h.to_bits()), w));
            }
        }
    }
    size
}

#[cfg(test)]
mod tests {
    use super::*;

    fn load(name: &str) -> TriSurface {
        let p = format!("{}/tests/reference/geometries/{name}.stl.gz", env!("CARGO_MANIFEST_DIR"));
        crate::stl::read_stl_gz_file(p).unwrap().0
    }

    /// Every edge in exactly two triangles, used once in each direction.
    fn assert_closed_manifold(s: &TriSurface) {
        let mut directed: HashMap<(u32, u32), u32> = HashMap::default();
        for t in &s.tris {
            for k in 0..3 {
                *directed.entry((t[k], t[(k + 1) % 3])).or_insert(0) += 1;
            }
        }
        for (&(a, b), &n) in &directed {
            assert_eq!(n, 1, "edge {a}->{b} used {n} times in one direction");
            assert_eq!(directed.get(&(b, a)), Some(&1), "edge {a}->{b} has no twin");
        }
    }

    fn euler(s: &TriSurface) -> i64 {
        let mut e = HashSet::default();
        for t in &s.tris {
            for k in 0..3 {
                e.insert(ek(t[k], t[(k + 1) % 3]));
            }
        }
        s.points.len() as i64 - e.len() as i64 + s.tris.len() as i64
    }

    #[test]
    fn weld_closes_the_sphere_soup() {
        let s = weld(&load("sphere"), 1e-9);
        assert_closed_manifold(&s);
        assert_eq!(euler(&s), 2);
    }

    #[test]
    fn sphere_remesh_is_isotropic_and_on_the_surface() {
        let input = load("sphere");
        let (out, st) = remesh(&input, &RemeshSettings::new(0.03));
        assert_closed_manifold(&out);
        assert_eq!(euler(&out), 2, "topology changed");
        assert_eq!(st.n_feature_edges, 0);
        assert_eq!(st.folds, 0);
        assert!(st.frac_in_band > 0.9, "{st}");
        assert!(st.min_angle_deg > 20.0, "{st}");
        assert!(st.frac_below_30 < 0.02, "{st}");
        // Faceted input: the result lies on the facets, so it can only
        // sit inside the input polyhedron's corners by a little.
        assert!(st.max_input_deviation < 0.01, "{st}");
        let bvh = TriangleBvh::build(&weld(&input, 1e-9));
        for p in &out.points {
            assert!(bvh.closest_point(*p).unwrap().dist2.sqrt() < 1e-9);
        }
    }

    #[test]
    fn cube_keeps_its_edges_and_corners() {
        // Unit cube as 12 triangles: every edge is sharp.
        let c = [
            [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0],
        ];
        let quads = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [0, 4, 7, 3], [1, 2, 6, 5]];
        let mut tris = Vec::new();
        for q in quads {
            tris.push([q[0], q[1], q[2]]);
            tris.push([q[0], q[2], q[3]]);
        }
        let cube = TriSurface { points: c.to_vec(), tris };
        let (out, st) = remesh(&cube, &RemeshSettings::new(0.1));
        assert_closed_manifold(&out);
        assert_eq!(euler(&out), 2);
        // All 8 corners survive exactly, and the shape is unchanged.
        for corner in c {
            assert!(out.points.iter().any(|p| norm(sub(*p, corner)) < 1e-12), "lost corner {corner:?}");
        }
        assert!(st.max_input_deviation < 1e-12, "{st}");
        // 12 edges of length 1, split to something between 0.08 and 0.13.
        assert!((12 * 8..=12 * 12).contains(&st.n_feature_edges), "{st}");
        assert!(st.frac_in_band > 0.85, "{st}");
    }

    #[test]
    fn cone_keeps_its_tip() {
        let input = load("cone");
        let (out, st) = remesh(&input, &RemeshSettings::new(0.05));
        assert_closed_manifold(&out);
        // Every input vertex, the apex included, is still on the result.
        assert!(st.max_input_deviation < 0.01, "{st}");
    }

    #[test]
    fn same_input_same_output() {
        // Every standard HashMap gets its own random seed, even within one
        // process, so this would fail if one crept back in.
        let input = load("cone");
        let (a, _) = remesh(&input, &RemeshSettings::new(0.05));
        let (b, _) = remesh(&input, &RemeshSettings::new(0.05));
        assert_eq!(a.points, b.points);
        assert_eq!(a.tris, b.tris);
    }

    #[test]
    fn parts_survive_remeshing() {
        // Cube with its top face as a second part: the border becomes a
        // feature, every output triangle keeps the right part.
        let c = [
            [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0],
        ];
        let quads = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [2, 3, 7, 6], [0, 4, 7, 3], [1, 2, 6, 5]];
        let mut tris = Vec::new();
        let mut parts = Vec::new();
        for (i, q) in quads.iter().enumerate() {
            tris.push([q[0], q[1], q[2]]);
            tris.push([q[0], q[2], q[3]]);
            parts.extend([(i == 1) as u32; 2]);
        }
        let (out, out_parts, _) = remesh_parts(&TriSurface { points: c.to_vec(), tris }, &parts, &RemeshSettings::new(0.1));
        for t in 0..out.num_tris() {
            let [a, b, cc] = out.triangle(t);
            let top = [a, b, cc].iter().all(|p| (p[2] - 1.0).abs() < 1e-9);
            assert_eq!(out_parts[t] == 1, top, "triangle {t}");
        }
    }

    #[test]
    fn noise_features_go_real_ones_stay() {
        let deg = 20f64.to_radians();
        let target = vec![1.0; 40];
        let none = HashSet::default();
        // A zigzag of four short edges turning by 90 degrees: noise.
        let mut pos: Vec<[f64; 3]> = vec![[0.0, 0.0, 0.0], [0.3, 0.0, 0.0], [0.3, 0.3, 0.0], [0.6, 0.3, 0.0], [0.6, 0.6, 0.0]];
        let mut feat: HashSet<(u32, u32)> = [(0, 1), (1, 2), (2, 3), (3, 4)].into_iter().collect();
        assert_eq!(drop_jagged_features(&pos, &mut feat, &none, &target, deg), 4);
        assert!(feat.is_empty());
        // A straight run of ten short edges with loose ends: a real edge
        // that fades out (as at the ONERA wing's root). Stays.
        pos = (0..11).map(|i| [0.3 * i as f64, 0.0, 0.0]).collect();
        feat = (0..10).map(|i| (i, i + 1)).collect();
        assert_eq!(drop_jagged_features(&pos, &mut feat, &none, &target, deg), 0);
        // A single isolated sharp edge (two slivers): noise.
        feat = [(0, 1)].into_iter().collect();
        assert_eq!(drop_jagged_features(&pos, &mut feat, &none, &target, deg), 1);
        // A cube corner: three short edges from a junction. Stays.
        pos = vec![[0.0; 3], [0.3, 0.0, 0.0], [0.0, 0.3, 0.0], [0.0, 0.0, 0.3]];
        feat = [(0, 1), (0, 2), (0, 3)].into_iter().collect();
        assert_eq!(drop_jagged_features(&pos, &mut feat, &none, &target, deg), 0);
        // Noise, but on a part border or open edge: stays.
        pos = vec![[0.0, 0.0, 0.0], [0.3, 0.0, 0.0]];
        feat = [(0, 1)].into_iter().collect();
        let border: HashSet<(u32, u32)> = [(0, 1)].into_iter().collect();
        assert_eq!(drop_jagged_features(&pos, &mut feat, &border, &target, deg), 0);
    }

    #[test]
    fn coincident_points_merge_back_into_the_tetrahedron() {
        // A tetrahedron with edge 0-1 split at a point 4 that sits on top
        // of point 0: an edge of zero length between 0 and 4.
        let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0]];
        let tris = vec![[0, 2, 1], [0, 3, 2], [1, 2, 3], [0, 1, 3]];
        let tet = TriSurface { points: points[..4].to_vec(), tris: tris.clone() };
        assert_closed_manifold(&tet);
        // Split 0-1 at 4 in both triangles that use it.
        let split = TriSurface { points, tris: vec![[0, 2, 4], [4, 2, 1], [0, 3, 2], [1, 2, 3], [0, 4, 3], [4, 1, 3]] };
        assert_closed_manifold(&split);
        let (out, parts, merged) = merge_coincident(&split, &[7; 6], 1e-9);
        assert_eq!(merged, 1);
        assert_eq!(out.points.len(), 4);
        assert_eq!(out.tris.len(), 4);
        assert_eq!(parts, vec![7; 4]);
        assert_closed_manifold(&out);
        assert_eq!(euler(&out), 2);
        // Nothing to merge: unchanged.
        let (same, _, none) = merge_coincident(&tet, &[0; 4], 1e-9);
        assert_eq!(none, 0);
        assert_eq!(same.tris, tet.tris);
    }

    #[test]
    fn steep_size_source_on_coarse_flat_wall_produces_no_folds() {
        // Two giant triangles representing a 20m x 8m tunnel floor with a 32x
        // finer adaptive refinement source in the middle: previously created
        // needle-triangle fans with thousands of folds.
        let plate = TriSurface {
            points: vec![
                [-5.0, -4.0, 0.0],
                [15.0, -4.0, 0.0],
                [15.0, 4.0, 0.0],
                [-5.0, 4.0, 0.0],
            ],
            tris: vec![[0, 1, 2], [0, 2, 3]],
        };
        let mut settings = RemeshSettings::new(1.0);
        settings.size_sources = vec![([2.0, 0.0, 0.0], 0.03), ([3.0, 0.2, 0.0], 0.03)];
        let (_, stats) = remesh(&plate, &settings);
        assert_eq!(stats.folds, 0, "expected 0 folds under steep size source, got {}", stats.folds);
        assert!(stats.min_angle_deg > 10.0, "min angle too sharp: {:.2} deg", stats.min_angle_deg);
    }

}
