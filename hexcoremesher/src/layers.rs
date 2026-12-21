//! Prism layers grown from the wall triangles.
//!
//! Robustness first; when in doubt this follows engrid and SALOME's viscous
//! layers. Per wall vertex:
//!
//! 1. **Most normal normal** (Aubry & Löhner 2008): the direction that
//!    maximises the smallest dot product with the adjacent face normals,
//!    i.e. the centre of the smallest spherical cap holding them. Unlike an
//!    average it is visible from every adjacent face whenever such a
//!    direction exists. Its worst dot product is the vertex's *visibility*.
//! 2. **Constrained smoothing**: a few Laplacian passes over the normal
//!    field to straighten the columns in concave regions. A smoothed normal
//!    is only accepted if every adjacent face still sees it at no less than
//!    `SMOOTH_KEEP` of the vertex's own visibility.
//! 3. **Thickness correction**: extruding a distance `H` along `n` puts the
//!    point `H (n . n_f)` above face `f`; dividing the step by the smallest
//!    such dot product keeps the layer at least `H` thick everywhere, capped
//!    at `MAX_STRETCH` so sharp edges do not shoot out.
//!
//! 4. **Local compression** (as in SALOME: thinner, not fewer layers):
//!    a thickness factor per vertex, limited where a ray along the normal
//!    meets the wall again (the stack may fill `PROXIMITY_FILL` of that
//!    distance), changing by at most `MAX_SIGMA_STEP` between neighbours,
//!    and lowered at the vertices of every invalid prism until all are
//!    valid.
//!
//! Validity: every prism must have six positive corner tetrahedra (the
//! check that catches both inversion and twisting).

use crate::geom::{add, cross, dot, norm, normalize, scale, sub};
use crate::polymesh::{Builder, PatchKind, PolyMesh};
use crate::stl::TriSurface;

/// Adjacent faces must see a normal at least this well (cos of ~87 deg).
const MIN_VISIBILITY: f64 = 0.05;
const SMOOTH_ITERATIONS: usize = 10;
const SMOOTH_KEEP: f64 = 0.9;
/// Concave sharp edges: wall edges whose faces meet at more than this
/// angle with the fluid on the inside of the bend.
const CONCAVE_ANGLE_DEG: f64 = 30.0;
/// How far around them (in stack heights) normals may lean further.
const CONCAVE_ZONE_STACKS: f64 = 1.5;
const CONCAVE_MIN_VISIBILITY: f64 = 0.6;
const MAX_STRETCH: f64 = 2.0;
/// A layer stack may fill at most this fraction of the free distance in
/// front of the wall (two walls facing each other share the gap).
const PROXIMITY_FILL: f64 = 0.45;
/// Largest change of the thickness factor between neighbouring vertices.
const MAX_SIGMA_STEP: f64 = 0.15;
/// How far compression may go. Very low only where the geometry forces it,
/// e.g. a sharp trailing edge standing on a wall, where the layers in effect
/// end.
const MIN_SIGMA: f64 = 0.005;
const COMPRESSION_ROUNDS: usize = 30;
/// Taubin smoothing of the layer top (`LayerOffset::Smooth`).
const TAUBIN_ITERATIONS: usize = 10;
const TAUBIN_LAMBDA: f64 = 0.5;
const TAUBIN_MU: f64 = -0.53;
/// How many rings of unlayered vertices around sliding columns may move,
/// and how many smoothing sweeps they get.
const SHRINK_RINGS: usize = 8;
/// See `flat_tops`.
const FLAT_TOP_DEG: f64 = 5.0;
const SHRINK_ITERATIONS: usize = 40;
/// The rubber-sheet push fades out over this many column lengths.
const SHRINK_FADE: f64 = 3.0;

/// Prisms (layer, wall triangle) with a non-positive corner tetrahedron.
/// Optionally tracks the smallest corner volume over the ideal one.
fn prism_check(
    wall: &TriSurface,
    layered: &[bool],
    fan_tri: &[bool],
    points: &[[f64; 3]],
    heights: &[f64],
    sigma: &[f64],
    mut min_ratio: Option<&mut f64>,
) -> Vec<(usize, usize)> {
    let nv = wall.points.len();
    let mut bad = Vec::new();
    for k in 0..heights.len() - 1 {
        let dh = heights[k + 1] - heights[k];
        for (t, tri) in wall.tris.iter().enumerate() {
            if !layered[t] {
                continue;
            }
            let lo = |i: usize| points[k * nv + tri[i] as usize];
            let hi = |i: usize| points[(k + 1) * nv + tri[i] as usize];
            let corners = [
                tet6(lo(0), lo(1), lo(2), hi(0)),
                tet6(lo(1), lo(2), lo(0), hi(1)),
                tet6(lo(2), lo(0), lo(1), hi(2)),
                tet6(hi(0), hi(2), hi(1), lo(0)),
                tet6(hi(1), hi(0), hi(2), lo(1)),
                tet6(hi(2), hi(1), hi(0), lo(2)),
            ];
            // A fan prism stands on an edge of the wall, not a triangle:
            // in its first layer only the corners at the top count.
            let first = if k == 0 && fan_tri[t] { 3 } else { 0 };
            let worst = corners[first..].iter().copied().fold(f64::INFINITY, f64::min);
            if worst <= 0.0 {
                bad.push((k, t));
            }
            if let Some(r) = min_ratio.as_deref_mut() {
                let base = norm(cross(sub(lo(1), lo(0)), sub(lo(2), lo(0))));
                let s = tri.iter().map(|&v| sigma[v as usize]).fold(1.0, f64::min);
                let ideal = base * dh * s;
                if ideal > 0.0 {
                    *r = r.min(worst / ideal);
                }
            }
        }
    }
    bad
}

/// Wall vertices of layer-top triangles that cross another part of the
/// layer top: two bodies, or two sides of one, whose stacks grow into each
/// other at an angle the ray along the normal does not see. The gap fill
/// cannot mesh a boundary that crosses itself. Triangles sharing a vertex
/// are not tested against each other (their prisms are checked already).
/// Smallest angle of a triangle, in degrees.
fn min_angle_deg(p: [[f64; 3]; 3]) -> f64 {
    (0..3)
        .map(|k| {
            let (u, v) = (sub(p[(k + 1) % 3], p[k]), sub(p[(k + 2) % 3], p[k]));
            (dot(u, v) / (norm(u) * norm(v)).max(1e-300)).clamp(-1.0, 1.0).acos().to_degrees()
        })
        .fold(180.0, f64::min)
}

/// Layer-top triangles that came out nearly flat over a good wall triangle:
/// smallest angle under `FLAT_TOP_DEG` above one of at least three times
/// that, or under a quarter of its area. Where columns lean into a concave
/// corner (a stilt under a body) the top of the column at the corner is
/// pushed across towards the opposite edge; a gap tet on such a top is flat
/// whatever fills the gap, and the transition cells round it lean flat.
/// Their vertices, for the columns to be shortened.
fn flat_tops(wall: &TriSurface, layered: &[bool], fan_tri: &[bool], top: &[[f64; 3]]) -> Vec<u32> {
    let area = |p: [[f64; 3]; 3]| 0.5 * norm(cross(sub(p[1], p[0]), sub(p[2], p[0])));
    let mut out = Vec::new();
    for (t, tri) in wall.tris.iter().enumerate() {
        if !layered[t] || fan_tri[t] {
            continue;
        }
        let lo = tri.map(|v| wall.points[v as usize]);
        let hi = tri.map(|v| top[v as usize]);
        if (min_angle_deg(hi) < FLAT_TOP_DEG && min_angle_deg(lo) >= 3.0 * FLAT_TOP_DEG) || area(hi) < 0.25 * area(lo) {
            out.extend(tri);
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

fn top_crossings(wall: &TriSurface, layered: &[bool], top: &[[f64; 3]]) -> Vec<u32> {
    let ids: Vec<usize> = (0..wall.tris.len()).filter(|&t| layered[t]).collect();
    if ids.is_empty() {
        return Vec::new();
    }
    let surface = TriSurface { points: top.to_vec(), tris: ids.iter().map(|&t| wall.tris[t]).collect() };
    let bvh = crate::bvh::TriangleBvh::build(&surface);
    let crosses = |p: [f64; 3], q: [f64; 3], t: [u32; 3]| {
        let [a, b, c] = t.map(|v| top[v as usize]);
        crate::geom::ray_triangle_hit(p, sub(q, p), a, b, c).is_some_and(|x| x < 1.0)
    };
    let mut hit = vec![false; wall.points.len()];
    let mut near = Vec::new();
    for (i, &t) in surface.tris.iter().enumerate() {
        let [a, b, c] = t.map(|v| top[v as usize]);
        let bb = crate::geom::triangle_aabb(a, b, c);
        bvh.triangles_in(&bb, &mut near);
        for &j in &near {
            if j <= i {
                continue;
            }
            let u = surface.tris[j];
            if t.iter().any(|v| u.contains(v)) {
                continue;
            }
            let [d, e, f] = u.map(|v| top[v as usize]);
            let cut = [(a, b), (b, c), (c, a)].iter().any(|&(p, q)| crosses(p, q, u))
                || [(d, e), (e, f), (f, d)].iter().any(|&(p, q)| crosses(p, q, t));
            if cut {
                for v in t.iter().chain(&u) {
                    hit[*v as usize] = true;
                }
            }
        }
    }
    (0..wall.points.len() as u32).filter(|&v| hit[v as usize]).collect()
}

/// How each column's length is chosen, after SALOME's viscous layers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LayerOffset {
    /// The stack is the full height above every adjacent face: the column
    /// is stretched by 1 / visibility where the wall bends (up to
    /// `MAX_STRETCH`). Even layers, long columns at edges and corners.
    Face,
    /// The column is the stack height long, whatever the bend: the layers
    /// get a little thinner over edges and corners, and the columns there
    /// stay short.
    Node,
    /// `Face`, with the top of the layers smoothed (Taubin) near concave
    /// edges: the columns there spread apart instead of crowding into the
    /// corner.
    Smooth,
    /// `Face`, but where a prism is invalid or the top crosses itself, the
    /// column first falls back to `Node` before the stack gets thinner.
    Auto,
}

impl std::str::FromStr for LayerOffset {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "face" => Ok(LayerOffset::Face),
            "node" => Ok(LayerOffset::Node),
            "smooth" => Ok(LayerOffset::Smooth),
            "auto" => Ok(LayerOffset::Auto),
            _ => Err(format!("layer offset {s}: one of face, node, smooth, auto")),
        }
    }
}

#[derive(Clone, Debug)]
pub struct LayerSpec {
    pub first_height: f64,
    pub layers: u32,
    pub growth: f64,
    pub offset: LayerOffset,
}

impl LayerSpec {
    pub fn from_settings(s: &crate::settings::MeshSettings) -> Self {
        LayerSpec {
            first_height: s.first_layer_height,
            layers: s.layers,
            growth: s.growth,
            offset: s.advanced.layer_offset,
        }
    }

    /// Cumulative heights, `layers + 1` entries starting at 0.
    pub fn heights(&self) -> Vec<f64> {
        let mut h = vec![0.0];
        let mut step = self.first_height;
        for _ in 0..self.layers {
            h.push(h.last().unwrap() + step);
            step *= self.growth;
        }
        h
    }
}

/// The grown layers: `points[k * nv + v]` is wall vertex `v` lifted to
/// height level `k`.
pub struct Layers {
    /// The wall the layers grew from. Vertices of unlayered parts may have
    /// been moved along their surface to make room (shrinking).
    pub wall: TriSurface,
    /// Per wall triangle: does it carry layers?
    pub layered: Vec<bool>,
    /// Per wall vertex: does it have a column? Vertices on the border
    /// between layered and unlayered parts do, and slide along the latter.
    pub column: Vec<bool>,
    pub n_layers: usize,
    /// Where vertices and triangles came from: convex sharp edges are
    /// opened into fans (see `fan`), with copies of their vertices and
    /// zero-area triangles between them.
    pub origin_vertex: Vec<u32>,
    pub origin_tri: Vec<u32>,
    pub fan_tri: Vec<bool>,
    /// Other half of a strip quad, or `u32::MAX` (see `fan::Split`).
    pub partner: Vec<u32>,
    /// Unit normal per triangle; for the zero-area ones that of the
    /// triangle they stand in for.
    pub tri_normal: Vec<[f64; 3]>,
    pub normals: Vec<[f64; 3]>,
    /// Step multiplier from the thickness correction, per wall vertex
    /// (compression included).
    pub stretch: Vec<f64>,
    pub points: Vec<[f64; 3]>,
}

#[derive(Clone, Debug, Default)]
pub struct LayerReport {
    /// Worst visibility over all wall vertices (1 = flat, 0 = edge-on).
    pub min_visibility: f64,
    /// Vertices with no direction every adjacent face can see.
    pub n_invisible: usize,
    pub max_stretch: f64,
    /// Smoothing steps rejected by the visibility constraint.
    pub smoothing_rejected: usize,
    /// Vertices close to a concave sharp edge, where normals may lean more.
    pub n_concave_zone: usize,
    /// Columns on the border to an unlayered part, sliding along it.
    pub n_sliding: usize,
    /// Extra columns fanning round convex sharp edges.
    pub n_fan_columns: usize,
    /// Sharp edges ending on a layered wall (see `fan::Split::junctions`).
    pub n_junctions: usize,
    /// Unlayered triangles still folded after making room for the layers.
    /// Must be zero.
    pub shrink_folds: usize,
    /// Unlayered vertices `relax_folded` moved.
    pub shrink_relaxed: usize,
    pub n_prisms: usize,
    /// Prisms with a non-positive corner tetrahedron.
    pub n_bad_prisms: usize,
    /// Wall vertices whose layer top still crosses another part of it.
    pub n_top_crossings: usize,
    /// Vertices of layer-top triangles still nearly flat over a good wall
    /// triangle (`flat_tops`).
    pub n_flat_tops: usize,
    /// Columns that fell back from face to node offset (`LayerOffset::Auto`).
    pub n_node_fallback: usize,
    /// Smallest corner tetrahedron volume over the ideal for its prism.
    pub min_corner_ratio: f64,
    /// (layer, wall triangle centroid) of the first few bad prisms.
    pub bad_at: Vec<(usize, [f64; 3])>,
    /// Vertices whose stack was limited by the wall ahead of them.
    pub n_proximity_limited: usize,
    /// Vertices with a reduced stack, the smallest factor, and how many
    /// rounds of the validity loop it took.
    pub n_compressed: usize,
    pub min_sigma: f64,
    pub compression_rounds: usize,
}

impl std::fmt::Display for LayerReport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(
            f,
            "normals: min visibility {:.3}, {} invisible, max stretch {:.3}, {} smoothing steps rejected, {} vertices near concave edges",
            self.min_visibility, self.n_invisible, self.max_stretch, self.smoothing_rejected, self.n_concave_zone
        )?;
        if self.n_fan_columns > 0 {
            write!(f, "fan columns round convex sharp edges: {}", self.n_fan_columns)?;
            if self.n_junctions > 0 {
                write!(f, ", {} edges ending on a layered wall opened at their foot", self.n_junctions)?;
            }
            writeln!(f)?;
        }
        if self.n_sliding > 0 {
            write!(f, "sliding columns: {}", self.n_sliding)?;
            if self.shrink_relaxed > 0 {
                write!(f, ", {} unlayered vertices laid out afresh where they folded", self.shrink_relaxed)?;
            }
            writeln!(f, ", unlayered triangles still folded: {}", self.shrink_folds)?;
        }
        writeln!(
            f,
            "compression: {} vertices (min factor {:.3}, {} by proximity, {} rounds)",
            self.n_compressed, self.min_sigma, self.n_proximity_limited, self.compression_rounds
        )?;
        write!(
            f,
            "prisms: {} ({} bad), min corner ratio {:.3}",
            self.n_prisms, self.n_bad_prisms, self.min_corner_ratio
        )?;
        for (k, c) in &self.bad_at {
            write!(f, "\n  bad prism in layer {k} at [{:.4}, {:.4}, {:.4}]", c[0], c[1], c[2])?;
        }
        Ok(())
    }
}

/// Centre of the smallest cap holding the unit vectors `ns`
/// (Bădoiu–Clarkson iteration on the enclosing ball, projected back to
/// the sphere). Good to well under a degree after a hundred steps.
pub fn most_normal(ns: &[[f64; 3]]) -> Option<[f64; 3]> {
    let mut c = [0.0; 3];
    for n in ns {
        c = add(c, *n);
    }
    let mut c = scale(c, 1.0 / ns.len() as f64);
    for it in 1..=200 {
        let far = ns
            .iter()
            .min_by(|a, b| dot(**a, c).partial_cmp(&dot(**b, c)).unwrap())?;
        c = add(c, scale(sub(*far, c), 1.0 / (it as f64 + 1.0)));
    }
    normalize(c)
}

fn visibility(n: [f64; 3], faces: &[[f64; 3]]) -> f64 {
    faces.iter().map(|f| dot(n, *f)).fold(f64::INFINITY, f64::min)
}

/// Lays out afresh the pieces of the unlayered parts that `shrink` left
/// folded (at level `n` of `points`, all levels moved alike): a piece is
/// the movable vertices at most `rings` rings from one of a folded
/// triangle, connected, and each of them goes to the mean of its
/// neighbours, all at once (a linear solve); the columns and every vertex
/// outside the piece are held. On a flat part whose held vertices round a
/// piece make a convex outline that is Tutte's embedding, which has no
/// folds; elsewhere it is still the smoothest layout there is. Marks the
/// vertices it moved in `touched`.
#[allow(clippy::too_many_arguments)]
fn relax_folded(
    wall: &TriSurface,
    unl: &[usize],
    vt: &[Vec<usize>],
    movable: &[usize],
    bvh: &crate::bvh::TriangleBvh,
    ref_n: &[[f64; 3]],
    points: &mut [[f64; 3]],
    n: usize,
    rings: usize,
    touched: &mut [bool],
) {
    let nv = wall.points.len();
    let top = |points: &[[f64; 3]], v: usize| points[n * nv + v];
    let mut is_movable = vec![false; nv];
    for &v in movable {
        is_movable[v] = true;
    }
    let neighbours = |v: usize| -> Vec<usize> {
        let mut s: Vec<usize> =
            vt[v].iter().flat_map(|&i| wall.tris[unl[i]]).map(|x| x as usize).filter(|&x| x != v).collect();
        s.sort_unstable();
        s.dedup();
        s
    };
    let mut seeds = Vec::new();
    for (i, &t) in unl.iter().enumerate() {
        let tri = wall.tris[t];
        let p = tri.map(|x| top(points, x as usize));
        if dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), ref_n[i]) <= 0.0 {
            seeds.extend(tri.iter().map(|&x| x as usize).filter(|&x| is_movable[x]));
        }
    }
    // Only the movable vertices near the folds take part.
    let mut ring = vec![usize::MAX; nv];
    let mut frontier = seeds.clone();
    for &v in &frontier {
        ring[v] = 0;
    }
    let mut r = 0;
    while !frontier.is_empty() && r < rings {
        r += 1;
        let mut next = Vec::new();
        for v in frontier {
            for w in neighbours(v) {
                if is_movable[w] && ring[w] == usize::MAX {
                    ring[w] = r;
                    next.push(w);
                }
            }
        }
        frontier = next;
    }
    for v in 0..nv {
        is_movable[v] &= ring[v] != usize::MAX;
    }
    let mut piece_of = vec![usize::MAX; nv];
    let mut pieces: Vec<Vec<usize>> = Vec::new();
    for s in seeds {
        if piece_of[s] != usize::MAX {
            continue;
        }
        let id = pieces.len();
        piece_of[s] = id;
        let mut list = vec![s];
        let mut k = 0;
        while k < list.len() {
            let v = list[k];
            k += 1;
            for w in neighbours(v) {
                if is_movable[w] && piece_of[w] == usize::MAX {
                    piece_of[w] = id;
                    list.push(w);
                }
            }
        }
        pieces.push(list);
    }
    for list in &pieces {
        let m = list.len();
        let index: crate::HashMap<usize, usize> = list.iter().enumerate().map(|(i, &v)| (v, i)).collect();
        // deg_i x_i - (sum of the neighbours in the piece) = (sum of the
        // held ones): symmetric and positive definite, as every piece
        // touches a column.
        let mut deg = vec![0.0; m];
        let mut inner: Vec<Vec<usize>> = vec![Vec::new(); m];
        let mut rhs = vec![[0.0; 3]; m];
        for (i, &v) in list.iter().enumerate() {
            for w in neighbours(v) {
                deg[i] += 1.0;
                match index.get(&w) {
                    Some(&j) => inner[i].push(j),
                    None => rhs[i] = add(rhs[i], top(points, w)),
                }
            }
        }
        let apply = |x: &[f64], out: &mut [f64]| {
            for i in 0..m {
                out[i] = deg[i] * x[i] - inner[i].iter().map(|&j| x[j]).sum::<f64>();
            }
        };
        let mut x: Vec<[f64; 3]> = list.iter().map(|&v| top(points, v)).collect();
        for c in 0..3 {
            // Conjugate gradients, from where the vertices are now.
            let b: Vec<f64> = rhs.iter().map(|p| p[c]).collect();
            let mut xc: Vec<f64> = x.iter().map(|p| p[c]).collect();
            let mut ax = vec![0.0; m];
            apply(&xc, &mut ax);
            let mut r: Vec<f64> = (0..m).map(|i| b[i] - ax[i]).collect();
            let mut d = r.clone();
            let mut rr: f64 = r.iter().map(|v| v * v).sum();
            let bb = b.iter().map(|v| v * v).sum::<f64>().max(1e-300);
            let mut ad = vec![0.0; m];
            for _ in 0..(10 * m).clamp(100, 20_000) {
                if rr <= 1e-24 * bb {
                    break;
                }
                apply(&d, &mut ad);
                let alpha = rr / d.iter().zip(&ad).map(|(a, b)| a * b).sum::<f64>();
                for i in 0..m {
                    xc[i] += alpha * d[i];
                    r[i] -= alpha * ad[i];
                }
                let rr_new: f64 = r.iter().map(|v| v * v).sum();
                let beta = rr_new / rr;
                rr = rr_new;
                for i in 0..m {
                    d[i] = r[i] + beta * d[i];
                }
            }
            for i in 0..m {
                x[i][c] = xc[i];
            }
        }
        for (i, &v) in list.iter().enumerate() {
            let at = bvh.closest_point(x[i]).map_or(x[i], |h| h.point);
            for lvl in 0..=n {
                points[lvl * nv + v] = at;
            }
            touched[v] = true;
        }
    }
}

/// Make room for sliding columns on the unlayered parts.
///
/// An unlayered triangle at a sliding column now starts at the top of that
/// column, so it uses the level-`n` points throughout (for vertices without
/// a column those are the wall points). Next to the columns some of those
/// triangles are squashed or folded. The unlayered vertices nearby are
/// first pushed along like a rubber sheet (the displacement of the nearest
/// column, fading out), then smoothed along their surface, Gauss-Seidel,
/// moving only where that improves the worst triangle around them. This is
/// what SALOME calls shrinking the neighbouring mesh. Vertices on sharp
/// edges of the unlayered parts (a box edge) stay put. Where folds are
/// left after untangling, the vertices round them are laid out afresh
/// (`relax_folded`) and untangled again. Returns the number of unlayered
/// triangles still folded, and how many vertices were laid out afresh.
fn shrink(
    wall: &mut TriSurface,
    layered: &[bool],
    tri_normal: &[[f64; 3]],
    column: &[bool],
    points: &mut [[f64; 3]],
    n: usize,
) -> (usize, usize) {
    let nv = wall.points.len();
    let top = |points: &[[f64; 3]], v: usize| points[n * nv + v];
    let unl: Vec<usize> = (0..wall.num_tris()).filter(|&t| !layered[t]).collect();
    if unl.is_empty() {
        return (0, 0);
    }
    let ref_n: Vec<[f64; 3]> = unl.iter().map(|&t| tri_normal[t]).collect();
    let surf = TriSurface { points: wall.points.clone(), tris: unl.iter().map(|&t| wall.tris[t]).collect() };
    let bvh = crate::bvh::TriangleBvh::build(&surf);

    // Movable: unlayered vertices without a column, not on a sharp edge of
    // the unlayered parts, within a few rings of a column.
    let mut vt: Vec<Vec<usize>> = vec![Vec::new(); nv];
    for (i, &t) in unl.iter().enumerate() {
        for &v in &wall.tris[t] {
            vt[v as usize].push(i);
        }
    }
    let mut edge_n: crate::HashMap<(u32, u32), Vec<usize>> = crate::HashMap::default();
    for (i, &t) in unl.iter().enumerate() {
        let tri = wall.tris[t];
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            edge_n.entry((a.min(b), a.max(b))).or_default().push(i);
        }
    }
    let mut pinned = vec![false; nv];
    for (&(a, b), list) in &edge_n {
        let sharp = list.len() != 2 || dot(ref_n[list[0]], ref_n[list[1]]) < 0.9;
        if sharp {
            pinned[a as usize] = true;
            pinned[b as usize] = true;
        }
    }
    // At least SHRINK_RINGS rings, and as far as the rubber-sheet push
    // below reaches, however small the triangles there are.
    let reach_all = (0..nv)
        .filter(|&v| column[v] && !vt[v].is_empty())
        .map(|v| SHRINK_FADE * norm(sub(top(points, v), wall.points[v])))
        .fold(0.0, f64::max);
    let mut ring = vec![usize::MAX; nv];
    let mut src = vec![usize::MAX; nv];
    let mut frontier: Vec<usize> = (0..nv).filter(|&v| column[v] && !vt[v].is_empty()).collect();
    for &v in &frontier {
        ring[v] = 0;
        src[v] = v;
    }
    let mut r = 0;
    while !frontier.is_empty() {
        r += 1;
        let mut next = Vec::new();
        for &v in &frontier {
            for &i in &vt[v] {
                for &w in &wall.tris[unl[i]] {
                    let w = w as usize;
                    if ring[w] != usize::MAX {
                        continue;
                    }
                    if r > SHRINK_RINGS && norm(sub(wall.points[w], wall.points[src[v]])) > reach_all {
                        continue;
                    }
                    ring[w] = r;
                    src[w] = src[v];
                    next.push(w);
                }
            }
        }
        frontier = next;
    }
    let movable: Vec<usize> = (0..nv)
        .filter(|&v| !column[v] && !pinned[v] && ring[v] != usize::MAX && ring[v] > 0)
        .collect();

    // Quality of the unlayered triangles around v: smallest signed area
    // along the original normal, over the squared longest edge.
    let quality = |points: &[[f64; 3]], v: usize| -> f64 {
        vt[v]
            .iter()
            .map(|&i| {
                let tri = wall.tris[unl[i]];
                let p = [top(points, tri[0] as usize), top(points, tri[1] as usize), top(points, tri[2] as usize)];
                let a = dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), ref_n[i]);
                let l2 = (0..3).map(|k| dot(sub(p[(k + 1) % 3], p[k]), sub(p[(k + 1) % 3], p[k]))).fold(0.0, f64::max);
                a / l2.max(1e-300)
            })
            .fold(f64::INFINITY, f64::min)
    };
    // First move the nearby unlayered vertices like a rubber sheet: each
    // takes the displacement of the nearest sliding column, fading out over
    // a few column lengths, then goes back onto its surface. That clears
    // most folds at once; smoothing only has to tidy up.
    let slides: Vec<(usize, [f64; 3])> = (0..nv)
        .filter(|&v| column[v] && !vt[v].is_empty())
        .map(|v| (v, sub(top(points, v), wall.points[v])))
        .collect();
    for &v in &movable {
        let p = wall.points[v];
        // Nearest column; where several stand on one point (a fan round a
        // sharp edge), the one leaning most towards v.
        let key = |&(j, d): &(usize, [f64; 3])| {
            let r = sub(p, wall.points[j]);
            (norm(r), -dot(r, d) / norm(d).max(1e-300))
        };
        let Some(&(j, d)) = slides.iter().min_by(|a, b| {
            let (ka, kb) = (key(a), key(b));
            if (ka.0 - kb.0).abs() <= 1e-12 * (ka.0 + kb.0) {
                ka.1.partial_cmp(&kb.1).unwrap()
            } else {
                ka.0.partial_cmp(&kb.0).unwrap()
            }
        }) else {
            continue;
        };
        // Full push within one column length, so a vertex right behind a
        // column keeps its offset and is not overtaken; fading beyond.
        let len = norm(d);
        let reach = SHRINK_FADE * len;
        let dist = norm(sub(wall.points[j], p));
        if dist >= reach {
            continue;
        }
        let w = if dist <= len { 1.0 } else { (1.0 - (dist - len) / (reach - len)).powi(2) };
        if let Some(hit) = bvh.closest_point(add(p, scale(d, w))) {
            for lvl in 0..=n {
                points[lvl * nv + v] = hit.point;
            }
        }
    }
    for _ in 0..SHRINK_ITERATIONS {
        for &v in &movable {
            let mut c = [0.0; 3];
            let mut k = 0.0;
            for &i in &vt[v] {
                for &w in &wall.tris[unl[i]] {
                    if w as usize != v {
                        c = add(c, top(points, w as usize));
                        k += 1.0;
                    }
                }
            }
            let Some(hit) = bvh.closest_point(scale(c, 1.0 / k)) else { continue };
            let old = top(points, v);
            let q_old = quality(points, v);
            for lvl in 0..=n {
                points[lvl * nv + v] = hit.point;
            }
            if quality(points, v) <= q_old {
                for lvl in 0..=n {
                    points[lvl * nv + v] = old;
                }
            }
        }
    }
    // Untangle what smoothing could not: a vertex of a folded triangle
    // tries positions on a few circles around it (in the plane of its
    // surface) and keeps the best. Where columns fan out round a tight
    // bend the right spot can be a few triangles away. A spot on top of
    // another point is no spot: its triangles have no area, and a fold
    // traded for that leaves the gap with two points at one place.
    let untangle = |points: &mut [[f64; 3]]| {
        for _ in 0..SHRINK_ITERATIONS {
            let mut any = false;
            for &v in &movable {
                if quality(points, v) > 0.0 {
                    continue;
                }
                any = true;
                let old = top(points, v);
                let mut best = (quality(points, v), old);
                let nrm = vt[v].iter().map(|&i| ref_n[i]).fold([0.0; 3], add);
                let Some(nrm) = normalize(nrm) else { continue };
                let Some(u) = normalize(cross(nrm, if nrm[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] })) else { continue };
                let w = cross(nrm, u);
                let mut el = 0.0;
                let mut near = 0.0;
                for &i in &vt[v] {
                    for &x in &wall.tris[unl[i]] {
                        el = f64::max(el, norm(sub(top(points, x as usize), old)));
                        near = f64::max(near, norm(sub(wall.points[x as usize], wall.points[v])));
                    }
                }
                // Closer than this to a neighbour is on top of it.
                let near = 1e-3 * near;
                for r in [0.25, 0.5, 1.0, 1.5, 2.0] {
                    for k in 0..16 {
                        let a = k as f64 * std::f64::consts::PI / 8.0;
                        let c = add(old, add(scale(u, r * el * a.cos()), scale(w, r * el * a.sin())));
                        let Some(hit) = bvh.closest_point(c) else { continue };
                        let on_top = vt[v].iter().any(|&i| {
                            wall.tris[unl[i]]
                                .iter()
                                .any(|&x| x as usize != v && norm(sub(top(points, x as usize), hit.point)) < near)
                        });
                        if on_top {
                            continue;
                        }
                        for lvl in 0..=n {
                            points[lvl * nv + v] = hit.point;
                        }
                        let q = quality(points, v);
                        if q > best.0 {
                            best = (q, hit.point);
                        }
                    }
                }
                for lvl in 0..=n {
                    points[lvl * nv + v] = best.1;
                }
            }
            if !any {
                break;
            }
        }
    };
    let folded = |points: &[[f64; 3]]| {
        unl.iter()
            .enumerate()
            .filter(|&(i, &t)| {
                let tri = wall.tris[t];
                let p = [top(points, tri[0] as usize), top(points, tri[1] as usize), top(points, tri[2] as usize)];
                dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), ref_n[i]) <= 0.0
            })
            .count()
    };
    untangle(points);
    // Where folds are left, the vertices round them are laid out afresh:
    // each at the mean of its neighbours, the columns and the vertices
    // further out held. That is Tutte's embedding, without folds wherever
    // the held vertices round a flat piece make a convex outline: an inlet
    // whose border all carries columns, its outline the column tops,
    // whatever the pushes before did. A few rings round the folds first,
    // so that what is fine elsewhere stays as it is; wider while folds
    // are left, up to the whole piece of movable vertices.
    let mut touched = vec![false; nv];
    for rings in [2, 4, 8, 16, usize::MAX] {
        if folded(points) == 0 {
            break;
        }
        relax_folded(wall, &unl, &vt, &movable, &bvh, &ref_n, points, n, rings, &mut touched);
        untangle(points);
    }
    let relaxed = touched.iter().filter(|&&t| t).count();
    if std::env::var_os("HCM_SHRINK").is_some() {
        for (i, &t) in unl.iter().enumerate() {
            let tri = wall.tris[t];
            let p = [top(points, tri[0] as usize), top(points, tri[1] as usize), top(points, tri[2] as usize)];
            if dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), ref_n[i]) <= 0.0 {
                let what: Vec<String> = tri
                    .iter()
                    .map(|&v| {
                        let v = v as usize;
                        format!(
                            "{v}{}{}{} ring {}",
                            if column[v] { " column" } else { "" },
                            if pinned[v] { " pinned" } else { "" },
                            if movable.contains(&v) { " movable" } else { "" },
                            ring[v] as i64
                        )
                    })
                    .collect();
                eprintln!("HCM_SHRINK folded unlayered triangle at {:.4?}: {what:?}", p[0]);
                for &x in &tri {
                    let x = x as usize;
                    eprintln!("HCM_SHRINK   {x}: wall {:.5?} top {:.5?}", wall.points[x], top(points, x));
                }
                let v = tri.iter().map(|&x| x as usize).find(|&x| !column[x]).unwrap_or(tri[0] as usize);
                for &i in &vt[v] {
                    let tt = wall.tris[unl[i]];
                    let q = [top(points, tt[0] as usize), top(points, tt[1] as usize), top(points, tt[2] as usize)];
                    let a = dot(cross(sub(q[1], q[0]), sub(q[2], q[0])), ref_n[i]);
                    eprintln!("HCM_SHRINK   around {v}: {tt:?} signed area {a:.3e}, columns {:?}", tt.map(|x| column[x as usize]));
                }
            }
        }
    }
    for v in 0..nv {
        if !column[v] {
            wall.points[v] = points[v];
        }
    }
    (folded(points), relaxed)
}

/// Vertices within `radius` (along the wall) of a concave sharp edge.
fn concave_zone(wall: &TriSurface, fnorm: &[[f64; 3]], radius: f64) -> Vec<bool> {
    let nv = wall.points.len();
    let cos_sharp = CONCAVE_ANGLE_DEG.to_radians().cos();
    let mut by_edge: crate::HashMap<(u32, u32), Vec<usize>> = crate::HashMap::default();
    for (t, tri) in wall.tris.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            by_edge.entry((a.min(b), a.max(b))).or_default().push(t);
        }
    }
    let mut dist = vec![f64::INFINITY; nv];
    let mut heap = std::collections::BinaryHeap::new();
    for (&(a, b), ts) in &by_edge {
        // Fan triangles (zero normal) stand on convex edges; an edge to one
        // is not a concave edge, whatever rounding says.
        if ts.len() != 2 || norm(fnorm[ts[0]]) == 0.0 || norm(fnorm[ts[1]]) == 0.0 || dot(fnorm[ts[0]], fnorm[ts[1]]) > cos_sharp {
            continue;
        }
        // Concave: the far corner of one face lies on the fluid side of the
        // other face (normals point into the fluid).
        let far = *wall.tris[ts[1]].iter().find(|&&x| x != a && x != b).unwrap();
        if dot(fnorm[ts[0]], sub(wall.points[far as usize], wall.points[a as usize])) > 0.0 {
            for v in [a, b] {
                dist[v as usize] = 0.0;
                heap.push((std::cmp::Reverse(0u64), v));
            }
        }
    }
    // Dijkstra along wall edges, distances as fixed point for the heap.
    let mut nb: Vec<Vec<u32>> = vec![Vec::new(); nv];
    for &(a, b) in by_edge.keys() {
        nb[a as usize].push(b);
        nb[b as usize].push(a);
    }
    let scale_fp = 1e12 / radius.max(1e-300);
    while let Some((std::cmp::Reverse(d), v)) = heap.pop() {
        let d = d as f64 / scale_fp;
        if d > dist[v as usize] {
            continue;
        }
        for &w in &nb[v as usize] {
            let nd = d + norm(sub(wall.points[w as usize], wall.points[v as usize]));
            if nd < dist[w as usize] && nd <= radius {
                dist[w as usize] = nd;
                heap.push((std::cmp::Reverse((nd * scale_fp) as u64), w));
            }
        }
    }
    dist.iter().map(|d| d.is_finite()).collect()
}

/// Leans the columns next to concave edges between layered faces away
/// from them, from the distance alone. A column at distance `d` from such
/// an edge turns from its own normal towards the edge's other face by an
/// angle `a` with `tan a = tan(a0) (1 - d / w)`, where `a0` is half the
/// turn between the two faces (the bisector at the edge) and `w` at least
/// `CONCAVE_ZONE_STACKS` stacks and at least `stack tan(a0)`: so the tops of
/// the columns along a straight edge stay in order at every height, however
/// fine the wall is. The edges are taken as chains, split where three
/// meet or one turns by more than 45 deg; each chain pulls once, from its
/// nearest point, so a corner where three walls meet leans two ways and a
/// straight or gently curved edge one; chains shorter than the stack are
/// left alone, and nothing well past the end of a chain leans (round a
/// knife edge, past the end of the concave edges at its foot, there is no
/// other wall). Columns on an edge keep its bisector. Returns the columns set
/// this way.
fn concave_lean(
    wall: &TriSurface,
    layered: &[bool],
    fnorm: &[[f64; 3]],
    vfaces: &[Vec<[f64; 3]>],
    copy: &[crate::fan::Copy],
    stack: f64,
    normals: &mut [[f64; 3]],
) -> Vec<bool> {
    let nv = wall.points.len();
    let mut held = vec![false; nv];
    let cos_sharp = CONCAVE_ANGLE_DEG.to_radians().cos();
    let max_lean = CONCAVE_MIN_VISIBILITY.acos();
    let mut by_edge: crate::HashMap<(u32, u32), Vec<usize>> = crate::HashMap::default();
    for (t, tri) in wall.tris.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            by_edge.entry((a.min(b), a.max(b))).or_default().push(t);
        }
    }
    // The edges: ends, tan of the lean at them, reach.
    let mut edges: Vec<([f64; 3], [f64; 3], f64, f64)> = Vec::new();
    let mut ends: Vec<(u32, u32)> = Vec::new();
    for (&(a, b), ts) in &by_edge {
        if ts.len() != 2 || !layered[ts[0]] || !layered[ts[1]] {
            continue;
        }
        let (n0, n1) = (fnorm[ts[0]], fnorm[ts[1]]);
        if norm(n0) == 0.0 || norm(n1) == 0.0 || dot(n0, n1) > cos_sharp {
            continue;
        }
        let far = *wall.tris[ts[1]].iter().find(|&&x| x != a && x != b).unwrap();
        if dot(n0, sub(wall.points[far as usize], wall.points[a as usize])) <= 0.0 {
            continue;
        }
        let lean = (0.5 * dot(n0, n1).clamp(-1.0, 1.0).acos()).min(max_lean);
        let tan0 = lean.tan();
        let reach = stack * CONCAVE_ZONE_STACKS.max(1.05 * tan0);
        edges.push((wall.points[a as usize], wall.points[b as usize], tan0, reach));
        ends.push((a, b));
    }
    if edges.is_empty() {
        return held;
    }
    // Chains: edges joined at vertices where exactly two meet, turning by
    // less than 45 deg.
    let mut at: crate::HashMap<u32, Vec<usize>> = crate::HashMap::default();
    for (i, &(a, b)) in ends.iter().enumerate() {
        at.entry(a).or_default().push(i);
        at.entry(b).or_default().push(i);
    }
    let dir = |i: usize| normalize(sub(edges[i].1, edges[i].0)).unwrap_or([0.0; 3]);
    let mut chain = vec![usize::MAX; edges.len()];
    let mut n_chains = 0;
    for start in 0..edges.len() {
        if chain[start] != usize::MAX {
            continue;
        }
        chain[start] = n_chains;
        let mut stack = vec![start];
        while let Some(i) = stack.pop() {
            for v in [ends[i].0, ends[i].1] {
                let here = &at[&v];
                if here.len() != 2 {
                    continue;
                }
                let j = if here[0] == i { here[1] } else { here[0] };
                if chain[j] == usize::MAX && dot(dir(i), dir(j)).abs() > std::f64::consts::FRAC_1_SQRT_2 {
                    chain[j] = n_chains;
                    stack.push(j);
                }
            }
        }
        n_chains += 1;
    }
    // A chain shorter than the stack is no edge to lean from but a crease
    // the remesher left (a tip of many thin triangles): its columns are
    // smoothed as any others.
    let mut length = vec![0.0; n_chains];
    for (i, e) in edges.iter().enumerate() {
        length[chain[i]] += norm(sub(e.1, e.0));
    }
    let keep: Vec<usize> = (0..edges.len()).filter(|&i| length[chain[i]] >= stack).collect();
    // The ends of each piece that are ends of its chain: past them there
    // is no other wall to lean from (a corner's other chains pull for
    // themselves).
    let chain_end = |i: usize, v: u32| at[&v].iter().filter(|&&j| chain[j] == chain[i]).count() < 2;
    let open: Vec<[bool; 2]> = keep.iter().map(|&i| [chain_end(i, ends[i].0), chain_end(i, ends[i].1)]).collect();
    let edges: Vec<_> = keep.iter().map(|&i| edges[i]).collect();
    let chain: Vec<usize> = keep.iter().map(|&i| chain[i]).collect();
    for &i in &keep {
        held[ends[i].0 as usize] = true;
        held[ends[i].1 as usize] = true;
    }
    if edges.is_empty() {
        return held;
    }
    // A grid of cells as big as the longest reach, holding every edge that
    // comes within reach of a cell.
    let cell = edges.iter().map(|e| e.3).fold(0.0, f64::max);
    let key = |p: [f64; 3]| p.map(|x| (x / cell).floor() as i64);
    let mut grid: crate::HashMap<[i64; 3], Vec<usize>> = crate::HashMap::default();
    for (i, &(a, b, _, reach)) in edges.iter().enumerate() {
        let lo = key([0, 1, 2].map(|k| a[k].min(b[k]) - reach));
        let hi = key([0, 1, 2].map(|k| a[k].max(b[k]) + reach));
        for x in lo[0]..=hi[0] {
            for y in lo[1]..=hi[1] {
                for z in lo[2]..=hi[2] {
                    grid.entry([x, y, z]).or_default().push(i);
                }
            }
        }
    }
    for v in 0..nv {
        if vfaces[v].is_empty() || copy[v] != crate::fan::Copy::Wall {
            continue;
        }
        let p = wall.points[v];
        let n = normals[v];
        let Some(list) = grid.get(&key(p)) else { continue };
        // Per chain, the nearest piece: (distance, tan of the lean,
        // direction away from the edge).
        let mut nearest: crate::HashMap<usize, (f64, f64, [f64; 3])> = crate::HashMap::default();
        for &i in list {
            let (a, b, tan0, reach) = edges[i];
            let ab = sub(b, a);
            let len2 = dot(ab, ab).max(1e-300);
            let t = dot(sub(p, a), ab) / len2;
            // Past an open end only just (a wall meeting the end at a
            // hair over 90 deg), not round it.
            let past = (if t < 0.0 { -t } else { t - 1.0 }).max(0.0) * len2.sqrt();
            let beside = norm(sub(p, add(a, scale(ab, t))));
            if past > PAST_END * beside && ((t < 0.0 && open[i][0]) || (t > 1.0 && open[i][1])) {
                continue;
            }
            let r = sub(p, add(a, scale(ab, t.clamp(0.0, 1.0))));
            let d = norm(r);
            if d >= reach {
                continue;
            }
            // On the chain: it does not pull (the bisector is kept).
            let away = if d <= 1e-9 * reach { None } else { normalize(sub(r, scale(n, dot(r, n)))) };
            let Some(away) = away else {
                nearest.insert(chain[i], (0.0, 0.0, [0.0; 3]));
                continue;
            };
            let e = nearest.entry(chain[i]).or_insert((f64::INFINITY, 0.0, away));
            if d < e.0 {
                *e = (d, tan0 * (1.0 - d / reach), away);
            }
        }
        // Strongest first; two chains pulling the same way count once.
        let mut pulls: Vec<(f64, [f64; 3])> = nearest.values().filter(|e| e.1 > 0.0).map(|&(_, w, u)| (w, u)).collect();
        if pulls.is_empty() {
            continue;
        }
        pulls.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap());
        let mut taken: Vec<(f64, [f64; 3])> = Vec::new();
        for (w, away) in pulls {
            if taken.iter().all(|&(_, u)| dot(u, away) < 0.7) {
                taken.push((w, away));
            }
        }
        let lean = taken.iter().fold([0.0; 3], |s, &(w, u)| add(s, scale(u, w)));
        // As much of it as the faces round v can see.
        let floor = (SMOOTH_KEEP * visibility(n, &vfaces[v])).min(CONCAVE_MIN_VISIBILITY).max(MIN_VISIBILITY);
        let mut f = 1.0;
        while f > 0.01 {
            if let Some(d) = normalize(add(n, scale(lean, f))) {
                if visibility(d, &vfaces[v]) >= floor {
                    normals[v] = d;
                    held[v] = true;
                    break;
                }
            }
            f *= 0.75;
        }
    }
    held
}

/// How far past the open end of a concave edge a column still leans away
/// from it, against how far it is to the side: tan 30 deg.
const PAST_END: f64 = 0.577;

/// Spherical interpolation between unit vectors `a` and `b`.
fn slerp(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    let ang = dot(a, b).clamp(-1.0, 1.0).acos();
    if ang < 1e-9 {
        return a;
    }
    let (wa, wb) = (((1.0 - t) * ang).sin() / ang.sin(), (t * ang).sin() / ang.sin());
    normalize(add(scale(a, wa), scale(b, wb))).unwrap_or(a)
}

/// Signed volume of a tetrahedron, times six.
fn tet6(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    dot(cross(sub(b, a), sub(c, a)), sub(d, a))
}

pub fn grow(wall: &TriSurface, spec: &LayerSpec) -> (Layers, LayerReport) {
    grow_on(wall, spec, &vec![true; wall.num_tris()])
}

/// Grow layers on the triangles marked in `layered` only. Where a layered
/// part meets an unlayered one (a wing on a symmetry plane, a body on the
/// floor of a box), the columns slide along the unlayered surface, and the
/// unlayered triangles next to them are pulled back to start at the top
/// of the columns (see `shrink`).
pub fn grow_on(input: &TriSurface, spec: &LayerSpec, input_layered: &[bool]) -> (Layers, LayerReport) {
    grow_on_scaled(input, spec, input_layered, None)
}

/// Maximum local growth ratio when decoupling first-layer height from total
/// stack thickness; above this, the stack top tapers gently instead of
/// stretching adjacent layers too abruptly.
const MAX_LOCAL_GROWTH: f64 = 1.45;
/// Maximum ratio between neighbouring wall vertices' target first-layer
/// heights, so layer thickness transitions stay smooth across triangles.
const MAX_H1_RATIO: f64 = 1.35;

fn geom_sum(n: usize, r: f64) -> f64 {
    if n == 0 {
        0.0
    } else if (r - 1.0).abs() < 1e-12 {
        n as f64
    } else {
        (r.powi(n as i32) - 1.0) / (r - 1.0)
    }
}

/// Solves for the growth ratio `r` in `[1.0, max_growth]` such that `n` layers
/// starting from `h1` sum to `total`, returning `(r, achieved_total)`.
fn solve_local_growth(h1: f64, total: f64, n: usize, max_growth: f64) -> (f64, f64) {
    if n <= 1 || !(h1 > 0.0) {
        return (1.0, total);
    }
    if h1 * n as f64 >= total {
        return (1.0, total);
    }
    let max_total = h1 * geom_sum(n, max_growth);
    if max_total <= total {
        return (max_growth, max_total);
    }
    let (mut lo, mut hi) = (1.0f64, max_growth);
    for _ in 0..36 {
        let mid = 0.5 * (lo + hi);
        if h1 * geom_sum(n, mid) < total {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (0.5 * (lo + hi), total)
}

/// Valid physics bands for staged per-vertex `(r, y+)` relaxation at fixed
/// uniform layer count `N`.
#[derive(Clone, Copy, Debug)]
pub struct LayerBand {
    pub y_nom: f64,
    pub y_min: f64,
    pub y_max: f64,
    pub r_min: f64,
    pub r_max: f64,
}

impl LayerBand {
    pub fn for_yplus(y_nom: f64) -> Self {
        if y_nom <= 5.0 {
            LayerBand { y_nom: y_nom.max(0.1), y_min: 0.3, y_max: 1.0, r_min: 1.05, r_max: 1.20 }
        } else {
            // Keep wall-function first layers strictly inside the log-law region
            // (y_min = 40 > 30) so thin local δ99 never pushes h1 into the buffer layer.
            LayerBand { y_nom, y_min: 40.0, y_max: 250.0, r_min: 1.05, r_max: 1.25 }
        }
    }
}

/// Solves `(r, achieved_stack)` at fixed uniform layer count `n` using staged
/// relaxation:
/// 1. Adjust `r` within `[band.r_min, band.r_max]` at nominal `h1_nom`.
/// 2. Relax `y+` within `[band.y_min, band.y_max]` while holding `r` at the
///    band boundary.
/// 3. For wall functions (`y_nom > 5`), enforce `h1_min` (`y_min = 35`) as a
///    hard floor so thin local `δ99` never pushes layer 1 into the buffer layer
///    (`1 < y+ < 30`).
fn solve_staged_layer(
    h1_nom: f64,
    target_stack: f64,
    n: usize,
    band: LayerBand,
    max_growth: f64,
    full: f64,
) -> (f64, f64) {
    if n <= 1 || !(h1_nom > 0.0) || !(target_stack > 0.0) {
        return (1.0, target_stack);
    }
    let sum_lo = geom_sum(n, band.r_min);
    let sum_hi = geom_sum(n, band.r_max);
    let s_nom_lo = h1_nom * sum_lo;
    let s_nom_hi = h1_nom * sum_hi;
    if target_stack >= s_nom_lo && target_stack <= s_nom_hi {
        return solve_local_growth(h1_nom, target_stack, n, band.r_max);
    }
    let h1_min = h1_nom * (band.y_min / band.y_nom).min(1.0);
    let h1_max = h1_nom * (band.y_max / band.y_nom).max(1.0);
    if target_stack < s_nom_lo {
        // Thin BL (e.g. stagnation nose): relax y+ downward inside [y_min, y_nom].
        let h1_want = target_stack / sum_lo;
        if h1_want >= h1_min {
            return (band.r_min, target_stack);
        }
        // Still thinner than y_min at r_min: drop r toward 1.0 while keeping h1 >= h1_min.
        if target_stack >= h1_min * n as f64 {
            return solve_local_growth(h1_min, target_stack, n, band.r_min);
        }
        // Hard log-law floor for wall functions: never crush h1 into the buffer layer!
        if band.y_nom > 5.0 {
            return (1.0, (h1_min * n as f64).min(full));
        }
        return (1.0, target_stack);
    }
    // Thick BL (e.g. rear backlight): relax y+ upward inside [y_nom, y_max].
    let h1_want = target_stack / sum_hi;
    if h1_want <= h1_max {
        return (band.r_max, target_stack);
    }
    solve_local_growth(h1_max, target_stack, n, max_growth.max(band.r_max))
}

/// `grow_on`, with the stack scaled down locally: `scale(p)` in (0, 1] at
/// a wall point (from a target y+ and a first solution's wall shear, say).
/// Never thicker than `spec`: the hex core keeps its distance for the full
/// stack. The scale is smoothed like any other compression.
pub fn grow_on_scaled(
    input: &TriSurface,
    spec: &LayerSpec,
    input_layered: &[bool],
    stack_scale: Option<&dyn Fn([f64; 3]) -> f64>,
) -> (Layers, LayerReport) {
    grow_on_impl(input, spec, input_layered, stack_scale, None, None, None)
}

/// `grow_on` with a per-point target first-layer height `first_height(p)`
/// (from a target y+ and wall shear). Decouples local `h1` from the total
/// stack thickness: each wall vertex solves for its own growth ratio up to
/// `MAX_LOCAL_GROWTH` so the first cell hits the local y+ while the outer
/// stack surface stays smooth and continuous into the core.
pub fn grow_on_first_height(
    input: &TriSurface,
    spec: &LayerSpec,
    input_layered: &[bool],
    first_height: &dyn Fn([f64; 3]) -> f64,
) -> (Layers, LayerReport) {
    grow_on_impl(input, spec, input_layered, None, Some(first_height), None, None)
}

/// `grow_on` with both per-point first-layer height `first_height(p)` and
/// per-point local boundary-layer thickness `target_stack(p, n)` (bounded by
/// the volume refinement field). Smooths `target_stack` across the wall with
/// a bounded physical slope (`<= 0.25`, ~14 deg) and uses staged `(r, y+)`
/// relaxation inside `band` at fixed uniform layer count `N`.
pub fn grow_on_local(
    input: &TriSurface,
    spec: &LayerSpec,
    input_layered: &[bool],
    first_height: &dyn Fn([f64; 3]) -> f64,
    target_stack: &dyn Fn([f64; 3], [f64; 3]) -> f64,
    band: LayerBand,
) -> (Layers, LayerReport) {
    grow_on_impl(input, spec, input_layered, None, Some(first_height), Some(target_stack), Some(band))
}

fn grow_on_impl(
    input: &TriSurface,
    spec: &LayerSpec,
    input_layered: &[bool],
    stack_scale: Option<&dyn Fn([f64; 3]) -> f64>,
    first_height: Option<&dyn Fn([f64; 3]) -> f64>,
    target_stack: Option<&dyn Fn([f64; 3], [f64; 3]) -> f64>,
    band: Option<LayerBand>,
) -> (Layers, LayerReport) {
    let mut report = LayerReport::default();
    let split = crate::fan::split(input, input_layered, spec.heights()[spec.layers as usize]);
    let wall = &split.wall;
    let layered = &split.layered[..];
    let fan_tri = &split.fan_tri[..];
    let origin = &split.origin_vertex[..];
    let nv = wall.points.len();
    report.n_fan_columns = split.copy.iter().filter(|c| **c != crate::fan::Copy::Wall).count();
    report.n_junctions = split.junctions;

    // Unit face normals and the faces around each vertex. Fan triangles
    // have no area on the wall and take part only where noted.
    let tri_normal: Vec<[f64; 3]> =
        (0..wall.num_tris()).map(|t| input.normal(split.origin_tri[t] as usize).unwrap_or([0.0; 3])).collect();
    let fnorm: Vec<[f64; 3]> = (0..wall.num_tris()).map(|t| if fan_tri[t] { [0.0; 3] } else { tri_normal[t] }).collect();
    let mut vfaces: Vec<Vec<[f64; 3]>> = vec![Vec::new(); nv];
    // Neighbours across real triangles (for smoothing), and across fan
    // triangles too (for keeping the thickness gradual).
    let mut vnb: Vec<Vec<u32>> = vec![Vec::new(); nv];
    let mut vnb_all: Vec<Vec<u32>> = vec![Vec::new(); nv];
    let mut unlayered_n = vec![[0.0; 3]; nv];
    for (t, tri) in wall.tris.iter().enumerate() {
        for k in 0..3 {
            if !layered[t] {
                let o = origin[tri[k] as usize] as usize;
                unlayered_n[o] = add(unlayered_n[o], tri_normal[t]);
                continue;
            }
            for j in 1..3 {
                vnb_all[tri[k] as usize].push(tri[(k + j) % 3]);
            }
            if fan_tri[t] {
                continue;
            }
            vfaces[tri[k] as usize].push(fnorm[t]);
            for j in 1..3 {
                vnb[tri[k] as usize].push(tri[(k + j) % 3]);
            }
        }
    }
    for nb in vnb.iter_mut().chain(vnb_all.iter_mut()) {
        nb.sort_unstable();
        nb.dedup();
    }
    let column: Vec<bool> = (0..nv).map(|v| !vfaces[v].is_empty() || split.copy[v] != crate::fan::Copy::Wall).collect();
    // Columns on the border to an unlayered part stay in its plane.
    let slide: Vec<Option<[f64; 3]>> = (0..nv)
        .map(|v| if column[v] { normalize(unlayered_n[origin[v] as usize]) } else { None })
        .collect();
    let in_plane = |v: usize, n: [f64; 3]| -> [f64; 3] {
        match slide[v] {
            Some(m) => normalize(sub(n, scale(m, dot(n, m)))).unwrap_or(n),
            None => n,
        }
    };
    report.n_sliding = slide.iter().filter(|s| s.is_some()).count();

    // 1. Most normal normal.
    let mut normals = vec![[0.0; 3]; nv];
    let mut vis = vec![0.0; nv];
    for v in 0..nv {
        if vfaces[v].is_empty() {
            continue;
        }
        let n = in_plane(v, most_normal(&vfaces[v]).unwrap_or([0.0, 0.0, 1.0]));
        normals[v] = n;
        vis[v] = visibility(n, &vfaces[v]);
    }

    // 2. Constrained smoothing. Near concave sharp edges (a wing meeting a
    //    wall) the columns have to lean away from the corner, up to 45 deg
    //    right next to it, or the layers of the two walls grow into each
    //    other. Inside that zone the smoothed normal may tilt until the
    //    worst adjacent face sees it at CONCAVE_MIN_VISIBILITY; elsewhere it
    //    keeps SMOOTH_KEEP of the vertex's own visibility.
    //    Next to concave edges between layered faces the lean is not left
    //    to smoothing (ten passes reach three triangles, a fraction of the
    //    stack on a fine wall, and columns that turn that fast cross): it
    //    is set from the distance to the edge (`concave_lean`), and those
    //    columns are held while the others are smoothed.
    let stack = spec.heights()[spec.layers as usize];
    let zone = concave_zone(wall, &fnorm, CONCAVE_ZONE_STACKS * stack);
    report.n_concave_zone = zone.iter().filter(|&&z| z).count();
    let held = concave_lean(wall, layered, &fnorm, &vfaces, &split.copy, stack, &mut normals);
    for v in 0..nv {
        if held[v] {
            normals[v] = in_plane(v, normals[v]);
        }
    }
    for _ in 0..SMOOTH_ITERATIONS {
        let old = normals.clone();
        for v in 0..nv {
            if vnb[v].is_empty() || held[v] {
                continue;
            }
            let mut s = old[v];
            for &w in &vnb[v] {
                s = add(s, old[w as usize]);
            }
            let Some(s) = normalize(s) else { continue };
            let s = in_plane(v, s);
            let floor = if zone[v] { (SMOOTH_KEEP * vis[v]).min(CONCAVE_MIN_VISIBILITY) } else { SMOOTH_KEEP * vis[v] };
            if visibility(s, &vfaces[v]) >= floor.max(MIN_VISIBILITY) {
                normals[v] = s;
            } else {
                report.smoothing_rejected += 1;
            }
        }
    }

    // Near the end of a sharp edge the two sides of a fan lean in towards
    // each other, so the fan narrows gradually to the single column at the
    // end.
    for &(a, b, widest) in &split.taper {
        let (na, nb) = (normals[a as usize], normals[b as usize]);
        let ang = dot(na, nb).clamp(-1.0, 1.0).acos();
        if ang > widest {
            let cut = 0.5 * (1.0 - widest / ang);
            normals[a as usize] = in_plane(a as usize, slerp(na, nb, cut));
            normals[b as usize] = in_plane(b as usize, slerp(na, nb, 1.0 - cut));
        }
    }
    // Fan columns turn evenly from one side of their edge to the other,
    // round the edge: the parts of the two sides' directions across the
    // edge turn, the parts along it (a lean away from a wall the edge runs
    // into, at the foot of a blade) go over linearly. A plain turn from
    // one side to the other would lose the part across the edge in the
    // middle of a wide fan whose sides lean alike, and stand its middle
    // columns up along the edge.
    // The edge a fan stands on: towards a neighbour along its strip.
    let mut fan_tris_at: Vec<Vec<usize>> = vec![Vec::new(); nv];
    for (t, tri) in wall.tris.iter().enumerate() {
        if fan_tri[t] {
            for &v in tri {
                fan_tris_at[v as usize].push(t);
            }
        }
    }
    let fan_axis = |v: usize| -> Option<[f64; 3]> {
        fan_tris_at[v].iter().find_map(|&t| {
            wall.tris[t].iter().find_map(|&u| {
                let (a, b) = (origin[v] as usize, origin[u as usize] as usize);
                (a != b).then(|| normalize(sub(wall.points[b], wall.points[a]))).flatten()
            })
        })
    };
    for v in 0..nv {
        match &split.copy[v] {
            crate::fan::Copy::Wall => {}
            crate::fan::Copy::Fan { from, to, t } => {
                let (a, b) = (normals[*from as usize], normals[*to as usize]);
                let turned = match fan_axis(v) {
                    Some(e) => {
                        let (pa, pb) = (dot(a, e), dot(b, e));
                        let (ca, cb) = (sub(a, scale(e, pa)), sub(b, scale(e, pb)));
                        match (normalize(ca), normalize(cb)) {
                            (Some(ua), Some(ub)) => {
                                let across = scale(slerp(ua, ub, *t), (1.0 - t) * norm(ca) + t * norm(cb));
                                normalize(add(across, scale(e, (1.0 - t) * pa + t * pb))).unwrap_or(slerp(a, b, *t))
                            }
                            _ => slerp(a, b, *t),
                        }
                    }
                    None => slerp(a, b, *t),
                };
                normals[v] = in_plane(v, turned);
            }
            crate::fan::Copy::Cap(sides) => {
                let s = sides.iter().fold([0.0; 3], |s, &c| add(s, normals[c as usize]));
                normals[v] = in_plane(v, normalize(s).unwrap_or(normals[sides[0] as usize]));
            }
        }
    }

    // 3. Thickness correction.
    let mut stretch: Vec<f64> = column.iter().map(|&c| if c { 1.0 } else { 0.0 }).collect();
    report.min_visibility = f64::INFINITY;
    for v in 0..nv {
        if vfaces[v].is_empty() {
            continue;
        }
        let vis_v = visibility(normals[v], &vfaces[v]);
        report.min_visibility = report.min_visibility.min(vis_v);
        if vis_v < MIN_VISIBILITY {
            report.n_invisible += 1;
            stretch[v] = MAX_STRETCH;
        } else {
            stretch[v] = (1.0 / vis_v).min(MAX_STRETCH);
        }
        if spec.offset == LayerOffset::Node {
            stretch[v] = 1.0;
        }
        report.max_stretch = report.max_stretch.max(stretch[v]);
    }

    let heights = spec.heights();
    let n_layers = spec.layers as usize;
    let full = heights[n_layers];

    // 3b. `Smooth`: Taubin smoothing of the top of a full stack (shrink,
    //     then inflate, so the surface is not pulled in as a whole), done
    //     once; each column then runs from its wall vertex to the smoothed
    //     top. Compression later scales the columns one by one, as for the
    //     other methods (smoothing after it would pull thinned columns back
    //     up to their neighbours). Moves stay in the plane of sliding
    //     columns, and a column never turns towards the wall.
    if spec.offset == LayerOffset::Smooth {
        // Columns at fans (sharp convex edges) stay: the fan between two
        // sides was laid out for their directions, and turning one side
        // twists it.
        let mut at_fan = vec![false; nv];
        for (t, tri) in wall.tris.iter().enumerate() {
            if fan_tri[t] {
                for &v in tri {
                    at_fan[v as usize] = true;
                }
            }
        }
        let mut top: Vec<[f64; 3]> = (0..nv).map(|v| add(wall.points[v], scale(normals[v], stretch[v] * full))).collect();
        for it in 0..2 * TAUBIN_ITERATIONS {
            let f = if it % 2 == 0 { TAUBIN_LAMBDA } else { TAUBIN_MU };
            let old = top.clone();
            for v in 0..nv {
                if !column[v] || vnb_all[v].is_empty() {
                    continue;
                }
                let avg = scale(vnb_all[v].iter().fold([0.0; 3], |a, &w| add(a, old[w as usize])), 1.0 / vnb_all[v].len() as f64);
                let mut d = scale(sub(avg, old[v]), f);
                if let Some(m) = slide[v] {
                    d = sub(d, scale(m, dot(d, m)));
                }
                top[v] = add(old[v], d);
            }
        }
        for v in 0..nv {
            if !column[v] {
                continue;
            }
            // Only near concave edges: over convex edges and corners the
            // columns fan out, and smoothing their tops bends the fans
            // (more failed face tets and worse angles on the car and cone).
            if !zone[v] {
                continue;
            }
            let d = sub(top[v], wall.points[v]);
            let l = norm(d);
            // As for the smoothing of the normals: every adjacent face must
            // still see the column nearly as well as before (a column a
            // face hardly sees gives a prism that is invalid at any
            // height). Fan copies keep their place between their sides.
            if vfaces[v].is_empty() || at_fan[v] || !matches!(split.copy[v], crate::fan::Copy::Wall) {
                continue;
            }
            let keep = (SMOOTH_KEEP * visibility(normals[v], &vfaces[v])).min(CONCAVE_MIN_VISIBILITY).max(MIN_VISIBILITY);
            if l > 0.0 && dot(d, normals[v]) > 0.2 * l && visibility(scale(d, 1.0 / l), &vfaces[v]) >= keep {
                normals[v] = scale(d, 1.0 / l);
                stretch[v] = (l / full).min(MAX_STRETCH);
            }
        }
    }

    // 4. Local compression and per-vertex growth. Thickness factor per vertex,
    //    limited by proximity to the wall ahead, kept gradual, and lowered
    //    until every prism is valid. When a per-point `first_height` field is
    //    given, each vertex solves for its own local growth ratio so layer 1
    //    hits the local y+ while keeping the outer stack surface smooth.
    let bvh = crate::bvh::TriangleBvh::build(wall);
    let mut sigma = vec![1.0f64; nv];
    let mut local_growth = vec![spec.growth; nv];
    let mut local_stack = vec![full; nv];
    // Compute nominal per-vertex first-layer height first so wall-function
    // log-law floors can protect `local_stack` BEFORE surface slope smoothing.
    let mut h1_target = vec![spec.first_height; nv];
    if let Some(fh) = first_height {
        let min_h1 = MIN_SIGMA * spec.first_height;
        for v in 0..nv {
            if !column[v] {
                continue;
            }
            let h = fh(wall.points[v]);
            if h.is_finite() && h > 0.0 {
                h1_target[v] = h.clamp(min_h1, spec.first_height);
            }
        }
        // Smooth local first-layer height across neighbours (only lowering
        // tall neighbours so high-shear y+ targets are never coarsened).
        for _ in 0..60 {
            let mut changed = false;
            for v in 0..nv {
                if !column[v] {
                    continue;
                }
                for &w in &vnb_all[v] {
                    let cap = h1_target[w as usize] * MAX_H1_RATIO;
                    if h1_target[v] > cap {
                        h1_target[v] = cap;
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
    }
    if let Some(ts) = target_stack {
        let min_stack = MIN_SIGMA * full;
        for v in 0..nv {
            if !column[v] {
                continue;
            }
            let d = ts(wall.points[v], normals[v]);
            if d.is_finite() && d > 0.0 {
                local_stack[v] = d.clamp(min_stack, full);
            }
            // Wall-function log-law floor: never let a thin local δ99 push h1
            // below `y_min` (into the buffer layer 1 < y+ < 30).
            if let Some(b) = band {
                if b.y_nom > 5.0 && first_height.is_some() {
                    let h1_min_v = h1_target[v] * (b.y_min / b.y_nom).min(1.0);
                    let wf_stack_floor = (h1_min_v * n_layers.max(1) as f64).min(full);
                    if local_stack[v] < wf_stack_floor {
                        local_stack[v] = wf_stack_floor;
                    }
                }
            }
        }
        // Smooth local δ99 across the surface so the prism top stays silky-smooth
        // and never ramps steeper than ~14 deg (`|d(delta)/ds| <= 0.25`).
        for _ in 0..10 {
            let old = local_stack.clone();
            for v in 0..nv {
                if !column[v] || vnb_all[v].is_empty() {
                    continue;
                }
                let mut sum = old[v];
                let mut cnt = 1.0;
                for &w in &vnb_all[v] {
                    if column[w as usize] {
                        sum += old[w as usize];
                        cnt += 1.0;
                    }
                }
                local_stack[v] = (sum / cnt).clamp(min_stack, full);
            }
        }
        const MAX_STACK_SLOPE: f64 = 0.25;
        for _ in 0..40 {
            let mut changed = false;
            for v in 0..nv {
                if !column[v] {
                    continue;
                }
                for &w in &vnb_all[v] {
                    let wi = w as usize;
                    if !column[wi] {
                        continue;
                    }
                    let edge = norm(sub(wall.points[v], wall.points[wi]));
                    let cap = (MAX_STACK_SLOPE * edge).max(1e-9);
                    let diff = local_stack[v] - local_stack[wi];
                    if diff > cap {
                        let mid = 0.5 * (local_stack[v] + local_stack[wi]);
                        local_stack[v] = (mid + 0.5 * cap).min(full);
                        local_stack[wi] = (mid - 0.5 * cap).max(min_stack);
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        for v in 0..nv {
            if column[v] {
                sigma[v] = (local_stack[v] / full).clamp(MIN_SIGMA, 1.0);
            }
        }
    }
    if first_height.is_some() {
        let max_g = MAX_LOCAL_GROWTH.max(spec.growth);
        for v in 0..nv {
            if !column[v] {
                continue;
            }
            let (r, achieved) = if let Some(b) = band {
                solve_staged_layer(h1_target[v], local_stack[v], n_layers, b, max_g, full)
            } else {
                let h1_capped = h1_target[v].min((local_stack[v] / n_layers.max(1) as f64).max(MIN_SIGMA * spec.first_height));
                solve_local_growth(h1_capped, local_stack[v], n_layers, max_g)
            };
            local_growth[v] = r;
            sigma[v] = (achieved / full).clamp(MIN_SIGMA, 1.0);
        }
    }
    for v in 0..nv {
        if !column[v] {
            continue;
        }
        let n = normals[v];
        let origin = add(wall.points[v], scale(n, 1e-6 * full));
        if let Some(d) = bvh.first_ray_hit(origin, n, f64::INFINITY) {
            let s = (PROXIMITY_FILL * d / (stretch[v] * full)).min(1.0);
            if s < 1.0 {
                report.n_proximity_limited += 1;
            }
            sigma[v] = sigma[v].min(s);
        }
        if let Some(f) = stack_scale {
            sigma[v] = sigma[v].min(f(wall.points[v]).clamp(MIN_SIGMA, 1.0));
        }
    }
    let limit_gradient = |sigma: &mut Vec<f64>| {
        for _ in 0..100 {
            let mut changed = false;
            for v in 0..nv {
                for &w in &vnb_all[v] {
                    let cap = sigma[w as usize] + MAX_SIGMA_STEP;
                    if sigma[v] > cap {
                        sigma[v] = cap;
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
    };
    limit_gradient(&mut sigma);
    let build = |sigma: &[f64], stretch: &[f64]| -> Vec<[f64; 3]> {
        let mut points = Vec::with_capacity((n_layers + 1) * nv);
        if first_height.is_some() {
            let inv_sum: Vec<f64> = local_growth.iter().map(|&r| 1.0 / geom_sum(n_layers, r)).collect();
            for k in 0..=n_layers {
                for v in 0..nv {
                    let frac = geom_sum(k, local_growth[v]) * inv_sum[v];
                    points.push(add(wall.points[v], scale(normals[v], stretch[v] * sigma[v] * full * frac)));
                }
            }
        } else {
            for h in &heights {
                for v in 0..nv {
                    points.push(add(wall.points[v], scale(normals[v], stretch[v] * sigma[v] * h)));
                }
            }
        }
        points
    };
    let mut points = build(&sigma, &stretch);
    for round in 0..COMPRESSION_ROUNDS {
        let bad = prism_check(wall, layered, fan_tri, &points, &heights, &sigma, None);
        let crossing = top_crossings(wall, layered, &points[n_layers * nv..]);
        let flat = flat_tops(wall, layered, fan_tri, &points[n_layers * nv..]);
        if bad.is_empty() && crossing.is_empty() && flat.is_empty() {
            break;
        }
        report.compression_rounds = round + 1;
        let mut hit = vec![false; nv];
        for (_, t) in bad {
            for &v in &wall.tris[t] {
                hit[v as usize] = true;
            }
        }
        for v in crossing {
            hit[v as usize] = true;
        }
        for v in flat {
            hit[v as usize] = true;
        }
        for v in 0..nv {
            if hit[v] {
                if spec.offset == LayerOffset::Auto && stretch[v] > 1.0 {
                    stretch[v] = 1.0;
                    report.n_node_fallback += 1;
                } else {
                    sigma[v] = (sigma[v] * 0.7).max(MIN_SIGMA);
                }
            }
        }
        limit_gradient(&mut sigma);
        points = build(&sigma, &stretch);
    }
    // HCM_COLNEAR=x,y,z,r: the columns within r of a point, as they end up.
    if let Some(q) = std::env::var("HCM_COLNEAR").ok().and_then(|s| {
        let v: Vec<f64> = s.split(',').filter_map(|x| x.parse().ok()).collect();
        (v.len() == 4).then(|| ([v[0], v[1], v[2]], v[3]))
    }) {
        for v in 0..nv {
            if column[v] && norm(sub(wall.points[v], q.0)) < q.1 {
                let tris: Vec<String> = (0..wall.num_tris())
                    .filter(|&t| wall.tris[t].contains(&(v as u32)))
                    .map(|t| format!("{}{}{:.2?}", if layered[t] { "" } else { "u" }, if fan_tri[t] { "f" } else { "" }, tri_normal[t]))
                    .collect();
                eprintln!(
                    "COL {v} at {:.5?} {:?} n {:.3?} stretch {:.2} sigma {:.3} slide {} tris {}",
                    wall.points[v],
                    split.copy[v],
                    normals[v],
                    stretch[v],
                    sigma[v],
                    slide[v].is_some(),
                    tris.join(" ")
                );
            }
        }
    }
    report.min_sigma = sigma.iter().copied().fold(1.0, f64::min);
    report.n_compressed = sigma.iter().filter(|&&s| s < 0.999).count();

    // Final prism validity, reported.
    report.min_corner_ratio = f64::INFINITY;
    let bad = prism_check(wall, layered, fan_tri, &points, &heights, &sigma, Some(&mut report.min_corner_ratio));
    report.n_prisms = n_layers * layered.iter().filter(|&&l| l).count();
    report.n_bad_prisms = bad.len();
    report.n_top_crossings = top_crossings(wall, layered, &points[n_layers * nv..]).len();
    report.n_flat_tops = flat_tops(wall, layered, fan_tri, &points[n_layers * nv..]).len();
    if std::env::var("HCM_LAYERBAD").is_ok() {
        for &(k, t) in bad.iter().take(8) {
            let tri = wall.tris[t];
            let p = |i: usize, kk: usize| points[kk * nv + tri[i] as usize];
            let c = [
                tet6(p(0, k), p(1, k), p(2, k), p(0, k + 1)),
                tet6(p(1, k), p(2, k), p(0, k), p(1, k + 1)),
                tet6(p(2, k), p(0, k), p(1, k), p(2, k + 1)),
                tet6(p(0, k + 1), p(2, k + 1), p(1, k + 1), p(0, k)),
                tet6(p(1, k + 1), p(0, k + 1), p(2, k + 1), p(1, k)),
                tet6(p(2, k + 1), p(1, k + 1), p(0, k + 1), p(2, k)),
            ];
            let area = norm(cross(sub(p(1, 0), p(0, 0)), sub(p(2, 0), p(0, 0)))) / 2.0;
            let shortest = (0..3).map(|i| norm(sub(p(i, 0), p((i + 1) % 3, 0)))).fold(f64::INFINITY, f64::min);
            eprintln!(
                "LAYERBAD k {k} t {t} fan {} area {area:.1e} shortest {shortest:.1e} n.fn {:.2?} stretch {:.2?} corners {:?} wall-copy {:?}",
                fan_tri[t],
                tri.map(|v| dot(normals[v as usize], fnorm[t])),
                tri.map(|v| stretch[v as usize]),
                c,
                tri.map(|v| matches!(split.copy[v as usize], crate::fan::Copy::Wall))
            );
        }
    }
    for &(k, t) in bad.iter().take(10) {
        let tri = wall.tris[t];
        let c = scale(add(add(points[k * nv + tri[0] as usize], points[k * nv + tri[1] as usize]), points[k * nv + tri[2] as usize]), 1.0 / 3.0);
        report.bad_at.push((k, c));
    }

    if std::env::var_os("HCM_LTOP").is_some() {
        let min_angle = |p: [[f64; 3]; 3]| {
            (0..3)
                .map(|k| {
                    let (u, v) = (sub(p[(k + 1) % 3], p[k]), sub(p[(k + 2) % 3], p[k]));
                    (dot(u, v) / (norm(u) * norm(v))).clamp(-1.0, 1.0).acos().to_degrees()
                })
                .fold(180.0, f64::min)
        };
        let area = |p: [[f64; 3]; 3]| 0.5 * norm(cross(sub(p[1], p[0]), sub(p[2], p[0])));
        let mut flat: Vec<(f64, usize)> = Vec::new();
        for (t, tri) in wall.tris.iter().enumerate() {
            if !layered[t] || fan_tri[t] {
                continue;
            }
            let lo = tri.map(|v| wall.points[v as usize]);
            let hi = tri.map(|v| points[n_layers * nv + v as usize]);
            let (a_lo, a_hi) = (min_angle(lo), min_angle(hi));
            if (a_hi < 5.0 && a_lo >= 15.0) || area(hi) < 0.25 * area(lo) {
                flat.push((a_hi, t));
            }
        }
        flat.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        eprintln!("HCM_LTOP {} layer-top triangles much worse than their wall triangle", flat.len());
        for &(a, t) in flat.iter().take(10) {
            let tri = wall.tris[t];
            let c = scale(add(add(wall.points[tri[0] as usize], wall.points[tri[1] as usize]), wall.points[tri[2] as usize]), 1.0 / 3.0);
            let sig: Vec<String> = tri.iter().map(|&v| format!("{:.2}/{:.2}", sigma[v as usize], stretch[v as usize])).collect();
            eprintln!("HCM_LTOP   top {a:.1} deg (wall {:.1}) at {c:.4?}, sigma/stretch {sig:?}", min_angle(tri.map(|v| wall.points[v as usize])));
        }
    }

    // 5. Make room on the unlayered parts next to sliding columns.
    let mut wall_out = wall.clone();
    if report.n_sliding > 0 {
        (report.shrink_folds, report.shrink_relaxed) =
            shrink(&mut wall_out, layered, &tri_normal, &column, &mut points, n_layers);
    }

    (
        Layers {
            wall: wall_out,
            layered: layered.to_vec(),
            origin_vertex: split.origin_vertex.clone(),
            origin_tri: split.origin_tri.clone(),
            fan_tri: split.fan_tri.clone(),
            partner: split.partner.clone(),
            tri_normal,
            column,
            n_layers,
            normals,
            stretch: stretch.iter().zip(&sigma).map(|(a, b)| a * b).collect(),
            points,
        },
        report,
    )
}

impl Layers {
    /// The outermost layer as a surface, wound like the wall (normals into
    /// the fluid). Point `v` is wall vertex `v` lifted to the top.
    pub fn top_surface(&self) -> TriSurface {
        let nv = self.wall.points.len();
        TriSurface {
            points: self.points[self.n_layers * nv..].to_vec(),
            tris: self.wall.tris.iter().zip(&self.layered).filter(|(_, &l)| l).map(|(t, _)| *t).collect(),
        }
    }

    /// Layered wall triangles together with each triangle's maximum extruded
    /// column length (wall vertex to layer-top vertex) and maximum triangle
    /// edge length, for local hex-core keep-out carving without pinching the
    /// tet transition band thinner than the surface triangles beneath it.
    pub fn layered_wall_and_heights(&self) -> (TriSurface, Vec<f64>, Vec<f64>) {
        let nv = self.wall.points.len();
        let top = &self.points[self.n_layers * nv..];
        let mut tris = Vec::new();
        let mut heights = Vec::new();
        let mut edges = Vec::new();
        for (tri, &is_lay) in self.wall.tris.iter().zip(&self.layered) {
            if !is_lay {
                continue;
            }
            let h_max = tri
                .iter()
                .map(|&v| norm(sub(top[v as usize], self.wall.points[v as usize])))
                .fold(0.0f64, f64::max);
            let pts = tri.map(|v| top[v as usize]);
            let e_max = [
                norm(sub(pts[1], pts[0])),
                norm(sub(pts[2], pts[1])),
                norm(sub(pts[0], pts[2])),
            ]
            .into_iter()
            .fold(0.0f64, f64::max);
            tris.push(*tri);
            heights.push(h_max);
            edges.push(e_max);
        }
        (TriSurface { points: self.wall.points.clone(), tris }, heights, edges)
    }

    /// Top-surface triangle centres together with each triangle's outermost
    /// (thickest) prism layer thickness and max edge length, for bidirectional
    /// layer-to-core volume-transition refinement.
    pub fn top_surface_and_last_layer_heights(&self) -> Vec<([f64; 3], f64, f64)> {
        if self.n_layers == 0 {
            return Vec::new();
        }
        let nv = self.wall.points.len();
        let top = &self.points[self.n_layers * nv..];
        let prev = &self.points[(self.n_layers - 1) * nv..];
        let mut out = Vec::new();
        for (tri, &is_lay) in self.wall.tris.iter().zip(&self.layered) {
            if !is_lay {
                continue;
            }
            let pts = tri.map(|v| top[v as usize]);
            let c = [
                (pts[0][0] + pts[1][0] + pts[2][0]) / 3.0,
                (pts[0][1] + pts[1][1] + pts[2][1]) / 3.0,
                (pts[0][2] + pts[1][2] + pts[2][2]) / 3.0,
            ];
            let h_top = tri
                .iter()
                .map(|&v| norm(sub(top[v as usize], prev[v as usize])))
                .sum::<f64>()
                / 3.0;
            let e_max = [
                norm(sub(pts[1], pts[0])),
                norm(sub(pts[2], pts[1])),
                norm(sub(pts[0], pts[2])),
            ]
            .into_iter()
            .fold(0.0f64, f64::max);
            if h_top > 0.0 && h_top.is_finite() {
                out.push((c, h_top, e_max));
            }
        }
        out
    }
}

/// Patch indices of `layer_mesh`.
pub const PATCH_WALL: usize = 0;
pub const PATCH_TOP: usize = 1;
pub const PATCH_SIDE: usize = 2;

/// The layers as prism cells. Cell `k * n_tris + t` sits on wall triangle
/// `t` in layer `k`. Patches: `wall`, `layer_top` (where the transition
/// attaches) and `layer_side` (only on open walls).
pub fn layer_mesh(l: &Layers) -> PolyMesh {
    let nv = l.wall.points.len() as u32;
    let nl = l.n_layers as u32;
    // Prisms on layered triangles only, numbered compactly.
    let mut idx = vec![u32::MAX; l.wall.num_tris()];
    let mut nt = 0u32;
    for (t, &lay) in l.layered.iter().enumerate() {
        if lay {
            idx[t] = nt;
            nt += 1;
        }
    }
    let cell = |k: u32, t: u32| k * nt + idx[t as usize];
    let pt = |k: u32, v: u32| k * nv + v;

    // Triangles across each wall edge, keyed by the directed edge.
    let mut across = crate::HashMap::default();
    for (t, tri) in l.wall.tris.iter().enumerate() {
        if !l.layered[t] {
            continue;
        }
        for i in 0..3 {
            across.insert((tri[i], tri[(i + 1) % 3]), t as u32);
        }
    }

    let mut b = Builder::new(&[
        ("wall", PatchKind::Wall),
        ("layer_top", PatchKind::Patch),
        ("layer_side", PatchKind::Patch),
    ]);
    for (t, tri) in l.wall.tris.iter().enumerate() {
        if !l.layered[t] {
            continue;
        }
        let t = t as u32;
        // Wall triangles face into the prism, so the wall face is reversed.
        // On a fan triangle this face has no area, but it keeps the prism
        // closed.
        b.boundary(vec![pt(0, tri[0]), pt(0, tri[2]), pt(0, tri[1])], cell(0, t), PATCH_WALL);
        for k in 0..nl {
            let top: Vec<u32> = tri.iter().map(|&v| pt(k + 1, v)).collect();
            if k + 1 < nl {
                b.internal(top, cell(k, t), cell(k + 1, t));
            } else {
                b.boundary(top, cell(k, t), PATCH_TOP);
            }
            for i in 0..3 {
                let (p, q) = (tri[i], tri[(i + 1) % 3]);
                // [p, q, q', p'] is oriented out of t across edge p->q.
                let quad = vec![pt(k, p), pt(k, q), pt(k + 1, q), pt(k + 1, p)];
                match across.get(&(q, p)) {
                    Some(&o) if o > t => b.internal(quad, cell(k, t), cell(k, o)),
                    Some(_) => {} // emitted from the other side
                    None => b.boundary(quad, cell(k, t), PATCH_SIDE),
                }
            }
        }
    }
    b.finish(l.points.clone(), (nl * nt) as usize)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::remesh::{remesh, RemeshSettings};

    #[test]
    fn most_normal_beats_the_average() {
        // Three faces of a cube corner plus many copies of one of them: the
        // average leans towards the crowd, the most normal stays on the
        // diagonal.
        let mut ns = vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        for _ in 0..10 {
            ns.push([1.0, 0.0, 0.0]);
        }
        let n = most_normal(&ns).unwrap();
        let d = 1.0 / 3f64.sqrt();
        assert!(norm(sub(n, [d, d, d])) < 0.02, "{n:?}");
        assert!(visibility(n, &ns) > 0.56);
    }

    #[test]
    fn heights_are_geometric() {
        let h = LayerSpec { first_height: 1.0, layers: 3, growth: 2.0, offset: LayerOffset::Face }.heights();
        assert_eq!(h, vec![0.0, 1.0, 3.0, 7.0]);
    }

    #[test]
    fn sphere_layers_are_valid_prisms() {
        let p = format!("{}/tests/reference/geometries/sphere.stl.gz", env!("CARGO_MANIFEST_DIR"));
        let (s, _) = crate::stl::read_stl_gz_file(p).unwrap();
        let (wall, _) = remesh(&s, &RemeshSettings::new(0.05));
        let spec = LayerSpec { first_height: 0.004, layers: 5, growth: 1.2, offset: LayerOffset::Face };
        let (layers, rep) = grow(&wall, &spec);
        assert_eq!(rep.n_bad_prisms, 0, "{rep}");
        assert_eq!(rep.n_invisible, 0, "{rep}");
        let mesh = layer_mesh(&layers);
        let r = crate::check::check(&mesh);
        assert!(r.is_ok(), "{r}");
        assert_eq!(mesh.patches[PATCH_SIDE].size, 0);
        // Shell volume on a sphere of radius R: area * T * (1 + T/R + T^2/3R^2).
        let stack = spec.heights()[5];
        let area: f64 = (0..wall.num_tris())
            .map(|t| {
                let [a, b, c] = wall.triangle(t);
                0.5 * norm(cross(sub(b, a), sub(c, a)))
            })
            .sum();
        let r0 = 0.5;
        let expect = area * stack * (1.0 + stack / r0 + stack * stack / (3.0 * r0 * r0));
        assert!((r.total_volume / expect - 1.0).abs() < 0.01, "{} vs {expect}", r.total_volume);
    }

    #[test]
    fn cube_edges_keep_layer_thickness() {
        // Sharp convex edges: columns fan out, thickness correction keeps
        // each layer at full height above every face.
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
        let (wall, _) = remesh(&TriSurface { points: c.to_vec(), tris }, &RemeshSettings::new(0.1));
        let spec = LayerSpec { first_height: 0.01, layers: 4, growth: 1.2, offset: LayerOffset::Face };
        let (layers, rep) = grow(&wall, &spec);
        assert_eq!(rep.n_bad_prisms, 0, "{rep}");
        let r = crate::check::check(&layer_mesh(&layers));
        assert!(r.is_ok(), "{r}");
        // Every top point is at least the stack height off the cube.
        let stack = spec.heights()[4];
        let nv = layers.wall.points.len();
        assert!(rep.n_fan_columns > 0, "{rep}");
        for p in &layers.points[4 * nv..] {
            let d = (0..3).map(|i| (p[i] - 1.0).max(-p[i]).max(0.0).powi(2)).sum::<f64>().sqrt();
            assert!(d > stack * 0.999, "top point {p:?} only {d} off the cube, stack {stack}");
        }
    }

    #[test]
    fn narrow_gap_compresses_both_stacks() {
        // Two unit cubes facing each other across a 0.05 gap (x in [1, 1.05]),
        // with a 0.06 stack asked for on each: the stacks must stay on
        // their own side of the middle plane.
        fn cube(x0: f64) -> TriSurface {
            let mut points = Vec::new();
            for i in 0..8 {
                points.push([x0 + (i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64]);
            }
            let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
            let mut tris = Vec::new();
            for q in quads {
                tris.push([q[0], q[1], q[2]]);
                tris.push([q[0], q[2], q[3]]);
            }
            TriSurface { points, tris }
        }
        let (a, b) = (cube(0.0), cube(1.05));
        let n = a.points.len() as u32;
        let mut both = a;
        both.points.extend(b.points);
        both.tris.extend(b.tris.iter().map(|t| [t[0] + n, t[1] + n, t[2] + n]));
        let (wall, _) = remesh(&both, &RemeshSettings::new(0.1));
        let spec = LayerSpec { first_height: 0.01, layers: 5, growth: 1.06, offset: LayerOffset::Face };
        assert!(spec.heights()[5] > 0.05);
        let (layers, rep) = grow(&wall, &spec);
        assert!(rep.n_proximity_limited > 0, "{rep}");
        assert_eq!(rep.n_bad_prisms, 0, "{rep}");
        let nv = layers.wall.points.len();
        for v in 0..nv {
            let (p0, top) = (layers.wall.points[v], layers.points[5 * nv + v]);
            // Wall points on the facing sides stay on their side of x = 1.025.
            if (p0[0] - 1.0).abs() < 1e-9 && p0[1] > 0.1 && p0[1] < 0.9 && p0[2] > 0.1 && p0[2] < 0.9 {
                assert!(top[0] < 1.025, "stack of {p0:?} reaches {top:?}");
            }
            if (p0[0] - 1.05).abs() < 1e-9 && p0[1] > 0.1 && p0[1] < 0.9 && p0[2] > 0.1 && p0[2] < 0.9 {
                assert!(top[0] > 1.025, "stack of {p0:?} reaches {top:?}");
            }
        }
        assert!(crate::check::check(&layer_mesh(&layers)).is_ok());
    }

    /// Flow inside a channel 4 long, 1 wide and 1.25 high, a four-sided
    /// prism whose end at x = 4 is slanted by `slant` across its width: the
    /// wall remeshed at `size`, turned to face the fluid, with its parts
    /// (0 the sides, 1 the slanted end).
    fn channel(slant: f64, size: f64) -> (TriSurface, Vec<u32>) {
        let poly = [[0.0, 0.0], [4.0, 0.0], [4.0 + slant, 1.0], [0.0, 1.0]];
        let h = 1.25;
        let mut pts: Vec<[f64; 3]> = Vec::new();
        let mut tris: Vec<[u32; 3]> = Vec::new();
        let mut parts: Vec<u32> = Vec::new();
        // Normals into the channel.
        let mut add = |q: [[f64; 3]; 4], part: u32| {
            let b = pts.len() as u32;
            pts.extend(q);
            tris.push([b, b + 2, b + 1]);
            tris.push([b, b + 3, b + 2]);
            parts.extend([part, part]);
        };
        let at = |k: usize, z: f64| [poly[k % 4][0], poly[k % 4][1], z];
        add([at(0, 0.), at(3, 0.), at(2, 0.), at(1, 0.)], 0);
        add([at(0, h), at(1, h), at(2, h), at(3, h)], 0);
        for k in 0..4 {
            add([at(k, 0.), at(k + 1, 0.), at(k + 1, h), at(k, h)], if k == 1 { 1 } else { 0 });
        }
        let soup = TriSurface { points: pts, tris };
        let (mut wall, parts, rs) = crate::remesh::remesh_parts(&soup, &parts, &RemeshSettings::new(size));
        assert_eq!(rs.folds, 0);
        // The remesher turns the wall outwards; the fluid is inside.
        for t in &mut wall.tris {
            t.swap(1, 2);
        }
        (wall, parts)
    }

    #[test]
    fn concave_edges_keep_the_full_stack_however_fine_the_wall() {
        // The channel's long edges are concave, 90 deg. Columns next to
        // them lean away; if the lean comes from smoothing alone it dies
        // within a few triangles, columns cross, and the compression
        // squashes the stack along the whole edge (to an eighth of it on a
        // duct whose wall was eight triangles to a stack).
        for size in [0.06, 0.025] {
            let (wall, parts) = channel(0.0, size);
            let layered: Vec<bool> = parts.iter().map(|&p| p == 0).collect();
            let spec = LayerSpec { first_height: 0.0134, layers: 7, growth: 1.2, offset: LayerOffset::Face };
            let (lay, rep) = grow_on(&wall, &spec, &layered);
            let full = spec.heights()[7];
            let nv = lay.wall.points.len();
            // Columns on the floor, within a stack of a long edge, away
            // from the ends: their tops stand a full stack above the floor.
            let mut worst = f64::INFINITY;
            for v in 0..nv {
                let p = lay.wall.points[v];
                let near = p[1] < full || p[1] > 1.0 - full;
                if lay.column[v] && p[2].abs() < 1e-12 && near && p[0] > 0.5 && p[0] < 3.5 {
                    worst = worst.min(lay.points[7 * nv + v][2] / full);
                }
            }
            assert!(worst > 0.95, "size {size}: a column at the edge stands only {worst:.2} of the stack high\n{rep}");
        }
    }

    #[test]
    fn a_small_unlayered_inlet_makes_room_without_folds() {
        // Flow inside a channel, a four-sided prism, whose slanted end (the
        // inlet, 73 and 107 deg to its sides) has no layers: every border
        // of it carries sliding columns, and the stack is a sixth of its
        // width, so it shrinks to a rounded quadrilateral. Its vertices
        // must neither fold nor land on each other (two points at one
        // place stop the gap fill). Before the inlet was laid out afresh
        // where folded, 111 triangles stayed folded here. (With a stack of
        // a third of its width some still do: the stack is compressed
        // towards the corners, and the outline of the column tops comes
        // out far from convex.)
        let (wall, wparts) = channel(0.3, 0.045);
        let layered: Vec<bool> = wparts.iter().map(|&p| p == 0).collect();
        let spec = LayerSpec { first_height: 0.0134, layers: 7, growth: 1.2, offset: LayerOffset::Face };
        let (lay, rep) = grow_on(&wall, &spec, &layered);
        assert!(rep.n_sliding > 0, "{rep}");
        let nv = lay.wall.points.len();
        let top = |v: u32| lay.points[lay.n_layers * nv + v as usize];
        assert_eq!(rep.shrink_folds, 0, "{rep}");
        let mut seen: crate::HashMap<[u64; 3], u32> = crate::HashMap::default();
        for (t, tri) in lay.wall.tris.iter().enumerate() {
            if lay.layered[t] {
                continue;
            }
            for &v in tri {
                let at = top(v).map(f64::to_bits);
                if let Some(&w) = seen.get(&at) {
                    assert_eq!(w, v, "unlayered points {w} and {v} both at {:?}", top(v));
                }
                seen.insert(at, v);
            }
        }
    }

    #[test]
    fn a_blade_on_a_layered_plate_gets_full_fans_at_its_foot() {
        // A blade standing on a floor, both with layers: a prism whose
        // section is a narrow triangle, a knife edge of 23 deg at x = 0,
        // on a floor with that triangle cut out (closed off by a short box
        // underneath). The blade's edges end on a layered wall. The last
        // vertex of the knife edge used to keep one column for both sides
        // of the knife and the floor, seen by all three at a grazing angle
        // (0.2); now its fan opens like one on an unlayered border.
        let mut pts: Vec<[f64; 3]> = Vec::new();
        let mut tris: Vec<[u32; 3]> = Vec::new();
        let mut tri = |t: [[f64; 3]; 3]| {
            let b = pts.len() as u32;
            pts.extend(t);
            tris.push([b, b + 1, b + 2]);
        };
        let c = |x: f64, y: f64, z: f64| [x, y, z];
        let quad = |q: [[f64; 3]; 4], tri: &mut dyn FnMut([[f64; 3]; 3])| {
            tri([q[0], q[1], q[2]]);
            tri([q[0], q[2], q[3]]);
        };
        let (a, b, cc) = ([0.0, 0.0], [1.0, 0.2], [1.0, -0.2]);
        let (lo, hi, d) = (-1.5, 2.5, -0.5);
        let at = |p: [f64; 2], z: f64| c(p[0], p[1], z);
        // The blade: three sides and a top, out of it.
        quad([at(b, 0.), at(a, 0.), at(a, 1.), at(b, 1.)], &mut tri);
        quad([at(cc, 0.), at(b, 0.), at(b, 1.), at(cc, 1.)], &mut tri);
        quad([at(a, 0.), at(cc, 0.), at(cc, 1.), at(a, 1.)], &mut tri);
        tri([at(a, 1.), at(cc, 1.), at(b, 1.)]);
        // The floor round its foot, facing up.
        let (p1, p2, p3, p4) = ([lo, lo], [hi, lo], [hi, hi], [lo, hi]);
        for t in [[p1, p2, cc], [p2, b, cc], [p2, p3, b], [p3, p4, b], [p4, a, b], [p4, p1, a], [p1, cc, a]] {
            tri(t.map(|p| at(p, 0.)));
        }
        // The box underneath, closing it off.
        quad([c(lo, lo, d), c(lo, hi, d), c(hi, hi, d), c(hi, lo, d)], &mut tri);
        quad([c(lo, lo, 0.), c(lo, lo, d), c(hi, lo, d), c(hi, lo, 0.)], &mut tri);
        quad([c(hi, lo, 0.), c(hi, lo, d), c(hi, hi, d), c(hi, hi, 0.)], &mut tri);
        quad([c(hi, hi, 0.), c(hi, hi, d), c(lo, hi, d), c(lo, hi, 0.)], &mut tri);
        quad([c(lo, hi, 0.), c(lo, hi, d), c(lo, lo, d), c(lo, lo, 0.)], &mut tri);
        let soup = TriSurface { points: pts, tris };
        // Welded as it is: the remesher has its own trouble at the knife's
        // foot (folds), which is not what this is about.
        let wall = crate::remesh::weld(&soup, 1e-9);
        let spec = LayerSpec { first_height: 0.01, layers: 4, growth: 1.2, offset: LayerOffset::Face };
        let (_, rep) = grow_on(&wall, &spec, &vec![true; wall.num_tris()]);
        assert_eq!(rep.n_junctions, 3, "{rep}");
        assert_eq!(rep.n_bad_prisms, 0, "{rep}");
        assert!(rep.min_visibility > 0.4, "{rep}");
    }

    #[test]
    fn columns_slide_along_an_unlayered_floor() {
        // A unit cube standing on a 4 x 4 floor, all one closed surface:
        // floor with a square hole, cube without its bottom, and the walls
        // of a short box underneath so the whole thing is watertight. Only
        // the cube gets layers; the columns at its foot must stay in the
        // floor plane, and the floor must make room without folding.
        let mut pts: Vec<[f64; 3]> = Vec::new();
        let mut tris: Vec<[u32; 3]> = Vec::new();
        let mut parts: Vec<u32> = Vec::new();
        let add = |q: [[f64; 3]; 4], part: u32, pts: &mut Vec<[f64; 3]>, tris: &mut Vec<[u32; 3]>, parts: &mut Vec<u32>| {
            let b = pts.len() as u32;
            pts.extend(q);
            tris.push([b, b + 1, b + 2]);
            tris.push([b, b + 2, b + 3]);
            parts.extend([part, part]);
        };
        // Cube sides and top (part 0), outward normals.
        let c = |x: f64, y: f64, z: f64| [x, y, z];
        add([c(0., 0., 0.), c(1., 0., 0.), c(1., 0., 1.), c(0., 0., 1.)], 0, &mut pts, &mut tris, &mut parts);
        add([c(1., 0., 0.), c(1., 1., 0.), c(1., 1., 1.), c(1., 0., 1.)], 0, &mut pts, &mut tris, &mut parts);
        add([c(1., 1., 0.), c(0., 1., 0.), c(0., 1., 1.), c(1., 1., 1.)], 0, &mut pts, &mut tris, &mut parts);
        add([c(0., 1., 0.), c(0., 0., 0.), c(0., 0., 1.), c(0., 1., 1.)], 0, &mut pts, &mut tris, &mut parts);
        add([c(0., 0., 1.), c(1., 0., 1.), c(1., 1., 1.), c(0., 1., 1.)], 0, &mut pts, &mut tris, &mut parts);
        // Floor ring around the cube (part 1), normal +z: four trapezoids.
        let (lo, hi) = (-1.5, 2.5);
        add([c(lo, lo, 0.), c(hi, lo, 0.), c(1., 0., 0.), c(0., 0., 0.)], 1, &mut pts, &mut tris, &mut parts);
        add([c(hi, lo, 0.), c(hi, hi, 0.), c(1., 1., 0.), c(1., 0., 0.)], 1, &mut pts, &mut tris, &mut parts);
        add([c(hi, hi, 0.), c(lo, hi, 0.), c(0., 1., 0.), c(1., 1., 0.)], 1, &mut pts, &mut tris, &mut parts);
        add([c(lo, hi, 0.), c(lo, lo, 0.), c(0., 0., 0.), c(0., 1., 0.)], 1, &mut pts, &mut tris, &mut parts);
        // Short box under the floor to close it (part 1 as well).
        let d = -0.5;
        add([c(lo, lo, d), c(lo, hi, d), c(hi, hi, d), c(hi, lo, d)], 1, &mut pts, &mut tris, &mut parts);
        add([c(lo, lo, 0.), c(lo, lo, d), c(hi, lo, d), c(hi, lo, 0.)], 1, &mut pts, &mut tris, &mut parts);
        add([c(hi, lo, 0.), c(hi, lo, d), c(hi, hi, d), c(hi, hi, 0.)], 1, &mut pts, &mut tris, &mut parts);
        add([c(hi, hi, 0.), c(hi, hi, d), c(lo, hi, d), c(lo, hi, 0.)], 1, &mut pts, &mut tris, &mut parts);
        add([c(lo, hi, 0.), c(lo, hi, d), c(lo, lo, d), c(lo, lo, 0.)], 1, &mut pts, &mut tris, &mut parts);
        let soup = TriSurface { points: pts, tris };
        let (wall, wparts, rs) = crate::remesh::remesh_parts(&soup, &parts, &RemeshSettings::new(0.1));
        assert_eq!(rs.folds, 0);
        let layered: Vec<bool> = wparts.iter().map(|&p| p == 0).collect();
        let spec = LayerSpec { first_height: 0.02, layers: 4, growth: 1.2, offset: LayerOffset::Face };
        let (lay, rep) = grow_on(&wall, &spec, &layered);
        assert!(rep.n_sliding > 0, "{rep}");
        assert_eq!(rep.n_bad_prisms, 0, "{rep}");
        assert_eq!(rep.shrink_folds, 0, "{rep}");
        let nv = lay.wall.points.len();
        for v in 0..nv {
            let on_floor = lay.layered.iter().zip(&lay.wall.tris).any(|(&l, t)| !l && t.contains(&(v as u32)));
            if lay.column[v] && wall.points[lay.origin_vertex[v] as usize][2].abs() < 1e-12 && on_floor {
                // A column at the cube's foot ends on the floor, outside the cube.
                let top = lay.points[4 * nv + v];
                assert!(top[2].abs() < 1e-12, "column of {:?} leaves the floor: {top:?}", lay.wall.points[v]);
                assert!(top[0] < -1e-6 || top[0] > 1.0 + 1e-6 || top[1] < -1e-6 || top[1] > 1.0 + 1e-6, "{top:?}");
            }
        }
    }

    #[test]
    fn layer_offset_names() {
        assert_eq!("face".parse::<LayerOffset>(), Ok(LayerOffset::Face));
        assert_eq!("node".parse::<LayerOffset>(), Ok(LayerOffset::Node));
        assert_eq!("smooth".parse::<LayerOffset>(), Ok(LayerOffset::Smooth));
        assert_eq!("auto".parse::<LayerOffset>(), Ok(LayerOffset::Auto));
        assert!("sideways".parse::<LayerOffset>().is_err());
    }

    #[test]
    fn crossing_tops_are_found() {
        // Two wall triangles far apart whose tops (given directly) cross:
        // one flat at z = 0, one standing up through it.
        let wall = TriSurface {
            points: vec![[0.0; 3]; 6],
            tris: vec![[0, 1, 2], [3, 4, 5]],
        };
        let flat = [[-1.0, -1.0, 0.0], [1.0, -1.0, 0.0], [0.0, 1.0, 0.0]];
        let up = [[0.0, 0.0, -1.0], [0.0, 0.5, 1.0], [0.0, -0.5, 1.0]];
        let mut top: Vec<[f64; 3]> = flat.to_vec();
        top.extend(up);
        let mut hit = top_crossings(&wall, &[true, true], &top);
        hit.sort_unstable();
        assert_eq!(hit, vec![0, 1, 2, 3, 4, 5]);
        // Lifted clear of the flat one: no crossing.
        let clear: Vec<[f64; 3]> = flat.iter().copied().chain(up.iter().map(|p| [p[0], p[1], p[2] + 2.0])).collect();
        assert!(top_crossings(&wall, &[true, true], &clear).is_empty());
        // Only layered triangles count.
        assert!(top_crossings(&wall, &[true, false], &top).is_empty());
    }

    #[test]
    fn l_prism_smooth_layers_are_valid() {
        // An L-shaped prism: a concave edge along its inner corner, where
        // face offset crowds the columns. Smooth offset keeps them valid,
        // and the top does not cross itself.
        let l = [[0.0, 0.0], [2.0, 0.0], [2.0, 0.5], [0.5, 0.5], [0.5, 2.0], [0.0, 2.0]];
        let mut points: Vec<[f64; 3]> = Vec::new();
        for z in [0.0, 1.0] {
            points.extend(l.iter().map(|p| [p[0], p[1], z]));
        }
        let mut tris: Vec<[u32; 3]> = Vec::new();
        for k in 0..6u32 {
            let (a, b) = (k, (k + 1) % 6);
            tris.push([a, b, b + 6]);
            tris.push([a, b + 6, a + 6]);
        }
        // Caps, split at the inner corner (3) into convex pieces.
        for t in [[0u32, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5]] {
            tris.push([t[0] + 6, t[1] + 6, t[2] + 6]);
            tris.push([t[0], t[2], t[1]]);
        }
        let (wall, _) = remesh(&TriSurface { points, tris }, &RemeshSettings::new(0.08));
        for offset in [LayerOffset::Smooth, LayerOffset::Face, LayerOffset::Node] {
            let spec = LayerSpec { first_height: 0.01, layers: 5, growth: 1.2, offset };
            let (layers, rep) = grow(&wall, &spec);
            assert_eq!(rep.n_bad_prisms, 0, "{offset:?}: {rep}");
            assert_eq!(rep.n_top_crossings, 0, "{offset:?}: {rep}");
            assert!(crate::check::check(&layer_mesh(&layers)).is_ok(), "{offset:?}");
        }
    }

    #[test]
    fn first_height_field_decouples_h1_from_smooth_stack_top() {
        let p = format!("{}/tests/reference/geometries/sphere.stl.gz", env!("CARGO_MANIFEST_DIR"));
        let (s, _) = crate::stl::read_stl_gz_file(p).unwrap();
        let (wall, _) = remesh(&s, &RemeshSettings::new(0.08));
        let spec = LayerSpec { first_height: 0.004, layers: 10, growth: 1.15, offset: LayerOffset::Node };
        let full = spec.heights()[spec.layers as usize];
        let bb = wall.bbox().unwrap();
        let cx = bb.center()[0];
        let band = 0.2 * bb.size();
        // Higher shear on the +x hemisphere (half the first-layer height).
        let fh = |p: [f64; 3]| if p[0] > cx { 0.002 } else { 0.004 };
        let (layers, rep) = grow_on_first_height(&wall, &spec, &vec![true; wall.num_tris()], &fh);
        assert_eq!(rep.n_bad_prisms, 0, "{rep}");
        assert_eq!(rep.n_top_crossings, 0, "{rep}");
        assert!(crate::check::check(&layer_mesh(&layers)).is_ok());

        let nv = layers.wall.points.len();
        let mut high_shear_h1 = Vec::new();
        let mut low_shear_h1 = Vec::new();
        for v in 0..nv {
            let p0 = layers.points[v];
            let p1 = layers.points[nv + v];
            let pt = layers.points[layers.n_layers * nv + v];
            let h1 = norm(sub(p1, p0));
            let stack = norm(sub(pt, p0));
            // Outer stack height stays at full thickness on both hemispheres!
            assert!((stack - full).abs() < 1e-4, "stack {stack} != full {full}");
            if p0[0] > cx + band {
                high_shear_h1.push(h1);
            } else if p0[0] < cx - band {
                low_shear_h1.push(h1);
            }
        }
        assert!(!high_shear_h1.is_empty() && !low_shear_h1.is_empty());
        let mean = |xs: &[f64]| xs.iter().sum::<f64>() / xs.len() as f64;
        assert!((mean(&high_shear_h1) - 0.002).abs() < 2e-4, "high shear h1 {:?}", mean(&high_shear_h1));
        assert!((mean(&low_shear_h1) - 0.004).abs() < 2e-4, "low shear h1 {:?}", mean(&low_shear_h1));
    }

    #[test]
    fn staged_layer_enforces_wall_function_log_law_floor() {
        let band = LayerBand::for_yplus(160.0);
        // Nominal h1 = 4 mm (at y+ = 160) -> hard floor h1_min = 1 mm (at y+ = 40).
        // Even if local nose δ99 asks for a tiny 2 mm total stack across 4 layers,
        // wall functions MUST keep h1 >= 1 mm (achieved >= 4 mm, r = 1.0) rather
        // than crushing layer 1 into the buffer layer (y+ < 30).
        let (r, achieved) = solve_staged_layer(0.004, 0.002, 4, band, MAX_LOCAL_GROWTH, 0.030);
        let h1_actual = achieved / geom_sum(4, r);
        assert!((r - 1.0).abs() < 1e-9, "expected r=1.0, got {r}");
        assert!(h1_actual >= 0.001 - 1e-9, "h1 {h1_actual} violated y_min=40 floor (0.001 m)");
        assert!((achieved - 0.004).abs() < 1e-9, "expected achieved >= N*h1_min (0.004 m), got {achieved}");
    }

}
