//! Fans of layer columns round convex sharp edges.
//!
//! One column per wall vertex cannot follow a sharp trailing edge: the
//! only direction both sides can see is the bisector, almost in line with
//! the faces, and the cells next to the edge come out sheared flat. So,
//! before the layers grow, every vertex on a convex sharp edge is split
//! into copies at the same place: one per side of the edge (each grows
//! straight off its own faces) and a few in between whose directions fan
//! round the edge, one per `FAN_STEP` of turn. Strips of triangles join
//! the copies along each sharp edge. They have no area on the wall, but
//! lifted they cover the rounded-off layer top, and their prisms are the
//! wedge cells of the fan.
//!
//! Special places:
//!
//! - A vertex where three or more sharp convex edges meet (a box corner)
//!   gets one more copy in the middle, and a cap of triangles from it to
//!   the fans around.
//! - Where a sharp edge ends on a smooth surface (a trailing edge running
//!   into a rounded tip), the last vertex is not split; the strip narrows
//!   down to it.
//! - Where a sharp edge ends on the border to a part without layers (a
//!   trailing edge on a symmetry plane), the copies lie on that border, and
//!   the unlayered triangles get a fan of their own to close the gap: the
//!   columns slide along the unlayered part and pull it with them.

use crate::geom::{add, dot, norm, normalize, scale, sub};
use crate::stl::TriSurface;
use crate::HashMap;

/// Largest turn between two neighbouring columns of a fan.
const FAN_STEP_DEG: f64 = 40.0;
/// How far a fan may open per vertex away from the end of its edge: a
/// trailing edge that runs into a rounded tip narrows gradually instead of
/// collapsing to one column at the last vertex.
const TAPER_DEG: f64 = 40.0;
/// Edges sharper than this get fans (same threshold as the wall features
/// of the remesher and the dual).
const FAN_EDGE_ANGLE_DEG: f64 = 45.0;

/// How a wall vertex gets its growth direction.
#[derive(Clone, Debug, PartialEq)]
pub enum Copy {
    /// From its own faces, as usual.
    Wall,
    /// Part of the way, `t`, from the direction of copy `from` to that of
    /// copy `to`.
    Fan { from: u32, to: u32, t: f64 },
    /// The middle of the fans at a corner: the mean of the directions of
    /// these copies.
    Cap(Vec<u32>),
}

/// A wall with its convex sharp edges opened up into fans.
pub struct Split {
    pub wall: TriSurface,
    pub layered: Vec<bool>,
    /// The original vertex of every vertex (itself for most).
    pub origin_vertex: Vec<u32>,
    /// The original triangle every triangle stands in for: itself, or one
    /// next to the fan for the zero-area ones (for its part and normal).
    pub origin_tri: Vec<u32>,
    /// Zero-area triangles: strips, caps and the closing fans on unlayered
    /// parts.
    pub fan_tri: Vec<bool>,
    /// The other half of a strip quad (two triangles sharing a diagonal),
    /// or `u32::MAX`. The dual treats the pair as one quad: a face across
    /// the diagonal of such a long thin quad would be badly skewed.
    pub partner: Vec<u32>,
    pub copy: Vec<Copy>,
    /// Fans near the end of their edge: (side copy, side copy, widest
    /// turn allowed between them). The two sides lean in towards each
    /// other as far as needed.
    pub taper: Vec<(u32, u32, f64)>,
    /// Ends of sharp edges standing on a layered wall (a blade's foot),
    /// opened like border ends.
    pub junctions: usize,
}

impl Split {
    /// No fans at all: the wall as it is.
    pub fn none(wall: &TriSurface, layered: &[bool]) -> Split {
        Split {
            wall: wall.clone(),
            layered: layered.to_vec(),
            origin_vertex: (0..wall.points.len() as u32).collect(),
            origin_tri: (0..wall.num_tris() as u32).collect(),
            fan_tri: vec![false; wall.num_tris()],
            partner: vec![u32::MAX; wall.num_tris()],
            copy: vec![Copy::Wall; wall.points.len()],
            taper: Vec::new(),
            junctions: 0,
        }
    }
}

fn sorted2(a: u32, b: u32) -> (u32, u32) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

fn third(t: [u32; 3], a: u32, b: u32) -> u32 {
    *t.iter().find(|&&x| x != a && x != b).unwrap()
}

/// `t` rotated to start at `v`: (v, x, y).
fn at(t: [u32; 3], v: u32) -> (u32, u32) {
    let i = t.iter().position(|&x| x == v).unwrap();
    (t[(i + 1) % 3], t[(i + 2) % 3])
}

/// Triangles (x, y, t) around a vertex in order, each y the next x.
/// Returns the order and whether it closes. `None` if they do not form a
/// single fan (a non-manifold vertex: left alone).
fn order(tris: &[(u32, u32, u32)]) -> Option<(Vec<usize>, bool)> {
    let mut by_x: HashMap<u32, usize> = HashMap::default();
    for (i, &(x, _, _)) in tris.iter().enumerate() {
        if by_x.insert(x, i).is_some() {
            return None;
        }
    }
    let ys: crate::HashSet<u32> = tris.iter().map(|t| t.1).collect();
    let start = (0..tris.len()).find(|&i| !ys.contains(&tris[i].0));
    let closed = start.is_none();
    let mut out = vec![start.unwrap_or(0)];
    loop {
        let cur = *out.last().unwrap();
        match by_x.get(&tris[cur].1) {
            Some(&n) if n == out[0] => break,
            Some(&n) => {
                if out.len() > tris.len() {
                    return None;
                }
                out.push(n);
            }
            None => break,
        }
    }
    (out.len() == tris.len()).then_some((out, closed))
}

fn slerp(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    let ang = slerp_angle(a, b);
    if ang < 1e-9 || ang.sin() < 1e-9 {
        return normalize(add(scale(a, 1.0 - t), scale(b, t))).unwrap_or(a);
    }
    let (wa, wb) = (((1.0 - t) * ang).sin() / ang.sin(), (t * ang).sin() / ang.sin());
    normalize(add(scale(a, wa), scale(b, wb))).unwrap_or(a)
}

fn slerp_angle(a: [f64; 3], b: [f64; 3]) -> f64 {
    dot(a, b).clamp(-1.0, 1.0).acos()
}

/// Open up the convex sharp edges between layered triangles of `wall`.
/// `stack`: the height of the layers. A sharp edge shorter than that
/// ending on a wall is a crease of the surface rather than a blade, and is
/// not opened at its foot.
pub fn split(wall: &TriSurface, layered: &[bool], stack: f64) -> Split {
    let nv = wall.points.len();
    let nt = wall.num_tris();
    let p = |v: u32| wall.points[v as usize];
    let fnorm: Vec<Option<[f64; 3]>> = (0..nt).map(|t| wall.normal(t)).collect();

    let mut edge_tris: HashMap<(u32, u32), Vec<u32>> = HashMap::default();
    for (t, tri) in wall.tris.iter().enumerate() {
        for k in 0..3 {
            edge_tris.entry(sorted2(tri[k], tri[(k + 1) % 3])).or_default().push(t as u32);
        }
    }
    let cos_fan = FAN_EDGE_ANGLE_DEG.to_radians().cos();
    let mut fan_edge: crate::HashSet<(u32, u32)> = crate::HashSet::default();
    for (&(a, b), ts) in &edge_tris {
        if ts.len() != 2 || !layered[ts[0] as usize] || !layered[ts[1] as usize] {
            continue;
        }
        let (Some(n0), Some(n1)) = (fnorm[ts[0] as usize], fnorm[ts[1] as usize]) else { continue };
        if dot(n0, n1) >= cos_fan {
            continue;
        }
        // Convex: the far corner of one face lies behind the other.
        let far = third(wall.tris[ts[1] as usize], a, b);
        if dot(n0, sub(p(far), p(a))) < 0.0 {
            fan_edge.insert((a, b));
        }
    }
    if fan_edge.is_empty() {
        return Split::none(wall, layered);
    }

    // Layered triangles around every vertex, rotated to it.
    let mut around: Vec<Vec<(u32, u32, u32)>> = vec![Vec::new(); nv];
    for (t, tri) in wall.tris.iter().enumerate() {
        if layered[t] {
            for &v in tri {
                let (x, y) = at(*tri, v);
                around[v as usize].push((x, y, t as u32));
            }
        }
    }

    // A sharp edge that ends on a layered wall across concave edges (a
    // blade standing on a wall, the edge of a post on a plate) does not end
    // on a smooth surface: one column cannot serve both sides of the blade
    // and the wall (it would lean out sideways, seen at a grazing angle by
    // all three). The wall's triangles at the end are taken out of the
    // vertex's fan, which so opens like one on the border to an unlayered
    // part: the end gets a full chain of copies round the blade, and the
    // wall's triangles go to them with layered wedges between (see the
    // border vertices below). The wall is what lies beyond the first
    // concave edge either way round from the blade's edge. A blade's edge
    // runs on for at least a stack; shorter sharp creases (an iso-surface
    // round a post's foot) keep the plain end.
    let concave = |t0: u32, t1: u32, a: u32, b: u32| {
        let (Some(n0), Some(n1)) = (fnorm[t0 as usize], fnorm[t1 as usize]) else { return false };
        let far = third(wall.tris[t1 as usize], a, b);
        dot(n0, n1) < cos_fan && dot(n0, sub(p(far), p(a))) > 0.0
    };
    let mut sharp_nb: HashMap<u32, Vec<u32>> = HashMap::default();
    for &(a, b) in &fan_edge {
        sharp_nb.entry(a).or_default().push(b);
        sharp_nb.entry(b).or_default().push(a);
    }
    // How far the sharp edge runs on from v towards w.
    let run = |v: u32, w: u32| {
        let (mut prev, mut cur, mut length) = (v, w, norm(sub(p(w), p(v))));
        while let Some(nb) = sharp_nb.get(&cur) {
            if nb.len() != 2 || length >= stack {
                break;
            }
            let next = if nb[0] == prev { nb[1] } else { nb[0] };
            length += norm(sub(p(next), p(cur)));
            (prev, cur) = (cur, next);
        }
        length
    };
    let mut junction_wall: crate::HashSet<(u32, u32)> = crate::HashSet::default();
    for v in 0..nv as u32 {
        let tris = &around[v as usize];
        let fans: Vec<usize> = (0..tris.len()).filter(|&i| fan_edge.contains(&sorted2(v, tris[i].0))).collect();
        if fans.len() != 1 || run(v, tris[fans[0]].0) < stack {
            continue;
        }
        let Some((mut ord, true)) = order(tris) else { continue };
        // From just after the blade's edge round to just before it.
        let s0 = ord.iter().position(|&i| i == fans[0]).unwrap();
        ord.rotate_left(s0);
        let k = ord.len();
        let bend = |j: usize| {
            let (x, y) = (tris[ord[j]], tris[ord[j + 1]]);
            concave(x.2, y.2, v, x.1)
        };
        let (Some(first), Some(last)) = ((0..k - 1).find(|&j| bend(j)), (0..k - 1).rev().find(|&j| bend(j))) else {
            continue;
        };
        if first >= last {
            continue;
        }
        for &i in &ord[first + 1..=last] {
            junction_wall.insert((v, tris[i].2));
        }
    }
    for &(v, t) in &junction_wall {
        around[v as usize].retain(|&(_, _, u)| u != t);
    }

    let mut out = Split::none(wall, layered);
    out.junctions = junction_wall.iter().map(|&(v, _)| v).collect::<crate::HashSet<u32>>().len();
    let new_copy = |out: &mut Split, v: u32, kind: Copy| -> u32 {
        out.wall.points.push(wall.points[v as usize]);
        out.origin_vertex.push(v);
        out.copy.push(kind);
        (out.wall.points.len() - 1) as u32
    };
    // Copy of vertex v used by layered triangle t.
    let mut copy_in: HashMap<(u32, u32), u32> = HashMap::default();
    // Per (vertex, spoke) of a fan edge: the copies from the side before
    // the spoke (in fan order) to the side after it.
    let mut chain_at: HashMap<(u32, u32), Vec<u32>> = HashMap::default();
    // Split border vertices: the chain from the first sector to the last,
    // and the layered triangles at its two ends.
    let mut border: Vec<(u32, Vec<u32>, u32, u32)> = Vec::new();
    // Closed vertices with three or more sectors need a cap.
    let mut capped: Vec<(u32, Vec<u32>)> = Vec::new();
    // Rough growth direction of every copy, before smoothing.
    let mut dir: HashMap<u32, [f64; 3]> = HashMap::default();

    // Hops along sharp edges to the nearest end of one on a smooth
    // surface (a closed fan with a single sharp edge).
    let mut fan_nb: HashMap<u32, Vec<u32>> = HashMap::default();
    for &(a, b) in &fan_edge {
        fan_nb.entry(a).or_default().push(b);
        fan_nb.entry(b).or_default().push(a);
    }
    let mut hops: HashMap<u32, usize> = HashMap::default();
    let mut front: Vec<u32> = Vec::new();
    for (&v, nb) in &fan_nb {
        if nb.len() == 1 && order(&around[v as usize]).is_some_and(|(_, closed)| closed) {
            hops.insert(v, 0);
            front.push(v);
        }
    }
    front.sort_unstable();
    while !front.is_empty() {
        let mut next = Vec::new();
        for v in front {
            let d = hops[&v] + 1;
            for &w in &fan_nb[&v] {
                if !hops.contains_key(&w) {
                    hops.insert(w, d);
                    next.push(w);
                }
            }
        }
        next.sort_unstable();
        front = next;
    }

    for v in 0..nv as u32 {
        let tris = &around[v as usize];
        let n_fan = tris.iter().filter(|&&(x, _, _)| fan_edge.contains(&sorted2(v, x))).count();
        if n_fan == 0 {
            continue;
        }
        let Some((mut ord, closed)) = order(tris) else { continue };
        if closed && n_fan < 2 {
            // The end of a sharp edge on a smooth surface: the strip
            // narrows down to this vertex.
            continue;
        }
        let is_fan = |i: usize| fan_edge.contains(&sorted2(v, tris[i].0));
        if closed {
            let s0 = ord.iter().position(|&i| is_fan(i)).unwrap();
            ord.rotate_left(s0);
        }
        let mut sectors: Vec<Vec<usize>> = Vec::new();
        for (j, &i) in ord.iter().enumerate() {
            if j == 0 || is_fan(i) {
                sectors.push(Vec::new());
            }
            sectors.last_mut().unwrap().push(i);
        }
        let sector_copy: Vec<u32> = (0..sectors.len())
            .map(|s| if s == 0 { v } else { new_copy(&mut out, v, Copy::Wall) })
            .collect();
        let sector_n: Vec<[f64; 3]> = sectors
            .iter()
            .map(|sec| {
                let ns: Vec<[f64; 3]> = sec.iter().filter_map(|&i| fnorm[tris[i].2 as usize]).collect();
                crate::layers::most_normal(&ns).unwrap_or([0.0, 0.0, 1.0])
            })
            .collect();
        for (s, sec) in sectors.iter().enumerate() {
            dir.insert(sector_copy[s], sector_n[s]);
            for &i in sec {
                copy_in.insert((v, tris[i].2), sector_copy[s]);
            }
        }
        // A chain across the spoke at the start of every sector but the
        // first of an open fan.
        let ns = sectors.len();
        let mut chains: Vec<Vec<u32>> = Vec::new();
        for s in 0..ns {
            if !closed && s == 0 {
                continue;
            }
            let before = (s + ns - 1) % ns;
            let spoke = tris[sectors[s][0]].0;
            let chain = if closed && ns == 2 && s == 1 {
                // Two sectors: the second spoke runs through the same fan.
                let mut c = chains[0].clone();
                c.reverse();
                c
            } else {
                let mut turn = slerp_angle(sector_n[before], sector_n[s]);
                let (from, to) = (sector_copy[before], sector_copy[s]);
                if let Some(&d) = hops.get(&v) {
                    let widest = d as f64 * TAPER_DEG.to_radians();
                    if widest < turn {
                        out.taper.push((from, to, widest));
                        turn = widest;
                    }
                }
                let m = ((turn / FAN_STEP_DEG.to_radians()).ceil() as usize).max(1);
                let mut c = vec![from];
                for j in 1..m {
                    let t = j as f64 / m as f64;
                    let f = new_copy(&mut out, v, Copy::Fan { from, to, t });
                    dir.insert(f, slerp(sector_n[before], sector_n[s], t));
                    c.push(f);
                }
                c.push(to);
                c
            };
            chain_at.insert((v, spoke), chain.clone());
            chains.push(chain);
        }
        if !closed {
            let first_spoke = tris[ord[0]].2;
            let last_spoke = tris[*ord.last().unwrap()].2;
            let mut all = vec![sector_copy[0]];
            for c in &chains {
                all.extend_from_slice(&c[1..]);
            }
            border.push((v, all, first_spoke, last_spoke));
        } else if ns >= 3 {
            capped.push((v, sector_copy.clone()));
        }
    }

    // Layered triangles onto their copies.
    for (t, tri) in out.wall.tris.iter_mut().enumerate() {
        if !layered[t] {
            continue;
        }
        for v in tri.iter_mut() {
            if let Some(&c) = copy_in.get(&(*v, t as u32)) {
                *v = c;
            }
        }
    }

    let push_tri = |out: &mut Split, tri: [u32; 3], layered: bool, origin: u32| {
        out.wall.tris.push(tri);
        out.layered.push(layered);
        out.origin_tri.push(origin);
        out.fan_tri.push(true);
        out.partner.push(u32::MAX);
    };

    // Strips along every fan edge, from the copies on the side of t0 (which
    // runs a -> b) to those on the side of t1.
    let mut keys: Vec<(u32, u32)> = fan_edge.iter().copied().collect();
    keys.sort_unstable();
    for (a, b) in keys {
        let ts = &edge_tris[&(a, b)];
        let (t0, t1) = if at(wall.tris[ts[0] as usize], a).0 == b { (ts[0], ts[1]) } else { (ts[1], ts[0]) };
        // At a, t0 = (a, b, .) comes right after the spoke b: walk the
        // chain backwards. At b, t0 = (b, ., a) comes right before it.
        let chain_a = match chain_at.get(&(a, b)) {
            Some(c) => c.iter().rev().copied().collect(),
            None => vec![copy_in.get(&(a, t0)).copied().unwrap_or(a)],
        };
        let chain_b = match chain_at.get(&(b, a)) {
            Some(c) => c.clone(),
            None => vec![copy_in.get(&(b, t0)).copied().unwrap_or(b)],
        };
        let (m, n) = (chain_a.len() - 1, chain_b.len() - 1);
        let (mut i, mut j) = (0, 0);
        // Whether the last triangle advanced along a (and could start a
        // quad with the next one advancing along b).
        let mut open_quad: Option<u32> = None;
        while i < n || j < m {
            let advance_a = j < m && (i == n || (j + 1) * n <= (i + 1) * m);
            let t = out.wall.tris.len() as u32;
            if advance_a {
                push_tri(&mut out, [chain_b[i], chain_a[j], chain_a[j + 1]], true, t0);
                j += 1;
                open_quad = Some(t);
            } else {
                push_tri(&mut out, [chain_b[i], chain_a[j], chain_b[i + 1]], true, t0);
                i += 1;
                if let Some(q) = open_quad.take() {
                    out.partner[q as usize] = t;
                    out.partner[t as usize] = q;
                }
            }
        }
        let _ = t1;
    }

    // Caps at corners: every chain edge used by one strip only gets a
    // triangle to the middle copy.
    for (v, sector_copy) in capped {
        let centre = new_copy(&mut out, v, Copy::Cap(sector_copy));
        let first_fan = nt;
        let mut directed: crate::HashSet<(u32, u32)> = crate::HashSet::default();
        for tri in &out.wall.tris[first_fan..] {
            for k in 0..3 {
                let (x, y) = (tri[k], tri[(k + 1) % 3]);
                if out.origin_vertex[x as usize] == v && out.origin_vertex[y as usize] == v {
                    directed.insert((x, y));
                }
            }
        }
        let mut open: Vec<(u32, u32)> = directed.iter().copied().filter(|&(x, y)| !directed.contains(&(y, x))).collect();
        open.sort_unstable();
        let origin = around[v as usize][0].2;
        for (x, y) in open {
            push_tri(&mut out, [y, x, centre], true, origin);
        }
    }

    // Border vertices: the gap between the first and the last copy on the
    // unlayered side is closed by zero-area triangles from each edge of
    // the chain to the unlayered neighbour lying most in its direction
    // (one neighbour for all of them would have to lie far out to see the
    // whole fan). The unlayered triangles in between go to the copy whose
    // turn it is.
    let mut junction_wedge: crate::HashSet<u32> = crate::HashSet::default();
    for (v, chain, first_tri, last_tri) in border {
        // Read the triangles as they are now: neighbours may have been
        // split already, and their closing triangles may run to v.
        let first_spoke = at(out.wall.tris[first_tri as usize], chain[0]).0;
        let last_spoke = at(out.wall.tris[last_tri as usize], *chain.last().unwrap()).1;
        // At the end of a blade on a wall, the wall's triangles stand in
        // for the unlayered ones (with the wedges closing earlier ends).
        let junction = junction_wall.iter().any(|&(u, _)| u == v);
        let unl: Vec<(u32, u32, u32)> = (0..out.wall.num_tris())
            .filter(|&t| {
                let others = if junction {
                    junction_wall.contains(&(v, t as u32)) || junction_wedge.contains(&(t as u32))
                } else {
                    !out.layered[t]
                };
                others && out.wall.tris[t].contains(&v)
            })
            .map(|t| {
                let (x, y) = at(out.wall.tris[t], v);
                (x, y, t as u32)
            })
            .collect();
        let unl = &unl;
        let Some((ord, closed)) = order(unl) else { continue };
        if closed || unl.is_empty() {
            continue;
        }
        // Spokes from the one next to the last sector round to the one
        // next to the first.
        let mut spokes: Vec<u32> = ord.iter().map(|&i| unl[i].0).collect();
        spokes.push(unl[*ord.last().unwrap()].1);
        // The same neighbours as on the layered side (which may already
        // be copies of them).
        let o = |x: u32| out.origin_vertex[x as usize];
        if o(spokes[0]) != o(last_spoke) || o(*spokes.last().unwrap()) != o(first_spoke) {
            continue;
        }
        let toward: Vec<[f64; 3]> = spokes.iter().map(|&x| normalize(sub(p(o(x)), p(v))).unwrap_or([0.0; 3])).collect();
        // Chain edges from the last copy back to the first, each with the
        // spoke it closes on, never going back.
        let mut at_spoke: Vec<Vec<(u32, u32)>> = vec![Vec::new(); spokes.len()];
        let mut lo = 0;
        for j in (1..chain.len()).rev() {
            let (x, y) = (chain[j], chain[j - 1]);
            let d = normalize(add(dir[&x], dir[&y])).unwrap_or(dir[&x]);
            let best = (lo..spokes.len())
                .max_by(|&a, &b| dot(toward[a], d).partial_cmp(&dot(toward[b], d)).unwrap())
                .unwrap();
            lo = best;
            at_spoke[best].push((x, y));
        }
        // The strips hold each chain edge one way round; the closing
        // triangles hold it the other.
        let mut directed: crate::HashSet<(u32, u32)> = crate::HashSet::default();
        for tri in &out.wall.tris[nt..] {
            for k in 0..3 {
                directed.insert((tri[k], tri[(k + 1) % 3]));
            }
        }
        let mut cur = chain.len() - 1;
        for (k, closing) in at_spoke.iter().enumerate() {
            let origin = out.origin_tri[unl[ord[k.min(ord.len() - 1)]].2 as usize];
            for &(x, y) in closing {
                let (a, b) = if directed.contains(&(x, y)) { (x, y) } else { (y, x) };
                if junction {
                    junction_wedge.insert(out.wall.tris.len() as u32);
                }
                push_tri(&mut out, [b, a, spokes[k]], junction, origin);
                cur -= 1;
            }
            if k < ord.len() {
                let t = unl[ord[k]].2 as usize;
                for c in out.wall.tris[t].iter_mut() {
                    if *c == v {
                        *c = chain[cur];
                    }
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every directed edge once, and its reverse once (closed surface).
    fn assert_closed_manifold(s: &TriSurface) {
        let mut seen: crate::HashSet<(u32, u32)> = crate::HashSet::default();
        for t in &s.tris {
            for k in 0..3 {
                assert!(seen.insert((t[k], t[(k + 1) % 3])), "edge {:?} twice", (t[k], t[(k + 1) % 3]));
            }
        }
        for &(a, b) in &seen {
            assert!(seen.contains(&(b, a)), "edge {a}-{b} open");
        }
    }

    fn cube() -> TriSurface {
        let mut points = Vec::new();
        for i in 0..8 {
            points.push([(i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64]);
        }
        // Outward normals.
        let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
        let mut tris = Vec::new();
        for q in quads {
            tris.push([q[0], q[1], q[2]]);
            tris.push([q[0], q[2], q[3]]);
        }
        TriSurface { points, tris }
    }

    #[test]
    fn a_trailing_edge_on_a_plate_gets_a_neighbour_behind_it() {
        // A wedge (layered) with a sharp edge along z at the origin,
        // pointing along +x, standing on a plate z = 0 (unlayered) whose
        // only points beside the tip lie at +-73 degrees from +x.
        let v = 0;
        let points = vec![
            [0.0, 0.0, 0.0],  // 0 tip
            [0.0, 0.0, 1.0],  // 1 top of the edge
            [-1.0, 0.2, 0.0], // 2 upper side
            [-1.0, -0.2, 0.0], // 3 lower side
            [0.3, 1.0, 0.0],  // 4
            [0.3, -1.0, 0.0], // 5
            [1.0, 0.0, 0.0],  // 6
        ];
        let tris = vec![
            [0, 2, 1], // wedge, upper face
            [0, 1, 3], // wedge, lower face
            [0, 5, 4], // plate, counterclockwise seen from +z
            [5, 6, 4],
            [0, 4, 2],
            [0, 3, 5],
        ];
        let mut wall = TriSurface { points, tris };
        let layered = vec![true, true, false, false, false, false];
        let mut parts = vec![1, 1, 0, 0, 0, 0];
        let n = room_behind_fans(&mut wall, &mut parts, &layered);
        assert_eq!(n, 1);
        assert_eq!(wall.num_tris(), 8);
        assert_eq!(parts.len(), 8);
        let w = wall.points.len() - 1;
        assert!((wall.points[w][0] - 0.3).abs() < 1e-12 && wall.points[w][1].abs() < 1e-12);
        // The plate still faces +z everywhere and the tip has a neighbour
        // straight behind it.
        for t in (0..wall.num_tris()).filter(|&t| parts[t] == 0) {
            assert!(wall.normal(t).unwrap()[2] > 0.99, "triangle {t} {:?}", wall.tris[t]);
        }
        assert!(wall.tris.iter().any(|t| t.contains(&(v as u32)) && t.contains(&(w as u32))));
        // A second call finds nothing more to do.
        assert_eq!(room_behind_fans(&mut wall, &mut parts, &[layered.clone(), vec![false, false]].concat()), 0);
    }

    #[test]
    fn cube_opens_into_a_closed_rounded_box() {
        let c = cube();
        let s = split(&c, &vec![true; c.num_tris()], 0.1);
        assert_closed_manifold(&s.wall);
        // Every corner: three sides, a cap centre, and fan copies.
        let caps = s.copy.iter().filter(|k| matches!(k, Copy::Cap(_))).count();
        assert_eq!(caps, 8);
        let real: Vec<usize> = (0..s.wall.num_tris()).filter(|&t| !s.fan_tri[t]).collect();
        assert_eq!(real.len(), 12);
        for (t, tri) in s.wall.tris.iter().enumerate() {
            let pos = tri.map(|v| s.wall.points[v as usize]);
            let area = crate::geom::norm(crate::geom::cross(sub(pos[1], pos[0]), sub(pos[2], pos[0])));
            assert_eq!(area < 1e-12, s.fan_tri[t]);
        }
    }

    #[test]
    fn smooth_surface_is_left_alone() {
        let s = crate::stl::read_stl_gz_file(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference/geometries/sphere.stl.gz"));
        let Ok((s, _)) = s else { return };
        let s = crate::remesh::weld(&s, 1e-9);
        let out = split(&s, &vec![true; s.num_tris()], 0.1);
        assert_eq!(out.wall.num_tris(), s.num_tris());
        assert!(out.fan_tri.iter().all(|&f| !f));
    }

    #[test]
    fn open_edge_on_a_border_closes_through_the_unlayered_part() {
        // A wedge (two layered faces meeting at a sharp convex edge along
        // y) standing on an unlayered floor at y = 0, closed off by a far
        // wall at y = 1 that is unlayered too.
        let c = cube();
        // Cube with x faces layered, y faces unlayered, z faces layered:
        // edges between x and z faces are sharp and convex, and end on
        // the y faces.
        let layered: Vec<bool> = (0..c.num_tris()).map(|t| !(4..8).contains(&t)).collect();
        // Quads 2 (y = 0) and 3 (y = 1) are triangles 4..8.
        let s = split(&c, &layered, 0.1);
        assert_closed_manifold(&s.wall);
        assert!(s.copy.iter().any(|k| matches!(k, Copy::Fan { .. })));
        assert!(s.copy.iter().all(|k| !matches!(k, Copy::Cap(_))));
    }
}

/// Largest angle between the middle of a fan that ends on an unlayered
/// part and the nearest wall neighbour there, before an edge is split to
/// make one (`room_behind_fans`).
const FAN_SPOKE_DEG: f64 = 30.0;

/// Where a fan ends on an unlayered part (a trailing edge on a symmetry
/// plane), the unlayered triangles close it off with zero-area triangles,
/// each pair of neighbouring columns joined to the wall neighbour of the
/// tip that lies most in its direction. If no neighbour lies anywhere near
/// the middle of the fan, one neighbour beside the tip gets tied to the
/// whole fan; when the columns slide along the part, it would have to move
/// round the fan by several column lengths, and the shrink cannot do that
/// (folded wall triangles at the root trailing edge of ONERA M6). So such
/// tips get a neighbour: the unlayered edge opposite the tip in the fan's
/// middle direction is split where that direction meets it, along with the
/// triangle on its other side. The new point lies on the edge, so on the
/// wall as it was. `parts` follows the triangles; returns the splits.
pub fn room_behind_fans(wall: &mut TriSurface, parts: &mut Vec<u32>, layered: &[bool]) -> usize {
    let nt = wall.num_tris();
    let p = |w: &TriSurface, v: u32| w.points[v as usize];
    let fnorm: Vec<Option<[f64; 3]>> = (0..nt).map(|t| wall.normal(t)).collect();
    let mut edge_tris: HashMap<(u32, u32), Vec<u32>> = HashMap::default();
    for (t, tri) in wall.tris.iter().enumerate() {
        for k in 0..3 {
            edge_tris.entry(sorted2(tri[k], tri[(k + 1) % 3])).or_default().push(t as u32);
        }
    }
    let cos_fan = FAN_EDGE_ANGLE_DEG.to_radians().cos();
    // Tips: ends of fan edges that touch unlayered triangles, with the
    // fan's middle direction (the two faces' normals added).
    let mut tips: Vec<(u32, [f64; 3])> = Vec::new();
    let mut unl_at: HashMap<u32, Vec<u32>> = HashMap::default();
    for (t, tri) in wall.tris.iter().enumerate() {
        if !layered[t] {
            for &v in tri {
                unl_at.entry(v).or_default().push(t as u32);
            }
        }
    }
    for (&(a, b), ts) in &edge_tris {
        if ts.len() != 2 || !layered[ts[0] as usize] || !layered[ts[1] as usize] {
            continue;
        }
        let (Some(n0), Some(n1)) = (fnorm[ts[0] as usize], fnorm[ts[1] as usize]) else { continue };
        if dot(n0, n1) >= cos_fan {
            continue;
        }
        let far = third(wall.tris[ts[1] as usize], a, b);
        if dot(n0, sub(p(wall, far), p(wall, a))) >= 0.0 {
            continue;
        }
        let Some(mid) = normalize(add(n0, n1)) else { continue };
        for v in [a, b] {
            if unl_at.contains_key(&v) && !tips.iter().any(|x| x.0 == v) {
                tips.push((v, mid));
            }
        }
    }
    tips.sort_by_key(|x| x.0);
    let mut splits = 0;
    for (v, mid) in tips {
        // The unlayered triangles at v, as they are now.
        let unl: Vec<u32> = (0..wall.num_tris() as u32).filter(|&t| !layered_now(parts, layered, t, nt) && wall.tris[t as usize].contains(&v)).collect();
        if unl.is_empty() {
            continue;
        }
        let mut plane = [0.0; 3];
        for &t in &unl {
            if let Some(n) = wall.normal(t as usize) {
                plane = add(plane, n);
            }
        }
        let Some(plane) = normalize(plane) else { continue };
        let Some(d) = normalize(sub(mid, scale(plane, dot(mid, plane)))) else { continue };
        let pv = p(wall, v);
        let cos_ok = FAN_SPOKE_DEG.to_radians().cos();
        let near = unl.iter().flat_map(|&t| wall.tris[t as usize]).filter(|&x| x != v).any(|x| {
            normalize(sub(p(wall, x), pv)).is_some_and(|u| dot(u, d) >= cos_ok)
        });
        if near {
            continue;
        }
        // The triangle whose angle at v holds d, and where d meets the
        // opposite edge.
        let mut hit = None;
        for &t in &unl {
            let (x, y) = at(wall.tris[t as usize], v);
            let (ex, ey) = (sub(p(wall, x), pv), sub(p(wall, y), pv));
            let (cx, cy) = (dot(crate::geom::cross(ex, d), plane), dot(crate::geom::cross(d, ey), plane));
            if cx >= 0.0 && cy >= 0.0 && dot(add(ex, ey), d) > 0.0 {
                // d = ex + s (ey - ex), in the plane: s from the cross products.
                let s = cx / (cx + cy).max(1e-300);
                hit = Some((t, x, y, s.clamp(0.2, 0.8)));
                break;
            }
        }
        let Some((t, x, y, s)) = hit else { continue };
        // The edge x-y must have one other triangle, unlayered as well.
        let other: Vec<u32> = (0..wall.num_tris() as u32)
            .filter(|&u| u != t && wall.tris[u as usize].contains(&x) && wall.tris[u as usize].contains(&y))
            .collect();
        if other.len() != 1 || layered_now(parts, layered, other[0], nt) {
            continue;
        }
        let u = other[0];
        let w = wall.points.len() as u32;
        let (px, py) = (p(wall, x), p(wall, y));
        wall.points.push(add(px, scale(sub(py, px), s)));
        // t = (v, x, y) in some rotation; u = (y, x, z).
        let z = third(wall.tris[u as usize], x, y);
        let (tp, up) = (parts[t as usize], parts[u as usize]);
        wall.tris[t as usize] = [v, x, w];
        wall.tris.push([v, w, y]);
        parts.push(tp);
        wall.tris[u as usize] = [y, w, z];
        wall.tris.push([w, x, z]);
        parts.push(up);
        splits += 1;
    }
    splits
}

/// Whether triangle `t` is layered; triangles added by `room_behind_fans`
/// (past the first `nt`) only ever split unlayered ones.
fn layered_now(_parts: &[u32], layered: &[bool], t: u32, nt: usize) -> bool {
    (t as usize) < nt && layered[t as usize]
}
