//! Surface healing, the part of pipeline step 1 that exists so far.
//!
//! `remove_caps`: get rid of flat triangles, three points on one line.
//! Triangulators leave them behind (ear clipping, CAD export), and they
//! cover no area, but remeshing them puts points exactly on top of each
//! other.
//!
//! `orient_outward`: make the triangle winding consistent within every
//! connected piece of the surface and point it out of the enclosed volume.
//! Layers grow along the normals, so they have to point into the fluid;
//! for external flow that is outward. Real input gets this wrong: the
//! tutorial simpleCar has its block wound inwards and its pillar outwards.

use crate::geom::{cross, dot};
use crate::stl::TriSurface;
use crate::HashMap;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct OrientStats {
    pub components: usize,
    /// Triangles flipped to agree with their neighbours.
    pub flipped_inconsistent: usize,
    /// Components turned inside out because their volume was negative.
    pub flipped_components: usize,
}

/// Needs an indexed (welded) surface. Edges shared by more than two
/// triangles do not propagate orientation; open pieces keep the winding
/// of their first triangle since they have no inside.
pub fn orient_outward(s: &mut TriSurface) -> OrientStats {
    let mut edge_tris: HashMap<(u32, u32), Vec<u32>> = HashMap::default();
    for (t, tri) in s.tris.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            edge_tris.entry((a.min(b), a.max(b))).or_default().push(t as u32);
        }
    }
    let directed = |tri: &[u32; 3], a: u32, b: u32| (0..3).any(|k| tri[k] == a && tri[(k + 1) % 3] == b);

    let mut stats = OrientStats::default();
    let mut comp = vec![u32::MAX; s.tris.len()];
    let mut stack = Vec::new();
    for seed in 0..s.tris.len() {
        if comp[seed] != u32::MAX {
            continue;
        }
        let c = stats.components as u32;
        stats.components += 1;
        comp[seed] = c;
        stack.push(seed as u32);
        let mut members = Vec::new();
        while let Some(t) = stack.pop() {
            members.push(t);
            let tri = s.tris[t as usize];
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                let list = &edge_tris[&(a.min(b), a.max(b))];
                if list.len() != 2 {
                    continue;
                }
                let o = if list[0] == t { list[1] } else { list[0] };
                if comp[o as usize] != u32::MAX {
                    continue;
                }
                // Consistent neighbours run the shared edge the other way.
                if directed(&s.tris[o as usize], a, b) {
                    s.tris[o as usize].swap(1, 2);
                    stats.flipped_inconsistent += 1;
                }
                comp[o as usize] = c;
                stack.push(o);
            }
        }
        let vol: f64 = members
            .iter()
            .map(|&t| {
                let [a, b, c] = s.triangle(t as usize);
                dot(a, cross(b, c))
            })
            .sum();
        if vol < 0.0 {
            for &t in &members {
                s.tris[t as usize].swap(1, 2);
            }
            stats.flipped_components += 1;
        }
    }
    stats
}

/// Remove flat triangles (a point on the line between the other two) by
/// swapping their long edge with the neighbour across it: the neighbour is
/// split at the point instead. `parts` runs parallel to the triangles; the
/// two new triangles take the neighbour's part. Needs a welded, consistently
/// wound surface. Returns how many were removed.
pub fn remove_caps(s: &mut TriSurface, parts: &mut Vec<u32>) -> usize {
    use crate::geom::{norm, sub};
    let mut removed = 0;
    for _pass in 0..20 {
        let mut directed: HashMap<(u32, u32), u32> = HashMap::default();
        for (t, tri) in s.tris.iter().enumerate() {
            for k in 0..3 {
                directed.insert((tri[k], tri[(k + 1) % 3]), t as u32);
            }
        }
        let mut touched = vec![false; s.tris.len()];
        let mut dead = vec![false; s.tris.len()];
        let mut any = false;
        for t in 0..s.tris.len() {
            if touched[t] {
                continue;
            }
            let tri = s.tris[t];
            let p = tri.map(|v| s.points[v as usize]);
            let len = [norm(sub(p[1], p[0])), norm(sub(p[2], p[1])), norm(sub(p[0], p[2]))];
            let k = (0..3).max_by(|&a, &b| len[a].partial_cmp(&len[b]).unwrap()).unwrap();
            let area2 = norm(cross(sub(p[1], p[0]), sub(p[2], p[0])));
            if area2 > 1e-8 * len[k] * len[k] {
                continue;
            }
            let (a, b, r) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
            let Some(&n) = directed.get(&(b, a)) else { continue };
            let n = n as usize;
            if n == t || touched[n] {
                continue;
            }
            let nt = s.tris[n];
            let d = *nt.iter().find(|&&x| x != a && x != b).unwrap();
            touched[t] = true;
            touched[n] = true;
            any = true;
            removed += 1;
            if d == r {
                // Two triangles lying on each other.
                dead[t] = true;
                dead[n] = true;
                continue;
            }
            // The neighbour (b, a, d), split at r.
            s.tris[n] = [b, r, d];
            s.tris[t] = [r, a, d];
            parts[t] = parts[n];
        }
        if dead.iter().any(|&x| x) {
            let mut i = 0;
            s.tris.retain(|_| {
                i += 1;
                !dead[i - 1]
            });
            let mut i = 0;
            parts.retain(|_| {
                i += 1;
                !dead[i - 1]
            });
        }
        if !any {
            break;
        }
    }
    removed
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cube(offset: f64) -> TriSurface {
        let mut points = Vec::new();
        for i in 0..8 {
            points.push([
                offset + (i & 1) as f64,
                ((i >> 1) & 1) as f64,
                ((i >> 2) & 1) as f64,
            ]);
        }
        // Outward winding, corner index = x + 2y + 4z.
        let quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
        let mut tris = Vec::new();
        for q in quads {
            tris.push([q[0], q[1], q[2]]);
            tris.push([q[0], q[2], q[3]]);
        }
        TriSurface { points, tris }
    }

    fn volume(s: &TriSurface) -> f64 {
        (0..s.num_tris()).map(|t| {
            let [a, b, c] = s.triangle(t);
            dot(a, cross(b, c)) / 6.0
        }).sum()
    }

    #[test]
    fn cube_fixture_is_outward() {
        assert!((volume(&cube(0.0)) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn fixes_single_flipped_triangle_and_inverted_component() {
        // Two cubes: one with a single bad triangle, one fully inverted.
        let mut a = cube(0.0);
        a.tris[5].swap(1, 2);
        let mut b = cube(3.0);
        for t in &mut b.tris {
            t.swap(1, 2);
        }
        let n = a.points.len() as u32;
        let mut s = a;
        s.points.extend(b.points);
        s.tris.extend(b.tris.iter().map(|t| [t[0] + n, t[1] + n, t[2] + n]));

        let st = orient_outward(&mut s);
        assert_eq!(st.components, 2);
        // Seeded from triangle 0, which is fine: only the bad one flips in
        // the first cube, and the second cube turns inside out as a whole.
        assert_eq!(st.flipped_inconsistent, 1, "{st:?}");
        assert_eq!(st.flipped_components, 1, "{st:?}");
        assert!((volume(&s) - 2.0).abs() < 1e-12, "volume {}", volume(&s));
    }

    #[test]
    fn cap_is_swapped_away() {
        // A(0,0) B(1,0) C(2,0) on a line, D above, E below; the flat
        // triangle (A, B, C) sits between top (A, C, D) and the two below.
        let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, -1.0, 0.0]];
        let mut s = TriSurface { points, tris: vec![[0, 2, 3], [0, 1, 2], [1, 0, 4], [2, 1, 4]] };
        let mut parts = vec![7, 3, 5, 5];
        assert_eq!(remove_caps(&mut s, &mut parts), 1);
        assert_eq!(s.tris.len(), 4);
        assert_eq!(parts, vec![7, 7, 5, 5]);
        for t in 0..4 {
            let n = s.normal(t).expect("no flat triangle left");
            assert!(n[2] > 0.99, "{n:?}");
        }
    }
}
