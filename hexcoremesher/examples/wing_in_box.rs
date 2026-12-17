//! Put the ONERA M6 half wing into a box and write it as one closed STL.
//!
//!     cargo run --release --example wing_in_box
//!
//! The wing comes as two open surfaces (lower and upper) that end at the
//! root, z = 0, where it would sit on a symmetry plane. Here the two halves
//! are stitched together, and a box is built around the wing whose z = 0
//! face has a hole cut exactly along the root. Wing and box then form one
//! watertight surface: the fluid is the inside of the box, outside the
//! wing, and the result can be meshed as an internal flow.
//!
//! Writes `tests/reference/geometries/onera_m6_box.stl.gz` with three
//! solids: `wing`, `symmetry` (the z = 0 face) and `farfield` (the other
//! five box faces).

use hexcoremesher::heal;
use hexcoremesher::remesh::weld;
use hexcoremesher::stl::{read_stl_file, TriSurface};
use std::collections::HashMap;
use std::io::Write;

/// Box around the wing (chord about 0.8 at the root, span about 1.2).
const X: (f64, f64) = (-0.6, 2.2);
const Y: (f64, f64) = (-0.7, 0.7);
const Z_TOP: f64 = 1.8;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/reference/geometries");

    // Both halves into one surface, coincident points merged.
    let mut soup = TriSurface::default();
    for part in ["onera_m6_lower", "onera_m6_upper"] {
        // Plain or gzipped, whichever is there.
        let gz = dir.join(format!("{part}.stl.gz"));
        let file = if gz.is_file() { gz } else { dir.join(format!("{part}.stl")) };
        let (s, _) = read_stl_file(&file).map_err(|e| format!("{}: {e}", file.display()))?;
        let base = soup.points.len() as u32;
        soup.points.extend(s.points);
        soup.tris.extend(s.tris.iter().map(|t| [t[0] + base, t[1] + base, t[2] + base]));
    }
    let wing = weld(&soup, 1e-9);

    // The root: edges used by one triangle only, chained into a loop.
    let mut count: HashMap<(u32, u32), u32> = HashMap::new();
    for t in &wing.tris {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *count.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    let mut next: HashMap<u32, Vec<u32>> = HashMap::new();
    for (&(a, b), &n) in &count {
        if n == 1 {
            next.entry(a).or_default().push(b);
            next.entry(b).or_default().push(a);
        }
    }
    for (v, nb) in &next {
        if nb.len() != 2 || wing.points[*v as usize][2].abs() > 1e-12 {
            return Err("the open edges of the wing are not one loop in the plane z = 0".into());
        }
    }
    let start = *next.keys().min().unwrap();
    let mut root = vec![start];
    let mut prev = start;
    let mut cur = next[&start][0];
    while cur != start {
        root.push(cur);
        let n = &next[&cur];
        let following = if n[0] == prev { n[1] } else { n[0] };
        prev = cur;
        cur = following;
    }
    if root.len() != next.len() {
        return Err("the wing root is more than one loop".into());
    }
    println!("wing: {} triangles, root loop of {} points", wing.tris.len(), root.len());

    // The z = 0 face: rectangle with the root as a hole, as one polygon.
    // The bridge goes from the rearmost root point (largest x, the trailing
    // edge) to the box corner (x1, y1); nothing of the hole lies beyond that
    // point in x, so the bridge cannot cross it.
    let mut pts: Vec<[f64; 2]> = vec![[X.0, Y.0], [X.1, Y.0], [X.1, Y.1], [X.0, Y.1]];
    let hole: Vec<[f64; 2]> = root.iter().map(|&v| [wing.points[v as usize][0], wing.points[v as usize][1]]).collect();
    // The outer loop runs counter-clockwise, so the hole must run clockwise.
    let mut hole_idx: Vec<usize> = (0..hole.len()).collect();
    if signed_area(&hole) > 0.0 {
        hole_idx.reverse();
    }
    let rear = (0..hole_idx.len())
        .max_by(|&a, &b| hole[hole_idx[a]][0].partial_cmp(&hole[hole_idx[b]][0]).unwrap())
        .unwrap();
    hole_idx.rotate_left(rear);
    // Polygon: C0, C1, C2, h0, h1, ..., hn, h0, C2, C3 (h0 and C2 twice).
    let first_hole = pts.len();
    pts.extend(hole.iter().copied());
    let mut polygon: Vec<usize> = vec![0, 1, 2];
    polygon.extend(hole_idx.iter().map(|&i| first_hole + i));
    polygon.push(first_hole + hole_idx[0]);
    polygon.push(2);
    polygon.push(3);
    let floor = ear_clip(&pts, &polygon).ok_or("could not triangulate the z = 0 face")?;

    // Assemble wing, floor and the other five box faces, then weld so the
    // floor's hole shares its points with the wing root.
    let mut out = TriSurface::default();
    let mut solids: Vec<(&str, std::ops::Range<usize>)> = Vec::new();
    let add = |out: &mut TriSurface, p: &[[f64; 3]], tris: &[[u32; 3]]| {
        let base = out.points.len() as u32;
        out.points.extend_from_slice(p);
        out.tris.extend(tris.iter().map(|t| [t[0] + base, t[1] + base, t[2] + base]));
    };
    let n0 = out.tris.len();
    add(&mut out, &wing.points, &wing.tris);
    solids.push(("wing", n0..out.tris.len()));
    let n0 = out.tris.len();
    let floor_pts: Vec<[f64; 3]> = pts.iter().map(|p| [p[0], p[1], 0.0]).collect();
    add(&mut out, &floor_pts, &floor);
    solids.push(("symmetry", n0..out.tris.len()));
    let n0 = out.tris.len();
    let c = |i: usize| -> [f64; 3] {
        [if i & 1 == 0 { X.0 } else { X.1 }, if i & 2 == 0 { Y.0 } else { Y.1 }, if i & 4 == 0 { 0.0 } else { Z_TOP }]
    };
    let corners: Vec<[f64; 3]> = (0..8).map(c).collect();
    let quads = [[4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]];
    let box_tris: Vec<[u32; 3]> = quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).collect();
    add(&mut out, &corners, &box_tris);
    solids.push(("farfield", n0..out.tris.len()));

    let mut closed = weld(&out, 1e-9);
    if closed.tris.len() != out.tris.len() {
        return Err("welding removed triangles; the floor triangulation has slivers".into());
    }
    let st = heal::orient_outward(&mut closed);
    let mut edges: HashMap<(u32, u32), u32> = HashMap::new();
    for t in &closed.tris {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            *edges.entry((a.min(b), a.max(b))).or_insert(0) += 1;
        }
    }
    let open = edges.values().filter(|&&n| n != 2).count();
    println!("closed surface: {} triangles, {} pieces, {} edges not shared by exactly two triangles", closed.tris.len(), st.components, open);
    if open != 0 || st.components != 1 {
        return Err("the result is not one watertight surface".into());
    }

    // Write, one solid per part. Welding kept the triangle order.
    let path = dir.join("onera_m6_box.stl.gz");
    let mut gz = flate2::write::GzEncoder::new(std::fs::File::create(&path)?, flate2::Compression::best());
    for (name, range) in &solids {
        writeln!(gz, "solid {name}")?;
        for t in range.clone() {
            let [a, b, c] = closed.triangle(t);
            let n = closed.normal(t).unwrap_or([0.0; 3]);
            writeln!(gz, " facet normal {:e} {:e} {:e}\n  outer loop", n[0], n[1], n[2])?;
            for p in [a, b, c] {
                writeln!(gz, "   vertex {:.17e} {:.17e} {:.17e}", p[0], p[1], p[2])?;
            }
            writeln!(gz, "  endloop\n endfacet")?;
        }
        writeln!(gz, "endsolid {name}")?;
    }
    gz.finish()?;
    println!("written to {}", path.display());
    Ok(())
}

fn signed_area(p: &[[f64; 2]]) -> f64 {
    (0..p.len()).map(|i| {
        let (a, b) = (p[i], p[(i + 1) % p.len()]);
        a[0] * b[1] - b[0] * a[1]
    }).sum::<f64>() * 0.5
}

fn cross2(o: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

/// Ear clipping of a counter-clockwise polygon given as indices into `pts`
/// (the same point may appear twice, as at a bridge). Among the valid ears
/// the one with the largest smallest angle is cut first, which keeps the
/// triangles from getting needle-thin where it can.
fn ear_clip(pts: &[[f64; 2]], polygon: &[usize]) -> Option<Vec<[u32; 3]>> {
    let mut poly = polygon.to_vec();
    let mut tris = Vec::new();
    let same = |a: usize, b: usize| pts[a] == pts[b];
    while poly.len() > 3 {
        let n = poly.len();
        let mut best: Option<(f64, usize)> = None;
        for i in 0..n {
            let (a, b, c) = (poly[(i + n - 1) % n], poly[i], poly[(i + 1) % n]);
            if cross2(pts[a], pts[b], pts[c]) <= 1e-14 {
                continue; // reflex or flat
            }
            let inside = poly.iter().any(|&q| {
                if same(q, a) || same(q, b) || same(q, c) {
                    return false;
                }
                cross2(pts[a], pts[b], pts[q]) >= 0.0 && cross2(pts[b], pts[c], pts[q]) >= 0.0 && cross2(pts[c], pts[a], pts[q]) >= 0.0
            });
            if inside {
                continue;
            }
            let angle = |o: usize, p: usize, q: usize| {
                let (u, v) = ([pts[p][0] - pts[o][0], pts[p][1] - pts[o][1]], [pts[q][0] - pts[o][0], pts[q][1] - pts[o][1]]);
                ((u[0] * v[0] + u[1] * v[1]) / ((u[0] * u[0] + u[1] * u[1]).sqrt() * (v[0] * v[0] + v[1] * v[1]).sqrt())).clamp(-1.0, 1.0).acos()
            };
            let q = angle(a, b, c).min(angle(b, c, a)).min(angle(c, a, b));
            if best.map_or(true, |(bq, _)| q > bq) {
                best = Some((q, i));
            }
        }
        let (_, i) = best?;
        let n = poly.len();
        tris.push([poly[(i + n - 1) % n] as u32, poly[i] as u32, poly[(i + 1) % n] as u32]);
        poly.remove(i);
    }
    tris.push([poly[0] as u32, poly[1] as u32, poly[2] as u32]);
    Some(tris)
}
