//! The Ahmed body on its stilts in a wind tunnel, as one closed STL.
//!
//!     cargo run --release --example ahmed_in_box
//!
//! The classic bluff car body of Ahmed, Ramm and Faltin (1984), with the
//! experiments of Lienhart and Becker (2003) as the usual reference: length
//! 1044 mm, width 389 mm, height 288 mm, front edges rounded with 100 mm,
//! a 222 mm long slant at the rear, standing 50 mm above the floor on four
//! stilts of 30 mm diameter. The tunnel is 1.87 m wide and 1.4 m high (the
//! LSTM test section), from 2 m ahead of the body to 5 m behind its nose.
//!
//! Writes `tests/reference/geometries/ahmed25_box.stl.gz` and
//! `ahmed35_box.stl.gz` (slant angles 25 and 35 degrees) with solids
//! `body`, `stilts`, `floor`, `inlet`, `outlet` and `walls` (the sides and
//! the roof). Mesh as internal flow, layers on body and stilts. (Without
//! layers on the stilts the body's layers would have to slide down them,
//! and at 30 mm across and 50 mm high they are too small for that.)
//!
//!     cargo run --release --example mesh -- ahmed25_box 0.002 --inside 3,0,0.7 --layers body,stilts --bare-coarsening 3
//!
//! The front corners are where the two edge roundings meet (the usual CAD
//! model), and the stilts stand 202 and 672 mm behind the nose, 163.5 mm
//! either side of the centre plane; check those against the drawing you
//! compare with. Unlike the original the stilts meet the body in a 10 mm
//! fillet (`STILT_FILLET`): with a sharp corner the layers of stilt and
//! underside squash each other into tiny cells there (80 failed face
//! pyramids, against 1). Bigger does not fit: the stilts stand 31 mm from
//! the body's sides.

use hexcoremesher::heal;
use hexcoremesher::remesh::weld;
use hexcoremesher::stl::TriSurface;
use std::collections::HashMap;
use std::f64::consts::PI;
use std::io::Write;

const L: f64 = 1.044;
const W: f64 = 0.389;
const H: f64 = 0.288;
const R: f64 = 0.100;
const SLANT: f64 = 0.222;
const CLEARANCE: f64 = 0.050;
const STILT_D: f64 = 0.030;
/// Radius of the fillet where a stilt meets the body. Not in the original
/// model, whose junction is sharp; but a sharp concave corner round a
/// cylinder as thin as the layer stack is high squashes the layers there
/// into tiny cells. 10 mm against a body 288 mm high; 0 for the sharp
/// corner.
const STILT_FILLET: f64 = 0.010;
const FILLET_RINGS: usize = 6;
const STILT_X: [f64; 2] = [0.202, 0.672];
const STILT_Y: f64 = 0.1635;
/// Tunnel: x from inlet to outlet, half width, height.
const TUNNEL_X: (f64, f64) = (-2.0, 5.0);
const TUNNEL_HALF_W: f64 = 0.935;
const TUNNEL_H: f64 = 1.4;
/// Rings round the front rounding, and points round a stilt.
const FRONT_RINGS: usize = 12;
const STILT_POINTS: usize = 24;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/reference/geometries");
    for angle in [25.0, 35.0] {
        let path = dir.join(format!("ahmed{angle:.0}_box.stl.gz"));
        let (surface, solids) = build(angle)?;
        write(&path, &surface, &solids)?;
        println!("{}: {} triangles, written to {}", angle, surface.tris.len(), path.display());
    }
    Ok(())
}

/// A rectangular cross-section of the body at `x`.
#[derive(Clone, Copy)]
struct Ring {
    x: f64,
    y: (f64, f64),
    z: (f64, f64),
}

impl Ring {
    /// Corners counter-clockwise seen from the front (-x): bottom left,
    /// bottom right, top right, top left (y to the right, z up).
    fn corners(&self) -> [[f64; 3]; 4] {
        [
            [self.x, self.y.0, self.z.0],
            [self.x, self.y.1, self.z.0],
            [self.x, self.y.1, self.z.1],
            [self.x, self.y.0, self.z.1],
        ]
    }
}

fn circle(cx: f64, cy: f64, r: f64) -> Vec<[f64; 2]> {
    // Clockwise, starting at the point furthest in +x.
    (0..STILT_POINTS)
        .map(|k| {
            let a = -2.0 * PI * k as f64 / STILT_POINTS as f64;
            [cx + r * a.cos(), cy + r * a.sin()]
        })
        .collect()
}

fn build(angle_deg: f64) -> Result<(TriSurface, Vec<(&'static str, std::ops::Range<usize>)>), Box<dyn std::error::Error>> {
    let zb = CLEARANCE;
    let phi = angle_deg.to_radians();
    let x_slant = L - SLANT * phi.cos();
    let z_rear_top = zb + H - SLANT * phi.sin();

    // Cross-sections: the front rounding, the start of the slant, the rear.
    let mut rings = Vec::new();
    for k in 0..=FRONT_RINGS {
        let a = 0.5 * PI * k as f64 / FRONT_RINGS as f64;
        let (x, d) = (R - R * a.cos(), R - R * a.sin());
        rings.push(Ring { x, y: (-0.5 * W + d, 0.5 * W - d), z: (zb + d, zb + H - d) });
    }
    rings.push(Ring { x: x_slant, y: (-0.5 * W, 0.5 * W), z: (zb, zb + H) });
    rings.push(Ring { x: L, y: (-0.5 * W, 0.5 * W), z: (zb, z_rear_top) });

    let mut out = TriSurface::default();
    let mut solids = Vec::new();
    let add_quad = |out: &mut TriSurface, q: [[f64; 3]; 4]| {
        let b = out.points.len() as u32;
        out.points.extend(q);
        out.tris.push([b, b + 1, b + 2]);
        out.tris.push([b, b + 2, b + 3]);
    };
    let add_tris = |out: &mut TriSurface, pts: &[[f64; 3]], tris: &[[u32; 3]]| {
        let b = out.points.len() as u32;
        out.points.extend_from_slice(pts);
        out.tris.extend(tris.iter().map(|t| [t[0] + b, t[1] + b, t[2] + b]));
    };

    // Body: nose, strips between the rings (the flat bottom behind the
    // rounding comes separately, it has the stilts in it), rear.
    let n0 = out.tris.len();
    let c0 = rings[0].corners();
    add_quad(&mut out, [c0[0], c0[3], c0[2], c0[1]]);
    for i in 0..rings.len() - 1 {
        let (a, b) = (rings[i].corners(), rings[i + 1].corners());
        for s in 0..4 {
            if s == 0 && i >= FRONT_RINGS {
                continue; // bottom side behind the rounding
            }
            let (p, q) = (s, (s + 1) % 4);
            add_quad(&mut out, [a[p], a[q], b[q], b[p]]);
        }
    }
    let cr = rings.last().unwrap().corners();
    add_quad(&mut out, [cr[0], cr[1], cr[2], cr[3]]);

    // Flat bottom with the four stilt holes.
    let flat: Vec<&Ring> = rings[FRONT_RINGS..].iter().collect();
    let mut pts: Vec<[f64; 2]> = Vec::new();
    let mut outline = Vec::new();
    for r in &flat {
        outline.push(pts.len());
        pts.push([r.x, r.y.0]);
    }
    for r in flat.iter().rev() {
        outline.push(pts.len());
        pts.push([r.x, r.y.1]);
    }
    let rs = 0.5 * STILT_D;
    let centres: Vec<[f64; 2]> = [(1, -1.0), (1, 1.0), (0, -1.0), (0, 1.0)].iter().map(|&(i, s)| [STILT_X[i], s * STILT_Y]).collect();
    // In the body the holes take the fillet as well, on the floor not.
    let holes: Vec<Vec<[f64; 2]>> = centres.iter().map(|c| circle(c[0], c[1], rs + STILT_FILLET)).collect();
    let feet: Vec<Vec<[f64; 2]>> = centres.iter().map(|c| circle(c[0], c[1], rs)).collect();
    let mut hole_idx: Vec<Vec<usize>> = Vec::new();
    for h in &holes {
        let base = pts.len();
        pts.extend(h.iter().copied());
        hole_idx.push((base..base + h.len()).collect());
    }
    let rear_left = outline[flat.len() - 1];
    let rear_right = outline[flat.len()];
    let poly = bridge_holes(&pts, outline, &hole_idx, rear_left, rear_right);
    let bottom = ear_clip(&pts, &poly).ok_or("could not triangulate the bottom of the body")?;
    let bottom_pts: Vec<[f64; 3]> = pts.iter().map(|p| [p[0], p[1], zb]).collect();
    add_tris(&mut out, &bottom_pts, &bottom);

    solids.push(("body", n0..out.tris.len()));

    // Stilts: straight up from the floor, then the fillet into the body.
    let n0 = out.tris.len();
    for c in &centres {
        let mut rings: Vec<(f64, f64)> = vec![(rs, 0.0), (rs, zb - STILT_FILLET)];
        for j in 1..=FILLET_RINGS {
            let t = 0.5 * PI * j as f64 / FILLET_RINGS as f64;
            rings.push((rs + STILT_FILLET * (1.0 - t.cos()), zb - STILT_FILLET * (1.0 - t.sin())));
        }
        rings.dedup();
        for w in rings.windows(2) {
            let (lo, hi) = (circle(c[0], c[1], w[0].0), circle(c[0], c[1], w[1].0));
            // The last ring is exactly the hole in the body.
            let hi = if w[1].0 == rs + STILT_FILLET { circle(c[0], c[1], rs + STILT_FILLET) } else { hi };
            for k in 0..lo.len() {
                let k1 = (k + 1) % lo.len();
                add_quad(
                    &mut out,
                    [[lo[k][0], lo[k][1], w[0].1], [lo[k1][0], lo[k1][1], w[0].1], [hi[k1][0], hi[k1][1], w[1].1], [hi[k][0], hi[k][1], w[1].1]],
                );
            }
        }
    }
    solids.push(("stilts", n0..out.tris.len()));

    // Floor with the same four holes.
    let n0 = out.tris.len();
    let (x0, x1) = TUNNEL_X;
    let (y0, y1) = (-TUNNEL_HALF_W, TUNNEL_HALF_W);
    let mut pts: Vec<[f64; 2]> = vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    let mut hole_idx: Vec<Vec<usize>> = Vec::new();
    for h in &feet {
        let base = pts.len();
        pts.extend(h.iter().copied());
        hole_idx.push((base..base + h.len()).collect());
    }
    let poly = bridge_holes(&pts, vec![0, 1, 2, 3], &hole_idx, 1, 2);
    let floor = ear_clip(&pts, &poly).ok_or("could not triangulate the floor")?;
    let floor_pts: Vec<[f64; 3]> = pts.iter().map(|p| [p[0], p[1], 0.0]).collect();
    add_tris(&mut out, &floor_pts, &floor);
    solids.push(("floor", n0..out.tris.len()));

    // The rest of the tunnel.
    let c = |x: f64, y: f64, z: f64| [x, y, z];
    let z1 = TUNNEL_H;
    let n0 = out.tris.len();
    add_quad(&mut out, [c(x0, y0, 0.0), c(x0, y0, z1), c(x0, y1, z1), c(x0, y1, 0.0)]);
    solids.push(("inlet", n0..out.tris.len()));
    let n0 = out.tris.len();
    add_quad(&mut out, [c(x1, y0, 0.0), c(x1, y1, 0.0), c(x1, y1, z1), c(x1, y0, z1)]);
    solids.push(("outlet", n0..out.tris.len()));
    let n0 = out.tris.len();
    add_quad(&mut out, [c(x0, y0, 0.0), c(x1, y0, 0.0), c(x1, y0, z1), c(x0, y0, z1)]);
    add_quad(&mut out, [c(x0, y1, 0.0), c(x0, y1, z1), c(x1, y1, z1), c(x1, y1, 0.0)]);
    add_quad(&mut out, [c(x0, y0, z1), c(x1, y0, z1), c(x1, y1, z1), c(x0, y1, z1)]);
    solids.push(("walls", n0..out.tris.len()));

    // One watertight surface.
    let mut closed = weld(&out, 1e-9);
    if closed.tris.len() != out.tris.len() {
        return Err("welding removed triangles".into());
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
    if open != 0 || st.components != 1 {
        return Err(format!("not one watertight surface: {open} bad edges, {} pieces", st.components).into());
    }
    Ok((closed, solids))
}

/// Join the holes to the counter-clockwise `outline` by bridges, so that one
/// polygon goes round all of them. The holes come as [right left, right
/// right, left left, left right] (by stilt position); the two rear ones are
/// bridged to the outline points `to_left` and `to_right`, the front ones
/// to the rear hole on their side.
fn bridge_holes(pts: &[[f64; 2]], outline: Vec<usize>, holes: &[Vec<usize>], to_left: usize, to_right: usize) -> Vec<usize> {
    let mut poly = outline;
    // Splice hole `h`, entered at its point `at`, after the polygon point
    // `after`.
    let splice = |poly: &mut Vec<usize>, after: usize, h: &[usize], at: usize| {
        let j = poly.iter().position(|&p| p == after).unwrap();
        let mut ins = Vec::with_capacity(h.len() + 2);
        for k in 0..=h.len() {
            ins.push(h[(at + k) % h.len()]);
        }
        ins.push(after);
        poly.splice(j + 1..j + 1, ins);
    };
    let rightmost = |h: &[usize]| (0..h.len()).max_by(|&a, &b| pts[h[a]][0].partial_cmp(&pts[h[b]][0]).unwrap()).unwrap();
    let leftmost = |h: &[usize]| (0..h.len()).min_by(|&a, &b| pts[h[a]][0].partial_cmp(&pts[h[b]][0]).unwrap()).unwrap();
    splice(&mut poly, to_left, &holes[0], rightmost(&holes[0]));
    splice(&mut poly, to_right, &holes[1], rightmost(&holes[1]));
    // Front holes: to the leftmost point of the rear hole on the same side.
    for (front, rear) in [(2, 0), (3, 1)] {
        let target = holes[rear][leftmost(&holes[rear])];
        splice(&mut poly, target, &holes[front], rightmost(&holes[front]));
    }
    poly
}

fn write(path: &std::path::Path, s: &TriSurface, solids: &[(&str, std::ops::Range<usize>)]) -> std::io::Result<()> {
    let mut gz = flate2::write::GzEncoder::new(std::fs::File::create(path)?, flate2::Compression::best());
    for (name, range) in solids {
        writeln!(gz, "solid {name}")?;
        for t in range.clone() {
            let [a, b, c] = s.triangle(t);
            let n = s.normal(t).unwrap_or([0.0; 3]);
            writeln!(gz, " facet normal {:e} {:e} {:e}\n  outer loop", n[0], n[1], n[2])?;
            for p in [a, b, c] {
                writeln!(gz, "   vertex {:.17e} {:.17e} {:.17e}", p[0], p[1], p[2])?;
            }
            writeln!(gz, "  endloop\n endfacet")?;
        }
        writeln!(gz, "endsolid {name}")?;
    }
    gz.finish()?;
    Ok(())
}

fn cross2(o: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

/// Ear clipping of a counter-clockwise polygon given as indices into `pts`
/// (a point may appear twice, as at a bridge). The fattest ear goes first.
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
                continue;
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
