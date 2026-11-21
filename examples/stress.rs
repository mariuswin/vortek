//! Awkward geometries with random parameters, to find what breaks the mesher.
//!
//!     cargo run --release --example stress -- [count] [seed]
//!
//! Writes `count` closed STL files (default 40) to `tests/output/stress/`,
//! cycling through the families below with parameters drawn from `seed`
//! (default 1); the same seed gives the same files. Each is about one unit
//! across, meant to be meshed as external flow with default settings, so
//! the first layer is 1/250 of the body and the layer stack a few times
//! that. `tools/stress.sh` meshes them all and checks the results.
//!
//! The families aim at what is known or suspected to be hard:
//!
//! - `plate`: a thin rotated plate, from a few layer stacks thick down to
//!   less than one.
//! - `cube`: a cube at a random orientation (corners where three layer
//!   fans meet, edges at every angle to the octree).
//! - `wedge`: a prism with a sharp edge of 5 to 60 degrees (a trailing
//!   edge).
//! - `prism`: an extruded L, T or star: concave and convex edges, all
//!   sharp.
//! - `pair`: two bodies a small gap apart.
//! - `scales`: a big sphere with a small one next to it, 5 to 50 times
//!   smaller.
//! - `slot`: two parallel plates with a thin gap between them.
//! - `post`: a cylinder standing on a plate, joined at a sharp concave
//!   corner (the Ahmed stilts' problem), as an implicit surface.
//! - `blob`: spheres and capsules melted together, as an implicit surface.
//!
//! The implicit ones are triangulated by marching tetrahedra on a grid, so
//! they come with the slivers and needles of real exported surfaces.

use std::f64::consts::PI;
use std::io::Write;

type V = [f64; 3];

fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn mul(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn len(a: V) -> f64 {
    dot(a, a).sqrt()
}

/// xorshift64*: small, and the same numbers on every machine.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        (self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.next()
    }
    /// Log-uniform: as many small values as large ones.
    fn log(&mut self, a: f64, b: f64) -> f64 {
        (a.ln() + (b.ln() - a.ln()) * self.next()).exp()
    }
    fn rotation(&mut self) -> [V; 3] {
        // A random unit quaternion.
        let (u1, u2, u3) = (self.next(), self.next(), self.next());
        let q = [
            (1.0 - u1).sqrt() * (2.0 * PI * u2).sin(),
            (1.0 - u1).sqrt() * (2.0 * PI * u2).cos(),
            u1.sqrt() * (2.0 * PI * u3).sin(),
            u1.sqrt() * (2.0 * PI * u3).cos(),
        ];
        let [x, y, z, w] = q;
        [
            [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w)],
            [2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w)],
            [2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y)],
        ]
    }
}

fn rotate(r: &[V; 3], p: V) -> V {
    [dot(r[0], p), dot(r[1], p), dot(r[2], p)]
}

/// A triangle soup; closed solids, outward normals.
#[derive(Default)]
struct Soup(Vec<[V; 3]>);
impl Soup {
    fn tri(&mut self, a: V, b: V, c: V) {
        self.0.push([a, b, c]);
    }
    fn quad(&mut self, a: V, b: V, c: V, d: V) {
        self.tri(a, b, c);
        self.tri(a, c, d);
    }
    fn map(&mut self, f: impl Fn(V) -> V) {
        for t in &mut self.0 {
            *t = t.map(&f);
        }
    }
    fn extend(&mut self, other: Soup) {
        self.0.extend(other.0);
    }
    fn write(&self, path: &std::path::Path) -> std::io::Result<()> {
        let mut out = std::io::BufWriter::new(std::fs::File::create(path)?);
        writeln!(out, "solid body")?;
        for t in &self.0 {
            let n = cross(sub(t[1], t[0]), sub(t[2], t[0]));
            let l = len(n).max(1e-300);
            writeln!(out, "facet normal {:e} {:e} {:e}\nouter loop", n[0] / l, n[1] / l, n[2] / l)?;
            for p in t {
                writeln!(out, "vertex {:.9e} {:.9e} {:.9e}", p[0], p[1], p[2])?;
            }
            writeln!(out, "endloop\nendfacet")?;
        }
        writeln!(out, "endsolid body")
    }
}

/// An axis-aligned box from `lo` to `hi`, each face split `n` times so the
/// input is not just twelve long triangles.
fn cuboid(lo: V, hi: V) -> Soup {
    let mut s = Soup::default();
    let n = 4;
    for axis in 0..3 {
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        for side in [0, 1] {
            let mut grid = vec![[0.0; 3]; (n + 1) * (n + 1)];
            for i in 0..=n {
                for j in 0..=n {
                    let mut p = [0.0; 3];
                    p[axis] = if side == 0 { lo[axis] } else { hi[axis] };
                    p[u] = lo[u] + (hi[u] - lo[u]) * i as f64 / n as f64;
                    p[v] = lo[v] + (hi[v] - lo[v]) * j as f64 / n as f64;
                    grid[i * (n + 1) + j] = p;
                }
            }
            for i in 0..n {
                for j in 0..n {
                    let (a, b, c, d) = (grid[i * (n + 1) + j], grid[(i + 1) * (n + 1) + j], grid[(i + 1) * (n + 1) + j + 1], grid[i * (n + 1) + j + 1]);
                    // u x v = axis: counter-clockwise seen from +axis.
                    if side == 1 { s.quad(a, b, c, d) } else { s.quad(a, d, c, b) }
                }
            }
        }
    }
    s
}

fn sphere(c: V, r: f64, rings: usize) -> Soup {
    let mut s = Soup::default();
    let segs = 2 * rings;
    let at = |i: usize, j: usize| {
        let th = PI * i as f64 / rings as f64;
        let ph = 2.0 * PI * j as f64 / segs as f64;
        add(c, mul([th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()], r))
    };
    for i in 0..rings {
        for j in 0..segs {
            let (a, b, cc, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            if i == 0 {
                s.tri(a, b, cc);
            } else if i == rings - 1 {
                s.tri(a, b, d);
            } else {
                s.quad(a, b, cc, d);
            }
        }
    }
    s
}

/// A simple polygon (counter-clockwise, in x-y) extruded from z0 to z1.
fn extrude(poly: &[[f64; 2]], z0: f64, z1: f64) -> Soup {
    let mut s = Soup::default();
    let n = poly.len();
    for k in 0..n {
        let (a, b) = (poly[k], poly[(k + 1) % n]);
        s.quad([a[0], a[1], z0], [b[0], b[1], z0], [b[0], b[1], z1], [a[0], a[1], z1]);
    }
    for [i, j, k] in ear_clip(poly) {
        let (a, b, c) = (poly[i], poly[j], poly[k]);
        s.tri([a[0], a[1], z1], [b[0], b[1], z1], [c[0], c[1], z1]);
        s.tri([a[0], a[1], z0], [c[0], c[1], z0], [b[0], b[1], z0]);
    }
    s
}

fn ear_clip(poly: &[[f64; 2]]) -> Vec<[usize; 3]> {
    let cr = |o: [f64; 2], a: [f64; 2], b: [f64; 2]| (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
    let mut idx: Vec<usize> = (0..poly.len()).collect();
    let mut out = Vec::new();
    while idx.len() > 3 {
        let m = idx.len();
        let ear = (0..m).find(|&k| {
            let (i, j, l) = (idx[(k + m - 1) % m], idx[k], idx[(k + 1) % m]);
            if cr(poly[i], poly[j], poly[l]) <= 0.0 {
                return false;
            }
            idx.iter().all(|&q| {
                q == i || q == j || q == l || {
                    let p = poly[q];
                    !(cr(poly[i], poly[j], p) >= 0.0 && cr(poly[j], poly[l], p) >= 0.0 && cr(poly[l], poly[i], p) >= 0.0)
                }
            })
        });
        let k = ear.expect("polygon is not simple");
        out.push([idx[(k + m - 1) % m], idx[k], idx[(k + 1) % m]]);
        idx.remove(k);
    }
    out.push([idx[0], idx[1], idx[2]]);
    out
}

/// Marching tetrahedra: the surface f = 0 of `f` (negative inside) over
/// the box `lo`..`hi` at `n` cells along the longest side. Six tets per
/// cube along its main diagonal, the same split in every cube, so the
/// surface closes; vertices are shared through the grid edge they lie on.
fn implicit(f: &dyn Fn(V) -> f64, lo: V, hi: V, n: usize) -> Soup {
    let ext = sub(hi, lo);
    let h = ext.iter().cloned().fold(0.0, f64::max) / n as f64;
    let dims = ext.map(|e| (e / h).ceil() as usize + 1);
    let id = |i: usize, j: usize, k: usize| (i * (dims[1] + 1) + j) * (dims[2] + 1) + k;
    let pos = |i: usize, j: usize, k: usize| add(lo, [i as f64 * h, j as f64 * h, k as f64 * h]);
    let mut val = vec![0.0; (dims[0] + 1) * (dims[1] + 1) * (dims[2] + 1)];
    for i in 0..=dims[0] {
        for j in 0..=dims[1] {
            for k in 0..=dims[2] {
                let v = f(pos(i, j, k));
                // Never exactly zero: a vertex on the surface makes
                // triangles of zero area.
                val[id(i, j, k)] = if v.abs() < 1e-9 * h { 1e-9 * h } else { v };
            }
        }
    }
    let mut cut: std::collections::HashMap<(usize, usize), V> = Default::default();
    let mut point = |a: (usize, V), b: (usize, V)| -> V {
        let key = (a.0.min(b.0), a.0.max(b.0));
        *cut.entry(key).or_insert_with(|| {
            let (fa, fb) = (val[a.0], val[b.0]);
            let t = fa / (fa - fb);
            add(a.1, mul(sub(b.1, a.1), t))
        })
    };
    const TETS: [[usize; 4]; 6] = [[0, 1, 3, 7], [0, 3, 2, 7], [0, 2, 6, 7], [0, 6, 4, 7], [0, 4, 5, 7], [0, 5, 1, 7]];
    let mut s = Soup::default();
    for i in 0..dims[0] {
        for j in 0..dims[1] {
            for k in 0..dims[2] {
                let corner = |c: usize| {
                    let (a, b, d) = (i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1));
                    (id(a, b, d), pos(a, b, d))
                };
                for tet in TETS {
                    let vs = tet.map(corner);
                    let inside: Vec<usize> = (0..4).filter(|&q| val[vs[q].0] < 0.0).collect();
                    let outside: Vec<usize> = (0..4).filter(|&q| val[vs[q].0] >= 0.0).collect();
                    let tris: Vec<[V; 3]> = match inside.len() {
                        1 | 3 => {
                            let (one, rest) = if inside.len() == 1 { (inside[0], &outside) } else { (outside[0], &inside) };
                            vec![[point(vs[one], vs[rest[0]]), point(vs[one], vs[rest[1]]), point(vs[one], vs[rest[2]])]]
                        }
                        2 => {
                            let (a, b, c, d) = (inside[0], inside[1], outside[0], outside[1]);
                            let (p, q, r, t) = (point(vs[a], vs[c]), point(vs[a], vs[d]), point(vs[b], vs[d]), point(vs[b], vs[c]));
                            vec![[p, q, r], [p, r, t]]
                        }
                        _ => vec![],
                    };
                    let cin = inside.iter().fold([0.0; 3], |s, &q| add(s, vs[q].1));
                    let cout = outside.iter().fold([0.0; 3], |s, &q| add(s, vs[q].1));
                    let out_dir = sub(mul(cout, 1.0 / outside.len().max(1) as f64), mul(cin, 1.0 / inside.len().max(1) as f64));
                    for t in tris {
                        let nrm = cross(sub(t[1], t[0]), sub(t[2], t[0]));
                        if dot(nrm, out_dir) >= 0.0 { s.tri(t[0], t[1], t[2]) } else { s.tri(t[0], t[2], t[1]) }
                    }
                }
            }
        }
    }
    // Drop triangles that collapsed to a line or a point.
    s.0.retain(|t| len(cross(sub(t[1], t[0]), sub(t[2], t[0]))) > 1e-14 * h * h);
    s
}

fn sd_box(p: V, c: V, half: V) -> f64 {
    let q = [(p[0] - c[0]).abs() - half[0], (p[1] - c[1]).abs() - half[1], (p[2] - c[2]).abs() - half[2]];
    let outside = len([q[0].max(0.0), q[1].max(0.0), q[2].max(0.0)]);
    outside + q[0].max(q[1]).max(q[2]).min(0.0)
}
fn sd_capsule(p: V, a: V, b: V, r: f64) -> f64 {
    let (pa, ba) = (sub(p, a), sub(b, a));
    let bb = dot(ba, ba);
    let t = if bb > 0.0 { (dot(pa, ba) / bb).clamp(0.0, 1.0) } else { 0.0 };
    len(sub(pa, mul(ba, t))) - r
}
fn smooth_min(a: f64, b: f64, k: f64) -> f64 {
    let h = (0.5 + 0.5 * (b - a) / k).clamp(0.0, 1.0);
    b * (1.0 - h) + a * h - k * h * (1.0 - h)
}

const FAMILIES: [&str; 9] = ["plate", "cube", "wedge", "prism", "pair", "scales", "slot", "post", "blob"];

/// One case: the surface and a line describing its parameters.
fn make(family: &str, rng: &mut Rng) -> (Soup, String) {
    // Layer stack height at the default first layer (1/250 of the body),
    // roughly: what "thin" is measured against.
    match family {
        "plate" => {
            let t = rng.log(0.002, 0.08);
            let mut s = cuboid([-0.5, -0.3, -t / 2.0], [0.5, 0.3, t / 2.0]);
            let r = rng.rotation();
            s.map(|p| rotate(&r, p));
            (s, format!("thickness {t:.4}"))
        }
        "cube" => {
            let mut s = cuboid([-0.4; 3], [0.4; 3]);
            let r = rng.rotation();
            s.map(|p| rotate(&r, p));
            (s, "random orientation".into())
        }
        "wedge" => {
            let angle = rng.range(5.0, 60.0);
            let l = 0.8;
            let half = l * (angle.to_radians() / 2.0).tan();
            let poly = [[-0.4, -half], [0.4, 0.0], [-0.4, half]];
            let mut s = extrude(&poly, -0.3, 0.3);
            let r = rng.rotation();
            s.map(|p| rotate(&r, p));
            (s, format!("edge angle {angle:.1} deg"))
        }
        "prism" => {
            let kind = (rng.next() * 3.0) as usize;
            let w = rng.log(0.03, 0.25);
            let poly: Vec<[f64; 2]> = match kind {
                0 => vec![[-0.4, -0.4], [0.4, -0.4], [0.4, -0.4 + w], [-0.4 + w, -0.4 + w], [-0.4 + w, 0.4], [-0.4, 0.4]],
                1 => vec![[-0.4, 0.4 - w], [-w / 2.0, 0.4 - w], [-w / 2.0, -0.4], [w / 2.0, -0.4], [w / 2.0, 0.4 - w], [0.4, 0.4 - w], [0.4, 0.4], [-0.4, 0.4]],
                _ => {
                    let points = 5 + (rng.next() * 4.0) as usize;
                    let inner = rng.range(0.1, 0.3);
                    (0..2 * points)
                        .map(|k| {
                            let a = PI * k as f64 / points as f64;
                            let r = if k % 2 == 0 { 0.45 } else { inner };
                            [r * a.cos(), r * a.sin()]
                        })
                        .collect()
                }
            };
            let mut s = extrude(&poly, -0.2, 0.2);
            let r = rng.rotation();
            s.map(|p| rotate(&r, p));
            (s, format!("{} arm width {w:.3}", ["L", "T", "star"][kind]))
        }
        "pair" => {
            let gap = rng.log(0.002, 0.1);
            let mut s = cuboid([-0.45, -0.25, -0.25], [-gap / 2.0, 0.25, 0.25]);
            if rng.next() < 0.5 {
                s.extend(sphere([gap / 2.0 + 0.25, 0.0, 0.0], 0.25, 24));
            } else {
                s.extend(cuboid([gap / 2.0, -0.2, -0.2], [0.45, 0.2, 0.2]));
            }
            let r = rng.rotation();
            s.map(|p| rotate(&r, p));
            (s, format!("gap {gap:.4}"))
        }
        "scales" => {
            let ratio = rng.log(5.0, 50.0);
            let small = 0.4 / ratio;
            let gap = rng.log(0.005, 0.1);
            let mut s = sphere([0.0; 3], 0.4, 32);
            let dir = rotate(&rng.rotation(), [1.0, 0.0, 0.0]);
            s.extend(sphere(mul(dir, 0.4 + gap + small), small, 12));
            (s, format!("size ratio {ratio:.1}, gap {gap:.4}"))
        }
        "slot" => {
            let gap = rng.log(0.004, 0.1);
            let t = 0.05;
            let mut s = cuboid([-0.4, -0.3, gap / 2.0], [0.4, 0.3, gap / 2.0 + t]);
            s.extend(cuboid([-0.4, -0.3, -gap / 2.0 - t], [0.4, 0.3, -gap / 2.0]));
            let r = rng.rotation();
            s.map(|p| rotate(&r, p));
            (s, format!("gap {gap:.4}"))
        }
        "post" => {
            let radius = rng.log(0.01, 0.1);
            let height = rng.range(0.05, 0.3);
            let fillet = if rng.next() < 0.5 { 0.0 } else { rng.range(0.2, 1.0) * radius };
            let f = move |p: V| {
                let plate = sd_box(p, [0.0, 0.0, -0.025], [0.45, 0.3, 0.025]);
                let post = sd_capsule(p, [0.0, 0.0, -0.01], [0.0, 0.0, height], radius).max(p[2] - height);
                if fillet > 0.0 { smooth_min(plate, post, fillet) } else { plate.min(post) }
            };
            let s = implicit(&f, [-0.5, -0.35, -0.1], [0.5, 0.35, height + 0.05], 100);
            (s, format!("radius {radius:.3}, height {height:.3}, fillet {fillet:.3}"))
        }
        _ => {
            let n = 3 + (rng.next() * 5.0) as usize;
            let mut parts = Vec::new();
            for _ in 0..n {
                let a = [rng.range(-0.3, 0.3), rng.range(-0.3, 0.3), rng.range(-0.3, 0.3)];
                let b = if rng.next() < 0.5 { a } else { add(a, [rng.range(-0.2, 0.2), rng.range(-0.2, 0.2), rng.range(-0.2, 0.2)]) };
                parts.push((a, b, rng.log(0.03, 0.15)));
            }
            let k = rng.range(0.0, 0.08);
            let f = move |p: V| {
                parts.iter().fold(f64::INFINITY, |d, &(a, b, r)| {
                    let e = sd_capsule(p, a, b, r);
                    if k > 0.0 && d.is_finite() { smooth_min(d, e, k) } else { d.min(e) }
                })
            };
            let s = implicit(&f, [-0.6; 3], [0.6; 3], 100);
            (s, format!("{n} pieces, blend {k:.3}"))
        }
    }
}

fn main() -> std::io::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let count: usize = args.first().and_then(|s| s.parse().ok()).unwrap_or(40);
    let seed: u64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(1);
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/output/stress");
    std::fs::create_dir_all(&dir)?;
    let mut list = std::io::BufWriter::new(std::fs::File::create(dir.join("cases.txt"))?);
    for i in 0..count {
        let family = FAMILIES[i % FAMILIES.len()];
        // One generator per case, so a case does not change when others
        // are added or the count changes.
        let mut rng = Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ (i as u64 + 1).wrapping_mul(0xD1B5_4A32_D192_ED03) | 1);
        for _ in 0..4 {
            rng.next();
        }
        let (soup, what) = make(family, &mut rng);
        let name = format!("s{seed}_{i:03}_{family}");
        soup.write(&dir.join(format!("{name}.stl")))?;
        writeln!(list, "{name}\t{what}\t{} triangles", soup.0.len())?;
        println!("{name}: {what}, {} triangles", soup.0.len());
    }
    Ok(())
}
