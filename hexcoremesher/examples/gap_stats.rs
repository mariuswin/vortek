//! How much of a gap boundary the plain Delaunay mesh of its points
//! already contains: the facet edges it has, and the facets its tet faces
//! tile. What it lacks is what boundary recovery has to restore.
//!
//!     cargo run --release --example gap_stats -- <gap.poly>...
//!
//! The .poly files are what the mesher hands TetGen (`<case>/tetgen/gap.poly`).

use hexcoremesher::tet::delaunay::Delaunay;
use hexcoremesher::HashSet;

struct Poly {
    points: Vec<[f64; 3]>,
    facets: Vec<Vec<u32>>,
}

fn read_poly(path: &str) -> Poly {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut lines = text.lines().map(|l| l.split('#').next().unwrap_or("").trim()).filter(|l| !l.is_empty());
    let nums = |l: &str| l.split_whitespace().map(|t| t.parse::<f64>().unwrap()).collect::<Vec<f64>>();
    let n = nums(lines.next().unwrap())[0] as usize;
    let points = (0..n)
        .map(|_| {
            let v = nums(lines.next().unwrap());
            [v[1], v[2], v[3]]
        })
        .collect();
    let nf = nums(lines.next().unwrap())[0] as usize;
    let mut facets = Vec::with_capacity(nf);
    for _ in 0..nf {
        let _header = lines.next();
        let v = nums(lines.next().unwrap());
        facets.push(v[1..].iter().map(|&x| x as u32).collect());
    }
    Poly { points, facets }
}

fn area(p: &[[f64; 3]], a: u32, b: u32, c: u32) -> f64 {
    let (a, b, c) = (p[a as usize], p[b as usize], p[c as usize]);
    let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let x = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    0.5 * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
}

fn main() {
    for path in std::env::args().skip(1) {
        let poly = read_poly(&path);
        let t = std::time::Instant::now();
        let d = Delaunay::new(&poly.points).expect("delaunay");
        let took = t.elapsed();
        let mut edges: HashSet<(u32, u32)> = HashSet::default();
        let mut faces: HashSet<[u32; 3]> = HashSet::default();
        for (i, tet) in d.tets.iter().enumerate() {
            if !d.alive[i] {
                continue;
            }
            let v = tet.v;
            for a in 0..4 {
                for b in a + 1..4 {
                    edges.insert((v[a].min(v[b]), v[a].max(v[b])));
                }
                let mut f: Vec<u32> = (0..4).filter(|&k| k != a).map(|k| v[k]).collect();
                f.sort_unstable();
                faces.insert([f[0], f[1], f[2]]);
            }
        }
        let mut segments: HashSet<(u32, u32)> = HashSet::default();
        for f in &poly.facets {
            for i in 0..f.len() {
                let (a, b) = (f[i], f[(i + 1) % f.len()]);
                segments.insert((a.min(b), a.max(b)));
            }
        }
        let missing_segments = segments.iter().filter(|s| !edges.contains(s)).count();
        let (mut covered, mut by_size) = (0usize, std::collections::BTreeMap::<usize, (usize, usize)>::new());
        for f in &poly.facets {
            // The facet's own area, as a fan (facets are convex).
            let whole: f64 = (1..f.len() - 1).map(|i| area(&poly.points, f[0], f[i], f[i + 1])).sum();
            let mut tiled = 0.0;
            for i in 0..f.len() {
                for j in i + 1..f.len() {
                    for k in j + 1..f.len() {
                        let mut key = [f[i], f[j], f[k]];
                        key.sort_unstable();
                        if faces.contains(&key) {
                            tiled += area(&poly.points, f[i], f[j], f[k]);
                        }
                    }
                }
            }
            let ok = (tiled - whole).abs() <= 1e-9 * whole;
            covered += ok as usize;
            let e = by_size.entry(f.len()).or_insert((0, 0));
            e.0 += 1;
            e.1 += ok as usize;
        }
        println!(
            "{path}\n  {} points, {} facets, Delaunay {} tets in {took:.2?}\n  facet edges: {} of {} present ({} missing)\n  facets tiled: {} of {} ({} not)",
            poly.points.len(),
            poly.facets.len(),
            d.without_far_points().len(),
            segments.len() - missing_segments,
            segments.len(),
            missing_segments,
            covered,
            poly.facets.len(),
            poly.facets.len() - covered
        );
        for (size, (n, ok)) in by_size {
            println!("    {size}-gons: {ok} of {n} tiled");
        }
    }
}
