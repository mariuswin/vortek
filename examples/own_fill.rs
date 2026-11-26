//! Our own tet mesher on a gap boundary TetGen was given, side by side
//! with TetGen's result: the volume filled must be the same.
//!
//!     cargo run --release --example own_fill -- <tetgen dir>...
//!
//! A tetgen dir is `<case>/tetgen` with `gap.poly` (the input) and
//! `gap.1.node`, `gap.1.ele` (TetGen's output).

use hexcoremesher::tetfill::{GapBoundary, MARK_CORE, Source};

fn numbers(l: &str) -> Vec<f64> {
    l.split('#').next().unwrap_or("").split_whitespace().filter_map(|t| t.parse().ok()).collect()
}

fn read_poly(path: &std::path::Path) -> GapBoundary {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines().map(numbers).filter(|v| !v.is_empty());
    let n = lines.next().unwrap()[0] as usize;
    let points: Vec<[f64; 3]> = (0..n)
        .map(|_| {
            let v = lines.next().unwrap();
            [v[1], v[2], v[3]]
        })
        .collect();
    let nf = lines.next().unwrap()[0] as usize;
    let mut facets = Vec::with_capacity(nf);
    let mut marker = Vec::with_capacity(nf);
    for _ in 0..nf {
        let head = lines.next().unwrap();
        marker.push(*head.get(2).unwrap_or(&0.0) as u32);
        let v = lines.next().unwrap();
        facets.push(v[1..].iter().map(|&x| x as u32).collect::<Vec<u32>>());
    }
    let nh = lines.next().map_or(0, |v| v[0] as usize);
    let holes = (0..nh)
        .map(|_| {
            let v = lines.next().unwrap();
            [v[1], v[2], v[3]]
        })
        .collect();
    let mut source = vec![Source::Layer(0); n];
    for (f, &m) in facets.iter().zip(&marker) {
        for &v in f {
            source[v as usize] = if m == MARK_CORE { Source::Core(v) } else { Source::Layer(v) };
        }
    }
    GapBoundary { points, source, facets, marker, holes }
}

fn volume(p: &[[f64; 3]], t: [u32; 4]) -> f64 {
    let [a, b, c, d] = t.map(|i| p[i as usize]);
    let s = |x: [f64; 3], y: [f64; 3]| [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
    let (u, v, w) = (s(b, a), s(c, a), s(d, a));
    (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0]) + u[2] * (v[0] * w[1] - v[1] * w[0])) / 6.0
}

fn tetgen_volume(dir: &std::path::Path) -> Option<(usize, f64)> {
    let node = std::fs::read_to_string(dir.join("gap.1.node")).ok()?;
    let ele = std::fs::read_to_string(dir.join("gap.1.ele")).ok()?;
    let mut nl = node.lines().map(numbers).filter(|v| !v.is_empty());
    let n = nl.next()?[0] as usize;
    let pts: Vec<[f64; 3]> = (0..n).map(|_| nl.next().map(|v| [v[1], v[2], v[3]]).unwrap()).collect();
    let mut el = ele.lines().map(numbers).filter(|v| !v.is_empty());
    let m = el.next()?[0] as usize;
    let mut vol = 0.0;
    for _ in 0..m {
        let v = el.next()?;
        vol += volume(&pts, [v[1] as u32, v[2] as u32, v[3] as u32, v[4] as u32]).abs();
    }
    Some((m, vol))
}

fn main() {
    for dir in std::env::args().skip(1) {
        let dir = std::path::PathBuf::from(dir);
        let b = read_poly(&dir.join("gap.poly"));
        let t = std::time::Instant::now();
        match hexcoremesher::tet::fill(&b) {
            Err(e) => println!("{}: failed after {:.2?}: {e}", dir.display(), t.elapsed()),
            Ok((fill, report)) => {
                let took = t.elapsed();
                let vols: Vec<f64> = fill.tets.iter().map(|&x| volume(&fill.points, x)).collect();
                let total: f64 = vols.iter().sum();
                let negative = vols.iter().filter(|&&v| v <= 0.0).count();
                let r = &report.recovery;
                println!(
                    "{}\n  ours: {} tets in {took:.2?}, volume {total:.6e}, {negative} not positive; {} steiner points\n  recovered {} of {} missing edges, {} of {} missing faces",
                    dir.display(),
                    fill.tets.len(),
                    r.steiner_points,
                    r.segments_recovered,
                    r.segments_missing,
                    r.faces_recovered,
                    r.faces_missing
                );
                if let Some((m, v)) = tetgen_volume(&dir) {
                    println!("  TetGen: {m} tets, volume {v:.6e}; difference {:.2e}", (total - v).abs() / v);
                }
            }
        }
    }
}
