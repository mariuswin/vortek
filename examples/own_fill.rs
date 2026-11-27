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

/// Tets of TetGen's output for the same boundary.
fn tetgen_tets(dir: &std::path::Path) -> Option<(Vec<[f64; 3]>, Vec<[u32; 4]>)> {
    let node = std::fs::read_to_string(dir.join("gap.1.node")).ok()?;
    let ele = std::fs::read_to_string(dir.join("gap.1.ele")).ok()?;
    let mut nl = node.lines().map(numbers).filter(|v| !v.is_empty());
    let n = nl.next()?[0] as usize;
    let pts: Vec<[f64; 3]> = (0..n).map(|_| nl.next().map(|v| [v[1], v[2], v[3]]).unwrap()).collect();
    let mut el = ele.lines().map(numbers).filter(|v| !v.is_empty());
    let m = el.next()?[0] as usize;
    let mut tets = Vec::with_capacity(m);
    for _ in 0..m {
        let v = el.next()?;
        let mut t = [v[1] as u32, v[2] as u32, v[3] as u32, v[4] as u32];
        if volume(&pts, t) < 0.0 {
            t.swap(2, 3);
        }
        tets.push(t);
    }
    Some((pts, tets))
}

/// Tets, volume, and quality: dihedral angles under 10 and 3 degrees, the
/// smallest, radius-edge ratios above 1.3 and 2.
fn stats(points: &[[f64; 3]], tets: &[[u32; 4]]) -> String {
    use hexcoremesher::tet::refine::{min_dihedral_deg, radius_edge};
    let (mut vol, mut d10, mut d3, mut dmin, mut r13, mut r2) = (0.0, 0, 0, 180.0f64, 0, 0);
    for &t in tets {
        vol += volume(points, t);
        let p = t.map(|i| points[i as usize]);
        let d = min_dihedral_deg(p);
        dmin = dmin.min(d);
        d10 += (d < 10.0) as usize;
        d3 += (d < 3.0) as usize;
        let r = radius_edge(p);
        r13 += (r > 1.3) as usize;
        r2 += (r > 2.0) as usize;
    }
    format!(
        "{} tets, {} points, volume {vol:.6e}; dihedral < 10: {d10}, < 3: {d3}, min {dmin:.2}; radius-edge > 1.3: {r13}, > 2: {r2}",
        tets.len(),
        points.len()
    )
}

fn main() {
    let quality = (std::env::var("HCM_NOREFINE").is_err()).then(hexcoremesher::tet::refine::Quality::default);
    for dir in std::env::args().skip(1) {
        let dir = std::path::PathBuf::from(dir);
        let b = read_poly(&dir.join("gap.poly"));
        let t = std::time::Instant::now();
        match hexcoremesher::tet::fill(&b, quality.as_ref()) {
            Err(e) => println!("{}: failed after {:.2?}: {e}", dir.display(), t.elapsed()),
            Ok((fill, report)) => {
                let took = t.elapsed();
                let negative = fill.tets.iter().filter(|&&x| volume(&fill.points, x) <= 0.0).count();
                let r = &report.recovery;
                println!("{}  ({took:.2?}, {negative} not positive)", dir.display());
                println!(
                    "  recovered {} of {} missing edges, {} of {} faces, {} points added; refine {:?}; improve {:?}",
                    r.segments_recovered, r.segments_missing, r.faces_recovered, r.faces_missing, r.steiner_points, report.refine, report.improve
                );
                println!("  ours:   {}", stats(&fill.points, &fill.tets));
                if std::env::var("HCM_SLIVERS").is_ok() {
                    use hexcoremesher::tetfill::Source;
                    let mut by: std::collections::BTreeMap<String, usize> = Default::default();
                    for &t in &fill.tets {
                        let p = t.map(|i| fill.points[i as usize]);
                        if hexcoremesher::tet::refine::min_dihedral_deg(p) < 3.0 {
                            let mut k: Vec<char> = t
                                .iter()
                                .map(|&i| match fill.source[i as usize] {
                                    Source::Core(_) => 'c',
                                    Source::Layer(_) => 'l',
                                    Source::Steiner if (i as usize) < b.points.len() + report.recovery.steiner_points => 'r',
                                    Source::Steiner => 's',
                                })
                                .collect();
                            k.sort();
                            *by.entry(k.into_iter().collect()).or_insert(0) += 1;
                        }
                    }
                    println!("  under 3 degrees by corners (c core, l layer, r recovery, s refinement; r is approximate): {by:?}");
                }
                if let Some((p, tets)) = tetgen_tets(&dir) {
                    println!("  TetGen: {}", stats(&p, &tets));
                }
            }
        }
    }
}
