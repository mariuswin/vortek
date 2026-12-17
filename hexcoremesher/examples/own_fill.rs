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

/// Interior faces whose two tets are not locally Delaunay: the far corner
/// of one strictly inside the other's circumsphere.
fn not_delaunay(points: &[[f64; 3]], tets: &[[u32; 4]]) -> usize {
    use hexcoremesher::tet::predicates::{insphere, orient};
    let mut faces: std::collections::HashMap<[u32; 3], Vec<(usize, u32)>> = Default::default();
    for (i, t) in tets.iter().enumerate() {
        for k in 0..4 {
            let mut f: Vec<u32> = (0..4).filter(|&j| j != k).map(|j| t[j]).collect();
            f.sort_unstable();
            faces.entry([f[0], f[1], f[2]]).or_default().push((i, t[k]));
        }
    }
    let mut bad = 0;
    for v in faces.values() {
        if v.len() != 2 {
            continue;
        }
        let t = tets[v[0].0].map(|i| &points[i as usize]);
        // TetFill's orientation is the opposite of the predicates'.
        let (a, b, c, d) = if orient(t[0], t[1], t[2], t[3]) > 0.0 { (t[0], t[1], t[2], t[3]) } else { (t[0], t[2], t[1], t[3]) };
        if insphere(a, b, c, d, &points[v[1].1 as usize]) > 0.0 {
            bad += 1;
        }
    }
    bad
}

/// The median dual seen per interior edge: the face between the cells of
/// its ends is the ring of tet centroids round it (dual.rs drops the face
/// centroids); its tilt against the edge, in degrees. For edges between
/// two added points (`a >= nb` and `b >= nb`) and the others: mean, and
/// how many over 30 and 40.
fn dual_tilt(points: &[[f64; 3]], tets: &[[u32; 4]], nb: usize) -> String {
    let mut ring: std::collections::HashMap<(u32, u32), Vec<(usize, [u32; 2])>> = Default::default();
    for (i, t) in tets.iter().enumerate() {
        for a in 0..4 {
            for b in a + 1..4 {
                let o: Vec<u32> = (0..4).filter(|&k| k != a && k != b).map(|k| t[k]).collect();
                let key = (t[a].min(t[b]), t[a].max(t[b]));
                ring.entry(key).or_default().push((i, [o[0], o[1]]));
            }
        }
    }
    let g = |i: usize| {
        let p = tets[i].map(|v| points[v as usize]);
        [0, 1, 2].map(|k| (p[0][k] + p[1][k] + p[2][k] + p[3][k]) / 4.0)
    };
    let mut stats = [(0usize, 0.0f64, 0usize, 0usize); 2];
    for (&(a, b), around) in &ring {
        // Order the ring: consecutive tets share one of the other corners.
        let mut order = vec![around[0]];
        let mut used = vec![false; around.len()];
        used[0] = true;
        let mut cur = around[0].1[1];
        let mut closed = false;
        loop {
            let Some(j) = (0..around.len()).find(|&j| !used[j] && around[j].1.contains(&cur)) else { break };
            used[j] = true;
            let o = around[j].1;
            cur = if o[0] == cur { o[1] } else { o[0] };
            order.push(around[j]);
            if cur == around[0].1[0] {
                closed = used.iter().all(|&u| u);
                break;
            }
        }
        if !closed {
            continue;
        }
        let (pa, pb) = (points[a as usize], points[b as usize]);
        let m = [0, 1, 2].map(|k| 0.5 * (pa[k] + pb[k]));
        let mut s = [0.0; 3];
        for w in 0..order.len() {
            let (x, y) = (g(order[w].0), g(order[(w + 1) % order.len()].0));
            let (u, v) = ([0, 1, 2].map(|k| x[k] - m[k]), [0, 1, 2].map(|k| y[k] - m[k]));
            s[0] += u[1] * v[2] - u[2] * v[1];
            s[1] += u[2] * v[0] - u[0] * v[2];
            s[2] += u[0] * v[1] - u[1] * v[0];
        }
        let e = [0, 1, 2].map(|k| pb[k] - pa[k]);
        let c = (s[0] * e[0] + s[1] * e[1] + s[2] * e[2]).abs()
            / ((s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt() * (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt());
        let deg = c.clamp(-1.0, 1.0).acos().to_degrees();
        let st = &mut stats[((a as usize) < nb || (b as usize) < nb) as usize];
        st.0 += 1;
        st.1 += deg;
        st.2 += (deg > 30.0) as usize;
        st.3 += (deg > 40.0) as usize;
    }
    let f = |s: (usize, f64, usize, usize)| format!("{} edges mean {:.2} >30 {} >40 {}", s.0, s.1 / s.0.max(1) as f64, s.2, s.3);
    format!("dual tilt, inner edges: {}; edges at the boundary: {}", f(stats[0]), f(stats[1]))
}

/// Nodes whose median-dual cell (a quarter of each tet round it) is much
/// bigger than its neighbours': the worst ratios to the neighbours' mean,
/// and the given nodes in detail.
fn dual_volumes(points: &[[f64; 3]], tets: &[[u32; 4]], nb: usize, show: &[u32]) -> String {
    let n = points.len();
    let mut vol = vec![0.0; n];
    let mut count = vec![0usize; n];
    let mut longest = vec![0.0f64; n];
    let mut nbr: Vec<Vec<u32>> = vec![Vec::new(); n];
    for &t in tets {
        let v = volume(points, t).abs() / 4.0;
        for i in 0..4 {
            let a = t[i] as usize;
            vol[a] += v;
            count[a] += 1;
            for j in 0..4 {
                if i != j {
                    let b = t[j];
                    nbr[a].push(b);
                    let p = points[a];
                    let q = points[b as usize];
                    longest[a] = longest[a].max(((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt());
                }
            }
        }
    }
    let mut ratio: Vec<(f64, usize)> = (0..n)
        .filter(|&a| count[a] > 0)
        .map(|a| {
            let mut l = nbr[a].clone();
            l.sort_unstable();
            l.dedup();
            let m = l.iter().map(|&b| vol[b as usize]).sum::<f64>() / l.len().max(1) as f64;
            (vol[a] / m.max(1e-300), a)
        })
        .collect();
    ratio.sort_by(|x, y| y.0.partial_cmp(&x.0).unwrap());
    let mut out = format!(
        "dual volume over neighbours' mean: > 5: {}, > 10: {}; worst:",
        ratio.iter().filter(|r| r.0 > 5.0).count(),
        ratio.iter().filter(|r| r.0 > 10.0).count()
    );
    for &(r, a) in ratio.iter().take(5) {
        out += &format!(" {a}{} x{r:.1} ({} tets, longest {:.2e})", if a < nb { "" } else { "s" }, count[a], longest[a]);
    }
    for &a in show {
        let a = a as usize;
        if a < n {
            out += &format!("\n          node {a}: dual volume {:.2e}, {} tets, longest edge {:.2e}", vol[a], count[a], longest[a]);
        }
    }
    out
}

/// The dual faces of boundary edges ("edge runs"): edge midpoint, the
/// centroid of the boundary face at one end of the run of tets round the
/// edge, their centroids, the boundary face at the other end. Their tilt
/// against the edge: how many over 60, 75 and 85 degrees, and the worst.
fn run_tilt(points: &[[f64; 3]], tets: &[[u32; 4]]) -> String {
    let mut ring: std::collections::HashMap<(u32, u32), Vec<(usize, [u32; 2])>> = Default::default();
    for (i, t) in tets.iter().enumerate() {
        for a in 0..4 {
            for b in a + 1..4 {
                let o: Vec<u32> = (0..4).filter(|&k| k != a && k != b).map(|k| t[k]).collect();
                ring.entry((t[a].min(t[b]), t[a].max(t[b]))).or_default().push((i, [o[0], o[1]]));
            }
        }
    }
    let pt = |i: u32| points[i as usize];
    let mean = |ps: &[[f64; 3]]| {
        let n = ps.len() as f64;
        [0, 1, 2].map(|k| ps.iter().map(|p| p[k]).sum::<f64>() / n)
    };
    let (mut n60, mut n75, mut n85, mut worst, mut total) = (0, 0, 0, (0.0f64, [0.0; 3]), 0);
    for (&(a, b), around) in &ring {
        // An open run: some other corner appears once only.
        let mut count: std::collections::HashMap<u32, u32> = Default::default();
        for (_, o) in around {
            for &x in o {
                *count.entry(x).or_insert(0) += 1;
            }
        }
        let ends: Vec<u32> = count.iter().filter(|(_, &c)| c == 1).map(|(&x, _)| x).collect();
        if ends.len() != 2 {
            continue;
        }
        // Walk the run from one end.
        let mut poly = vec![mean(&[pt(a), pt(b)]), mean(&[pt(a), pt(b), pt(ends[0])])];
        let mut used = vec![false; around.len()];
        let mut cur = ends[0];
        loop {
            let Some(j) = (0..around.len()).find(|&j| !used[j] && around[j].1.contains(&cur)) else { break };
            used[j] = true;
            let t = tets[around[j].0];
            poly.push(mean(&t.map(pt)));
            let o = around[j].1;
            cur = if o[0] == cur { o[1] } else { o[0] };
        }
        if cur != ends[1] || used.iter().any(|u| !u) {
            continue;
        }
        poly.push(mean(&[pt(a), pt(b), pt(ends[1])]));
        let m = poly[0];
        let mut s = [0.0; 3];
        for w in 0..poly.len() {
            let (x, y) = (poly[w], poly[(w + 1) % poly.len()]);
            let (u, v) = ([0, 1, 2].map(|k| x[k] - m[k]), [0, 1, 2].map(|k| y[k] - m[k]));
            s[0] += u[1] * v[2] - u[2] * v[1];
            s[1] += u[2] * v[0] - u[0] * v[2];
            s[2] += u[0] * v[1] - u[1] * v[0];
        }
        let (pa, pb) = (pt(a), pt(b));
        let e = [0, 1, 2].map(|k| pb[k] - pa[k]);
        let c = (s[0] * e[0] + s[1] * e[1] + s[2] * e[2]).abs() / ((s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt() * (e[0] * e[0] + e[1] * e[1] + e[2] * e[2]).sqrt());
        let deg = c.clamp(-1.0, 1.0).acos().to_degrees();
        total += 1;
        n60 += (deg > 60.0) as usize;
        n75 += (deg > 75.0) as usize;
        n85 += (deg > 85.0) as usize;
        if deg > worst.0 {
            worst = (deg, m);
        }
    }
    format!("edge runs: {total}, tilt > 60: {n60}, > 75: {n75}, > 85: {n85}, worst {:.1} at {:.4?}", worst.0, worst.1)
}

/// The polyhedra of the added points (always inside the gap) three ways,
/// and their non-orthogonality as OpenFOAM computes it (face area vector
/// against the line between cell centroids): the face of an edge is the
/// ring round it of the tets' centroids (the median dual, as dual.rs builds
/// it), of their circumcentres (Voronoi), or of their circumcentres pulled
/// back into the tet along the line to the centroid where they lie outside
/// (clipped Voronoi).
fn dual_compare(points: &[[f64; 3]], tets: &[[u32; 4]], nb: usize) -> String {
    use hexcoremesher::tet::refine::circumcentre;
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let n = points.len();
    // Per tet: centroid, circumcentre, clipped circumcentre.
    let mut outside = 0usize;
    let mut far = 0usize;
    let mut verts: [Vec<[f64; 3]>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for &t in tets {
        let p = t.map(|i| points[i as usize]);
        let g = [0, 1, 2].map(|k| (p[0][k] + p[1][k] + p[2][k] + p[3][k]) / 4.0);
        let c = circumcentre(p).unwrap_or(g);
        // Barycentric coordinates of c; clip the segment g -> c at the tet.
        let vol = |a: [f64; 3], b: [f64; 3], cc: [f64; 3], d: [f64; 3]| dot(sub(a, d), cross(sub(b, d), sub(cc, d)));
        let total = vol(p[0], p[1], p[2], p[3]);
        let bary = |x: [f64; 3]| {
            [
                vol(x, p[1], p[2], p[3]) / total,
                vol(p[0], x, p[2], p[3]) / total,
                vol(p[0], p[1], x, p[3]) / total,
                vol(p[0], p[1], p[2], x) / total,
            ]
        };
        let bc = bary(c);
        let mut lam: f64 = 1.0;
        for k in 0..4 {
            if bc[k] < 0.0 {
                // g has 1/4; along g + l (c - g) coordinate k is 1/4 + l (bc - 1/4).
                lam = lam.min(0.25 / (0.25 - bc[k]));
            }
        }
        if lam < 1.0 {
            outside += 1;
        }
        if bc.iter().any(|&b| b < -1.0) {
            far += 1;
        }
        let clipped = [0, 1, 2].map(|k| g[k] + lam * (c[k] - g[k]));
        verts[0].push(g);
        verts[1].push(c);
        verts[2].push(clipped);
    }
    // Rings round edges, ordered; only closed ones.
    let mut ring: std::collections::HashMap<(u32, u32), Vec<(usize, [u32; 2])>> = Default::default();
    for (i, t) in tets.iter().enumerate() {
        for a in 0..4 {
            for b in a + 1..4 {
                if (t[a] as usize) < nb && (t[b] as usize) < nb {
                    continue;
                }
                let o: Vec<u32> = (0..4).filter(|&k| k != a && k != b).map(|k| t[k]).collect();
                ring.entry((t[a].min(t[b]), t[a].max(t[b]))).or_default().push((i, [o[0], o[1]]));
            }
        }
    }
    let mut faces: Vec<((u32, u32), Vec<usize>)> = Vec::new();
    for (&(a, b), around) in &ring {
        let mut order = vec![around[0].0];
        let mut used = vec![false; around.len()];
        used[0] = true;
        let mut cur = around[0].1[1];
        let mut closed = false;
        loop {
            let Some(j) = (0..around.len()).find(|&j| !used[j] && around[j].1.contains(&cur)) else { break };
            used[j] = true;
            let o = around[j].1;
            cur = if o[0] == cur { o[1] } else { o[0] };
            order.push(around[j].0);
            if cur == around[0].1[0] {
                closed = used.iter().all(|&u| u);
                break;
            }
        }
        if closed {
            // Orient the ring so that its area points from a to b.
            faces.push(((a, b), order));
        }
    }
    let mut out = format!("circumcentres outside their tet: {outside} of {} ({far} far out)", tets.len());
    for (name, vs) in ["median", "voronoi", "clipped"].iter().zip(&verts) {
        // Face centre and area vector (OpenFOAM style: triangles from the
        // mean of the points), oriented from a to b.
        let face = |a: u32, b: u32, ord: &[usize]| -> ([f64; 3], [f64; 3]) {
            let m = ord.len() as f64;
            let est = [0, 1, 2].map(|k| ord.iter().map(|&t| vs[t][k]).sum::<f64>() / m);
            let (mut area, mut wsum, mut cen) = ([0.0; 3], 0.0, [0.0; 3]);
            for w in 0..ord.len() {
                let (x, y) = (vs[ord[w]], vs[ord[(w + 1) % ord.len()]]);
                let nrm = cross(sub(x, est), sub(y, est));
                let mag = dot(nrm, nrm).sqrt();
                area = [area[0] + 0.5 * nrm[0], area[1] + 0.5 * nrm[1], area[2] + 0.5 * nrm[2]];
                wsum += mag;
                for k in 0..3 {
                    cen[k] += mag * (x[k] + y[k] + est[k]) / 3.0;
                }
            }
            let cen = if wsum > 0.0 { cen.map(|c| c / wsum) } else { est };
            let e = sub(points[b as usize], points[a as usize]);
            if dot(area, e) < 0.0 {
                area = area.map(|x| -x);
            }
            (cen, area)
        };
        let fa: Vec<([f64; 3], [f64; 3])> = faces.iter().map(|((a, b), ord)| face(*a, *b, ord)).collect();
        // Cells of the added points: centroid and volume from pyramids on
        // their faces (area pointing out of the cell).
        let mut cell_faces: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for (i, ((a, b), _)) in faces.iter().enumerate() {
            cell_faces[*a as usize].push((i, 1.0));
            cell_faces[*b as usize].push((i, -1.0));
        }
        let mut centre = vec![[0.0; 3]; n];
        let mut bad_volume = 0;
        for v in nb..n {
            let cf = &cell_faces[v];
            if cf.is_empty() {
                continue;
            }
            let est = [0, 1, 2].map(|k| cf.iter().map(|&(i, _)| fa[i].0[k]).sum::<f64>() / cf.len() as f64);
            let (mut vol, mut c) = (0.0, [0.0; 3]);
            for &(i, sgn) in cf {
                let (fc, ar) = fa[i];
                let pv = sgn * dot(ar, sub(fc, est)) / 3.0;
                vol += pv;
                for k in 0..3 {
                    c[k] += pv * (0.75 * fc[k] + 0.25 * est[k]);
                }
            }
            if vol <= 0.0 {
                bad_volume += 1;
            }
            centre[v] = if vol.abs() > 0.0 { c.map(|x| x / vol) } else { est };
        }
        let (mut count, mut sum, mut over40, mut over60, mut worst, mut pyr) = (0usize, 0.0, 0, 0, 0.0f64, 0);
        for (i, ((a, b), _)) in faces.iter().enumerate() {
            if (*a as usize) < nb || (*b as usize) < nb {
                continue;
            }
            let (fc, ar) = fa[i];
            let d = sub(centre[*b as usize], centre[*a as usize]);
            let c = dot(ar, d) / (dot(ar, ar).sqrt() * dot(d, d).sqrt());
            let deg = c.clamp(-1.0, 1.0).acos().to_degrees();
            count += 1;
            sum += deg;
            over40 += (deg > 40.0) as usize;
            over60 += (deg > 60.0) as usize;
            worst = worst.max(deg);
            if dot(ar, sub(fc, centre[*a as usize])) <= 0.0 || dot(ar, sub(centre[*b as usize], fc)) <= 0.0 {
                pyr += 1;
            }
        }
        out += &format!(
            "\n          {name:8}: {count} faces between added points, non-orthogonality mean {:.2}, > 40: {over40}, > 60: {over60}, max {worst:.1}; pyramid failures {pyr}; cells not positive {bad_volume}",
            sum / count.max(1) as f64
        );
    }
    out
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
        "{} tets, {} points, {} faces not Delaunay, volume {vol:.6e}; dihedral < 10: {d10}, < 3: {d3}, min {dmin:.2}; radius-edge > 1.3: {r13}, > 2: {r2}",
        tets.len(),
        points.len(),
        not_delaunay(points, tets)
    )
}

fn main() {
    let quality = (std::env::var("HCM_NOREFINE").is_err()).then(|| {
        let mut q = hexcoremesher::tet::refine::Quality::default();
        if let Some(n) = std::env::var("HCM_ODT").ok().and_then(|v| v.parse().ok()) {
            q.smoothing_rounds = n;
        }
        q
    });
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
                let names = ["delaunay", "recovery", "inside", "refine", "smooth", "slivers", "runs"];
                println!("  seconds: {}", names.iter().zip(report.seconds).map(|(n, s)| format!("{n} {s:.2}")).collect::<Vec<_>>().join(", "));
                println!(
                    "  recovered {} of {} missing edges, {} of {} faces, {} points added; refine {:?}; smooth {:?}; improve {:?}; runs {:?}",
                    r.segments_recovered, r.segments_missing, r.faces_recovered, r.faces_missing, r.steiner_points, report.refine, report.smooth, report.improve, report.runs
                );
                println!("  ours:   {}", stats(&fill.points, &fill.tets));
                if std::env::var_os("HCM_WRITE").is_some() {
                    use std::io::Write;
                    let mut f = std::io::BufWriter::new(std::fs::File::create(dir.join("own.node")).unwrap());
                    writeln!(f, "{} 3 0 1", fill.points.len()).unwrap();
                    for (i, p) in fill.points.iter().enumerate() {
                        let m = match fill.source[i] { Source::Core(_) => 2, Source::Layer(_) => 1, Source::Steiner => 0 };
                        writeln!(f, "{i} {:.17e} {:.17e} {:.17e} {m}", p[0], p[1], p[2]).unwrap();
                    }
                    let mut f = std::io::BufWriter::new(std::fs::File::create(dir.join("own.ele")).unwrap());
                    writeln!(f, "{} 4 0", fill.tets.len()).unwrap();
                    for (i, t) in fill.tets.iter().enumerate() {
                        writeln!(f, "{i} {} {} {} {}", t[0], t[1], t[2], t[3]).unwrap();
                    }
                }
                println!("          {}", dual_tilt(&fill.points, &fill.tets, b.points.len()));
                println!("          {}", run_tilt(&fill.points, &fill.tets));
                if std::env::var_os("HCM_DUALCMP").is_some() {
                    println!("  duals:  {}", dual_compare(&fill.points, &fill.tets, b.points.len()));
                }
                let show: Vec<u32> = std::env::var("HCM_NODES").ok().map(|v| v.split(',').filter_map(|x| x.parse().ok()).collect()).unwrap_or_default();
                println!("          {}", dual_volumes(&fill.points, &fill.tets, b.points.len(), &show));
                if std::env::var("HCM_SLIVERS").is_ok() {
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
                    for &t in &fill.tets {
                        let p = t.map(|i| fill.points[i as usize]);
                        let d = hexcoremesher::tet::refine::min_dihedral_deg(p);
                        if d < 10.0 && t.iter().any(|&i| fill.source[i as usize] == Source::Steiner) {
                            let k: String = t.iter().map(|&i| match fill.source[i as usize] { Source::Core(_) => 'c', Source::Layer(_) => 'l', Source::Steiner => 's' }).collect();
                            let c = [0, 1, 2].map(|j| (p[0][j] + p[1][j] + p[2][j] + p[3][j]) / 4.0);
                            println!("    sliver {k} {d:.1} deg at {c:.4?}");
                        }
                    }
                }
                if let Some((p, tets)) = tetgen_tets(&dir) {
                    println!("  TetGen: {}", stats(&p, &tets));
                    println!("          {}", dual_tilt(&p, &tets, b.points.len()));
                    println!("          {}", run_tilt(&p, &tets));
                    println!("          {}", dual_volumes(&p, &tets, b.points.len(), &show));
                }
            }
        }
    }
}
