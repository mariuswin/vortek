//! The DrivAer notchback in a wind tunnel of our own, as one closed STL.
//!
//!     tests/reference/geometries/fetch_drivaer.sh
//!     cargo run --release --example drivaer_in_box
//!
//! The AutoCFD file (workshop case 2a) comes with its whole domain, a road
//! 120 m long and walls 22 m out. We keep the car with its control
//! surfaces (they close the cooling outlet and the wheelhouses) and the
//! piece of road next to it, which has the wheels' contact patches cut out
//! exactly, and build a smaller tunnel round them: the near road is
//! framed by four flat trapezoids out to the tunnel walls. Car and tunnel
//! are one watertight surface.
//!
//! Writes `tests/reference/geometries/drivaer_box.stl.gz` (not kept in the
//! repository) with solids `car`, `floor`, `inlet`, `outlet` and `walls`.
//! Mesh as internal flow, layers on the car:
//!
//!     cargo run --release --example mesh -- drivaer_box 0.004 --inside 15,0,3 --layers car

use hexcoremesher::heal;
use hexcoremesher::remesh::{weld, weld_keep};
use hexcoremesher::stl::{read_stl_file, TriSurface};
use std::collections::HashMap;
use std::io::Write;

/// Tunnel round the car (length about 4.6 m, wheels at x = 0 and 2.79).
const X: (f64, f64) = (-10.0, 25.0);
const HALF_W: f64 = 6.0;
const HEIGHT: f64 = 8.0;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/reference/geometries");
    let path = dir.join("drivaer_notchback.stl.gz");
    let (all, loaded) = read_stl_file(&path).map_err(|e| format!("{}: {e} (run fetch_drivaer.sh first)", path.display()))?;
    println!("{} triangles, {} parts", all.num_tris(), loaded.part_names.len());
    let road = loaded.part_names.iter().position(|n| n == "domain_road_near_viscous").ok_or("no domain_road_near_viscous part")?;
    let is_car: Vec<bool> = loaded.part_names.iter().map(|n| !n.starts_with("domain_")).collect();

    // Car first, then the near road, so the welded triangles keep that order.
    let mut soup = TriSurface { points: all.points.clone(), tris: Vec::new() };
    for (t, &p) in all.tris.iter().zip(&loaded.parts) {
        if is_car[p as usize] {
            soup.tris.push(*t);
        }
    }
    let n_car_in = soup.tris.len();
    for (t, &p) in all.tris.iter().zip(&loaded.parts) {
        if p as usize == road {
            soup.tris.push(*t);
        }
    }
    drop(all);
    // Welding drops degenerate triangles but keeps the order.
    let (mut surf, kept) = weld_keep(&soup, 1e-7);
    drop(soup);
    let n_car = kept.iter().filter(|&&i| i < n_car_in).count();
    println!("car and near road: {} triangles", surf.tris.len());

    // Open edges: the outline of the near road, and small holes to cap.
    let loops = open_loops(&surf);
    let mut outline = None;
    for l in loops {
        if l.len() <= 16 {
            // A pinhole: fan it from its first point.
            for k in 1..l.len() - 1 {
                surf.tris.push([l[0], l[k + 1], l[k]]);
            }
            println!("capped a hole of {} edges", l.len());
        } else if outline.is_none() {
            outline = Some(l);
        } else {
            return Err(format!("more than one large open loop (another of {} edges)", l.len()).into());
        }
    }
    let outline = outline.ok_or("the near road has no outline")?;
    let n_capped = surf.tris.len();

    // The outline has four corners (a trapezoid, narrower at the front):
    // cut it there into four straight sides.
    let snap = surf.points.clone();
    let pt = |v: u32| snap[v as usize];
    let n = outline.len();
    let turn = |i: usize| {
        let (a, b, c) = (pt(outline[(i + n - 1) % n]), pt(outline[i]), pt(outline[(i + 1) % n]));
        let (u, w) = ([b[0] - a[0], b[1] - a[1]], [c[0] - b[0], c[1] - b[1]]);
        let nn = ((u[0] * u[0] + u[1] * u[1]) * (w[0] * w[0] + w[1] * w[1])).sqrt();
        ((u[0] * w[1] - u[1] * w[0]) / nn).abs()
    };
    let corners: Vec<usize> = (0..n).filter(|&i| turn(i) > 0.5).collect();
    if corners.len() != 4 {
        return Err(format!("the near road outline has {} corners, not 4", corners.len()).into());
    }
    let z = outline.iter().map(|&v| pt(v)[2]).sum::<f64>() / n as f64;
    let centre = {
        let c = corners.iter().fold([0.0, 0.0], |s, &i| [s[0] + pt(outline[i])[0] / 4.0, s[1] + pt(outline[i])[1] / 4.0]);
        c
    };
    println!("near road outline: {} points, corners {:?}", n, corners.iter().map(|&i| pt(outline[i])).collect::<Vec<_>>());

    // Frame: four trapezoids, each between two tunnel corners and the side
    // of the near road facing them, as a fan from one tunnel corner.
    let outer = [[X.0, -HALF_W, z], [X.1, -HALF_W, z], [X.1, HALF_W, z], [X.0, HALF_W, z]];
    let mut corner_id = [0u32; 4];
    for (i, c) in outer.iter().enumerate() {
        corner_id[i] = surf.points.len() as u32;
        surf.points.push(*c);
    }
    let mut frame = Vec::new();
    for k in 0..4 {
        let (s0, s1) = (corners[k], corners[(k + 1) % 4]);
        let mut chain: Vec<u32> = Vec::new();
        let mut i = s0;
        loop {
            chain.push(outline[i]);
            if i == s1 {
                break;
            }
            i = (i + 1) % n;
        }
        // Which tunnel side it faces: by the direction from the centre.
        let m = pt(chain[chain.len() / 2]);
        let (dx, dy) = (m[0] - centre[0], m[1] - centre[1]);
        let side = if dy.abs() * (X.1 - X.0) > dx.abs() * 2.0 * HALF_W {
            if dy < 0.0 { 0 } else { 2 }
        } else if dx > 0.0 {
            1
        } else {
            3
        };
        let (a, b) = (corner_id[side], corner_id[(side + 1) % 4]);
        let (pa, pb) = (outer[side], outer[(side + 1) % 4]);
        let d2 = |p: [f64; 3], q: [f64; 3]| (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2);
        // Chain from the end next to `a` to the end next to `b`.
        if d2(pt(chain[0]), pa) + d2(pt(*chain.last().unwrap()), pb) > d2(pt(chain[0]), pb) + d2(pt(*chain.last().unwrap()), pa) {
            chain.reverse();
        }
        for w in chain.windows(2).rev() {
            frame.push([b, w[1], w[0]]);
        }
        frame.push([b, chain[0], a]);
    }
    surf.tris.extend(frame);
    let n_floor = surf.tris.len();

    // Inlet, outlet, sides and roof.
    let top = z + HEIGHT;
    let quad = |q: [[f64; 3]; 4], surf: &mut TriSurface| {
        let ids: Vec<u32> = q
            .iter()
            .map(|p| {
                if let Some(i) = outer.iter().position(|c| c == p) {
                    corner_id[i]
                } else {
                    surf.points.push(*p);
                    (surf.points.len() - 1) as u32
                }
            })
            .collect();
        surf.tris.push([ids[0], ids[1], ids[2]]);
        surf.tris.push([ids[0], ids[2], ids[3]]);
    };
    let c = |x: f64, y: f64, z: f64| [x, y, z];
    quad([c(X.0, -HALF_W, z), c(X.0, -HALF_W, top), c(X.0, HALF_W, top), c(X.0, HALF_W, z)], &mut surf);
    let n_inlet = surf.tris.len();
    quad([c(X.1, -HALF_W, z), c(X.1, HALF_W, z), c(X.1, HALF_W, top), c(X.1, -HALF_W, top)], &mut surf);
    let n_outlet = surf.tris.len();
    quad([c(X.0, -HALF_W, z), c(X.1, -HALF_W, z), c(X.1, -HALF_W, top), c(X.0, -HALF_W, top)], &mut surf);
    quad([c(X.0, HALF_W, z), c(X.0, HALF_W, top), c(X.1, HALF_W, top), c(X.1, HALF_W, z)], &mut surf);
    quad([c(X.0, -HALF_W, top), c(X.1, -HALF_W, top), c(X.1, HALF_W, top), c(X.0, HALF_W, top)], &mut surf);

    let n_total = surf.tris.len();
    let mut closed = weld(&surf, 1e-9);
    if closed.tris.len() != n_total {
        return Err("welding the tunnel removed triangles".into());
    }
    let st = heal::orient_outward(&mut closed);
    let left = open_loops(&closed);
    if !left.is_empty() || st.components != 1 {
        return Err(format!("not one watertight surface: {} open loops, {} pieces", left.len(), st.components).into());
    }
    let solids = [("car", 0..n_car), ("floor", n_car..n_floor), ("inlet", n_floor..n_inlet), ("outlet", n_inlet..n_outlet), ("walls", n_outlet..n_total)];
    let _ = n_capped;
    let out = dir.join("drivaer_box.stl.gz");
    write(&out, &closed, &solids)?;
    println!("{} triangles, written to {}", closed.tris.len(), out.display());
    Ok(())
}

/// Loops of edges used by one triangle only.
fn open_loops(s: &TriSurface) -> Vec<Vec<u32>> {
    let mut count: HashMap<(u32, u32), (u32, (u32, u32))> = HashMap::new();
    for t in &s.tris {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            let e = count.entry((a.min(b), a.max(b))).or_insert((0, (a, b)));
            e.0 += 1;
        }
    }
    // Follow each open edge the other way round, as the hole would be
    // wound to close it.
    let mut next: HashMap<u32, u32> = HashMap::new();
    for (n, (a, b)) in count.values() {
        if *n == 1 {
            next.insert(*b, *a);
        }
    }
    let mut starts: Vec<u32> = next.keys().copied().collect();
    starts.sort_unstable();
    let mut seen = std::collections::HashSet::new();
    let mut loops = Vec::new();
    for s0 in starts {
        if seen.contains(&s0) {
            continue;
        }
        let mut l = vec![s0];
        seen.insert(s0);
        let mut cur = next[&s0];
        while cur != s0 {
            if !seen.insert(cur) {
                break;
            }
            l.push(cur);
            match next.get(&cur) {
                Some(&n) => cur = n,
                None => break,
            }
        }
        loops.push(l);
    }
    loops.sort_by_key(|l| l.len());
    loops
}

fn write(path: &std::path::Path, s: &TriSurface, solids: &[(&str, std::ops::Range<usize>)]) -> std::io::Result<()> {
    let file = std::io::BufWriter::new(std::fs::File::create(path)?);
    let mut gz = flate2::write::GzEncoder::new(file, flate2::Compression::default());
    for (name, range) in solids {
        writeln!(gz, "solid {name}")?;
        for t in range.clone() {
            let [a, b, c] = s.triangle(t);
            let n = s.normal(t).unwrap_or([0.0; 3]);
            writeln!(gz, " facet normal {:e} {:e} {:e}\n  outer loop", n[0], n[1], n[2])?;
            for p in [a, b, c] {
                writeln!(gz, "   vertex {:.9e} {:.9e} {:.9e}", p[0], p[1], p[2])?;
            }
            writeln!(gz, "  endloop\n endfacet")?;
        }
        writeln!(gz, "endsolid {name}")?;
    }
    gz.finish()?;
    Ok(())
}
