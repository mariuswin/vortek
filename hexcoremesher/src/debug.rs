//! Debug output: things to look at, not things to mesh with.
//!
//! - `write_vtk`: leaves as hexahedra in a legacy ASCII VTK file, with the
//!   class and level as cell data. Open in ParaView, threshold on `class`.
//! - `slice_png`: an axis-aligned cut through the tree rasterised to a PNG,
//!   cells coloured by class, cell edges and the surface trace drawn on top.
//!   Needs nothing but an image viewer.

use crate::bvh::TriangleBvh;
use crate::classify::{to_int_point, CellClass};
use crate::octree::Octree;
use std::io::Write;

fn class_id(c: CellClass) -> i32 {
    match c {
        CellClass::Core => 0,
        CellClass::Gap => 1,
        CellClass::Cut => 2,
        CellClass::Solid => 3,
    }
}

/// Write the leaves accepted by `keep` as VTK hexahedra.
pub fn write_vtk(
    path: &std::path::Path,
    tree: &Octree,
    class: &[CellClass],
    keep: impl Fn(CellClass) -> bool,
) -> std::io::Result<()> {
    let idx: Vec<usize> = (0..tree.num_cells()).filter(|&i| keep(class[i])).collect();
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    writeln!(w, "# vtk DataFile Version 3.0\nhexcoremesher octree\nASCII\nDATASET UNSTRUCTURED_GRID")?;
    writeln!(w, "POINTS {} double", idx.len() * 8)?;
    // VTK_HEXAHEDRON corner order: bottom face counter-clockwise, then top.
    const ORDER: [[usize; 3]; 8] = [
        [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
        [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
    ];
    for &i in &idx {
        let bb = tree.cell_bbox(&tree.cells()[i]);
        for o in ORDER {
            let p: Vec<f64> = (0..3).map(|a| if o[a] == 0 { bb.min[a] } else { bb.max[a] }).collect();
            writeln!(w, "{} {} {}", p[0], p[1], p[2])?;
        }
    }
    writeln!(w, "CELLS {} {}", idx.len(), idx.len() * 9)?;
    for k in 0..idx.len() {
        let b = 8 * k;
        writeln!(w, "8 {} {} {} {} {} {} {} {}", b, b + 1, b + 2, b + 3, b + 4, b + 5, b + 6, b + 7)?;
    }
    writeln!(w, "CELL_TYPES {}", idx.len())?;
    for _ in &idx {
        writeln!(w, "12")?;
    }
    writeln!(w, "CELL_DATA {}\nSCALARS class int 1\nLOOKUP_TABLE default", idx.len())?;
    for &i in &idx {
        writeln!(w, "{}", class_id(class[i]))?;
    }
    writeln!(w, "SCALARS level int 1\nLOOKUP_TABLE default")?;
    for &i in &idx {
        writeln!(w, "{}", tree.cells()[i].level())?;
    }
    Ok(())
}

fn class_rgb(c: CellClass) -> [u8; 3] {
    match c {
        CellClass::Core => [120, 170, 230],
        CellClass::Gap => [250, 225, 140],
        CellClass::Cut => [235, 120, 100],
        CellClass::Solid => [150, 150, 150],
    }
}

/// Render the plane `axis = value` of the region `[u0,u1] x [v0,v1]` (the
/// two other axes in increasing order) at `width` pixels.
#[allow(clippy::too_many_arguments)]
pub fn slice_png(
    path: &std::path::Path,
    tree: &Octree,
    class: &[CellClass],
    bvh: &TriangleBvh,
    axis: usize,
    value: f64,
    (u0, u1): (f64, f64),
    (v0, v1): (f64, f64),
    width: usize,
) -> std::io::Result<()> {
    let (ua, va) = match axis {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let px = (u1 - u0) / width as f64;
    let height = ((v1 - v0) / px).round().max(1.0) as usize;

    // Leaf per pixel, image rows top-down (v decreasing).
    let mut leaf = vec![usize::MAX; width * height];
    let mut points = vec![[0.0; 3]; width * height];
    for r in 0..height {
        for c in 0..width {
            let mut p = [0.0; 3];
            p[axis] = value;
            p[ua] = u0 + (c as f64 + 0.5) * px;
            p[va] = v1 - (r as f64 + 0.5) * px;
            points[r * width + c] = p;
            if let Some(i) = to_int_point(tree, p).and_then(|q| tree.leaf_containing(q)) {
                leaf[r * width + c] = i;
            }
        }
    }

    let mut rgb = vec![255u8; width * height * 3];
    for r in 0..height {
        for c in 0..width {
            let k = r * width + c;
            let i = leaf[k];
            let mut col = if i == usize::MAX { [255, 255, 255] } else { class_rgb(class[i]) };
            let edge = (c > 0 && leaf[k - 1] != i) || (r > 0 && leaf[k - width] != i);
            if edge {
                col = [col[0] / 3, col[1] / 3, col[2] / 3];
            }
            // Surface trace: only worth asking near cut cells.
            if i != usize::MAX && class[i] == CellClass::Cut {
                if let Some(hit) = bvh.closest_point(points[k]) {
                    if hit.dist2.sqrt() < 0.75 * px {
                        col = [0, 0, 0];
                    }
                }
            }
            rgb[3 * k..3 * k + 3].copy_from_slice(&col);
        }
    }
    write_png(path, width, height, &rgb)
}

/// Minimal RGB8 PNG encoder on top of flate2.
pub fn write_png(path: &std::path::Path, width: usize, height: usize, rgb: &[u8]) -> std::io::Result<()> {
    fn chunk(out: &mut Vec<u8>, kind: &[u8; 4], data: &[u8]) {
        out.extend_from_slice(&(data.len() as u32).to_be_bytes());
        let mut crc = flate2::Crc::new();
        crc.update(kind);
        crc.update(data);
        out.extend_from_slice(kind);
        out.extend_from_slice(data);
        out.extend_from_slice(&crc.sum().to_be_bytes());
    }
    let mut raw = Vec::with_capacity(height * (1 + 3 * width));
    for r in 0..height {
        raw.push(0); // filter: none
        raw.extend_from_slice(&rgb[r * width * 3..(r + 1) * width * 3]);
    }
    let mut z = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
    z.write_all(&raw)?;
    let idat = z.finish()?;

    let mut ihdr = Vec::new();
    ihdr.extend_from_slice(&(width as u32).to_be_bytes());
    ihdr.extend_from_slice(&(height as u32).to_be_bytes());
    ihdr.extend_from_slice(&[8, 2, 0, 0, 0]); // 8 bit, RGB, deflate, no filter, no interlace

    let mut out = vec![0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a];
    chunk(&mut out, b"IHDR", &ihdr);
    chunk(&mut out, b"IDAT", &idat);
    chunk(&mut out, b"IEND", &[]);
    std::fs::write(path, out)
}

/// Render a triangle surface to a PNG: orthographic view along `view`
/// (pointing from the eye into the scene), flat headlight shading, and every
/// triangle edge drawn as a thin dark line. Enough to judge a surface mesh by
/// eye without leaving the terminal.
pub fn render_surface_png(
    path: &std::path::Path,
    s: &crate::stl::TriSurface,
    view: [f64; 3],
    width: usize,
    height: usize,
) -> std::io::Result<()> {
    use crate::geom::{cross, dot, normalize, sub};
    let w = normalize([-view[0], -view[1], -view[2]]).expect("zero view direction");
    let up = if w[2].abs() > 0.9 { [0.0, 1.0, 0.0] } else { [0.0, 0.0, 1.0] };
    let u = normalize(cross(up, w)).unwrap();
    let v = cross(w, u);

    let proj: Vec<[f64; 3]> = s.points.iter().map(|p| [dot(*p, u), dot(*p, v), dot(*p, w)]).collect();
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in &proj {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let scale = 0.92 * (width as f64 / (hi[0] - lo[0])).min(height as f64 / (hi[1] - lo[1]));
    let off = [
        0.5 * (width as f64 - scale * (hi[0] - lo[0])),
        0.5 * (height as f64 - scale * (hi[1] - lo[1])),
    ];
    let screen: Vec<[f64; 3]> = proj
        .iter()
        .map(|p| [off[0] + scale * (p[0] - lo[0]), height as f64 - (off[1] + scale * (p[1] - lo[1])), p[2]])
        .collect();

    let mut zbuf = vec![f64::NEG_INFINITY; width * height];
    let mut rgb = vec![255u8; width * height * 3];
    for t in &s.tris {
        let [a, b, c] = [screen[t[0] as usize], screen[t[1] as usize], screen[t[2] as usize]];
        let area = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        if area.abs() < 1e-12 {
            continue;
        }
        let n = normalize(cross(
            sub(s.points[t[1] as usize], s.points[t[0] as usize]),
            sub(s.points[t[2] as usize], s.points[t[0] as usize]),
        ))
        .unwrap_or([0.0; 3]);
        let facing = dot(n, w);
        let shade = 0.25 + 0.75 * facing.abs();
        // Back faces in a warmer tone: shows inverted or open regions.
        let base = if facing >= 0.0 { [170.0, 200.0, 235.0] } else { [235.0, 170.0, 150.0] };
        let col = [(base[0] * shade) as u8, (base[1] * shade) as u8, (base[2] * shade) as u8];
        let edge_len = [
            ((c[0] - b[0]).powi(2) + (c[1] - b[1]).powi(2)).sqrt(),
            ((a[0] - c[0]).powi(2) + (a[1] - c[1]).powi(2)).sqrt(),
            ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2)).sqrt(),
        ];
        let x0 = a[0].min(b[0]).min(c[0]).floor().max(0.0) as usize;
        let x1 = (a[0].max(b[0]).max(c[0]).ceil() as usize).min(width - 1);
        let y0 = a[1].min(b[1]).min(c[1]).floor().max(0.0) as usize;
        let y1 = (a[1].max(b[1]).max(c[1]).ceil() as usize).min(height - 1);
        for y in y0..=y1 {
            for x in x0..=x1 {
                let (px, py) = (x as f64 + 0.5, y as f64 + 0.5);
                let l0 = ((b[0] - px) * (c[1] - py) - (b[1] - py) * (c[0] - px)) / area;
                let l1 = ((c[0] - px) * (a[1] - py) - (c[1] - py) * (a[0] - px)) / area;
                let l2 = 1.0 - l0 - l1;
                if l0 < 0.0 || l1 < 0.0 || l2 < 0.0 {
                    continue;
                }
                let z = l0 * a[2] + l1 * b[2] + l2 * c[2];
                let k = y * width + x;
                if z <= zbuf[k] {
                    continue;
                }
                zbuf[k] = z;
                // Pixel distance to the nearest edge: barycentric times
                // twice the area over that edge's length.
                let d = [l0, l1, l2]
                    .iter()
                    .zip(edge_len)
                    .map(|(l, e)| l * area.abs() / e)
                    .fold(f64::INFINITY, f64::min);
                let px_col = if d < 0.7 { [40, 40, 50] } else { col };
                rgb[3 * k..3 * k + 3].copy_from_slice(&px_col);
            }
        }
    }
    write_png(path, width, height, &rgb)
}

/// Cut one or more polyMeshes with the plane `axis = value` and draw the
/// cell outlines in that plane, each mesh in its own colour. Region
/// `[u0,u1] x [v0,v1]` over the other two axes in increasing order.
#[allow(clippy::too_many_arguments)]
pub fn slice_meshes_png(
    path: &std::path::Path,
    meshes: &[(&crate::polymesh::PolyMesh, [u8; 3])],
    axis: usize,
    value: f64,
    (u0, u1): (f64, f64),
    (v0, v1): (f64, f64),
    width: usize,
) -> std::io::Result<()> {
    let (ua, va) = match axis {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let px = (u1 - u0) / width as f64;
    let height = ((v1 - v0) / px).round().max(1.0) as usize;
    let mut rgb = vec![255u8; width * height * 3];
    let to_px = |p: [f64; 3]| ((p[ua] - u0) / px, (v1 - p[va]) / px);

    for (mesh, col) in meshes {
        for face in &mesh.faces {
            let mut cuts: Vec<[f64; 3]> = Vec::with_capacity(2);
            for k in 0..face.len() {
                let a = mesh.points[face[k] as usize];
                let b = mesh.points[face[(k + 1) % face.len()] as usize];
                let (da, db) = (a[axis] - value, b[axis] - value);
                if (da < 0.0) != (db < 0.0) {
                    let t = da / (da - db);
                    cuts.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])]);
                }
            }
            if cuts.len() < 2 {
                continue;
            }
            let (x0, y0) = to_px(cuts[0]);
            let (x1, y1) = to_px(cuts[1]);
            let steps = ((x1 - x0).abs().max((y1 - y0).abs()).ceil() as usize).max(1);
            if steps > 4 * (width + height) {
                continue; // off-screen giant face, not worth drawing
            }
            for s in 0..=steps {
                let t = s as f64 / steps as f64;
                let (x, y) = (x0 + t * (x1 - x0), y0 + t * (y1 - y0));
                if x >= 0.0 && y >= 0.0 && (x as usize) < width && (y as usize) < height {
                    let k = (y as usize) * width + x as usize;
                    rgb[3 * k..3 * k + 3].copy_from_slice(col);
                }
            }
        }
    }
    write_png(path, width, height, &rgb)
}
