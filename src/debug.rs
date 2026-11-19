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
