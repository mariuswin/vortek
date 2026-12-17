//! Watertight outer-shell surface wrapper for dirty/non-manifold CAD STLs.
//!
//! Turns any triangle soup — with open holes, non-manifold edges, internal
//! components, zero-thickness sheets, or inconsistent normals — into a clean,
//! closed, outward-oriented 2-manifold surface suitable for prism layers and
//! poly-hexcore meshing.
//!
//! Pipeline (rolling-ball morphological closing + well-composed Surface Nets):
//! 1. Compute exact narrow-band unsigned distance to input triangles on a
//!    padded grid, extended via exact 3D Euclidean Distance Transform (EDT).
//! 2. Dilate by `offset + close_radius` and flood-fill exterior fluid from the
//!    grid boundary; everything unreachable becomes the dilated solid (sealing
//!    holes, discarding internal parts, and bridging gaps narrower than
//!    `2 * (offset + close_radius)`).
//! 3. Erode back by `close_radius` via exact 3D EDT from the dilated exterior:
//!    flat and convex faces return to `offset` from the input geometry, while
//!    every concave crease or pocket gets a smooth spherical fillet of radius
//!    `close_radius`.
//! 4. Repair any 2D/3D checkerboard pinches so the sign volume is well-composed
//!    (Latecki 1997), guaranteeing a 100% closed 2-manifold Surface Nets mesh
//!    with near-equilateral triangles and zero slivers.
//! 5. Keep the largest connected component and apply flip-guarded Laplacian
//!    smoothing projected onto the smooth `sdf == 0` level set.

use std::collections::VecDeque;

use crate::bvh::closest_point_on_triangle;
use crate::geom::{add, cross, dot, norm, scale, sub};
use crate::stl::TriSurface;
use crate::HashMap;

#[derive(Clone, Debug)]
pub struct WrapOptions {
    /// Grid spacing `h` in metres.
    pub cell_size: f64,
    /// Final shell offset in metres (default `0.75 * cell_size`).
    /// Zero-thickness sheets gain thickness `~2 * offset`.
    pub offset: f64,
    /// Rolling-ball morphological closing radius in metres (default `2.0 * cell_size`).
    /// Bridges crevices narrower than `2 * (offset + close_radius)` and fillets
    /// every concave corner to at least `close_radius`.
    pub close_radius: f64,
    /// Separable 3D binomial blur passes on the signed distance field (default 3).
    pub smooth_sdf_passes: u32,
    /// Flip-guarded SDF-projected Laplacian smoothing passes (default 10).
    pub smooth_mesh_passes: u32,
    /// Keep only the largest connected component (default true).
    pub keep_largest_only: bool,
}

impl WrapOptions {
    pub fn new(cell_size: f64) -> Self {
        Self {
            cell_size,
            offset: 1.5 * cell_size,
            close_radius: 3.0 * cell_size,
            smooth_sdf_passes: 5,
            smooth_mesh_passes: 14,
            keep_largest_only: true,
        }
    }
}

#[derive(Clone, Debug)]
pub struct WrapStats {
    pub grid: [usize; 3],
    pub components_before: usize,
    pub verts: usize,
    pub tris: usize,
}

/// Build a closed, 2-manifold, outward-oriented outer shell wrapping `surface`.
pub fn wrap_surface(surface: &TriSurface, opts: &WrapOptions) -> (TriSurface, WrapStats) {
    let bb = surface.bbox().expect("wrap_surface: empty surface");
    let h = opts.cell_size;
    assert!(h > 0.0, "cell_size must be positive");
    let offset = opts.offset.max(0.25 * h);
    let close_r = opts.close_radius.max(0.0);
    let dilate_r = offset + close_r;

    // Padding guarantees all 6 outer grid faces stay strictly in dilated exterior.
    let pad = dilate_r + 4.0 * h;
    let origin = [bb.min[0] - pad, bb.min[1] - pad, bb.min[2] - pad];
    let nx = ((bb.max[0] - bb.min[0] + 2.0 * pad) / h).ceil() as usize + 1;
    let ny = ((bb.max[1] - bb.min[1] + 2.0 * pad) / h).ceil() as usize + 1;
    let nz = ((bb.max[2] - bb.min[2] + 2.0 * pad) / h).ceil() as usize + 1;
    let n_total = nx * ny * nz;
    let idx = |x: usize, y: usize, z: usize| (z * ny + y) * nx + x;

    // 1. Narrow-band exact unsigned distance to input triangles, extended by exact 3D EDT.
    let seed_band = 1.5 * h;
    let seed_band2 = seed_band * seed_band;
    let inv_h2 = 1.0 / (h * h);
    let mut d2_vox = vec![1e20f32; n_total];

    for ti in 0..surface.num_tris() {
        let [a, b, c] = surface.triangle(ti);
        let tmin = [
            a[0].min(b[0]).min(c[0]) - seed_band,
            a[1].min(b[1]).min(c[1]) - seed_band,
            a[2].min(b[2]).min(c[2]) - seed_band,
        ];
        let tmax = [
            a[0].max(b[0]).max(c[0]) + seed_band,
            a[1].max(b[1]).max(c[1]) + seed_band,
            a[2].max(b[2]).max(c[2]) + seed_band,
        ];
        let ix0 = (((tmin[0] - origin[0]) / h).floor() as isize).clamp(0, (nx - 1) as isize) as usize;
        let iy0 = (((tmin[1] - origin[1]) / h).floor() as isize).clamp(0, (ny - 1) as isize) as usize;
        let iz0 = (((tmin[2] - origin[2]) / h).floor() as isize).clamp(0, (nz - 1) as isize) as usize;
        let ix1 = (((tmax[0] - origin[0]) / h).ceil() as isize).clamp(0, (nx - 1) as isize) as usize;
        let iy1 = (((tmax[1] - origin[1]) / h).ceil() as isize).clamp(0, (ny - 1) as isize) as usize;
        let iz1 = (((tmax[2] - origin[2]) / h).ceil() as isize).clamp(0, (nz - 1) as isize) as usize;

        for iz in iz0..=iz1 {
            let pz = origin[2] + iz as f64 * h;
            let z_off = iz * ny * nx;
            for iy in iy0..=iy1 {
                let py = origin[1] + iy as f64 * h;
                let yz_off = z_off + iy * nx;
                for ix in ix0..=ix1 {
                    let px = origin[0] + ix as f64 * h;
                    let (_, d2) = closest_point_on_triangle([px, py, pz], a, b, c);
                    if d2 <= seed_band2 {
                        let v = (d2 * inv_h2) as f32;
                        let slot = &mut d2_vox[yz_off + ix];
                        if v < *slot {
                            *slot = v;
                        }
                    }
                }
            }
        }
    }

    let mut mask_dist = vec![1e20f32; n_total];
    for i in 0..n_total {
        if d2_vox[i] <= 0.87 * 0.87 {
            mask_dist[i] = 0.0;
        }
    }
    edt_3d(&mut mask_dist, nx, ny, nz);

    let dilate_vox = (dilate_r / h) as f32;
    let dilate_vox2 = dilate_vox * dilate_vox;
    let is_dilated_solid = |i: usize| -> bool {
        if d2_vox[i] < 1e19 {
            d2_vox[i] <= dilate_vox2
        } else {
            mask_dist[i] <= dilate_vox2
        }
    };

    // 2. Flood-fill exterior fluid of the dilated hull from (0, 0, 0).
    let mut dilated_ext = vec![false; n_total];
    let mut queue = VecDeque::new();
    let seed = idx(0, 0, 0);
    dilated_ext[seed] = true;
    queue.push_back((0usize, 0usize, 0usize));

    while let Some((x, y, z)) = queue.pop_front() {
        let try_push = |nx_: usize, ny_: usize, nz_: usize, ext: &mut [bool], q: &mut VecDeque<(usize, usize, usize)>| {
            let i = idx(nx_, ny_, nz_);
            if !ext[i] && !is_dilated_solid(i) {
                ext[i] = true;
                q.push_back((nx_, ny_, nz_));
            }
        };
        if x > 0 {
            try_push(x - 1, y, z, &mut dilated_ext, &mut queue);
        }
        if x + 1 < nx {
            try_push(x + 1, y, z, &mut dilated_ext, &mut queue);
        }
        if y > 0 {
            try_push(x, y - 1, z, &mut dilated_ext, &mut queue);
        }
        if y + 1 < ny {
            try_push(x, y + 1, z, &mut dilated_ext, &mut queue);
        }
        if z > 0 {
            try_push(x, y, z - 1, &mut dilated_ext, &mut queue);
        }
        if z + 1 < nz {
            try_push(x, y, z + 1, &mut dilated_ext, &mut queue);
        }
    }
    drop(d2_vox);
    drop(mask_dist);

    // 3. Erode back by `close_r` via exact 3D EDT from `dilated_ext`.
    let mut d_in2: Vec<f32> = dilated_ext.iter().map(|&e| if e { 0.0 } else { 1e20 }).collect();
    edt_3d(&mut d_in2, nx, ny, nz);

    let mut d_out2: Vec<f32> = dilated_ext.iter().map(|&e| if e { 1e20 } else { 0.0 }).collect();
    edt_3d(&mut d_out2, nx, ny, nz);

    let hf = h as f32;
    let close_rf = close_r as f32;
    let cap = 4.0 * hf;
    let mut sdf = vec![0.0f32; n_total];
    for i in 0..n_total {
        let val = if dilated_ext[i] {
            close_rf + d_out2[i].sqrt() * hf
        } else {
            close_rf - (d_in2[i].sqrt() - 0.5).max(0.0) * hf
        };
        sdf[i] = val.clamp(-cap, cap);
    }
    drop(d_in2);
    drop(d_out2);
    drop(dilated_ext);

    // Gentle separable 3D binomial blur on the SDF.
    if opts.smooth_sdf_passes > 0 {
        let mut tmp = vec![0.0f32; n_total];
        for _ in 0..opts.smooth_sdf_passes {
            blur_x(&sdf, &mut tmp, nx, ny, nz);
            blur_y(&tmp, &mut sdf, nx, ny, nz);
            blur_z(&sdf, &mut tmp, nx, ny, nz);
            std::mem::swap(&mut sdf, &mut tmp);
        }
    }

    // 4. Make the binary sign field well-composed (zero 2D/3D checkerboard pinches)
    //    and extract a 100% closed 2-manifold Surface Nets mesh.
    let mut inside: Vec<bool> = sdf.iter().map(|&v| v < 0.0).collect();
    // Keep outer boundary strictly exterior.
    for z in 0..nz {
        for y in 0..ny {
            for x in 0..nx {
                if x == 0 || x + 1 == nx || y == 0 || y + 1 == ny || z == 0 || z + 1 == nz {
                    inside[idx(x, y, z)] = false;
                }
            }
        }
    }
    make_well_composed(&mut inside, nx, ny, nz);

    let (mut points, mut tris) = surface_nets(&inside, &sdf, nx, ny, nz, origin, h);
    drop(inside);

    // 5. Connected components: optionally keep only the largest outer shell.
    let (kept_tris, n_comps) = filter_components(&tris, opts.keep_largest_only);
    tris = kept_tris;
    compact_mesh(&mut points, &mut tris);

    // 6. Flip-guarded Laplacian smoothing projected onto the smooth SDF zero level set.
    if opts.smooth_mesh_passes > 0 && !tris.is_empty() {
        sdf_projected_smooth(&mut points, &tris, &sdf, nx, ny, nz, origin, h, opts.smooth_mesh_passes);
    }
    drop(sdf);

    let stats = WrapStats {
        grid: [nx, ny, nz],
        components_before: n_comps,
        verts: points.len(),
        tris: tris.len(),
    };
    (TriSurface { points, tris }, stats)
}

/// Repair every 2D face saddle and 3D cube diagonal pinch monotonically
/// (only flipping `false -> true` inside the padded interior) so the resulting
/// binary volume is well-composed (Latecki 1997).
fn make_well_composed(inside: &mut [bool], nx: usize, ny: usize, nz: usize) {
    let xy = nx * ny;
    let idx = |x: usize, y: usize, z: usize| z * xy + y * nx + x;
    for _pass in 0..64 {
        let mut changed = false;
        // 2D face checkerboards on xy, xz, yz planes.
        for z in 1..nz - 1 {
            for y in 1..ny - 2 {
                for x in 1..nx - 2 {
                    let (a, b, c, d) = (idx(x, y, z), idx(x + 1, y, z), idx(x, y + 1, z), idx(x + 1, y + 1, z));
                    if inside[a] == inside[d] && inside[b] == inside[c] && inside[a] != inside[b] {
                        if !inside[a] {
                            inside[a] = true;
                        } else {
                            inside[b] = true;
                        }
                        changed = true;
                    }
                }
            }
        }
        for y in 1..ny - 1 {
            for z in 1..nz - 2 {
                for x in 1..nx - 2 {
                    let (a, b, c, d) = (idx(x, y, z), idx(x + 1, y, z), idx(x, y, z + 1), idx(x + 1, y, z + 1));
                    if inside[a] == inside[d] && inside[b] == inside[c] && inside[a] != inside[b] {
                        if !inside[a] {
                            inside[a] = true;
                        } else {
                            inside[b] = true;
                        }
                        changed = true;
                    }
                }
            }
        }
        for x in 1..nx - 1 {
            for z in 1..nz - 2 {
                for y in 1..ny - 2 {
                    let (a, b, c, d) = (idx(x, y, z), idx(x, y + 1, z), idx(x, y, z + 1), idx(x, y + 1, z + 1));
                    if inside[a] == inside[d] && inside[b] == inside[c] && inside[a] != inside[b] {
                        if !inside[a] {
                            inside[a] = true;
                        } else {
                            inside[b] = true;
                        }
                        changed = true;
                    }
                }
            }
        }
        // 3D cube diagonal pinches (2 opposite corners of one sign, 6 of the other).
        for z in 1..nz - 2 {
            for y in 1..ny - 2 {
                for x in 1..nx - 2 {
                    let c = [
                        idx(x, y, z),
                        idx(x + 1, y, z),
                        idx(x, y + 1, z),
                        idx(x + 1, y + 1, z),
                        idx(x, y, z + 1),
                        idx(x + 1, y, z + 1),
                        idx(x, y + 1, z + 1),
                        idx(x + 1, y + 1, z + 1),
                    ];
                    let mut n_in = 0usize;
                    let mut mask = 0u8;
                    for k in 0..8 {
                        if inside[c[k]] {
                            n_in += 1;
                            mask |= 1u8 << k;
                        }
                    }
                    // Opposite corner bitmasks: {0,7}=0x81, {1,6}=0x42, {2,5}=0x24, {3,4}=0x18.
                    const OPP: [u8; 4] = [0x81, 0x42, 0x24, 0x18];
                    if n_in == 2 && OPP.contains(&mask) {
                        // Flip one adjacent false corner to bridge the diagonal.
                        for k in 0..8 {
                            if !inside[c[k]] {
                                inside[c[k]] = true;
                                changed = true;
                                break;
                            }
                        }
                    } else if n_in == 6 && OPP.contains(&(!mask)) {
                        // Flip one of the two false corners to true.
                        for k in 0..8 {
                            if !inside[c[k]] {
                                inside[c[k]] = true;
                                changed = true;
                                break;
                            }
                        }
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
}

/// Dual Surface Nets extraction on a well-composed binary sign grid with
/// sub-voxel vertex placement from `sdf`.
fn surface_nets(
    inside: &[bool],
    sdf: &[f32],
    nx: usize,
    ny: usize,
    nz: usize,
    origin: [f64; 3],
    h: f64,
) -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
    let xy = nx * ny;
    let idx = |x: usize, y: usize, z: usize| z * xy + y * nx + x;
    let cnx = nx - 1;
    let cny = ny - 1;
    let cnz = nz - 1;
    let cxy = cnx * cny;
    let cidx = |x: usize, y: usize, z: usize| z * cxy + y * cnx + x;

    let mut cube_vert = vec![u32::MAX; cnx * cny * cnz];
    let mut points: Vec<[f64; 3]> = Vec::new();

    const CUBE_EDGES: [(usize, usize); 12] = [
        (0, 1), (2, 3), (4, 5), (6, 7),
        (0, 2), (1, 3), (4, 6), (5, 7),
        (0, 4), (1, 5), (2, 6), (3, 7),
    ];

    for z in 0..cnz {
        let z0 = origin[2] + z as f64 * h;
        let z1 = z0 + h;
        for y in 0..cny {
            let y0 = origin[1] + y as f64 * h;
            let y1 = y0 + h;
            for x in 0..cnx {
                let c = [
                    idx(x, y, z),
                    idx(x + 1, y, z),
                    idx(x, y + 1, z),
                    idx(x + 1, y + 1, z),
                    idx(x, y, z + 1),
                    idx(x + 1, y, z + 1),
                    idx(x, y + 1, z + 1),
                    idx(x + 1, y + 1, z + 1),
                ];
                let first = inside[c[0]];
                if c[1..].iter().all(|&i| inside[i] == first) {
                    continue;
                }
                let x0 = origin[0] + x as f64 * h;
                let x1 = x0 + h;
                let p = [
                    [x0, y0, z0],
                    [x1, y0, z0],
                    [x0, y1, z0],
                    [x1, y1, z0],
                    [x0, y0, z1],
                    [x1, y0, z1],
                    [x0, y1, z1],
                    [x1, y1, z1],
                ];
                let mut sum = [0.0; 3];
                let mut count = 0usize;
                for &(a, b) in &CUBE_EDGES {
                    if inside[c[a]] != inside[c[b]] {
                        let fa = sdf[c[a]] as f64;
                        let fb = sdf[c[b]] as f64;
                        let t = if (fa < 0.0) != (fb < 0.0) && (fb - fa).abs() > 1e-12 {
                            (-fa / (fb - fa)).clamp(0.1, 0.9)
                        } else {
                            0.5
                        };
                        sum[0] += p[a][0] + t * (p[b][0] - p[a][0]);
                        sum[1] += p[a][1] + t * (p[b][1] - p[a][1]);
                        sum[2] += p[a][2] + t * (p[b][2] - p[a][2]);
                        count += 1;
                    }
                }
                let pos = scale(sum, 1.0 / count as f64);
                let vid = points.len() as u32;
                points.push(pos);
                cube_vert[cidx(x, y, z)] = vid;
            }
        }
    }

    let mut tris: Vec<[u32; 3]> = Vec::new();
    let emit_quad = |tris: &mut Vec<[u32; 3]>, pts: &[[f64; 3]], q: [u32; 4]| {
        // Split along the shorter diagonal for better triangle aspect ratios.
        let d02 = norm(sub(pts[q[0] as usize], pts[q[2] as usize]));
        let d13 = norm(sub(pts[q[1] as usize], pts[q[3] as usize]));
        if d02 <= d13 {
            tris.push([q[0], q[1], q[2]]);
            tris.push([q[0], q[2], q[3]]);
        } else {
            tris.push([q[0], q[1], q[3]]);
            tris.push([q[1], q[2], q[3]]);
        }
    };

    // Emit one quad per sign-changing interior grid edge.
    // X-directed edges: (x, y, z) -> (x+1, y, z), for y in 1..ny-1, z in 1..nz-1
    for z in 1..nz - 1 {
        for y in 1..ny - 1 {
            for x in 0..nx - 1 {
                let a = inside[idx(x, y, z)];
                let b = inside[idx(x + 1, y, z)];
                if a == b {
                    continue;
                }
                let q = [
                    cube_vert[cidx(x, y - 1, z - 1)],
                    cube_vert[cidx(x, y, z - 1)],
                    cube_vert[cidx(x, y, z)],
                    cube_vert[cidx(x, y - 1, z)],
                ];
                if a {
                    emit_quad(&mut tris, &points, q);
                } else {
                    emit_quad(&mut tris, &points, [q[0], q[3], q[2], q[1]]);
                }
            }
        }
    }
    // Y-directed edges: (x, y, z) -> (x, y+1, z), for x in 1..nx-1, z in 1..nz-1
    for z in 1..nz - 1 {
        for y in 0..ny - 1 {
            for x in 1..nx - 1 {
                let a = inside[idx(x, y, z)];
                let b = inside[idx(x, y + 1, z)];
                if a == b {
                    continue;
                }
                let q = [
                    cube_vert[cidx(x - 1, y, z - 1)],
                    cube_vert[cidx(x - 1, y, z)],
                    cube_vert[cidx(x, y, z)],
                    cube_vert[cidx(x, y, z - 1)],
                ];
                if a {
                    emit_quad(&mut tris, &points, q);
                } else {
                    emit_quad(&mut tris, &points, [q[0], q[3], q[2], q[1]]);
                }
            }
        }
    }
    // Z-directed edges: (x, y, z) -> (x, y, z+1), for x in 1..nx-1, y in 1..ny-1
    for z in 0..nz - 1 {
        for y in 1..ny - 1 {
            for x in 1..nx - 1 {
                let a = inside[idx(x, y, z)];
                let b = inside[idx(x, y, z + 1)];
                if a == b {
                    continue;
                }
                let q = [
                    cube_vert[cidx(x - 1, y - 1, z)],
                    cube_vert[cidx(x, y - 1, z)],
                    cube_vert[cidx(x, y, z)],
                    cube_vert[cidx(x - 1, y, z)],
                ];
                if a {
                    emit_quad(&mut tris, &points, q);
                } else {
                    emit_quad(&mut tris, &points, [q[0], q[3], q[2], q[1]]);
                }
            }
        }
    }

    (points, tris)
}

/// Exact 1D squared Euclidean distance transform (Felzenszwalb & Huttenlocher, 2012).
fn edt_1d(f: &[f32], out: &mut [f32], v: &mut [usize], z: &mut [f32]) {
    let n = f.len();
    let mut k: usize = 0;
    v[0] = 0;
    z[0] = f32::NEG_INFINITY;
    z[1] = f32::INFINITY;
    for q in 1..n {
        let fq = f[q];
        if fq >= 1e18 {
            continue;
        }
        loop {
            let vk = v[k];
            let fvk = f[vk];
            if fvk >= 1e18 {
                v[0] = q;
                z[0] = f32::NEG_INFINITY;
                z[1] = f32::INFINITY;
                k = 0;
                break;
            }
            let s = ((fq + (q * q) as f32) - (fvk + (vk * vk) as f32)) / (2.0 * (q as f32 - vk as f32));
            if s <= z[k] {
                if k == 0 {
                    v[0] = q;
                    z[0] = f32::NEG_INFINITY;
                    z[1] = f32::INFINITY;
                    break;
                }
                k -= 1;
            } else {
                k += 1;
                v[k] = q;
                z[k] = s;
                z[k + 1] = f32::INFINITY;
                break;
            }
        }
    }
    if f[v[0]] >= 1e18 {
        out.fill(1e20);
        return;
    }
    let mut k = 0;
    for q in 0..n {
        while z[k + 1] < q as f32 {
            k += 1;
        }
        let dq = q as f32 - v[k] as f32;
        out[q] = dq * dq + f[v[k]];
    }
}

/// Exact separable 3D squared Euclidean distance transform in voxel units.
fn edt_3d(data: &mut [f32], nx: usize, ny: usize, nz: usize) {
    let max_n = nx.max(ny).max(nz);
    let mut buf = vec![0.0f32; max_n];
    let mut out = vec![0.0f32; max_n];
    let mut v = vec![0usize; max_n];
    let mut z = vec![0.0f32; max_n + 1];
    let xy = nx * ny;

    for z_i in 0..nz {
        for y_i in 0..ny {
            let row = z_i * xy + y_i * nx;
            edt_1d(&data[row..row + nx], &mut out[..nx], &mut v[..nx], &mut z[..nx + 1]);
            data[row..row + nx].copy_from_slice(&out[..nx]);
        }
    }
    for z_i in 0..nz {
        let base = z_i * xy;
        for x_i in 0..nx {
            for y_i in 0..ny {
                buf[y_i] = data[base + y_i * nx + x_i];
            }
            edt_1d(&buf[..ny], &mut out[..ny], &mut v[..ny], &mut z[..ny + 1]);
            for y_i in 0..ny {
                data[base + y_i * nx + x_i] = out[y_i];
            }
        }
    }
    for y_i in 0..ny {
        for x_i in 0..nx {
            let col = y_i * nx + x_i;
            for z_i in 0..nz {
                buf[z_i] = data[z_i * xy + col];
            }
            edt_1d(&buf[..nz], &mut out[..nz], &mut v[..nz], &mut z[..nz + 1]);
            for z_i in 0..nz {
                data[z_i * xy + col] = out[z_i];
            }
        }
    }
}

fn blur_x(src: &[f32], dst: &mut [f32], nx: usize, ny: usize, nz: usize) {
    let xy = nx * ny;
    for z in 0..nz {
        for y in 0..ny {
            let row = z * xy + y * nx;
            dst[row] = src[row];
            for x in 1..nx - 1 {
                dst[row + x] = 0.25 * src[row + x - 1] + 0.5 * src[row + x] + 0.25 * src[row + x + 1];
            }
            dst[row + nx - 1] = src[row + nx - 1];
        }
    }
}

fn blur_y(src: &[f32], dst: &mut [f32], nx: usize, ny: usize, nz: usize) {
    let xy = nx * ny;
    for z in 0..nz {
        let base = z * xy;
        dst[base..base + nx].copy_from_slice(&src[base..base + nx]);
        for y in 1..ny - 1 {
            let row = base + y * nx;
            for x in 0..nx {
                dst[row + x] = 0.25 * src[row - nx + x] + 0.5 * src[row + x] + 0.25 * src[row + nx + x];
            }
        }
        let last = base + (ny - 1) * nx;
        dst[last..last + nx].copy_from_slice(&src[last..last + nx]);
    }
}

fn blur_z(src: &[f32], dst: &mut [f32], nx: usize, ny: usize, nz: usize) {
    let xy = nx * ny;
    dst[..xy].copy_from_slice(&src[..xy]);
    for z in 1..nz - 1 {
        let base = z * xy;
        for k in 0..xy {
            dst[base + k] = 0.25 * src[base - xy + k] + 0.5 * src[base + k] + 0.25 * src[base + xy + k];
        }
    }
    let last = (nz - 1) * xy;
    dst[last..last + xy].copy_from_slice(&src[last..last + xy]);
}

fn filter_components(tris: &[[u32; 3]], largest_only: bool) -> (Vec<[u32; 3]>, usize) {
    if tris.is_empty() {
        return (Vec::new(), 0);
    }
    let mut edge_tris: HashMap<(u32, u32), Vec<usize>> = HashMap::default();
    for (ti, t) in tris.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            edge_tris.entry((a.min(b), a.max(b))).or_default().push(ti);
        }
    }
    let mut comp = vec![usize::MAX; tris.len()];
    let mut comps: Vec<Vec<usize>> = Vec::new();
    let mut stack = Vec::new();
    for seed in 0..tris.len() {
        if comp[seed] != usize::MAX {
            continue;
        }
        let cid = comps.len();
        let mut members = Vec::new();
        comp[seed] = cid;
        stack.push(seed);
        while let Some(t) = stack.pop() {
            members.push(t);
            let tri = tris[t];
            for k in 0..3 {
                let (a, b) = (tri[k], tri[(k + 1) % 3]);
                for &o in &edge_tris[&(a.min(b), a.max(b))] {
                    if comp[o] == usize::MAX {
                        comp[o] = cid;
                        stack.push(o);
                    }
                }
            }
        }
        comps.push(members);
    }
    let n_comps = comps.len();
    if !largest_only || n_comps <= 1 {
        return (tris.to_vec(), n_comps);
    }
    let best = comps.into_iter().max_by_key(|m| m.len()).unwrap();
    let kept = best.into_iter().map(|i| tris[i]).collect();
    (kept, n_comps)
}

fn compact_mesh(points: &mut Vec<[f64; 3]>, tris: &mut Vec<[u32; 3]>) {
    let mut remap = vec![u32::MAX; points.len()];
    let mut new_pts = Vec::new();
    for t in tris.iter_mut() {
        for v in t.iter_mut() {
            let id = &mut remap[*v as usize];
            if *id == u32::MAX {
                *id = new_pts.len() as u32;
                new_pts.push(points[*v as usize]);
            }
            *v = *id;
        }
    }
    *points = new_pts;
}

fn sample_sdf_and_grad(
    sdf: &[f32],
    nx: usize,
    ny: usize,
    nz: usize,
    origin: [f64; 3],
    h: f64,
    p: [f64; 3],
) -> (f64, [f64; 3]) {
    let fx = ((p[0] - origin[0]) / h).clamp(0.0, (nx - 1) as f64 - 1e-6);
    let fy = ((p[1] - origin[1]) / h).clamp(0.0, (ny - 1) as f64 - 1e-6);
    let fz = ((p[2] - origin[2]) / h).clamp(0.0, (nz - 1) as f64 - 1e-6);
    let x0 = fx.floor() as usize;
    let y0 = fy.floor() as usize;
    let z0 = fz.floor() as usize;
    let tx = fx - x0 as f64;
    let ty = fy - y0 as f64;
    let tz = fz - z0 as f64;
    let xy = nx * ny;
    let c000 = sdf[z0 * xy + y0 * nx + x0] as f64;
    let c100 = sdf[z0 * xy + y0 * nx + (x0 + 1)] as f64;
    let c010 = sdf[z0 * xy + (y0 + 1) * nx + x0] as f64;
    let c110 = sdf[z0 * xy + (y0 + 1) * nx + (x0 + 1)] as f64;
    let c001 = sdf[(z0 + 1) * xy + y0 * nx + x0] as f64;
    let c101 = sdf[(z0 + 1) * xy + y0 * nx + (x0 + 1)] as f64;
    let c011 = sdf[(z0 + 1) * xy + (y0 + 1) * nx + x0] as f64;
    let c111 = sdf[(z0 + 1) * xy + (y0 + 1) * nx + (x0 + 1)] as f64;

    let c00 = c000 * (1.0 - tx) + c100 * tx;
    let c10 = c010 * (1.0 - tx) + c110 * tx;
    let c01 = c001 * (1.0 - tx) + c101 * tx;
    let c11 = c011 * (1.0 - tx) + c111 * tx;
    let c0 = c00 * (1.0 - ty) + c10 * ty;
    let c1 = c01 * (1.0 - ty) + c11 * ty;
    let val = c0 * (1.0 - tz) + c1 * tz;

    let d00 = c100 - c000;
    let d10 = c110 - c010;
    let d01 = c101 - c001;
    let d11 = c111 - c011;
    let gx = ((d00 * (1.0 - ty) + d10 * ty) * (1.0 - tz) + (d01 * (1.0 - ty) + d11 * ty) * tz) / h;

    let e0 = c10 - c00;
    let e1 = c11 - c01;
    let gy = (e0 * (1.0 - tz) + e1 * tz) / h;

    let gz = (c1 - c0) / h;
    (val, [gx, gy, gz])
}

fn sdf_projected_smooth(
    points: &mut Vec<[f64; 3]>,
    tris: &[[u32; 3]],
    sdf: &[f32],
    nx: usize,
    ny: usize,
    nz: usize,
    origin: [f64; 3],
    h: f64,
    passes: u32,
) {
    let n = points.len();
    let mut nb: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut vtris: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (ti, t) in tris.iter().enumerate() {
        for k in 0..3 {
            let a = t[k] as usize;
            let b = t[(k + 1) % 3];
            nb[a].push(b);
            nb[b as usize].push(t[k]);
            vtris[a].push(ti);
        }
    }
    for list in &mut nb {
        list.sort_unstable();
        list.dedup();
    }
    let tri_norm = |pts: &[[f64; 3]], t: [u32; 3]| {
        let a = pts[t[0] as usize];
        crate::geom::normalize(cross(sub(pts[t[1] as usize], a), sub(pts[t[2] as usize], a)))
    };
    let tri_aligned_with_sdf = |pts: &[[f64; 3]], t: [u32; 3]| -> bool {
        let Some(tn) = tri_norm(pts, t) else { return false };
        let c = scale(add(add(pts[t[0] as usize], pts[t[1] as usize]), pts[t[2] as usize]), 1.0 / 3.0);
        let (_, g) = sample_sdf_and_grad(sdf, nx, ny, nz, origin, h, c);
        match crate::geom::normalize(g) {
            Some(gn) => dot(tn, gn) > 0.25,
            None => true,
        }
    };
    // First half: unconstrained Laplacian + SDF projection to unfold any raw
    // Surface Nets cube-corner creases onto the smooth sdf == 0 level set.
    let free_passes = passes / 2;
    let mut next = vec![[0.0; 3]; n];
    for _ in 0..free_passes {
        for i in 0..n {
            if nb[i].is_empty() {
                next[i] = points[i];
                continue;
            }
            let mut avg = [0.0; 3];
            for &j in &nb[i] {
                avg = add(avg, points[j as usize]);
            }
            avg = scale(avg, 1.0 / nb[i].len() as f64);
            let mut p = add(points[i], scale(sub(avg, points[i]), 0.5));
            for _ in 0..3 {
                let (val, g) = sample_sdf_and_grad(sdf, nx, ny, nz, origin, h, p);
                let g2 = dot(g, g);
                if g2 > 1e-12 {
                    let step = (val / g2).clamp(-0.5 * h / g2.sqrt(), 0.5 * h / g2.sqrt());
                    p = sub(p, scale(g, step));
                }
            }
            next[i] = p;
        }
        std::mem::swap(points, &mut next);
    }
    // Second half: Gauss-Seidel Laplacian + SDF projection guarded by SDF normal alignment.
    for _ in free_passes..passes {
        for i in 0..n {
            if nb[i].is_empty() {
                continue;
            }
            let mut avg = [0.0; 3];
            for &j in &nb[i] {
                avg = add(avg, points[j as usize]);
            }
            avg = scale(avg, 1.0 / nb[i].len() as f64);
            let mut p = add(points[i], scale(sub(avg, points[i]), 0.5));
            for _ in 0..3 {
                let (val, g) = sample_sdf_and_grad(sdf, nx, ny, nz, origin, h, p);
                let g2 = dot(g, g);
                if g2 > 1e-12 {
                    let step = (val / g2).clamp(-0.4 * h / g2.sqrt(), 0.4 * h / g2.sqrt());
                    p = sub(p, scale(g, step));
                }
            }
            let old_p = points[i];
            let was_ok = vtris[i].iter().all(|&ti| tri_aligned_with_sdf(points, tris[ti]));
            points[i] = p;
            let now_ok = vtris[i].iter().all(|&ti| tri_aligned_with_sdf(points, tris[ti]));
            if was_ok && !now_ok {
                points[i] = old_p;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wraps_open_non_manifold_sheet_into_closed_manifold_shell() {
        let points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.5, 0.0, 0.5],
            [0.5, 1.0, 0.5],
            [0.5, 0.0, 0.0],
            [0.5, 1.0, 0.0],
        ];
        let tris = vec![
            [0, 1, 2],
            [0, 2, 3],
            [6, 7, 5],
            [6, 5, 4],
        ];
        let dirty = TriSurface { points, tris };
        let opts = WrapOptions::new(0.08);
        let (wrapped, stats) = wrap_surface(&dirty, &opts);
        assert!(stats.tris > 50);

        let mut directed: HashMap<(u32, u32), u32> = HashMap::default();
        for t in &wrapped.tris {
            for k in 0..3 {
                *directed.entry((t[k], t[(k + 1) % 3])).or_insert(0) += 1;
            }
        }
        for (&(a, b), &count) in &directed {
            assert_eq!(count, 1, "edge {a}->{b} used {count} times");
            assert_eq!(directed.get(&(b, a)).copied(), Some(1), "missing reverse edge {b}->{a}");
        }

        let vol: f64 = (0..wrapped.num_tris())
            .map(|t| {
                let [a, b, c] = wrapped.triangle(t);
                dot(a, cross(b, c)) / 6.0
            })
            .sum();
        assert!(vol > 0.05, "expected positive volume, got {vol}");
    }
}
