//! The mesh as a viewer needs it: its boundary faces, and cuts through its
//! cells by planes along x, y or z.
//!
//! Light on the machine by design, as a server may show many meshes:
//!
//! - The mesher has the mesh in memory when it finishes, so the engine
//!   writes `.vortek/mesh.view` then: points, faces, the faces of every
//!   cell, the kind of every cell and the bad faces, in binary. Opening the
//!   mesh in a viewer reads that file, not hundreds of megabytes of
//!   `constant/polyMesh` text. A mesh made otherwise (or before) is read
//!   from `constant/polyMesh` once, and its view file written for next time.
//! - A cut looks only at the cells whose extent along the axis holds the
//!   plane, and intersects only their faces: milliseconds for a million
//!   cells.
//! - Whoever holds a `MeshView` decides how long; the service drops it once
//!   nobody has looked for a while.

use std::path::Path;

use hexcoremesher::HashMap;
use hexcoremesher::check;
use hexcoremesher::polymesh::{Patch, PatchKind, PolyMesh};

use crate::{EngineError, Project, io, message};

const FILE: &str = ".vortek/mesh.view";
const MAGIC: &[u8; 4] = b"VKMV";
const VERSION: u32 = 2;
/// Bad faces sent to a viewer at most: the worst ones.
const MAX_SPOTS: usize = 500;

/// What a cell is.
pub const HEX: u8 = 0;
pub const LAYER: u8 = 1;
pub const POLYHEDRON: u8 = 2;
/// Set on the kind of a cell next to a face over 70 degrees of
/// non-orthogonality (a warning for OpenFOAM).
pub const STEEP: u8 = 0x40;
/// Set on the kind of a cell next to a face that fails the pyramid test
/// (an error for OpenFOAM).
pub const FOLDED: u8 = 0x80;

/// Why a face is bad.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Bad {
    /// A cell centre on the wrong side of it (checkMesh "face pyramids").
    Pyramid,
    /// Non-orthogonality above 70 degrees; the angle.
    NonOrtho(f32),
}

#[derive(Clone, Debug)]
pub struct BadFace {
    pub face: u32,
    pub why: Bad,
    pub position: [f32; 3],
}

/// The mesh, compactly: what the boundary and the cuts are made from.
pub struct MeshView {
    pub points: Vec<[f32; 3]>,
    face_start: Vec<u32>,
    face_points: Vec<u32>,
    cell_start: Vec<u32>,
    cell_faces: Vec<u32>,
    /// Per cell: `HEX`, `LAYER` or `POLYHEDRON`, with `STEEP` or `FOLDED`
    /// set next to a bad face.
    pub cell_kind: Vec<u8>,
    /// Name, first face, number of faces.
    pub patches: Vec<(String, u32, u32)>,
    pub bad: Vec<BadFace>,
    /// Per cell, its extent: lowest and highest corner.
    lo: Vec<[f32; 3]>,
    hi: Vec<[f32; 3]>,
    /// The whole mesh's.
    pub bounds: ([f32; 3], [f32; 3]),
}

/// The boundary faces, for drawing.
pub struct Surface {
    pub patches: Vec<String>,
    pub points: Vec<[f32; 3]>,
    /// Face `i` is `face_points[face_start[i]..face_start[i + 1]]`.
    pub face_start: Vec<u32>,
    pub face_points: Vec<u32>,
    pub face_patch: Vec<u32>,
    pub cells: usize,
    pub bounds: ([f32; 3], [f32; 3]),
    /// The worst faces first.
    pub bad: Vec<BadFace>,
}

/// A cut: for every cell the plane passes through, the segments where its
/// faces cross it. Points are in the plane: the two axes after `axis`, in
/// order (x for a cut along y is the second).
pub struct Cut {
    pub axis: usize,
    pub position: f64,
    pub points: Vec<[f32; 2]>,
    pub segments: Vec<[u32; 2]>,
    /// Cell `i`'s segments are `segments[cell_start[i]..cell_start[i + 1]]`.
    pub cell_start: Vec<u32>,
    pub cell_kind: Vec<u8>,
}

/// The number of cells and bad faces of the case's mesh view, if it has an
/// up-to-date one; read from its first bytes only.
pub fn summary(project: &Project) -> Option<(usize, usize)> {
    use std::io::Read;
    let mut head = [0u8; HEADER];
    std::fs::File::open(project.path(FILE)).ok()?.read_exact(&mut head).ok()?;
    let h = Header::parse(&head)?;
    (h.stamp == stamp(project)?).then_some((h.n_cells as usize, h.n_bad as usize))
}

/// The case's mesh view: from its file, or made from `constant/polyMesh`
/// (and the file written) when there is none or it is older than the mesh.
pub fn load(project: &Project) -> Result<MeshView, EngineError> {
    let now = stamp(project).ok_or_else(|| message("no mesh: mesh the case first"))?;
    if let Ok(bytes) = std::fs::read(project.path(FILE))
        && let Some(view) = decode(&bytes, now)
    {
        return Ok(view);
    }
    let mesh = read_poly_mesh(&project.path("constant/polyMesh"))?;
    let g = check::geometry(&mesh);
    let q = check::quality(&mesh, &g);
    let kinds = read_cell_kinds(project, &mesh);
    write_with(project, &mesh, kinds, &q.bad_pyramid_faces, &q.severe_non_ortho_faces)?;
    let bytes = std::fs::read(project.path(FILE)).map_err(io(&project.path(FILE)))?;
    decode(&bytes, now).ok_or_else(|| message("the mesh view just written cannot be read"))
}

/// Writes the view file of a mesh the mesher just made: cells
/// `0..n_core` hexes, the next `n_layer` layers, the rest polyhedra.
pub fn write(
    project: &Project,
    mesh: &PolyMesh,
    n_core: usize,
    n_layer: usize,
    pyramids: &[usize],
    non_ortho: &[usize],
) -> Result<(), EngineError> {
    let kinds = (0..mesh.n_cells)
        .map(|c| {
            if c < n_core {
                HEX
            } else if c < n_core + n_layer {
                LAYER
            } else {
                POLYHEDRON
            }
        })
        .collect();
    write_with(project, mesh, kinds, pyramids, non_ortho)
}

pub(crate) fn write_with(
    project: &Project,
    mesh: &PolyMesh,
    mut kinds: Vec<u8>,
    pyramids: &[usize],
    non_ortho: &[usize],
) -> Result<(), EngineError> {
    let stamp = stamp(project).ok_or_else(|| message("no mesh to make a view of"))?;
    let (cell_start, cell_faces) = cell_faces(mesh);
    // The bad faces: where, and how bad.
    let centre = |c: usize| {
        let faces: Vec<_> = cell_faces[cell_start[c] as usize..cell_start[c + 1] as usize]
            .iter()
            .map(|&f| {
                let (fc, fa) = check::face_centre_area(&mesh.points, &mesh.faces[f as usize]);
                (fc, fa, if mesh.owner[f as usize] as usize == c { 1.0 } else { -1.0 })
            })
            .collect();
        check::cell_centre_volume(&faces).0
    };
    let mut bad = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for (&f, pyramid) in pyramids.iter().map(|f| (f, true)).chain(non_ortho.iter().map(|f| (f, false))) {
        if !seen.insert(f) {
            continue;
        }
        let (fc, fa) = check::face_centre_area(&mesh.points, &mesh.faces[f]);
        let why = if pyramid {
            Bad::Pyramid
        } else if f < mesh.n_internal_faces() {
            let (o, n) = (centre(mesh.owner[f] as usize), centre(mesh.neighbour[f] as usize));
            let d = [n[0] - o[0], n[1] - o[1], n[2] - o[2]];
            let cos = (d[0] * fa[0] + d[1] * fa[1] + d[2] * fa[2])
                / ((d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
                    * (fa[0] * fa[0] + fa[1] * fa[1] + fa[2] * fa[2]).sqrt())
                .max(1e-300);
            Bad::NonOrtho(cos.clamp(-1.0, 1.0).acos().to_degrees() as f32)
        } else {
            Bad::NonOrtho(90.0)
        };
        let flag = if pyramid { FOLDED } else { STEEP };
        kinds[mesh.owner[f] as usize] |= flag;
        if f < mesh.n_internal_faces() {
            kinds[mesh.neighbour[f] as usize] |= flag;
        }
        bad.push(BadFace { face: f as u32, why, position: fc.map(|x| x as f32) });
    }
    // The worst first: pyramids, then the steepest.
    bad.sort_by(|a, b| severity(b).total_cmp(&severity(a)));

    let mut w = Writer::default();
    let n_face_points: usize = mesh.faces.iter().map(Vec::len).sum();
    let header = Header {
        stamp,
        n_points: mesh.points.len() as u32,
        n_faces: mesh.faces.len() as u32,
        n_face_points: n_face_points as u32,
        n_internal: mesh.n_internal_faces() as u32,
        n_cells: mesh.n_cells as u32,
        n_cell_faces: cell_faces.len() as u32,
        n_patches: mesh.patches.len() as u32,
        n_bad: bad.len() as u32,
    };
    header.put(&mut w);
    for p in &mesh.patches {
        w.string(&p.name);
        w.u32(p.start as u32);
        w.u32(p.size as u32);
    }
    for p in &mesh.points {
        for x in p {
            w.f32(*x as f32);
        }
    }
    let mut start = 0u32;
    w.u32(0);
    for f in &mesh.faces {
        start += f.len() as u32;
        w.u32(start);
    }
    for f in &mesh.faces {
        for &p in f {
            w.u32(p);
        }
    }
    for &s in &cell_start {
        w.u32(s);
    }
    for &f in &cell_faces {
        w.u32(f);
    }
    w.bytes(&kinds);
    // Every cell's extent, so that a viewer need not look at every point
    // to find the cells a plane cuts.
    let (mut lo, mut hi) = (vec![[f32::INFINITY; 3]; mesh.n_cells], vec![[f32::NEG_INFINITY; 3]; mesh.n_cells]);
    for (f, face) in mesh.faces.iter().enumerate() {
        let (mut flo, mut fhi) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
        for &p in face {
            let x = mesh.points[p as usize];
            for k in 0..3 {
                flo[k] = flo[k].min(x[k] as f32);
                fhi[k] = fhi[k].max(x[k] as f32);
            }
        }
        let cells = std::iter::once(mesh.owner[f]).chain(mesh.neighbour.get(f).copied());
        for c in cells {
            for k in 0..3 {
                lo[c as usize][k] = lo[c as usize][k].min(flo[k]);
                hi[c as usize][k] = hi[c as usize][k].max(fhi[k]);
            }
        }
    }
    for x in lo.iter().chain(&hi).flatten() {
        w.f32(*x);
    }
    for b in &bad {
        w.u32(b.face);
        let (code, angle) = match b.why {
            Bad::Pyramid => (1, 0.0),
            Bad::NonOrtho(a) => (2, a),
        };
        w.u32(code);
        w.f32(angle);
        for x in b.position {
            w.f32(x);
        }
    }
    let path = project.path(FILE);
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir).map_err(io(dir))?;
    }
    let tmp = path.with_extension("view-tmp");
    std::fs::write(&tmp, &w.0).map_err(io(&tmp))?;
    std::fs::rename(&tmp, &path).map_err(io(&path))
}

fn severity(b: &BadFace) -> f32 {
    match b.why {
        Bad::Pyramid => 1000.0,
        Bad::NonOrtho(a) => a,
    }
}

/// The faces of every cell, as offsets and face indices.
pub(crate) fn cell_faces(mesh: &PolyMesh) -> (Vec<u32>, Vec<u32>) {
    let mut count = vec![0u32; mesh.n_cells + 1];
    for (f, &o) in mesh.owner.iter().enumerate() {
        count[o as usize + 1] += 1;
        if let Some(&n) = mesh.neighbour.get(f) {
            count[n as usize + 1] += 1;
        }
    }
    for c in 0..mesh.n_cells {
        count[c + 1] += count[c];
    }
    let mut next = count.clone();
    let mut faces = vec![0u32; count[mesh.n_cells] as usize];
    for (f, &o) in mesh.owner.iter().enumerate() {
        faces[next[o as usize] as usize] = f as u32;
        next[o as usize] += 1;
        if let Some(&n) = mesh.neighbour.get(f) {
            faces[next[n as usize] as usize] = f as u32;
            next[n as usize] += 1;
        }
    }
    (count, faces)
}

/// When the mesh's faces were written, and how big they are: a view file
/// made from another mesh does not match.
fn stamp(project: &Project) -> Option<[u64; 2]> {
    let m = std::fs::metadata(project.path("constant/polyMesh/faces")).ok()?;
    let t = m.modified().ok()?.duration_since(std::time::UNIX_EPOCH).ok()?;
    Some([m.len(), t.as_nanos() as u64])
}

const HEADER: usize = 4 + 4 + 16 + 8 * 4;

struct Header {
    stamp: [u64; 2],
    n_points: u32,
    n_faces: u32,
    n_face_points: u32,
    n_internal: u32,
    n_cells: u32,
    n_cell_faces: u32,
    n_patches: u32,
    n_bad: u32,
}

impl Header {
    fn put(&self, w: &mut Writer) {
        w.bytes(MAGIC);
        w.u32(VERSION);
        w.0.extend(self.stamp[0].to_le_bytes());
        w.0.extend(self.stamp[1].to_le_bytes());
        for n in [
            self.n_points,
            self.n_faces,
            self.n_face_points,
            self.n_internal,
            self.n_cells,
            self.n_cell_faces,
            self.n_patches,
            self.n_bad,
        ] {
            w.u32(n);
        }
    }

    fn parse(b: &[u8]) -> Option<Header> {
        if b.len() < HEADER || &b[..4] != MAGIC {
            return None;
        }
        let u32_at = |i: usize| u32::from_le_bytes(b[i..i + 4].try_into().unwrap());
        let u64_at = |i: usize| u64::from_le_bytes(b[i..i + 8].try_into().unwrap());
        if u32_at(4) != VERSION {
            return None;
        }
        let n = |k: usize| u32_at(24 + 4 * k);
        Some(Header {
            stamp: [u64_at(8), u64_at(16)],
            n_points: n(0),
            n_faces: n(1),
            n_face_points: n(2),
            n_internal: n(3),
            n_cells: n(4),
            n_cell_faces: n(5),
            n_patches: n(6),
            n_bad: n(7),
        })
    }
}

#[derive(Default)]
struct Writer(Vec<u8>);

impl Writer {
    fn u32(&mut self, x: u32) {
        self.0.extend(x.to_le_bytes());
    }
    fn f32(&mut self, x: f32) {
        self.0.extend(x.to_le_bytes());
    }
    /// Bytes, padded to a multiple of four.
    fn bytes(&mut self, b: &[u8]) {
        self.0.extend(b);
        self.0.resize(self.0.len().div_ceil(4) * 4, 0);
    }
    fn string(&mut self, s: &str) {
        self.u32(s.len() as u32);
        self.bytes(s.as_bytes());
    }
}

struct Reader<'a> {
    b: &'a [u8],
    at: usize,
}

impl Reader<'_> {
    fn take(&mut self, n: usize) -> Option<&[u8]> {
        let s = self.b.get(self.at..self.at + n)?;
        self.at += n.div_ceil(4) * 4;
        Some(s)
    }
    fn u32s(&mut self, n: usize) -> Option<Vec<u32>> {
        Some(self.take(4 * n)?.chunks_exact(4).map(|c| u32::from_le_bytes(c.try_into().unwrap())).collect())
    }
    fn f32s(&mut self, n: usize) -> Option<Vec<f32>> {
        Some(self.take(4 * n)?.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap())).collect())
    }
}

fn decode(bytes: &[u8], stamp: [u64; 2]) -> Option<MeshView> {
    let h = Header::parse(bytes)?;
    if h.stamp != stamp {
        return None;
    }
    let mut r = Reader { b: bytes, at: HEADER };
    let mut patches = Vec::new();
    for _ in 0..h.n_patches {
        let len = r.u32s(1)?[0] as usize;
        let name = String::from_utf8(r.take(len)?.to_vec()).ok()?;
        let v = r.u32s(2)?;
        patches.push((name, v[0], v[1]));
    }
    let points: Vec<[f32; 3]> = r.f32s(3 * h.n_points as usize)?.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();
    let face_start = r.u32s(h.n_faces as usize + 1)?;
    let face_points = r.u32s(h.n_face_points as usize)?;
    let cell_start = r.u32s(h.n_cells as usize + 1)?;
    let cell_faces = r.u32s(h.n_cell_faces as usize)?;
    let cell_kind = r.take(h.n_cells as usize)?.to_vec();
    let corners = |v: Vec<f32>| -> Vec<[f32; 3]> { v.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect() };
    let lo = corners(r.f32s(3 * h.n_cells as usize)?);
    let hi = corners(r.f32s(3 * h.n_cells as usize)?);
    let mut bad = Vec::with_capacity(h.n_bad as usize);
    for _ in 0..h.n_bad {
        let v = r.u32s(2)?;
        let f = r.f32s(4)?;
        let why = if v[1] == 1 { Bad::Pyramid } else { Bad::NonOrtho(f[0]) };
        bad.push(BadFace { face: v[0], why, position: [f[1], f[2], f[3]] });
    }
    // Indices must stay in range, whatever the file says.
    let n_points = points.len() as u32;
    let n_faces = face_start.len() as u32 - 1;
    if face_points.iter().any(|&p| p >= n_points)
        || cell_faces.iter().any(|&f| f >= n_faces)
        || face_start.last().copied() != Some(face_points.len() as u32)
        || cell_start.last().copied() != Some(cell_faces.len() as u32)
        || face_start.windows(2).any(|w| w[0] > w[1])
        || cell_start.windows(2).any(|w| w[0] > w[1])
    {
        return None;
    }
    let mut view = MeshView {
        points,
        face_start,
        face_points,
        cell_start,
        cell_faces,
        cell_kind,
        patches,
        bad,
        lo,
        hi,
        bounds: ([0.0; 3], [0.0; 3]),
    };
    view.bounds = view.points.iter().fold(([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]), |(lo, hi), p| {
        (std::array::from_fn(|k| lo[k].min(p[k])), std::array::from_fn(|k| hi[k].max(p[k])))
    });
    Some(view)
}

impl MeshView {
    fn face(&self, f: usize) -> &[u32] {
        &self.face_points[self.face_start[f] as usize..self.face_start[f + 1] as usize]
    }

    fn faces_of(&self, c: usize) -> &[u32] {
        &self.cell_faces[self.cell_start[c] as usize..self.cell_start[c + 1] as usize]
    }

    pub fn n_cells(&self) -> usize {
        self.cell_start.len() - 1
    }

    /// The boundary faces, their points numbered anew.
    pub fn surface(&self) -> Surface {
        let mut renumber: HashMap<u32, u32> = HashMap::default();
        let mut points = Vec::new();
        let (mut face_start, mut face_points, mut face_patch) = (vec![0u32], Vec::new(), Vec::new());
        for (i, (_, start, count)) in self.patches.iter().enumerate() {
            for f in *start as usize..(*start + *count) as usize {
                for &p in self.face(f) {
                    let id = *renumber.entry(p).or_insert_with(|| {
                        points.push(self.points[p as usize]);
                        points.len() as u32 - 1
                    });
                    face_points.push(id);
                }
                face_start.push(face_points.len() as u32);
                face_patch.push(i as u32);
            }
        }
        Surface {
            patches: self.patches.iter().map(|(n, _, _)| n.clone()).collect(),
            points,
            face_start,
            face_points,
            face_patch,
            cells: self.n_cells(),
            bounds: self.bounds,
            bad: self.bad.iter().take(MAX_SPOTS).cloned().collect(),
        }
    }

    /// Cuts the cells by the plane where coordinate `axis` is `position`.
    /// A point on the plane counts as above it, so a plane through cell
    /// faces cuts the cells below them, each once.
    pub fn cut(&self, axis: usize, position: f64) -> Cut {
        let axis = axis.min(2);
        let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
        let at = position as f32;
        let above = |p: u32| self.points[p as usize][axis] >= at;
        let mut ids: HashMap<(u32, u32), u32> = HashMap::default();
        let mut out = Cut {
            axis,
            position,
            points: Vec::new(),
            segments: Vec::new(),
            cell_start: vec![0],
            cell_kind: Vec::new(),
        };
        let mut crossings = Vec::new();
        for c in 0..self.n_cells() {
            if !(self.lo[c][axis] < at && self.hi[c][axis] >= at) {
                continue;
            }
            let first = out.segments.len();
            for &f in self.faces_of(c) {
                let face = self.face(f as usize);
                crossings.clear();
                for k in 0..face.len() {
                    let (a, b) = (face[k], face[(k + 1) % face.len()]);
                    if above(a) == above(b) {
                        continue;
                    }
                    let key = (a.min(b), a.max(b));
                    let id = *ids.entry(key).or_insert_with(|| {
                        let (pa, pb) = (self.points[key.0 as usize], self.points[key.1 as usize]);
                        let t = f64::from(at - pa[axis]) / f64::from(pb[axis] - pa[axis]);
                        let lerp = |k: usize| (f64::from(pa[k]) + t * f64::from(pb[k] - pa[k])) as f32;
                        out.points.push([lerp(u), lerp(v)]);
                        out.points.len() as u32 - 1
                    });
                    crossings.push(id);
                }
                for pair in crossings.chunks_exact(2) {
                    out.segments.push([pair[0], pair[1]]);
                }
            }
            if out.segments.len() > first {
                out.cell_start.push(out.segments.len() as u32);
                out.cell_kind.push(self.cell_kind[c]);
            }
        }
        out
    }
}

// ---- constant/polyMesh, for meshes without a view file

/// Reads `constant/polyMesh` (ascii or binary; faces as a list of lists
/// or compact).
pub(crate) fn read_poly_mesh(dir: &Path) -> Result<PolyMesh, EngineError> {
    let read = |name: &str| {
        let p = dir.join(name);
        std::fs::read(&p).map_err(io(&p))
    };
    let bad = |name: &str| message(format!("{}: cannot read it", dir.join(name).display()));
    let points: Vec<[f64; 3]> = {
        let b = read("points")?;
        let flat = list_f64(&b, 3).ok_or_else(|| bad("points"))?;
        flat.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect()
    };
    let faces = {
        let b = read("faces")?;
        faces_list(&b).ok_or_else(|| bad("faces"))?
    };
    let owner = list_u32(&read("owner")?).ok_or_else(|| bad("owner"))?;
    let neighbour = list_u32(&read("neighbour")?).ok_or_else(|| bad("neighbour"))?;
    let patches = boundary(&read("boundary")?).ok_or_else(|| bad("boundary"))?;
    let n_cells = owner.iter().chain(&neighbour).map(|&c| c as usize + 1).max().unwrap_or(0);
    if owner.len() != faces.len() || neighbour.len() > faces.len() {
        return Err(message(format!("{}: owner, neighbour and faces do not fit", dir.display())));
    }
    Ok(PolyMesh { points, faces, owner, neighbour, patches, n_cells })
}

/// The kinds the mesher wrote to `0/cellKind`, if it is there and fits;
/// else hexes (six quadrilaterals) and polyhedra.
fn read_cell_kinds(project: &Project, mesh: &PolyMesh) -> Vec<u8> {
    if let Ok(b) = std::fs::read(project.path("0/cellKind"))
        && let Some(v) = list_f64(&b, 1)
        && v.len() == mesh.n_cells
    {
        return v.iter().map(|&k| (k.round() as u8).min(POLYHEDRON)).collect();
    }
    let (start, faces) = cell_faces(mesh);
    (0..mesh.n_cells)
        .map(|c| {
            let f = &faces[start[c] as usize..start[c + 1] as usize];
            if f.len() == 6 && f.iter().all(|&f| mesh.faces[f as usize].len() == 4) { HEX } else { POLYHEDRON }
        })
        .collect()
}

/// The body of a FoamFile: what follows its header, and whether it is
/// binary.
fn body(b: &[u8]) -> (&[u8], bool) {
    let text_end = b.len().min(4096);
    let head = String::from_utf8_lossy(&b[..text_end]);
    let binary =
        head.find("format").is_some_and(|i| head[i..].trim_start_matches("format").trim_start().starts_with("binary"));
    // After the header's closing brace, if there is a header.
    let start = match (head.find("FoamFile"), head.find('}')) {
        (Some(_), Some(end)) => end + 1,
        _ => 0,
    };
    (&b[start..], binary)
}

/// Skips comments and white space.
fn skip(b: &[u8], mut i: usize) -> usize {
    loop {
        while i < b.len() && b[i].is_ascii_whitespace() {
            i += 1;
        }
        if b[i..].starts_with(b"//") {
            while i < b.len() && b[i] != b'\n' {
                i += 1;
            }
        } else if b[i..].starts_with(b"/*") {
            i = b[i..].windows(2).position(|w| w == b"*/").map_or(b.len(), |p| i + p + 2);
        } else {
            return i;
        }
    }
}

fn number(b: &[u8], i: usize) -> Option<(f64, usize)> {
    let end = i + b[i..].iter().position(|c| !(c.is_ascii_digit() || matches!(c, b'-' | b'+' | b'.' | b'e' | b'E')))?;
    Some((std::str::from_utf8(&b[i..end]).ok()?.parse().ok()?, end))
}

/// A list's length and where its contents start (after the `(`).
fn list_start(b: &[u8], i: usize) -> Option<(usize, usize)> {
    let i = skip(b, i);
    let (n, i) = number(b, i)?;
    let i = skip(b, i);
    (b.get(i) == Some(&b'(')).then_some((n as usize, i + 1))
}

/// A list of numbers, `per` to an entry, as `(a b c)` entries or plain
/// (ascii), or raw (binary: doubles).
fn list_f64(b: &[u8], per: usize) -> Option<Vec<f64>> {
    let (b, binary) = body(b);
    let (n, mut i) = list_start(b, 0)?;
    if binary {
        let raw = b.get(i..i + 8 * n * per)?;
        return Some(raw.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect());
    }
    let mut out = Vec::with_capacity(n * per);
    while out.len() < n * per {
        i = skip(b, i);
        if matches!(b.get(i), Some(b'(' | b')')) {
            i += 1;
            continue;
        }
        let (x, j) = number(b, i)?;
        out.push(x);
        i = j;
    }
    Some(out)
}

/// A list of labels (ascii, or binary 32-bit).
fn list_u32(b: &[u8]) -> Option<Vec<u32>> {
    let (body, binary) = body(b);
    if binary {
        let (n, i) = list_start(body, 0)?;
        let raw = body.get(i..i + 4 * n)?;
        return Some(raw.chunks_exact(4).map(|c| u32::from_le_bytes(c.try_into().unwrap())).collect());
    }
    Some(list_f64(b, 1)?.into_iter().map(|x| x as u32).collect())
}

/// `faces`: a faceList, `n(n0(a b c) ...)`, or a faceCompactList (two
/// lists: offsets and points), ascii or binary.
fn faces_list(b: &[u8]) -> Option<Vec<Vec<u32>>> {
    let head = String::from_utf8_lossy(&b[..b.len().min(4096)]);
    if head.contains("faceCompactList") {
        let (body, binary) = body(b);
        let (n, i) = list_start(body, 0)?;
        let (offsets, rest) = if binary {
            let raw = body.get(i..i + 4 * n)?;
            (raw.chunks_exact(4).map(|c| u32::from_le_bytes(c.try_into().unwrap())).collect::<Vec<_>>(), i + 4 * n + 1)
        } else {
            let mut v = Vec::with_capacity(n);
            let mut i = i;
            while v.len() < n {
                i = skip(body, i);
                let (x, j) = number(body, i)?;
                v.push(x as u32);
                i = j;
            }
            (v, skip(body, i) + 1)
        };
        let (m, j) = list_start(body, rest)?;
        let points: Vec<u32> = if binary {
            body.get(j..j + 4 * m)?.chunks_exact(4).map(|c| u32::from_le_bytes(c.try_into().unwrap())).collect()
        } else {
            let mut v = Vec::with_capacity(m);
            let mut i = j;
            while v.len() < m {
                i = skip(body, i);
                let (x, k) = number(body, i)?;
                v.push(x as u32);
                i = k;
            }
            v
        };
        return offsets.windows(2).map(|w| points.get(w[0] as usize..w[1] as usize).map(<[u32]>::to_vec)).collect();
    }
    let (body, _) = body(b);
    let (n, mut i) = list_start(body, 0)?;
    let mut faces = Vec::with_capacity(n);
    while faces.len() < n {
        let (k, j) = list_start(body, i)?;
        let mut f = Vec::with_capacity(k);
        i = j;
        while f.len() < k {
            i = skip(body, i);
            let (x, j) = number(body, i)?;
            f.push(x as u32);
            i = j;
        }
        i = skip(body, i) + 1; // ')'
        faces.push(f);
    }
    Some(faces)
}

/// `boundary`: names, first faces and sizes of the patches.
fn boundary(b: &[u8]) -> Option<Vec<Patch>> {
    let (body, _) = body(b);
    let text = String::from_utf8_lossy(body);
    let open = text.find('(')?;
    let mut rest = &text[open + 1..];
    let mut patches = Vec::new();
    loop {
        rest = rest.trim_start();
        if rest.starts_with(')') || rest.is_empty() {
            break;
        }
        let name_end = rest.find(|c: char| c.is_whitespace() || c == '{')?;
        let name = rest[..name_end].to_owned();
        let open = rest.find('{')?;
        let close = rest[open..].find('}')? + open;
        let entries = &rest[open + 1..close];
        let get = |key: &str| -> Option<usize> {
            let i = entries.find(key)?;
            entries[i + key.len()..].trim_start().split(|c: char| c == ';' || c.is_whitespace()).next()?.parse().ok()
        };
        patches.push(Patch { name, kind: PatchKind::Patch, start: get("startFace")?, size: get("nFaces")? });
        rest = &rest[close + 1..];
    }
    Some(patches)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A block of `nx` x 1 x 1 unit hexes along x, written as a case.
    fn block(nx: usize) -> (tempdir::Dir, PolyMesh) {
        let p = |i: usize, j: usize, k: usize| (i + (nx + 1) * (j + 2 * k)) as u32;
        let mut points = Vec::new();
        for k in 0..2 {
            for j in 0..2 {
                for i in 0..=nx {
                    points.push([i as f64, j as f64, k as f64]);
                }
            }
        }
        let (mut faces, mut owner, mut neighbour) = (Vec::new(), Vec::new(), Vec::new());
        for i in 0..nx - 1 {
            faces.push(vec![p(i + 1, 0, 0), p(i + 1, 1, 0), p(i + 1, 1, 1), p(i + 1, 0, 1)]);
            owner.push(i as u32);
            neighbour.push(i as u32 + 1);
        }
        let start = faces.len();
        for i in 0..nx {
            let c = i as u32;
            faces.push(vec![p(i, 0, 0), p(i + 1, 0, 0), p(i + 1, 0, 1), p(i, 0, 1)]);
            faces.push(vec![p(i, 1, 0), p(i, 1, 1), p(i + 1, 1, 1), p(i + 1, 1, 0)]);
            faces.push(vec![p(i, 0, 0), p(i, 1, 0), p(i + 1, 1, 0), p(i + 1, 0, 0)]);
            faces.push(vec![p(i, 0, 1), p(i + 1, 0, 1), p(i + 1, 1, 1), p(i, 1, 1)]);
            owner.extend([c; 4]);
        }
        faces.push(vec![p(0, 0, 0), p(0, 0, 1), p(0, 1, 1), p(0, 1, 0)]);
        faces.push(vec![p(nx, 0, 0), p(nx, 1, 0), p(nx, 1, 1), p(nx, 0, 1)]);
        owner.extend([0, nx as u32 - 1]);
        let patches = vec![
            Patch { name: "walls".into(), kind: PatchKind::Wall, start, size: 4 * nx },
            Patch { name: "ends".into(), kind: PatchKind::Patch, start: start + 4 * nx, size: 2 },
        ];
        let mesh = PolyMesh { points, faces, owner, neighbour, patches, n_cells: nx };
        let dir = tempdir::Dir::new("meshview");
        std::fs::write(dir.0.join(crate::CASE_FILE), "[run]\niterations = 1\n").unwrap();
        hexcoremesher::foam::write_poly_mesh(&dir.0.join("constant/polyMesh"), &mesh).unwrap();
        (dir, mesh)
    }

    mod tempdir {
        pub struct Dir(pub std::path::PathBuf);
        impl Dir {
            pub fn new(name: &str) -> Dir {
                let d = std::env::temp_dir().join(format!(
                    "vortek-{name}-{}-{:?}",
                    std::process::id(),
                    std::thread::current().id()
                ));
                let _ = std::fs::remove_dir_all(&d);
                std::fs::create_dir_all(&d).unwrap();
                Dir(d)
            }
        }
        impl Drop for Dir {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }
    }

    #[test]
    fn a_view_file_written_at_meshing_reads_back_and_cuts() {
        let (dir, mesh) = block(4);
        let project = Project::open(&dir.0).unwrap();
        write(&project, &mesh, 2, 1, &[], &[3]).unwrap();
        assert_eq!(summary(&project), Some((4, 1)));
        let view = load(&project).unwrap();
        // Face 3 is a wall of cell 0 (internal faces come first: 0..3).
        assert_eq!(view.cell_kind, [HEX | STEEP, HEX, LAYER, POLYHEDRON]);

        // Along x through cell 2: one square of four segments.
        let cut = view.cut(0, 2.5);
        assert_eq!(cut.cell_kind.len(), 1);
        assert_eq!(cut.segments.len(), 4);
        assert_eq!(cut.points.len(), 4);
        // Along y through all four: each a strip, neighbours sharing points.
        let cut = view.cut(1, 0.5);
        assert_eq!(cut.cell_kind.len(), 4);
        assert_eq!(cut.points.len(), 10);
        // Through faces: each cell once.
        assert_eq!(view.cut(0, 2.0).cell_kind.len(), 1);
        assert!(view.cut(0, 9.0).cell_kind.is_empty());

        let s = view.surface();
        assert_eq!(s.patches, ["walls", "ends"]);
        assert_eq!(s.face_patch.len(), 4 * 4 + 2);
        assert_eq!(s.points.len(), 20);
    }

    #[test]
    fn a_mesh_without_a_view_file_is_read_from_polymesh_once() {
        let (dir, _) = block(3);
        let project = Project::open(&dir.0).unwrap();
        assert_eq!(summary(&project), None);
        let view = load(&project).unwrap();
        assert_eq!(view.n_cells(), 3);
        assert!(view.cell_kind.iter().all(|&k| k == HEX));
        assert_eq!(summary(&project), Some((3, 0)));
        // A new mesh makes the old view stale.
        std::thread::sleep(std::time::Duration::from_millis(20));
        let (_, mesh) = block(2);
        hexcoremesher::foam::write_poly_mesh(&dir.0.join("constant/polyMesh"), &mesh).unwrap();
        assert_eq!(summary(&project), None);
        assert_eq!(load(&project).unwrap().n_cells(), 2);
    }
}

/// Timings on a real case: `VORTEK_MESHVIEW_CASE=<case> cargo test --release
/// -p vortek-engine measure -- --ignored --nocapture`.
#[cfg(test)]
#[test]
#[ignore]
fn measure() {
    let Some(dir) = std::env::var_os("VORTEK_MESHVIEW_CASE") else { return };
    let project = Project::open(Path::new(&dir)).unwrap();
    let t = std::time::Instant::now();
    let view = load(&project).unwrap();
    println!(
        "load {:.2} s: {} cells, {} points, {} bad faces",
        t.elapsed().as_secs_f64(),
        view.n_cells(),
        view.points.len(),
        view.bad.len()
    );
    let t = std::time::Instant::now();
    let bytes = std::fs::read(project.path(FILE)).unwrap();
    let read = t.elapsed().as_secs_f64();
    let view = decode(&bytes, stamp(&project).unwrap()).unwrap();
    println!("load again (from the view file) {:.3} s, of which reading {read:.3} s", t.elapsed().as_secs_f64());
    let bytes = view.points.len() * 12
        + (view.face_start.len() + view.face_points.len() + view.cell_start.len() + view.cell_faces.len()) * 4
        + view.cell_kind.len()
        + (view.lo.len() + view.hi.len()) * 12;
    println!("held: {:.0} MB", bytes as f64 / 1e6);
    for axis in 0..3 {
        let mid = 0.5 * f64::from(view.bounds.0[axis] + view.bounds.1[axis]);
        let t = std::time::Instant::now();
        let cut = view.cut(axis, mid);
        println!(
            "cut along {axis}: {:.1} ms, {} cells, {} points, {} segments",
            1e3 * t.elapsed().as_secs_f64(),
            cut.cell_kind.len(),
            cut.points.len(),
            cut.segments.len()
        );
    }
    let t = std::time::Instant::now();
    let s = view.surface();
    println!(
        "surface {:.1} ms: {} faces, {} points",
        1e3 * t.elapsed().as_secs_f64(),
        s.face_patch.len(),
        s.points.len()
    );
}
