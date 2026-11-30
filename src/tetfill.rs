//! Tet fill of the gap between layer top and hex core: the gap's boundary,
//! the fill's data, and the fill by TetGen.
//!
//! Our own tet mesher (`crate::tet`) fills the gap by default. TetGen, an
//! external program (AGPL, so never linked, see docs/DESIGN.md "Licence"),
//! is still here for comparison (`--tet tetgen`). Its switches:
//!
//! - `-p`  tetrahedralise the boundary we give it (a PLC)
//! - `-Y`  keep the boundary exactly: no Steiner points on it, so every
//!         layer-top triangle and core face edge survives
//! - `-M`  do not merge coplanar facets; merging would re-triangulate across
//!         neighbouring core faces and lose their edges
//! - `-q`  quality refinement (radius-edge ratio, min dihedral 10 deg),
//!         interior Steiner points only because of -Y. Slivers whose four
//!         corners all sit on the fixed boundary stay (car: a few dozen
//!         below 3 deg, worst 0.3 deg); our own mesher will need sliver
//!         removal for those.
//!
//! The boundary: core faces of the `gap` patch (polygons, hanging nodes
//! included) and the layer-top triangles. One hole point per body, on the
//! wall, removes the tets inside the layer stack; TetGen removes everything
//! outside the core's gap surface by itself.

use crate::geom::{cross, dot, sub};
use crate::layers::{Layers, PATCH_TOP};
use crate::polymesh::{Builder, PatchKind, PolyMesh, PATCH_GAP};
use std::io::Write;
use std::path::Path;

/// Where a fill point came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Source {
    Core(u32),
    Layer(u32),
    /// Added by the tet mesher, always in the interior.
    Steiner,
}

pub const MARK_LAYER: u32 = 1;
pub const MARK_CORE: u32 = 2;
pub const MARK_WALL: u32 = 3;

pub struct GapBoundary {
    pub points: Vec<[f64; 3]>,
    pub source: Vec<Source>,
    pub facets: Vec<Vec<u32>>,
    pub marker: Vec<u32>,
    pub holes: Vec<[f64; 3]>,
}

/// The gap's boundary for TetGen. Hole points mark the enclosed regions
/// that must stay empty: every connected piece of the hex core, and the
/// inside of every piece of the wall (a body floating in the fluid encloses
/// one). Whatever is outside the boundary altogether TetGen removes by
/// itself, and a hole point that lands there does no harm.
pub fn gap_boundary(core: &PolyMesh, layers: &Layers, layer_mesh: &PolyMesh) -> GapBoundary {
    let mut b = GapBoundary {
        points: Vec::new(),
        source: Vec::new(),
        facets: Vec::new(),
        marker: Vec::new(),
        holes: Vec::new(),
    };
    // Point maps per source mesh, so facets from the same mesh share points.
    let mut core_id: crate::HashMap<u32, u32> = crate::HashMap::default();
    let mut layer_id: crate::HashMap<u32, u32> = crate::HashMap::default();
    let add_faces = |mesh: &PolyMesh, patch: usize, mark: u32, id: &mut crate::HashMap<u32, u32>, b: &mut GapBoundary| {
        let p = &mesh.patches[patch];
        for f in p.start..p.start + p.size {
            let facet = mesh.faces[f]
                .iter()
                .map(|&v| {
                    *id.entry(v).or_insert_with(|| {
                        b.points.push(mesh.points[v as usize]);
                        b.source.push(if mark == MARK_CORE { Source::Core(v) } else { Source::Layer(v) });
                        (b.points.len() - 1) as u32
                    })
                })
                .collect();
            b.facets.push(facet);
            b.marker.push(mark);
        }
    };
    add_faces(core, PATCH_GAP, MARK_CORE, &mut core_id, &mut b);
    add_faces(layer_mesh, PATCH_TOP, MARK_LAYER, &mut layer_id, &mut b);
    // Walls without layers bound the gap directly. They start at the top of
    // the columns next to them, so they use the top-level layer points (for
    // vertices without a column those are the wall points). The zero-area
    // fan triangles along them are left out: they join columns whose feet
    // stand at the same place, so their corners are distinct points at one
    // place, and the tet mesher takes no duplicate points. They bound
    // nothing anyway; the real triangles beside them carry the wall.
    let nv = layers.wall.points.len() as u32;
    let top = layers.n_layers as u32 * nv;
    for (t, tri) in layers.wall.tris.iter().enumerate() {
        if layers.layered[t] || layers.fan_tri[t] {
            continue;
        }
        let facet = tri
            .iter()
            .map(|&v| {
                let p = top + v;
                *layer_id.entry(p).or_insert_with(|| {
                    b.points.push(layer_mesh.points[p as usize]);
                    b.source.push(Source::Layer(p));
                    (b.points.len() - 1) as u32
                })
            })
            .collect();
        b.facets.push(facet);
        b.marker.push(MARK_WALL);
    }

    {
        // The core is enclosed by the gap: one hole per connected piece of
        // it, at the centre of one of its cells.
        let n = core.n_cells;
        let mut parent: Vec<usize> = (0..n).collect();
        fn find(p: &mut [usize], mut x: usize) -> usize {
            while p[x] != x {
                p[x] = p[p[x]];
                x = p[x];
            }
            x
        }
        for f in 0..core.neighbour.len() {
            let (a, c) = (find(&mut parent, core.owner[f] as usize), find(&mut parent, core.neighbour[f] as usize));
            parent[a] = c;
        }
        let centres = crate::check::geometry(core).cell_centres;
        let mut seen = crate::HashSet::default();
        for c in 0..n {
            if seen.insert(find(&mut parent, c)) {
                b.holes.push(centres[c]);
            }
        }
    }

    // One hole per connected piece of the wall, inside the body. A vertex
    // with a column is inside the closed layer-top surface around it; a
    // piece without layers gets a point just behind its wall instead.
    let nv = layers.wall.points.len();
    let mut parent: Vec<usize> = (0..nv).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    for t in &layers.wall.tris {
        for k in 1..3 {
            let (a, c) = (find(&mut parent, t[0] as usize), find(&mut parent, t[k] as usize));
            parent[a] = c;
        }
    }
    let mut best: crate::HashMap<usize, usize> = crate::HashMap::default();
    for v in 0..nv {
        let r = find(&mut parent, v);
        let e = best.entry(r).or_insert(v);
        if !layers.column[*e] && layers.column[v] {
            *e = v;
        }
    }
    let mut pieces: Vec<(usize, usize)> = best.into_iter().collect();
    pieces.sort_unstable();
    let size = layers.wall.bbox().map_or(1.0, |bb| bb.size());
    for (_, v) in pieces {
        if layers.column[v] {
            b.holes.push(layers.wall.points[v]);
        } else {
            let mut n = [0.0; 3];
            for (t, tri) in layers.wall.tris.iter().enumerate() {
                if tri.contains(&(v as u32)) {
                    n = crate::geom::add(n, layers.wall.normal(t).unwrap_or([0.0; 3]));
                }
            }
            let n = crate::geom::normalize(n).unwrap_or([0.0, 0.0, 1.0]);
            b.holes.push(crate::geom::sub(layers.wall.points[v], crate::geom::scale(n, 1e-4 * size)));
        }
    }
    b
}

pub fn write_poly(path: &Path, b: &GapBoundary) -> std::io::Result<()> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    writeln!(w, "# hexcoremesher gap boundary\n{} 3 0 0", b.points.len())?;
    for (i, p) in b.points.iter().enumerate() {
        writeln!(w, "{i} {:.17e} {:.17e} {:.17e}", p[0], p[1], p[2])?;
    }
    writeln!(w, "{} 1", b.facets.len())?;
    for (f, m) in b.facets.iter().zip(&b.marker) {
        write!(w, "1 0 {m}\n{}", f.len())?;
        for v in f {
            write!(w, " {v}")?;
        }
        writeln!(w)?;
    }
    writeln!(w, "{}", b.holes.len())?;
    for (i, h) in b.holes.iter().enumerate() {
        writeln!(w, "{i} {:.17e} {:.17e} {:.17e}", h[0], h[1], h[2])?;
    }
    writeln!(w, "0")?;
    Ok(())
}

#[derive(Debug)]
pub enum FillError {
    Io(std::io::Error),
    /// TetGen could not be started; it is looked up as `$TETGEN` or
    /// `tetgen` on the PATH.
    NoTetgen(std::io::Error),
    TetgenFailed(String),
    Parse(String),
    /// Boundary points came back moved or renumbered.
    BoundaryChanged(usize),
}

impl std::fmt::Display for FillError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FillError::Io(e) => write!(f, "io: {e}"),
            FillError::NoTetgen(e) => write!(f, "cannot run tetgen ($TETGEN or PATH): {e}"),
            FillError::TetgenFailed(msg) => write!(f, "tetgen failed:\n{msg}"),
            FillError::Parse(msg) => write!(f, "cannot read tetgen output: {msg}"),
            FillError::BoundaryChanged(i) => write!(f, "tetgen moved or renumbered boundary point {i}"),
        }
    }
}

impl std::error::Error for FillError {}

impl From<std::io::Error> for FillError {
    fn from(e: std::io::Error) -> Self {
        FillError::Io(e)
    }
}

/// Tets of the gap. The first `boundary.points.len()` points are the
/// boundary points in the same order; the rest are Steiner points.
pub struct TetFill {
    pub points: Vec<[f64; 3]>,
    pub source: Vec<Source>,
    /// Positively oriented: `d` lies on the side `(b - a) x (c - a)` points to.
    pub tets: Vec<[u32; 4]>,
}

fn numbers(line: &str) -> Vec<f64> {
    line.split('#')
        .next()
        .unwrap_or("")
        .split_whitespace()
        .filter_map(|t| t.parse().ok())
        .collect()
}

fn data_lines(text: &str) -> impl Iterator<Item = Vec<f64>> + '_ {
    text.lines().map(numbers).filter(|v| !v.is_empty())
}

/// Run TetGen in `workdir` on `boundary`.
/// Is TetGen there? Checked before the work starts, so that a missing
/// TetGen does not show up only after the slow steps.
pub fn check_tetgen() -> Result<(), String> {
    let exe = std::env::var("TETGEN").unwrap_or_else(|_| "tetgen".into());
    match std::process::Command::new(&exe).arg("-h").output() {
        Ok(_) => Ok(()),
        Err(e) => Err(format!(
            "cannot run TetGen ({exe}: {e}). Install it (Debian and Ubuntu: apt install tetgen; or build it from \
             https://wias-berlin.de/software/tetgen/) or set TETGEN to its path."
        )),
    }
}

pub fn run_tetgen(boundary: &GapBoundary, workdir: &Path, quality: f64) -> Result<TetFill, FillError> {
    std::fs::create_dir_all(workdir)?;
    let poly = workdir.join("gap.poly");
    write_poly(&poly, boundary)?;
    let exe = std::env::var("TETGEN").unwrap_or_else(|_| "tetgen".into());
    let out = std::process::Command::new(exe)
        .arg(format!("-pYMq{quality}/10Q"))
        .arg(&poly)
        .output()
        .map_err(FillError::NoTetgen)?;
    if !out.status.success() {
        return Err(FillError::TetgenFailed(format!(
            "{}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        )));
    }

    let node_text = std::fs::read_to_string(workdir.join("gap.1.node"))?;
    let mut lines = data_lines(&node_text);
    let head = lines.next().ok_or_else(|| FillError::Parse("empty .node".into()))?;
    let n = head[0] as usize;
    let mut points = Vec::with_capacity(n);
    let mut base = None;
    for l in lines.take(n) {
        if l.len() < 4 {
            return Err(FillError::Parse(format!("short node line {l:?}")));
        }
        base.get_or_insert(l[0] as usize);
        points.push([l[1], l[2], l[3]]);
    }
    let base = base.unwrap_or(0);

    // TetGen prints coordinates with limited precision: compare with a
    // tolerance, then put the exact values back so the fill shares its
    // boundary points bit for bit with the core and the layers.
    let nb = boundary.points.len();
    let scale = boundary
        .points
        .iter()
        .flat_map(|p| p.iter())
        .fold(0.0f64, |m, x| m.max(x.abs()))
        .max(1e-300);
    for i in 0..nb {
        match points.get(i) {
            Some(q) if crate::geom::norm(sub(*q, boundary.points[i])) <= 1e-12 * scale => {
                points[i] = boundary.points[i];
            }
            _ => return Err(FillError::BoundaryChanged(i)),
        }
    }
    let mut source = boundary.source.clone();
    source.resize(points.len(), Source::Steiner);

    let ele_text = std::fs::read_to_string(workdir.join("gap.1.ele"))?;
    let mut lines = data_lines(&ele_text);
    let head = lines.next().ok_or_else(|| FillError::Parse("empty .ele".into()))?;
    let nt = head[0] as usize;
    let mut tets = Vec::with_capacity(nt);
    for l in lines.take(nt) {
        if l.len() < 5 {
            return Err(FillError::Parse(format!("short ele line {l:?}")));
        }
        let mut t = [0u32; 4];
        for k in 0..4 {
            t[k] = (l[k + 1] as usize - base) as u32;
        }
        let p = |k: usize| points[t[k] as usize];
        if dot(cross(sub(p(1), p(0)), sub(p(2), p(0))), sub(p(3), p(0))) < 0.0 {
            t.swap(2, 3);
        }
        tets.push(t);
    }
    Ok(TetFill { points, source, tets })
}

/// Patch indices of `tet_mesh`.
pub const PATCH_TO_LAYERS: usize = 0;
pub const PATCH_TO_CORE: usize = 1;

/// The fill as a polyMesh of tets, boundary faces split into the side that
/// touches the layer top and the side that touches the core.
pub fn tet_mesh(fill: &TetFill) -> PolyMesh {
    let mut b = Builder::new(&[("to_layers", PatchKind::Patch), ("to_core", PatchKind::Patch)]);
    let mut open: crate::HashMap<[u32; 3], (u32, [u32; 3])> = crate::HashMap::default();
    for (c, t) in fill.tets.iter().enumerate() {
        let [a, bb, cc, d] = *t;
        // Outward faces of a positive tet.
        for f in [[a, cc, bb], [a, bb, d], [bb, cc, d], [a, d, cc]] {
            let mut key = f;
            key.sort_unstable();
            match open.remove(&key) {
                Some((other, pts)) => b.internal(pts.to_vec(), other, c as u32),
                None => {
                    open.insert(key, (c as u32, f));
                }
            }
        }
    }
    for (_, (owner, pts)) in open {
        let to_layers = pts.iter().all(|&v| matches!(fill.source[v as usize], Source::Layer(_)));
        b.boundary(pts.to_vec(), owner, if to_layers { PATCH_TO_LAYERS } else { PATCH_TO_CORE });
    }
    b.finish(fill.points.clone(), fill.tets.len())
}

/// Smallest dihedral angle over all tets, in degrees.
pub fn min_dihedral_deg(fill: &TetFill) -> f64 {
    (0..fill.tets.len()).map(|t| tet_min_dihedral_deg(fill, t)).fold(180.0, f64::min)
}

/// Smallest dihedral angle of one tet.
pub fn tet_min_dihedral_deg(fill: &TetFill, t: usize) -> f64 {
    let mut worst = 180.0f64;
    {
        let t = &fill.tets[t];
        let p: Vec<[f64; 3]> = t.iter().map(|&v| fill.points[v as usize]).collect();
        for (i, j) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
            // Edge (i, j); the other two vertices span the two faces.
            let others: Vec<usize> = (0..4).filter(|&k| k != i && k != j).collect();
            let e = sub(p[j], p[i]);
            let n1 = cross(e, sub(p[others[0]], p[i]));
            let n2 = cross(e, sub(p[others[1]], p[i]));
            let c = dot(n1, n2) / (crate::geom::norm(n1) * crate::geom::norm(n2));
            worst = worst.min(c.clamp(-1.0, 1.0).acos().to_degrees());
        }
    }
    worst
}
