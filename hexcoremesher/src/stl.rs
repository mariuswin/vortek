//! STL reading.
//!
//! Both the ascii and the binary flavour turn up in the tutorial
//! geometries, and a few of the ascii files were written by tools that put
//! nonsense in the `facet normal` field, so we recompute normals from the
//! winding instead of trusting the file. Degenerate triangles are dropped
//! during load; they break the octree classification and the surface
//! normals later on.

use crate::geom;

/// A surface, stored as a flat triangle soup. No vertex merging at this
/// stage; healing is a separate step so we can report how bad the input was.
#[derive(Clone, Debug, Default)]
pub struct TriSurface {
    pub points: Vec<[f64; 3]>,
    /// Triangles as indices into `points`, 3 per triangle.
    pub tris: Vec<[u32; 3]>,
}

impl TriSurface {
    pub fn num_tris(&self) -> usize {
        self.tris.len()
    }

    pub fn triangle(&self, i: usize) -> [[f64; 3]; 3] {
        let t = self.tris[i];
        [
            self.points[t[0] as usize],
            self.points[t[1] as usize],
            self.points[t[2] as usize],
        ]
    }

    pub fn bbox(&self) -> Option<crate::Aabb> {
        let mut it = self.points.iter();
        let first = *it.next()?;
        let mut bb = crate::Aabb::new(first, first);
        for p in it {
            for i in 0..3 {
                bb.min[i] = bb.min[i].min(p[i]);
                bb.max[i] = bb.max[i].max(p[i]);
            }
        }
        Some(bb)
    }

    /// Unit normal, recomputed from the winding. `None` for degenerate
    /// triangles, which the loader normally has already removed.
    pub fn normal(&self, i: usize) -> Option<[f64; 3]> {
        let [a, b, c] = self.triangle(i);
        geom::normalize(geom::cross(geom::sub(b, a), geom::sub(c, a)))
    }
}

#[derive(Debug)]
pub enum StlError {
    Io(std::io::Error),
    /// The file starts like ascii but ran out of tokens.
    TruncatedAscii { offset: usize },
    /// Binary file whose length does not match the triangle count in the
    /// header. Usually a sign the file is truncated or was not STL at all.
    BadBinaryLength { expected: usize, actual: usize },
    /// Something that is neither ascii nor binary.
    Unrecognised,
}

impl std::fmt::Display for StlError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            StlError::Io(e) => write!(f, "io error: {e}"),
            StlError::TruncatedAscii { offset } => {
                write!(f, "ascii stl ended in the middle of a facet near byte {offset}")
            }
            StlError::BadBinaryLength { expected, actual } => write!(
                f,
                "binary stl says it holds {expected} bytes of triangles but the file has {actual}"
            ),
            StlError::Unrecognised => write!(f, "not an stl file (neither ascii nor binary)"),
        }
    }
}

impl std::error::Error for StlError {}

impl From<std::io::Error> for StlError {
    fn from(e: std::io::Error) -> Self {
        StlError::Io(e)
    }
}

/// What the reader found besides the triangles.
#[derive(Debug, Default, Clone)]
pub struct LoadStats {
    /// Triangles thrown away because they had no area.
    pub degenerate_removed: usize,
    /// Part of every kept triangle, an index into `part_names`. An ascii
    /// file has one part per `solid` block, named after it; a binary file
    /// is a single part.
    pub parts: Vec<u32>,
    pub part_names: Vec<String>,
}

const MIN_AREA: f64 = 1e-20;

pub fn read_stl(bytes: &[u8]) -> Result<(TriSurface, LoadStats), StlError> {
    if looks_binary(bytes) {
        read_binary(bytes)
    } else {
        read_ascii(bytes)
    }
}

/// Binary and ascii STL are told apart by the header trick: a binary file
/// carries the triangle count in bytes 80..84, and when that lines up with
/// the file length it is binary no matter what the header text claims.
fn looks_binary(bytes: &[u8]) -> bool {
    if bytes.len() < 84 {
        return false;
    }
    let n = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]) as usize;
    let expected = 84 + 50 * n;
    if expected == bytes.len() {
        return true;
    }
    // Header does not list "solid", another strong hint.
    !bytes.starts_with(b"solid")
}

fn read_ascii(bytes: &[u8]) -> Result<(TriSurface, LoadStats), StlError> {
    let text = std::str::from_utf8(bytes).map_err(|_| StlError::Unrecognised)?;
    let mut surface = TriSurface::default();
    let mut stats = LoadStats::default();

    let mut tokens = text.split_whitespace().peekable();
    let mut pending: Vec<[f64; 3]> = Vec::with_capacity(3);
    let mut part: Option<u32> = None;

    while let Some(tok) = tokens.next() {
        match tok {
            "solid" => {
                // The name is whatever follows up to the first facet.
                let mut words = Vec::new();
                while let Some(&t) = tokens.peek() {
                    if t == "facet" || t == "endsolid" {
                        break;
                    }
                    tokens.next();
                    if t == "color" {
                        // Some writers add a colour: three numbers, not
                        // part of the name.
                        for _ in 0..3 {
                            tokens.next();
                        }
                        continue;
                    }
                    words.push(t);
                }
                let name = if words.is_empty() { format!("part{}", stats.part_names.len()) } else { words.join("_") };
                part = Some(match stats.part_names.iter().position(|n| *n == name) {
                    Some(i) => i as u32,
                    None => {
                        stats.part_names.push(name);
                        (stats.part_names.len() - 1) as u32
                    }
                });
            }
            "vertex" => {
                let p = read_vec3(&mut tokens).ok_or(StlError::TruncatedAscii {
                    offset: tokens.peek().map(|t| t.as_ptr() as usize).unwrap_or(0),
                })?;
                pending.push(p);
            }
            "endloop" => {
                if pending.len() == 3 {
                    let p = *part.get_or_insert_with(|| {
                        stats.part_names.push("wall".into());
                        (stats.part_names.len() - 1) as u32
                    });
                    if push_triangle(&mut surface, &mut stats, pending[0], pending[1], pending[2]) {
                        stats.parts.push(p);
                    }
                }
                pending.clear();
            }
            // "facet", "normal", "outer" and the numbers after them carry
            // nothing we use; the normal is recomputed.
            _ => {}
        }
    }

    // A file made of nothing but degenerate facets is not a surface. Refusing
    // it is friendlier than handing an empty mesh to the octree.
    if surface.tris.is_empty() && stats.degenerate_removed == 0 {
        return Err(StlError::Unrecognised);
    }
    Ok((surface, stats))
}

fn read_vec3<'a, I>(tokens: &mut std::iter::Peekable<I>) -> Option<[f64; 3]>
where
    I: Iterator<Item = &'a str>,
{
    let mut v = [0.0; 3];
    for slot in v.iter_mut() {
        *slot = tokens.next()?.parse().ok()?;
    }
    Some(v)
}

fn read_binary(bytes: &[u8]) -> Result<(TriSurface, LoadStats), StlError> {
    let n = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]) as usize;
    let expected = 84 + 50 * n;
    if expected != bytes.len() {
        return Err(StlError::BadBinaryLength {
            expected,
            actual: bytes.len(),
        });
    }

    let mut surface = TriSurface::default();
    let mut stats = LoadStats::default();
    surface.tris.reserve(n);
    surface.points.reserve(3 * n);

    let mut off = 84;
    for _ in 0..n {
        // Skip the stored normal (12 bytes), it is not trustworthy.
        off += 12;
        let mut v = [[0.0f64; 3]; 3];
        for p in v.iter_mut() {
            for slot in p.iter_mut() {
                *slot = f32::from_le_bytes([bytes[off], bytes[off + 1], bytes[off + 2], bytes[off + 3]])
                    as f64;
                off += 4;
            }
        }
        // 2 byte attribute count, unused.
        off += 2;
        if push_triangle(&mut surface, &mut stats, v[0], v[1], v[2]) {
            stats.parts.push(0);
        }
    }
    stats.part_names.push("wall".into());

    Ok((surface, stats))
}

/// Add a triangle unless it has no area; returns whether it was kept.
fn push_triangle(surface: &mut TriSurface, stats: &mut LoadStats, a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> bool {
    if geom::triangle_area2(a, b, c) <= MIN_AREA {
        stats.degenerate_removed += 1;
        return false;
    }
    let base = surface.points.len() as u32;
    surface.points.push(a);
    surface.points.push(b);
    surface.points.push(c);
    surface.tris.push([base, base + 1, base + 2]);
    true
}

/// Read a gzipped STL from disk. The tutorial geometries are stored this way.
pub fn read_stl_gz_file(path: impl AsRef<std::path::Path>) -> Result<(TriSurface, LoadStats), StlError> {
    use std::io::Read;
    let file = std::fs::File::open(path)?;
    let mut decoder = flate2::read::GzDecoder::new(file);
    let mut bytes = Vec::new();
    decoder.read_to_end(&mut bytes)?;
    read_stl(&bytes)
}

/// Read an STL from disk: ascii or binary, plain or gzipped (recognised
/// by the gzip magic bytes, not the file name).
pub fn read_stl_file(path: impl AsRef<std::path::Path>) -> Result<(TriSurface, LoadStats), StlError> {
    let bytes = std::fs::read(path)?;
    if bytes.starts_with(&[0x1f, 0x8b]) {
        use std::io::Read;
        let mut out = Vec::new();
        flate2::read::GzDecoder::new(&bytes[..]).read_to_end(&mut out)?;
        read_stl(&out)
    } else {
        read_stl(&bytes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ascii_solids_become_parts() {
        let text = "solid wing\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid wing\n\
                    solid far field\nfacet normal 0 0 1\nouter loop\nvertex 0 0 1\nvertex 1 0 1\nvertex 0 1 1\nendloop\nendfacet\n\
                    facet normal 0 0 1\nouter loop\nvertex 0 0 2\nvertex 1 0 2\nvertex 0 1 2\nendloop\nendfacet\nendsolid far field\n";
        let (s, st) = read_stl(text.as_bytes()).unwrap();
        assert_eq!(s.num_tris(), 3);
        assert_eq!(st.part_names, vec!["wing".to_string(), "far_field".to_string()]);
        assert_eq!(st.parts, vec![0, 1, 1]);
    }

    #[test]
    fn plain_and_gzipped_files_read_the_same() {
        use std::io::Write;
        let tri = [[0.0f32, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let raw = binary_stl(&[tri]);
        let dir = std::env::temp_dir().join(format!("hcm-stl-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("a.stl"), &raw).unwrap();
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        gz.write_all(&raw).unwrap();
        std::fs::write(dir.join("a.stl.gz"), gz.finish().unwrap()).unwrap();
        let (p, _) = read_stl_file(dir.join("a.stl")).unwrap();
        let (g, _) = read_stl_file(dir.join("a.stl.gz")).unwrap();
        assert_eq!(p.points, g.points);
        assert_eq!(p.num_tris(), 1);
        std::fs::remove_dir_all(dir).ok();
    }

    fn binary_stl(tris: &[[[f32; 3]; 3]]) -> Vec<u8> {
        let mut out = vec![0u8; 80];
        out.extend_from_slice(&(tris.len() as u32).to_le_bytes());
        for t in tris {
            out.extend_from_slice(&[0u8; 12]); // normal, ignored
            for p in t {
                for c in p {
                    out.extend_from_slice(&c.to_le_bytes());
                }
            }
            out.extend_from_slice(&[0u8; 2]);
        }
        out
    }

    #[test]
    fn binary_roundtrip() {
        let data = binary_stl(&[
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            [[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]],
        ]);
        let (s, stats) = read_stl(&data).unwrap();
        assert_eq!(s.num_tris(), 2);
        assert_eq!(stats.degenerate_removed, 0);
        assert_eq!(s.normal(0).unwrap(), [0.0, 0.0, 1.0]);
    }

    #[test]
    fn ascii_roundtrip_ignores_stored_normals() {
        let text = "solid test
facet normal 1 0 0
 outer loop
  vertex 0 0 0
  vertex 1 0 0
  vertex 0 1 0
 endloop
endfacet
endsolid test
";
        let (s, _) = read_stl(text.as_bytes()).unwrap();
        assert_eq!(s.num_tris(), 1);
        // Stored normal said +x, winding says +z. We trust the winding.
        assert_eq!(s.normal(0).unwrap(), [0.0, 0.0, 1.0]);
    }

    #[test]
    fn degenerate_triangles_are_dropped() {
        let text = "solid t
facet normal 0 0 1
 outer loop
  vertex 0 0 0
  vertex 1 1 1
  vertex 2 2 2
 endloop
endfacet
endsolid t
";
        let (s, stats) = read_stl(text.as_bytes()).unwrap();
        assert_eq!(s.num_tris(), 0);
        assert_eq!(stats.degenerate_removed, 1);
    }

    #[test]
    fn empty_ascii_is_an_error() {
        assert!(matches!(read_stl(b"solid empty\nendsolid empty\n"), Err(StlError::Unrecognised)));
    }

    #[test]
    fn truncated_binary_is_an_error() {
        let mut data = binary_stl(&[[[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]]);
        data.pop();
        assert!(matches!(read_stl(&data), Err(StlError::BadBinaryLength { .. })));
    }

    #[test]
    fn binary_header_that_starts_with_solid_still_reads() {
        // Some writers put "solid" in the binary header by accident. The
        // length check has to win.
        let mut data = binary_stl(&[[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]]);
        data[..5].copy_from_slice(b"solid");
        let (s, _) = read_stl(&data).unwrap();
        assert_eq!(s.num_tris(), 1);
    }

    #[test]
    fn bbox_of_single_triangle() {
        let text = "solid t
facet normal 0 0 1
 outer loop
  vertex -1 2 3
  vertex 4 -5 6
  vertex 0 0 0
 endloop
endfacet
endsolid t
";
        let (s, _) = read_stl(text.as_bytes()).unwrap();
        let bb = s.bbox().unwrap();
        assert_eq!(bb.min, [-1.0, -5.0, 0.0]);
        assert_eq!(bb.max, [4.0, 2.0, 6.0]);
    }
}
