//! Force reports: the reference values, the OpenFOAM function object, and
//! the coefficients read back from a run.
//!
//! A report (`[forces.<name>]` in `case.toml`) names patches. What it does
//! not give is derived from the geometry of those parts and the flow: the
//! drag direction from the free stream or inlet velocity, lift upwards (z)
//! across it, the reference area as the frontal area of the parts (their
//! outline seen along the flow), the reference length as their extent
//! along it, the centre of moments as the middle of their bounding box.

use vortek_case::Case;
use vortek_case::model::glob;
use vortek_foam::boundary::Patch;
use vortek_foam::write::{Dict, num, vector};

use crate::geometry::Geometry;
use crate::{EngineError, Project, message};

/// Everything a force coefficient needs.
#[derive(Clone, Debug, PartialEq)]
pub struct Reference {
    pub patches: Vec<String>,
    /// In m^2.
    pub area: f64,
    /// In m.
    pub length: f64,
    pub centre: [f64; 3],
    pub drag: [f64; 3],
    pub lift: [f64; 3],
    pub pitch: [f64; 3],
    /// In m/s.
    pub speed: f64,
    /// In kg/m^3: forces come out in newtons.
    pub density: f64,
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = dot(a, a).sqrt();
    (n > 1e-12).then(|| a.map(|x| x / n))
}

/// The name of a report's function object and its output folder.
pub fn function_name(report: &str) -> String {
    let clean: String = report.chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' }).collect();
    format!("forces_{clean}")
}

/// The reference values of every report in the case.
pub fn references(
    case: &Case,
    patches: &[Patch],
    geometry: &Geometry,
    flow: Option<[f64; 3]>,
    speed: f64,
) -> Result<Vec<(String, Reference)>, EngineError> {
    let mut out = Vec::new();
    for (name, f) in &case.forces {
        let matches = |n: &str| f.patches.iter().any(|p| glob(p, n));
        let names: Vec<String> =
            patches.iter().filter(|p| p.n_faces > 0 && matches(&p.name)).map(|p| p.name.clone()).collect();
        if names.is_empty() {
            return Err(message(format!("[forces.{name}]: no patch of the mesh matches {:?}", f.patches)));
        }
        let drag = f.drag_direction.map(|d| d.0).or_else(|| flow.and_then(unit)).unwrap_or([1.0, 0.0, 0.0]);
        let up = f.lift_direction.map_or_else(
            || if dot(drag, [0.0, 0.0, 1.0]).abs() > 0.9 { [0.0, 1.0, 0.0] } else { [0.0, 0.0, 1.0] },
            |l| l.0,
        );
        let along = dot(up, drag);
        let lift = unit([up[0] - along * drag[0], up[1] - along * drag[1], up[2] - along * drag[2]])
            .ok_or_else(|| message(format!("[forces.{name}]: the lift direction is along the drag")))?;
        let pitch = cross(lift, drag);

        // The parts' own triangles, for what is derived from them.
        let parts: Vec<usize> =
            geometry.part_names.iter().enumerate().filter(|(_, n)| matches(n)).map(|(i, _)| i).collect();
        let tris: Vec<[u32; 3]> = geometry
            .surface
            .tris
            .iter()
            .zip(&geometry.parts)
            .filter(|(_, p)| parts.contains(&(**p as usize)))
            .map(|(t, _)| *t)
            .collect();
        let needs_geometry = f.reference_area.is_none() || f.reference_length.is_none() || f.centre.is_none();
        if needs_geometry && tris.is_empty() {
            return Err(message(format!(
                "[forces.{name}]: {} not part of the geometry; give reference_area, reference_length and centre",
                names.join(", ")
            )));
        }
        let points = &geometry.surface.points;
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        let (mut along_lo, mut along_hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for t in &tris {
            for &i in t {
                let p = points[i as usize];
                for k in 0..3 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
                let s = dot(p, drag);
                along_lo = along_lo.min(s);
                along_hi = along_hi.max(s);
            }
        }
        out.push((
            name.clone(),
            Reference {
                patches: names,
                area: f.reference_area.map_or_else(|| projected_area(points, &tris, drag), |a| a.0),
                length: f.reference_length.map_or(along_hi - along_lo, |l| l.0),
                centre: f.centre.map_or([0, 1, 2].map(|k| 0.5 * (lo[k] + hi[k])), |c| c.0),
                drag,
                lift,
                pitch,
                speed,
                density: case.physics.fluid.density,
            },
        ));
    }
    Ok(out)
}

/// The `forceCoeffs` function object for a report.
pub fn function_object(r: &Reference) -> Dict {
    let mut d = Dict::new();
    d.set("type", "forceCoeffs")
        .set("libs", "(forces)")
        .set("writeControl", "timeStep")
        .set("writeInterval", "1")
        .set("patches", format!("({})", r.patches.join(" ")))
        .set("rho", "rhoInf")
        .set("rhoInf", num(r.density))
        .set("CofR", vector(r.centre))
        .set("dragDir", vector(r.drag))
        .set("liftDir", vector(r.lift))
        .set("pitchAxis", vector(r.pitch))
        .set("magUInf", num(r.speed))
        .set("lRef", num(r.length))
        .set("Aref", num(r.area));
    d
}

/// The area of the outline of the triangles seen along `dir`: they are
/// projected onto the plane across it and painted into a fine grid, so
/// overlapping parts count once.
pub fn projected_area(points: &[[f64; 3]], tris: &[[u32; 3]], dir: [f64; 3]) -> f64 {
    const N: usize = 1024;
    let Some(d) = unit(dir) else { return 0.0 };
    let helper = if d[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let Some(u) = unit(cross(d, helper)) else { return 0.0 };
    let v = cross(d, u);
    let flat: Vec<[f64; 2]> = points.iter().map(|&p| [dot(p, u), dot(p, v)]).collect();
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for t in tris {
        for &i in t {
            let p = flat[i as usize];
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
    }
    let size = (hi[0] - lo[0]).max(hi[1] - lo[1]);
    if size.is_nan() || size <= 0.0 {
        return 0.0;
    }
    let cell = size / N as f64;
    let mut covered = vec![false; N * N];
    for t in tris {
        let [a, b, c] = t.map(|i| flat[i as usize]);
        let area2 = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        if area2 == 0.0 {
            continue;
        }
        let range = |k: usize| {
            let mn = a[k].min(b[k]).min(c[k]);
            let mx = a[k].max(b[k]).max(c[k]);
            let i0 = (((mn - lo[k]) / cell).floor().max(0.0)) as usize;
            let i1 = ((((mx - lo[k]) / cell).ceil()) as usize).min(N);
            i0..i1
        };
        let edge = |p: [f64; 2], q: [f64; 2], x: [f64; 2]| {
            ((q[0] - p[0]) * (x[1] - p[1]) - (q[1] - p[1]) * (x[0] - p[0])) * area2.signum()
        };
        for j in range(1) {
            for i in range(0) {
                let x = [lo[0] + (i as f64 + 0.5) * cell, lo[1] + (j as f64 + 0.5) * cell];
                if edge(a, b, x) >= 0.0 && edge(b, c, x) >= 0.0 && edge(c, a, x) >= 0.0 {
                    covered[j * N + i] = true;
                }
            }
        }
    }
    covered.iter().filter(|&&c| c).count() as f64 * cell * cell
}

/// The coefficients of a report over the iterations of a run.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct History {
    /// Column names after the time: `Cd`, `Cl`, `CmPitch`, ...
    pub columns: Vec<String>,
    /// Time and the columns' values, in time order.
    pub rows: Vec<(f64, Vec<f64>)>,
}

impl History {
    pub fn column(&self, name: &str) -> Option<Vec<f64>> {
        let i = self.columns.iter().position(|c| c == name)?;
        Some(self.rows.iter().map(|(_, v)| v[i]).collect())
    }
}

/// The history of report `name` in the case's `postProcessing`, joined
/// over restarts (a later start replaces the times it repeats).
pub fn history(project: &Project, name: &str) -> Option<History> {
    let dir = project.path("postProcessing").join(function_name(name));
    let mut starts: Vec<(f64, std::path::PathBuf)> = std::fs::read_dir(&dir)
        .ok()?
        .flatten()
        .filter_map(|e| Some((e.file_name().to_string_lossy().parse::<f64>().ok()?, e.path().join("coefficient.dat"))))
        .filter(|(_, p)| p.is_file())
        .collect();
    starts.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut h = History::default();
    for (_, path) in starts {
        let text = std::fs::read_to_string(&path).ok()?;
        for line in text.lines() {
            if let Some(header) = line.strip_prefix('#') {
                let words: Vec<&str> = header.split_whitespace().collect();
                if words.first() == Some(&"Time") {
                    h.columns = words[1..].iter().map(|w| (*w).to_owned()).collect();
                }
                continue;
            }
            let mut values = line.split_whitespace().filter_map(|w| w.parse::<f64>().ok());
            let Some(t) = values.next() else { continue };
            let v: Vec<f64> = values.collect();
            if v.len() != h.columns.len() {
                continue;
            }
            // A restart repeats nothing before its start, but may overlap
            // the end of the last piece: drop what it replaces.
            while h.rows.last().is_some_and(|(last, _)| *last >= t) {
                h.rows.pop();
            }
            h.rows.push((t, v));
        }
    }
    (!h.rows.is_empty()).then_some(h)
}

/// Drag and lift of a report: at the last iteration, and their mean and
/// range over the last third (steady runs of separated flow keep
/// oscillating; the mean is the number to compare).
#[derive(Clone, Debug, PartialEq)]
pub struct Summary {
    pub name: String,
    pub iterations: usize,
    pub cd: f64,
    pub cl: f64,
    pub cd_mean: f64,
    pub cl_mean: f64,
    pub cd_range: (f64, f64),
}

pub fn summaries(project: &Project) -> Vec<Summary> {
    let mut out = Vec::new();
    for name in project.case().forces.keys() {
        let Some(h) = history(project, name) else { continue };
        let (Some(cd), Some(cl)) = (h.column("Cd"), h.column("Cl")) else { continue };
        let from = 2 * cd.len() / 3;
        let tail = |v: &[f64]| v[from..].iter().sum::<f64>() / (v.len() - from) as f64;
        let range = cd[from..].iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
        out.push(Summary {
            name: name.clone(),
            iterations: cd.len(),
            cd: *cd.last().unwrap_or(&f64::NAN),
            cl: *cl.last().unwrap_or(&f64::NAN),
            cd_mean: tail(&cd),
            cl_mean: tail(&cl),
            cd_range: range,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A box as twelve triangles.
    fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
        let p: Vec<[f64; 3]> = (0..8)
            .map(|i| {
                [
                    if i & 1 == 0 { lo[0] } else { hi[0] },
                    if i & 2 == 0 { lo[1] } else { hi[1] },
                    if i & 4 == 0 { lo[2] } else { hi[2] },
                ]
            })
            .collect();
        let quads = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
        let t = quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).collect();
        (p, t)
    }

    #[test]
    fn frontal_area_of_a_box_and_of_two_overlapping_ones() {
        let (p, t) = cuboid([0.0, 0.0, 0.0], [1.044, 0.389, 0.288]);
        let a = projected_area(&p, &t, [1.0, 0.0, 0.0]);
        assert!((a - 0.389 * 0.288).abs() < 2e-3 * 0.112, "{a}");
        // A second box hidden behind the first adds nothing.
        let (q, s) = cuboid([2.0, 0.1, 0.1], [3.0, 0.2, 0.2]);
        let mut points = p.clone();
        points.extend(q);
        let tris: Vec<[u32; 3]> = t.iter().copied().chain(s.iter().map(|x| x.map(|i| i + 8))).collect();
        assert!((projected_area(&points, &tris, [1.0, 0.0, 0.0]) - a).abs() < 1e-9);
        // Seen from above it shows both.
        let top = projected_area(&points, &tris, [0.0, 0.0, -1.0]);
        assert!((top - (1.044 * 0.389 + 1.0 * 0.1)).abs() < 3e-3, "{top}");
    }

    #[test]
    fn names_of_function_objects() {
        assert_eq!(function_name("drag"), "forces_drag");
        assert_eq!(function_name("body and stilts"), "forces_body_and_stilts");
    }
}
