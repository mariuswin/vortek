//! Our own tet mesher, to fill the gap between the layer top and the hex
//! core in place of TetGen.
//!
//! Built in stages, each tested on its own; until the last is done,
//! [`crate::tetfill`] still runs TetGen. Stages 1 to 4 are done: on the
//! reference gaps (sphere, blob, cone, car, ONERA M6, Ahmed body) [`fill`]
//! gives positive tets only, filling the same volume as TetGen's.
//!
//! 1. [`predicates`]: exact orientation and in-sphere tests, ties broken
//!    by symbolic perturbation.
//! 2. [`delaunay`]: the Delaunay tetrahedralisation of a point set.
//! 3. [`recover`]: the gap's boundary restored, every facet present as
//!    tet faces, without points added on it (points added off it, where
//!    needed, are allowed).
//! 4. [`recover::inside`]: the tets outside the gap and in its holes
//!    removed.
//! 5. [`refine`]: points added inside until the tets are good enough
//!    (TetGen's `-q`); [`smooth`]: the added points made regular, so that
//!    the dual polyhedra stand square on the edges; [`improve`]: the last
//!    slivers flipped away.

pub mod delaunay;
pub mod improve;
pub mod predicates;
pub mod recover;
pub mod refine;
pub mod smooth;

use crate::tetfill::{GapBoundary, Source, TetFill};
use delaunay::NONE;

/// What [`fill`] did besides the tets.
#[derive(Debug, Clone)]
pub struct FillReport {
    pub recovery: recover::RecoveryReport,
    pub refine: Option<refine::RefineReport>,
    pub smooth: Option<smooth::SmoothReport>,
    pub improve: Option<improve::ImproveReport>,
    pub runs: Option<improve::RunReport>,
    /// Seconds per stage: Delaunay, recovery, inside, refinement,
    /// smoothing, slivers, runs.
    pub seconds: [f64; 7],
    pub delaunay_tets: usize,
    pub tets: usize,
}

/// The gap filled with tets by our own mesher: Delaunay, boundary
/// recovery, outside and holes removed, then refined to `quality` (none:
/// no points added but those recovery needs).
pub fn fill(boundary: &GapBoundary, quality: Option<&refine::Quality>) -> Result<(TetFill, FillReport), String> {
    let n = boundary.points.len();
    let mut seconds = [0.0; 7];
    let mut clock = std::time::Instant::now();
    let mut lap = |k: usize| {
        seconds[k] = clock.elapsed().as_secs_f64();
        clock = std::time::Instant::now();
    };
    let mut d = delaunay::Delaunay::new(&boundary.points).map_err(|e| e.to_string())?;
    lap(0);
    let delaunay_tets = d.without_far_points().len();
    let (locked, recovery) = recover::recover(&mut d, &boundary.facets);
    lap(1);
    if !recovery.failed_segments.is_empty() || !recovery.failed_faces.is_empty() {
        return Err(format!(
            "could not recover {} boundary edges and {} faces (first: {:?} {:?})",
            recovery.failed_segments.len(),
            recovery.failed_faces.len(),
            recovery.failed_segments.first(),
            recovery.failed_faces.first()
        ));
    }
    if std::env::var_os("HCM_TETDEBUG").is_some() {
        for (i, p) in d.points[n + 4..].iter().enumerate() {
            eprintln!("recovery point {i} at {p:.4?}");
        }
    }
    let inside = recover::inside(&mut d, &boundary.holes, &locked);
    d.keep_only(&inside);
    lap(2);
    let refined = quality.map(|q| refine::refine(&mut d, &locked, q));
    lap(3);
    let smoothed = quality.map(|q| smooth::smooth(&mut d, &locked, n + 4, q.smoothing_rounds));
    lap(4);
    let improved = quality.map(|q| improve::improve(&mut d, &locked, n + 4, q.min_dihedral_deg, 4));
    lap(5);
    let runs = quality.map(|_| improve::straighten_runs(&mut d, &locked, 45.0, 5.0));
    lap(6);
    let inside: Vec<u32> = (0..d.tets.len() as u32).filter(|&t| d.alive[t as usize]).collect();
    // Points: the boundary's in their order, then those added that a tet
    // inside uses (the four far points and points added outside dropped).
    let mut index: Vec<u32> = (0..d.points.len() as u32).map(|v| if v < n as u32 { v } else { NONE }).collect();
    let mut points = boundary.points.clone();
    let mut source = boundary.source.clone();
    let mut tets = Vec::with_capacity(inside.len());
    for t in inside {
        let v = d.tets[t as usize].v;
        if v.iter().any(|&x| d.is_far(x)) {
            return Err("a far point inside the gap: the boundary is not closed".into());
        }
        let w = v.map(|x| {
            if index[x as usize] == NONE {
                index[x as usize] = points.len() as u32;
                points.push(d.points[x as usize]);
                source.push(Source::Steiner);
            }
            index[x as usize]
        });
        // TetFill's orientation is the opposite of the predicates'.
        tets.push([w[0], w[2], w[1], w[3]]);
    }
    let report = FillReport { recovery, refine: refined, smooth: smoothed, improve: improved, runs, seconds, delaunay_tets, tets: tets.len() };
    Ok((TetFill { points, source, tets }, report))
}
