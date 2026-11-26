//! Our own tet mesher, to fill the gap between the layer top and the hex
//! core in place of TetGen.
//!
//! Built in stages, each tested on its own; until the last is done,
//! [`crate::tetfill`] still runs TetGen.
//!
//! 1. [`predicates`]: exact orientation and in-sphere tests, ties broken
//!    by symbolic perturbation.
//! 2. [`delaunay`]: the Delaunay tetrahedralisation of a point set.
//! 3. Recovering the gap's boundary: every facet present as tet faces,
//!    without points added on it.
//! 4. Removing the tets outside the gap and in its holes.
//! 5. Quality: points added inside until the tets, and above all their
//!    dual polyhedra, are good enough.

pub mod delaunay;
pub mod predicates;
