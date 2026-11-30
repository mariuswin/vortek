//! The Vortek case model.
//!
//! A case is one file, `case.toml`: the geometry, where the fluid is, how
//! to mesh it, the physics, the boundary conditions in physical terms, how
//! to run, and the overrides experts made to the generated OpenFOAM files.
//! [`CaseFile`] reads it and changes it without losing comments or layout;
//! [`Case`] is what it says, in SI units.

pub mod model;
pub mod units;

mod file;

pub use file::{CaseError, CaseFile};
pub use model::{
    Around, Boundary, Case, Direction, Domain, FileMode, Fluid, Forces, Geometry, GeometryFile, Inflow,
    InletTurbulence, Mesh, Mesher, OpenFoam, Override, Physics, Run, TimeMode, Turbulence, WallTreatment,
};

#[cfg(test)]
mod tests;
