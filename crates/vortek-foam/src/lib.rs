//! OpenFOAM input and output for Vortek.
//!
//! - [`dict`]: dictionaries read, compared and edited without losing
//!   comments or layout, which is what lets Vortek keep the edits an
//!   expert makes to a generated case.
//! - [`write`]: dictionaries written the way OpenFOAM writes them.
//! - [`boundary`]: the patch list of a mesh.
//! - [`field`]: field files, ascii or binary, as runs write them.

pub mod boundary;
pub mod dict;
pub mod field;
pub mod write;
