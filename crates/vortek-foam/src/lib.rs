//! OpenFOAM input and output for Vortek.
//!
//! So far: [`dict`], OpenFOAM dictionaries read, compared and edited
//! without losing comments or layout. That is what lets Vortek keep the
//! edits an expert makes to a generated case.

pub mod dict;
