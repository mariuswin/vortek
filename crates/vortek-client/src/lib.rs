//! Vortek Studio: a case's geometry in 3D, its conditions, mesh, physics
//! and run in one window. Everything goes through `case.toml` and the
//! engine the command line uses.

mod app;
mod dialog;
mod scene;
mod theme;
mod viewport;

pub use app::App;
