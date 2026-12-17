//! What the user sets, and everything derived from it.
//!
//! The rule (docs/DESIGN.md, "Settings"): as few inputs as possible, sane
//! defaults for the rest, and every size that can be derived is derived.
//! The one input without a default is the first layer height, because only
//! the user knows the y+ they want.
//!
//! The size chain:
//!
//! ```text
//! first height, count, growth -> top layer height, stack height
//! top layer height / transition_ratio -> finest core cell (rounded to an
//!                                        octree level)
//! stack height + peel_layers * finest cell -> keep-out distance
//! max_cell_size (default domain / 16) -> coarsest level, filled everywhere
//! ```

use crate::orthotree::BalanceKind;

/// The user-facing settings.
#[derive(Clone, Debug)]
pub struct MeshSettings {
    /// Height of the first prism layer at the wall. No default.
    pub first_layer_height: f64,
    /// Number of prism layers. Default 5.
    pub layers: u32,
    /// Height ratio between consecutive layers. Default 1.2.
    pub growth: f64,
    /// Largest core cell. Default: a sixteenth of the domain.
    pub max_cell_size: Option<f64>,
    /// Knobs most users never touch.
    pub advanced: Advanced,
}

/// Settings with defaults chosen so nobody has to look at them.
#[derive(Clone, Debug)]
pub struct Advanced {
    /// Top layer height over the size of the first core cell. 0.5 means the
    /// core cell next to the gap is twice as tall as the last layer, a jump
    /// the transition polyhedra bridge comfortably.
    pub transition_ratio: f64,
    /// Cells of the same size before the core steps up a level (Fluent's
    /// hexcore buffer layers). Default 2.
    pub buffer_layers: u32,
    /// Finest cells left empty between the layer stack and the core, room
    /// for the transition polyhedra (Fluent's peel layers). Default 2: one
    /// cell of room left the polyhedra too cramped (77 degrees non-orthogonality
    /// on the sphere, against 53 with two).
    pub peel_layers: u32,
    /// 2:1 rule across faces only, or faces, edges and corners. Default full.
    pub balance: BalanceKind,
    /// Wall triangle edge length over the wall cell size. Default 1: the
    /// layer columns and the first core cells come out about equally wide.
    pub surface_ratio: f64,
    /// Octree levels by which walls without layers (a tunnel floor, the far
    /// field) are coarser than walls with layers. Default 0. Three makes
    /// their cells eight times bigger, which a wind tunnel round a car
    /// needs; in a tight box (the ONERA wing) it costs quality next to the
    /// body.
    pub bare_coarsening: u32,
    /// How far the hanging point in the middle of a coarse hex face moves
    /// towards the four fine hexes on it, in fine cell sizes
    /// (`optimize::tilt_level_steps`). The faces between hexes of
    /// different size lean 25 degrees against the line between the cell
    /// centres at 0, about 15 at the default of 0.25, 7 at 0.5.
    pub level_step_tilt: f64,
    /// How far the hex corners on flat stretches of the interface to the
    /// transition cells sink into the core, in hex edges (`dual::assemble`).
    /// The faces between hexes and transition cells lean 40 degrees on
    /// average against the line between the cell centres at 0, 17 at the
    /// default of 0.4 (the car); beyond 0.5 it gets worse again.
    pub gap_tilt: f64,
    /// How the layer columns are sized at bends (`layers::LayerOffset`).
    pub layer_offset: crate::layers::LayerOffset,
    /// What fills the gap between layers and core with tets. Default our
    /// own; TetGen, if installed, is there for comparison. The environment
    /// variable `HCM_TET` (`tetgen` or `own`) overrides it.
    pub tet_mesher: TetMesher,
}

/// The tet mesher for the gap.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TetMesher {
    /// The external TetGen program (`tetfill::run_tetgen`).
    TetGen,
    /// Ours (`tet::fill`), in the process.
    Own,
}

impl std::str::FromStr for TetMesher {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "tetgen" => Ok(TetMesher::TetGen),
            "own" => Ok(TetMesher::Own),
            _ => Err(format!("tet mesher {s}: tetgen or own")),
        }
    }
}

impl TetMesher {
    /// `chosen`, unless `HCM_TET` says otherwise.
    pub fn resolve(chosen: TetMesher) -> Result<TetMesher, String> {
        match std::env::var("HCM_TET") {
            Ok(v) if !v.is_empty() => v.parse(),
            _ => Ok(chosen),
        }
    }
}

impl Default for Advanced {
    fn default() -> Self {
        Advanced {
            transition_ratio: 0.5,
            buffer_layers: 2,
            peel_layers: 2,
            balance: BalanceKind::Full,
            surface_ratio: 1.0,
            bare_coarsening: 0,
            level_step_tilt: 0.25,
            gap_tilt: 0.4,
            layer_offset: crate::layers::LayerOffset::Face,
            tet_mesher: TetMesher::Own,
        }
    }
}

impl MeshSettings {
    pub fn new(first_layer_height: f64) -> Self {
        MeshSettings {
            first_layer_height,
            layers: 5,
            growth: 1.2,
            max_cell_size: None,
            advanced: Advanced::default(),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum SettingsError {
    NonPositive(&'static str),
    GrowthBelowOne(f64),
    NoLayers,
    /// The derived wall cell would need a level beyond the Morton key range.
    TooFine { wall_cell: f64, domain: f64 },
}

impl std::fmt::Display for SettingsError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            SettingsError::NonPositive(what) => write!(f, "{what} must be positive"),
            SettingsError::GrowthBelowOne(g) => write!(f, "layer growth {g} must be at least 1"),
            SettingsError::NoLayers => write!(f, "at least one prism layer is needed for now"),
            SettingsError::TooFine { wall_cell, domain } => write!(
                f,
                "wall cell {wall_cell:e} is too small for a domain of {domain}: more than {} octree levels",
                crate::octree::MORTON_BITS
            ),
        }
    }
}

impl std::error::Error for SettingsError {}

/// Everything the pipeline needs, derived once.
#[derive(Clone, Debug, PartialEq)]
pub struct Sizing {
    pub top_layer_height: f64,
    pub stack_height: f64,
    /// Octree level of the core cells next to the gap, and their size.
    pub wall_level: u32,
    pub wall_cell: f64,
    /// Every leaf is refined at least to this level.
    pub coarse_level: u32,
    pub coarse_cell: f64,
    /// Core cells stay at least this far from the surface.
    pub keep_out: f64,
    /// ... and at least this far from the layer top (the peel layers).
    pub top_clearance: f64,
    pub buffer_layers: u32,
    pub balance: BalanceKind,
    /// Target edge length of the remeshed wall.
    pub surface_size: f64,
    /// Walls without layers (a tunnel floor, the far field, a symmetry
    /// plane) can get cells `advanced.bare_coarsening` levels coarser:
    /// their level, cell size, edge length and distance to the core.
    pub bare_level: u32,
    pub bare_cell: f64,
    pub bare_surface_size: f64,
    pub bare_clearance: f64,
}


impl Sizing {
    /// Derive for a root cube of side `domain`.
    pub fn derive(s: &MeshSettings, domain: f64) -> Result<Sizing, SettingsError> {
        if !(s.first_layer_height > 0.0) {
            return Err(SettingsError::NonPositive("first layer height"));
        }
        if !(domain > 0.0) {
            return Err(SettingsError::NonPositive("domain size"));
        }
        if s.layers == 0 {
            return Err(SettingsError::NoLayers);
        }
        if !(s.growth >= 1.0) {
            return Err(SettingsError::GrowthBelowOne(s.growth));
        }
        let a = &s.advanced;
        if !(a.transition_ratio > 0.0) {
            return Err(SettingsError::NonPositive("transition ratio"));
        }
        if !(a.surface_ratio > 0.0) {
            return Err(SettingsError::NonPositive("surface ratio"));
        }
        let max_cell = s.max_cell_size.unwrap_or(domain / 16.0);
        if !(max_cell > 0.0) {
            return Err(SettingsError::NonPositive("max cell size"));
        }

        let h1 = s.first_layer_height;
        let n = s.layers as i32;
        let top = h1 * s.growth.powi(n - 1);
        let stack = if s.growth == 1.0 {
            h1 * n as f64
        } else {
            h1 * (s.growth.powi(n) - 1.0) / (s.growth - 1.0)
        };

        let level_for = |size: f64| (domain / size).log2();
        // Coarse: the first level whose cells are not bigger than max_cell.
        let coarse_level = level_for(max_cell).ceil().max(0.0) as u32;
        // Wall: nearest level in log scale, never coarser than the
        // background.
        let target = top / a.transition_ratio;
        let wall_level_f = level_for(target).round();
        if wall_level_f > crate::octree::MORTON_BITS as f64 {
            return Err(SettingsError::TooFine { wall_cell: target, domain });
        }
        let wall_level = (wall_level_f.max(0.0) as u32).max(coarse_level);
        let coarse_level = coarse_level.min(wall_level);
        let cell_at = |l: u32| domain / (1u64 << l) as f64;
        let wall_cell = cell_at(wall_level);
        let bare_level = wall_level.saturating_sub(a.bare_coarsening).max(coarse_level);
        let bare_cell = cell_at(bare_level);

        Ok(Sizing {
            top_layer_height: top,
            stack_height: stack,
            wall_level,
            wall_cell,
            coarse_level,
            coarse_cell: cell_at(coarse_level),
            keep_out: stack + a.peel_layers as f64 * wall_cell,
            top_clearance: a.peel_layers as f64 * wall_cell,
            buffer_layers: a.buffer_layers,
            balance: a.balance,
            surface_size: a.surface_ratio * wall_cell,
            bare_level,
            bare_cell,
            bare_surface_size: a.surface_ratio * bare_cell,
            bare_clearance: a.peel_layers as f64 * bare_cell,
        })
    }
}

impl std::fmt::Display for Sizing {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "layer stack   {:.4e} (top layer {:.4e})", self.stack_height, self.top_layer_height)?;
        writeln!(f, "wall cell     {:.4e} (level {})", self.wall_cell, self.wall_level)?;
        writeln!(f, "coarse cell   {:.4e} (level {})", self.coarse_cell, self.coarse_level)?;
        writeln!(f, "bare wall     {:.4e} (level {}), walls without layers", self.bare_cell, self.bare_level)?;
        writeln!(f, "keep-out      {:.4e}, {} buffer layers", self.keep_out, self.buffer_layers)?;
        write!(f, "surface edge  {:.4e}", self.surface_size)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layer_stack_sums_the_series() {
        let mut s = MeshSettings::new(0.001);
        s.layers = 3;
        s.growth = 2.0;
        let z = Sizing::derive(&s, 1.0).unwrap();
        assert!((z.stack_height - 0.007).abs() < 1e-15);
        assert!((z.top_layer_height - 0.004).abs() < 1e-15);
        s.growth = 1.0;
        let z = Sizing::derive(&s, 1.0).unwrap();
        assert!((z.stack_height - 0.003).abs() < 1e-15);
    }

    #[test]
    fn wall_cell_is_nearest_level_to_target() {
        // Defaults: 5 layers at 1.2 from 1e-3 -> top 2.0736e-3, target cell
        // 4.147e-3; on a domain of 1 that is between levels 7 (7.8e-3) and
        // 8 (3.9e-3), nearer to 8.
        let z = Sizing::derive(&MeshSettings::new(1e-3), 1.0).unwrap();
        assert_eq!(z.wall_level, 8);
        assert_eq!(z.coarse_level, 4);
        let target = z.top_layer_height / 0.5;
        assert!(z.wall_cell / target < 2f64.sqrt() && target / z.wall_cell < 2f64.sqrt());
        assert!((z.keep_out - (z.stack_height + 2.0 * z.wall_cell)).abs() < 1e-15);
    }

    #[test]
    fn coarse_never_finer_than_wall() {
        let mut s = MeshSettings::new(0.05);
        s.max_cell_size = Some(1e-4);
        let z = Sizing::derive(&s, 1.0).unwrap();
        assert!(z.coarse_level <= z.wall_level);
    }

    #[test]
    fn rejects_nonsense() {
        assert!(Sizing::derive(&MeshSettings::new(0.0), 1.0).is_err());
        assert!(Sizing::derive(&MeshSettings::new(f64::NAN), 1.0).is_err());
        let mut s = MeshSettings::new(1e-3);
        s.growth = 0.9;
        assert_eq!(Sizing::derive(&s, 1.0), Err(SettingsError::GrowthBelowOne(0.9)));
        assert!(matches!(
            Sizing::derive(&MeshSettings::new(1e-12), 1.0),
            Err(SettingsError::TooFine { .. })
        ));
    }
}
