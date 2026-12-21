//! What `case.toml` holds, as typed values in SI units.
//!
//! Every section is optional; what is left out gets a default. Unknown
//! keys are errors, so a typo never goes unnoticed. Quantities take units
//! (see [`crate::units`]); a plain number is taken to be in SI.
//!
//! ```toml
//! [geometry]
//! files = ["geometry/ahmed.stl", { path = "geometry/wheels.stl", units = "mm" }]
//!
//! [domain]
//! around = { factor = 4 }          # flow round the geometry; leave out for flow inside it
//!
//! [mesh]
//! first_layer_height = "1 mm"
//! layers_on = ["body", "stilts"]
//!
//! [physics]
//! time = "steady"
//! turbulence = "kOmegaSST"
//! fluid = "air"
//!
//! [boundary.inlet]
//! type = "velocity-inlet"
//! velocity = "40 m/s"
//!
//! [boundary."box_*"]               # patterns with * and ? match several patches
//! type = "slip"
//! ```

use std::fmt;
use std::path::PathBuf;

use indexmap::IndexMap;
use serde::Deserialize;
use serde::de::{self, Deserializer, Visitor};

use crate::units::{Dims, parse_quantity, parse_vector};

/// A deserialised quantity of fixed dimensions, in SI units.
macro_rules! quantity {
    ($(#[$doc:meta])* $name:ident, $dims:expr) => {
        $(#[$doc])*
        #[derive(Clone, Copy, Debug, PartialEq)]
        pub struct $name(pub f64);

        impl<'de> Deserialize<'de> for $name {
            fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
                d.deserialize_any(ScalarVisitor($dims)).map($name)
            }
        }
    };
}

quantity!(
    /// In metres.
    Length,
    Dims::LENGTH
);
quantity!(
    /// In seconds.
    Duration,
    Dims::TIME
);
quantity!(
    /// In pascal (static, gauge).
    Pressure,
    Dims::PRESSURE
);
quantity!(
    /// In kg/m^3.
    Density,
    Dims::DENSITY
);
quantity!(
    /// Dynamic, in Pa s.
    Viscosity,
    Dims::DYNAMIC_VISCOSITY
);
quantity!(
    /// In m^2.
    Area,
    Dims::AREA
);
quantity!(
    /// A plain number; `"5 %"` is 0.05.
    Fraction,
    Dims::NONE
);

struct ScalarVisitor(Dims);

impl Visitor<'_> for ScalarVisitor {
    type Value = f64;

    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}, as a number in {} or a string with a unit", self.0, self.0.si_unit())
    }

    fn visit_f64<E: de::Error>(self, v: f64) -> Result<f64, E> {
        Ok(v)
    }

    fn visit_i64<E: de::Error>(self, v: i64) -> Result<f64, E> {
        Ok(v as f64)
    }

    fn visit_u64<E: de::Error>(self, v: u64) -> Result<f64, E> {
        Ok(v as f64)
    }

    fn visit_str<E: de::Error>(self, v: &str) -> Result<f64, E> {
        parse_quantity(v).and_then(|q| q.expect(self.0, v)).map_err(E::custom)
    }
}

/// A vector of given dimensions: `"(40 0 0) m/s"` or `[40, 0, 0]` (SI).
fn vector<'de, D: Deserializer<'de>>(d: D, want: Dims) -> Result<[f64; 3], D::Error> {
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum Raw {
        Text(String),
        Numbers([f64; 3]),
    }
    match Raw::deserialize(d).map_err(|_| {
        de::Error::custom(format!("expected {want} as a vector, like \"(1 0 0) {}\" or [1, 0, 0]", want.si_unit()))
    })? {
        Raw::Numbers(v) => Ok(v),
        Raw::Text(t) => {
            let (v, dims) = parse_vector(&t).map_err(de::Error::custom)?;
            match dims {
                Some(found) if found != want => {
                    Err(de::Error::custom(format!("`{t}` is {found}, but {want} is needed")))
                }
                _ => Ok(v),
            }
        }
    }
}

/// A point, in metres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point(pub [f64; 3]);

impl<'de> Deserialize<'de> for Point {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        vector(d, Dims::LENGTH).map(Point)
    }
}

/// A velocity vector, in m/s.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VelocityVector(pub [f64; 3]);

impl<'de> Deserialize<'de> for VelocityVector {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        vector(d, Dims::VELOCITY).map(VelocityVector)
    }
}

/// The whole case.
#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Case {
    #[serde(default)]
    pub geometry: Geometry,
    #[serde(default)]
    pub domain: Domain,
    #[serde(default)]
    pub mesh: Mesh,
    #[serde(default)]
    pub physics: Physics,
    /// Boundary conditions by patch name or pattern, in file order.
    #[serde(default, rename = "boundary")]
    pub boundaries: IndexMap<String, Boundary>,
    #[serde(default)]
    pub run: Run,
    /// Force reports by name: drag, lift and moment on groups of patches.
    #[serde(default)]
    pub forces: IndexMap<String, Forces>,
    #[serde(default)]
    pub openfoam: OpenFoam,
}

#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Geometry {
    /// STL files. Every solid in a file is a part, and every part a patch.
    #[serde(default)]
    pub files: Vec<GeometryFile>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct GeometryFile {
    pub path: PathBuf,
    /// Factor from the file's units to metres.
    pub scale: f64,
}

impl<'de> Deserialize<'de> for GeometryFile {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        #[serde(untagged)]
        enum Raw {
            Path(PathBuf),
            Table {
                path: PathBuf,
                #[serde(default)]
                units: Option<String>,
            },
        }
        let raw = Raw::deserialize(d).map_err(|_| {
            de::Error::custom("expected a path, or a table like { path = \"body.stl\", units = \"mm\" }")
        })?;
        match raw {
            Raw::Path(path) => Ok(GeometryFile { path, scale: 1.0 }),
            Raw::Table { path, units: None } => Ok(GeometryFile { path, scale: 1.0 }),
            Raw::Table { path, units: Some(u) } => {
                let text = format!("1 {u}");
                let scale = parse_quantity(&text)
                    .and_then(|q| q.expect(Dims::LENGTH, &u))
                    .map_err(|e| de::Error::custom(format!("units of {}: {e}", path.display())))?;
                Ok(GeometryFile { path, scale })
            }
        }
    }
}

/// Where the fluid is.
#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Domain {
    /// Flow round the geometry, in a box. Without it the flow is inside
    /// the geometry, which must be closed.
    pub around: Option<Around>,
    /// A point in the fluid; found automatically when left out.
    pub fluid_point: Option<Point>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Around {
    /// A cube this many times the size of the geometry, round its centre.
    Factor(f64),
    /// A box with these corners.
    Box { min: Point, max: Point },
}

impl<'de> Deserialize<'de> for Around {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Raw {
            factor: Option<f64>,
            min: Option<Point>,
            max: Option<Point>,
        }
        let raw = Raw::deserialize(d)?;
        match (raw.factor, raw.min, raw.max) {
            (Some(f), None, None) if f > 1.0 => Ok(Around::Factor(f)),
            (Some(f), None, None) => {
                Err(de::Error::custom(format!("the box must be bigger than the geometry, factor {f} is not")))
            }
            (None, Some(min), Some(max)) => Ok(Around::Box { min, max }),
            _ => Err(de::Error::custom("give either `factor` or both `min` and `max`")),
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Mesher {
    #[default]
    Snappy,
    Hexcore,
}

#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Mesh {
    #[serde(default)]
    pub mesher: Mesher,
    /// Height of the first layer. Default: what makes the top layer half
    /// the cell at the wall (docs/CASE.md, "How the sizes follow").
    pub first_layer_height: Option<Length>,
    /// Number of prism layers.
    pub layers: Option<u32>,
    /// Height ratio between neighbouring layers.
    pub layer_growth: Option<f64>,
    /// Parts or patterns with layers. Default: [`Case::has_layers`].
    pub layers_on: Option<Vec<String>>,
    /// The largest cell.
    pub max_cell_size: Option<Length>,
    /// Octree levels by which walls without layers (a tunnel floor and
    /// sides) are coarser than walls with layers: 3 makes their cells eight
    /// times larger. Default: none for flow inside the geometry; for flow
    /// round it, as coarse as the box allows.
    pub bare_coarsening: Option<u32>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum TimeMode {
    #[default]
    Steady,
    Transient,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize)]
pub enum Turbulence {
    #[serde(rename = "laminar")]
    Laminar,
    #[default]
    #[serde(rename = "kOmegaSST")]
    KOmegaSst,
    #[serde(rename = "kEpsilon")]
    KEpsilon,
}

/// How the set-up treats a wall: with wall functions, or resolving the
/// boundary layer. Decides the wall boundary conditions, and (unless the
/// case says otherwise) the layer stack: few thick layers that reach into
/// the log region, or many thin ones through the viscous sublayer.
/// `first_layer_height` stays size-driven either way; a refinement sizes
/// it for the treatment's y+ from the first solution's wall shear.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum WallTreatment {
    /// Wall functions; keeps the wall inside the valid log-law band (y+ ~ 30–300),
    /// biased toward the upper end for lean cell counts.
    #[default]
    WallFunctions,
    /// Resolve the boundary layer; y+ ~ 1 at the first layer.
    #[serde(rename = "wall-resolved")]
    WallResolved,
}

impl WallTreatment {
    /// Fallback/initial target y+ for this wall treatment. During refinement,
    /// wall functions automatically target the upper valid `[30, 300]` band
    /// from the previous run's wall shear and δ99.
    pub fn yplus(self) -> f64 {
        match self {
            WallTreatment::WallFunctions => 100.0,
            WallTreatment::WallResolved => 1.0,
        }
    }

    /// Lean prism stack for the first, unrefined mesh: enough to get a clean
    /// initial solution quickly before refinement dials in the full stack.
    pub fn initial_layers() -> (u32, f64) {
        (3, 1.2)
    }

    /// The fallback layer stack (count, growth) for this wall treatment;
    /// refinement calculates the exact layer count from the solution's wall
    /// shear and boundary-layer thickness. What the case says wins.
    pub fn layer_defaults(self) -> (u32, f64) {
        match self {
            WallTreatment::WallFunctions => (3, 1.2),
            WallTreatment::WallResolved => (25, 1.15),
        }
    }
}

#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Physics {
    #[serde(default)]
    pub time: TimeMode,
    #[serde(default)]
    pub turbulence: Turbulence,
    /// How a wall is treated; also the layer defaults (see [`WallTreatment`]).
    #[serde(default)]
    pub wall_treatment: WallTreatment,
    #[serde(default)]
    pub fluid: Fluid,
}

/// A Newtonian fluid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fluid {
    /// In kg/m^3.
    pub density: f64,
    /// Dynamic, in Pa s.
    pub viscosity: f64,
}

impl Fluid {
    /// Air at 20 °C and 1 atm.
    pub const AIR: Fluid = Fluid { density: 1.204, viscosity: 1.813e-5 };
    /// Water at 20 °C.
    pub const WATER: Fluid = Fluid { density: 998.2, viscosity: 1.002e-3 };

    /// In m^2/s.
    pub fn kinematic_viscosity(&self) -> f64 {
        self.viscosity / self.density
    }
}

impl Default for Fluid {
    fn default() -> Fluid {
        Fluid::AIR
    }
}

impl<'de> Deserialize<'de> for Fluid {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        #[serde(untagged)]
        enum Raw {
            Name(String),
            Table(Props),
        }
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Props {
            density: Density,
            viscosity: Viscosity,
        }
        match Raw::deserialize(d).map_err(|_| {
            de::Error::custom(
                "expected \"air\", \"water\" or a table like { density = \"1.2 kg/m3\", viscosity = \"1.8e-5 Pa s\" }",
            )
        })? {
            Raw::Name(n) if n == "air" => Ok(Fluid::AIR),
            Raw::Name(n) if n == "water" => Ok(Fluid::WATER),
            Raw::Name(n) => Err(de::Error::custom(format!(
                "unknown fluid `{n}`; known are air and water, or give density and viscosity"
            ))),
            Raw::Table(p) => Ok(Fluid { density: p.density.0, viscosity: p.viscosity.0 }),
        }
    }
}

/// How fast fluid comes in.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Inflow {
    /// Speed normal to the patch, into the domain, in m/s.
    Speed(f64),
    /// A velocity vector, in m/s.
    Velocity([f64; 3]),
    /// In m^3/s.
    VolumeFlow(f64),
    /// In kg/s.
    MassFlow(f64),
}

/// Turbulence of incoming fluid.
#[derive(Clone, Copy, Debug, Default, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InletTurbulence {
    pub intensity: Option<Fraction>,
    pub length_scale: Option<Length>,
}

/// A boundary condition, in physical terms; the OpenFOAM conditions for
/// each field follow from it and the physics.
#[derive(Clone, Debug, PartialEq)]
pub enum Boundary {
    /// No-slip wall.
    Wall,
    /// A wall the fluid slides along (tunnel sides).
    Slip,
    Symmetry,
    VelocityInlet {
        inflow: Inflow,
        turbulence: InletTurbulence,
    },
    /// Fixed static pressure where fluid leaves; gauge, in Pa.
    PressureOutlet {
        pressure: f64,
    },
    /// Far field: fluid comes in or goes out depending on the direction of
    /// the free stream.
    Freestream {
        velocity: [f64; 3],
        pressure: f64,
    },
}

const BOUNDARY_TYPES: &str = "wall, slip, symmetry, velocity-inlet, pressure-outlet, freestream";

impl<'de> Deserialize<'de> for Boundary {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        // Every key any type takes; which ones fit the type is checked below,
        // so that a misplaced key gets a message naming the type.
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields, rename_all = "snake_case")]
        struct Raw {
            #[serde(rename = "type")]
            kind: String,
            velocity: Option<toml::Value>,
            flow_rate: Option<String>,
            turbulence: Option<InletTurbulence>,
            pressure: Option<Pressure>,
        }
        let raw = Raw::deserialize(d)?;
        let given: Vec<&str> = [
            ("velocity", raw.velocity.is_some()),
            ("flow_rate", raw.flow_rate.is_some()),
            ("turbulence", raw.turbulence.is_some()),
            ("pressure", raw.pressure.is_some()),
        ]
        .iter()
        .filter(|(_, g)| *g)
        .map(|(k, _)| *k)
        .collect();
        let only = |allowed: &[&str]| -> Result<(), D::Error> {
            match given.iter().find(|k| !allowed.contains(k)) {
                Some(k) => Err(de::Error::custom(format!(
                    "a {} boundary takes no `{k}`{}",
                    raw.kind,
                    if allowed.is_empty() { String::new() } else { format!(" (it takes {})", allowed.join(", ")) }
                ))),
                None => Ok(()),
            }
        };
        let speed_or_vector = |v: toml::Value| -> Result<Inflow, D::Error> {
            match v {
                toml::Value::String(s) if s.trim_start().starts_with('(') => {
                    VelocityVector::deserialize(toml::Value::String(s))
                        .map(|v| Inflow::Velocity(v.0))
                        .map_err(de::Error::custom)
                }
                toml::Value::Array(a) => VelocityVector::deserialize(toml::Value::Array(a))
                    .map(|v| Inflow::Velocity(v.0))
                    .map_err(de::Error::custom),
                other => other
                    .deserialize_any(ScalarVisitor(Dims::VELOCITY))
                    .map(Inflow::Speed)
                    .map_err(|e: toml::de::Error| de::Error::custom(e.message())),
            }
        };
        match raw.kind.as_str() {
            "wall" => only(&[]).map(|()| Boundary::Wall),
            "slip" => only(&[]).map(|()| Boundary::Slip),
            "symmetry" => only(&[]).map(|()| Boundary::Symmetry),
            "pressure-outlet" => {
                only(&["pressure"])?;
                Ok(Boundary::PressureOutlet { pressure: raw.pressure.map_or(0.0, |p| p.0) })
            }
            "velocity-inlet" => {
                only(&["velocity", "flow_rate", "turbulence"])?;
                let inflow = match (raw.velocity, raw.flow_rate) {
                    (Some(v), None) => speed_or_vector(v)?,
                    (None, Some(f)) => {
                        let q = parse_quantity(&f).map_err(de::Error::custom)?;
                        match q.dims {
                            Some(Dims::VOLUME_FLOW) => Inflow::VolumeFlow(q.value),
                            Some(Dims::MASS_FLOW) => Inflow::MassFlow(q.value),
                            _ => {
                                return Err(de::Error::custom(format!(
                                    "`{f}` is not a flow rate; give a volume flow (\"2 l/s\", \"1 m3/h\") or a mass flow (\"0.5 kg/s\")"
                                )));
                            }
                        }
                    }
                    _ => return Err(de::Error::custom("a velocity-inlet needs either `velocity` or `flow_rate`")),
                };
                Ok(Boundary::VelocityInlet { inflow, turbulence: raw.turbulence.unwrap_or_default() })
            }
            "freestream" => {
                only(&["velocity", "pressure"])?;
                let Some(v) = raw.velocity else {
                    return Err(de::Error::custom("a freestream boundary needs `velocity`, as a vector"));
                };
                let velocity = VelocityVector::deserialize(v).map_err(de::Error::custom)?.0;
                Ok(Boundary::Freestream { velocity, pressure: raw.pressure.map_or(0.0, |p| p.0) })
            }
            other => Err(de::Error::custom(format!("unknown boundary type `{other}`; the types are {BOUNDARY_TYPES}"))),
        }
    }
}

/// A direction; normalised when read.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Direction(pub [f64; 3]);

impl<'de> Deserialize<'de> for Direction {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let v = vector(d, Dims::NONE)?;
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if n == 0.0 || !n.is_finite() {
            return Err(de::Error::custom("a direction cannot be zero"));
        }
        Ok(Direction(v.map(|x| x / n)))
    }
}

/// Forces and their coefficients on a group of patches. What is not given
/// is derived: the drag direction from the free stream or the inlet
/// velocity, lift upwards (z) across it, the reference area as the
/// frontal area of the patches' geometry, the reference length as its
/// extent along the flow, the centre of moments as the middle of it.
#[derive(Clone, Debug, PartialEq, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Forces {
    /// Patch names or patterns.
    pub patches: Vec<String>,
    pub reference_area: Option<Area>,
    pub reference_length: Option<Length>,
    pub centre: Option<Point>,
    pub drag_direction: Option<Direction>,
    pub lift_direction: Option<Direction>,
}

#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Run {
    /// Steady: how many iterations at most.
    pub iterations: Option<u32>,
    /// Transient: how much time to simulate.
    pub end_time: Option<Duration>,
    /// Transient: a fixed time step. Without it the step adapts to
    /// `max_courant`.
    pub time_step: Option<Duration>,
    pub max_courant: Option<f64>,
    /// How many processes to run on. Default: chosen from the machine.
    pub processes: Option<u32>,
}

/// What experts changed in the generated OpenFOAM files, and files they
/// took over.
#[derive(Clone, Debug, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OpenFoam {
    /// Per file (`"system/fvSolution"`), per entry path
    /// (`"relaxationFactors/equations/U"`): the value to write instead of
    /// the generated one, or that the entry is removed.
    #[serde(default)]
    pub overrides: IndexMap<String, IndexMap<String, Override>>,
    /// Files not written as generated.
    #[serde(default)]
    pub files: IndexMap<String, FileMode>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Override {
    /// The entry gets this value, in OpenFOAM syntax.
    Set(String),
    /// The entry is removed.
    Remove,
}

impl<'de> Deserialize<'de> for Override {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        #[serde(untagged)]
        enum Raw {
            Set(String),
            Table { remove: bool },
        }
        match Raw::deserialize(d)
            .map_err(|_| de::Error::custom("expected a value in OpenFOAM syntax as a string, or { remove = true }"))?
        {
            Raw::Set(s) => Ok(Override::Set(s)),
            Raw::Table { remove: true } => Ok(Override::Remove),
            Raw::Table { remove: false } => {
                Err(de::Error::custom("`remove = false` means nothing; leave the line out"))
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum FileMode {
    /// Handed over: written once, then never touched again.
    Manual,
    /// Never written.
    Removed,
}

impl Case {
    /// The boundary condition for a patch: the entry named exactly like it,
    /// or else the first pattern (`*`, `?`) that matches it, in file order.
    pub fn boundary_for(&self, patch: &str) -> Option<(&str, &Boundary)> {
        if let Some((k, b)) = self.boundaries.get_key_value(patch) {
            return Some((k, b));
        }
        self.boundaries.iter().find(|(k, _)| is_pattern(k) && glob(k, patch)).map(|(k, b)| (k.as_str(), b))
    }

    /// Does `part` get prism layers? The parts `layers_on` names, or by
    /// default those with a wall condition; every part while no part has
    /// a condition yet.
    pub fn has_layers(&self, part: &str) -> bool {
        match &self.mesh.layers_on {
            Some(patterns) => patterns.iter().any(|p| glob(p, part)),
            None if self.boundaries.is_empty() => true,
            None => matches!(self.boundary_for(part), Some((_, Boundary::Wall))),
        }
    }

    /// Problems no single value shows: combinations that do not fit.
    pub fn problems(&self) -> Vec<String> {
        let mut out = Vec::new();
        if self.geometry.files.is_empty() {
            out.push("no geometry: add files to [geometry]".to_owned());
        }
        match self.physics.time {
            TimeMode::Steady if self.run.end_time.is_some() || self.run.time_step.is_some() => {
                out.push("a steady case takes `iterations`, not `end_time` or `time_step`".to_owned());
            }
            TimeMode::Transient if self.run.end_time.is_none() => {
                out.push("a transient case needs `end_time` in [run]".to_owned());
            }
            TimeMode::Transient if self.run.iterations.is_some() => {
                out.push("a transient case takes `end_time`, not `iterations`".to_owned());
            }
            _ => {}
        }
        for (name, f) in &self.forces {
            if f.patches.is_empty() {
                out.push(format!("[forces.{name}] names no patches"));
            }
        }
        if let Some(Around::Box { min, max }) = &self.domain.around
            && (0..3).any(|i| min.0[i] >= max.0[i])
        {
            out.push("the box's `min` corner must be below its `max` corner in x, y and z".to_owned());
        }
        out
    }
}

pub fn is_pattern(key: &str) -> bool {
    key.contains(['*', '?'])
}

/// Does `pattern` match `text`? `*` matches any run of characters, `?` any one.
pub fn glob(pattern: &str, text: &str) -> bool {
    let (p, t): (Vec<char>, Vec<char>) = (pattern.chars().collect(), text.chars().collect());
    // Classic backtracking over the last `*`.
    let (mut i, mut j, mut star, mut mark) = (0, 0, None, 0);
    while j < t.len() {
        if i < p.len() && (p[i] == '?' || p[i] == t[j]) {
            i += 1;
            j += 1;
        } else if i < p.len() && p[i] == '*' {
            star = Some(i);
            mark = j;
            i += 1;
        } else if let Some(s) = star {
            i = s + 1;
            mark += 1;
            j = mark;
        } else {
            return false;
        }
    }
    p[i..].iter().all(|&c| c == '*')
}
