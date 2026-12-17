//! The OpenFOAM set-up of a case: fields, physics and numerics.
//!
//! One template so far: incompressible flow in one region, steady
//! (`simpleFoam`) or transient (`pimpleFoam`), laminar or RANS (k-omega
//! SST, k-epsilon) with wall functions. The steady numerics are those the
//! mesher was validated with on OpenFOAM v2606 (the sphere at Re = 100 and
//! the Ahmed body). The transient ones are standard but not validated yet.
//!
//! Pressure is kinematic (p / rho), as the incompressible solvers want it.
//! Turbulence at inlets and in the far field comes from an intensity and a
//! length scale; without them in the case, flow round a body gets 1 % and
//! 1 % of the geometry's size, flow inside one 5 % and 7 % of its smallest
//! extent (about a hydraulic diameter).

use std::collections::BTreeMap;

use hexcoremesher::Aabb;
use vortek_case::{Boundary, Case, Inflow, TimeMode, Turbulence, WallTreatment};
use vortek_foam::boundary::Patch;
use vortek_foam::write::{Dict, foam_file, num, vector};

use crate::geometry::Geometry;
use crate::{EngineError, forces, message};

const CMU: f64 = 0.09;

/// Patch types the `setConstraintTypes` include gives their conditions.
const CONSTRAINT_TYPES: &[&str] =
    &["empty", "symmetry", "symmetryPlane", "wedge", "cyclic", "cyclicAMI", "cyclicACMI", "processor"];

/// The boundary condition each patch gets.
#[derive(Clone, Copy)]
enum Bc<'a> {
    Case(&'a Boundary),
    /// A patch without faces (the mesher's own `domain` patch in internal
    /// flow).
    Empty,
}

/// Values the fields start from and inlets use.
struct Reference {
    /// Initial velocity.
    u0: [f64; 3],
    k: f64,
    omega: f64,
    epsilon: f64,
    intensity: f64,
    length: f64,
    speed: f64,
    /// The direction of the flow, where the case gives it as a vector.
    flow: Option<[f64; 3]>,
}

fn reference(case: &Case, bounds: &Aabb) -> Reference {
    let boundaries: Vec<&Boundary> = case.boundaries.values().collect();
    let freestream = boundaries.iter().find_map(|b| match b {
        Boundary::Freestream { velocity, .. } => Some(*velocity),
        _ => None,
    });
    let inlets: Vec<(&Inflow, &vortek_case::InletTurbulence)> = boundaries
        .iter()
        .filter_map(|b| match b {
            Boundary::VelocityInlet { inflow, turbulence } => Some((inflow, turbulence)),
            _ => None,
        })
        .collect();
    let norm = |v: [f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let speed = freestream.map(norm).unwrap_or_else(|| {
        inlets
            .iter()
            .filter_map(|(i, _)| match i {
                Inflow::Speed(s) => Some(s.abs()),
                Inflow::Velocity(v) => Some(norm(*v)),
                _ => None,
            })
            .fold(0.0, f64::max)
    });
    let speed = if speed > 0.0 { speed } else { 1.0 };
    let u0 = match (freestream, inlets.as_slice()) {
        (Some(v), _) => v,
        (None, [(Inflow::Velocity(v), _)]) => *v,
        _ => [0.0; 3],
    };
    let external = case.domain.around.is_some() || freestream.is_some();
    let extents = [0, 1, 2].map(|i| bounds.max[i] - bounds.min[i]);
    let (mut intensity, mut length) = if external {
        (0.01, 0.01 * bounds.size())
    } else {
        (0.05, 0.07 * extents.iter().copied().fold(f64::INFINITY, f64::min))
    };
    if let Some(t) = inlets.first().map(|(_, t)| t) {
        intensity = t.intensity.map_or(intensity, |f| f.0);
        length = t.length_scale.map_or(length, |l| l.0);
    }
    let k = 1.5 * (speed * intensity).powi(2);
    Reference {
        u0,
        k,
        omega: k.sqrt() / (CMU.powf(0.25) * length),
        epsilon: CMU.powf(0.75) * k.powf(1.5) / length,
        intensity,
        length,
        speed,
        flow: freestream.or_else(|| {
            inlets.iter().find_map(|(i, _)| match i {
                Inflow::Velocity(v) => Some(*v),
                _ => None,
            })
        }),
    }
}

/// The case's turbulence fields beyond `nut`.
fn turbulence_fields(t: Turbulence) -> &'static [&'static str] {
    match t {
        Turbulence::Laminar => &[],
        Turbulence::KOmegaSst => &["k", "omega"],
        Turbulence::KEpsilon => &["k", "epsilon"],
    }
}

/// Every file of the set-up, by path in the case folder.
pub fn files(
    case: &Case,
    patches: &[Patch],
    geometry: &Geometry,
    cells: Option<usize>,
) -> Result<BTreeMap<String, String>, EngineError> {
    let bounds = &geometry.surface.bbox().ok_or_else(|| message("the geometry has no triangles"))?;
    let bcs = boundary_conditions(case, patches)?;
    let r = reference(case, bounds);
    let reports = forces::references(case, patches, geometry, r.flow, r.speed)?;
    let rho = case.physics.fluid.density;
    let turbulent = case.physics.turbulence != Turbulence::Laminar;
    // Resolving the boundary layer: no wall functions on nut, and low-Re
    // ones on k; omega's wall function copes with either, and needs no
    // y+ of its own.
    let resolved = case.physics.wall_treatment == WallTreatment::WallResolved;
    let turb = turbulence_fields(case.physics.turbulence);
    let mut out = BTreeMap::new();

    // Fields.
    let field =
        |name: &str, class: &str, dims: &str, internal: String, comment: Option<String>, bc: &dyn Fn(Bc) -> Dict| {
            let mut body = Dict::new();
            if let Some(c) = comment {
                body.line(c);
            }
            body.set("dimensions", dims).set("internalField", format!("uniform {internal}"));
            let bf = body.dict("boundaryField");
            bf.line("#includeEtc \"caseDicts/setConstraintTypes\"");
            for (patch, b) in &bcs {
                if let Some(b) = b {
                    *bf.dict(patch.name.as_str()) = bc(*b);
                }
            }
            foam_file(class, "0", name, &body)
        };
    let entry = |pairs: &[(&str, String)]| {
        let mut d = Dict::new();
        for (k, v) in pairs {
            d.set(*k, v.clone());
        }
        d
    };
    let t = |s: &str| ("type", s.to_owned());
    let uniform = |x: f64| format!("uniform {}", num(x));
    let u0 = format!("uniform {}", vector(r.u0));

    out.insert(
        "0/U".into(),
        field("U", "volVectorField", "[0 1 -1 0 0 0 0]", vector(r.u0), None, &|b| match b {
            Bc::Case(Boundary::Wall) => entry(&[t("noSlip")]),
            Bc::Case(Boundary::Slip) => entry(&[t("slip")]),
            Bc::Case(Boundary::Symmetry) => entry(&[t("symmetry")]),
            Bc::Case(Boundary::VelocityInlet { inflow, .. }) => match inflow {
                // The patch normal points out of the domain.
                Inflow::Speed(s) => entry(&[t("surfaceNormalFixedValue"), ("refValue", uniform(-s))]),
                Inflow::Velocity(v) => entry(&[t("fixedValue"), ("value", format!("uniform {}", vector(*v)))]),
                Inflow::VolumeFlow(q) => entry(&[
                    t("flowRateInletVelocity"),
                    ("volumetricFlowRate", num(*q)),
                    ("value", "uniform (0 0 0)".into()),
                ]),
                Inflow::MassFlow(m) => entry(&[
                    t("flowRateInletVelocity"),
                    ("massFlowRate", num(*m)),
                    ("rhoInlet", num(rho)),
                    ("value", "uniform (0 0 0)".into()),
                ]),
            },
            Bc::Case(Boundary::PressureOutlet { .. }) => {
                entry(&[t("inletOutlet"), ("inletValue", "uniform (0 0 0)".into()), ("value", u0.clone())])
            }
            Bc::Case(Boundary::Freestream { velocity, .. }) => {
                entry(&[t("freestreamVelocity"), ("freestreamValue", format!("uniform {}", vector(*velocity)))])
            }
            Bc::Empty => entry(&[t("zeroGradient")]),
        }),
    );
    out.insert(
        "0/p".into(),
        field(
            "p",
            "volScalarField",
            "[0 2 -2 0 0 0 0]",
            "0".into(),
            Some("// Kinematic pressure, p / rho.".into()),
            &|b| match b {
                Bc::Case(Boundary::Symmetry) => entry(&[t("symmetry")]),
                Bc::Case(Boundary::PressureOutlet { pressure }) => {
                    entry(&[t("fixedValue"), ("value", uniform(pressure / rho))])
                }
                Bc::Case(Boundary::Freestream { pressure, .. }) => {
                    entry(&[t("freestreamPressure"), ("freestreamValue", uniform(pressure / rho))])
                }
                _ => entry(&[t("zeroGradient")]),
            },
        ),
    );
    if turbulent {
        let nut_wall = if resolved { "nutLowReWallFunction" } else { "nutkWallFunction" };
        out.insert(
            "0/nut".into(),
            field("nut", "volScalarField", "[0 2 -1 0 0 0 0]", "0".into(), None, &|b| match b {
                Bc::Case(Boundary::Wall) => entry(&[t(nut_wall), ("value", "uniform 0".into())]),
                Bc::Case(Boundary::Symmetry) => entry(&[t("symmetry")]),
                _ => entry(&[t("calculated"), ("value", "uniform 0".into())]),
            }),
        );
    }
    let note = format!(
        "// Turbulence at inlets and in the far field: intensity {} %, length scale {} m, at {} m/s.",
        num(100.0 * r.intensity),
        num(r.length),
        num(r.speed)
    );
    for &name in turb {
        let (dims, value, wall, inlet) = match name {
            "k" => (
                "[0 2 -2 0 0 0 0]",
                r.k,
                if resolved { "kLowReWallFunction" } else { "kqRWallFunction" },
                ("turbulentIntensityKineticEnergyInlet", "intensity", r.intensity),
            ),
            "omega" => (
                "[0 0 -1 0 0 0 0]",
                r.omega,
                "omegaWallFunction",
                ("turbulentMixingLengthFrequencyInlet", "mixingLength", r.length),
            ),
            _ => (
                "[0 2 -3 0 0 0 0]",
                r.epsilon,
                "epsilonWallFunction",
                ("turbulentMixingLengthDissipationRateInlet", "mixingLength", r.length),
            ),
        };
        let v = uniform(value);
        out.insert(
            format!("0/{name}"),
            field(name, "volScalarField", dims, num(value), Some(note.clone()), &|b| match b {
                Bc::Case(Boundary::Wall) => entry(&[t(wall), ("value", v.clone())]),
                Bc::Case(Boundary::Slip) => entry(&[t("slip")]),
                Bc::Case(Boundary::Symmetry) => entry(&[t("symmetry")]),
                Bc::Case(Boundary::VelocityInlet { turbulence, .. }) => {
                    let x = match inlet.1 {
                        "intensity" => turbulence.intensity.map_or(inlet.2, |f| f.0),
                        _ => turbulence.length_scale.map_or(inlet.2, |l| l.0),
                    };
                    entry(&[t(inlet.0), (inlet.1, num(x)), ("value", v.clone())])
                }
                Bc::Case(Boundary::PressureOutlet { .. } | Boundary::Freestream { .. }) => {
                    entry(&[t("inletOutlet"), ("inletValue", v.clone()), ("value", v.clone())])
                }
                Bc::Empty => entry(&[t("zeroGradient")]),
            }),
        );
    }

    // Physical properties.
    let mut transport = Dict::new();
    transport.set("transportModel", "Newtonian").set("nu", num(case.physics.fluid.kinematic_viscosity()));
    out.insert(
        "constant/transportProperties".into(),
        foam_file("dictionary", "constant", "transportProperties", &transport),
    );
    let mut model = Dict::new();
    match case.physics.turbulence {
        Turbulence::Laminar => {
            model.set("simulationType", "laminar");
        }
        t => {
            model.set("simulationType", "RAS");
            model
                .dict("RAS")
                .set("RASModel", if t == Turbulence::KOmegaSst { "kOmegaSST" } else { "kEpsilon" })
                .set("turbulence", "on")
                .set("printCoeffs", "on");
        }
    }
    out.insert(
        "constant/turbulenceProperties".into(),
        foam_file("dictionary", "constant", "turbulenceProperties", &model),
    );

    // Numerics and control.
    let steady = case.physics.time == TimeMode::Steady;
    let solved: Vec<&str> = std::iter::once("U").chain(turb.iter().copied()).collect();
    let group = |names: &[&str], suffix: &str| match names {
        [one] => format!("{one}{suffix}"),
        many => format!("\"({}){suffix}\"", many.join("|")),
    };
    out.insert("system/fvSchemes".into(), foam_file("dictionary", "system", "fvSchemes", &schemes(steady, turb)));
    out.insert(
        "system/fvSolution".into(),
        foam_file("dictionary", "system", "fvSolution", &solution(steady, &solved, turb, &group)),
    );
    out.insert(
        "system/controlDict".into(),
        foam_file(
            "dictionary",
            "system",
            "controlDict",
            &control(case, steady, &solved, &bcs, bounds, r.speed, &reports),
        ),
    );
    let n = processes(case, cells);
    let mut decompose = Dict::new();
    decompose.set("numberOfSubdomains", n.to_string()).set("method", "scotch");
    out.insert("system/decomposeParDict".into(), foam_file("dictionary", "system", "decomposeParDict", &decompose));
    let (pre, all) = run_scripts(n, steady);
    out.insert("Allrun.pre".into(), pre);
    out.insert("Allrun".into(), all);
    Ok(out)
}

/// How many processes to run on: as the case says, or half the logical
/// cores (the physical ones on most machines).
/// Cells per process when Vortek chooses: OpenFOAM's rule of thumb on
/// CPUs is 50,000 to 100,000; much fewer and the processes mostly talk to
/// each other.
pub const CELLS_PER_PROCESS: usize = 50_000;

/// How many processes to run on: as many as `[run] processes` says, else
/// one per `CELLS_PER_PROCESS` cells of the mesh (`cells`, if known), at
/// most the machine's physical cores (more hardware threads do not help a
/// solver whose speed is set by memory).
pub fn processes(case: &Case, cells: Option<usize>) -> usize {
    if let Some(n) = case.run.processes {
        return n.max(1) as usize;
    }
    let cores = physical_cores();
    match cells {
        Some(c) => (c / CELLS_PER_PROCESS).clamp(1, cores),
        None => cores,
    }
}

/// The machine's physical cores: distinct (package, core) pairs in
/// /proc/cpuinfo on Linux, else the hardware threads.
pub fn physical_cores() -> usize {
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let Ok(info) = std::fs::read_to_string("/proc/cpuinfo") else { return threads };
    let (mut package, mut cores) = (String::new(), std::collections::BTreeSet::new());
    for line in info.lines() {
        let Some((key, value)) = line.split_once(':') else { continue };
        match key.trim() {
            "physical id" => package = value.trim().to_owned(),
            "core id" => {
                cores.insert((package.clone(), value.trim().to_owned()));
            }
            _ => {}
        }
    }
    if cores.is_empty() { threads } else { cores.len().min(threads) }
}

/// `text` as shell comment lines of at most 78 characters.
fn comment(text: &str) -> String {
    let mut out = String::new();
    let mut line = String::from("#");
    for word in text.split_whitespace() {
        if line.len() + 1 + word.len() > 78 {
            out += &line;
            out += "\n";
            line = String::from("#");
        }
        line.push(' ');
        line += word;
    }
    out += &line;
    out += "\n";
    out
}

/// The run scripts, in OpenFOAM's own style (its RunFunctions): `Allrun.pre`
/// gets the case ready, `Allrun` runs it. With more than one process the
/// mesh is decomposed in parallel (redistributePar) and the results stay
/// decomposed.
fn run_scripts(processes: usize, steady: bool) -> (String, String) {
    let head = "#!/bin/sh\n\
cd \"${0%/*}\" || exit                                # Run from this directory\n\
. ${WM_PROJECT_DIR:?}/bin/tools/RunFunctions        # Tutorial run functions\n\
#------------------------------------------------------------------------------\n\
# Written by Vortek; files changed by hand are kept as they are.\n";
    let parallel = processes > 1;
    let run = if parallel { "runParallel" } else { "runApplication" };
    let mut pre = String::from(head);
    let mut what = if parallel {
        format!(
            "Gets the case ready to run on {processes} processes: the mesh and its times decomposed, in parallel; the cells renumbered"
        )
    } else {
        "Gets the case ready to run: the cells renumbered".to_owned()
    };
    what += " so that neighbours lie close together in memory (the solver runs faster)";
    if steady {
        what += "; and the flow started from a potential flow, unless there is a saved time to go on from or -mapped (vortek refine maps the old solution onto the new mesh)";
    }
    what += ".";
    pre += "#\n";
    pre += &comment(&what);
    pre += "\n";
    if steady {
        pre += "if [ -n \"$(foamListTimes -noZero -latestTime 2>/dev/null)\" ]\nthen\n    saved=yes\nfi\n\n";
    }
    if parallel {
        pre += "echo \"vortek: step decompose\"\n";
        pre += "runParallel -s decompose -o \\\n    redistributePar -decompose -overwrite -withZero || exit 1\n\n";
    }
    pre += "echo \"vortek: step renumber\"\n";
    pre += &format!("{run} -o renumberMesh -overwrite -latestTime || exit 1\n");
    if steady {
        pre += "\nif [ \"$1\" != \"-mapped\" ] && [ -z \"$saved\" ]\nthen\n    echo \"vortek: step potential\"\n";
        pre += &format!(
            "    {run} -o potentialFoam -writephi || \\\n        echo \"potentialFoam failed: starting from the set-up's fields\"\nfi\n"
        );
    }
    pre += "\n#------------------------------------------------------------------------------\n";

    let mut all = String::from(head);
    let mut what = format!(
        "Runs the case{}, getting it ready first (Allrun.pre) unless that is done. An interrupted run goes on from its latest saved time.",
        if parallel { format!(" on {processes} processes") } else { String::new() }
    );
    all += "#\n";
    all += &comment(&what);
    if parallel {
        what = "The results stay in the processor folders: ParaView reads them as they are (case.foam, Case Type: Decomposed Case), and".to_owned();
        all += "#\n";
        all += &comment(&what);
        all += "#     runParallel -s reconstruct redistributePar -reconstruct -latestTime\n# puts them together if needed.\n";
    }
    all += "\n";
    let ready = if parallel { "[ -d processor0 ] && [ -f log.renumberMesh ]" } else { "[ -f log.renumberMesh ]" };
    all += &format!("if ! {{ {ready}; }}\nthen\n    ./Allrun.pre || exit 1\nfi\n\n");
    let times =
        if parallel { "foamListTimes -processor -noZero -latestTime" } else { "foamListTimes -noZero -latestTime" };
    all += &format!(
        "# Going on from a saved time: the solver's log goes on as well.\nif [ -n \"$({times} 2>/dev/null)\" ]\nthen\n    log=-append\nelse\n    log=-overwrite\nfi\n\n"
    );
    all += "echo \"vortek: step solve\"\n";
    all += "application=$(getApplication) || exit 1\n";
    all += &format!("{run} $log $application || exit 1\n");
    all += "\n#------------------------------------------------------------------------------\n";
    (pre, all)
}

fn boundary_conditions<'a>(
    case: &'a Case,
    patches: &'a [Patch],
) -> Result<Vec<(&'a Patch, Option<Bc<'a>>)>, EngineError> {
    let mut out = Vec::new();
    let mut missing = Vec::new();
    let mut wrong = Vec::new();
    for p in patches {
        let constraint = CONSTRAINT_TYPES.contains(&p.kind.as_str());
        if p.n_faces == 0 {
            // Wall functions refuse a patch that is not of type wall, even
            // an empty one; neutral conditions fit any.
            out.push((p, if constraint { None } else { Some(Bc::Empty) }));
            continue;
        }
        let bc = match case.boundary_for(&p.name) {
            Some((_, b)) => {
                let want = match b {
                    Boundary::Wall => Some("wall"),
                    Boundary::Symmetry => Some("symmetry"),
                    _ => None,
                };
                let fits = match want {
                    Some(w) => p.kind == w,
                    None => !matches!(p.kind.as_str(), "wall" | "symmetry"),
                };
                if !fits {
                    wrong.push(format!("{} ({} in the mesh)", p.name, p.kind));
                }
                Some(Bc::Case(b))
            }
            None if constraint => None,
            None => {
                missing.push(p.name.clone());
                None
            }
        };
        out.push((p, bc));
    }
    if !missing.is_empty() {
        return Err(message(format!(
            "no boundary condition for {}; add a [boundary.<name>] table for each (or one for a pattern, like [boundary.\"box_*\"]) to case.toml",
            missing.join(", ")
        )));
    }
    if !wrong.is_empty() {
        return Err(message(format!(
            "the mesh's patch types do not fit the boundary conditions: {}; mesh again so the patches get the right types",
            wrong.join(", ")
        )));
    }
    Ok(out)
}

fn schemes(steady: bool, turb: &[&str]) -> Dict {
    let mut d = Dict::new();
    d.dict("ddtSchemes").set("default", if steady { "steadyState" } else { "Euler" });
    d.dict("gradSchemes").set("default", "cellLimited Gauss linear 1");
    let bounded = if steady { "bounded " } else { "" };
    let div = d.dict("divSchemes");
    div.set("default", "none").set("div(phi,U)", format!("{bounded}Gauss linearUpwind grad(U)"));
    for f in turb {
        div.set(format!("div(phi,{f})"), format!("{bounded}Gauss upwind"));
    }
    div.set("div((nuEff*dev2(T(grad(U)))))", "Gauss linear");
    d.dict("laplacianSchemes").set("default", "Gauss linear limited corrected 0.5");
    d.dict("interpolationSchemes").set("default", "linear");
    d.dict("snGradSchemes").set("default", "limited corrected 0.5");
    if !turb.is_empty() {
        d.dict("wallDist").set("method", "meshWave");
    }
    d
}

fn solution(steady: bool, solved: &[&str], turb: &[&str], group: &dyn Fn(&[&str], &str) -> String) -> Dict {
    let mut d = Dict::new();
    let solvers = d.dict("solvers");
    solvers
        .dict("p")
        .set("solver", "GAMG")
        .set("tolerance", num(1e-7))
        .set("relTol", num(0.05))
        .set("smoother", "GaussSeidel");
    let smooth = |d: &mut Dict, rel: f64| {
        d.set("solver", "smoothSolver")
            .set("smoother", "symGaussSeidel")
            .set("tolerance", num(1e-8))
            .set("relTol", num(rel));
    };
    smooth(solvers.dict(group(solved, "")), 0.1);
    if steady {
        // For potentialFoam, which starts the flow (Allrun.pre).
        d.dict("solvers")
            .dict("Phi")
            .set("solver", "GAMG")
            .set("smoother", "GaussSeidel")
            .set("tolerance", num(1e-6))
            .set("relTol", num(0.01));
        d.dict("potentialFlow").set("nNonOrthogonalCorrectors", "10");
        let simple = d.dict("SIMPLE");
        simple.set("nNonOrthogonalCorrectors", "1").set("consistent", "yes");
        let rc = simple.dict("residualControl");
        rc.set("p", num(1e-5)).set(group(solved, ""), num(1e-6));
        let eq = d.dict("relaxationFactors").dict("equations");
        eq.set("U", "0.9");
        if !turb.is_empty() {
            eq.set(group(turb, ""), "0.7");
        }
    } else {
        let p = d.dict("solvers").dict("pFinal");
        p.line("$p;");
        p.set("relTol", "0");
        let fin = d.dict("solvers").dict(group(solved, "Final"));
        fin.line(format!("${};", solved[0]));
        fin.set("relTol", "0");
        d.dict("PIMPLE").set("nOuterCorrectors", "1").set("nCorrectors", "2").set("nNonOrthogonalCorrectors", "1");
    }
    d
}

fn control(
    case: &Case,
    steady: bool,
    solved: &[&str],
    bcs: &[(&Patch, Option<Bc>)],
    bounds: &Aabb,
    speed: f64,
    reports: &[(String, forces::Reference)],
) -> Dict {
    let mut d = Dict::new();
    if steady {
        let n = case.run.iterations.unwrap_or(2000);
        d.set("application", "simpleFoam")
            .set("startFrom", "latestTime")
            .set("startTime", "0")
            .set("stopAt", "endTime")
            .set("endTime", n.to_string())
            .set("deltaT", "1")
            .set("writeControl", "timeStep")
            .set("writeInterval", n.clamp(1, 500).to_string())
            .set("purgeWrite", "2");
    } else {
        let end = case.run.end_time.map_or(1.0, |t| t.0);
        let (dt, adjust) = match case.run.time_step {
            Some(t) => (t.0, false),
            // A start the solver grows from: a thousandth of the geometry
            // crossed at the reference speed.
            None => (1e-3 * bounds.size() / speed, true),
        };
        d.set("application", "pimpleFoam")
            .set("startFrom", "latestTime")
            .set("startTime", "0")
            .set("stopAt", "endTime")
            .set("endTime", num(end))
            .set("deltaT", num(dt))
            .set("writeControl", if adjust { "adjustable" } else { "runTime" })
            .set("writeInterval", num(end / 20.0));
        if adjust {
            d.set("adjustTimeStep", "yes").set("maxCo", num(case.run.max_courant.unwrap_or(1.0)));
        }
    }
    d.set("writeFormat", "binary").set("timeFormat", "general").set("runTimeModifiable", "true");
    let functions = d.dict("functions");
    functions
        .dict("solverInfo")
        .set("type", "solverInfo")
        .set("libs", "(utilityFunctionObjects)")
        .set("fields", format!("({} p)", solved.join(" ")));
    let has_walls = bcs.iter().any(|(_, b)| matches!(b, Some(Bc::Case(Boundary::Wall))));
    if case.physics.turbulence != Turbulence::Laminar && has_walls {
        functions
            .dict("yPlus")
            .set("type", "yPlus")
            .set("libs", "(fieldFunctionObjects)")
            .set("writeControl", "writeTime");
    }
    for (name, r) in reports {
        *functions.dict(forces::function_name(name)) = forces::function_object(r);
    }
    d
}

#[cfg(test)]
mod tests {
    use super::*;
    use vortek_case::CaseFile;
    use vortek_foam::dict::Document;

    fn patch(name: &str, kind: &str, n: usize) -> Patch {
        Patch { name: name.into(), kind: kind.into(), n_faces: n, start_face: 0 }
    }

    /// A box of the given size as the one part `body`.
    pub(crate) fn box_geometry(size: [f64; 3]) -> Geometry {
        let points: Vec<[f64; 3]> =
            (0..8).map(|i| [0, 1, 2].map(|k| if i & (1 << k) == 0 { 0.0 } else { size[k] })).collect();
        let quads = [[0, 4, 6, 2], [1, 3, 7, 5], [0, 1, 5, 4], [2, 6, 7, 3], [0, 2, 3, 1], [4, 5, 7, 6]];
        let tris: Vec<[u32; 3]> = quads.iter().flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]).collect();
        Geometry {
            parts: vec![0; tris.len()],
            surface: hexcoremesher::stl::TriSurface { points, tris },
            part_names: vec!["body".into()],
        }
    }

    fn generate(case_toml: &str, patches: &[Patch]) -> BTreeMap<String, Document> {
        let case = CaseFile::parse(case_toml).unwrap();
        files(case.case(), patches, &box_geometry([1.0, 0.5, 0.25]), None)
            .unwrap_or_else(|e| panic!("{e}"))
            .into_iter()
            // The run scripts are not dictionaries.
            .filter(|(k, _)| !k.starts_with("Allrun"))
            .map(|(k, v)| (k, Document::parse(&v).unwrap_or_else(|e| panic!("{e}\n{v}"))))
            .collect()
    }

    fn value(files: &BTreeMap<String, Document>, file: &str, path: &str) -> String {
        let d = &files[file];
        d.value_text(d.get(path).unwrap_or_else(|| panic!("{file}: no {path}")))
    }

    const TUNNEL: &str = "[domain]\naround = { factor = 4 }\n[boundary.box_xmin]\ntype = \"velocity-inlet\"\nvelocity = \"(40 0 0) m/s\"\n[boundary.box_xmax]\ntype = \"pressure-outlet\"\n[boundary.\"box_*\"]\ntype = \"slip\"\n[boundary.\"*\"]\ntype = \"wall\"\n";

    #[test]
    fn a_wind_tunnel_with_k_omega_sst() {
        let patches = [
            patch("domain", "patch", 0),
            patch("body", "wall", 10),
            patch("box_xmin", "patch", 4),
            patch("box_xmax", "patch", 4),
            patch("box_ymin", "patch", 4),
        ];
        let f = generate(TUNNEL, &patches);
        let keys: Vec<&str> = f.keys().map(String::as_str).collect();
        assert_eq!(
            keys,
            [
                "0/U",
                "0/k",
                "0/nut",
                "0/omega",
                "0/p",
                "constant/transportProperties",
                "constant/turbulenceProperties",
                "system/controlDict",
                "system/decomposeParDict",
                "system/fvSchemes",
                "system/fvSolution"
            ]
        );
        assert_eq!(value(&f, "0/U", "internalField"), "uniform (40 0 0)");
        assert_eq!(value(&f, "0/U", "boundaryField/body/type"), "noSlip");
        assert_eq!(value(&f, "0/U", "boundaryField/box_xmin/value"), "uniform (40 0 0)");
        assert_eq!(value(&f, "0/U", "boundaryField/box_ymin/type"), "slip");
        assert_eq!(value(&f, "0/U", "boundaryField/domain/type"), "zeroGradient");
        assert_eq!(value(&f, "0/p", "boundaryField/box_xmax/type"), "fixedValue");
        assert_eq!(value(&f, "0/k", "boundaryField/box_xmin/type"), "turbulentIntensityKineticEnergyInlet");
        assert_eq!(value(&f, "0/k", "boundaryField/box_xmin/intensity"), "0.01");
        assert_eq!(value(&f, "0/omega", "boundaryField/body/type"), "omegaWallFunction");
        assert_eq!(value(&f, "0/nut", "boundaryField/body/type"), "nutkWallFunction");
        // k = 1.5 (40 * 0.01)^2
        assert_eq!(value(&f, "0/k", "internalField"), "uniform 0.24");
        assert_eq!(value(&f, "constant/transportProperties", "nu"), num(Fluid::AIR.kinematic_viscosity()));
        assert_eq!(value(&f, "constant/turbulenceProperties", "RAS/RASModel"), "kOmegaSST");
        assert_eq!(value(&f, "system/controlDict", "application"), "simpleFoam");
        assert_eq!(value(&f, "system/fvSolution", "relaxationFactors/equations/(k|omega)"), "0.7");
        assert_eq!(value(&f, "system/fvSchemes", "divSchemes/div(phi,omega)"), "bounded Gauss upwind");
        assert_eq!(value(&f, "system/controlDict", "functions/yPlus/type"), "yPlus");
    }

    use vortek_case::Fluid;

    #[test]
    fn a_resolved_boundary_layer_gets_low_re_walls() {
        let toml = "[domain]\naround = { factor = 4 }\n[physics]\nwall_treatment = \"wall-resolved\"\n[boundary.box_xmin]\ntype = \"velocity-inlet\"\nvelocity = \"(40 0 0) m/s\"\n[boundary.box_xmax]\ntype = \"pressure-outlet\"\n[boundary.\"box_*\"]\ntype = \"slip\"\n[boundary.\"*\"]\ntype = \"wall\"\n";
        let patches = [patch("body", "wall", 10), patch("box_xmin", "patch", 4)];
        let f = generate(toml, &patches);
        assert_eq!(value(&f, "0/nut", "boundaryField/body/type"), "nutLowReWallFunction");
        assert_eq!(value(&f, "0/k", "boundaryField/body/type"), "kLowReWallFunction");
        // Omega's wall function copes with either; it stays.
        assert_eq!(value(&f, "0/omega", "boundaryField/body/type"), "omegaWallFunction");
    }

    #[test]
    fn laminar_freestream_round_a_sphere() {
        let toml = "[domain]\naround = { factor = 20 }\n[physics]\nturbulence = \"laminar\"\nfluid = { density = 1, viscosity = 0.01 }\n[boundary.\"box_*\"]\ntype = \"freestream\"\nvelocity = [1, 0, 0]\n[boundary.sphere]\ntype = \"wall\"\n[run]\niterations = 300\n";
        let patches = [patch("sphere", "wall", 10), patch("box_xmin", "patch", 4)];
        let f = generate(toml, &patches);
        assert!(!f.contains_key("0/k") && !f.contains_key("0/nut"));
        assert_eq!(value(&f, "0/U", "boundaryField/box_xmin/type"), "freestreamVelocity");
        assert_eq!(value(&f, "0/p", "boundaryField/box_xmin/type"), "freestreamPressure");
        assert_eq!(value(&f, "constant/transportProperties", "nu"), "0.01");
        assert_eq!(value(&f, "constant/turbulenceProperties", "simulationType"), "laminar");
        assert_eq!(value(&f, "system/fvSolution", "solvers/U/solver"), "smoothSolver");
        assert_eq!(value(&f, "system/controlDict", "endTime"), "300");
        assert!(f["system/controlDict"].get("functions/yPlus").is_none());
    }

    #[test]
    fn transient_inflow_by_flow_rate_and_symmetry() {
        let toml = "[physics]\ntime = \"transient\"\nfluid = \"water\"\n[boundary.inlet]\ntype = \"velocity-inlet\"\nflow_rate = \"10 l/min\"\n[boundary.outlet]\ntype = \"pressure-outlet\"\npressure = \"1 bar\"\n[boundary.mid]\ntype = \"symmetry\"\n[boundary.\"*\"]\ntype = \"wall\"\n[run]\nend_time = \"2 s\"\n";
        let patches = [
            patch("inlet", "patch", 4),
            patch("outlet", "patch", 4),
            patch("mid", "symmetry", 4),
            patch("pipe", "wall", 4),
        ];
        let f = generate(toml, &patches);
        assert_eq!(value(&f, "0/U", "boundaryField/inlet/type"), "flowRateInletVelocity");
        assert_eq!(value(&f, "0/p", "boundaryField/outlet/value"), format!("uniform {}", num(1e5 / 998.2)));
        assert_eq!(value(&f, "0/U", "boundaryField/mid/type"), "symmetry");
        assert_eq!(value(&f, "system/controlDict", "application"), "pimpleFoam");
        assert_eq!(value(&f, "system/controlDict", "adjustTimeStep"), "yes");
        assert_eq!(value(&f, "system/fvSchemes", "ddtSchemes/default"), "Euler");
        assert_eq!(value(&f, "system/fvSolution", "solvers/(U|k|omega)Final/relTol"), "0");
        assert!(f["system/fvSolution"].get("SIMPLE").is_none());
    }

    #[test]
    fn force_reports_with_derived_and_given_reference_values() {
        let toml = format!(
            "{TUNNEL}[forces.drag]\npatches = [\"body\"]\n[forces.given]\npatches = [\"b*\"]\nreference_area = \"2 m2\"\nreference_length = 3\ncentre = [1, 2, 3]\n"
        );
        let patches = [patch("body", "wall", 10), patch("box_xmin", "patch", 4), patch("box_xmax", "patch", 4)];
        let f = generate(&toml, &patches);
        let v = |p: &str| value(&f, "system/controlDict", p);
        assert_eq!(v("functions/forces_drag/type"), "forceCoeffs");
        assert_eq!(v("functions/forces_drag/patches"), "(body)");
        assert_eq!(v("functions/forces_drag/dragDir"), "(1 0 0)");
        assert_eq!(v("functions/forces_drag/liftDir"), "(0 0 1)");
        assert_eq!(v("functions/forces_drag/pitchAxis"), "(0 1 0)");
        assert_eq!(v("functions/forces_drag/magUInf"), "40");
        assert_eq!(v("functions/forces_drag/lRef"), "1");
        assert_eq!(v("functions/forces_drag/CofR"), "(0.5 0.25 0.125)");
        // The box's frontal area, 0.5 x 0.25, to the grid's accuracy.
        let a: f64 = v("functions/forces_drag/Aref").parse().unwrap();
        assert!((a - 0.125).abs() < 1e-3, "{a}");
        assert_eq!(v("functions/forces_given/patches"), "(body box_xmin box_xmax)");
        assert_eq!(v("functions/forces_given/Aref"), "2");
        assert_eq!(v("functions/forces_given/CofR"), "(1 2 3)");
    }

    #[test]
    fn missing_and_misfitting_conditions_are_named() {
        let case = CaseFile::parse("[boundary.body]\ntype = \"wall\"\n").unwrap();
        let bounds = box_geometry([1.0; 3]);
        let e = files(
            case.case(),
            &[patch("body", "wall", 4), patch("inlet", "patch", 4), patch("domain", "patch", 0)],
            &bounds,
            None,
        )
        .unwrap_err()
        .to_string();
        assert!(e.starts_with("no boundary condition for inlet;"), "{e}");
        let e = files(case.case(), &[patch("body", "patch", 4)], &bounds, None).unwrap_err().to_string();
        assert!(e.contains("body (patch in the mesh)"), "{e}");
    }
}
