use crate::model::glob;
use crate::*;

const AHMED: &str = r#"# The Ahmed body in a wind tunnel.

[geometry]
files = ["geometry/ahmed.stl", { path = "geometry/stilts.stl", units = "mm" }]

[mesh]
first_layer_height = "2 mm"   # y+ about 50 at 40 m/s
layers_on = ["body", "stilts"]

[physics]
turbulence = "kOmegaSST"

[boundary.inlet]
type = "velocity-inlet"
velocity = "40 m/s"
turbulence = { intensity = "0.5 %", length_scale = "10 mm" }

[boundary.outlet]
type = "pressure-outlet"

[boundary."tunnel_*"]
type = "slip"

[boundary.floor]
type = "wall"

[boundary."*"]
type = "wall"

[run]
iterations = 3000
"#;

fn case(text: &str) -> Case {
    CaseFile::parse(text).unwrap_or_else(|e| panic!("{e}")).case().clone()
}

fn error(text: &str) -> CaseError {
    CaseFile::parse(text).unwrap_err()
}

#[test]
fn a_full_case_reads_in_si() {
    let c = case(AHMED);
    assert_eq!(c.geometry.files[0].scale, 1.0);
    assert_eq!(c.geometry.files[1].scale, 1e-3);
    assert_eq!(c.mesh.first_layer_height.unwrap().0, 2e-3);
    assert_eq!(c.mesh.layers_on.as_deref(), Some(&["body".to_string(), "stilts".to_string()][..]));
    assert_eq!(c.physics.turbulence, Turbulence::KOmegaSst);
    assert_eq!(c.physics.fluid, Fluid::AIR);
    assert_eq!(c.run.iterations, Some(3000));
    let Boundary::VelocityInlet { inflow, turbulence } = &c.boundaries["inlet"] else { panic!() };
    assert_eq!(*inflow, Inflow::Speed(40.0));
    assert_eq!(turbulence.intensity.unwrap().0, 0.005);
    assert_eq!(c.boundaries["outlet"], Boundary::PressureOutlet { pressure: 0.0 });
    assert!(c.problems().is_empty(), "{:?}", c.problems());
}

#[test]
fn an_empty_file_is_all_defaults() {
    let c = case("");
    assert_eq!(c.mesh.mesher, Mesher::Snappy);
    assert_eq!(c.physics.time, TimeMode::Steady);
    assert!(c.domain.around.is_none());
    assert_eq!(c.problems(), ["no geometry: add files to [geometry]"]);
}

#[test]
fn boundaries_match_by_name_then_by_pattern_in_file_order() {
    let c = case(AHMED);
    let keys: Vec<&str> = c.boundaries.keys().map(String::as_str).collect();
    assert_eq!(keys, ["inlet", "outlet", "tunnel_*", "floor", "*"]);
    assert_eq!(c.boundary_for("inlet").unwrap().0, "inlet");
    assert_eq!(c.boundary_for("tunnel_roof"), Some(("tunnel_*", &Boundary::Slip)));
    // An exact name wins over a pattern before it.
    assert_eq!(c.boundary_for("floor").unwrap().0, "floor");
    assert_eq!(c.boundary_for("body"), Some(("*", &Boundary::Wall)));
    let no_catch_all = case("[boundary.a]\ntype = \"wall\"\n");
    assert!(no_catch_all.boundary_for("b").is_none());
}

#[test]
fn inflow_in_every_form() {
    let inflow = |line: &str| match case(&format!("[boundary.in]\ntype = \"velocity-inlet\"\n{line}\n")).boundaries["in"]
    {
        Boundary::VelocityInlet { inflow, .. } => inflow,
        _ => unreachable!(),
    };
    assert_eq!(inflow("velocity = 12"), Inflow::Speed(12.0));
    assert_eq!(inflow("velocity = \"(40 0 0) m/s\""), Inflow::Velocity([40.0, 0.0, 0.0]));
    assert_eq!(inflow("velocity = [0, 0, -5]"), Inflow::Velocity([0.0, 0.0, -5.0]));
    assert!(matches!(inflow("flow_rate = \"10 l/min\""), Inflow::VolumeFlow(v) if (v - 10e-3 / 60.0).abs() < 1e-15));
    assert_eq!(inflow("flow_rate = \"0.5 kg/s\""), Inflow::MassFlow(0.5));
}

#[test]
fn mistakes_say_what_and_where() {
    let e = error("[mesh]\nfirst_layer_height = \"2 m/s\"\n");
    assert_eq!(e.line, Some(2));
    assert!(e.message.contains("a velocity (m/s), but a length (m) is needed"), "{e}");

    let e = error("[mesh]\nfirst_layer_heigth = \"2 mm\"\n");
    assert_eq!(e.line, Some(2));
    assert!(e.message.contains("first_layer_heigth"), "{e}");

    let e = error("[boundary.in]\ntype = \"velocity-inlet\"\nvelocity = \"4 m/s\"\nflow_rate = \"1 l/s\"\n");
    assert!(e.message.contains("either `velocity` or `flow_rate`"), "{e}");
    let e = error("[boundary.w]\ntype = \"wall\"\nvelocity = \"4 m/s\"\n");
    assert!(e.message.contains("a wall boundary takes no `velocity`"), "{e}");
    let e = error("[boundary.w]\ntype = \"wal\"\n");
    assert!(e.message.contains("unknown boundary type `wal`"), "{e}");
    let e = error("[boundary.in]\ntype = \"velocity-inlet\"\nflow_rate = \"3 m/s\"\n");
    assert!(e.message.contains("is not a flow rate"), "{e}");
    let e = error("[physics]\nfluid = \"honey\"\n");
    assert!(e.message.contains("unknown fluid `honey`"), "{e}");
    let e = error("[domain]\naround = { factor = 4, min = [0, 0, 0] }\n");
    assert!(e.message.contains("either `factor` or both `min` and `max`"), "{e}");
}

#[test]
fn custom_fluid_and_domain_box() {
    let c = case(
        "[physics]\nfluid = { density = \"870 kg/m3\", viscosity = \"0.03 Pa s\" }\n\n[domain]\naround = { min = \"(-1 -1 0) m\", max = [4, 1, 1] }\nfluid_point = \"(0 0 500) mm\"\n",
    );
    assert_eq!(c.physics.fluid, Fluid { density: 870.0, viscosity: 0.03 });
    assert_eq!(
        c.domain.around,
        Some(Around::Box { min: model::Point([-1.0, -1.0, 0.0]), max: model::Point([4.0, 1.0, 1.0]) })
    );
    assert_eq!(c.domain.fluid_point.unwrap().0, [0.0, 0.0, 0.5]);
}

#[test]
fn problems_between_values() {
    let c = case("[geometry]\nfiles = [\"a.stl\"]\n[physics]\ntime = \"transient\"\n");
    assert_eq!(c.problems(), ["a transient case needs `end_time` in [run]"]);
    let c = case("[geometry]\nfiles = [\"a.stl\"]\n[run]\nend_time = \"2 s\"\n");
    assert_eq!(c.problems(), ["a steady case takes `iterations`, not `end_time` or `time_step`"]);
}

#[test]
fn wall_treatment_decides_the_layer_defaults() {
    let c = case("");
    assert_eq!(c.physics.wall_treatment, WallTreatment::WallFunctions);
    assert_eq!(WallTreatment::initial_layers(), (3, 1.2));
    assert_eq!(c.physics.wall_treatment.layer_defaults(), (3, 1.2));
    assert_eq!(c.physics.wall_treatment.yplus(), 100.0);
    let c = case("[physics]\nwall_treatment = \"wall-resolved\"\n");
    assert_eq!(c.physics.wall_treatment, WallTreatment::WallResolved);
    assert_eq!(c.physics.wall_treatment.layer_defaults(), (25, 1.15));
    assert_eq!(c.physics.wall_treatment.yplus(), 1.0);
}

#[test]
fn overrides_are_written_and_read_back() {
    let mut f = CaseFile::parse(AHMED).unwrap();
    f.set_override("system/fvSolution", "relaxationFactors/equations/U", &Override::Set("0.5".into())).unwrap();
    f.set_override("system/fvSolution", "solvers/p/minIter", &Override::Remove).unwrap();
    f.set_file_mode("system/fvSchemes", Some(FileMode::Manual)).unwrap();
    let text = f.to_string();
    // The original text is untouched; the new tables follow it.
    assert!(text.starts_with(AHMED), "{text}");
    assert_eq!(
        &text[AHMED.len()..],
        "\n[openfoam.overrides.\"system/fvSolution\"]\n\"relaxationFactors/equations/U\" = \"0.5\"\n\"solvers/p/minIter\" = { remove = true }\n\n[openfoam.files]\n\"system/fvSchemes\" = \"manual\"\n"
    );
    let ov = &f.case().openfoam.overrides["system/fvSolution"];
    assert_eq!(ov["relaxationFactors/equations/U"], Override::Set("0.5".into()));
    assert_eq!(ov["solvers/p/minIter"], Override::Remove);
    assert_eq!(f.case().openfoam.files["system/fvSchemes"], FileMode::Manual);

    // Taking them all back leaves the file as it was.
    assert!(f.remove_override("system/fvSolution", "relaxationFactors/equations/U").unwrap());
    assert!(f.remove_override("system/fvSolution", "solvers/p/minIter").unwrap());
    assert!(!f.remove_override("system/fvSolution", "solvers/p/minIter").unwrap());
    f.set_file_mode("system/fvSchemes", None).unwrap();
    assert_eq!(f.to_string().trim_end(), AHMED.trim_end());
    assert!(f.case().openfoam.overrides.is_empty());
}

#[test]
fn set_value_keeps_comments_and_refuses_nonsense() {
    let mut f = CaseFile::parse(AHMED).unwrap();
    f.set_value(&["mesh", "first_layer_height"], "1 mm").unwrap();
    assert_eq!(f.to_string(), AHMED.replace("\"2 mm\"   # y+", "\"1 mm\"   # y+"));
    assert_eq!(f.case().mesh.first_layer_height.unwrap().0, 1e-3);

    let before = f.to_string();
    let e = f.set_value(&["mesh", "first_layer_height"], "1 m/s").unwrap_err();
    assert!(e.message.contains("a length (m) is needed"), "{e}");
    assert_eq!(f.to_string(), before);
    assert!(f.set_value(&["mesh", "nonsense"], 1).is_err());
    assert_eq!(f.to_string(), before);

    // New tables where needed.
    f.set_value(&["boundary", "body", "type"], "wall").unwrap();
    assert_eq!(f.case().boundaries["body"], Boundary::Wall);
    assert!(f.remove_value(&["boundary", "body"]).unwrap());
    assert_eq!(f.to_string(), before);
}

#[test]
fn force_reports() {
    let c = case(
        "[forces.drag]\npatches = [\"body\", \"stilts\"]\nreference_area = \"0.112 m2\"\nlift_direction = [0, 0, 2]\n\n[forces.body]\npatches = [\"body\"]\n",
    );
    let keys: Vec<&str> = c.forces.keys().map(String::as_str).collect();
    assert_eq!(keys, ["drag", "body"]);
    let d = &c.forces["drag"];
    assert_eq!(d.reference_area.unwrap().0, 0.112);
    assert_eq!(d.lift_direction.unwrap().0, [0.0, 0.0, 1.0]);
    assert!(c.forces["body"].reference_area.is_none());
    let e = error("[forces.drag]\npatches = [\"body\"]\nreference_area = \"0.1 m\"\n");
    assert!(e.message.contains("an area (m^2) is needed"), "{e}");
    assert!(
        error("[forces.drag]\npatches = [\"body\"]\nlift_direction = [0, 0, 0]\n").message.contains("cannot be zero")
    );
}

#[test]
fn set_table_changes_values_that_belong_together() {
    let mut f = CaseFile::parse(AHMED).unwrap();
    // A wall becomes an inlet: type and velocity in one step.
    f.set_table(&["boundary", "floor"], &[("type", "velocity-inlet".into()), ("velocity", "3 m/s".into())]).unwrap();
    assert!(matches!(f.case().boundaries["floor"], Boundary::VelocityInlet { inflow: Inflow::Speed(3.0), .. }));
    // An inlet without velocity is refused, and nothing changes.
    let before = f.to_string();
    assert!(f.set_table(&["boundary", "floor"], &[("type", "velocity-inlet".into())]).is_err());
    assert_eq!(f.to_string(), before);
    // A new table for a part that only a pattern covered.
    f.set_table(&["boundary", "body"], &[("type", "slip".into())]).unwrap();
    assert_eq!(f.case().boundary_for("body"), Some(("body", &Boundary::Slip)));
}

#[test]
fn raw_values_as_written() {
    let f = CaseFile::parse(AHMED).unwrap();
    assert_eq!(f.raw_value(&["mesh", "first_layer_height"]).as_deref(), Some("2 mm"));
    assert_eq!(f.raw_value(&["run", "iterations"]).as_deref(), Some("3000"));
    let commented = CaseFile::parse("[mesh]\nlayers = 7   # more\n").unwrap();
    assert_eq!(commented.raw_value(&["mesh", "layers"]).as_deref(), Some("7"));
    assert_eq!(f.raw_value(&["boundary", "inlet", "turbulence", "intensity"]).as_deref(), Some("0.5 %"));
    assert_eq!(f.raw_value(&["boundary", "tunnel_*", "type"]).as_deref(), Some("slip"));
    assert_eq!(f.raw_value(&["mesh", "missing"]), None);
}

#[test]
fn globs() {
    assert!(glob("*", ""));
    assert!(glob("box_*", "box_xmin"));
    assert!(!glob("box_*", "tunnel"));
    assert!(glob("*_wall", "tank_wall"));
    assert!(glob("a*b*c", "aXXbYYc"));
    assert!(!glob("a*b*c", "aXXbYY"));
    assert!(glob("in?et", "inlet"));
    assert!(!glob("in?et", "intlet"));
}

#[test]
fn layers_go_on_walls_unless_named() {
    let named = CaseFile::parse(AHMED).unwrap();
    assert!(named.case().has_layers("body") && named.case().has_layers("stilts"));
    assert!(!named.case().has_layers("floor"), "a wall, but layers_on leaves it out");
    let walls = CaseFile::parse(&AHMED.replace("layers_on = [\"body\", \"stilts\"]\n", "")).unwrap();
    assert!(walls.case().has_layers("floor") && walls.case().has_layers("body"));
    assert!(!walls.case().has_layers("inlet") && !walls.case().has_layers("tunnel_roof"));
    let bare = CaseFile::parse("[geometry]\nfiles = [\"a.stl\"]\n").unwrap();
    assert!(bare.case().has_layers("anything"), "no conditions yet: every part");
}
