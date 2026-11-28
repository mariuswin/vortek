//! The window: the steps at the top, the case on the left, the 3D view in
//! the middle, residuals, log and forces below.
//!
//! The case file is the truth. Every change made here goes into
//! `case.toml` at once, through the case model, which keeps comments and
//! refuses what is not valid; changes made to the file elsewhere are read
//! back within a second.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant, SystemTime};

use eframe::egui::{self, Color32, RichText};
use egui_plot::{Legend, Line, Plot, PlotPoints};
use hexcoremesher::Aabb;
use hexcoremesher::pipeline::Plan;
use toml_edit::{InlineTable, Value};
use vortek_case::{Around, Boundary, CaseError, CaseFile, Fluid, Inflow, TimeMode, Turbulence};
use vortek_engine::mesh::BOX_SIDES;
use vortek_engine::{CASE_FILE, Progress, Project, forces};

use crate::jobs::{Event, Job, Kind};
use crate::scene::{Scene, Show};
use crate::theme::{self, ACCENT, DIM, ERROR, GOOD};
use crate::viewport::Viewport;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Tab {
    Residuals,
    Log,
    Forces,
}

const BOUNDARY_KINDS: [&str; 6] = ["wall", "slip", "symmetry", "velocity-inlet", "pressure-outlet", "freestream"];

/// A value in the side panel, kept in `case.toml` under `keys`.
struct Field {
    keys: &'static [&'static str],
    label: &'static str,
    hint: &'static str,
    /// Written as a number rather than a string.
    integer: bool,
}

const MESH_FIELDS: &[Field] = &[
    Field {
        keys: &["mesh", "first_layer_height"],
        label: "First layer",
        hint: "1/250 of the geometry",
        integer: false,
    },
    Field { keys: &["mesh", "layers"], label: "Layers", hint: "5", integer: true },
    Field { keys: &["mesh", "layer_growth"], label: "Growth", hint: "1.2", integer: false },
    Field { keys: &["mesh", "bare_coarsening"], label: "Coarser bare walls", hint: "by the box", integer: true },
];

const RUN_FIELDS: &[Field] = &[
    Field { keys: &["run", "iterations"], label: "Iterations", hint: "2000", integer: true },
    Field { keys: &["run", "end_time"], label: "End time", hint: "transient runs", integer: false },
    Field { keys: &["run", "processes"], label: "Processes", hint: "automatic: one per 50,000 cells", integer: true },
];

/// The boundary condition of the selected part, being edited.
#[derive(Clone, Debug, PartialEq)]
struct BcEdit {
    part: String,
    /// Where it comes from now: the part's own table or a pattern.
    source: Option<String>,
    kind: String,
    by_flow_rate: bool,
    velocity: String,
    flow_rate: String,
    pressure: String,
    intensity: String,
    length: String,
    dirty: bool,
}

pub struct App {
    dir: PathBuf,
    project: Option<Project>,
    problem: Option<String>,
    scene: Option<Scene>,
    bounds: Option<Aabb>,
    uploaded: bool,
    viewport: Option<Viewport>,
    selected: Option<String>,
    hovered: Option<usize>,
    /// How each part of the scene is drawn.
    show: Vec<Show>,
    job: Option<Job>,
    last: Option<Result<String, String>>,
    log: Vec<String>,
    residuals: Vec<Progress>,
    tab: Tab,
    text: HashMap<&'static str, String>,
    error: Option<(String, String)>,
    plan: Option<Result<Plan, String>>,
    seen: Option<SystemTime>,
    checked: Instant,
    bc: Option<BcEdit>,
    cells: Option<usize>,
    force_summaries: Vec<forces::Summary>,
    force_histories: Vec<(String, forces::History)>,
    forces_read: Instant,
    fluid_custom: [String; 2],
}

fn modified(path: &Path) -> Option<SystemTime> {
    std::fs::metadata(path).and_then(|m| m.modified()).ok()
}

/// The cell count from the header of `owner`, which the mesher writes there.
fn cell_count(dir: &Path) -> Option<usize> {
    let bytes = std::fs::read(dir.join("constant/polyMesh/owner")).ok()?;
    let head = String::from_utf8_lossy(&bytes[..bytes.len().min(2048)]).into_owned();
    let i = head.find("nCells:")? + 7;
    head[i..].split(|c: char| !c.is_ascii_digit()).next()?.parse().ok()
}

impl App {
    pub fn new(cc: &eframe::CreationContext<'_>, dir: PathBuf) -> App {
        theme::apply(&cc.egui_ctx);
        let viewport = cc.wgpu_render_state.as_ref().map(Viewport::new);
        let mut app = App {
            dir,
            project: None,
            problem: None,
            scene: None,
            bounds: None,
            uploaded: false,
            viewport,
            selected: None,
            hovered: None,
            show: Vec::new(),
            job: None,
            last: None,
            log: Vec::new(),
            residuals: Vec::new(),
            tab: Tab::Residuals,
            text: HashMap::new(),
            error: None,
            plan: None,
            seen: None,
            checked: Instant::now(),
            bc: None,
            cells: None,
            force_summaries: Vec::new(),
            force_histories: Vec::new(),
            forces_read: Instant::now(),
            fluid_custom: [String::new(), String::new()],
        };
        app.load();
        app.load_residuals();
        app
    }

    /// Selects a part by name, as a click on it would.
    pub fn select(&mut self, part: &str) {
        self.selected = Some(part.to_owned());
        self.bc = None;
    }

    fn case_path(&self) -> PathBuf {
        self.dir.join(CASE_FILE)
    }

    fn load(&mut self) {
        self.seen = modified(&self.case_path());
        match Project::open(&self.dir) {
            Ok(p) => {
                let around = p.case().domain.around.clone();
                match vortek_engine::geometry::load(&p) {
                    Ok(g) => {
                        let bounds = g.surface.bbox();
                        let corners = bounds.and_then(|b| match around {
                            Some(Around::Factor(f)) => {
                                let (c, half) = (b.center(), 0.5 * f * b.size());
                                Some(([0, 1, 2].map(|i| c[i] - half), [0, 1, 2].map(|i| c[i] + half)))
                            }
                            Some(Around::Box { min, max }) => Some((min.0, max.0)),
                            None => None,
                        });
                        let geometry_changed = self
                            .scene
                            .as_ref()
                            .is_none_or(|s| s.part_names != g.part_names || s.corners.len() != g.surface.tris.len());
                        if geometry_changed {
                            let scene = Scene::new(&g, corners);
                            self.show = scene.default_show();
                            self.scene = Some(scene);
                            self.uploaded = false;
                        }
                        self.bounds = bounds;
                        self.problem = None;
                    }
                    Err(e) => {
                        self.scene = None;
                        self.problem = Some(e.to_string());
                    }
                }
                self.project = Some(p);
            }
            Err(e) => {
                self.project = None;
                self.problem = Some(e.to_string());
            }
        }
        self.refresh();
    }

    /// Recomputes what follows from the case: sizes, buffers, results.
    fn refresh(&mut self) {
        self.text.clear();
        self.bc = None;
        if let Some(p) = &self.project {
            for f in MESH_FIELDS.iter().chain(RUN_FIELDS) {
                self.text.insert(f.label, p.file.raw_value(f.keys).unwrap_or_default());
            }
            self.plan = self.bounds.map(|b| vortek_engine::mesh::plan(p.case(), &b).map_err(|e| e.to_string()));
            self.fluid_custom = [
                p.file.raw_value(&["physics", "fluid", "density"]).unwrap_or_default(),
                p.file.raw_value(&["physics", "fluid", "viscosity"]).unwrap_or_default(),
            ];
        }
        self.cells = cell_count(&self.dir);
        self.read_forces();
    }

    fn read_forces(&mut self) {
        self.forces_read = Instant::now();
        let Some(p) = &self.project else { return };
        self.force_summaries = forces::summaries(p);
        self.force_histories =
            p.case().forces.keys().filter_map(|n| forces::history(p, n).map(|h| (n.clone(), h))).collect();
    }

    /// The residuals of the last run, from its log.
    fn load_residuals(&mut self) {
        let Some(p) = &self.project else { return };
        let solver = if p.case().physics.time == TimeMode::Steady { "simpleFoam" } else { "pimpleFoam" };
        if let Ok(text) = std::fs::read_to_string(self.dir.join(format!("log.{solver}"))) {
            self.residuals = vortek_engine::run::residual_history(&text);
        }
    }

    /// Applies a change to the case file and saves it, or shows why not.
    fn commit(&mut self, what: &str, change: impl FnOnce(&mut CaseFile) -> Result<(), CaseError>) {
        let path = self.case_path();
        let Some(p) = &mut self.project else { return };
        match change(&mut p.file) {
            Ok(()) => match std::fs::write(&path, p.file.to_string()) {
                Ok(()) => {
                    self.error = None;
                    self.load();
                }
                Err(e) => self.error = Some((what.to_owned(), e.to_string())),
            },
            Err(e) => self.error = Some((what.to_owned(), e.message)),
        }
    }

    fn start(&mut self, kind: Kind) {
        self.log.clear();
        if matches!(kind, Kind::Run | Kind::Refine) {
            self.residuals.clear();
        }
        self.last = None;
        self.job = Some(Job::start(kind, self.dir.clone()));
    }

    fn poll(&mut self, ctx: &egui::Context) {
        if self.checked.elapsed() > Duration::from_secs(1) {
            self.checked = Instant::now();
            if self.job.is_none() && modified(&self.case_path()) != self.seen {
                self.load();
            }
        }
        let Some(job) = &mut self.job else { return };
        let mut finished = None;
        for e in job.events() {
            match e {
                Event::Log(l) => self.log.push(l),
                Event::Stage(_) => {}
                Event::Progress(p) => self.residuals.push(p),
                Event::Finished(r) => finished = Some(r),
            }
        }
        if self.log.len() > 5000 {
            self.log.drain(..self.log.len() - 5000);
        }
        if self.forces_read.elapsed() > Duration::from_secs(3) {
            self.read_forces();
        }
        match finished {
            Some(r) => {
                if let Err(e) = &r {
                    self.log.push(format!("error: {e}"));
                }
                self.last = Some(r);
                self.job = None;
                self.load();
            }
            None => ctx.request_repaint_after(Duration::from_millis(100)),
        }
    }

    /// Every part: those of the geometry, then the box's sides.
    fn parts(&self) -> Vec<String> {
        let mut parts: Vec<String> = self.scene.as_ref().map(|s| s.part_names.clone()).unwrap_or_default();
        if self.project.as_ref().is_some_and(|p| p.case().domain.around.is_some()) {
            parts.extend(BOX_SIDES.iter().map(|s| (*s).to_owned()));
        }
        parts
    }

    fn boundary_of(&self, part: &str) -> Option<&Boundary> {
        self.project.as_ref()?.case().boundary_for(part).map(|(_, b)| b)
    }

    fn part_color(&self, part: &str) -> Color32 {
        theme::boundary_color(self.boundary_of(part))
    }

    // ---- top bar

    fn top_bar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal_centered(|ui| {
            ui.label(RichText::new("vortek").color(ACCENT).strong().size(17.0));
            ui.add_space(6.0);
            let name = self.project.as_ref().map_or_else(|| self.dir.display().to_string(), Project::name);
            ui.label(RichText::new(name).color(DIM));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let idle = self.job.is_none() && self.project.is_some();
                if let Some(job) = &self.job {
                    if ui.button("Stop").clicked() {
                        job.stop();
                    }
                    let mut status = format!("{} {:.0} s", job.kind.doing(), job.started.elapsed().as_secs_f32());
                    if !job.stage.is_empty() {
                        status = format!(
                            "{} · {} · {:.0} s",
                            job.kind.doing(),
                            job.stage,
                            job.started.elapsed().as_secs_f32()
                        );
                    }
                    ui.label(RichText::new(status).color(ACCENT));
                    ui.spinner();
                } else if let Some(r) = &self.last {
                    let (text, color) = match r {
                        Ok(t) => (t.clone(), GOOD),
                        Err(e) => (e.lines().next().unwrap_or_default().to_owned(), ERROR),
                    };
                    ui.label(RichText::new(text).color(color));
                }
                ui.add_space(10.0);
                for (label, kind) in
                    [("Refine", Kind::Refine), ("Run", Kind::Run), ("Set up", Kind::Setup), ("Mesh", Kind::Mesh)]
                {
                    let button = egui::Button::new(label).min_size(egui::vec2(64.0, 26.0));
                    if ui.add_enabled(idle, button).clicked() {
                        self.start(kind);
                    }
                }
            });
        });
    }

    // ---- side panel

    fn side_panel(&mut self, ui: &mut egui::Ui) {
        if let Some(problem) = &self.problem {
            ui.add_space(8.0);
            ui.label(RichText::new(problem).color(ERROR));
            if self.project.is_none() {
                ui.label(RichText::new("Start a case with `vortek init <dir> <stl files>`.").color(DIM));
                return;
            }
        }
        egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
            ui.add_space(4.0);
            self.parts_section(ui);
            self.boundary_section(ui);
            self.mesh_section(ui);
            self.physics_section(ui);
            self.run_section(ui);
            self.forces_section(ui);
        });
    }

    fn heading(ui: &mut egui::Ui, text: &str) {
        ui.add_space(10.0);
        ui.label(RichText::new(text.to_uppercase()).small().strong().color(DIM));
        ui.add_space(2.0);
    }

    fn parts_section(&mut self, ui: &mut egui::Ui) {
        let parts = self.parts();
        Self::heading(ui, &format!("Parts  {}", parts.len()));
        for part in &parts {
            let selected = self.selected.as_deref() == Some(part.as_str());
            let kind = self.boundary_of(part).map_or("no condition", boundary_name);
            let color = self.part_color(part);
            let row = ui.horizontal(|ui| {
                let (rect, _) = ui.allocate_exact_size(egui::vec2(10.0, 10.0), egui::Sense::hover());
                ui.painter().rect_filled(rect, 2.0, color);
                let name = RichText::new(part).color(if selected { ACCENT } else { ui.visuals().text_color() });
                let r = ui.add(egui::Label::new(name).sense(egui::Sense::click()));
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if let Some(i) = self.scene.as_ref().and_then(|s| s.part_names.iter().position(|n| n == part)) {
                        let tip = match self.show[i] {
                            Show::Whole => "shown; click to hide",
                            Show::FarSide => "cut away, to see inside; click to show whole",
                            Show::Hidden => "hidden; click to show",
                        };
                        // A dot: full when shown, a ring with a dot when cut away,
                        // an empty ring when hidden.
                        let (rect, r) = ui.allocate_exact_size(egui::vec2(14.0, 14.0), egui::Sense::click());
                        let (c, color) = (rect.center(), if r.hovered() { ACCENT } else { DIM });
                        match self.show[i] {
                            Show::Whole => {
                                ui.painter().circle_filled(c, 4.5, color);
                            }
                            Show::FarSide => {
                                ui.painter().circle_stroke(c, 4.5, egui::Stroke::new(1.2, color));
                                ui.painter().circle_filled(c, 2.0, color);
                            }
                            Show::Hidden => {
                                ui.painter().circle_stroke(c, 4.5, egui::Stroke::new(1.2, color));
                            }
                        }
                        if r.on_hover_text(tip).clicked() {
                            self.show[i] = match self.show[i] {
                                Show::Whole => Show::Hidden,
                                Show::Hidden if self.scene.as_ref().is_some_and(|s| s.outer[i]) => Show::FarSide,
                                _ => Show::Whole,
                            };
                        }
                    }
                    ui.label(RichText::new(kind).small().color(if self.boundary_of(part).is_none() {
                        color
                    } else {
                        DIM
                    }));
                });
                r
            });
            if row.inner.clicked() || row.response.interact(egui::Sense::click()).clicked() {
                self.select(part);
            }
        }
        if let Some(p) = &self.project
            && let Some(around) = &p.case().domain.around
        {
            let text = match around {
                Around::Factor(f) => format!("flow round the geometry, in a box {f} times its size"),
                Around::Box { .. } => "flow round the geometry, in a box".to_owned(),
            };
            ui.label(RichText::new(text).small().color(DIM));
        }
    }

    fn bc_edit_for(&self, part: &str) -> BcEdit {
        let p = self.project.as_ref().expect("a case is open");
        let found = p.case().boundary_for(part);
        let source = found.map(|(k, _)| k.to_owned());
        let raw = |field: &[&str]| -> String {
            let Some(key) = &source else { return String::new() };
            let mut keys = vec!["boundary", key.as_str()];
            keys.extend_from_slice(field);
            p.file.raw_value(&keys).unwrap_or_default()
        };
        BcEdit {
            part: part.to_owned(),
            kind: found.map_or("wall", |(_, b)| boundary_name(b)).to_owned(),
            by_flow_rate: matches!(
                found,
                Some((_, Boundary::VelocityInlet { inflow: Inflow::VolumeFlow(_) | Inflow::MassFlow(_), .. }))
            ),
            velocity: raw(&["velocity"]),
            flow_rate: raw(&["flow_rate"]),
            pressure: raw(&["pressure"]),
            intensity: raw(&["turbulence", "intensity"]),
            length: raw(&["turbulence", "length_scale"]),
            source: source.clone(),
            dirty: found.is_none(),
        }
    }

    fn boundary_section(&mut self, ui: &mut egui::Ui) {
        let Some(part) = self.selected.clone() else {
            Self::heading(ui, "Boundary condition");
            ui.label(RichText::new("Click a part in the view or the list.").color(DIM));
            return;
        };
        Self::heading(ui, &format!("Boundary condition · {part}"));
        if self.bc.as_ref().is_none_or(|b| b.part != part) {
            self.bc = Some(self.bc_edit_for(&part));
        }
        let mut bc = self.bc.take().expect("set above");
        let before = bc.clone();
        match &bc.source {
            Some(s) if *s == part => {}
            Some(s) => {
                ui.label(
                    RichText::new(format!("from [boundary.\"{s}\"]; a change here gives {part} its own"))
                        .small()
                        .color(DIM),
                );
            }
            None => {
                ui.label(RichText::new("none yet").small().color(theme::boundary_color(None)));
            }
        }
        egui::Grid::new("bc").num_columns(2).spacing([10.0, 6.0]).show(ui, |ui| {
            ui.label("Type");
            egui::ComboBox::from_id_salt("bc-kind").selected_text(bc.kind.clone()).width(170.0).show_ui(ui, |ui| {
                for k in BOUNDARY_KINDS {
                    ui.selectable_value(&mut bc.kind, k.to_owned(), k);
                }
            });
            ui.end_row();
            let text = |ui: &mut egui::Ui, label: &str, value: &mut String, hint: &str| {
                ui.label(label);
                ui.add(egui::TextEdit::singleline(value).hint_text(hint).desired_width(170.0));
                ui.end_row();
            };
            match bc.kind.as_str() {
                "velocity-inlet" => {
                    ui.label("Given as");
                    ui.horizontal(|ui| {
                        ui.selectable_value(&mut bc.by_flow_rate, false, "velocity");
                        ui.selectable_value(&mut bc.by_flow_rate, true, "flow rate");
                    });
                    ui.end_row();
                    if bc.by_flow_rate {
                        text(ui, "Flow rate", &mut bc.flow_rate, "10 l/min, 0.5 kg/s");
                    } else {
                        text(ui, "Velocity", &mut bc.velocity, "5 m/s (normal) or (5 0 0) m/s");
                    }
                    text(ui, "Turbulence", &mut bc.intensity, "intensity, e.g. 1 %");
                    text(ui, "Length scale", &mut bc.length, "e.g. 1 cm");
                }
                "pressure-outlet" => text(ui, "Pressure", &mut bc.pressure, "0 Pa"),
                "freestream" => {
                    text(ui, "Velocity", &mut bc.velocity, "(40 0 0) m/s");
                    text(ui, "Pressure", &mut bc.pressure, "0 Pa");
                }
                _ => {}
            }
        });
        if bc != before {
            bc.dirty = true;
        }
        let simple = matches!(bc.kind.as_str(), "wall" | "slip" | "symmetry");
        let apply = bc.dirty
            && ((simple && bc.kind != before.kind)
                || ui.add(egui::Button::new(RichText::new("Apply").color(Color32::BLACK)).fill(ACCENT)).clicked());
        if let Some((what, msg)) = &self.error
            && what == "boundary"
        {
            ui.label(RichText::new(msg).small().color(ERROR));
        }
        if apply {
            let entries = bc.entries();
            let keys = ["boundary", part.as_str()];
            self.commit("boundary", |f| {
                let entries: Vec<(&str, Value)> = entries.iter().map(|(k, v)| (*k, v.clone())).collect();
                f.set_table(&keys, &entries)
            });
            if self.error.is_some() {
                self.bc = Some(bc);
            }
        } else {
            self.bc = Some(bc);
        }
    }

    fn field_rows(&mut self, ui: &mut egui::Ui, fields: &'static [Field], id: &str) {
        let mut commit = None;
        egui::Grid::new(id).num_columns(2).spacing([10.0, 6.0]).show(ui, |ui| {
            for f in fields {
                ui.label(f.label);
                let buffer = self.text.entry(f.label).or_default();
                let r = ui.add(egui::TextEdit::singleline(buffer).hint_text(f.hint).desired_width(150.0));
                if r.lost_focus() {
                    commit = Some((f, buffer.trim().to_owned()));
                }
                ui.end_row();
            }
        });
        if let Some((f, value)) = commit {
            let p = self.project.as_ref().expect("a case is open");
            if p.file.raw_value(f.keys).unwrap_or_default() == value {
                return;
            }
            self.commit(f.label, |file| {
                if value.is_empty() {
                    file.remove_value(f.keys).map(|_| ())
                } else if f.integer {
                    match value.parse::<i64>() {
                        Ok(n) => file.set_value(f.keys, n),
                        Err(_) => Err(CaseError {
                            message: format!("`{value}` is not a whole number"),
                            line: None,
                            column: None,
                        }),
                    }
                } else if let Ok(x) = value.parse::<f64>() {
                    file.set_value(f.keys, x)
                } else {
                    file.set_value(f.keys, value.as_str())
                }
            });
        }
        for f in fields {
            if let Some((what, msg)) = &self.error
                && what == f.label
            {
                ui.label(RichText::new(format!("{}: {msg}", f.label)).small().color(ERROR));
            }
        }
    }

    fn mesh_section(&mut self, ui: &mut egui::Ui) {
        Self::heading(ui, "Mesh");
        self.field_rows(ui, MESH_FIELDS, "mesh");
        match &self.plan {
            Some(Ok(plan)) => {
                let s = &plan.sizing;
                let mm = |x: f64| format!("{:.2} mm", x * 1e3);
                egui::Grid::new("sizes").num_columns(2).spacing([10.0, 2.0]).show(ui, |ui| {
                    for (k, v) in [
                        ("layer stack", mm(s.stack_height)),
                        ("cell at the wall", mm(s.wall_cell)),
                        ("cell at bare walls", mm(s.bare_cell)),
                        ("largest cell", mm(s.coarse_cell)),
                    ] {
                        ui.label(RichText::new(k).small().color(DIM));
                        ui.label(RichText::new(v).small().monospace());
                        ui.end_row();
                    }
                });
            }
            Some(Err(e)) => {
                ui.label(RichText::new(e).small().color(ERROR));
            }
            None => {}
        }
        if let Some(n) = self.cells {
            ui.label(RichText::new(format!("meshed: {} cells", thousands(n))).small().color(GOOD));
        }
    }

    fn physics_section(&mut self, ui: &mut egui::Ui) {
        Self::heading(ui, "Physics");
        let Some(p) = &self.project else { return };
        let case = p.case();
        let (mut time, mut turbulence) = (case.physics.time, case.physics.turbulence);
        let fluid = case.physics.fluid;
        let mut fluid_choice = if fluid == Fluid::AIR {
            "air"
        } else if fluid == Fluid::WATER {
            "water"
        } else {
            "custom"
        };
        let mut custom = self.fluid_custom.clone();
        let mut apply_custom = false;
        egui::Grid::new("physics").num_columns(2).spacing([10.0, 6.0]).show(ui, |ui| {
            ui.label("Time");
            ui.horizontal(|ui| {
                ui.selectable_value(&mut time, TimeMode::Steady, "steady");
                ui.selectable_value(&mut time, TimeMode::Transient, "transient");
            });
            ui.end_row();
            ui.label("Turbulence");
            egui::ComboBox::from_id_salt("turbulence").selected_text(turbulence_name(turbulence)).show_ui(ui, |ui| {
                for t in [Turbulence::Laminar, Turbulence::KOmegaSst, Turbulence::KEpsilon] {
                    ui.selectable_value(&mut turbulence, t, turbulence_name(t));
                }
            });
            ui.end_row();
            ui.label("Fluid");
            egui::ComboBox::from_id_salt("fluid").selected_text(fluid_choice).show_ui(ui, |ui| {
                for f in ["air", "water", "custom"] {
                    ui.selectable_value(&mut fluid_choice, f, f);
                }
            });
            ui.end_row();
            if fluid_choice == "custom" {
                for (i, (label, hint)) in
                    [("Density", "1.2 kg/m3"), ("Viscosity", "1.8e-5 Pa s")].into_iter().enumerate()
                {
                    ui.label(label);
                    let r = ui.add(egui::TextEdit::singleline(&mut custom[i]).hint_text(hint).desired_width(150.0));
                    apply_custom |= r.lost_focus();
                    ui.end_row();
                }
            }
        });
        let was_custom = fluid != Fluid::AIR && fluid != Fluid::WATER;
        self.fluid_custom = custom.clone();
        if time != case.physics.time {
            let v = if time == TimeMode::Steady { "steady" } else { "transient" };
            self.commit("physics", |f| f.set_value(&["physics", "time"], v));
        } else if turbulence != case.physics.turbulence {
            self.commit("physics", |f| f.set_value(&["physics", "turbulence"], turbulence_name(turbulence)));
        } else if fluid_choice != "custom" && (was_custom || (fluid_choice == "air") != (fluid == Fluid::AIR)) {
            self.commit("physics", |f| f.set_value(&["physics", "fluid"], fluid_choice));
        } else if fluid_choice == "custom" && apply_custom && !custom[0].is_empty() && !custom[1].is_empty() {
            let mut t = InlineTable::new();
            for (k, v) in [("density", &custom[0]), ("viscosity", &custom[1])] {
                match v.parse::<f64>() {
                    Ok(x) => t.insert(k, x.into()),
                    Err(_) => t.insert(k, v.as_str().into()),
                };
            }
            self.commit("physics", |f| f.set_value(&["physics", "fluid"], t));
        }
        if let Some((what, msg)) = &self.error
            && what == "physics"
        {
            ui.label(RichText::new(msg).small().color(ERROR));
        }
    }

    fn run_section(&mut self, ui: &mut egui::Ui) {
        Self::heading(ui, "Run");
        self.field_rows(ui, RUN_FIELDS, "run");
    }

    fn forces_section(&mut self, ui: &mut egui::Ui) {
        let Some(p) = &self.project else { return };
        if p.case().forces.is_empty() {
            return;
        }
        Self::heading(ui, "Forces");
        for (name, f) in &p.case().forces {
            ui.label(RichText::new(format!("{name}  ·  {}", f.patches.join(", "))).small().color(DIM));
            if let Some(s) = self.force_summaries.iter().find(|s| &s.name == name) {
                ui.label(
                    RichText::new(format!(
                        "Cd {:.4}  (mean {:.4} over the last third)\nCl {:.4}  (mean {:.4})",
                        s.cd, s.cd_mean, s.cl, s.cl_mean
                    ))
                    .monospace(),
                );
            }
        }
    }

    // ---- console

    fn console(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            for (t, label) in [(Tab::Residuals, "Residuals"), (Tab::Forces, "Forces"), (Tab::Log, "Log")] {
                ui.selectable_value(&mut self.tab, t, label);
            }
            if let Some(last) = self.residuals.last() {
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let res: Vec<String> = last.residuals.iter().map(|(f, r)| format!("{f} {r:.1e}")).collect();
                    ui.label(
                        RichText::new(format!("time {}   {}", last.time, res.join("  ")))
                            .small()
                            .monospace()
                            .color(DIM),
                    );
                });
            }
        });
        ui.separator();
        match self.tab {
            Tab::Residuals => {
                let mut series: Vec<(String, Vec<[f64; 2]>)> = Vec::new();
                for step in &self.residuals {
                    let Ok(t) = step.time.parse::<f64>() else { continue };
                    for (field, r) in &step.residuals {
                        if *r <= 0.0 {
                            continue;
                        }
                        let i = match series.iter().position(|(f, _)| f == field) {
                            Some(i) => i,
                            None => {
                                series.push((field.clone(), Vec::new()));
                                series.len() - 1
                            }
                        };
                        series[i].1.push([t, r.log10()]);
                    }
                }
                Plot::new("residuals").legend(Legend::default()).y_axis_label("log10 initial residual").show(
                    ui,
                    |plot| {
                        for (field, points) in series {
                            plot.line(Line::new(field, PlotPoints::from(points)));
                        }
                    },
                );
            }
            Tab::Forces => {
                Plot::new("forces").legend(Legend::default()).show(ui, |plot| {
                    for (name, h) in &self.force_histories {
                        for col in ["Cd", "Cl"] {
                            if let Some(v) = h.column(col) {
                                let pts: Vec<[f64; 2]> = h.rows.iter().zip(v).map(|((t, _), y)| [*t, y]).collect();
                                plot.line(Line::new(format!("{name} {col}"), PlotPoints::from(pts)));
                            }
                        }
                    }
                });
            }
            Tab::Log => {
                egui::ScrollArea::vertical().stick_to_bottom(true).auto_shrink([false, false]).show(ui, |ui| {
                    for l in &self.log {
                        ui.label(RichText::new(l).monospace().size(11.5));
                    }
                });
            }
        }
    }

    // ---- view

    fn view(&mut self, ui: &mut egui::Ui, frame: &eframe::Frame) {
        // The scene is taken out while it is drawn, so the rest of `self`
        // stays free to change.
        let (Some(rs), Some(scene)) = (frame.wgpu_render_state(), self.scene.take()) else {
            ui.centered_and_justified(|ui| ui.label(RichText::new("no geometry to show").color(DIM)));
            return;
        };
        let colors: Vec<[f32; 4]> = scene
            .part_names
            .iter()
            .enumerate()
            .map(|(i, name)| {
                let mut c = self.part_color(name);
                if self.selected.as_deref() == Some(name.as_str()) {
                    c = theme::lighten(theme::mix(c, ACCENT, 0.55), 0.1);
                } else if self.hovered == Some(i) {
                    c = theme::lighten(c, 0.2);
                }
                let [r, g, b] = theme::linear(c);
                let a = match self.show.get(i) {
                    Some(Show::Hidden) => 0.0,
                    Some(Show::FarSide) => 0.5,
                    _ => 1.0,
                };
                [r, g, b, a]
            })
            .collect();
        let rect = ui.available_rect_before_wrap();
        if let Some(viewport) = &mut self.viewport {
            if !self.uploaded {
                viewport.set_scene(rs, &scene);
                self.uploaded = true;
            }
            let interaction = viewport.show(ui, rs, &scene, &colors, &self.show);
            self.hovered = interaction.hovered;
            match interaction.clicked {
                Some(Some(part)) => self.select(&scene.part_names[part]),
                Some(None) => {
                    self.selected = None;
                    self.bc = None;
                }
                None => {}
            }
        }
        // Overlays: what is under the mouse, and how to move.
        let painter = ui.painter_at(rect);
        if let Some(i) = self.hovered {
            let name = &scene.part_names[i];
            let kind = self.boundary_of(name).map_or("no condition", boundary_name);
            painter.text(
                rect.left_top() + egui::vec2(14.0, 12.0),
                egui::Align2::LEFT_TOP,
                format!("{name}  ·  {kind}"),
                egui::FontId::proportional(13.0),
                Color32::from_rgb(220, 224, 230),
            );
        }
        painter.text(
            rect.left_bottom() + egui::vec2(14.0, -12.0),
            egui::Align2::LEFT_BOTTOM,
            "drag to turn · right-drag to move · scroll to zoom · double-click to fit",
            egui::FontId::proportional(11.5),
            DIM,
        );
        self.scene = Some(scene);
    }
}

impl BcEdit {
    /// The table this condition is written as.
    fn entries(&self) -> Vec<(&'static str, Value)> {
        let value = |s: &str| -> Value { s.trim().parse::<f64>().map_or_else(|_| s.trim().into(), Value::from) };
        let mut out: Vec<(&'static str, Value)> = vec![("type", self.kind.as_str().into())];
        let mut put = |k: &'static str, s: &str| {
            if !s.trim().is_empty() {
                out.push((k, value(s)));
            }
        };
        match self.kind.as_str() {
            "velocity-inlet" => {
                if self.by_flow_rate {
                    put("flow_rate", &self.flow_rate);
                } else {
                    put("velocity", &self.velocity);
                }
                let mut t = InlineTable::new();
                for (k, s) in [("intensity", &self.intensity), ("length_scale", &self.length)] {
                    if !s.trim().is_empty() {
                        t.insert(k, value(s));
                    }
                }
                if !t.is_empty() {
                    out.push(("turbulence", Value::InlineTable(t)));
                }
            }
            "pressure-outlet" => put("pressure", &self.pressure),
            "freestream" => {
                put("velocity", &self.velocity);
                put("pressure", &self.pressure);
            }
            _ => {}
        }
        out
    }
}

fn boundary_name(b: &Boundary) -> &'static str {
    match b {
        Boundary::Wall => "wall",
        Boundary::Slip => "slip",
        Boundary::Symmetry => "symmetry",
        Boundary::VelocityInlet { .. } => "velocity-inlet",
        Boundary::PressureOutlet { .. } => "pressure-outlet",
        Boundary::Freestream { .. } => "freestream",
    }
}

fn turbulence_name(t: Turbulence) -> &'static str {
    match t {
        Turbulence::Laminar => "laminar",
        Turbulence::KOmegaSst => "kOmegaSST",
        Turbulence::KEpsilon => "kEpsilon",
    }
}

fn thousands(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push('\u{2009}');
        }
        out.push(c);
    }
    out
}

impl eframe::App for App {
    fn update(&mut self, ctx: &egui::Context, frame: &mut eframe::Frame) {
        self.poll(ctx);
        let bar = egui::Frame::new().fill(Color32::from_rgb(17, 19, 23)).inner_margin(egui::Margin::symmetric(14, 6));
        egui::TopBottomPanel::top("bar").exact_height(44.0).frame(bar).show(ctx, |ui| self.top_bar(ui));
        egui::SidePanel::left("case")
            .resizable(true)
            .default_width(340.0)
            .frame(egui::Frame::new().fill(theme_panel()).inner_margin(egui::Margin::symmetric(14, 8)))
            .show(ctx, |ui| self.side_panel(ui));
        egui::TopBottomPanel::bottom("console")
            .resizable(true)
            .default_height(220.0)
            .frame(egui::Frame::new().fill(theme_panel()).inner_margin(egui::Margin::symmetric(12, 8)))
            .show(ctx, |ui| self.console(ui));
        egui::CentralPanel::default().frame(egui::Frame::new()).show(ctx, |ui| self.view(ui, frame));
    }
}

fn theme_panel() -> Color32 {
    Color32::from_rgb(24, 26, 32)
}
