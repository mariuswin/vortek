//! The window: the steps at the top, the case on the left, the 3D view in
//! the middle, residuals, log and forces below.
//!
//! The case file is the truth. Every change made here goes into
//! `case.toml` at once, through the case model, which keeps comments and
//! refuses what is not valid; changes made to the file elsewhere are read
//! back within a second.
//!
//! The window talks to the engine only through the protocol
//! (`vortek-protocol`): commands out, events in. On the desktop the engine
//! runs in the same process (`vortek_service::Local`); in the browser it
//! will be `vortek serve`, over a WebSocket.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{Receiver, Sender, channel};
use std::time::{Duration, Instant};

use eframe::egui::{self, Color32, RichText};
use egui_plot::{Legend, Line, Plot, PlotPoints};
use toml_edit::{InlineTable, Value};
use vortek_case::{Around, Boundary, CaseError, CaseFile, Fluid, Inflow, TimeMode, Turbulence, WallTreatment};
use vortek_protocol::{Command, Connection, Event, GeometryFile, Job, Results, State, Step};

use crate::scene::{Scene, Show};
use crate::theme::{self, ACCENT, DIM, ERROR, GOOD, WARN};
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
    Field { keys: &["mesh", "first_layer_height"], label: "First layer", hint: "from the cells", integer: false },
    Field { keys: &["mesh", "layers"], label: "Layers", hint: "wall treatment: 7 or 40", integer: true },
    Field { keys: &["mesh", "layer_growth"], label: "Growth", hint: "1.2", integer: false },
    Field { keys: &["mesh", "max_cell_size"], label: "Largest cell", hint: "1/16 of the domain", integer: false },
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

/// A case being made: its folder, its geometry, the flow.
struct NewCase {
    folder: String,
    files: Vec<PathBuf>,
    around: bool,
    factor: String,
    error: Option<String>,
    /// The `create` sent and not answered yet.
    sent: Option<u64>,
    /// A path being typed, to add without a file dialog.
    typed: String,
}

/// What a file dialog came back with.
enum Picked {
    Geometry(Vec<PathBuf>),
    Folder(PathBuf),
    Open(PathBuf),
    /// There was no dialog to show, and why.
    Failed(String),
}

/// Whether files dropped on the window arrive: not under Wayland, where
/// the window system library does not pass them on yet.
fn drops_arrive() -> bool {
    !cfg!(target_os = "linux") || std::env::var_os("WAYLAND_DISPLAY").is_none()
}

/// The job going on, as the window shows it.
struct Working {
    job: Job,
    stage: String,
    started: Instant,
}

pub struct App {
    dir: PathBuf,
    connection: Box<dyn Connection>,
    /// The case as the engine last said, and its file read with the case
    /// model.
    state: Option<State>,
    file: Option<CaseFile>,
    scene: Option<Scene>,
    uploaded: bool,
    viewport: Option<Viewport>,
    selected: Option<String>,
    hovered: Option<usize>,
    /// How each part of the scene is drawn.
    show: Vec<Show>,
    job: Option<Working>,
    last: Option<Result<String, String>>,
    log: Vec<String>,
    residuals: Vec<Step>,
    results: Results,
    tab: Tab,
    text: HashMap<&'static str, String>,
    error: Option<(String, String)>,
    /// Edits sent, by request: what they were about, for their errors.
    pending: HashMap<u64, String>,
    bc: Option<BcEdit>,
    fluid_custom: [String; 2],
    /// The last `open` sent, until it is answered.
    opening: Option<u64>,
    new_case: Option<NewCase>,
    /// File dialogs run on threads of their own and answer here.
    picks: (Sender<Picked>, Receiver<Picked>),
    /// A case folder being typed, when there was no dialog to pick it.
    open_typed: Option<String>,
}

impl App {
    pub fn new(cc: &eframe::CreationContext<'_>, dir: PathBuf) -> App {
        Self::with_connection(cc, dir, Box::new(vortek_service::Local::new()))
    }

    /// The window on a case, talking to the engine through `connection`.
    pub fn with_connection(cc: &eframe::CreationContext<'_>, dir: PathBuf, mut connection: Box<dyn Connection>) -> App {
        theme::apply(&cc.egui_ctx);
        let viewport = cc.wgpu_render_state.as_ref().map(Viewport::new);
        let absolute = std::path::absolute(&dir).unwrap_or_else(|_| dir.clone());
        let opening = Some(connection.send(Command::Open { dir: absolute.display().to_string() }));
        App {
            dir: absolute,
            connection,
            state: None,
            file: None,
            scene: None,
            uploaded: false,
            viewport,
            selected: None,
            hovered: None,
            show: Vec::new(),
            job: None,
            last: None,
            log: Vec::new(),
            residuals: Vec::new(),
            results: Results::default(),
            tab: Tab::Residuals,
            text: HashMap::new(),
            error: None,
            pending: HashMap::new(),
            bc: None,
            fluid_custom: [String::new(), String::new()],
            opening,
            new_case: None,
            picks: channel(),
            open_typed: None,
        }
    }

    /// Waits until the case and its geometry have come in (for pictures
    /// taken without a window).
    pub fn wait_loaded(&mut self, timeout: Duration) {
        let t = Instant::now();
        while t.elapsed() < timeout {
            self.take_events();
            if self.new_case.is_some()
                || self.state.is_some()
                    && (self.scene.is_some() || self.state.as_ref().is_some_and(|s| s.problem.is_some()))
            {
                return;
            }
            std::thread::sleep(Duration::from_millis(20));
        }
    }

    /// Selects a part by name, as a click on it would.
    pub fn select(&mut self, part: &str) {
        self.selected = Some(part.to_owned());
        self.bc = None;
    }

    /// A new state of the case: its file read, the fields filled.
    fn apply_state(&mut self, state: State) {
        if self.state.as_ref().is_some_and(|s| s.dir != state.dir) {
            // Another case: nothing of the last one stays.
            self.selected = None;
            self.scene = None;
            self.log.clear();
            self.residuals.clear();
            self.results = Results::default();
            self.last = None;
        }
        self.text.clear();
        self.bc = None;
        self.file = CaseFile::parse(&state.text).ok();
        if let Some(f) = &self.file {
            for field in MESH_FIELDS.iter().chain(RUN_FIELDS) {
                self.text.insert(field.label, f.raw_value(field.keys).unwrap_or_default());
            }
            self.fluid_custom = [
                f.raw_value(&["physics", "fluid", "density"]).unwrap_or_default(),
                f.raw_value(&["physics", "fluid", "viscosity"]).unwrap_or_default(),
            ];
        }
        self.state = Some(state);
    }

    /// Applies a change to the case file, here first (so that it shows at
    /// once and errors come without a round trip), then sends the file to
    /// the engine, which writes it.
    fn commit(&mut self, what: &str, change: impl FnOnce(&mut CaseFile) -> Result<(), CaseError>) {
        let (Some(file), Some(state)) = (&self.file, &self.state) else { return };
        let mut file = file.clone();
        match change(&mut file) {
            Ok(()) => {
                self.error = None;
                let id = self
                    .connection
                    .send(Command::Replace { base: Some(state.revision.clone()), text: file.to_string() });
                self.pending.insert(id, what.to_owned());
                self.file = Some(file);
            }
            Err(e) => self.error = Some((what.to_owned(), e.message)),
        }
    }

    fn start(&mut self, job: Job) {
        self.log.clear();
        if matches!(job, Job::Run | Job::Refine { .. }) {
            self.residuals.clear();
        }
        self.last = None;
        self.connection.send(Command::Start { job });
    }

    /// What came from the engine since the last frame.
    fn take_events(&mut self) {
        for m in self.connection.poll() {
            match m.event {
                Event::State(s) => {
                    if let Some(id) = m.reply_to {
                        self.pending.remove(&id);
                        if self.opening == Some(id) || self.new_case.as_ref().is_some_and(|n| n.sent == Some(id)) {
                            self.opening = None;
                            self.new_case = None;
                        }
                    }
                    self.dir = PathBuf::from(&s.dir);
                    self.apply_state(s);
                }
                Event::Geometry(g) => {
                    let changed = self
                        .scene
                        .as_ref()
                        .is_none_or(|s| s.part_names != g.parts || s.corners.len() != g.triangles.len());
                    if changed {
                        let scene = Scene::new(&g);
                        self.show = scene.default_show();
                        self.scene = Some(scene);
                        self.uploaded = false;
                    }
                }
                Event::Results(r) => {
                    // While a run goes on its steps come one by one.
                    if self.job.is_none() {
                        self.residuals = r.steps.clone();
                    }
                    self.results = r;
                }
                Event::Rejected { reason } if m.reply_to.is_some() && m.reply_to == self.opening => {
                    self.opening = None;
                    if self.state.is_none() {
                        // Nothing open, nothing to open here: make one.
                        self.new_case = Some(self.blank_case());
                    } else {
                        self.last = Some(Err(reason));
                    }
                }
                Event::Rejected { reason }
                    if m.reply_to.is_some() && self.new_case.as_ref().is_some_and(|n| n.sent == m.reply_to) =>
                {
                    if let Some(n) = &mut self.new_case {
                        n.sent = None;
                        n.error = Some(reason);
                    }
                }
                Event::Rejected { reason } => match m.reply_to.and_then(|id| self.pending.remove(&id)) {
                    Some(what) => {
                        self.error = Some((what, reason));
                        // The file as the engine has it.
                        self.connection.send(Command::GetState);
                    }
                    None => self.log.push(format!("error: {reason}")),
                },
                Event::JobStarted { job } => {
                    self.job = Some(Working { job, stage: String::new(), started: Instant::now() })
                }
                Event::JobStage { stage } => {
                    if let Some(w) = &mut self.job {
                        w.stage = stage;
                    }
                }
                Event::JobLog { line } => self.log.push(line),
                Event::JobProgress { step } => self.residuals.push(step),
                Event::JobFinished { ok, summary, .. } => {
                    if !ok {
                        self.log.push(format!("error: {summary}"));
                    }
                    self.last = Some(if ok { Ok(summary) } else { Err(summary) });
                    self.job = None;
                }
            }
        }
        if self.log.len() > 5000 {
            self.log.drain(..self.log.len() - 5000);
        }
    }

    fn poll(&mut self, ctx: &egui::Context) {
        self.take_events();
        while let Ok(p) = self.picks.1.try_recv() {
            match p {
                Picked::Geometry(files) => self.add_geometry(files),
                Picked::Folder(dir) => {
                    if let Some(n) = &mut self.new_case {
                        n.folder = dir.display().to_string();
                    }
                }
                Picked::Open(dir) => self.open(&dir),
                Picked::Failed(why) => match &mut self.new_case {
                    Some(n) => n.error = Some(why),
                    None => {
                        self.last = Some(Err(why));
                        self.open_typed = Some(String::new());
                    }
                },
            }
        }
        // Files dropped on the window go into a new case.
        let dropped: Vec<PathBuf> = ctx.input(|i| i.raw.dropped_files.iter().filter_map(|f| f.path.clone()).collect());
        if !dropped.is_empty() {
            self.add_geometry(dropped);
        }
        // The engine tells about changes as they happen; look again soon.
        ctx.request_repaint_after(Duration::from_millis(if self.job.is_some() { 100 } else { 250 }));
    }

    fn open(&mut self, dir: &Path) {
        self.opening = Some(self.connection.send(Command::Open { dir: dir.display().to_string() }));
    }

    /// The form for a new case, as it starts. With no case open, in the
    /// folder the window was opened on if that is free.
    fn blank_case(&self) -> NewCase {
        let free = self.state.is_none() && std::fs::read_dir(&self.dir).map_or(true, |mut d| d.next().is_none());
        NewCase {
            folder: if free { self.dir.display().to_string() } else { String::new() },
            files: Vec::new(),
            around: false,
            factor: "4".into(),
            error: None,
            sent: None,
            typed: String::new(),
        }
    }

    fn add_geometry(&mut self, files: Vec<PathBuf>) {
        if self.new_case.is_none() {
            self.new_case = Some(self.blank_case());
        }
        let base =
            if self.state.is_none() { self.dir.clone() } else { self.dir.parent().unwrap_or(&self.dir).to_path_buf() };
        let n = self.new_case.as_mut().expect("made above");
        if n.folder.is_empty()
            && let Some(stem) = files.first().and_then(|f| f.file_stem())
        {
            let stem = Path::new(stem).file_stem().unwrap_or(stem); // body.stl.gz
            n.folder = base.join(stem).display().to_string();
        }
        for f in files {
            if !n.files.contains(&f) {
                n.files.push(f);
            }
        }
        n.error = None;
    }

    /// A file dialog, on a thread of its own so that the window goes on
    /// drawing; the answer comes through `picks`, a cancel not at all.
    fn pick(&self, what: fn() -> Result<Option<Picked>, String>) {
        let to = self.picks.0.clone();
        std::thread::spawn(move || {
            let picked = match what() {
                Ok(p) => p,
                Err(why) => Some(Picked::Failed(why)),
            };
            if let Some(p) = picked {
                let _ = to.send(p);
            }
        });
    }

    /// Every part: those of the geometry, then the box's sides.
    fn parts(&self) -> Vec<String> {
        self.state.as_ref().map(|s| s.parts.clone()).unwrap_or_default()
    }

    fn boundary_of(&self, part: &str) -> Option<&Boundary> {
        self.file.as_ref()?.case().boundary_for(part).map(|(_, b)| b)
    }

    fn part_color(&self, part: &str) -> Color32 {
        theme::boundary_color(self.boundary_of(part))
    }

    // ---- top bar

    fn top_bar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal_centered(|ui| {
            ui.label(RichText::new("vortek").color(ACCENT).strong().size(17.0));
            ui.add_space(6.0);
            let name = self.state.as_ref().map_or_else(|| self.dir.display().to_string(), |s| s.name.clone());
            ui.label(RichText::new(name).color(DIM));
            ui.add_space(8.0);
            let free = self.job.is_none() && self.new_case.as_ref().is_none_or(|n| n.sent.is_none());
            let new = egui::Button::new("New case").selected(self.new_case.is_some());
            if ui.add_enabled(free, new).clicked() && self.new_case.is_none() {
                self.new_case = Some(self.blank_case());
            }
            if ui.add_enabled(free, egui::Button::new("Open case")).clicked() {
                self.pick(|| Ok(crate::dialog::folder("Open a case folder")?.map(Picked::Open)));
            }
            if let Some(typed) = &mut self.open_typed {
                let edit = ui.add(egui::TextEdit::singleline(typed).hint_text("case folder").desired_width(220.0));
                let enter = edit.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                if (ui.button("Open").clicked() || enter) && !typed.trim().is_empty() {
                    let dir = PathBuf::from(typed.trim());
                    self.open_typed = None;
                    self.last = None;
                    self.open(&dir);
                }
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let idle = self.job.is_none() && self.file.is_some() && self.new_case.is_none();
                if let Some(job) = &self.job {
                    if ui.button("Stop").clicked() {
                        self.connection.send(Command::Stop);
                    }
                    let mut status = format!("{} {:.0} s", job.job.doing(), job.started.elapsed().as_secs_f32());
                    if !job.stage.is_empty() {
                        status = format!(
                            "{} · {} · {:.0} s",
                            job.job.doing(),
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
                let refine = Job::Refine { factor: 2.0, yplus: None, map: true, then_run: true };
                for (label, job) in [
                    ("Refine", refine),
                    ("Run", Job::Run),
                    ("Set up", Job::Setup { force: false }),
                    ("Mesh", Job::Mesh),
                ] {
                    let button = egui::Button::new(label).min_size(egui::vec2(64.0, 26.0));
                    if ui.add_enabled(idle, button).clicked() {
                        self.start(job);
                    }
                }
            });
        });
    }

    // ---- side panel

    fn side_panel(&mut self, ui: &mut egui::Ui) {
        if self.new_case.is_some() {
            egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| self.new_case_form(ui));
            return;
        }
        if self.state.is_none() {
            ui.add_space(8.0);
            ui.label(RichText::new("opening the case…").color(DIM));
            return;
        }
        if let Some(problem) = self.state.as_ref().and_then(|s| s.problem.clone()) {
            ui.add_space(8.0);
            ui.label(RichText::new(problem).color(ERROR));
        }
        if self.file.is_none() {
            ui.label(RichText::new("Fix case.toml, or start a new case.").color(DIM));
            return;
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

    fn new_case_form(&mut self, ui: &mut egui::Ui) {
        Self::heading(ui, "New case");
        let can_cancel = self.state.is_some();
        let Some(n) = &mut self.new_case else { return };
        let mut pick_folder = false;
        let mut pick_geometry = false;
        let mut typed_file = None;
        let mut remove = None;
        egui::Grid::new("new-case").num_columns(2).spacing([10.0, 8.0]).show(ui, |ui| {
            ui.label("Folder");
            ui.horizontal(|ui| {
                ui.add(
                    egui::TextEdit::singleline(&mut n.folder).hint_text("made if it is not there").desired_width(190.0),
                );
                pick_folder = ui.button("…").on_hover_text("Choose a folder").clicked();
            });
            ui.end_row();
            ui.label("Geometry");
            ui.vertical(|ui| {
                for (i, f) in n.files.iter().enumerate() {
                    ui.horizontal(|ui| {
                        let name =
                            f.file_name().map_or_else(|| f.display().to_string(), |s| s.to_string_lossy().into_owned());
                        ui.label(name).on_hover_text(f.display().to_string());
                        if ui.small_button("×").on_hover_text("Leave it out").clicked() {
                            remove = Some(i);
                        }
                    });
                }
                pick_geometry = ui.button("Add STL files…").clicked();
                ui.horizontal(|ui| {
                    let edit = ui.add(
                        egui::TextEdit::singleline(&mut n.typed).hint_text("or a path to one").desired_width(150.0),
                    );
                    let enter = edit.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                    if (ui.button("Add").clicked() || enter) && !n.typed.trim().is_empty() {
                        let path = PathBuf::from(n.typed.trim());
                        if path.is_file() {
                            typed_file = Some(path);
                            n.typed.clear();
                        } else {
                            n.error = Some(format!("{} is not a file", path.display()));
                        }
                    }
                });
                if drops_arrive() {
                    ui.label(RichText::new("or drop them on the window").small().color(DIM));
                }
            });
            ui.end_row();
            ui.label("Flow");
            ui.vertical(|ui| {
                ui.radio_value(&mut n.around, false, "inside the geometry");
                ui.horizontal(|ui| {
                    ui.radio_value(&mut n.around, true, "round it, in a box");
                    ui.add_enabled(n.around, egui::TextEdit::singleline(&mut n.factor).desired_width(30.0));
                    ui.label("times its size");
                });
            });
            ui.end_row();
        });
        let help = if n.around {
            "The geometry is a body in the flow. The box's sides become the patches box_xmin … box_zmax: \
             inlet at xmin, outlet at xmax, slip walls elsewhere, to start with."
        } else {
            "The geometry is the closed fluid volume: a duct, a manifold. Its inlets and outlets are \
             solids of their own (in one STL or in files of their own), so they can get conditions."
        };
        ui.label(RichText::new(help).small().color(DIM));
        if let Some(i) = remove {
            n.files.remove(i);
        }
        let factor = n.factor.trim().parse::<f64>().ok().filter(|f| *f > 1.0);
        let ready = !n.files.is_empty() && !n.folder.trim().is_empty() && (!n.around || factor.is_some());
        ui.add_space(6.0);
        let mut cancel = false;
        ui.horizontal(|ui| {
            let create = egui::Button::new(RichText::new("Create case").color(Color32::BLACK)).fill(ACCENT);
            if ui.add_enabled(ready && n.sent.is_none(), create).clicked() {
                let folder = std::path::absolute(n.folder.trim()).unwrap_or_else(|_| PathBuf::from(n.folder.trim()));
                n.error = None;
                n.sent = Some(self.connection.send(Command::Create {
                    dir: folder.display().to_string(),
                    files: n.files.iter().map(|f| GeometryFile::at(f)).collect(),
                    around: if n.around { factor } else { None },
                }));
            }
            if n.sent.is_some() {
                ui.spinner();
            }
            cancel = can_cancel && ui.button("Cancel").clicked();
        });
        if n.around && factor.is_none() {
            ui.label(
                RichText::new("the box has to be larger than the geometry: a factor above 1").small().color(ERROR),
            );
        }
        if let Some(e) = &n.error {
            ui.label(RichText::new(e).small().color(ERROR));
        }
        if cancel {
            self.new_case = None;
        }
        if let Some(f) = typed_file {
            self.add_geometry(vec![f]);
        }
        if pick_folder {
            self.pick(|| Ok(crate::dialog::folder("Folder for the new case")?.map(Picked::Folder)));
        }
        if pick_geometry {
            self.pick(|| Ok(crate::dialog::geometry()?.map(Picked::Geometry)));
        }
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
        if let Some(f) = &self.file
            && let Some(around) = &f.case().domain.around
        {
            let text = match around {
                Around::Factor(f) => format!("flow round the geometry, in a box {f} times its size"),
                Around::Box { .. } => "flow round the geometry, in a box".to_owned(),
            };
            ui.label(RichText::new(text).small().color(DIM));
        }
    }

    fn bc_edit_for(&self, part: &str) -> BcEdit {
        let p = self.file.as_ref().expect("a case is open");
        let found = p.case().boundary_for(part);
        let source = found.map(|(k, _)| k.to_owned());
        let raw = |field: &[&str]| -> String {
            let Some(key) = &source else { return String::new() };
            let mut keys = vec!["boundary", key.as_str()];
            keys.extend_from_slice(field);
            p.raw_value(&keys).unwrap_or_default()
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
        self.layers_toggle(ui, &part);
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

    /// Whether the part gets prism layers. The default (the walls) is kept
    /// as long as the choice matches it; otherwise `layers_on` lists the
    /// parts.
    fn layers_toggle(&mut self, ui: &mut egui::Ui, part: &str) {
        let Some(case) = self.file.as_ref().map(|f| f.case().clone()) else { return };
        let mut on = case.has_layers(part);
        let tip = "Prism layers on this part. Default: the parts with a wall condition.";
        if !ui.checkbox(&mut on, "Prism layers").on_hover_text(tip).changed() {
            return;
        }
        let parts = self.parts();
        let list: Vec<&str> = parts
            .iter()
            .filter(|p| if p.as_str() == part { on } else { case.has_layers(p) })
            .map(|p| p.as_str())
            .collect();
        let mut default = case.clone();
        default.mesh.layers_on = None;
        let as_default = parts.iter().all(|p| list.contains(&p.as_str()) == default.has_layers(p));
        let array: toml_edit::Array = list.into_iter().collect();
        self.commit("layers", |f| {
            if as_default {
                f.remove_value(&["mesh", "layers_on"]).map(|_| ())
            } else {
                f.set_value(&["mesh", "layers_on"], array)
            }
        });
        if let Some((what, msg)) = &self.error
            && what == "layers"
        {
            ui.label(RichText::new(msg).small().color(ERROR));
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
            let p = self.file.as_ref().expect("a case is open");
            if p.raw_value(f.keys).unwrap_or_default() == value {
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
        let Some(state) = &self.state else { return };
        if !state.sizes.is_empty() {
            egui::Grid::new("sizes").num_columns(2).spacing([10.0, 2.0]).show(ui, |ui| {
                for (k, v) in &state.sizes {
                    ui.label(RichText::new(k).small().color(DIM));
                    ui.label(RichText::new(length(*v)).small().monospace());
                    ui.end_row();
                }
            });
            if let Some(w) = &state.sizes_warning {
                ui.label(RichText::new(w).small().color(WARN));
            }
        } else if let Some(e) = &state.sizes_problem {
            ui.label(RichText::new(e).small().color(ERROR));
        }
        if let Some(n) = state.cells {
            ui.label(RichText::new(format!("meshed: {} cells", thousands(n))).small().color(GOOD));
        }
    }

    fn physics_section(&mut self, ui: &mut egui::Ui) {
        Self::heading(ui, "Physics");
        let Some(p) = &self.file else { return };
        let case = p.case().clone();
        let (mut time, mut turbulence) = (case.physics.time, case.physics.turbulence);
        let mut wall_treatment = case.physics.wall_treatment;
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
            ui.label("Wall");
            egui::ComboBox::from_id_salt("wall").selected_text(wall_name(wall_treatment)).show_ui(ui, |ui| {
                for w in [WallTreatment::WallFunctions, WallTreatment::WallResolved] {
                    ui.selectable_value(&mut wall_treatment, w, wall_name(w))
                        .on_hover_text(if w == WallTreatment::WallFunctions {
                            "Wall functions; the layers reach into the log region, y+ ~ 60"
                        } else {
                            "Resolve the boundary layer; y+ ~ 1 at the first layer, 40 of them"
                        });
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
        } else if wall_treatment != case.physics.wall_treatment {
            self.commit("physics", |f| f.set_value(&["physics", "wall_treatment"], wall_name(wall_treatment)));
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
        let Some(p) = &self.file else { return };
        if p.case().forces.is_empty() {
            return;
        }
        Self::heading(ui, "Forces");
        for (name, f) in &p.case().forces {
            ui.label(RichText::new(format!("{name}  ·  {}", f.patches.join(", "))).small().color(DIM));
            if let Some(s) = self.results.forces.iter().find(|r| &r.name == name).and_then(|r| r.summary.as_ref()) {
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
                    for f in &self.results.forces {
                        for col in ["Cd", "Cl"] {
                            if let Some(i) = f.columns.iter().position(|c| c == col) {
                                let pts: Vec<[f64; 2]> = f.rows.iter().map(|(t, v)| [*t, v[i]]).collect();
                                plot.line(Line::new(format!("{} {col}", f.name), PlotPoints::from(pts)));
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
        let hovering = ui.ctx().input(|i| !i.raw.hovered_files.is_empty());
        if self.scene.is_none() {
            ui.painter().rect_filled(ui.available_rect_before_wrap(), 0.0, Color32::BLACK);
        }
        if hovering {
            let rect = ui.available_rect_before_wrap();
            ui.painter().rect_stroke(rect.shrink(6.0), 8.0, egui::Stroke::new(2.0, ACCENT), egui::StrokeKind::Inside);
        }
        let (Some(rs), Some(scene)) = (frame.wgpu_render_state(), self.scene.take()) else {
            let text = if hovering || (self.new_case.is_some() && drops_arrive()) {
                RichText::new("Drop STL files here for a new case")
                    .color(if hovering { ACCENT } else { DIM })
                    .size(16.0)
            } else {
                RichText::new("no geometry to show").color(DIM)
            };
            ui.centered_and_justified(|ui| ui.label(text));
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

/// What the file says; also what the combo box shows.
fn wall_name(w: WallTreatment) -> &'static str {
    match w {
        WallTreatment::WallFunctions => "wall-functions",
        WallTreatment::WallResolved => "wall-resolved",
    }
}

fn turbulence_name(t: Turbulence) -> &'static str {
    match t {
        Turbulence::Laminar => "laminar",
        Turbulence::KOmegaSst => "kOmegaSST",
        Turbulence::KEpsilon => "kEpsilon",
    }
}

/// A length in metres, in mm with three significant digits (m from a
/// metre up).
fn length(m: f64) -> String {
    if m.abs() >= 1.0 {
        return format!("{m:.3} m");
    }
    let mm = m * 1e3;
    let decimals = if mm == 0.0 { 0 } else { (2 - mm.abs().log10().floor() as i32).max(0) as usize };
    format!("{mm:.decimals$} mm")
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
