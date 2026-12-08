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
use vortek_case::{Boundary, CaseError, CaseFile, Fluid, Inflow, TimeMode, Turbulence, WallTreatment};
use vortek_protocol::{Command, Connection, Cut, Event, GeometryFile, Job, MeshSurface, Results, State, Step};

use crate::scene::{Scene, Show};
use crate::theme::{self, ACCENT, DIM, ERROR, ROW_HOVER, SELECTED, TEXT, WARN};
use crate::viewport::Viewport;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Tab {
    Residuals,
    Log,
    Forces,
}

/// The kinds of condition, as the file names them and as the window does.
const BOUNDARY_KINDS: [(&str, &str); 6] = [
    ("wall", "Wall"),
    ("slip", "Slip wall"),
    ("symmetry", "Symmetry"),
    ("velocity-inlet", "Inlet"),
    ("pressure-outlet", "Outlet"),
    ("freestream", "Far field"),
];

fn kind_label(kind: &str) -> &'static str {
    BOUNDARY_KINDS.iter().find(|(k, _)| *k == kind).map_or("Choose…", |(_, l)| l)
}

/// A value in the side panel, kept in `case.toml` under `keys`.
struct Field {
    keys: &'static [&'static str],
    label: &'static str,
    /// Shown while the field is empty, when nothing better is known.
    hint: &'static str,
    tip: &'static str,
    /// Written as a number rather than a string.
    integer: bool,
}

const CELL_SIZE: Field = Field {
    keys: &["mesh", "max_cell_size"],
    label: "Cell size",
    hint: "",
    tip: "The largest cell. Near walls the cells are finer, and the layers follow them unless a first layer is given.",
    integer: false,
};
const MESH_MORE: &[Field] = &[
    Field {
        keys: &["mesh", "first_layer_height"],
        label: "First layer",
        hint: "",
        tip: "Height of the first prism layer, for the y+ you want. By default half the cell at the wall for the top layer.",
        integer: false,
    },
    Field { keys: &["mesh", "layers"], label: "Layers", hint: "", tip: "Number of prism layers.", integer: true },
    Field {
        keys: &["mesh", "layer_growth"],
        label: "Growth",
        hint: "",
        tip: "Height ratio between neighbouring layers.",
        integer: false,
    },
    Field {
        keys: &["mesh", "bare_coarsening"],
        label: "Bare walls",
        hint: "by the box",
        tip: "Octree levels by which walls without layers are coarser: 3 makes their cells eight times larger.",
        integer: true,
    },
];
const ITERATIONS: Field = Field {
    keys: &["run", "iterations"],
    label: "Iterations",
    hint: "2000",
    tip: "The most iterations.",
    integer: true,
};
const END_TIME: Field = Field {
    keys: &["run", "end_time"],
    label: "End time",
    hint: "0.5 s",
    tip: "How much time to simulate.",
    integer: false,
};
const PROCESSES: Field = Field {
    keys: &["run", "processes"],
    label: "Processes",
    hint: "automatic",
    tip: "One per 50,000 cells, at most the machine's cores, unless given.",
    integer: true,
};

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
    /// A path being typed, to add without a file dialog; offered once a
    /// dialog has failed.
    typed: String,
    typing: bool,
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
    /// The log asked for, by a click on the status.
    show_log: bool,
    /// The view shows the mesh rather than the geometry.
    mesh_mode: bool,
    /// The mesh's boundary, asked for once per mesh, and whether the view
    /// has it.
    surface: Option<MeshSurface>,
    surface_asked: Option<u64>,
    surface_shown: bool,
    /// The cut: along which axis, where (0 to 1 of the mesh's extent), the
    /// last that came, the one asked for and not come yet, whether to ask
    /// again when it comes (one at a time, the latest), and whether the
    /// view has it.
    cut_axis: Option<usize>,
    cut_at: f32,
    cut: Option<Cut>,
    cut_asked: Option<u64>,
    cut_again: bool,
    cut_shown: bool,
    /// The bad face shown, of `surface.bad`; and one to show once the
    /// surface comes.
    spot: Option<usize>,
    spot_wanted: bool,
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
            show_log: false,
            mesh_mode: false,
            surface: None,
            surface_asked: None,
            surface_shown: false,
            cut_axis: None,
            cut_at: 0.5,
            cut: None,
            cut_asked: None,
            cut_again: false,
            cut_shown: false,
            spot: None,
            spot_wanted: false,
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

    /// Shows the mesh, cut along `axis` at `at` (0 to 1 of its extent), as
    /// the controls over the view would, and waits until it has come (for
    /// pictures taken without a window).
    pub fn show_mesh(&mut self, axis: Option<usize>, at: f32, timeout: Duration) {
        self.mesh_mode = true;
        (self.cut_axis, self.cut_at) = (axis, at);
        self.ask_mesh();
        self.wait_mesh(timeout);
    }

    /// Shows the next bad face, as the button in the panel would, and waits.
    pub fn show_next_bad_face(&mut self, timeout: Duration) {
        self.show_spot(self.spot.map_or(0, |i| i + 1));
        self.wait_mesh(timeout);
    }

    fn wait_mesh(&mut self, timeout: Duration) {
        let t = Instant::now();
        while t.elapsed() < timeout {
            self.take_events();
            let surface = self.surface.is_some() && !self.spot_wanted;
            let cut = self.cut_axis.is_none() || (self.cut.is_some() && self.cut_asked.is_none());
            if surface && cut {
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
            self.forget_mesh();
            self.mesh_mode = false;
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
            for field in MESH_MORE.iter().chain([&CELL_SIZE, &ITERATIONS, &END_TIME, &PROCESSES]) {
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
                Event::Mesh(surface) => {
                    self.surface = Some(surface);
                    self.surface_asked = None;
                    self.surface_shown = false;
                    if std::mem::take(&mut self.spot_wanted) {
                        self.show_spot(0);
                    } else {
                        self.ask_cut();
                    }
                }
                Event::Cut(cut) => {
                    if m.reply_to.is_some() && m.reply_to == self.cut_asked {
                        self.cut_asked = None;
                    }
                    self.cut = Some(cut);
                    self.cut_shown = false;
                    if self.cut_again {
                        self.ask_cut();
                    }
                }
                Event::Rejected { reason }
                    if m.reply_to.is_some() && (m.reply_to == self.surface_asked || m.reply_to == self.cut_asked) =>
                {
                    // No mesh to show after all (it is being made anew, say).
                    self.forget_mesh();
                    self.mesh_mode = false;
                    self.last = Some(Err(reason));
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
                Event::JobFinished { job: Job::Mesh | Job::Refine { .. }, ok, summary } => {
                    // A new mesh: the one shown is gone.
                    self.forget_mesh();
                    if !ok {
                        self.log.push(format!("error: {summary}"));
                    }
                    self.last = Some(if ok { Ok(summary) } else { Err(summary) });
                    self.job = None;
                }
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
                    Some(n) => {
                        n.error = Some(why);
                        n.typing = true;
                    }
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

    fn ask_mesh(&mut self) {
        if self.surface.is_none() && self.surface_asked.is_none() {
            self.surface_asked = Some(self.connection.send(Command::GetMesh));
        }
    }

    /// Asks for the cut where it is set now: at once, or when the one on
    /// its way has come.
    fn ask_cut(&mut self) {
        let (Some(axis), Some(s)) = (self.cut_axis, &self.surface) else { return };
        if self.cut_asked.is_some() {
            self.cut_again = true;
            return;
        }
        let (lo, hi) = (s.bounds.0[axis], s.bounds.1[axis]);
        let position = f64::from(lo + self.cut_at.clamp(0.0, 1.0) * (hi - lo));
        self.cut_asked = Some(self.connection.send(Command::GetCut { axis: axis as u8, position }));
        self.cut_again = false;
    }

    fn forget_mesh(&mut self) {
        (self.surface, self.surface_asked, self.surface_shown) = (None, None, false);
        (self.cut, self.cut_asked, self.cut_again, self.cut_shown) = (None, None, false, false);
        (self.spot, self.spot_wanted) = (None, false);
        if let Some(v) = &mut self.viewport {
            v.clear_mesh();
        }
    }

    /// Shows bad face `i`: the mesh, cut through it across the view, the
    /// camera on it.
    fn show_spot(&mut self, i: usize) {
        self.mesh_mode = true;
        let Some(s) = &self.surface else {
            self.spot_wanted = true;
            self.ask_mesh();
            return;
        };
        if s.bad.is_empty() {
            return;
        }
        let i = i % s.bad.len();
        let spot = glam::Vec3::from_array(s.bad[i].position);
        let (lo, hi) = (glam::Vec3::from_array(s.bounds.0), glam::Vec3::from_array(s.bounds.1));
        if let Some(cam) = self.viewport.as_mut().and_then(|v| v.camera.as_mut()) {
            let along = (cam.target - cam.eye()).abs();
            let axis = if along.x >= along.y && along.x >= along.z {
                0
            } else if along.y >= along.z {
                1
            } else {
                2
            };
            self.cut_axis = Some(axis);
            self.cut_at = (spot[axis] - lo[axis]) / (hi[axis] - lo[axis]).max(1e-30);
            cam.target = spot;
            cam.distance = cam.distance.min(0.06 * (hi - lo).length());
        }
        self.spot = Some(i);
        self.ask_cut();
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
            typing: false,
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
            let free = self.job.is_none() && self.new_case.as_ref().is_none_or(|n| n.sent.is_none());
            let title = match (&self.new_case, &self.state) {
                (Some(_), _) => "New case".to_owned(),
                (None, Some(s)) => s.name.clone(),
                (None, None) => "Vortek".to_owned(),
            };
            // The case's name is its menu, as a document's title is.
            let (mut new, mut open) = (false, false);
            ui.add_enabled_ui(free, |ui| {
                ui.menu_button(RichText::new(format!("{title}  ⏷")).strong().color(TEXT), |ui| {
                    new = ui.button("New Case…").clicked();
                    open = ui.button("Open Case…").clicked();
                    if new || open {
                        ui.close();
                    }
                });
            });
            if new && self.new_case.is_none() {
                self.new_case = Some(self.blank_case());
            }
            if open {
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
                if let Some(job) = &self.job {
                    if ui.button("Stop").clicked() {
                        self.connection.send(Command::Stop);
                    }
                    let mut status = capitalised(job.job.doing());
                    if !job.stage.is_empty() {
                        status += &format!(" · {}", job.stage);
                    }
                    status += &format!(" · {:.0} s", job.started.elapsed().as_secs_f32());
                    if ui.add(egui::Label::new(RichText::new(status).color(DIM)).sense(egui::Sense::click())).clicked()
                    {
                        self.show_log = !self.show_log;
                        self.tab = Tab::Log;
                    }
                    ui.spinner();
                    return;
                }
                if self.file.is_none() || self.new_case.is_some() {
                    return;
                }
                // The steps: the next one stands out; Refine once there is
                // a solution to refine from.
                let meshed = self.state.as_ref().is_some_and(|s| s.cells.is_some());
                let step = |label: &str, next: bool| {
                    let text = RichText::new(label).color(if next { Color32::BLACK } else { TEXT });
                    let b = egui::Button::new(text).min_size(egui::vec2(64.0, 26.0));
                    if next { b.fill(ACCENT) } else { b }
                };
                if ui.add_enabled(meshed, step("Run", meshed)).clicked() {
                    self.start(Job::Run);
                }
                if ui.add(step("Mesh", !meshed)).clicked() {
                    self.start(Job::Mesh);
                }
                if !self.residuals.is_empty()
                    && ui
                        .add(step("Refine", false))
                        .on_hover_text("A finer mesh where the solution needs it, started from it, run again")
                        .clicked()
                {
                    self.start(Job::Refine { factor: 2.0, yplus: None, map: true, then_run: true });
                }
                ui.add_space(8.0);
                if let Some(r) = &self.last {
                    let (text, color) = match r {
                        Ok(t) => (capitalised(t), DIM),
                        Err(e) => (e.lines().next().unwrap_or_default().to_owned(), ERROR),
                    };
                    let label =
                        egui::Label::new(RichText::new(text).color(color)).truncate().sense(egui::Sense::click());
                    if ui.add(label).on_hover_text("Show the log").clicked() {
                        self.show_log = !self.show_log;
                        self.tab = Tab::Log;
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
            return;
        }
        if let Some(problem) = self.state.as_ref().and_then(|s| s.problem.clone()) {
            ui.add_space(12.0);
            ui.label(RichText::new(problem).color(ERROR));
        }
        if self.file.is_none() {
            return;
        }
        egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
            self.parts_section(ui);
            self.boundary_section(ui);
            self.mesh_section(ui);
            self.physics_section(ui);
            self.run_section(ui);
            self.forces_section(ui);
        });
    }

    fn new_case_form(&mut self, ui: &mut egui::Ui) {
        ui.add_space(12.0);
        let can_cancel = self.state.is_some();
        let Some(n) = &mut self.new_case else { return };
        let mut pick_folder = false;
        let mut pick_geometry = false;
        let mut typed_file = None;
        let mut remove = None;
        egui::Grid::new("new-case").num_columns(2).spacing([12.0, 8.0]).min_col_width(84.0).show(ui, |ui| {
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
                pick_geometry = ui.button("Add STL Files…").clicked();
                // A path typed in, where there is no file dialog.
                if n.typing {
                    let edit = ui.add(
                        egui::TextEdit::singleline(&mut n.typed).hint_text("path to an STL file").desired_width(150.0),
                    );
                    if edit.lost_focus() && !n.typed.trim().is_empty() {
                        let path = PathBuf::from(n.typed.trim());
                        if path.is_file() {
                            typed_file = Some(path);
                            n.typed.clear();
                        } else {
                            n.error = Some(format!("{} is not a file", path.display()));
                        }
                    }
                }
            });
            ui.end_row();
            ui.label("Flow");
            ui.vertical(|ui| {
                ui.radio_value(&mut n.around, false, "Inside the geometry");
                ui.radio_value(&mut n.around, true, "Around it, in a box");
            });
            ui.end_row();
            if n.around {
                ui.label("Box");
                ui.horizontal(|ui| {
                    ui.add(egui::TextEdit::singleline(&mut n.factor).desired_width(36.0));
                    ui.label("times its size");
                });
                ui.end_row();
            }
            ui.label("Folder");
            ui.horizontal(|ui| {
                ui.add(egui::TextEdit::singleline(&mut n.folder).hint_text("for the case").desired_width(118.0));
                pick_folder = ui.button("…").on_hover_text("Choose a folder").clicked();
            });
            ui.end_row();
        });
        let help = if n.around {
            "A body in the flow; the box's sides become box_xmin … box_zmax."
        } else {
            "The closed fluid volume; inlets and outlets are solids of their own."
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
            let create = egui::Button::new(RichText::new("Create").color(Color32::BLACK)).fill(ACCENT);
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
        ui.add_space(16.0);
        ui.label(RichText::new(text).small().strong().color(DIM));
        ui.add_space(2.0);
    }

    /// Settings most cases leave alone, folded away.
    fn more(ui: &mut egui::Ui, id: &str, add: impl FnOnce(&mut egui::Ui)) {
        egui::CollapsingHeader::new(RichText::new("More").small().color(DIM))
            .id_salt(id)
            .default_open(false)
            .show_unindented(ui, add);
    }

    fn parts_section(&mut self, ui: &mut egui::Ui) {
        Self::heading(ui, "Parts");
        let parts = self.parts();
        let width = ui.available_width();
        let usual_show = self.scene.as_ref().map(|s| s.default_show()).unwrap_or_default();
        for part in &parts {
            let (rect, row) = ui.allocate_exact_size(egui::vec2(width, 26.0), egui::Sense::click());
            let painter = ui.painter();
            let selected = self.selected.as_deref() == Some(part.as_str());
            if selected || row.hovered() {
                painter.rect_filled(rect, 6.0, if selected { SELECTED } else { ROW_HOVER });
            }
            let color = self.part_color(part);
            let y = rect.center().y;
            painter.circle_filled(egui::pos2(rect.left() + 12.0, y), 4.0, color);
            painter.text(
                egui::pos2(rect.left() + 24.0, y),
                egui::Align2::LEFT_CENTER,
                part,
                egui::FontId::proportional(13.5),
                TEXT,
            );
            // How it is drawn: shown only while the row is hovered, or
            // when it is not drawn whole.
            let index = self.scene.as_ref().and_then(|s| s.part_names.iter().position(|n| n == part));
            let eye = egui::Rect::from_center_size(egui::pos2(rect.right() - 14.0, y), egui::vec2(20.0, 20.0));
            let show = index.map(|i| self.show[i]);
            let usual = index.and_then(|i| usual_show.get(i).copied());
            let eye_shown = index.is_some() && (row.hovered() || show != usual);
            if eye_shown {
                let on_eye = row.hover_pos().is_some_and(|p| eye.contains(p));
                let c = if on_eye { TEXT } else { DIM };
                match show {
                    Some(Show::Whole) => {
                        painter.circle_filled(eye.center(), 4.0, c);
                    }
                    Some(Show::FarSide) => {
                        painter.circle_stroke(eye.center(), 4.0, egui::Stroke::new(1.2, c));
                        painter.circle_filled(eye.center(), 1.8, c);
                    }
                    _ => {
                        painter.circle_stroke(eye.center(), 4.0, egui::Stroke::new(1.2, c));
                    }
                }
            }
            let (kind, kind_color) = match self.boundary_of(part) {
                Some(b) => (kind_label(boundary_name(b)), DIM),
                None => ("No condition", color),
            };
            painter.text(
                egui::pos2(rect.right() - 30.0, y),
                egui::Align2::RIGHT_CENTER,
                kind,
                egui::FontId::proportional(11.5),
                kind_color,
            );
            if row.clicked() {
                match (index, row.interact_pointer_pos()) {
                    (Some(i), Some(p)) if eye_shown && eye.contains(p) => {
                        self.show[i] = match self.show[i] {
                            Show::Whole => Show::Hidden,
                            Show::Hidden if self.scene.as_ref().is_some_and(|s| s.outer[i]) => Show::FarSide,
                            _ => Show::Whole,
                        };
                    }
                    _ => self.select(part),
                }
            }
        }
        if parts.iter().any(|p| self.boundary_of(p).is_none()) {
            ui.add_space(2.0);
            ui.label(RichText::new("Click a part to give it a condition.").small().color(DIM));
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
            kind: found.map_or("", |(_, b)| boundary_name(b)).to_owned(),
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
        }
    }

    /// The selected part's condition. It is written as soon as it is
    /// complete: on the choice of a type that needs no values, or when a
    /// value is entered.
    fn boundary_section(&mut self, ui: &mut egui::Ui) {
        let Some(part) = self.selected.clone() else { return };
        if !self.parts().contains(&part) {
            return;
        }
        Self::heading(ui, "Condition");
        let stored = self.bc_edit_for(&part);
        let mut bc = self.bc.take().filter(|b| b.part == part).unwrap_or_else(|| stored.clone());
        let kind_before = bc.kind.clone();
        let mut entered = false;
        if let Some(s) = bc.source.as_ref().filter(|s| **s != part) {
            ui.label(RichText::new(format!("From \"{s}\"; a change gives {part} its own.")).small().color(DIM));
        }
        egui::Grid::new("bc").num_columns(2).spacing([12.0, 8.0]).min_col_width(84.0).show(ui, |ui| {
            ui.label("Type");
            egui::ComboBox::from_id_salt("bc-kind").selected_text(kind_label(&bc.kind)).width(140.0).show_ui(
                ui,
                |ui| {
                    for (k, label) in BOUNDARY_KINDS {
                        ui.selectable_value(&mut bc.kind, k.to_owned(), label);
                    }
                },
            );
            ui.end_row();
            let mut text = |ui: &mut egui::Ui, label: &str, value: &mut String, hint: &str| {
                ui.label(label);
                entered |= ui.add(egui::TextEdit::singleline(value).hint_text(hint).desired_width(140.0)).lost_focus();
                ui.end_row();
            };
            match bc.kind.as_str() {
                "velocity-inlet" => {
                    ui.label("Given as");
                    ui.horizontal(|ui| {
                        ui.selectable_value(&mut bc.by_flow_rate, false, "Velocity");
                        ui.selectable_value(&mut bc.by_flow_rate, true, "Flow rate");
                    });
                    ui.end_row();
                    if bc.by_flow_rate {
                        text(ui, "Flow rate", &mut bc.flow_rate, "10 l/min, 0.5 kg/s");
                    } else {
                        text(ui, "Velocity", &mut bc.velocity, "5 m/s, or (5 0 0) m/s");
                    }
                }
                "pressure-outlet" => text(ui, "Pressure", &mut bc.pressure, "0 Pa"),
                "freestream" => {
                    text(ui, "Velocity", &mut bc.velocity, "(40 0 0) m/s");
                    text(ui, "Pressure", &mut bc.pressure, "0 Pa");
                }
                _ => {}
            }
        });
        if bc.kind == "velocity-inlet" {
            Self::more(ui, "bc-more", |ui| {
                egui::Grid::new("bc-more-grid").num_columns(2).spacing([12.0, 8.0]).min_col_width(84.0).show(
                    ui,
                    |ui| {
                        for (label, value, hint) in [
                            ("Turbulence", &mut bc.intensity, "intensity, 1 % or 5 %"),
                            ("Length scale", &mut bc.length, "from the geometry"),
                        ] {
                            ui.label(label);
                            entered |= ui
                                .add(egui::TextEdit::singleline(value).hint_text(hint).desired_width(140.0))
                                .lost_focus();
                            ui.end_row();
                        }
                    },
                );
            });
        }
        let complete = match bc.kind.as_str() {
            "" => false,
            "velocity-inlet" => !if bc.by_flow_rate { &bc.flow_rate } else { &bc.velocity }.trim().is_empty(),
            "freestream" => !bc.velocity.trim().is_empty(),
            _ => true,
        };
        if bc != stored && complete && (bc.kind != kind_before || entered) {
            let entries = bc.entries();
            let keys = ["boundary", part.as_str()];
            self.commit("boundary", |f| {
                let entries: Vec<(&str, Value)> = entries.iter().map(|(k, v)| (*k, v.clone())).collect();
                f.set_table(&keys, &entries)
            });
        } else if bc != stored && !complete && !bc.kind.is_empty() {
            let what = if bc.by_flow_rate && bc.kind == "velocity-inlet" { "a flow rate" } else { "a velocity" };
            ui.label(RichText::new(format!("Enter {what}.")).small().color(DIM));
        }
        if let Some((what, msg)) = &self.error
            && what == "boundary"
        {
            ui.label(RichText::new(msg).small().color(ERROR));
        }
        self.bc = Some(bc);
        let wall = matches!(self.boundary_of(&part), Some(Boundary::Wall));
        if wall || self.file.as_ref().is_some_and(|f| f.case().has_layers(&part)) {
            self.layers_toggle(ui, &part);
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

    /// Text fields for values of `case.toml`, written when left. `hints`
    /// show, by label, what is used while a field is empty.
    fn field_rows(&mut self, ui: &mut egui::Ui, fields: &[&'static Field], id: &str, hints: &[(&str, String)]) {
        let mut commit = None;
        egui::Grid::new(id).num_columns(2).spacing([12.0, 8.0]).min_col_width(84.0).show(ui, |ui| {
            for f in fields {
                ui.label(f.label).on_hover_text(f.tip);
                let hint = hints.iter().find(|(l, _)| *l == f.label).map_or(f.hint.to_owned(), |(_, h)| h.clone());
                let buffer = self.text.entry(f.label).or_default();
                let r = ui.add(egui::TextEdit::singleline(buffer).hint_text(hint).desired_width(140.0));
                if r.lost_focus() {
                    commit = Some((*f, buffer.trim().to_owned()));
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
        let (Some(state), Some(file)) = (self.state.clone(), self.file.as_ref()) else { return };
        let size = |name: &str| state.sizes.iter().find(|(k, _)| k == name).map(|(_, v)| *v);
        let (layers, growth) = file.case().physics.wall_treatment.layer_defaults();
        let hints = [
            ("Cell size", size("largest cell").map(length).unwrap_or_default()),
            ("First layer", size("first layer").map(length).unwrap_or_default()),
            ("Layers", layers.to_string()),
            ("Growth", growth.to_string()),
        ];
        self.field_rows(ui, &[&CELL_SIZE], "mesh", &hints);
        if let Some(n) = state.cells {
            ui.label(RichText::new(format!("{} cells", thousands(n))).small().color(DIM));
        }
        if let Some(n) = state.bad_faces.filter(|&n| n > 0) {
            ui.horizontal(|ui| {
                ui.label(RichText::new(format!("{} faces to check", thousands(n))).small().color(WARN)).on_hover_text(
                    "Faces OpenFOAM complains about: failing the pyramid test, or over 70 degrees non-orthogonal",
                );
                if ui.small_button(if self.spot.is_some() { "Next" } else { "Show" }).clicked() {
                    self.show_spot(self.spot.map_or(0, |i| i + 1));
                }
            });
            if let (Some(i), Some(s)) = (self.spot, &self.surface)
                && let Some(b) = s.bad.get(i)
            {
                let what = match b.angle {
                    Some(a) => format!("{a:.0}° non-orthogonal"),
                    None => "fails the pyramid test".to_owned(),
                };
                ui.label(RichText::new(format!("{} of the {} worst: {what}", i + 1, s.bad.len())).small().color(DIM));
            }
        }
        if let Some(w) = &state.sizes_warning {
            ui.label(RichText::new(capitalised(w)).small().color(WARN));
        } else if let Some(e) = &state.sizes_problem {
            ui.label(RichText::new(capitalised(e)).small().color(ERROR));
        }
        Self::more(ui, "mesh-more", |ui| {
            let fields: Vec<&'static Field> = MESH_MORE.iter().collect();
            self.field_rows(ui, &fields, "mesh-more-fields", &hints);
            ui.add_space(4.0);
            egui::Grid::new("sizes").num_columns(2).spacing([12.0, 3.0]).min_col_width(84.0).show(ui, |ui| {
                for (label, key) in
                    [("Top layer", "top layer"), ("Layer stack", "layer stack"), ("At the wall", "cell at the wall")]
                {
                    if let Some(v) = size(key) {
                        ui.label(RichText::new(label).small().color(DIM));
                        ui.label(RichText::new(length(v)).small().color(DIM));
                        ui.end_row();
                    }
                }
            });
        });
    }

    fn physics_section(&mut self, ui: &mut egui::Ui) {
        Self::heading(ui, "Physics");
        let Some(p) = &self.file else { return };
        let case = p.case().clone();
        let mut time = case.physics.time;
        // Laminar flow has no wall treatment to choose.
        let wall = if case.physics.turbulence == Turbulence::Laminar {
            WallTreatment::WallFunctions
        } else {
            case.physics.wall_treatment
        };
        let flow_model = (case.physics.turbulence, wall);
        let mut model = flow_model;
        let fluid = case.physics.fluid;
        let mut fluid_choice = if fluid == Fluid::AIR {
            "Air"
        } else if fluid == Fluid::WATER {
            "Water"
        } else {
            "Other"
        };
        let mut custom = self.fluid_custom.clone();
        let mut apply_custom = false;
        egui::Grid::new("physics").num_columns(2).spacing([12.0, 8.0]).min_col_width(84.0).show(ui, |ui| {
            ui.label("Fluid");
            egui::ComboBox::from_id_salt("fluid").selected_text(fluid_choice).width(140.0).show_ui(ui, |ui| {
                for f in ["Air", "Water", "Other"] {
                    ui.selectable_value(&mut fluid_choice, f, f);
                }
            });
            ui.end_row();
            if fluid_choice == "Other" {
                for (i, (label, hint)) in
                    [("Density", "1.2 kg/m3"), ("Viscosity", "1.8e-5 Pa s")].into_iter().enumerate()
                {
                    ui.label(label);
                    let r = ui.add(egui::TextEdit::singleline(&mut custom[i]).hint_text(hint).desired_width(140.0));
                    apply_custom |= r.lost_focus();
                    ui.end_row();
                }
            }
            ui.label("Flow");
            ui.horizontal(|ui| {
                ui.selectable_value(&mut time, TimeMode::Steady, "Steady");
                ui.selectable_value(&mut time, TimeMode::Transient, "Transient");
            });
            ui.end_row();
            ui.label("Turbulence");
            egui::ComboBox::from_id_salt("turbulence").selected_text(model_label(model)).width(140.0).show_ui(
                ui,
                |ui| {
                    for m in MODELS {
                        ui.selectable_value(&mut model, m, model_label(m)).on_hover_text(model_tip(m));
                    }
                },
            );
            ui.end_row();
        });
        let was_custom = fluid != Fluid::AIR && fluid != Fluid::WATER;
        self.fluid_custom = custom.clone();
        if time != case.physics.time {
            let v = if time == TimeMode::Steady { "steady" } else { "transient" };
            self.commit("physics", |f| f.set_value(&["physics", "time"], v));
        } else if model != flow_model {
            self.commit("physics", |f| {
                f.set_value(&["physics", "turbulence"], turbulence_name(model.0))?;
                match model.1 {
                    WallTreatment::WallFunctions => f.remove_value(&["physics", "wall_treatment"]).map(|_| ()),
                    WallTreatment::WallResolved => f.set_value(&["physics", "wall_treatment"], wall_name(model.1)),
                }
            });
        } else if fluid_choice != "Other" && (was_custom || (fluid_choice == "Air") != (fluid == Fluid::AIR)) {
            let v = if fluid_choice == "Air" { "air" } else { "water" };
            self.commit("physics", |f| f.set_value(&["physics", "fluid"], v));
        } else if fluid_choice == "Other" && apply_custom && !custom[0].is_empty() && !custom[1].is_empty() {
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
        let transient = self.file.as_ref().is_some_and(|f| f.case().physics.time == TimeMode::Transient);
        self.field_rows(ui, &[if transient { &END_TIME } else { &ITERATIONS }], "run", &[]);
        Self::more(ui, "run-more", |ui| self.field_rows(ui, &[&PROCESSES], "run-more-fields", &[]));
    }

    /// Drag and lift, once a run has them.
    fn forces_section(&mut self, ui: &mut egui::Ui) {
        let done: Vec<_> =
            self.results.forces.iter().filter_map(|r| Some((r.name.clone(), r.summary.clone()?))).collect();
        if done.is_empty() {
            return;
        }
        Self::heading(ui, "Forces");
        egui::Grid::new("forces").num_columns(3).spacing([12.0, 4.0]).min_col_width(84.0).show(ui, |ui| {
            for (name, s) in done {
                ui.label(name);
                ui.label(RichText::new(format!("Cd {:.4}", s.cd_mean)).monospace())
                    .on_hover_text(format!("{:.4} at the end; the mean of the last third of the run", s.cd));
                ui.label(RichText::new(format!("Cl {:.4}", s.cl_mean)).monospace())
                    .on_hover_text(format!("{:.4} at the end; the mean of the last third of the run", s.cl));
                ui.end_row();
            }
        });
    }

    // ---- console

    /// Whether the panel below shows: while a run goes, once there are
    /// residuals, or when the log was asked for.
    fn console_wanted(&self) -> bool {
        self.show_log
            || !self.residuals.is_empty()
            || self.job.as_ref().is_some_and(|w| matches!(w.job, Job::Run | Job::Refine { .. }))
    }

    fn console(&mut self, ui: &mut egui::Ui) {
        let running = self.job.as_ref().is_some_and(|w| matches!(w.job, Job::Run | Job::Refine { .. }));
        let mut tabs = Vec::new();
        if running || !self.residuals.is_empty() {
            tabs.push((Tab::Residuals, "Residuals"));
        }
        if self.results.forces.iter().any(|f| !f.rows.is_empty()) {
            tabs.push((Tab::Forces, "Forces"));
        }
        tabs.push((Tab::Log, "Log"));
        if !tabs.iter().any(|(t, _)| *t == self.tab) {
            self.tab = tabs[0].0;
        }
        if tabs.len() > 1 {
            ui.horizontal(|ui| {
                for (t, label) in &tabs {
                    ui.selectable_value(&mut self.tab, *t, *label);
                }
            });
            ui.add_space(2.0);
        }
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
                Plot::new("residuals")
                    .legend(Legend::default())
                    .y_axis_formatter(|mark, _| format!("1e{:.0}", mark.value))
                    .show(ui, |plot| {
                        for (field, points) in series {
                            plot.line(Line::new(field, PlotPoints::from(points)));
                        }
                    });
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
                        ui.label(RichText::new(l).monospace().size(11.5).color(DIM));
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
        if hovering {
            let rect = ui.available_rect_before_wrap();
            ui.painter().rect_stroke(rect.shrink(6.0), 8.0, egui::Stroke::new(2.0, ACCENT), egui::StrokeKind::Inside);
        }
        let (Some(rs), Some(scene)) = (frame.wgpu_render_state(), self.scene.take()) else {
            if hovering || (self.new_case.is_some() && drops_arrive()) {
                let text = RichText::new("Drop STL files here").color(if hovering { ACCENT } else { DIM }).size(15.0);
                ui.centered_and_justified(|ui| ui.label(text));
            }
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
        let meshed = self.state.as_ref().is_some_and(|s| s.cells.is_some());
        if !meshed {
            self.mesh_mode = false;
        }
        if self.mesh_mode {
            self.ask_mesh();
        }
        // The mesh's patches drawn as the parts of the same name are.
        let mesh_colors: Option<Vec<[f32; 4]>> = self.surface.as_ref().map(|m| {
            m.patches
                .iter()
                .map(|name| {
                    let i = scene.part_names.iter().position(|n| n == name);
                    let [r, g, b] = theme::linear(self.part_color(name));
                    let a = match i.and_then(|i| self.show.get(i)) {
                        Some(Show::Hidden) => 0.0,
                        Some(Show::FarSide) => 0.5,
                        _ => 1.0,
                    };
                    [r, g, b, a]
                })
                .collect()
        });
        if let Some(viewport) = &mut self.viewport {
            if !self.uploaded {
                viewport.set_scene(rs, &scene);
                self.uploaded = true;
            }
            if let Some(m) = &self.surface
                && !self.surface_shown
            {
                viewport.set_mesh(rs, m);
                self.surface_shown = true;
            }
            if !self.cut_shown {
                viewport.set_cut(rs, self.cut.as_ref(), cut_color);
                self.cut_shown = true;
            }
            viewport.mesh_mode = self.mesh_mode && self.surface.is_some();
            viewport.clip = self
                .cut
                .as_ref()
                .filter(|c| Some(c.axis as usize) == self.cut_axis)
                .map(|c| (c.axis as usize, c.position as f32));
            let colors = match (&mesh_colors, viewport.mesh_mode) {
                (Some(m), true) => m.as_slice(),
                _ => colors.as_slice(),
            };
            let interaction = viewport.show(ui, rs, &scene, colors, &self.show);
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
        // What is under the mouse.
        let painter = ui.painter_at(rect);
        if let Some(i) = self.hovered {
            let name = &scene.part_names[i];
            let kind = self.boundary_of(name).map_or("No condition", |b| kind_label(boundary_name(b)));
            painter.text(
                rect.left_top() + egui::vec2(16.0, 14.0),
                egui::Align2::LEFT_TOP,
                format!("{name}  ·  {kind}"),
                egui::FontId::proportional(13.0),
                TEXT,
            );
        }
        // A ring round the bad face shown.
        if let (true, Some(i), Some(s), Some(v)) = (self.mesh_mode, self.spot, &self.surface, &self.viewport)
            && let (Some(b), Some(cam)) = (s.bad.get(i), v.camera)
        {
            let clip = cam.view_proj(rect.width() / rect.height(), &scene)
                * glam::Vec4::new(b.position[0], b.position[1], b.position[2], 1.0);
            if clip.w > 0.0 {
                let ndc = clip.truncate() / clip.w;
                let at = egui::pos2(
                    rect.left() + (ndc.x + 1.0) * 0.5 * rect.width(),
                    rect.top() + (1.0 - ndc.y) * 0.5 * rect.height(),
                );
                painter.circle_stroke(at, 9.0, egui::Stroke::new(2.0, ACCENT));
            }
        }
        self.scene = Some(scene);
        if meshed {
            self.view_controls(ui.ctx(), rect);
        }
    }

    /// Over the view, once there is a mesh: geometry or mesh, and in the
    /// mesh, the cut.
    fn view_controls(&mut self, ctx: &egui::Context, rect: egui::Rect) {
        let frame = egui::Frame::new()
            .fill(Color32::from_rgba_unmultiplied(44, 44, 46, 235))
            .corner_radius(8)
            .inner_margin(egui::Margin::same(4));
        egui::Area::new(egui::Id::new("view-mode"))
            .order(egui::Order::Foreground)
            .fixed_pos(rect.right_top() + egui::vec2(-12.0, 12.0))
            .pivot(egui::Align2::RIGHT_TOP)
            .show(ctx, |ui| {
                frame.show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.selectable_value(&mut self.mesh_mode, false, "Geometry");
                        ui.selectable_value(&mut self.mesh_mode, true, "Mesh");
                        if self.mesh_mode && self.surface.is_none() {
                            ui.spinner();
                        }
                    });
                });
            });
        if !self.mesh_mode || self.surface.is_none() {
            return;
        }
        egui::Area::new(egui::Id::new("cut"))
            .order(egui::Order::Foreground)
            .fixed_pos(rect.center_bottom() + egui::vec2(0.0, -16.0))
            .pivot(egui::Align2::CENTER_BOTTOM)
            .show(ctx, |ui| {
                frame.show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.add_space(6.0);
                        ui.label(RichText::new("Cut").color(DIM));
                        for (k, label) in ["X", "Y", "Z"].into_iter().enumerate() {
                            let on = self.cut_axis == Some(k);
                            if ui.selectable_label(on, label).clicked() {
                                self.cut_axis = if on { None } else { Some(k) };
                                self.spot = None;
                                self.ask_cut();
                            }
                        }
                        if self.cut_axis.is_some() {
                            ui.spacing_mut().slider_width = 280.0;
                            if ui.add(egui::Slider::new(&mut self.cut_at, 0.0..=1.0).show_value(false)).changed() {
                                self.ask_cut();
                            }
                        }
                    });
                });
            });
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
        let bar = egui::Frame::new().fill(theme::TOOLBAR).inner_margin(egui::Margin::symmetric(16, 6));
        egui::TopBottomPanel::top("bar").exact_height(46.0).frame(bar).show(ctx, |ui| self.top_bar(ui));
        let side = egui::Frame::new().fill(theme::SIDEBAR).inner_margin(egui::Margin {
            left: 12,
            right: 12,
            top: 0,
            bottom: 12,
        });
        egui::SidePanel::left("case")
            .resizable(true)
            .default_width(300.0)
            .frame(side)
            .show(ctx, |ui| self.side_panel(ui));
        if self.console_wanted() {
            egui::TopBottomPanel::bottom("console")
                .resizable(true)
                .default_height(220.0)
                .frame(egui::Frame::new().fill(theme::SIDEBAR).inner_margin(egui::Margin::symmetric(14, 10)))
                .show(ctx, |ui| self.console(ui));
        }
        egui::CentralPanel::default()
            .frame(egui::Frame::new().fill(theme::WINDOW))
            .show(ctx, |ui| self.view(ui, frame));
    }
}

/// The ways of treating turbulence the window offers: the model, and for
/// a turbulent one whether the walls are resolved.
const MODELS: [(Turbulence, WallTreatment); 4] = [
    (Turbulence::Laminar, WallTreatment::WallFunctions),
    (Turbulence::KOmegaSst, WallTreatment::WallFunctions),
    (Turbulence::KOmegaSst, WallTreatment::WallResolved),
    (Turbulence::KEpsilon, WallTreatment::WallFunctions),
];

fn model_label((t, w): (Turbulence, WallTreatment)) -> &'static str {
    match (t, w) {
        (Turbulence::Laminar, _) => "Laminar",
        (Turbulence::KOmegaSst, WallTreatment::WallFunctions) => "k-ω SST",
        (Turbulence::KOmegaSst, WallTreatment::WallResolved) => "k-ω SST, resolved",
        (Turbulence::KEpsilon, WallTreatment::WallFunctions) => "k-ε",
        (Turbulence::KEpsilon, WallTreatment::WallResolved) => "k-ε, resolved",
    }
}

fn model_tip((t, w): (Turbulence, WallTreatment)) -> &'static str {
    match (t, w) {
        (Turbulence::Laminar, _) => "No turbulence model.",
        (_, WallTreatment::WallFunctions) => "Wall functions: the first layer in the log region, y+ about 60.",
        (_, WallTreatment::WallResolved) => "The boundary layer resolved: y+ about 1 at the first layer, 40 layers.",
    }
}

/// The colour of a cell in a cut (linear RGB): red next to a face that
/// fails the pyramid test, orange next to one over 70 degrees, else by
/// kind: hex, layer, polyhedron.
fn cut_color(kind: u8) -> [f32; 3] {
    let c = if kind & 0x80 != 0 {
        Color32::from_rgb(240, 84, 72)
    } else if kind & 0x40 != 0 {
        Color32::from_rgb(242, 170, 64)
    } else {
        match kind & 0x3 {
            0 => Color32::from_rgb(150, 156, 168),
            1 => Color32::from_rgb(104, 168, 182),
            _ => Color32::from_rgb(190, 172, 140),
        }
    };
    theme::linear(c)
}

/// `s` with its first letter a capital.
fn capitalised(s: &str) -> String {
    let mut c = s.chars();
    c.next().map_or_else(String::new, |f| f.to_uppercase().chain(c).collect())
}
