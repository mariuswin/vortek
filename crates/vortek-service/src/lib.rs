//! The engine behind Vortek's protocol (`vortek-protocol`).
//!
//! A service runs on a thread of its own: it takes commands in order,
//! answers them with events, and runs jobs (mesh, set-up, run, refinement)
//! on threads of their own, whose progress comes as events as well. It
//! also watches the open case: when `case.toml` changes on disk (by hand,
//! or through another client) the new state goes out, and while a run
//! goes on, its results every few seconds.
//!
//! [`Local`] is the service in the same process, for Vortek Studio on the
//! desktop; `vortek serve` puts the same service behind a WebSocket.

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, RecvTimeoutError, Sender, channel};
use std::time::{Duration, Instant, SystemTime};

use hexcoremesher::pipeline::{Observer, Stage};
use vortek_case::{Around, CaseFile, TimeMode};
use vortek_engine::refine::{RefineOptions, refine};
use vortek_engine::{Progress, Project, forces, mesh, run_with, setup};
use vortek_protocol::{
    BadFace, Command, Connection, Cut, Edit, Event, ForceSummary, Forces, Geometry, Job, MeshSurface, Message, Request,
    Results, RunState, State, Step,
};

pub use vortek_engine::CASE_FILE;

/// Starts a service; it sends its events to `events` and ends when the
/// returned sender is dropped (a job still at work is stopped first).
pub fn spawn(events: Sender<Message>) -> Sender<Request> {
    spawn_joinable(events).0
}

/// [`spawn`], with the service's thread to wait for its end.
pub fn spawn_joinable(events: Sender<Message>) -> (Sender<Request>, std::thread::JoinHandle<()>) {
    let (tx, rx) = channel::<Request>();
    let thread = std::thread::spawn(move || Service::new(events).serve(rx));
    (tx, thread)
}

/// The service in the same process.
pub struct Local {
    requests: Sender<Request>,
    events: Receiver<Message>,
    next: u64,
}

impl Local {
    pub fn new() -> Local {
        let (tx, rx) = channel();
        Local { requests: spawn(tx), events: rx, next: 1 }
    }
}

impl Default for Local {
    fn default() -> Local {
        Local::new()
    }
}

impl Connection for Local {
    fn send(&mut self, command: Command) -> u64 {
        let id = self.next;
        self.next += 1;
        let _ = self.requests.send(Request { id, command });
        id
    }

    fn poll(&mut self) -> Vec<Message> {
        self.events.try_iter().collect()
    }
}

/// A job at work.
struct Running {
    job: Job,
    cancel: Arc<AtomicBool>,
    thread: std::thread::JoinHandle<()>,
}

struct Service {
    out: Sender<Message>,
    dir: Option<PathBuf>,
    /// The geometry, and what it was loaded from (see `geometry_for`).
    geometry: Option<(String, Result<vortek_engine::geometry::Geometry, String>)>,
    /// When `case.toml` was last seen changed, to notice changes on disk.
    seen: Option<SystemTime>,
    /// Last seen `(mtime, len)` of `.vortek/mesh.view` or `constant/polyMesh/owner`.
    mesh_seen: Option<(SystemTime, u64)>,
    running: Option<Running>,
    results_sent: Instant,
    /// The mesh, while a viewer looks at it (see `mesh_view`).
    mesh: Option<HeldMesh>,
}

/// A mesh held for a viewer: what it was read from, and when it was last
/// asked for. Let go after `MESH_IDLE` without a question.
struct HeldMesh {
    view: vortek_engine::meshview::MeshView,
    file: Option<(SystemTime, u64)>,
    used: Instant,
}

const MESH_IDLE: Duration = Duration::from_secs(60);

/// FNV-1a, 64 bits, as hex: the revision of a text.
fn revision(text: &str) -> String {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in text.bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    format!("{h:016x}")
}

fn modified(path: &Path) -> Option<SystemTime> {
    std::fs::metadata(path).and_then(|m| m.modified()).ok()
}

fn file_sig(path: &Path) -> Option<(SystemTime, u64)> {
    let m = std::fs::metadata(path).ok()?;
    Some((m.modified().ok()?, m.len()))
}

impl Service {
    fn new(out: Sender<Message>) -> Service {
        Service {
            out,
            dir: None,
            geometry: None,
            seen: None,
            mesh_seen: None,
            running: None,
            results_sent: Instant::now(),
            mesh: None,
        }
    }

    fn send(&self, reply_to: Option<u64>, event: Event) {
        let _ = self.out.send(Message { reply_to, event });
    }

    fn serve(mut self, requests: Receiver<Request>) {
        loop {
            match requests.recv_timeout(Duration::from_millis(250)) {
                Ok(r) => self.handle(r),
                Err(RecvTimeoutError::Timeout) => self.tick(),
                Err(RecvTimeoutError::Disconnected) => {
                    // Nobody left to ask: stop the job, and wait until it
                    // has (the solver killed), so nothing runs on unseen.
                    if let Some(r) = self.running.take() {
                        r.cancel.store(true, Ordering::Relaxed);
                        let _ = r.thread.join();
                    }
                    return;
                }
            }
        }
    }

    fn reject(&self, id: u64, reason: impl Into<String>) {
        self.send(Some(id), Event::Rejected { reason: reason.into() });
    }

    fn handle(&mut self, r: Request) {
        let id = Some(r.id);
        match r.command {
            Command::Open { dir } => self.open(r.id, PathBuf::from(dir)),
            Command::Create { dir, files, around } => {
                if let Some(run) = &self.running {
                    return self.reject(r.id, format!("busy {}: stop it first", run.job.doing()));
                }
                let dir = PathBuf::from(dir);
                let mut new = Vec::new();
                for f in &files {
                    let data = match (f.contents(), &f.path) {
                        (Some(d), _) => d,
                        (None, Some(p)) => std::fs::read(p).map_err(|e| format!("{p}: {e}")),
                        (None, None) => Err(format!("{}: neither a path nor the contents", f.name)),
                    };
                    match data {
                        Ok(data) => new.push(vortek_engine::init::NewFile { name: f.name.clone(), data }),
                        Err(e) => return self.reject(r.id, e),
                    }
                }
                match vortek_engine::init::init(&dir, &new, around) {
                    Ok(_) => self.open(r.id, dir),
                    Err(e) => self.reject(r.id, e.to_string()),
                }
            }
            _ if self.dir.is_none() => self.reject(r.id, "no case open: open one first"),
            Command::GetState => self.send_state(id),
            Command::GetGeometry => self.send_geometry(id),
            Command::GetResults => self.send_results(id),
            Command::Edit { base, edits } => match self.edit(base, |file| apply(file, &edits)) {
                Ok(()) => self.send_changed(id),
                Err(e) => self.reject(r.id, e),
            },
            Command::Replace { base, text } => match self.edit(base, |file| {
                *file = CaseFile::parse(&text).map_err(|e| e.to_string())?;
                Ok(())
            }) {
                Ok(()) => self.send_changed(id),
                Err(e) => self.reject(r.id, e),
            },
            Command::Start { job } => {
                if let Some(run) = &self.running {
                    return self.reject(r.id, format!("busy {}: one job at a time", run.job.doing()));
                }
                self.start(r.id, job);
            }
            Command::Stop => {
                // A job whose thread has ended is on its way out: its
                // finished event has gone, and there is nothing to stop any
                // more. Answer the stopper rather than leaving it waiting.
                let live = self.running.as_ref().is_some_and(|r| !r.thread.is_finished());
                match (live, &self.running) {
                    (true, Some(run)) => run.cancel.store(true, Ordering::Relaxed),
                    _ => self.reject(r.id, "no job is running"),
                }
            }
            Command::GetMesh => match self.mesh_view() {
                Ok(v) => {
                    let s = v.surface();
                    let bad = s
                        .bad
                        .iter()
                        .map(|b| BadFace {
                            position: b.position,
                            angle: match b.why {
                                vortek_engine::meshview::Bad::Pyramid => None,
                                vortek_engine::meshview::Bad::NonOrtho(a) => Some(a),
                            },
                        })
                        .collect();
                    let surface = MeshSurface {
                        patches: s.patches,
                        points: s.points,
                        face_start: s.face_start,
                        face_points: s.face_points,
                        face_patch: s.face_patch,
                        cells: s.cells,
                        bounds: s.bounds,
                        bad,
                    };
                    self.send(id, Event::Mesh(surface));
                }
                Err(e) => self.reject(r.id, e),
            },
            Command::GetCut { axis, position } => match self.mesh_view() {
                Ok(v) => {
                    let c = v.cut(axis as usize, position);
                    let cut = Cut {
                        axis: c.axis as u8,
                        position: c.position,
                        points: c.points,
                        segments: c.segments,
                        cell_start: c.cell_start,
                        cell_kind: c.cell_kind,
                    };
                    self.send(id, Event::Cut(cut));
                }
                Err(e) => self.reject(r.id, e),
            },
        }
    }

    fn mesh_sig(&self) -> Option<(SystemTime, u64)> {
        let dir = self.dir.as_ref()?;
        file_sig(&dir.join(".vortek/mesh.view")).or_else(|| file_sig(&dir.join("constant/polyMesh/owner")))
    }

    /// The case's mesh for a viewer: held from the last question, read
    /// again when the mesh changed.
    fn mesh_view(&mut self) -> Result<&vortek_engine::meshview::MeshView, String> {
        let project = Project::open(self.dir.as_ref().expect("a case is open")).map_err(|e| e.to_string())?;
        let file = file_sig(&project.path(".vortek/mesh.view"));
        let fresh = self.mesh.as_ref().is_some_and(|m| m.file.is_some() && m.file == file);
        if !fresh {
            self.mesh = None;
            let had_file = file.is_some();
            let view = vortek_engine::meshview::load(&project).map_err(|e| e.to_string())?;
            let file = file_sig(&project.path(".vortek/mesh.view"));
            self.mesh = Some(HeldMesh { view, file, used: Instant::now() });
            if !had_file {
                // Made from constant/polyMesh just now: the state can say
                // how many faces to check.
                self.send_state(None);
            }
        }
        let held = self.mesh.as_mut().expect("held above");
        held.used = Instant::now();
        Ok(&held.view)
    }

    fn open(&mut self, id: u64, dir: PathBuf) {
        if !dir.join(CASE_FILE).is_file() {
            return self.reject(id, format!("no {CASE_FILE} in {}", dir.display()));
        }
        if self.dir.as_ref() != Some(&dir) {
            if let Some(run) = &self.running {
                return self.reject(id, format!("busy {}: stop it first", run.job.doing()));
            }
            self.dir = Some(dir);
            self.geometry = None;
            self.mesh = None;
        }
        self.send_state(Some(id));
        self.send_geometry(Some(id));
        self.send_results(Some(id));
    }

    fn case_path(&self) -> PathBuf {
        self.dir.as_ref().expect("a case is open").join(CASE_FILE)
    }

    /// Applies `change` to `case.toml`, if it is still at revision `base`,
    /// and writes it.
    fn edit(
        &mut self,
        base: Option<String>,
        change: impl FnOnce(&mut CaseFile) -> Result<(), String>,
    ) -> Result<(), String> {
        let path = self.case_path();
        let text = std::fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        if let Some(b) = base
            && b != revision(&text)
        {
            return Err(format!(
                "{CASE_FILE} changed since revision {b} (now {}): get the state and make the change again",
                revision(&text)
            ));
        }
        let mut file = CaseFile::parse(&text).map_err(|e| e.to_string())?;
        change(&mut file)?;
        let new = file.to_string();
        let tmp = path.with_extension("toml.vortek-tmp");
        std::fs::write(&tmp, &new).map_err(|e| format!("{}: {e}", tmp.display()))?;
        std::fs::rename(&tmp, &path).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(())
    }

    /// The geometry for the case as it is now, loaded if needed.
    fn geometry_for(&mut self, project: &Project) -> Result<&vortek_engine::geometry::Geometry, String> {
        // Reloaded when what it is made of changed: the files, their
        // contents, or the box round them (which goes with it to clients).
        let case = project.case();
        let stamps: Vec<_> = case.geometry.files.iter().map(|f| modified(&project.path(&f.path))).collect();
        let key = format!("{:?} {stamps:?} {:?}", case.geometry.files, case.domain.around);
        if self.geometry.as_ref().is_none_or(|(k, _)| *k != key) {
            let g = vortek_engine::geometry::load(project).map_err(|e| e.to_string());
            self.geometry = Some((key, g));
        }
        self.geometry.as_ref().unwrap().1.as_ref().map_err(Clone::clone)
    }

    fn state(&mut self) -> State {
        let dir = self.dir.clone().expect("a case is open");
        let path = dir.join(CASE_FILE);
        self.seen = modified(&path);
        self.mesh_seen = self.mesh_sig();
        let text = std::fs::read_to_string(&path).unwrap_or_default();
        let name = dir
            .canonicalize()
            .unwrap_or(dir.clone())
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        let mut state = State {
            dir: dir.display().to_string(),
            name,
            revision: revision(&text),
            text: text.clone(),
            job: self.running.as_ref().map(|r| r.job),
            ..State::default()
        };
        let project = match Project::open(&dir) {
            Ok(p) => p,
            Err(e) => {
                state.problem = Some(e.to_string());
                state.sizes_problem = Some("the case cannot be read".into());
                return state;
            }
        };
        state.cells = vortek_engine::mesh_cells(&project);
        state.bad_faces = vortek_engine::meshview::summary(&project).map(|(_, bad)| bad);
        let around = project.case().domain.around.is_some();
        match self.geometry_for(&project) {
            Ok(g) => {
                state.parts = g.part_names.clone();
                if around {
                    state.parts.extend(vortek_engine::mesh::BOX_SIDES.iter().map(|s| (*s).to_owned()));
                }
                match g.surface.bbox().map(|b| vortek_engine::mesh::plan(project.case(), &b)) {
                    Some(Ok(plan)) => {
                        let s = &plan.sizing;
                        state.sizes = vec![
                            ("first layer".into(), plan.settings.first_layer_height),
                            ("top layer".into(), s.top_layer_height),
                            ("layer stack".into(), s.stack_height),
                            ("cell at the wall".into(), s.wall_cell),
                            ("cell at bare walls".into(), s.bare_cell),
                            ("largest cell".into(), s.coarse_cell),
                        ];
                        state.sizes_warning = plan.warning();
                    }
                    Some(Err(e)) => state.sizes_problem = Some(e.to_string()),
                    None => state.sizes_problem = Some("the geometry has no triangles".into()),
                }
                let (rs, saved) = match vortek_engine::run::run_status_with(&project, Some(g)) {
                    vortek_engine::RunStatus::Fresh => (RunState::Fresh, None),
                    vortek_engine::RunStatus::Stale => (RunState::Stale, None),
                    vortek_engine::RunStatus::Continue(t) => (RunState::Continue, Some(t)),
                    vortek_engine::RunStatus::Done(t) => (RunState::Done, Some(t)),
                };
                state.run_state = rs;
                state.saved_time = saved;
            }
            Err(e) => {
                state.problem = Some(e.clone());
                state.sizes_problem = Some(e);
            }
        }
        state
    }

    fn send_state(&mut self, reply_to: Option<u64>) {
        let s = self.state();
        self.send(reply_to, Event::State(s));
    }

    /// The state after a change of `case.toml`, and the geometry if the
    /// change was to it.
    fn send_changed(&mut self, reply_to: Option<u64>) {
        let before = self.geometry.as_ref().map(|(k, _)| k.clone());
        self.send_state(reply_to);
        if self.geometry.as_ref().map(|(k, _)| k.clone()) != before {
            self.send_geometry(reply_to);
        }
    }

    fn send_geometry(&mut self, reply_to: Option<u64>) {
        let dir = self.dir.clone().expect("a case is open");
        let Ok(project) = Project::open(&dir) else { return };
        let around = project.case().domain.around.clone();
        let Ok(g) = self.geometry_for(&project) else { return };
        let domain_box = g.surface.bbox().and_then(|b| match around {
            Some(Around::Factor(f)) => {
                let (c, half) = (b.center(), 0.5 * f * b.size());
                Some(([0, 1, 2].map(|i| c[i] - half), [0, 1, 2].map(|i| c[i] + half)))
            }
            Some(Around::Box { min, max }) => Some((min.0, max.0)),
            None => None,
        });
        let geometry = Geometry {
            parts: g.part_names.clone(),
            points: g.surface.points.iter().map(|p| [p[0] as f32, p[1] as f32, p[2] as f32]).collect(),
            triangles: g.surface.tris.clone(),
            triangle_part: g.parts.clone(),
            domain_box,
        };
        self.send(reply_to, Event::Geometry(geometry));
    }

    fn results(&self) -> Results {
        let dir = self.dir.clone().expect("a case is open");
        let Ok(project) = Project::open(&dir) else { return Results::default() };
        let solver = if project.case().physics.time == TimeMode::Steady { "simpleFoam" } else { "pimpleFoam" };
        let steps = std::fs::read_to_string(dir.join(format!("log.{solver}")))
            .map(|t| vortek_engine::run::residual_history(&t).into_iter().map(step).collect())
            .unwrap_or_default();
        let summaries = forces::summaries(&project);
        let forces = project
            .case()
            .forces
            .iter()
            .map(|(name, f)| {
                let history = forces::history(&project, name);
                Forces {
                    name: name.clone(),
                    patches: f.patches.clone(),
                    summary: summaries.iter().find(|s| &s.name == name).map(|s| ForceSummary {
                        iterations: s.iterations,
                        cd: s.cd,
                        cl: s.cl,
                        cd_mean: s.cd_mean,
                        cl_mean: s.cl_mean,
                        cd_range: s.cd_range,
                    }),
                    columns: history.as_ref().map(|h| h.columns.clone()).unwrap_or_default(),
                    rows: history.map(|h| h.rows).unwrap_or_default(),
                }
            })
            .collect();
        Results { steps, forces }
    }

    fn send_results(&mut self, reply_to: Option<u64>) {
        self.results_sent = Instant::now();
        let r = self.results();
        self.send(reply_to, Event::Results(r));
    }

    /// Between commands: a job that ended, a case changed on disk, results
    /// of a run going on.
    fn tick(&mut self) {
        if self.mesh.as_ref().is_some_and(|m| m.used.elapsed() > MESH_IDLE) {
            self.mesh = None;
        }
        if self.dir.is_none() {
            return;
        }
        if self.running.as_ref().is_some_and(|r| r.thread.is_finished()) {
            if let Some(r) = self.running.take() {
                if matches!(r.job, Job::Mesh | Job::Refine { .. }) {
                    self.mesh = None;
                }
                let _ = r.thread.join();
            }
            self.send_state(None);
            self.send_results(None);
            return;
        }
        if modified(&self.case_path()) != self.seen {
            self.send_changed(None);
        } else if self.mesh_sig() != self.mesh_seen {
            self.mesh = None;
            self.send_state(None);
        }
        if self.running.as_ref().is_some_and(|r| !r.thread.is_finished())
            && self.results_sent.elapsed() > Duration::from_secs(3)
        {
            self.send_results(None);
        }
    }

    fn start(&mut self, id: u64, job: Job) {
        let dir = self.dir.clone().expect("a case is open");
        let cancel = Arc::new(AtomicBool::new(false));
        let (out, stop) = (self.out.clone(), cancel.clone());
        let thread = std::thread::spawn(move || {
            let send = |event: Event| {
                let _ = out.send(Message { reply_to: Some(id), event });
            };
            let result = work(job, &dir, &out, id, &stop);
            let (ok, summary) = match result {
                Ok(s) => (true, s),
                Err(e) => (false, e),
            };
            send(Event::JobFinished { job, ok, summary });
        });
        self.running = Some(Running { job, cancel, thread });
        self.send(Some(id), Event::JobStarted { job });
        self.send_state(Some(id));
    }
}

fn step(p: Progress) -> Step {
    Step { time: p.time, residuals: p.residuals }
}

/// Applies protocol edits to a case file, all of them or none.
fn apply(file: &mut CaseFile, edits: &[Edit]) -> Result<(), String> {
    let before = file.to_string();
    let value = |text: &str| -> Result<toml_edit::Value, String> {
        text.parse::<toml_edit::Value>().map_err(|e| format!("`{text}` is not a TOML value: {}", e.to_string().trim()))
    };
    let result = edits.iter().try_for_each(|e| match e {
        Edit::Set { keys, value: v } => {
            let keys: Vec<&str> = keys.iter().map(String::as_str).collect();
            file.set_value(&keys, value(v)?).map_err(|e| e.to_string())
        }
        Edit::SetTable { keys, entries } => {
            let keys: Vec<&str> = keys.iter().map(String::as_str).collect();
            let values: Vec<(String, toml_edit::Value)> =
                entries.iter().map(|(k, v)| Ok((k.clone(), value(v)?))).collect::<Result<_, String>>()?;
            let entries: Vec<(&str, toml_edit::Value)> = values.iter().map(|(k, v)| (k.as_str(), v.clone())).collect();
            file.set_table(&keys, &entries).map_err(|e| e.to_string())
        }
        Edit::Remove { keys } => {
            let keys: Vec<&str> = keys.iter().map(String::as_str).collect();
            file.remove_value(&keys).map(|_| ()).map_err(|e| e.to_string())
        }
    });
    if result.is_err() {
        *file = CaseFile::parse(&before).expect("it was valid before");
    }
    result
}

/// Passes the mesher's report on as events.
struct Forward<'a> {
    out: &'a Sender<Message>,
    id: u64,
    cancel: &'a AtomicBool,
}

impl Forward<'_> {
    fn send(&self, event: Event) {
        let _ = self.out.send(Message { reply_to: Some(self.id), event });
    }
}

impl Observer for Forward<'_> {
    fn start(&mut self, stage: Stage) {
        self.send(Event::JobStage { stage: stage.name().to_owned() });
    }

    fn step(&mut self, stage: Stage, elapsed: Duration, detail: &str) {
        self.send(Event::JobLog { line: format!("{:>10}  {elapsed:>7.2?}  {detail}", stage.name()) });
    }

    fn log(&mut self, line: &str) {
        for l in line.lines() {
            self.send(Event::JobLog { line: l.to_owned() });
        }
    }

    fn cancelled(&self) -> bool {
        self.cancel.load(Ordering::Relaxed)
    }
}

fn work(job: Job, dir: &Path, out: &Sender<Message>, id: u64, cancel: &AtomicBool) -> Result<String, String> {
    let project = Project::open(dir).map_err(|e| e.to_string())?;
    let mut forward = Forward { out, id, cancel };
    let run = |forward: &Forward| {
        forward.send(Event::JobStage { stage: "solver".into() });
        let mut progress = |p: &Progress| forward.send(Event::JobProgress { step: step(p.clone()) });
        run_with(&project, &mut progress, cancel).map(|r| {
            let at = if r.last.time.is_empty() {
                String::new()
            } else if r.converged {
                format!(" converged at {}", r.last.time)
            } else {
                format!(" finished at {}", r.last.time)
            };
            if at.is_empty() {
                format!("{} finished on {} process(es)", r.solver, r.processes)
            } else {
                format!("{}{at} on {} process(es)", r.solver, r.processes)
            }
        })
    };
    let result = match job {
        Job::Mesh => mesh(&project, &mut forward).map(|m| {
            format!(
                "meshed: {} cells, non-orthogonality max {:.1} deg, skewness max {:.2}",
                m.cells, m.max_non_ortho_deg, m.max_skewness
            )
        }),
        Job::Setup { force } => setup(&project, force).map(|r| {
            let mut s = format!("set up: {} written, {} unchanged", r.written.len(), r.unchanged.len());
            if !r.kept.is_empty() {
                s += &format!("; kept as changed by hand: {}", r.kept.join(", "));
            }
            s
        }),
        // Set up first, as `vortek all` does: files changed by hand stay.
        // If settings changed since the saved run or the run already finished
        // (Rerun), clear old results so the solver starts fresh from 0.
        Job::Run => {
            forward.send(Event::JobStage { stage: "setting up".into() });
            let restart = matches!(
                vortek_engine::run_status(&project),
                vortek_engine::RunStatus::Stale | vortek_engine::RunStatus::Done(_)
            );
            let cleared = if restart { vortek_engine::clear_results(&project) } else { Ok(Vec::new()) };
            cleared.and_then(|_| setup(&project, restart)).and_then(|_| run(&forward))
        }
        Job::Refine { factor, yplus, map, then_run } => {
            let options = RefineOptions { factor, yplus, map };
            refine(&project, &options, &mut forward).and_then(|r| {
                let refined = format!("refined: {} cells to {}", r.cells_before, r.mesh.cells);
                forward.send(Event::JobLog { line: refined.clone() });
                if then_run { run(&forward) } else { Ok(refined) }
            })
        }
    };
    result.map_err(|e| e.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use vortek_protocol::GeometryFile;

    struct Dir(PathBuf);
    impl Drop for Dir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    /// A case without geometry files: enough for state and edits.
    fn case() -> Dir {
        let d = std::env::temp_dir().join(format!(
            "vortek-service-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join(CASE_FILE), "# my case\n[run]\niterations = 100\n").unwrap();
        Dir(d)
    }

    /// Sends a command and waits for the events answering it.
    fn ask(c: &mut Local, command: Command, until: impl Fn(&Event) -> bool) -> Vec<Event> {
        let id = c.send(command);
        let mut got = Vec::new();
        let t = Instant::now();
        while t.elapsed() < Duration::from_secs(10) {
            for m in c.poll() {
                if m.reply_to == Some(id) {
                    let done = until(&m.event);
                    got.push(m.event);
                    if done {
                        return got;
                    }
                }
            }
            std::thread::sleep(Duration::from_millis(10));
        }
        panic!("no answer: {got:?}");
    }

    fn state_of(events: &[Event]) -> State {
        events.iter().find_map(|e| if let Event::State(s) = e { Some(s.clone()) } else { None }).expect("a state")
    }

    #[test]
    fn open_edit_and_conflict() {
        let dir = case();
        let mut c = Local::new();
        let e = ask(&mut c, Command::Open { dir: dir.0.display().to_string() }, |e| matches!(e, Event::Results(_)));
        let s = state_of(&e);
        assert!(s.text.contains("iterations = 100"));
        // No geometry: a problem, but the case is open.
        assert!(s.problem.is_some());
        // An edit on the current revision goes in, comments stay.
        let e = ask(
            &mut c,
            Command::Edit {
                base: Some(s.revision.clone()),
                edits: vec![Edit::Set { keys: vec!["run".into(), "iterations".into()], value: "3000".into() }],
            },
            |e| matches!(e, Event::State(_) | Event::Rejected { .. }),
        );
        let s2 = state_of(&e);
        assert!(s2.text.contains("iterations = 3000") && s2.text.contains("# my case"), "{}", s2.text);
        assert_ne!(s2.revision, s.revision);
        // An edit on the old revision is rejected: the file changed since.
        let e = ask(
            &mut c,
            Command::Edit { base: Some(s.revision), edits: vec![Edit::Remove { keys: vec!["run".into()] }] },
            |e| matches!(e, Event::State(_) | Event::Rejected { .. }),
        );
        assert!(matches!(&e[0], Event::Rejected { reason } if reason.contains("changed since")), "{e:?}");
        // A value that is no TOML, or a case that is no case: rejected,
        // the file as it was.
        let e = ask(
            &mut c,
            Command::Edit {
                base: None,
                edits: vec![Edit::Set { keys: vec!["run".into(), "iterations".into()], value: "lots of".into() }],
            },
            |e| matches!(e, Event::State(_) | Event::Rejected { .. }),
        );
        assert!(matches!(&e[0], Event::Rejected { .. }), "{e:?}");
        let e = ask(
            &mut c,
            Command::Edit {
                base: None,
                edits: vec![Edit::Set { keys: vec!["run".into(), "iterations".into()], value: "\"many\"".into() }],
            },
            |e| matches!(e, Event::State(_) | Event::Rejected { .. }),
        );
        assert!(matches!(&e[0], Event::Rejected { .. }), "{e:?}");
        assert!(std::fs::read_to_string(dir.0.join(CASE_FILE)).unwrap().contains("iterations = 3000"));
    }

    #[test]
    fn changes_on_disk_come_as_state() {
        let dir = case();
        let mut c = Local::new();
        ask(&mut c, Command::Open { dir: dir.0.display().to_string() }, |e| matches!(e, Event::Results(_)));
        std::thread::sleep(Duration::from_millis(1100));
        std::fs::write(dir.0.join(CASE_FILE), "[run]\niterations = 7\n").unwrap();
        let t = Instant::now();
        loop {
            let got = c.poll().into_iter().find_map(|m| if let Event::State(s) = m.event { Some(s) } else { None });
            if let Some(s) = got {
                assert!(s.text.contains("iterations = 7"));
                break;
            }
            assert!(t.elapsed() < Duration::from_secs(5), "no state after the change");
            std::thread::sleep(Duration::from_millis(20));
        }
    }

    #[test]
    fn the_geometry_comes_again_only_when_it_changed() {
        let dir = case();
        let corners = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mut stl = String::from("solid body\n");
        for [a, b, c] in [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]] {
            stl += "facet normal 0 0 0\nouter loop\n";
            for p in [corners[a], corners[b], corners[c]] {
                stl += &format!("vertex {} {} {}\n", p[0], p[1], p[2]);
            }
            stl += "endloop\nendfacet\n";
        }
        std::fs::write(dir.0.join("body.stl"), stl + "endsolid body\n").unwrap();
        let text = "[geometry]\nfiles = [\"body.stl\"]\n[domain]\naround = { factor = 4 }\n[run]\niterations = 100\n";
        std::fs::write(dir.0.join(CASE_FILE), text).unwrap();
        let mut c = Local::new();
        let e = ask(&mut c, Command::Open { dir: dir.0.display().to_string() }, |e| matches!(e, Event::Results(_)));
        let first = e.iter().find_map(|e| if let Event::Geometry(g) = e { Some(g.clone()) } else { None });
        assert_eq!(first.expect("the geometry").triangles.len(), 4);

        let set = |keys: [&str; 2], value: &str| Command::Edit {
            base: None,
            edits: vec![Edit::Set { keys: keys.map(String::from).to_vec(), value: value.into() }],
        };
        ask(&mut c, set(["run", "iterations"], "200"), |e| matches!(e, Event::State(_)));
        std::thread::sleep(Duration::from_millis(600));
        assert!(c.poll().iter().all(|m| !matches!(m.event, Event::Geometry(_))), "the geometry came again");

        let e = ask(&mut c, set(["domain", "around"], "{ factor = 8 }"), |e| matches!(e, Event::Geometry(_)));
        let Some(Event::Geometry(g)) = e.last() else { unreachable!() };
        let (lo, hi) = g.domain_box.expect("a box");
        assert!((hi[0] - lo[0] - 8.0).abs() < 1e-9, "{lo:?} {hi:?}");
    }

    #[test]
    fn a_case_made_from_uploaded_geometry_opens() {
        let dir = case();
        std::fs::remove_file(dir.0.join(CASE_FILE)).unwrap();
        let stl = "solid lid\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid lid\n";
        let mut c = Local::new();
        let e = ask(&mut c, Command::Open { dir: dir.0.display().to_string() }, |_| true);
        assert!(matches!(&e[0], Event::Rejected { .. }), "no case there yet");
        let create = |files| Command::Create { dir: dir.0.display().to_string(), files, around: Some(4.0) };
        let e = ask(&mut c, create(vec![GeometryFile::with_contents("lid.stl", stl.as_bytes())]), |e| {
            matches!(e, Event::Results(_) | Event::Rejected { .. })
        });
        let s = state_of(&e);
        assert!(s.parts.contains(&"lid".to_owned()) && s.parts.contains(&"box_xmin".to_owned()), "{:?}", s.parts);
        assert!(s.text.contains("[boundary.lid]"));
        // Once only.
        let e = ask(&mut c, create(vec![GeometryFile::with_contents("lid.stl", stl.as_bytes())]), |_| true);
        assert!(matches!(&e[0], Event::Rejected { .. }));
    }

    #[test]
    fn nothing_before_a_case_is_open() {
        let mut c = Local::new();
        let e = ask(&mut c, Command::GetState, |_| true);
        assert!(matches!(&e[0], Event::Rejected { .. }));
    }
}
