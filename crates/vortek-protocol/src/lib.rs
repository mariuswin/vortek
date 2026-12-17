//! The protocol between Vortek's clients and its engine: commands in,
//! events out.
//!
//! The clients are Vortek Studio (native, or in the browser), scripts and
//! AI agents. All of them say the same things, whether the engine runs in
//! the same process (Studio on the desktop) or behind a WebSocket
//! (`vortek serve`, the hosted service). The messages are plain JSON, one
//! per line or frame:
//!
//! ```json
//! {"id":1,"command":"open","dir":"/home/me/cases/ahmed"}
//! {"id":2,"command":"edit","base":"7f3a…","edits":[{"op":"set","keys":["run","iterations"],"value":"3000"}]}
//! {"id":3,"command":"start","job":{"kind":"run"}}
//! ```
//!
//! and the engine answers with events, those caused by a command marked
//! with its `id` in `reply_to`:
//!
//! ```json
//! {"reply_to":2,"event":"state","name":"ahmed","revision":"9c21…", …}
//! {"event":"job_progress","step":{"time":"120","residuals":[["Ux",0.0012],["p",0.045]]}}
//! ```
//!
//! Everything about a case lives in its `case.toml`; edits change values
//! in it, and the engine writes the OpenFOAM files from it. An edit names
//! the revision of `case.toml` it was made on: if the file changed since
//! (someone else edited it, by hand, in Studio or as an agent), the edit
//! is rejected rather than overwriting the other change.
//!
//! The crate has no engine in it, so that the browser client (WebAssembly)
//! can use it as well.

use serde::{Deserialize, Serialize};

/// Changes when messages change in a way older clients cannot read.
pub const VERSION: u32 = 1;

/// A command with the number its answers will carry.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Request {
    pub id: u64,
    #[serde(flatten)]
    pub command: Command,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "command", rename_all = "snake_case")]
pub enum Command {
    /// Opens the case in a folder (on the machine the engine runs on).
    /// Answered with `state`, then `geometry` and `results`.
    Open { dir: String },
    /// Makes a case in a folder that has none (created if need be) from
    /// geometry files, for flow inside the geometry or round it in a box
    /// `around` times its size, and opens it. Answered as `open`, or with
    /// `rejected`.
    Create { dir: String, files: Vec<GeometryFile>, around: Option<f64> },
    /// The open case as it is now. Answered with `state`.
    GetState,
    /// The geometry, for a 3D view. Answered with `geometry`.
    GetGeometry,
    /// Residuals and forces of the last run, as far as it went. Answered
    /// with `results`.
    GetResults,
    /// Changes values in `case.toml`, all of them or none. `base` is the
    /// revision they were made on (from `state`); without it they apply to
    /// whatever is there. Answered with `state`, or `rejected`.
    Edit { base: Option<String>, edits: Vec<Edit> },
    /// Replaces `case.toml` as a whole, if `text` is a valid case.
    /// Answered with `state`, or `rejected`.
    Replace { base: Option<String>, text: String },
    /// Starts a job; one at a time. Answered with `job_started`, then
    /// `job_*` events while it works and `job_finished` at the end.
    Start { job: Job },
    /// Stops the running job. A run goes on from its last saved time when
    /// started again.
    Stop,
    /// The mesh's boundary faces and its worst faces. Answered with `mesh`.
    GetMesh,
    /// The mesh's cells cut by the plane where coordinate `axis` (0 x, 1 y,
    /// 2 z) is `position`. Answered with `cut`.
    GetCut { axis: u8, position: f64 },
}

/// A geometry file for a new case: the name it gets in the case's
/// `geometry/` folder, and either where the engine finds it or what is in
/// it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GeometryFile {
    pub name: String,
    /// A path on the machine the engine runs on.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub path: Option<String>,
    /// The contents, base64.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub data: Option<String>,
}

impl GeometryFile {
    /// A file the engine reads where it is.
    pub fn at(path: &std::path::Path) -> GeometryFile {
        let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
        GeometryFile { name, path: Some(path.display().to_string()), data: None }
    }

    /// A file sent along (from a browser).
    pub fn with_contents(name: &str, contents: &[u8]) -> GeometryFile {
        use base64::Engine;
        let data = base64::engine::general_purpose::STANDARD.encode(contents);
        GeometryFile { name: name.to_owned(), path: None, data: Some(data) }
    }

    /// The contents sent along, if they were.
    pub fn contents(&self) -> Option<Result<Vec<u8>, String>> {
        use base64::Engine;
        let data = self.data.as_ref()?;
        Some(
            base64::engine::general_purpose::STANDARD
                .decode(data)
                .map_err(|e| format!("{}: the contents are not base64: {e}", self.name)),
        )
    }
}

/// One change to `case.toml`. Keys go from the top, as in
/// `["boundary", "inlet", "velocity"]`; values are TOML, as written in the
/// file: `"\"40 m/s\""` (a string), `"3000"`, `"{ intensity = \"1 %\" }"`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "op", rename_all = "snake_case")]
pub enum Edit {
    /// Sets a value; tables on the way are created.
    Set { keys: Vec<String>, value: String },
    /// Replaces a table by one with these entries, in one step (values that
    /// only make sense together, a boundary's type and its velocity).
    SetTable { keys: Vec<String>, entries: Vec<(String, String)> },
    /// Removes a value or a table.
    Remove { keys: Vec<String> },
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Job {
    /// The mesh, from the geometry and the `[mesh]` settings.
    Mesh,
    /// The OpenFOAM files, from the case. With `force`, files changed by
    /// hand are written over too.
    Setup { force: bool },
    /// The solver, through the case's `Allrun`.
    Run,
    /// A finer mesh where the last solution needs it, started from that
    /// solution (`map`), then run (`then_run`).
    Refine { factor: f64, yplus: Option<f64>, map: bool, then_run: bool },
}

impl Job {
    /// What a job is doing, as a verb: "meshing", "running", ...
    pub fn doing(&self) -> &'static str {
        match self {
            Job::Mesh => "meshing",
            Job::Setup { .. } => "setting up",
            Job::Run => "running",
            Job::Refine { .. } => "refining",
        }
    }
}

/// An event with the command it answers, if any.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Message {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reply_to: Option<u64>,
    #[serde(flatten)]
    pub event: Event,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "event", rename_all = "snake_case")]
pub enum Event {
    /// The case as it is now: after `open`, an edit, or a change to its
    /// files on disk.
    State(State),
    Geometry(Geometry),
    Results(Results),
    Mesh(MeshSurface),
    Cut(Cut),
    /// A command that could not be carried out, and why.
    Rejected {
        reason: String,
    },
    JobStarted {
        job: Job,
    },
    /// A stage of the job began ("wall", "layers", ..., "solver").
    JobStage {
        stage: String,
    },
    /// A line of the job's report.
    JobLog {
        line: String,
    },
    /// A time step of the solver.
    JobProgress {
        step: Step,
    },
    /// The job ended; `summary` says how (or why it failed).
    JobFinished {
        job: Job,
        ok: bool,
        summary: String,
    },
}

/// Everything about the open case except the bulky parts.
/// What running the solver will do next on the current mesh and case.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RunState {
    /// No saved solution on disk: Run starts fresh from 0.
    #[default]
    Fresh,
    /// Physics or boundary settings changed since the saved solution: Rerun
    /// clears stale results and starts fresh from 0.
    Stale,
    /// A valid saved solution exists with iterations/time remaining: Continue
    /// resumes from `saved_time`.
    Continue,
    /// The run already converged or reached its target end time: Rerun clears
    /// results and starts fresh from 0 (raise iterations/end_time to continue).
    Done,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct State {
    pub dir: String,
    pub name: String,
    /// Changes whenever `case.toml` does; edits name the one they were
    /// made on.
    pub revision: String,
    /// `case.toml` as it is. Clients read the settings from it with the
    /// case model (`vortek-case`), which knows their meaning and defaults.
    pub text: String,
    /// Why the case cannot be meshed as it is (unreadable geometry, ...).
    pub problem: Option<String>,
    /// Every part a condition can be set on: the geometry's, then the
    /// sides of the box round it, if any.
    pub parts: Vec<String>,
    /// The sizes the mesher derives from the settings, in metres, by name
    /// ("layer stack", "cell at the wall", ...).
    pub sizes: Vec<(String, f64)>,
    /// Why there are no sizes, if there are none.
    pub sizes_problem: Option<String>,
    /// Faces of the mesh OpenFOAM complains about (failing the pyramid
    /// test, or over 70 degrees), if there is a mesh.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bad_faces: Option<usize>,
    /// What is off about the sizes, if anything (layers thicker than the
    /// cells next to them).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sizes_warning: Option<String>,
    /// Cells of the case's mesh, if it has one.
    pub cells: Option<usize>,
    /// What Run will do next (fresh, continue, stale rerun, or done rerun).
    #[serde(default)]
    pub run_state: RunState,
    /// Latest saved time folder on disk, if any.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub saved_time: Option<String>,
    /// The job running, if any.
    pub job: Option<Job>,
}

/// The mesh's boundary, for drawing.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct MeshSurface {
    pub patches: Vec<String>,
    pub points: Vec<[f32; 3]>,
    /// Face `i` is `face_points[face_start[i]..face_start[i + 1]]`.
    pub face_start: Vec<u32>,
    pub face_points: Vec<u32>,
    /// The patch of each face, an index into `patches`.
    pub face_patch: Vec<u32>,
    pub cells: usize,
    /// The lowest and highest corner of the mesh.
    pub bounds: ([f32; 3], [f32; 3]),
    /// The worst faces, worst first (at most a few hundred).
    pub bad: Vec<BadFace>,
}

/// A face OpenFOAM complains about: one that fails the pyramid test
/// (`angle` none), or one over 70 degrees of non-orthogonality.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BadFace {
    pub position: [f32; 3],
    pub angle: Option<f32>,
}

/// The cells a plane cuts: for each, the segments where its faces cross
/// the plane. Points are in the plane, given by the two axes after `axis`
/// in turn (for a cut along y: z, then x).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Cut {
    pub axis: u8,
    pub position: f64,
    pub points: Vec<[f32; 2]>,
    pub segments: Vec<[u32; 2]>,
    /// Cell `i`'s segments are `segments[cell_start[i]..cell_start[i + 1]]`.
    pub cell_start: Vec<u32>,
    /// Per cell: 0 hex, 1 prism layer, 2 polyhedron; plus 64 next to a
    /// face over 70 degrees, 128 next to one failing the pyramid test.
    pub cell_kind: Vec<u8>,
}

/// The geometry: triangles with their part.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Geometry {
    pub parts: Vec<String>,
    pub points: Vec<[f32; 3]>,
    pub triangles: Vec<[u32; 3]>,
    /// The part of every triangle, an index into `parts`.
    pub triangle_part: Vec<u32>,
    /// The box the mesher puts round the geometry, if the case asks for
    /// one: its lowest and highest corner.
    pub domain_box: Option<([f64; 3], [f64; 3])>,
}

/// One time step of a run (one iteration of a steady one).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Step {
    pub time: String,
    /// The initial residual of each field solved.
    pub residuals: Vec<(String, f64)>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Results {
    pub steps: Vec<Step>,
    pub forces: Vec<Forces>,
}

/// One `[forces.<name>]` report of the case.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Forces {
    pub name: String,
    pub patches: Vec<String>,
    /// The last values and the means over the last third of the run.
    pub summary: Option<ForceSummary>,
    /// Column names after the time (`Cd`, `Cl`, `CmPitch`, ...) and the
    /// rows: time, then the columns' values.
    pub columns: Vec<String>,
    pub rows: Vec<(f64, Vec<f64>)>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ForceSummary {
    pub iterations: usize,
    pub cd: f64,
    pub cl: f64,
    pub cd_mean: f64,
    pub cl_mean: f64,
    pub cd_range: (f64, f64),
}

/// A way to talk to an engine: in the same process, or over a WebSocket.
pub trait Connection {
    /// Sends a command; returns the id its answers will carry.
    fn send(&mut self, command: Command) -> u64;
    /// The events that came in since the last call.
    fn poll(&mut self) -> Vec<Message>;
}

/// A command as one line of JSON.
pub fn encode_request(r: &Request) -> String {
    serde_json::to_string(r).expect("requests always serialise")
}

pub fn decode_request(text: &str) -> Result<Request, serde_json::Error> {
    serde_json::from_str(text)
}

/// An event as one line of JSON.
pub fn encode_message(m: &Message) -> String {
    serde_json::to_string(m).expect("messages always serialise")
}

pub fn decode_message(text: &str) -> Result<Message, serde_json::Error> {
    serde_json::from_str(text)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn commands_read_as_documented() {
        let r = decode_request(
            r#"{"id":2,"command":"edit","base":"7f3a","edits":[{"op":"set","keys":["run","iterations"],"value":"3000"}]}"#,
        )
        .unwrap();
        assert_eq!(
            r,
            Request {
                id: 2,
                command: Command::Edit {
                    base: Some("7f3a".into()),
                    edits: vec![Edit::Set { keys: vec!["run".into(), "iterations".into()], value: "3000".into() }],
                },
            }
        );
        let r = decode_request(r#"{"id":3,"command":"start","job":{"kind":"run"}}"#).unwrap();
        assert_eq!(r.command, Command::Start { job: Job::Run });
        let r = decode_request(r#"{"id":4,"command":"get_state"}"#).unwrap();
        assert_eq!(r.command, Command::GetState);
    }

    #[test]
    fn everything_goes_there_and_back() {
        let requests = [
            Command::Open { dir: "/tmp/case".into() },
            Command::Create {
                dir: "/tmp/new".into(),
                files: vec![
                    GeometryFile::at(std::path::Path::new("/data/duct.stl")),
                    GeometryFile::with_contents("car.stl", b"solid car\nendsolid car\n"),
                ],
                around: Some(4.0),
            },
            Command::Replace { base: None, text: "[run]\niterations = 10\n".into() },
            Command::Start { job: Job::Refine { factor: 2.0, yplus: Some(50.0), map: true, then_run: true } },
            Command::Stop,
            Command::GetMesh,
            Command::GetCut { axis: 2, position: 0.25 },
        ];
        let car = GeometryFile::with_contents("car.stl", b"solid car\n");
        assert_eq!(car.contents(), Some(Ok(b"solid car\n".to_vec())));
        assert_eq!(GeometryFile::at(std::path::Path::new("/data/duct.stl")).name, "duct.stl");
        for (id, command) in requests.into_iter().enumerate() {
            let r = Request { id: id as u64, command };
            assert_eq!(decode_request(&encode_request(&r)).unwrap(), r);
        }
        let messages = [
            Message { reply_to: Some(1), event: Event::Rejected { reason: "no".into() } },
            Message {
                reply_to: None,
                event: Event::JobProgress { step: Step { time: "12".into(), residuals: vec![("Ux".into(), 1e-3)] } },
            },
            Message {
                reply_to: Some(2),
                event: Event::State(State { sizes_problem: Some("no geometry".into()), ..State::default() }),
            },
            Message { reply_to: None, event: Event::JobFinished { job: Job::Mesh, ok: true, summary: "done".into() } },
        ];
        for m in messages {
            assert_eq!(decode_message(&encode_message(&m)).unwrap(), m);
        }
        // No reply_to in the text when there is none.
        assert!(
            !encode_message(&Message { reply_to: None, event: Event::JobLog { line: "x".into() } })
                .contains("reply_to")
        );
    }
}
