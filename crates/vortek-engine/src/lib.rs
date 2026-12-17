//! The Vortek pipeline: a case folder with a `case.toml` and its geometry
//! goes in; a mesh, an OpenFOAM set-up and a run come out.
//!
//! - [`mesh()`]: the geometry meshed with the poly-hexcore mesher, written
//!   to `constant/polyMesh`.
//! - [`setup()`]: fields, physics and numerics for the mesh's patches,
//!   from the case's physics and boundary conditions.
//! - [`run()`]: the solver, through the OpenFOAM installation found.
//!
//! The generated files are plain OpenFOAM and run without Vortek. Files
//! edited by hand are kept: see [`tracking`].

pub mod forces;
pub mod geometry;
pub mod init;
pub mod mesh;
pub mod meshview;
pub mod physics;
pub mod refine;
pub mod run;
pub mod snappy;
pub mod tracking;

use std::fmt;
use std::path::{Path, PathBuf};

pub use mesh::{MeshSummary, mesh};
pub use run::{Progress, RunReport, RunStatus, run, run_status, run_with};
pub use tracking::WriteReport;
use vortek_case::{Case, CaseError, CaseFile};

/// The name of the case file in a case folder.
pub const CASE_FILE: &str = "case.toml";

#[derive(Debug)]
pub enum EngineError {
    /// `case.toml` is missing or not valid.
    Case {
        path: PathBuf,
        error: CaseError,
    },
    Io {
        path: PathBuf,
        error: std::io::Error,
    },
    /// Anything else, said in words.
    Message(String),
}

impl fmt::Display for EngineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            EngineError::Case { path, error } => write!(f, "{}: {error}", path.display()),
            EngineError::Io { path, error } => write!(f, "{}: {error}", path.display()),
            EngineError::Message(m) => f.write_str(m),
        }
    }
}

impl std::error::Error for EngineError {}

pub(crate) fn io(path: &Path) -> impl FnOnce(std::io::Error) -> EngineError + '_ {
    move |error| EngineError::Io { path: path.to_owned(), error }
}

pub(crate) fn message(m: impl Into<String>) -> EngineError {
    EngineError::Message(m.into())
}

/// A case folder and its `case.toml`.
#[derive(Clone, Debug)]
pub struct Project {
    pub dir: PathBuf,
    pub file: CaseFile,
}

impl Project {
    pub fn open(dir: impl AsRef<Path>) -> Result<Project, EngineError> {
        let dir = dir.as_ref().to_owned();
        let path = dir.join(CASE_FILE);
        let text = std::fs::read_to_string(&path).map_err(io(&path))?;
        let file = CaseFile::parse(&text).map_err(|error| EngineError::Case { path, error })?;
        Ok(Project { dir, file })
    }

    pub fn case(&self) -> &Case {
        self.file.case()
    }

    /// The folder's name.
    pub fn name(&self) -> String {
        let dir = std::fs::canonicalize(&self.dir).unwrap_or_else(|_| self.dir.clone());
        dir.file_name().map_or_else(|| "case".into(), |n| n.to_string_lossy().into_owned())
    }

    pub fn path(&self, relative: impl AsRef<Path>) -> PathBuf {
        self.dir.join(relative)
    }
}

/// The number of cells of the case's mesh, from the note in the header of
/// its `owner` file (`nCells:...`, as OpenFOAM and the mesher write it).
pub fn mesh_cells(project: &Project) -> Option<usize> {
    use std::io::Read;
    let mut head = vec![0u8; 4096];
    let n = std::fs::File::open(project.path("constant/polyMesh/owner")).ok()?.read(&mut head).ok()?;
    let text = String::from_utf8_lossy(&head[..n]);
    let at = text.find("nCells:")? + "nCells:".len();
    text[at..].chars().take_while(|c| c.is_ascii_digit()).collect::<String>().parse().ok()
}

/// Removes saved time and processor folders so the next run starts fresh
/// from time 0.
pub fn clear_results(project: &Project) -> Result<Vec<String>, EngineError> {
    mesh::remove_results(project)
}

/// Fields, physics and numerics for the case's mesh, written to the case
/// folder; files edited by hand are kept unless `force`.
pub fn setup(project: &Project, force: bool) -> Result<WriteReport, EngineError> {
    let boundary = project.path("constant/polyMesh/boundary");
    let text = std::fs::read_to_string(&boundary)
        .map_err(|_| message(format!("no mesh in {}: mesh the case first", project.dir.display())))?;
    let patches =
        vortek_foam::boundary::read_boundary(&text).map_err(|e| message(format!("{}: {e}", boundary.display())))?;
    let geometry = geometry::load(project)?;
    let files = physics::files(project.case(), &patches, &geometry, mesh_cells(project))?;
    let mut report = tracking::write_files(&project.dir, &files, &project.case().openfoam, force)?;
    // The run scripts are programs.
    for script in ["Allrun", "Allrun.pre"] {
        let path = project.path(script);
        if path.is_file() {
            use std::os::unix::fs::PermissionsExt;
            let mut perm = std::fs::metadata(&path).map_err(io(&path))?.permissions();
            perm.set_mode(perm.mode() | 0o755);
            std::fs::set_permissions(&path, perm).map_err(io(&path))?;
        }
    }
    // Results start from the initial fields, physical properties and time mode:
    // when any of those change, carrying on from the latest time would quietly
    // keep the old solution.
    if report.written.iter().any(|f| f.starts_with("0/") || f.starts_with("constant/"))
        || run::stamp_changed(project, &files)
    {
        report.stale_results_removed = mesh::remove_results(project)?;
    }
    run::record_stamp(project, &files);
    // ParaView opens a case through an empty marker file.
    let marker = project.path("case.foam");
    if !marker.exists() {
        std::fs::write(&marker, "").map_err(io(&marker))?;
    }
    Ok(report)
}
