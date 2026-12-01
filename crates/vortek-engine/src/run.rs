//! Running the solver.
//!
//! OpenFOAM is found the way its users have it: the solver on the `PATH`
//! (a shell with OpenFOAM's `bashrc` sourced), or else the `openfoam`
//! launcher that runs an application in OpenFOAM's environment.
//! `VORTEK_OPENFOAM` names another launcher.
//!
//! A run is the case's own `Allrun` script, which the set-up writes in
//! OpenFOAM's style (its RunFunctions: `runParallel`, `runApplication`):
//! `Allrun.pre` decomposes the mesh in parallel (redistributePar),
//! renumbers its cells and starts the flow from a potential flow; `Allrun`
//! runs the solver, on from the latest saved time. The results stay
//! decomposed. Every application writes `log.<application>`, the script
//! itself `log.Allrun`; anyone can run `./Allrun` without Vortek.
//!
//! The solver's log is read as it grows: each time step's initial
//! residuals go to a callback.

use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicBool, Ordering};

use vortek_foam::dict::Document;

use crate::{EngineError, Project, io, message};

/// How OpenFOAM applications are started.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Launcher {
    /// On the `PATH`.
    Direct,
    /// Through a launcher command: `<launcher> <application> <args>`.
    Via(String),
}

/// Where a run stands, after each time step.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Progress {
    /// The time (the iteration, for steady solvers), as the solver prints it.
    pub time: String,
    /// Initial residual of each field solved in the step (the first
    /// solution of the step for fields solved several times).
    pub residuals: Vec<(String, f64)>,
}

#[derive(Clone, Debug)]
pub struct RunReport {
    pub solver: String,
    pub processes: usize,
    pub log: PathBuf,
    /// The last time step's progress.
    pub last: Progress,
    /// The saved time an interrupted run went on from.
    pub resumed_from: Option<String>,
}

/// The latest time folder after 0 in `dir`, by name.
pub fn latest_time(dir: &Path) -> Option<String> {
    let entries = std::fs::read_dir(dir).ok()?;
    entries
        .flatten()
        .filter(|e| e.path().is_dir())
        .filter_map(|e| {
            let name = e.file_name().to_string_lossy().into_owned();
            let t: f64 = name.parse().ok()?;
            (t > 0.0).then_some((t, name))
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, name)| name)
}

fn on_path(program: &str) -> bool {
    std::env::var_os("PATH").is_some_and(|paths| std::env::split_paths(&paths).any(|d| d.join(program).is_file()))
}

/// The way to start `application`.
pub fn launcher(application: &str) -> Result<Launcher, EngineError> {
    if let Ok(l) = std::env::var("VORTEK_OPENFOAM")
        && !l.is_empty()
    {
        return Ok(Launcher::Via(l));
    }
    if on_path(application) {
        Ok(Launcher::Direct)
    } else if on_path("openfoam") {
        Ok(Launcher::Via("openfoam".into()))
    } else {
        Err(message(format!(
            "no OpenFOAM found: neither {application} nor the openfoam launcher is on the PATH (source OpenFOAM's etc/bashrc, or set VORTEK_OPENFOAM)"
        )))
    }
}

fn command(launcher: &Launcher, dir: &Path, application: &str, args: &[&str]) -> Command {
    let mut c = match launcher {
        Launcher::Direct => Command::new(application),
        Launcher::Via(l) => {
            let mut c = Command::new(l);
            c.arg(application);
            c
        }
    };
    c.args(args).current_dir(dir);
    // Open MPI refuses to run as root, which is what containers often are.
    c.env("OMPI_ALLOW_RUN_AS_ROOT", "1").env("OMPI_ALLOW_RUN_AS_ROOT_CONFIRM", "1");
    c
}

/// A shell command that has OpenFOAM's RunFunctions (`runParallel`,
/// `runApplication`, `getApplication`, ...) at hand.
pub(crate) fn with_run_functions(cmd: &str) -> String {
    format!(". \"${{WM_PROJECT_DIR:?}}/bin/tools/RunFunctions\" && {cmd}")
}

/// A file read as it grows, line by line.
struct Follow {
    path: PathBuf,
    offset: u64,
    partial: String,
}

impl Follow {
    fn new_lines(&mut self) -> Vec<String> {
        use std::io::{Read, Seek, SeekFrom};
        let Ok(mut f) = std::fs::File::open(&self.path) else { return Vec::new() };
        let len = f.metadata().map(|m| m.len()).unwrap_or(0);
        if len < self.offset {
            // Started again from scratch (a log overwritten).
            self.offset = 0;
            self.partial.clear();
        }
        if f.seek(SeekFrom::Start(self.offset)).is_err() {
            return Vec::new();
        }
        let mut buf = Vec::new();
        let n = f.read_to_end(&mut buf).unwrap_or(0);
        self.offset += n as u64;
        self.partial.push_str(&String::from_utf8_lossy(&buf));
        let mut lines: Vec<String> = self.partial.split('\n').map(str::to_owned).collect();
        self.partial = lines.pop().unwrap_or_default();
        lines
    }
}

/// Stops a process group: politely first, then for good.
fn stop_group(pgid: u32, child: &mut std::process::Child) {
    let _ = Command::new("kill").args(["-TERM", &format!("-{pgid}")]).status();
    for _ in 0..50 {
        if matches!(child.try_wait(), Ok(Some(_))) {
            return;
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    let _ = Command::new("kill").args(["-KILL", &format!("-{pgid}")]).status();
    let _ = child.wait();
}

/// The last lines of the OpenFOAM log written last in `dir` (where a
/// failed script stopped), with its name.
fn newest_log_tail(dir: &Path, skip: &Path) -> Option<(PathBuf, String)> {
    let newest = std::fs::read_dir(dir)
        .ok()?
        .flatten()
        .filter(|e| {
            let name = e.file_name().to_string_lossy().into_owned();
            name.starts_with("log.") && !name.starts_with("log.vortek") && e.path() != skip
        })
        .filter_map(|e| Some((e.metadata().ok()?.modified().ok()?, e.path())))
        .max_by_key(|(t, _)| *t)?
        .1;
    let text = std::fs::read_to_string(&newest).ok()?;
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    Some((newest, lines[lines.len().saturating_sub(15)..].join("\n")))
}

/// Runs `program` (a script, or `sh -c` with a command) in OpenFOAM's
/// environment, in a process group of its own so that stopping it stops
/// everything it started (mpirun and the solver processes), its output into
/// `log_path`. Follows `follow` from the given offset, if any, handing its
/// new lines to `each_line` as they come. Lines `vortek: step <name>` of
/// the output are the script saying where it is.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_script(
    launcher: &Launcher,
    dir: &Path,
    program: &str,
    args: &[&str],
    log_path: &Path,
    follow: Option<(PathBuf, u64)>,
    cancel: Option<&AtomicBool>,
    mut each_line: impl FnMut(&str),
) -> Result<(), EngineError> {
    use std::os::unix::process::CommandExt;
    let mut log = std::fs::File::create(log_path).map_err(io(log_path))?;
    let mut cmd = command(launcher, dir, program, args);
    cmd.process_group(0).stdout(Stdio::piped()).stderr(Stdio::piped());
    let mut child = cmd.spawn().map_err(|e| message(format!("cannot start {program}: {e}")))?;
    let pgid = child.id();
    let (tx, rx) = std::sync::mpsc::channel::<String>();
    let out = child.stdout.take().map(|s| Box::new(s) as Box<dyn std::io::Read + Send>);
    let err = child.stderr.take().map(|s| Box::new(s) as Box<dyn std::io::Read + Send>);
    for stream in [out, err].into_iter().flatten() {
        let tx = tx.clone();
        std::thread::spawn(move || {
            for line in BufReader::new(stream).lines().map_while(Result::ok) {
                if tx.send(line).is_err() {
                    break;
                }
            }
        });
    }
    drop(tx);
    let mut follow = follow.map(|(path, offset)| Follow { path, offset, partial: String::new() });
    let mut step = String::new();
    let note = |line: &str, log: &mut std::fs::File, step: &mut String| {
        let _ = writeln!(log, "{line}");
        if let Some(s) = line.strip_prefix("vortek: step ") {
            *step = s.trim().to_owned();
        }
    };
    let status = loop {
        while let Ok(line) = rx.try_recv() {
            note(&line, &mut log, &mut step);
        }
        if let Some(f) = follow.as_mut() {
            for line in f.new_lines() {
                each_line(&line);
            }
        }
        if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
            stop_group(pgid, &mut child);
            return Err(message(format!("{program} stopped")));
        }
        match child.try_wait() {
            Ok(Some(status)) => break status,
            Ok(None) => std::thread::sleep(std::time::Duration::from_millis(200)),
            Err(e) => return Err(message(format!("{program}: {e}"))),
        }
    };
    for line in rx.iter() {
        note(&line, &mut log, &mut step);
    }
    if let Some(f) = follow.as_mut() {
        for line in f.new_lines() {
            each_line(&line);
        }
        if !f.partial.is_empty() {
            each_line(&std::mem::take(&mut f.partial));
        }
    }
    if !status.success() {
        let at = if step.is_empty() { String::new() } else { format!(" at step {step}") };
        let tail = newest_log_tail(dir, log_path)
            .map(|(p, t)| format!("; the end of {}:\n{t}", p.display()))
            .unwrap_or_default();
        return Err(message(format!("{program} failed{at} ({status}){tail}")));
    }
    Ok(())
}

/// The processor folders of a decomposed case.
pub fn processor_dirs(dir: &Path) -> Vec<PathBuf> {
    let mut out: Vec<PathBuf> = std::fs::read_dir(dir)
        .map(|r| {
            r.flatten()
                .filter(|e| e.path().is_dir() && e.file_name().to_string_lossy().strip_prefix("processor").is_some_and(|n| n.parse::<u32>().is_ok()))
                .map(|e| e.path())
                .collect()
        })
        .unwrap_or_default();
    out.sort_by_key(|p| p.file_name().and_then(|n| n.to_string_lossy().strip_prefix("processor").and_then(|n| n.parse::<u32>().ok())));
    out
}

/// The logs of getting a case ready to run (`Allrun.pre`): without them
/// `Allrun` gets it ready again.
pub(crate) fn remove_preparation_logs(dir: &Path) -> Result<(), EngineError> {
    for name in ["log.redistributePar.decompose", "log.renumberMesh", "log.potentialFoam"] {
        let p = dir.join(name);
        if p.exists() {
            std::fs::remove_file(&p).map_err(io(&p))?;
        }
    }
    Ok(())
}

/// Reads time steps and residuals from solver output.
#[derive(Default)]
struct Watch {
    current: Progress,
}

impl Watch {
    /// Feeds a line; returns the finished step when a new one starts.
    fn line(&mut self, line: &str) -> Option<Progress> {
        if let Some(t) = line.strip_prefix("Time = ") {
            let done = std::mem::take(&mut self.current);
            self.current.time = t.trim().to_owned();
            return (!done.time.is_empty()).then_some(done);
        }
        // "smoothSolver:  Solving for Ux, Initial residual = 1, Final residual = ..."
        let rest = line.split_once("Solving for ")?.1;
        let (field, rest) = rest.split_once(", Initial residual = ")?;
        let value: f64 = rest.split(',').next()?.trim().parse().ok()?;
        if !self.current.residuals.iter().any(|(f, _)| f == field) {
            self.current.residuals.push((field.to_owned(), value));
        }
        None
    }
}

/// The time steps and residuals in the output of a solver, such as its
/// log of an earlier run.
pub fn residual_history(output: &str) -> Vec<Progress> {
    let mut w = Watch::default();
    let mut all: Vec<Progress> = output.lines().filter_map(|l| w.line(l)).collect();
    if !w.current.time.is_empty() {
        all.push(w.current);
    }
    // A run that went on after an interruption repeats the steps after its
    // last saved time: the later ones count.
    let mut steps: Vec<Progress> = Vec::with_capacity(all.len());
    for p in all {
        let t = p.time.parse::<f64>().ok();
        while let (Some(t), Some(last)) = (t, steps.last().and_then(|l| l.time.parse::<f64>().ok())) {
            if last < t {
                break;
            }
            steps.pop();
        }
        steps.push(p);
    }
    steps
}

pub(crate) fn read_dict(path: &Path) -> Result<Document, EngineError> {
    let text = std::fs::read_to_string(path).map_err(io(path))?;
    Document::parse(&text).map_err(|e| message(format!("{}: {e}", path.display())))
}

/// Runs the case's solver on its set-up; `progress` sees every time step.
pub fn run(project: &Project, progress: &mut dyn FnMut(&Progress)) -> Result<RunReport, EngineError> {
    run_with(project, progress, &AtomicBool::new(false))
}

/// [`run`], stopped (the solver killed) when `cancel` is set.
pub fn run_with(
    project: &Project,
    progress: &mut dyn FnMut(&Progress),
    cancel: &AtomicBool,
) -> Result<RunReport, EngineError> {
    let dir = &project.dir;
    if !dir.join("constant/polyMesh/boundary").is_file() {
        return Err(message("no mesh: mesh the case first"));
    }
    let control_path = dir.join("system/controlDict");
    if !control_path.is_file() {
        return Err(message("no set-up: set the case up first"));
    }
    // A controlDict that is there but cannot be read says why, rather than
    // claiming there is no set-up at all.
    let control = read_dict(&control_path)?;
    let solver = control
        .get("application")
        .map(|e| control.value_text(e))
        .ok_or_else(|| message("system/controlDict names no application"))?;
    let processes = read_dict(&dir.join("system/decomposeParDict"))
        .ok()
        .and_then(|d| d.get("numberOfSubdomains").and_then(|e| d.value_text(e).parse::<usize>().ok()))
        .unwrap_or(1)
        .max(1);
    let launcher = launcher(&solver)?;
    // Pieces of a decomposition for another number of processes (or one
    // not wanted any more) are of no use: the case gets ready again.
    let pieces = processor_dirs(dir);
    let fits = if processes > 1 { pieces.len() == processes } else { pieces.is_empty() };
    if !fits {
        // Another number of processes than the results were computed on:
        // their latest time put together first (with as many processes as
        // there are pieces), so that the run goes on from it.
        if latest_time(&dir.join("processor0")).is_some() {
            let cmd = format!(
                "runParallel -np {} -s reconstruct -o redistributePar -reconstruct -latestTime -overwrite",
                pieces.len()
            );
            run_script(&launcher, dir, "sh", &["-c", &with_run_functions(&cmd)], &dir.join("log.Allrun.reconstruct"), None, Some(cancel), |_| {})?;
        }
        for p in &pieces {
            std::fs::remove_dir_all(p).map_err(io(p))?;
        }
        remove_preparation_logs(dir)?;
    }
    // An interrupted run goes on from its last saved time (startFrom
    // latestTime): in the processor folders if it runs in parallel.
    let resumed_from = if processes > 1 { latest_time(&dir.join("processor0")) } else { latest_time(dir) };
    let script = dir.join("Allrun");
    if !script.is_file() {
        return Err(message("no Allrun: set the case up first"));
    }
    {
        use std::os::unix::fs::PermissionsExt;
        for s in [script.clone(), dir.join("Allrun.pre")] {
            if let Ok(meta) = std::fs::metadata(&s) {
                let mut perm = meta.permissions();
                if perm.mode() & 0o100 == 0 {
                    perm.set_mode(perm.mode() | 0o755);
                    std::fs::set_permissions(&s, perm).map_err(io(&s))?;
                }
            }
        }
    }
    // The solver's log: read from where it ends when the run goes on,
    // from the start otherwise (Allrun writes it anew then).
    let log = dir.join(format!("log.{solver}"));
    let offset = match &resumed_from {
        Some(_) => std::fs::metadata(&log).map(|m| m.len()).unwrap_or(0),
        None => {
            let _ = std::fs::remove_file(&log);
            0
        }
    };
    let mut watch = Watch::default();
    let mut last = Progress::default();
    run_script(&launcher, dir, "./Allrun", &[], &dir.join("log.Allrun"), Some((log.clone(), offset)), Some(cancel), |line| {
        if let Some(p) = watch.line(line) {
            progress(&p);
            last = p;
        }
    })?;
    if !watch.current.time.is_empty() {
        let p = std::mem::take(&mut watch.current);
        progress(&p);
        last = p;
    }
    Ok(RunReport { solver, processes, log, last, resumed_from })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_restart_replaces_the_steps_it_repeats() {
        let log = "Time = 1\nGAMG:  Solving for p, Initial residual = 1, Final residual = 0.1, No Iterations 2\nTime = 2\nGAMG:  Solving for p, Initial residual = 0.5, Final residual = 0.1, No Iterations 2\nTime = 3\nGAMG:  Solving for p, Initial residual = 0.4, Final residual = 0.1, No Iterations 2\nTime = 2\nGAMG:  Solving for p, Initial residual = 0.45, Final residual = 0.1, No Iterations 2\nTime = 3\nGAMG:  Solving for p, Initial residual = 0.3, Final residual = 0.1, No Iterations 2\n";
        let steps = residual_history(log);
        let times: Vec<&str> = steps.iter().map(|s| s.time.as_str()).collect();
        assert_eq!(times, ["1", "2", "3"]);
        assert_eq!(steps[2].residuals, [("p".to_owned(), 0.3)]);
    }

    #[test]
    fn residuals_by_time_step() {
        let out = "Time = 1\n\nsmoothSolver:  Solving for Ux, Initial residual = 1, Final residual = 0.05, No Iterations 2\nsmoothSolver:  Solving for Uy, Initial residual = 0.5, Final residual = 0.01, No Iterations 2\nGAMG:  Solving for p, Initial residual = 1, Final residual = 0.04, No Iterations 7\nGAMG:  Solving for p, Initial residual = 0.2, Final residual = 0.01, No Iterations 3\nExecutionTime = 0.1 s\n\nTime = 2\n\nGAMG:  Solving for p, Initial residual = 0.1, Final residual = 0.004, No Iterations 7\n";
        let mut w = Watch::default();
        let steps: Vec<Progress> = out.lines().filter_map(|l| w.line(l)).collect();
        assert_eq!(steps.len(), 1);
        assert_eq!(steps[0].time, "1");
        assert_eq!(steps[0].residuals, [("Ux".to_owned(), 1.0), ("Uy".to_owned(), 0.5), ("p".to_owned(), 1.0)]);
        assert_eq!(w.current.time, "2");
        assert_eq!(w.current.residuals, [("p".to_owned(), 0.1)]);
    }
}
