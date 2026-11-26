//! Running the solver.
//!
//! OpenFOAM is found the way its users have it: the solver on the `PATH`
//! (a shell with OpenFOAM's `bashrc` sourced), or else the `openfoam`
//! launcher that runs an application in OpenFOAM's environment.
//! `VORTEK_OPENFOAM` names another launcher. With more than one process
//! the case is decomposed, run with `mpirun` and the last time
//! reconstructed. Every application writes `log.<application>`.
//!
//! The solver's output is read as it comes: each time step's initial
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

/// Runs an application to its end, its output into `log.<name>`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_logged(
    launcher: &Launcher,
    dir: &Path,
    log_name: &str,
    application: &str,
    args: &[&str],
    append: bool,
    cancel: Option<&AtomicBool>,
    mut each_line: impl FnMut(&str),
) -> Result<PathBuf, EngineError> {
    let log_path = dir.join(format!("log.{log_name}"));
    let mut log = std::fs::OpenOptions::new()
        .create(true)
        .write(true)
        .append(append)
        .truncate(!append)
        .open(&log_path)
        .map_err(io(&log_path))?;
    let mut child = command(launcher, dir, application, args)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| message(format!("cannot start {application}: {e}")))?;
    // Errors come on stderr; collect them in the log after the output.
    let stderr = child.stderr.take();
    let err_thread = std::thread::spawn(move || {
        let mut text = String::new();
        if let Some(mut s) = stderr {
            let _ = std::io::Read::read_to_string(&mut s, &mut text);
        }
        text
    });
    if let Some(out) = child.stdout.take() {
        for line in BufReader::new(out).lines() {
            let line = line.map_err(io(&log_path))?;
            writeln!(log, "{line}").map_err(io(&log_path))?;
            each_line(&line);
            if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
                let _ = child.kill();
                let _ = child.wait();
                return Err(message(format!("{application} stopped")));
            }
        }
    }
    let status = child.wait().map_err(|e| message(format!("{application}: {e}")))?;
    let err = err_thread.join().unwrap_or_default();
    log.write_all(err.as_bytes()).map_err(io(&log_path))?;
    if !status.success() {
        let tail: Vec<&str> = err.lines().filter(|l| !l.trim().is_empty()).collect();
        let tail = tail[tail.len().saturating_sub(12)..].join("\n");
        return Err(message(format!("{application} failed ({status}); the end of {}:\n{tail}", log_path.display())));
    }
    Ok(log_path)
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
    let control =
        read_dict(&dir.join("system/controlDict")).map_err(|_| message("no set-up: set the case up first"))?;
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
    // An interrupted run goes on from its last saved time: in the
    // processor folders if it ran in parallel (they are removed when the
    // mesh or the initial fields change), else in the case folder.
    let resumed_from = if processes > 1 {
        let complete = (0..processes).all(|i| dir.join(format!("processor{i}")).is_dir())
            && !dir.join(format!("processor{processes}")).exists();
        if complete { latest_time(&dir.join("processor0")) } else { None }
    } else {
        latest_time(dir)
    };

    let mut watch = Watch::default();
    let mut last = Progress::default();
    let log = {
        let mut each_line = |line: &str| {
            if let Some(p) = watch.line(line) {
                progress(&p);
                last = p;
            }
        };
        if processes > 1 {
            if resumed_from.is_none() {
                run_logged(&launcher, dir, "decomposePar", "decomposePar", &["-force"], false, Some(cancel), |_| {})?;
            }
            let np = processes.to_string();
            let args = ["-np", &np, &solver, "-parallel"];
            let log = run_logged(
                &launcher,
                dir,
                &solver,
                "mpirun",
                &args,
                resumed_from.is_some(),
                Some(cancel),
                &mut each_line,
            )?;
            run_logged(
                &launcher,
                dir,
                "reconstructPar",
                "reconstructPar",
                &["-latestTime"],
                false,
                Some(cancel),
                |_| {},
            )?;
            // The results are whole again; the pieces are only in the way.
            if let Ok(entries) = std::fs::read_dir(dir) {
                for e in entries.flatten() {
                    if e.file_name().to_string_lossy().starts_with("processor") {
                        std::fs::remove_dir_all(e.path()).map_err(io(&e.path()))?;
                    }
                }
            }
            log
        } else {
            run_logged(&launcher, dir, &solver, &solver, &[], resumed_from.is_some(), Some(cancel), &mut each_line)?
        }
    };
    // The last step ends with the solver, not with a new step.
    let done = std::mem::take(&mut watch.current);
    if !done.time.is_empty() {
        progress(&done);
        last = done;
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
