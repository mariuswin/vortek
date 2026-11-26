//! Mesh, set-up, run and refinement on a thread of their own, telling the
//! window what they do through a channel.

use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, Sender, channel};
use std::time::{Duration, Instant};

use hexcoremesher::pipeline::{Observer, Stage};
use vortek_engine::refine::{RefineOptions, refine};
use vortek_engine::{Progress, Project, mesh, run_with, setup};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Mesh,
    Setup,
    Run,
    Refine,
}

impl Kind {
    pub fn doing(self) -> &'static str {
        match self {
            Kind::Mesh => "meshing",
            Kind::Setup => "setting up",
            Kind::Run => "running",
            Kind::Refine => "refining",
        }
    }
}

pub enum Event {
    Log(String),
    Stage(String),
    Progress(Progress),
    Finished(Result<String, String>),
}

pub struct Job {
    pub kind: Kind,
    pub stage: String,
    pub started: Instant,
    rx: Receiver<Event>,
    cancel: Arc<AtomicBool>,
}

/// Passes the mesher's report on.
struct Forward {
    tx: Sender<Event>,
    cancel: Arc<AtomicBool>,
}

impl Observer for Forward {
    fn start(&mut self, stage: Stage) {
        let _ = self.tx.send(Event::Stage(stage.name().to_owned()));
    }

    fn step(&mut self, stage: Stage, elapsed: Duration, detail: &str) {
        let _ = self.tx.send(Event::Log(format!("{:>10}  {elapsed:>7.2?}  {detail}", stage.name())));
    }

    fn log(&mut self, line: &str) {
        for l in line.lines() {
            let _ = self.tx.send(Event::Log(l.to_owned()));
        }
    }

    fn cancelled(&self) -> bool {
        self.cancel.load(Ordering::Relaxed)
    }
}

impl Job {
    pub fn start(kind: Kind, dir: PathBuf) -> Job {
        let (tx, rx) = channel();
        let cancel = Arc::new(AtomicBool::new(false));
        let (tx2, cancel2) = (tx.clone(), cancel.clone());
        std::thread::spawn(move || {
            let result = work(kind, dir, &tx2, &cancel2);
            let _ = tx2.send(Event::Finished(result));
        });
        Job { kind, stage: String::new(), started: Instant::now(), rx, cancel }
    }

    pub fn stop(&self) {
        self.cancel.store(true, Ordering::Relaxed);
    }

    /// Everything that came in since the last call.
    pub fn events(&mut self) -> Vec<Event> {
        let events: Vec<Event> = self.rx.try_iter().collect();
        for e in &events {
            if let Event::Stage(s) = e {
                self.stage = s.clone();
            }
        }
        events
    }
}

fn work(kind: Kind, dir: PathBuf, tx: &Sender<Event>, cancel: &Arc<AtomicBool>) -> Result<String, String> {
    let project = Project::open(&dir).map_err(|e| e.to_string())?;
    let mut forward = Forward { tx: tx.clone(), cancel: cancel.clone() };
    let mut progress = |p: &Progress| {
        let _ = tx.send(Event::Progress(p.clone()));
    };
    let run = |progress: &mut dyn FnMut(&Progress)| {
        let _ = tx.send(Event::Stage("solver".into()));
        run_with(&project, progress, cancel).map(|r| format!("{} finished on {} process(es)", r.solver, r.processes))
    };
    let result = match kind {
        Kind::Mesh => mesh(&project, &mut forward).map(|m| {
            format!(
                "meshed: {} cells, non-orthogonality max {:.1} deg, skewness max {:.2}",
                m.cells, m.max_non_ortho_deg, m.max_skewness
            )
        }),
        Kind::Setup => setup(&project, false).map(|r| {
            let mut s = format!("set up: {} written, {} unchanged", r.written.len(), r.unchanged.len());
            if !r.kept.is_empty() {
                s += &format!("; kept as changed by hand: {}", r.kept.join(", "));
            }
            s
        }),
        Kind::Run => run(&mut progress),
        Kind::Refine => refine(&project, &RefineOptions::default(), &mut forward).and_then(|r| {
            let _ = tx.send(Event::Log(format!("refined: {} cells to {}", r.cells_before, r.mesh.cells)));
            run(&mut progress)
        }),
    };
    result.map_err(|e| e.to_string())
}
