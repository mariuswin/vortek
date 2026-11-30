//! `vortek`: a case from the command line.
//!
//!     vortek init <dir> <stl...> [--around F]   start a case
//!     vortek check [dir]                        read case.toml, show the sizes
//!     vortek mesh [dir]                         mesh the geometry
//!     vortek setup [dir] [--force]              write the OpenFOAM set-up
//!     vortek run [dir]                          run the solver
//!     vortek refine [dir] [--factor F]          refine from the solution, map it, run
//!     vortek report [dir]                       the force reports of the run
//!     vortek all [dir] [--force]                mesh, set up and run
//!     vortek protocol [--connect ADDRESS]       the protocol on stdin and stdout
//!     vortek serve [dir] [--listen ADDR]        serve the cases to a browser

use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::{Duration, Instant};

use clap::{Parser, Subcommand};
use hexcoremesher::pipeline::Print;
use vortek_case::Boundary;
use vortek_engine::{EngineError, Progress, Project, WriteReport, geometry, mesh, setup};

#[derive(Parser)]
#[command(name = "vortek", version, about = "CFD on OpenFOAM: mesh, set up and run a case described in its case.toml")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Start a case: a folder with the geometry and a case.toml to fill in.
    Init {
        dir: PathBuf,
        /// STL files (plain or gzipped); they are copied into the case.
        #[arg(required = true)]
        geometry: Vec<PathBuf>,
        /// Flow round the geometry, in a box this many times its size.
        #[arg(long)]
        around: Option<f64>,
    },
    /// Read case.toml, list the patches and the sizes the mesher derives.
    Check {
        #[arg(default_value = ".")]
        dir: PathBuf,
    },
    /// Mesh the geometry into constant/polyMesh.
    Mesh {
        #[arg(default_value = ".")]
        dir: PathBuf,
    },
    /// Write fields, physics and numerics for the mesh.
    Setup {
        #[arg(default_value = ".")]
        dir: PathBuf,
        /// Also replace files that were changed by hand.
        #[arg(long)]
        force: bool,
    },
    /// Run the solver.
    Run {
        #[arg(default_value = ".")]
        dir: PathBuf,
    },
    /// Refine the mesh from the solution, start from the old solution
    /// mapped onto the new mesh, and run again.
    Refine {
        #[arg(default_value = ".")]
        dir: PathBuf,
        /// How many times more cells to aim for.
        #[arg(long, default_value_t = 2.0)]
        factor: f64,
        /// Also size the first layer for this y+ from the wall shear.
        #[arg(long)]
        yplus: Option<f64>,
        /// Start from uniform flow instead of the old solution.
        #[arg(long)]
        no_map: bool,
        /// Stop before running.
        #[arg(long)]
        no_run: bool,
    },
    /// Show the force reports of the latest run.
    Report {
        #[arg(default_value = ".")]
        dir: PathBuf,
    },
    /// Mesh, set up and run.
    All {
        #[arg(default_value = ".")]
        dir: PathBuf,
        /// Also replace files that were changed by hand.
        #[arg(long)]
        force: bool,
    },
    /// Speak Vortek's protocol on standard input and output: one command
    /// per line of JSON in, one event per line out. For scripts and AI
    /// agents; Vortek Studio says the same things.
    Protocol {
        /// Talk to a vortek serve instead of working here: the address it
        /// printed.
        #[arg(long, value_name = "ADDRESS")]
        connect: Option<String>,
    },
    /// Serve Vortek to a browser: the cases are the folders under DIR, at
    /// the address printed.
    Serve {
        #[arg(default_value = ".")]
        dir: PathBuf,
        /// Where to listen. Only this machine can connect unless this is
        /// 0.0.0.0:PORT; across a network, put a proxy with TLS in front.
        #[arg(long, default_value_t = std::net::SocketAddr::from(([127, 0, 0, 1], vortek_server::PORT)))]
        listen: std::net::SocketAddr,
        /// The token in the address, instead of a new random one each time
        /// (also from VORTEK_TOKEN).
        #[arg(long)]
        token: Option<String>,
    },
}

fn main() -> ExitCode {
    let result = match Cli::parse().command {
        Command::Init { dir, geometry, around } => init(&dir, &geometry, around),
        Command::Check { dir } => check(&dir),
        Command::Mesh { dir } => do_mesh(&dir),
        Command::Setup { dir, force } => do_setup(&dir, force),
        Command::Run { dir } => do_run(&dir),
        Command::Protocol { connect: None } => protocol(),
        Command::Protocol { connect: Some(address) } => connect(&address),
        Command::Serve { dir, listen, token } => serve(&dir, listen, token),
        Command::Refine { dir, factor, yplus, no_map, no_run } => {
            do_refine(&dir, factor, yplus, !no_map).and_then(|()| if no_run { Ok(()) } else { do_run(&dir) })
        }
        Command::Report { dir } => Project::open(&dir).map(|p| report(&p)),
        Command::All { dir, force } => do_mesh(&dir).and_then(|()| do_setup(&dir, force)).and_then(|()| do_run(&dir)),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

type Result<T> = std::result::Result<T, EngineError>;

fn fail(m: impl Into<String>) -> EngineError {
    EngineError::Message(m.into())
}

fn init(dir: &Path, files: &[PathBuf], around: Option<f64>) -> Result<()> {
    if dir.join(vortek_engine::CASE_FILE).exists() {
        return Err(fail(format!("{} already has a case.toml", dir.display())));
    }
    let geo = dir.join("geometry");
    std::fs::create_dir_all(&geo).map_err(|e| fail(format!("{}: {e}", geo.display())))?;
    let mut paths = Vec::new();
    let mut parts = Vec::new();
    for f in files {
        let name = f.file_name().ok_or_else(|| fail(format!("{} is not a file", f.display())))?;
        parts.extend(geometry::parts_in_file(f)?);
        std::fs::copy(f, geo.join(name)).map_err(|e| fail(format!("{}: {e}", f.display())))?;
        paths.push(format!("\"geometry/{}\"", name.to_string_lossy()));
    }
    let mut t = String::from(
        "# A Vortek case. Values take units (\"40 m/s\", \"2 mm\"); plain numbers are SI.\n\
         # Every solid of an STL file is a patch; a file with one solid gives a patch\n\
         # named after the file.\n\n",
    );
    t += &format!("[geometry]\nfiles = [{}]\n\n", paths.join(", "));
    if let Some(f) = around {
        t += &format!(
            "[domain]\n# Flow round the geometry, in a box {f} times its size, its sides the patches\n# box_xmin ... box_zmax.\naround = {{ factor = {f} }}\n\n"
        );
    }
    t += "[mesh]\n# first_layer_height = \"1 mm\"      # default: the top layer half the cell at the wall\n# max_cell_size = \"20 mm\"          # default: 1/16 of the domain; finer cells, finer layers\n\n";
    t += "[physics]\ntime = \"steady\"                     # or \"transient\" (then end_time in [run])\nturbulence = \"kOmegaSST\"            # or \"laminar\", \"kEpsilon\"\nfluid = \"air\"                       # or \"water\", or { density = ..., viscosity = ... }\n\n";
    t += "# One table per patch, or per pattern such as \"box_*\". Types: wall, slip,\n# symmetry, velocity-inlet, pressure-outlet, freestream.\n";
    if around.is_some() {
        t += "[boundary.box_xmin]\ntype = \"velocity-inlet\"\nvelocity = \"(10 0 0) m/s\"\n\n[boundary.box_xmax]\ntype = \"pressure-outlet\"\n\n[boundary.\"box_*\"]\ntype = \"slip\"\n\n";
    }
    for p in &parts {
        t += &format!("[boundary.{}]\ntype = \"wall\"\n\n", toml_key(p));
    }
    t += "[run]\niterations = 1000\n";
    let path = dir.join(vortek_engine::CASE_FILE);
    std::fs::write(&path, t).map_err(|e| fail(format!("{}: {e}", path.display())))?;
    println!("wrote {} with the patches {}", path.display(), parts.join(", "));
    if around.is_none() {
        println!("the flow is inside the geometry: set the inlets and outlets in case.toml");
    }
    Ok(())
}

/// A key as TOML wants it: bare if it can be, quoted if not.
fn toml_key(k: &str) -> String {
    if !k.is_empty() && k.chars().all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '-') {
        k.to_owned()
    } else {
        format!("\"{}\"", k.replace('\\', "\\\\").replace('"', "\\\""))
    }
}

fn check(dir: &Path) -> Result<()> {
    let project = Project::open(dir)?;
    let case = project.case();
    for p in case.problems() {
        println!("problem: {p}");
    }
    let g = geometry::load(&project)?;
    let mut parts = g.part_names.clone();
    if case.domain.around.is_some() {
        parts.extend(vortek_engine::mesh::BOX_SIDES.iter().map(|s| (*s).to_owned()));
    }
    println!("patches:");
    for p in &parts {
        match case.boundary_for(p) {
            Some((key, b)) => println!("  {p:<20} {} (from [boundary.{key}])", describe(b)),
            None => println!("  {p:<20} no boundary condition yet"),
        }
    }
    let bounds = g.surface.bbox().ok_or_else(|| fail("the geometry has no triangles"))?;
    let plan = vortek_engine::mesh::plan(case, &bounds)?;
    let given =
        if case.mesh.first_layer_height.is_some() { "" } else { ", half the cell at the wall for the top layer" };
    println!(
        "geometry {:.4} m across; first layer {:.3e} m{given}\n{}",
        bounds.size(),
        plan.settings.first_layer_height,
        plan.sizing
    );
    if let Some(w) = plan.warning() {
        println!("warning: {w}");
    }
    Ok(())
}

fn describe(b: &Boundary) -> String {
    match b {
        Boundary::Wall => "wall".into(),
        Boundary::Slip => "slip".into(),
        Boundary::Symmetry => "symmetry".into(),
        Boundary::VelocityInlet { inflow, .. } => format!("velocity-inlet, {inflow:?}"),
        Boundary::PressureOutlet { pressure } => format!("pressure-outlet, {pressure} Pa"),
        Boundary::Freestream { velocity, .. } => format!("freestream, {velocity:?} m/s"),
    }
}

fn do_mesh(dir: &Path) -> Result<()> {
    let project = Project::open(dir)?;
    let started = Instant::now();
    let m = mesh(&project, &mut Print)?;
    println!(
        "\nmesh: {} cells ({} hex, {} layer, {} polyhedra), non-orthogonality max {:.1} deg, skewness max {:.2}{}",
        m.cells,
        m.hexes,
        m.layer_cells,
        m.polyhedra,
        m.max_non_ortho_deg,
        m.max_skewness,
        if m.bad_pyramids > 0 { format!(", {} failed face pyramids", m.bad_pyramids) } else { String::new() }
    );
    let patches: Vec<String> = m.patches.iter().map(|(n, k)| format!("{n} ({k})")).collect();
    println!("patches: {}", patches.join(", "));
    if !m.removed_results.is_empty() {
        println!("removed the results of the old mesh: {}", m.removed_results.join(", "));
    }
    println!("written to {} in {:.1?}", project.path("constant/polyMesh").display(), started.elapsed());
    Ok(())
}

fn do_refine(dir: &Path, factor: f64, yplus: Option<f64>, map: bool) -> Result<()> {
    let project = Project::open(dir)?;
    let options = vortek_engine::refine::RefineOptions { factor, yplus, map };
    let r = vortek_engine::refine::refine(&project, &options, &mut Print)?;
    println!(
        "\nrefined from the solution at {}: {} cells before, {} now; non-orthogonality max {:.1} deg",
        r.from_time, r.cells_before, r.mesh.cells, r.mesh.max_non_ortho_deg
    );
    println!(
        "{}; the old result is in {}",
        if r.mapped {
            "the old solution is mapped onto the new mesh as the start"
        } else {
            "starting from uniform flow"
        },
        project.path(vortek_engine::refine::PREVIOUS).display()
    );
    Ok(())
}

fn do_setup(dir: &Path, force: bool) -> Result<()> {
    let project = Project::open(dir)?;
    let r: WriteReport = setup(&project, force)?;
    let list = |what: &str, files: &[String]| {
        if !files.is_empty() {
            println!("{what}: {}", files.join(", "));
        }
    };
    list("written", &r.written);
    list("unchanged", &r.unchanged);
    list("handed over in case.toml, left alone", &r.manual);
    list("removed in case.toml, not written", &r.removed);
    list("the initial fields changed; removed the old results", &r.stale_results_removed);
    if !r.kept.is_empty() {
        println!("changed by hand, kept as they are: {}", r.kept.join(", "));
        println!(
            "  (vortek setup --force replaces them; to keep a change through every set-up, put it in\n   [openfoam.overrides.\"<file>\"] in case.toml, e.g. \"relaxationFactors/equations/U\" = \"0.5\")"
        );
    }
    Ok(())
}

/// The protocol on standard input and output. A line that is not a
/// command is answered with a `rejected` event without `reply_to`.
fn protocol() -> Result<()> {
    use std::io::{BufRead, Write};
    let (tx, rx) = std::sync::mpsc::channel();
    let requests = vortek_service::spawn(tx.clone());
    std::thread::spawn(move || {
        for line in std::io::stdin().lock().lines().map_while(std::result::Result::ok) {
            if line.trim().is_empty() {
                continue;
            }
            match vortek_protocol::decode_request(&line) {
                Ok(r) => {
                    if requests.send(r).is_err() {
                        break;
                    }
                }
                Err(e) => {
                    let event = vortek_protocol::Event::Rejected { reason: format!("not a command: {e}") };
                    let _ = tx.send(vortek_protocol::Message { reply_to: None, event });
                }
            }
        }
        // End of input: the service ends once its jobs have.
    });
    let mut out = std::io::stdout().lock();
    for m in rx {
        // The reader went away: nothing more to say.
        if writeln!(out, "{}", vortek_protocol::encode_message(&m)).and_then(|()| out.flush()).is_err() {
            break;
        }
    }
    Ok(())
}

fn serve(dir: &Path, listen: std::net::SocketAddr, token: Option<String>) -> Result<()> {
    let token = match token.or_else(|| std::env::var("VORTEK_TOKEN").ok()) {
        Some(t) if t.is_empty() || !t.bytes().all(|b| b.is_ascii_alphanumeric() || b"-_.~".contains(&b)) => {
            return Err(fail("a token has letters, digits and - _ . ~ only"));
        }
        Some(t) => t,
        None => vortek_server::new_token().map_err(|e| fail(format!("no random token: {e}")))?,
    };
    let root = dir.canonicalize().map_err(|e| fail(format!("{}: {e}", dir.display())))?;
    let options = vortek_server::Options { listen, root: root.clone(), token: token.clone() };
    vortek_server::serve(options, |addr| {
        let host = if addr.ip().is_unspecified() { "<this machine>".to_owned() } else { addr.ip().to_string() };
        println!("Vortek serves the cases in {}", root.display());
        println!("    http://{host}:{}/?token={token}", addr.port());
        println!("Ctrl-C stops it, and the jobs at work.");
    })
    .map_err(|e| fail(format!("{listen}: {e}")))?;
    Ok(())
}

/// The protocol on standard input and output, passed to a `vortek serve`.
fn connect(address: &str) -> Result<()> {
    use std::io::{BufRead, Write};
    use tungstenite::Message as Frame;
    // The address vortek serve printed is its page; the protocol is at /ws.
    let url = match address.split_once("://") {
        Some(("http", rest)) => format!("ws://{}", rest.replacen("/?", "/ws?", 1)),
        Some(("https", rest)) => format!("wss://{}", rest.replacen("/?", "/ws?", 1)),
        _ => address.to_owned(),
    };
    let (mut socket, _) = tungstenite::connect(&url).map_err(|e| fail(format!("{address}: {e}")))?;
    if let tungstenite::stream::MaybeTlsStream::Plain(s) = socket.get_ref() {
        s.set_read_timeout(Some(Duration::from_millis(50))).map_err(|e| fail(e.to_string()))?;
    }
    let (tx, lines) = std::sync::mpsc::channel::<String>();
    std::thread::spawn(move || {
        for line in std::io::stdin().lock().lines().map_while(std::result::Result::ok) {
            if !line.trim().is_empty() && tx.send(line).is_err() {
                break;
            }
        }
    });
    let mut out = std::io::stdout().lock();
    let mut input_open = true;
    loop {
        loop {
            match lines.try_recv() {
                Ok(line) => socket.send(Frame::Text(line.into())).map_err(|e| fail(e.to_string()))?,
                Err(std::sync::mpsc::TryRecvError::Empty) => break,
                Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                    // End of input: what is at work goes on on the server.
                    if input_open {
                        input_open = false;
                        let _ = socket.close(None);
                    }
                    break;
                }
            }
        }
        match socket.read() {
            Ok(Frame::Text(t)) => {
                if writeln!(out, "{t}").and_then(|()| out.flush()).is_err() {
                    return Ok(());
                }
            }
            Ok(Frame::Close(Some(f))) if !f.reason.is_empty() => eprintln!("closed: {}", f.reason),
            Ok(_) => {}
            Err(tungstenite::Error::Io(e))
                if matches!(e.kind(), std::io::ErrorKind::WouldBlock | std::io::ErrorKind::TimedOut) => {}
            Err(tungstenite::Error::ConnectionClosed | tungstenite::Error::AlreadyClosed) => return Ok(()),
            Err(e) => return Err(fail(e.to_string())),
        }
    }
}

fn do_run(dir: &Path) -> Result<()> {
    let project = Project::open(dir)?;
    let mut last_print: Option<Instant> = None;
    let mut shown = String::new();
    let mut show = |p: &Progress| {
        if last_print.is_some_and(|t| t.elapsed() < Duration::from_secs(2)) {
            return;
        }
        last_print = Some(Instant::now());
        shown = line(p);
        println!("{shown}");
    };
    if let Some(t) = vortek_engine::run::latest_time(&project.dir)
        .or_else(|| vortek_engine::run::latest_time(&project.path("processor0")))
    {
        println!("going on from the saved time {t}");
    }
    // The solver runs in a process group of its own, which Ctrl-C in the
    // terminal does not reach: Ctrl-C stops it through the engine instead.
    static STOP: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
    let _ = ctrlc::set_handler(|| STOP.store(true, std::sync::atomic::Ordering::Relaxed));
    let r = vortek_engine::run::run_with(&project, &mut show, &STOP)?;
    // The last step, unless it was the last one shown.
    if line(&r.last) != shown {
        println!("{}", line(&r.last));
    }
    println!("{} finished on {} process(es); log: {}", r.solver, r.processes, r.log.display());
    report(&project);
    Ok(())
}

/// `time 120  Ux 1.2e-3  p 4.5e-2 ...`
fn line(p: &Progress) -> String {
    let res: Vec<String> = p.residuals.iter().map(|(f, r)| format!("{f} {r:.2e}")).collect();
    format!("time {:<8} {}", p.time, res.join("  "))
}

/// The force reports: drag and lift now, and over the last third.
fn report(project: &Project) {
    let all = vortek_engine::forces::summaries(project);
    if all.is_empty() && !project.case().forces.is_empty() {
        println!("no force results yet: run the case first");
    }
    for f in all {
        println!(
            "forces {}: Cd {:.4} (mean over the last third of {} iterations {:.4}, from {:.4} to {:.4}), Cl {:.4} (mean {:.4})",
            f.name, f.cd, f.iterations, f.cd_mean, f.cd_range.0, f.cd_range.1, f.cl, f.cl_mean
        );
    }
}
