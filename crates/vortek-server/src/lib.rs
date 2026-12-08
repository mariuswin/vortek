//! `vortek serve`: the Vortek service behind a WebSocket, for one user.
//!
//! Every message of the protocol (`vortek-protocol`) goes as one text
//! frame to `/ws`. The cases are the folders under the one the server was
//! started in; a command opens one by its path relative to that folder.
//!
//! Each open case has one service, shared by every connection that opened
//! it: a run started in one browser tab shows in all, and goes on when the
//! tab is closed. Answers to questions (`open`, `get_*`) and rejections go
//! to the connection that asked; what follows from a change (the new state,
//! a job's progress) goes to all, with `reply_to` only for the one that
//! made it.
//!
//! The address has a token, as with Jupyter: only who has the address can
//! connect. The server listens on this machine only unless told otherwise;
//! across a network it belongs behind a proxy with TLS.

use std::collections::HashMap;
use std::net::SocketAddr;
use std::path::{Component, Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::mpsc::Sender;
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

use axum::Router;
use axum::extract::ws::{CloseFrame, Message as Frame, WebSocket, WebSocketUpgrade, close_code};
use axum::extract::{Query, State};
use axum::http::{HeaderMap, StatusCode, header};
use axum::response::{Html, IntoResponse, Response};
use axum::routing::get;
use futures_util::{SinkExt, StreamExt};
use tokio::sync::mpsc::{UnboundedSender, unbounded_channel};
use vortek_protocol::{Command, Event, Message, Request, decode_request, encode_message};

/// The port `vortek serve` listens on unless told otherwise.
pub const PORT: u16 = 8150;

pub struct Options {
    /// Where to listen.
    pub listen: SocketAddr,
    /// The folder the cases are in.
    pub root: PathBuf,
    /// What a connection has to show (`?token=` in its address).
    pub token: String,
}

/// A token for [`Options::token`]: 128 random bits as hex.
pub fn new_token() -> std::io::Result<String> {
    use std::io::Read;
    let mut bytes = [0u8; 16];
    std::fs::File::open("/dev/urandom")?.read_exact(&mut bytes)?;
    Ok(bytes.iter().map(|b| format!("{b:02x}")).collect())
}

/// Serves until Ctrl-C or SIGTERM; then stops the jobs at work and waits
/// for them. `ready` gets the address once the server listens.
pub fn serve(options: Options, ready: impl FnOnce(SocketAddr)) -> std::io::Result<()> {
    serve_until(options, ready, shutdown_signal())
}

/// [`serve`], until `stop` completes.
pub fn serve_until(
    options: Options,
    ready: impl FnOnce(SocketAddr),
    stop: impl Future<Output = ()> + Send + 'static,
) -> std::io::Result<()> {
    let root = options.root.canonicalize()?;
    let hub = Arc::new(Hub {
        root,
        token: options.token,
        cases: Mutex::new(HashMap::new()),
        threads: Mutex::new(Vec::new()),
        next_member: AtomicU64::new(1),
        connections: AtomicUsize::new(0),
        stopping: AtomicBool::new(false),
        closing: tokio::sync::watch::channel(false).0,
    });
    let runtime = tokio::runtime::Builder::new_multi_thread().enable_all().build()?;
    let app = Router::new()
        .route("/", get(console))
        .route("/console", get(console))
        .route("/ws", get(connect))
        .with_state(hub.clone());
    runtime.block_on(async {
        let listener = tokio::net::TcpListener::bind(options.listen).await?;
        ready(listener.local_addr()?);
        axum::serve(listener, app).with_graceful_shutdown(stop).await
    })?;
    // The jobs first, while the connections are still there to hear them
    // end: a service without requests stops its job and waits for it.
    {
        let cases = hub.cases.lock().unwrap();
        hub.stopping.store(true, Ordering::Relaxed);
        for case in cases.values() {
            case.requests.lock().unwrap().take();
        }
    }
    let threads = std::mem::take(&mut *hub.threads.lock().unwrap());
    for t in threads {
        let _ = t.join();
    }
    // Then the connections, each with a goodbye.
    hub.closing.send_replace(true);
    let t = std::time::Instant::now();
    while hub.connections.load(Ordering::Relaxed) > 0 && t.elapsed() < std::time::Duration::from_secs(3) {
        std::thread::sleep(std::time::Duration::from_millis(20));
    }
    runtime.shutdown_timeout(std::time::Duration::from_secs(1));
    Ok(())
}

async fn shutdown_signal() {
    let terminate = async {
        match tokio::signal::unix::signal(tokio::signal::unix::SignalKind::terminate()) {
            Ok(mut s) => {
                s.recv().await;
            }
            Err(_) => std::future::pending::<()>().await,
        }
    };
    tokio::select! {
        _ = tokio::signal::ctrl_c() => {}
        _ = terminate => {}
    }
}

struct Hub {
    root: PathBuf,
    token: String,
    /// The cases opened so far, by their folder.
    cases: Mutex<HashMap<PathBuf, Arc<Case>>>,
    /// The services' threads and their forwarders', to wait for at the end.
    threads: Mutex<Vec<JoinHandle<()>>>,
    next_member: AtomicU64,
    /// Connections open now.
    connections: AtomicUsize,
    /// Set when the server stops: no new cases are opened.
    stopping: AtomicBool,
    /// Set once the jobs have stopped: the connections close.
    closing: tokio::sync::watch::Sender<bool>,
}

impl Hub {
    /// The case folder a command names, if it is one under the root.
    fn resolve(&self, dir: &str) -> Result<PathBuf, String> {
        let path = Path::new(dir);
        let path = if path.is_absolute() { path.to_path_buf() } else { self.root.join(path) };
        let path = path.canonicalize().map_err(|e| format!("{dir}: {e}"))?;
        if !path.starts_with(&self.root) {
            return Err(format!("{dir} is outside the folder vortek serve was started in"));
        }
        if !path.join(vortek_service::CASE_FILE).is_file() {
            return Err(format!("no {} in {dir}", vortek_service::CASE_FILE));
        }
        Ok(path)
    }

    /// The folder for a new case, under the root; made if it is not there.
    fn resolve_new(&self, dir: &str) -> Result<PathBuf, String> {
        let path = Path::new(dir);
        let path = if path.is_absolute() { path.to_path_buf() } else { self.root.join(path) };
        let outside = || format!("{dir} is outside the folder vortek serve was started in");
        // The part that exists, with its links followed, has to be under
        // the root; the rest can only go down.
        let existing = path.ancestors().find(|a| a.exists()).ok_or_else(outside)?;
        let real = existing.canonicalize().map_err(|e| format!("{dir}: {e}"))?;
        let rest = path.strip_prefix(existing).map_err(|_| outside())?;
        if !real.starts_with(&self.root) || rest.components().any(|c| !matches!(c, Component::Normal(_))) {
            return Err(outside());
        }
        let path = real.join(rest);
        std::fs::create_dir_all(&path).map_err(|e| format!("{dir}: {e}"))?;
        Ok(path)
    }

    /// A file a command names, if it is under the root.
    fn resolve_file(&self, file: &str) -> Result<PathBuf, String> {
        let path = Path::new(file);
        let path = if path.is_absolute() { path.to_path_buf() } else { self.root.join(path) };
        let path = path.canonicalize().map_err(|e| format!("{file}: {e}"))?;
        if !path.starts_with(&self.root) {
            return Err(format!("{file} is outside the folder vortek serve was started in"));
        }
        Ok(path)
    }

    /// The case in `dir`, its service started if it has none yet.
    fn case(&self, dir: &Path) -> Result<Arc<Case>, String> {
        let mut cases = self.cases.lock().unwrap();
        // Under the lock of the cases, as the server stops under it too.
        if self.stopping.load(Ordering::Relaxed) {
            return Err(STOPPING.into());
        }
        if let Some(c) = cases.get(dir) {
            return Ok(c.clone());
        }
        let (out, events) = std::sync::mpsc::channel();
        let (requests, service) = vortek_service::spawn_joinable(out);
        let routes = Arc::new(Mutex::new(Routes::default()));
        let r = routes.clone();
        let forwarder = std::thread::spawn(move || {
            for m in events {
                r.lock().unwrap().deliver(m);
            }
        });
        self.threads.lock().unwrap().extend([service, forwarder]);
        let case = Arc::new(Case { requests: Mutex::new(Some(requests)), routes, next_id: AtomicU64::new(1) });
        cases.insert(dir.to_path_buf(), case.clone());
        Ok(case)
    }

    fn token_ok(&self, given: Option<&String>) -> bool {
        // In constant time, so the token cannot be guessed by timing.
        given.is_some_and(|g| {
            g.len() == self.token.len() && g.bytes().zip(self.token.bytes()).fold(0, |d, (a, b)| d | (a ^ b)) == 0
        })
    }
}

const STOPPING: &str = "vortek serve is stopping";

fn show(path: &Path) -> String {
    path.display().to_string()
}

/// An open case: its service (none once the server stops), and who
/// listens to it.
struct Case {
    requests: Mutex<Option<Sender<Request>>>,
    routes: Arc<Mutex<Routes>>,
    next_id: AtomicU64,
}

#[derive(Default)]
struct Routes {
    /// The connections that have the case open.
    members: HashMap<u64, UnboundedSender<Message>>,
    /// The service's ids of commands: whose they were, their own id, and
    /// whether they only asked something.
    asked: HashMap<u64, Asked>,
}

#[derive(Clone, Copy)]
struct Asked {
    member: u64,
    id: u64,
    question: bool,
}

impl Case {
    fn join(&self, member: u64, to: UnboundedSender<Message>) {
        self.routes.lock().unwrap().members.insert(member, to);
    }

    fn leave(&self, member: u64) {
        let mut r = self.routes.lock().unwrap();
        r.members.remove(&member);
        r.asked.retain(|_, a| a.member != member);
    }

    fn send(&self, member: u64, id: u64, command: Command) -> Result<(), String> {
        let requests = self.requests.lock().unwrap();
        let Some(requests) = requests.as_ref() else { return Err(STOPPING.into()) };
        let own = self.next_id.fetch_add(1, Ordering::Relaxed);
        let question = matches!(
            command,
            Command::Open { .. }
                | Command::GetState
                | Command::GetGeometry
                | Command::GetResults
                | Command::GetMesh
                | Command::GetCut { .. }
        );
        self.routes.lock().unwrap().asked.insert(own, Asked { member, id, question });
        requests.send(Request { id: own, command }).map_err(|_| STOPPING.to_owned())
    }
}

impl Routes {
    fn deliver(&self, m: Message) {
        let asked = m.reply_to.and_then(|own| self.asked.get(&own).copied());
        let to_asker_only = asked.is_some_and(|a| a.question) || matches!(m.event, Event::Rejected { .. });
        for (member, to) in &self.members {
            let reply_to = match asked {
                Some(a) if a.member == *member => Some(a.id),
                _ if to_asker_only => continue,
                _ => None,
            };
            let _ = to.send(Message { reply_to, event: m.event.clone() });
        }
    }
}

/// A page to try the protocol by hand.
async fn console() -> Html<&'static str> {
    Html(include_str!("console.html"))
}

async fn connect(
    State(hub): State<Arc<Hub>>,
    Query(query): Query<HashMap<String, String>>,
    headers: HeaderMap,
    upgrade: WebSocketUpgrade,
) -> Response {
    if !hub.token_ok(query.get("token")) {
        return (StatusCode::UNAUTHORIZED, "a token is needed: use the address vortek serve printed").into_response();
    }
    if !same_origin(&headers) {
        return (StatusCode::FORBIDDEN, "connections from other sites are refused").into_response();
    }
    upgrade.on_upgrade(move |socket| connection(socket, hub))
}

/// A browser says which page opened the connection; it has to be one of
/// ours. Other programs say nothing.
fn same_origin(headers: &HeaderMap) -> bool {
    let Some(origin) = headers.get(header::ORIGIN) else { return true };
    let host = headers.get(header::HOST).and_then(|h| h.to_str().ok());
    let origin = origin.to_str().ok().and_then(|o| o.split_once("://")).map(|(_, rest)| rest);
    matches!((origin, host), (Some(o), Some(h)) if o == h)
}

async fn connection(socket: WebSocket, hub: Arc<Hub>) {
    hub.connections.fetch_add(1, Ordering::Relaxed);
    serve_connection(socket, &hub).await;
    hub.connections.fetch_sub(1, Ordering::Relaxed);
}

async fn serve_connection(socket: WebSocket, hub: &Hub) {
    let me = hub.next_member.fetch_add(1, Ordering::Relaxed);
    let (mut sink, mut stream) = socket.split();
    let (to_me, mut mine) = unbounded_channel::<Message>();
    let mut closing = hub.closing.subscribe();
    let stopped = closing.clone();
    let writer = tokio::spawn(async move {
        while let Some(m) = mine.recv().await {
            if sink.send(Frame::Text(encode_message(&m).into())).await.is_err() {
                return;
            }
        }
        // Answers the other side's close, or closes, saying why.
        if *stopped.borrow() {
            let goodbye = CloseFrame { code: close_code::AWAY, reason: STOPPING.into() };
            let _ = sink.send(Frame::Close(Some(goodbye))).await;
        }
        let _ = sink.close().await;
    });
    let reject = |reply_to: Option<u64>, reason: String| {
        let _ = to_me.send(Message { reply_to, event: Event::Rejected { reason } });
    };
    let mut case: Option<Arc<Case>> = None;
    loop {
        let frame = tokio::select! {
            f = stream.next() => f,
            _ = closing.wait_for(|c| *c) => break,
        };
        let Some(Ok(frame)) = frame else { break };
        let text = match frame {
            Frame::Text(t) => t,
            Frame::Close(_) => break,
            Frame::Binary(_) => {
                reject(None, "a command is JSON in a text frame".into());
                continue;
            }
            _ => continue,
        };
        match decode_request(text.as_str()) {
            Err(e) => reject(None, format!("not a command: {e}")),
            Ok(Request { id, command: command @ (Command::Open { .. } | Command::Create { .. }) }) => {
                // Folders and files as the service is to see them: under
                // the root, links followed.
                let resolved = match command {
                    Command::Open { dir } => hub.resolve(&dir).map(|d| (d.clone(), Command::Open { dir: show(&d) })),
                    Command::Create { dir, mut files, around } => (|| {
                        for f in &mut files {
                            if let Some(p) = &f.path {
                                f.path = Some(show(&hub.resolve_file(p)?));
                            }
                        }
                        let d = hub.resolve_new(&dir)?;
                        Ok((d.clone(), Command::Create { dir: show(&d), files, around }))
                    })(),
                    _ => unreachable!(),
                };
                match resolved {
                    Err(e) => reject(Some(id), e),
                    Ok((dir, command)) => {
                        if let Some(old) = case.take() {
                            old.leave(me);
                        }
                        match hub.case(&dir) {
                            Ok(c) => {
                                c.join(me, to_me.clone());
                                if let Err(e) = c.send(me, id, command) {
                                    reject(Some(id), e);
                                }
                                case = Some(c);
                            }
                            Err(e) => reject(Some(id), e),
                        }
                    }
                }
            }
            Ok(Request { id, command }) => match &case {
                Some(c) => {
                    if let Err(e) = c.send(me, id, command) {
                        reject(Some(id), e);
                    }
                }
                None => reject(Some(id), "no case open: open one first".into()),
            },
        }
    }
    if let Some(c) = case {
        c.leave(me);
    }
    // The writer ends once nothing can reach it any more; a client that
    // does not read is not waited for long.
    drop(to_me);
    let abort = writer.abort_handle();
    if tokio::time::timeout(std::time::Duration::from_secs(5), writer).await.is_err() {
        abort.abort();
    }
}
