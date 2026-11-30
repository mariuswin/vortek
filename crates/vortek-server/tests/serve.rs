//! `vortek serve` end to end: a server on a free port, clients over
//! WebSockets.

use std::net::{SocketAddr, TcpStream};
use std::path::PathBuf;
use std::time::{Duration, Instant};

use tungstenite::client::IntoClientRequest;
use tungstenite::stream::MaybeTlsStream;
use tungstenite::{Message as Frame, WebSocket};
use vortek_protocol::{Command, Edit, Event, GeometryFile, Message, Request, decode_message, encode_request};

const TOKEN: &str = "0123456789abcdef";

struct Server {
    addr: SocketAddr,
    stop: Option<tokio::sync::oneshot::Sender<()>>,
    thread: Option<std::thread::JoinHandle<std::io::Result<()>>>,
    root: PathBuf,
}

impl Server {
    /// A server for a folder with the case `a` in it.
    fn start(name: &str) -> Server {
        let root = std::env::temp_dir().join(format!("vortek-serve-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(root.join("a")).unwrap();
        std::fs::write(root.join("a/case.toml"), "# a case\n[run]\niterations = 100\n").unwrap();
        let (stop, stopped) = tokio::sync::oneshot::channel::<()>();
        let (ready, addr) = std::sync::mpsc::channel();
        let options =
            vortek_server::Options { listen: "127.0.0.1:0".parse().unwrap(), root: root.clone(), token: TOKEN.into() };
        let thread = std::thread::spawn(move || {
            vortek_server::serve_until(options, |a| ready.send(a).unwrap(), async move {
                let _ = stopped.await;
            })
        });
        let addr = addr.recv_timeout(Duration::from_secs(10)).expect("the server listens");
        Server { addr, stop: Some(stop), thread: Some(thread), root }
    }

    fn url(&self, token: &str) -> String {
        format!("ws://{}/ws?token={token}", self.addr)
    }

    fn connect(&self) -> Client {
        let (socket, _) = tungstenite::connect(self.url(TOKEN)).expect("a connection");
        if let MaybeTlsStream::Plain(s) = socket.get_ref() {
            s.set_read_timeout(Some(Duration::from_millis(50))).unwrap();
        }
        Client { socket, next: 1 }
    }

    /// Stops the server and waits for it.
    fn stop(mut self) {
        let _ = self.stop.take().unwrap().send(());
        let t = Instant::now();
        let thread = self.thread.take().unwrap();
        while !thread.is_finished() {
            assert!(t.elapsed() < Duration::from_secs(15), "the server does not stop");
            std::thread::sleep(Duration::from_millis(20));
        }
        thread.join().unwrap().unwrap();
    }
}

impl Drop for Server {
    fn drop(&mut self) {
        if let Some(s) = self.stop.take() {
            let _ = s.send(());
        }
        let _ = std::fs::remove_dir_all(&self.root);
    }
}

struct Client {
    socket: WebSocket<MaybeTlsStream<TcpStream>>,
    next: u64,
}

impl Client {
    fn send(&mut self, command: Command) -> u64 {
        let id = self.next;
        self.next += 1;
        self.socket.send(Frame::Text(encode_request(&Request { id, command }).into())).unwrap();
        id
    }

    /// The messages that come within `wait`.
    fn read_for(&mut self, wait: Duration) -> Vec<Message> {
        let t = Instant::now();
        let mut got = Vec::new();
        while t.elapsed() < wait {
            match self.socket.read() {
                Ok(Frame::Text(t)) => got.push(decode_message(t.as_str()).unwrap()),
                Ok(_) => {}
                Err(tungstenite::Error::Io(e))
                    if matches!(e.kind(), std::io::ErrorKind::WouldBlock | std::io::ErrorKind::TimedOut) => {}
                Err(e) => panic!("{e}"),
            }
        }
        got
    }

    /// Messages until one answering `id` matches `until`.
    fn until(&mut self, id: u64, until: impl Fn(&Event) -> bool) -> Vec<Message> {
        let t = Instant::now();
        let mut got = Vec::new();
        while t.elapsed() < Duration::from_secs(10) {
            for m in self.read_for(Duration::from_millis(50)) {
                let done = m.reply_to == Some(id) && until(&m.event);
                got.push(m);
                if done {
                    return got;
                }
            }
        }
        panic!("no answer to {id}: {got:?}");
    }
}

fn is_state(e: &Event) -> bool {
    matches!(e, Event::State(_))
}

fn revision(ms: &[Message]) -> String {
    ms.iter()
        .rev()
        .find_map(|m| if let Event::State(s) = &m.event { Some(s.revision.clone()) } else { None })
        .expect("a state")
}

#[test]
fn a_token_and_our_own_pages_are_needed() {
    let server = Server::start("token");
    match tungstenite::connect(server.url("wrong")) {
        Err(tungstenite::Error::Http(r)) => assert_eq!(r.status(), 401),
        other => panic!("connected without the token: {:?}", other.map(|_| ())),
    }
    let mut request = server.url(TOKEN).into_client_request().unwrap();
    request.headers_mut().insert("Origin", "http://elsewhere.example".parse().unwrap());
    match tungstenite::connect(request) {
        Err(tungstenite::Error::Http(r)) => assert_eq!(r.status(), 403),
        other => panic!("connected from another site: {:?}", other.map(|_| ())),
    }
    let mut request = server.url(TOKEN).into_client_request().unwrap();
    request.headers_mut().insert("Origin", format!("http://{}", server.addr).parse().unwrap());
    assert!(tungstenite::connect(request).is_ok(), "our own page is let in");
    server.stop();
}

#[test]
fn cases_are_the_folders_under_the_root() {
    let server = Server::start("root");
    let mut c = server.connect();
    let id = c.send(Command::GetState);
    assert!(matches!(c.until(id, |_| true).last().unwrap().event, Event::Rejected { .. }));
    for outside in ["..", "/", "a/../.."] {
        let id = c.send(Command::Open { dir: outside.into() });
        let reply = c.until(id, |_| true);
        assert!(
            matches!(&reply.last().unwrap().event, Event::Rejected { reason } if reason.contains("outside") || reason.contains("no case.toml")),
            "{outside}: {reply:?}"
        );
    }
    let id = c.send(Command::Open { dir: "a".into() });
    let reply = c.until(id, is_state);
    let Event::State(s) = &reply.last().unwrap().event else { unreachable!() };
    assert_eq!(s.name, "a");
    assert!(s.text.contains("iterations = 100"));
    server.stop();
}

#[test]
fn new_cases_stay_under_the_root() {
    let server = Server::start("create");
    let mut c = server.connect();
    let lid = "solid lid\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid lid\n";
    std::fs::write(server.root.join("lid.stl"), lid).unwrap();
    let outside_file = std::env::temp_dir().join(format!("vortek-serve-{}-outside.stl", std::process::id()));
    std::fs::write(&outside_file, lid).unwrap();
    let upload = || vec![GeometryFile::with_contents("lid.stl", lid.as_bytes())];
    // Not outside the root, neither the folder nor a file read from disk.
    for dir in ["..", "/tmp/vortek-elsewhere", "b/../../x"] {
        let id = c.send(Command::Create { dir: dir.into(), files: upload(), around: None });
        let reply = c.until(id, |_| true);
        assert!(
            matches!(&reply.last().unwrap().event, Event::Rejected { reason } if reason.contains("outside")),
            "{dir}: {reply:?}"
        );
    }
    let id = c.send(Command::Create { dir: "b".into(), files: vec![GeometryFile::at(&outside_file)], around: None });
    let reply = c.until(id, |_| true);
    assert!(
        matches!(&reply.last().unwrap().event, Event::Rejected { reason } if reason.contains("outside")),
        "{reply:?}"
    );
    let _ = std::fs::remove_file(&outside_file);
    // A file under the root, and one uploaded.
    let files =
        vec![GeometryFile::at(&server.root.join("lid.stl")), GeometryFile::with_contents("top.stl", lid.as_bytes())];
    let id = c.send(Command::Create { dir: "new/duct".into(), files, around: None });
    let reply = c.until(id, is_state);
    let Event::State(s) = &reply.last().unwrap().event else { unreachable!() };
    assert_eq!(s.name, "duct");
    assert!(s.text.contains("geometry/lid.stl") && s.text.contains("geometry/top.stl"), "{}", s.text);
    assert!(server.root.join("new/duct/geometry/top.stl").is_file());
    server.stop();
}

#[test]
fn changes_go_to_everyone_and_answers_to_who_asked() {
    let server = Server::start("share");
    let (mut one, mut two) = (server.connect(), server.connect());
    let id = one.send(Command::Open { dir: "a".into() });
    let base = revision(&one.until(id, is_state));
    let id2 = two.send(Command::Open { dir: "a".into() });
    two.until(id2, is_state);
    // The second one's open was a question: the first hears nothing of it.
    assert!(one.read_for(Duration::from_millis(400)).iter().all(|m| !is_state(&m.event)));

    // An edit: the one who made it gets the answer, the other the news.
    let edit = Edit::Set { keys: vec!["run".into(), "iterations".into()], value: "300".into() };
    let id = one.send(Command::Edit { base: Some(base.clone()), edits: vec![edit.clone()] });
    let mine = one.until(id, is_state);
    let theirs = two.read_for(Duration::from_millis(500));
    let news = theirs.iter().find(|m| is_state(&m.event)).expect("the other connection hears of the edit");
    assert_eq!(news.reply_to, None);
    let Event::State(s) = &news.event else { unreachable!() };
    assert!(s.text.contains("iterations = 300"));
    assert_eq!(s.revision, revision(&mine));

    // An edit on the old revision is refused, and only its maker hears it.
    let id = two.send(Command::Edit { base: Some(base), edits: vec![edit] });
    assert!(matches!(two.until(id, |_| true).last().unwrap().event, Event::Rejected { .. }));
    assert!(one.read_for(Duration::from_millis(300)).is_empty());
    server.stop();
}

#[test]
fn a_stopping_server_says_goodbye() {
    let server = Server::start("stop");
    let mut c = server.connect();
    let id = c.send(Command::Open { dir: "a".into() });
    c.until(id, is_state);
    server.stop();
    // The goodbye waits in the connection.
    let reason = loop {
        match c.socket.read() {
            Ok(Frame::Close(f)) => break f.map(|f| f.reason.to_string()).unwrap_or_default(),
            Ok(_) => {}
            Err(e) => panic!("no goodbye: {e}"),
        }
    };
    assert_eq!(reason, "vortek serve is stopping");
}
