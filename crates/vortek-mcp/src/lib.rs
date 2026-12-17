//! `vortek mcp`: the Vortek service as tools of the Model Context Protocol,
//! for AI agents.
//!
//! One MCP server on standard input and output (newline-delimited JSON,
//! the stdio transport), one Vortek service in the same process: every
//! tool sends a protocol command ([`vortek_protocol`]) and answers with the
//! events it caused, trimmed to what an agent reads (the geometry comes as
//! parts and counts, the forces without their history). The cases are
//! folders on this machine, as with `vortek protocol`.
//!
//! Jobs outlast their tool call: `start_job` answers with `job_started`
//! and returns, and `wait_job` waits, at most as long as asked, answering
//! with the job's end, or with its stage, the latest time step and the
//! recent report lines while it works. What comes between tool calls is
//! kept in a short journal, so nothing of a run is lost to the polling.

use std::io::{BufRead, Write};
use std::sync::mpsc::{Receiver, RecvTimeoutError, Sender, channel};
use std::time::{Duration, Instant};

use serde::Deserialize;
use serde_json::{Value, json};
use vortek_protocol::{Command, Event, Job, Message, Request};
use vortek_service::spawn_joinable;

/// The versions of MCP we speak, newest first; a client asking for one we
/// do not know gets the first.
const MCP_VERSIONS: [&str; 3] = ["2025-06-18", "2025-03-26", "2024-11-05"];

/// How long a tool waits for the service to answer, at most.
const ANSWER: Duration = Duration::from_secs(60);

/// What the journal holds, at most.
const JOURNAL: usize = 300;

/// What `wait_job` reports of the recent past, at most.
const RECENT: usize = 40;

/// `vortek mcp` on standard input and output.
pub fn serve() -> std::io::Result<()> {
    serve_on(std::io::BufReader::new(std::io::stdin()), std::io::stdout().lock())
}

/// [`serve`], on a given input and output, for tests.
pub fn serve_on(input: impl BufRead + Send + 'static, output: impl Write) -> std::io::Result<()> {
    let (events, requests, thread) = {
        let (tx, rx) = channel();
        let (requests, thread) = spawn_joinable(tx);
        (rx, requests, thread)
    };
    let mut mcp = Mcp::new(requests, events);
    let (lines, reader) = channel::<String>();
    std::thread::spawn(move || {
        for line in input.lines().map_while(std::result::Result::ok) {
            if line.trim().is_empty() {
                continue;
            }
            if lines.send(line).is_err() {
                break;
            }
        }
    });
    let mut out = std::io::BufWriter::new(output);
    // A tenth of a second between polls of the input keeps the journal
    // fresh while a job works, without spinning.
    loop {
        match reader.recv_timeout(Duration::from_millis(100)) {
            Ok(line) => {
                if let Some(response) = mcp.handle_line(&line) {
                    writeln!(out, "{response}")?;
                    out.flush()?;
                }
            }
            // The client went away: whatever runs is stopped with us.
            Err(RecvTimeoutError::Disconnected) => break,
            Err(RecvTimeoutError::Timeout) => {}
        }
        while let Ok(m) = mcp.events.try_recv() {
            mcp.remember(&m);
        }
    }
    // The service stops its job and ends once its requester is gone.
    drop(mcp);
    let _ = thread.join();
    Ok(())
}

/// The MCP server: the service's request line, and what it said.
struct Mcp {
    requests: Sender<Request>,
    events: Receiver<Message>,
    /// Our next request number.
    next: u64,
    /// The job at work.
    job: Option<Job>,
    /// What came since the last look, the newest last.
    journal: Vec<Value>,
    initialized: bool,
}

impl Mcp {
    fn new(requests: Sender<Request>, events: Receiver<Message>) -> Mcp {
        Mcp { requests, events, next: 1, job: None, journal: Vec::new(), initialized: false }
    }

    /// One line in, its response out (nothing for a notification).
    fn handle_line(&mut self, line: &str) -> Option<String> {
        let Ok(v) = serde_json::from_str::<Value>(line) else {
            return Some(error_response(Value::Null, -32700, "not JSON"));
        };
        let method = v.get("method").and_then(Value::as_str).unwrap_or_default().to_owned();
        let id = v.get("id").cloned();
        let params = v.get("params").cloned().unwrap_or_else(|| json!({}));
        // A notification, without an id, says something and wants no answer.
        if id.is_none() {
            if method == "notifications/initialized" {
                self.initialized = true;
            }
            return None;
        }
        let id = id.unwrap();
        let result = self.dispatch(&method, &params);
        Some(match result {
            Ok(r) => response(id, r),
            Err((code, message)) => error_response(id, code, &message),
        })
    }

    fn dispatch(&mut self, method: &str, params: &Value) -> Result<Value, (i64, String)> {
        if method == "initialize" {
            return Ok(initialize(params));
        }
        if !self.initialized {
            return Err((-32002, "initialize first".into()));
        }
        match method {
            "ping" => Ok(json!({})),
            "tools/list" => Ok(json!({ "tools": tools() })),
            "tools/call" => self.call(params).map(call_result),
            _ => Err((-32601, format!("no {method} here: ping, tools/list, tools/call"))),
        }
    }

    /// `tools/call`: a tool by name, with its arguments.
    fn call(&mut self, params: &Value) -> Result<Value, (i64, String)> {
        let name = params.get("name").and_then(Value::as_str).unwrap_or_default();
        let args = params.get("arguments").cloned().unwrap_or_else(|| json!({}));
        match name {
            "open_case" => {
                #[derive(Deserialize)]
                struct A {
                    dir: String,
                }
                let a: A = decode(&args)?;
                self.ask(Command::Open { dir: a.dir }, answered_with_results)
            }
            "create_case" => {
                #[derive(Deserialize)]
                struct A {
                    dir: String,
                    files: Vec<vortek_protocol::GeometryFile>,
                    #[serde(default)]
                    around: Option<f64>,
                }
                let a: A = decode(&args)?;
                self.ask(Command::Create { dir: a.dir, files: a.files, around: a.around }, answered_with_results)
            }
            "get_state" => self.ask(Command::GetState, answered_with_state),
            "get_results" => self.ask(Command::GetResults, answered_with_results),
            "edit_case" => {
                #[derive(Deserialize)]
                struct A {
                    #[serde(default)]
                    base: Option<String>,
                    edits: Vec<vortek_protocol::Edit>,
                }
                let a: A = decode(&args)?;
                self.ask(Command::Edit { base: a.base, edits: a.edits }, answered_with_state)
            }
            "replace_case" => {
                #[derive(Deserialize)]
                struct A {
                    #[serde(default)]
                    base: Option<String>,
                    text: String,
                }
                let a: A = decode(&args)?;
                self.ask(Command::Replace { base: a.base, text: a.text }, answered_with_state)
            }
            "start_job" => {
                #[derive(Deserialize)]
                struct A {
                    #[serde(default)]
                    job: Option<String>,
                    #[serde(default)]
                    force: bool,
                    #[serde(default)]
                    factor: Option<f64>,
                    #[serde(default)]
                    yplus: Option<f64>,
                    #[serde(default)]
                    map: Option<bool>,
                    #[serde(default)]
                    then_run: Option<bool>,
                }
                let a: A = decode(&args)?;
                let job = match a.job.as_deref() {
                    Some("mesh") => Job::Mesh,
                    Some("setup") => Job::Setup { force: a.force },
                    Some("run") => Job::Run,
                    Some("refine") => Job::Refine {
                        factor: a.factor.unwrap_or(2.0),
                        yplus: a.yplus,
                        map: a.map.unwrap_or(true),
                        then_run: a.then_run.unwrap_or(true),
                    },
                    _ => return Err((-32602, "job: mesh, setup, run or refine".into())),
                };
                let was = self.job;
                self.job = Some(job);
                // The state follows job_started in the same breath (with the
                // job in it), so waiting for it makes the answer whole.
                let answer = self.ask(Command::Start { job }, answered_with_state)?;
                // Rejected: nothing started, so what was, was. A job that
                // quick ended while the answer was waited for; its end is in
                // the journal and it is not at work any more.
                if answer.get("rejected").is_some() {
                    self.job = was;
                }
                Ok(answer)
            }
            "wait_job" => Ok(self.wait(&args)?),
            "stop_job" => Ok(self.stop()),
            _ => Err((-32602, format!("no tool {name}: see tools/list"))),
        }
    }

    /// Sends `command` and waits for what answers it, at most [`ANSWER`].
    fn ask(&mut self, command: Command, until: fn(&Event) -> bool) -> Result<Value, (i64, String)> {
        let id = self.send(command);
        let events = self.wait_for(Some(id), until, ANSWER);
        Ok(answer_of(&events))
    }

    fn send(&mut self, command: Command) -> u64 {
        let id = self.next;
        self.next += 1;
        let _ = self.requests.send(Request { id, command });
        id
    }

    /// Waits for the running job, at most as long as asked, answering with
    /// its end, or where it stands.
    fn wait(&mut self, args: &Value) -> Result<Value, (i64, String)> {
        #[derive(Deserialize)]
        struct A {
            #[serde(default)]
            timeout_seconds: Option<u64>,
        }
        let a: A = decode(args)?;
        let deadline = Instant::now() + Duration::from_secs(a.timeout_seconds.unwrap_or(120));
        // In slices, so an end that went by while another call was answered
        // (a quick job) is not waited for on top.
        while self.job.is_some() && deadline.checked_duration_since(Instant::now()).is_some() {
            let left = deadline - Instant::now();
            let events = self.wait_for(None, is_finished, left.min(Duration::from_millis(500)));
            if let Some(f) = events.iter().find_map(finished_of) {
                self.job = None;
                return Ok(json!({ "job_finished": f, "recent": self.recent() }));
            }
        }
        let recent = self.recent();
        match self.job {
            Some(job) => Ok(json!({
                "job": job,
                "stage": self.stage(),
                "last_step": self.last_step(),
                "recent": recent,
            })),
            // The job may have ended while another call was being answered.
            None => match self.journal.iter().rev().find(|v| job_finished(v)) {
                Some(f) => Ok(json!({ "job_finished": f, "recent": recent })),
                None => Ok(json!({ "job": null })),
            },
        }
    }

    /// Stops the job; the answer says how it ended.
    fn stop(&mut self) -> Value {
        if self.job.is_none() {
            return json!({ "rejected": "no job is running" });
        }
        let _ = self.send(Command::Stop);
        // The job's end comes with the number of whoever started it, not
        // ours; a job that ended on its own just before says so. Either
        // way the answer comes.
        let events = self.wait_for(None, |e| matches!(e, Event::JobFinished { .. } | Event::Rejected { .. }), ANSWER);
        if let Some(f) = events.iter().find_map(finished_of) {
            return json!({ "job_finished": f });
        }
        if let Some(reason) = events.iter().find_map(rejected_of) {
            return json!({ "rejected": reason });
        }
        json!({ "job_finished": { "summary": "still stopping" } })
    }

    /// Waits for the events with our `id` (any, if `id` is `None`) until
    /// `until` says one of them ends the waiting. What comes on the way is
    /// kept in the journal.
    fn wait_for(&mut self, id: Option<u64>, until: fn(&Event) -> bool, timeout: Duration) -> Vec<Message> {
        let deadline = Instant::now() + timeout;
        let mut got = Vec::new();
        while let Some(left) = deadline.checked_duration_since(Instant::now()) {
            match self.events.recv_timeout(left) {
                Ok(m) => {
                    let mine = id.is_none_or(|i| m.reply_to == Some(i));
                    self.remember(&m);
                    if mine && until(&m.event) {
                        got.push(m);
                        break;
                    }
                    if mine {
                        got.push(m);
                    }
                }
                Err(RecvTimeoutError::Timeout) => {}
                Err(RecvTimeoutError::Disconnected) => break,
            }
        }
        // What the service sends straight after, once it is queued: the
        // follow-ups come in the same breath as the answer (a state after
        // job_started, a geometry after a state), so a short wait settles
        // them; the rest goes on to the journal.
        let settle = Instant::now() + Duration::from_millis(250);
        while let Some(left) = settle.checked_duration_since(Instant::now()) {
            match self.events.recv_timeout(left) {
                Ok(m) => {
                    let mine = id.is_none_or(|i| m.reply_to == Some(i));
                    self.remember(&m);
                    if mine {
                        got.push(m);
                    }
                }
                Err(RecvTimeoutError::Timeout) => break,
                Err(RecvTimeoutError::Disconnected) => break,
            }
        }
        got
    }

    /// Keeps what a job (or a case) said, briefly, the newest last.
    fn remember(&mut self, m: &Message) {
        let v = match &m.event {
            Event::State(s) => {
                json!({ "event": "state", "revision": s.revision, "cells": s.cells, "job": s.job })
            }
            Event::JobStage { stage } => json!({ "event": "job_stage", "stage": stage }),
            Event::JobStarted { job } => json!({ "event": "job_started", "job": job }),
            Event::JobLog { line } => json!({ "event": "job_log", "line": line }),
            Event::JobProgress { step } => json!({ "event": "job_progress", "step": step }),
            Event::JobFinished { job, ok, summary } => {
                self.job = None;
                json!({ "event": "job_finished", "job": job, "ok": ok, "summary": summary })
            }
            // Results come every few seconds of a run; they are asked for
            // when wanted. Geometry and the mesh's pictures never come on
            // their own, and are of no use to an agent.
            Event::Results(_) | Event::Geometry(_) | Event::Mesh(_) | Event::Cut(_) => return,
            Event::Rejected { reason } => json!({ "event": "rejected", "reason": reason }),
        };
        self.journal.push(v);
        if self.journal.len() > JOURNAL {
            self.journal.drain(..self.journal.len() - JOURNAL);
        }
    }

    /// The last of the journal, oldest first.
    fn recent(&self) -> Vec<Value> {
        let n = self.journal.len().min(RECENT);
        self.journal[self.journal.len() - n..].to_vec()
    }

    fn stage(&self) -> Option<String> {
        self.journal
            .iter()
            .rev()
            .find(|v| v.get("event").and_then(Value::as_str) == Some("job_stage"))
            .and_then(|v| v.get("stage").cloned())
            .and_then(|v| v.as_str().map(str::to_owned))
    }

    fn last_step(&self) -> Option<Value> {
        self.journal
            .iter()
            .rev()
            .find(|v| v.get("event").and_then(Value::as_str) == Some("job_progress"))
            .and_then(|v| v.get("step").cloned())
    }
}

fn job_finished(v: &Value) -> bool {
    v.get("event").and_then(Value::as_str) == Some("job_finished")
}

fn is_finished(e: &Event) -> bool {
    matches!(e, Event::JobFinished { .. })
}

fn answered_with_state(e: &Event) -> bool {
    matches!(e, Event::State(_) | Event::Rejected { .. })
}

fn answered_with_results(e: &Event) -> bool {
    matches!(e, Event::Results(_) | Event::Rejected { .. })
}

fn finished_of(m: &Message) -> Option<Value> {
    if let Event::JobFinished { job, ok, summary } = &m.event {
        Some(json!({ "job": job, "ok": ok, "summary": summary }))
    } else {
        None
    }
}

fn rejected_of(m: &Message) -> Option<String> {
    if let Event::Rejected { reason } = &m.event { Some(reason.clone()) } else { None }
}

/// The events answering a command as one object: `state`, `geometry`,
/// `results`, `job_started`, or `rejected`.
fn answer_of(events: &[Message]) -> Value {
    let mut out = json!({});
    let mut rejected = None;
    for m in events {
        match &m.event {
            Event::State(s) => out["state"] = serde_json::to_value(s).expect("a state"),
            Event::Geometry(g) => {
                out["geometry"] = json!({
                    "parts": g.parts,
                    "domain_box": g.domain_box,
                    "points": g.points.len(),
                    "triangles": g.triangles.len(),
                })
            }
            Event::Results(r) => {
                out["results"] = json!({
                    "steps": r.steps,
                    "forces": r.forces.iter().map(|f| json!({
                        "name": f.name,
                        "patches": f.patches,
                        "summary": f.summary,
                    })).collect::<Vec<_>>(),
                })
            }
            Event::JobStarted { job } => out["job_started"] = json!({ "job": job }),
            Event::Rejected { reason } => rejected = Some(reason.clone()),
            _ => {}
        }
    }
    match rejected {
        Some(reason) => json!({ "rejected": reason }),
        None => out,
    }
}

fn decode<T: serde::de::DeserializeOwned>(v: &Value) -> Result<T, (i64, String)> {
    serde_json::from_value(v.clone()).map_err(|e| (-32602, format!("the arguments do not fit the tool: {e}")))
}

/// An answer as a `tools/call` result: the JSON as text, marked when it
/// says the command was rejected.
fn call_result(answer: Value) -> Value {
    let is_error = answer.get("rejected").is_some();
    json!({
        "content": [ { "type": "text", "text": serde_json::to_string(&answer).expect("an answer") } ],
        "isError": is_error,
    })
}

fn initialize(params: &Value) -> Value {
    let asked = params.get("protocolVersion").and_then(Value::as_str).unwrap_or_default();
    let version = if MCP_VERSIONS.contains(&asked) { asked } else { MCP_VERSIONS[0] };
    json!({
        "protocolVersion": version,
        "capabilities": { "tools": {} },
        "serverInfo": { "name": "vortek", "title": "Vortek", "version": env!("CARGO_PKG_VERSION") },
        "instructions": INSTRUCTIONS,
    })
}

const INSTRUCTIONS: &str = "Vortek runs CFD cases on OpenFOAM. A case is a folder whose case.toml is \
the source of truth: [geometry] STL files, [domain], [mesh], [physics], a [boundary.<part>] table \
per patch, [run] and [forces.*]. Workflow: create_case or open_case, read the state's text, \
edit_case step by step (values are TOML, with units, like \"40 m/s\" or \"2 mm\"), then start_job \
mesh, setup and run — or one refine — waiting with wait_job, then get_results. Parts of the \
geometry without a [boundary] table are walls. Only one job at a time; a stopped run goes on from \
its last saved time.";

fn response(id: Value, result: Value) -> String {
    serde_json::to_string(&json!({ "jsonrpc": "2.0", "id": id, "result": result })).expect("a response")
}

fn error_response(id: Value, code: i64, message: &str) -> String {
    serde_json::to_string(&json!({ "jsonrpc": "2.0", "id": id, "error": { "code": code, "message": message } }))
        .expect("a response")
}

/// The tools, as `tools/list` hands them out.
fn tools() -> Vec<Value> {
    [
        tool(
            "open_case",
            "Open the Vortek case in a folder and answer with its state (case.toml as text, the \
             parts, the sizes the mesher derives in metres, the mesh's cells, the job running), \
             its geometry's parts, and its results so far. The folder needs a case.toml; make \
             one with create_case. Paths are on the machine vortek runs on, relative to its \
             working directory.",
            json!({
                "type": "object",
                "properties": { "dir": { "type": "string", "description": "the case folder" } },
                "required": ["dir"],
            }),
        ),
        tool(
            "create_case",
            "Make a case in a folder (created if need be) from STL geometry files and open it. \
             Flow inside the geometry, or round it in a box `around` times its size. The files \
             are copied into the case. Answered like open_case.",
            json!({
                "type": "object",
                "properties": {
                    "dir": { "type": "string", "description": "the folder to make the case in" },
                    "files": {
                        "type": "array",
                        "description": "the STL files",
                        "items": {
                            "type": "object",
                            "properties": {
                                "name": { "type": "string", "description": "the file's name in the case" },
                                "path": { "type": "string", "description": "where to read it" },
                            },
                            "required": ["name", "path"],
                        },
                    },
                    "around": { "type": "number", "description": "flow round the geometry, in a box this many times its size" },
                },
                "required": ["dir", "files"],
            }),
        ),
        tool(
            "get_state",
            "The open case as it is now: case.toml as text (the source of truth), the parts a \
             condition can be set on, the sizes the mesher derives, the mesh's cells, and the \
             job running if any. Call after edits and jobs.",
            json!({ "type": "object", "properties": {} }),
        ),
        tool(
            "get_results",
            "The residuals of every time step of the last run so far, and the force reports: \
             Cd, Cl, their means over the last third, the range of Cd.",
            json!({ "type": "object", "properties": {} }),
        ),
        tool(
            "edit_case",
            "Change values in case.toml, all of them or none. Keys go from the top of the file, \
             like [\"run\", \"iterations\"] or [\"boundary\", \"inlet\", \"velocity\"]; values are \
             TOML as written in the file: \"\\\"40 m/s\\\"\" (a string carries its quotes), \
             \"3000\", \"{ intensity = \\\"1 %\\\" }\". base is the revision the edits were made \
             on, from the state, so changes made in between are not overwritten; without it they \
             apply to whatever is there. Answered with the new state, or rejected.",
            json!({
                "type": "object",
                "properties": {
                    "base": { "type": "string", "description": "the revision the edits were made on, from state" },
                    "edits": {
                        "type": "array",
                        "description": "the changes, applied all or none",
                        "items": {
                            "type": "object",
                            "properties": {
                                "op": { "type": "string", "enum": ["set", "set_table", "remove"] },
                                "keys": { "type": "array", "items": { "type": "string" } },
                                "value": { "type": "string", "description": "set: the value, as TOML" },
                                "entries": {
                                    "type": "array",
                                    "description": "set_table: the table's entries, values as TOML",
                                    "items": { "type": "array", "items": { "type": "string" }, "minItems": 2, "maxItems": 2 },
                                },
                            },
                            "required": ["op", "keys"],
                        },
                    },
                },
                "required": ["edits"],
            }),
        ),
        tool(
            "replace_case",
            "Replace case.toml as a whole; the text must parse as a valid case. Prefer edit_case \
             for changes. Answered with the new state, or rejected.",
            json!({
                "type": "object",
                "properties": {
                    "base": { "type": "string" },
                    "text": { "type": "string", "description": "the whole case.toml" },
                },
                "required": ["text"],
            }),
        ),
        tool(
            "start_job",
            "Start a job on the open case, one at a time: mesh (the hexcore mesh from the \
             geometry and [mesh]), setup (write the OpenFOAM files; force replaces files changed \
             by hand), run (the solver, going on from the last saved time), or refine (a finer \
             mesh where the solution needs it — factor times more cells, first layers for a y+ \
             if given, started from the old solution, then run). Answered with job_started and \
             the state; wait for the end with wait_job.",
            json!({
                "type": "object",
                "properties": {
                    "job": { "type": "string", "enum": ["mesh", "setup", "run", "refine"], "description": "what to do" },
                    "force": { "type": "boolean", "description": "setup: also replace files changed by hand" },
                    "factor": { "type": "number", "description": "refine: how many times more cells to aim for" },
                    "yplus": { "type": "number", "description": "refine: size the first layers for this y+" },
                    "map": { "type": "boolean", "description": "refine: start from the old solution (default true)" },
                    "then_run": { "type": "boolean", "description": "refine: run after meshing (default true)" },
                },
                "required": ["job"],
            }),
        ),
        tool(
            "wait_job",
            "Wait for the job at work, at most timeout_seconds (default 120). Answers with its \
             end as soon as it has one, or with its stage, the latest time step and the recent \
             report lines while it works; call again to go on waiting. With no job running, says \
             so.",
            json!({
                "type": "object",
                "properties": {
                    "timeout_seconds": { "type": "number", "description": "how long to wait at most" },
                },
            }),
        ),
        tool(
            "stop_job",
            "Stop the job at work. A run goes on from its last saved time when started again.",
            json!({ "type": "object", "properties": {} }),
        ),
    ]
    .to_vec()
}

/// One tool for `tools/list`.
fn tool(name: &str, description: &str, input_schema: Value) -> Value {
    json!({ "name": name, "description": description, "inputSchema": input_schema })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A folder that goes away with the test.
    struct Dir(std::path::PathBuf);
    impl Drop for Dir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn dir(name: &str) -> Dir {
        let d = std::env::temp_dir().join(format!("vortek-mcp-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        Dir(d)
    }

    /// A tetrahedron as an STL, for a case with geometry.
    fn stl(path: &std::path::Path) {
        let corners = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mut text = String::from("solid body\n");
        for [a, b, c] in [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]] {
            text += "facet normal 0 0 0\nouter loop\n";
            for p in [corners[a], corners[b], corners[c]] {
                text += &format!("vertex {} {} {}\n", p[0], p[1], p[2]);
            }
            text += "endloop\nendfacet\n";
        }
        std::fs::write(path, text + "endsolid body\n").unwrap();
    }

    /// The lines to say, the lines said back, as parsed JSON.
    fn talk(lines: String) -> Vec<Value> {
        let mut out = Vec::new();
        let input = std::io::Cursor::new(lines.into_bytes());
        serve_on(input, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        text.lines().map(|l| serde_json::from_str(l).unwrap()).collect()
    }

    /// The `tools/call` answer of a response, as JSON.
    fn answer(response: &Value) -> Value {
        let text = response["result"]["content"][0]["text"].as_str().unwrap();
        serde_json::from_str(text).unwrap()
    }

    fn call(id: u64, name: &str, arguments: Value) -> String {
        let mut params = json!({ "name": name });
        if !arguments.is_null() {
            params["arguments"] = arguments;
        }
        serde_json::to_string(&json!({ "jsonrpc": "2.0", "id": id, "method": "tools/call", "params": params })).unwrap()
    }

    #[test]
    fn handshake_and_tools() {
        let lines = [
            json!({ "jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {
                "protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": { "name": "test" }
            }})
            .to_string(),
            json!({ "jsonrpc": "2.0", "method": "notifications/initialized" }).to_string(),
            json!({ "jsonrpc": "2.0", "id": 2, "method": "tools/list" }).to_string(),
            json!({ "jsonrpc": "2.0", "id": 3, "method": "ping" }).to_string(),
        ]
        .join("\n");
        let got = talk(lines);
        assert_eq!(got.len(), 3, "the notification has no answer");
        assert_eq!(got[0]["result"]["protocolVersion"], "2025-06-18");
        assert_eq!(got[0]["result"]["serverInfo"]["name"], "vortek");
        assert!(got[0]["result"]["instructions"].as_str().unwrap().contains("case.toml"));
        let names: Vec<&str> =
            got[1]["result"]["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap()).collect();
        for want in
            ["open_case", "create_case", "get_state", "get_results", "edit_case", "start_job", "wait_job", "stop_job"]
        {
            assert!(names.contains(&want), "{want} missing: {names:?}");
        }
        assert!(got[2]["result"].as_object().unwrap().is_empty());
    }

    #[test]
    fn a_case_is_opened_edited_and_made() {
        let d = dir("case");
        std::fs::write(d.0.join("case.toml"), "# my case\n[run]\niterations = 100\n").unwrap();
        let lines = [
            json!({ "jsonrpc": "2.0", "id": 1, "method": "initialize", "params": { "protocolVersion": "2025-06-18" }})
                .to_string(),
            json!({ "jsonrpc": "2.0", "method": "notifications/initialized" }).to_string(),
            call(2, "open_case", json!({ "dir": d.0.display().to_string() })),
            call(
                3,
                "edit_case",
                json!({
                    "edits": [ { "op": "set", "keys": ["run", "iterations"], "value": "7" } ]
                }),
            ),
            call(
                4,
                "edit_case",
                json!({
                    "edits": [ { "op": "set", "keys": ["run", "iterations"], "value": "not toml" } ]
                }),
            ),
            call(5, "start_job", json!({ "job": "mesh" })),
            call(6, "wait_job", json!({ "timeout_seconds": 30 })),
            call(7, "stop_job", json!({})),
        ]
        .join("\n");
        let got = talk(lines);
        assert_eq!(got.len(), 7, "{got:?}");

        // Open: the state with the text, no geometry, no results yet.
        let a = answer(&got[1]);
        assert!(a["state"]["text"].as_str().unwrap().contains("iterations = 100"), "{a}");
        assert!(a["state"]["problem"].as_str().unwrap().contains("geometry"), "{a}");
        assert_eq!(a["results"]["steps"].as_array().unwrap().len(), 0);

        // An edit changes the case, the comment stays.
        let a = answer(&got[2]);
        assert!(a["state"]["text"].as_str().unwrap().contains("iterations = 7"), "{a}");
        assert!(a["state"]["text"].as_str().unwrap().contains("# my case"), "{a}");
        assert!(got[2]["result"]["isError"].is_null() || got[2]["result"]["isError"] == false);

        // A value that is not TOML is rejected, as an error answer.
        let a = answer(&got[3]);
        assert!(a["rejected"].as_str().unwrap().contains("TOML"), "{a}");
        assert_eq!(got[3]["result"]["isError"], true);

        // The job starts (the case has no geometry, so it fails at once).
        let a = answer(&got[4]);
        assert_eq!(a["job_started"]["job"], json!({ "kind": "mesh" }));
        assert_eq!(a["state"]["job"], json!({ "kind": "mesh" }));

        // Waiting brings the end, with the reason.
        let a = answer(&got[5]);
        assert_eq!(a["job_finished"]["ok"], false, "{a}");
        assert!(a["job_finished"]["summary"].as_str().unwrap().contains("geometry"), "{a}");
        assert!(a["recent"].as_array().unwrap().iter().any(|v| job_finished(v)), "{a}");

        // Stopping with no job says so.
        let a = answer(&got[6]);
        assert!(a["rejected"].as_str().unwrap().contains("no job"), "{a}");
        assert_eq!(got[6]["result"]["isError"], true);
    }

    #[test]
    fn a_case_is_made_from_geometry() {
        let d = dir("made");
        let g = dir("made-geometry");
        let stl_path = g.0.join("body.stl");
        stl(&stl_path);
        let lines = [
            json!({ "jsonrpc": "2.0", "id": 1, "method": "initialize", "params": { "protocolVersion": "2025-06-18" }})
                .to_string(),
            json!({ "jsonrpc": "2.0", "method": "notifications/initialized" }).to_string(),
            call(
                2,
                "create_case",
                json!({
                    "dir": d.0.display().to_string(),
                    "files": [ { "name": "body.stl", "path": stl_path.display().to_string() } ]
                }),
            ),
        ]
        .join("\n");
        let got = talk(lines);
        assert_eq!(got.len(), 2, "{got:?}");
        let a = answer(&got[1]);
        assert!(a.get("rejected").is_none(), "{a}");
        assert_eq!(a["geometry"]["parts"], json!(["body"]));
        assert_eq!(a["geometry"]["triangles"], 4);
        assert!(a["state"]["problem"].is_null(), "{a}");
        assert!(a["state"]["parts"].as_array().unwrap().contains(&json!("body")));
        assert!(d.0.join("geometry/body.stl").is_file());
        assert!(d.0.join("case.toml").is_file());
    }
}
