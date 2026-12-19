// Written for solidcorex. Apache-2.0.
//! Building a case at a point, in two stages so the body shows before the slow part (D77):
//! [`show`] builds the shown shape and meshes it (milliseconds), and the body is drawn at
//! once; then [`check`] runs the lab's report of the mode off the drawing path, at
//! [`Scope::Feature`] after each edit (everything but the face pairs) or [`Scope::Full`] when
//! asked. A newer edit cancels a stale check.
//!
//! Natively the build runs on one thread and the check on another, a stale check stopped by
//! its [`Stop`]. In the browser each runs in its own Web Worker (two instances of the
//! `lab-worker` program), the page's thread only loading the script and drawing: the body
//! comes back as a [`crate::wire::shown_text`] message, and a stale check is ended by
//! terminating its worker.

use scx_lab::case::Node;
use scx_lab::run::{ModeReport, NotMade, Scope, blend_targets, run_mode_check, shown_body};
use scx_lab::{Case, Mode, Point, load};
use scx_num::budget::Stop;

use crate::scene::Scene;

/// What to build.
#[derive(Debug, Clone, PartialEq)]
pub struct Request {
    /// Its number: a result is shown only for the newest request.
    pub seq: u64,
    /// The case's index in [`crate::CASES`].
    pub case: usize,
    /// The case's script.
    pub source: std::sync::Arc<str>,
    /// The parameters' values.
    pub point: Point,
    /// The proof mode.
    pub mode: Mode,
}

/// What the first stage gave: the case and its body ready to draw.
#[derive(Debug, Clone)]
pub struct Shown {
    /// The request's number.
    pub seq: u64,
    /// The case at the point, or why the script refused it.
    pub case: Result<Case, String>,
    /// The shown body ready to draw, or why there is none. Where the shown shape was not
    /// made, the inputs of the operation that failed, as they stood ([`failed_inputs`]).
    pub scene: Result<Scene, String>,
    /// Where the shown shape was not made: why, and what the scene shows instead.
    pub failed: Option<(String, String)>,
}

/// What a stage finished.
#[derive(Debug, Clone)]
pub enum Done {
    /// The body, drawn at once.
    Shown(Box<Shown>),
    /// The lab's report of the mode, for the request numbered `seq`.
    Checked {
        /// The request's number.
        seq: u64,
        /// The check's scope.
        scope: Scope,
        /// The report.
        report: Box<ModeReport>,
    },
    /// The check for the request numbered `seq` could not run (the worker did not start or
    /// load, the ask was not posted, or the case was refused): nothing more will come of it.
    Failed {
        /// The request's number.
        seq: u64,
        /// The check's scope.
        scope: Scope,
        /// Why.
        why: String,
    },
}

/// The first stage: the script, the shown shape and its mesh; no check.
///
/// The shown shape is built alone (the case's expectations set aside), so it shows even
/// where a shape only an expectation needs was not made. Where the shown shape itself was
/// not made, the inputs of the node that failed are shown ([`failed_inputs`]).
pub fn show(req: &Request) -> Shown {
    let case = load(&req.source, &req.point).map_err(|e| match (e.line, e.column) {
        (Some(l), Some(c)) => format!("{} (line {l}, column {c})", e.message),
        _ => e.message,
    });
    let (scene, failed) = match &case {
        Ok(c) => {
            let mut alone = c.clone();
            alone.expects.clear();
            match shown_body(&alone, req.mode) {
                Ok(b) => (Scene::of(&b), None),
                Err(n) => {
                    let why = format!("not made: node {} {} ({})", n.node, n.name, n.kind);
                    match failed_inputs(c, &n, req.mode) {
                        Some((s, what)) => (Ok(s), Some((why, what))),
                        None => (Err(why), None),
                    }
                }
            }
        }
        Err(e) => (Err(e.clone()), None),
    };
    Shown {
        seq: req.seq,
        case,
        scene,
        failed,
    }
}

/// The second stage: the lab's report of `case` under `mode` (its check at `scope`, volume
/// and expectations), ended early once `stop` is set. The body it builds again is not used
/// (`perf:` the shown shape's build is milliseconds beside the check, and the check runs
/// where the body is not: another thread, or the Web Worker).
pub fn check(case: &Case, mode: Mode, scope: Scope, stop: &Stop) -> ModeReport {
    run_mode_check(case, mode, scope, stop).0
}

/// A worker's answer to a message (the `lab-worker` program's whole work): for a build ask,
/// the shown body built and meshed ([`show`], as [`crate::wire::shown_text`]); for a check
/// ask, the report of the check, or a failure message where the ask cannot be read or its
/// case is refused (the page never waits on a check that will not run).
pub fn serve(message: &str) -> String {
    if let Some(b) = crate::wire::build_of(message) {
        let Some((_, source)) = crate::CASES.get(b.case) else {
            return crate::wire::failed_text(Some(b.seq), "no such case");
        };
        let shown = show(&Request {
            seq: b.seq,
            case: b.case,
            source: (*source).into(),
            point: b.point,
            mode: b.mode,
        });
        return crate::wire::shown_text(shown.seq, &shown.scene, shown.failed.as_ref());
    }
    let Some(a) = crate::wire::ask_of(message) else {
        return crate::wire::failed_text(None, "the worker could not read the ask");
    };
    let Some((_, source)) = crate::CASES.get(a.case) else {
        return crate::wire::failed_text(Some(a.seq), "no such case");
    };
    match load(source, &a.point) {
        Ok(case) => {
            let r = check(&case, a.mode, a.scope, &Stop::new());
            crate::wire::report_text(a.seq, a.scope, &r)
        }
        Err(e) => crate::wire::failed_text(Some(a.seq), &format!("case refused: {}", e.message)),
    }
}

/// The next check worth running: checks are taken one at a time, in the order asked, and a
/// stopped one (a newer edit or button set its flag) is skipped. Never the newest of a batch:
/// a late automatic Feature check queued behind the Full one asked after it carries a set flag
/// and must not displace it (t2 1218zzFB). `None` once the queue is closed.
#[cfg(not(target_arch = "wasm32"))]
pub fn next_live<T>(
    checks: &std::sync::mpsc::Receiver<(T, Scope, std::sync::Arc<Stop>)>,
) -> Option<(T, Scope, std::sync::Arc<Stop>)> {
    loop {
        let c = checks.recv().ok()?;
        if !c.2.is_set() {
            return Some(c);
        }
    }
}

/// The colour a failed Boolean's tool is drawn in (sRGB).
pub const TOOL_TINT: [u8; 3] = [235, 90, 40];

/// The entities of `failed` in the body of its input node `input`.
fn named_in(failed: &NotMade, input: usize) -> Vec<scx_brep::Entity> {
    failed
        .entities
        .iter()
        .filter(|(n, _)| *n == input)
        .map(|(_, x)| *x)
        .collect()
}

/// What the error's named entities came to: none, or how many are marked and how many the
/// drawn bodies do not have (shells, regions, or ids of a body the operation made on the way).
fn named_said(named: usize, found: usize) -> String {
    match (named, found) {
        (0, _) => String::new(),
        (1, 1) => "; the entity the error names marked".to_string(),
        (n, f) if f == n => format!("; the {n} entities the error names marked"),
        (n, f) => format!("; {f} of the {n} entities the error names marked (the rest not drawn)"),
    }
}

/// The inputs of the node of `case` that was not made (`failed.node`), built under `mode`
/// and merged into one scene: a blend's body (its whole input), a Boolean's body and its tool
/// (tinted [`TOOL_TINT`]); with a line saying what is shown. The entities the kernel's error
/// names ([`NotMade::entities`], row `PF5779`) are marked [`crate::scene::NAMED`]. `None`
/// for a primitive, or where no input could be built.
pub fn failed_inputs(case: &Case, failed: &NotMade, mode: Mode) -> Option<(Scene, String)> {
    let node = failed.node;
    let named = failed.entities.len();
    let inputs: Vec<(usize, &str, Option<[u8; 3]>)> = match case.nodes.get(node)? {
        Node::Blend { body, .. } => {
            // the input with the edges the blend took, by the build's own selection
            let (input, edges) = blend_targets(case, node, mode).ok()?;
            let mut s = Scene::of(&input).ok()?;
            let ids: Vec<String> = edges.iter().map(ToString::to_string).collect();
            for e in &mut s.edges {
                e.target = ids.contains(&e.id);
            }
            let found = s.name(&input, &named_in(failed, *body));
            let n = ids.len();
            let s = Scene::merge(vec![("input".to_string(), None, s)]);
            return Some((
                s,
                format!(
                    "showing the failed blend's input (node {body}), its {n} edges marked{}",
                    named_said(named, found)
                ),
            ));
        }
        Node::Boolean { a, b, .. } => vec![(*a, "body", None), (*b, "tool", Some(TOOL_TINT))],
        _ => return None,
    };
    let mut parts = Vec::new();
    let mut said = Vec::new();
    let mut found = 0;
    // an input node in both slots (`subtract(a, a)`) is marked on both and counted once
    let mut counted = Vec::new();
    for (n, label, tint) in inputs {
        let mut c = case.clone();
        c.show = Some(n);
        c.expects.clear();
        let Ok(body) = shown_body(&c, mode) else {
            continue;
        };
        if let Ok(mut s) = Scene::of(&body) {
            let drawn = s.name(&body, &named_in(failed, n));
            if !counted.contains(&n) {
                counted.push(n);
                found += drawn;
            }
            said.push(format!("{label} = node {n}"));
            parts.push((label.to_string(), tint, s));
        }
    }
    (!parts.is_empty()).then(|| {
        (
            Scene::merge(parts),
            format!(
                "showing the failed node {node}'s inputs: {}{}",
                said.join(", "),
                named_said(named, found)
            ),
        )
    })
}

/// Runs the builds and the checks off the window's drawing path.
pub struct Runner {
    #[cfg(not(target_arch = "wasm32"))]
    builds: std::sync::mpsc::Sender<(Request, std::sync::Arc<Stop>)>,
    #[cfg(not(target_arch = "wasm32"))]
    checks: std::sync::mpsc::Sender<(Request, Scope, std::sync::Arc<Stop>)>,
    #[cfg(not(target_arch = "wasm32"))]
    receive: std::sync::mpsc::Receiver<Done>,
    /// The running check's flag: set when a newer edit makes it stale.
    #[cfg(not(target_arch = "wasm32"))]
    stop: std::sync::Arc<Stop>,
    #[cfg(target_arch = "wasm32")]
    web: web::Web,
}

#[cfg(not(target_arch = "wasm32"))]
fn newest<T>(requests: &std::sync::mpsc::Receiver<T>, mut req: T) -> T {
    while let Ok(newer) = requests.try_recv() {
        req = newer;
    }
    req
}

impl Runner {
    /// A runner; `wake` asks the window to redraw when a stage is done.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        use std::sync::Arc;
        use std::sync::mpsc::channel;
        let wake = Arc::new(wake);
        let (builds, build_rx) = channel::<(Request, Arc<Stop>)>();
        let (checks, check_rx) = channel::<(Request, Scope, Arc<Stop>)>();
        let (done, receive) = channel();
        let check_done = done.clone();
        let to_check = checks.clone();
        let (w1, w2) = (wake.clone(), wake);
        // Large stacks, as the kernel's deep cases need (the window thread's is not used).
        let build = std::thread::Builder::new()
            .name("lab-build".into())
            .stack_size(256 << 20)
            .spawn(move || {
                while let Ok(r) = build_rx.recv() {
                    let (req, stop) = newest(&build_rx, r);
                    let shown = show(&req);
                    let made = shown.case.is_ok();
                    if done.send(Done::Shown(Box::new(shown))).is_err() {
                        break;
                    }
                    w1();
                    // the body is on its way to the screen; now its check, on the other thread
                    if made && !stop.is_set() {
                        let _ = to_check.send((req, Scope::Feature, stop));
                    }
                }
            });
        let check = std::thread::Builder::new()
            .name("lab-check".into())
            .stack_size(256 << 20)
            .spawn(move || {
                while let Some((req, scope, stop)) = next_live(&check_rx) {
                    let seq = req.seq;
                    let done = match load(&req.source, &req.point) {
                        Ok(case) => {
                            let report = Box::new(check(&case, req.mode, scope, &stop));
                            // a stale check's report is dropped: a newer edit set its flag
                            if stop.is_set() {
                                continue;
                            }
                            Done::Checked { seq, scope, report }
                        }
                        Err(e) => Done::Failed {
                            seq,
                            scope,
                            why: format!("case refused: {}", e.message),
                        },
                    };
                    if check_done.send(done).is_err() {
                        break;
                    }
                    w2();
                }
            });
        debug_assert!(
            build.is_ok() && check.is_ok(),
            "the lab threads did not start"
        );
        Self {
            builds,
            checks,
            receive,
            stop: Arc::new(Stop::new()),
        }
    }

    /// A runner; the build runs between frames, the check in the Web Worker.
    #[cfg(target_arch = "wasm32")]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        Self {
            web: web::Web::new(wake),
        }
    }

    /// Asks for a build, then its check at [`Scope::Feature`]; a check still running for an
    /// older request is cancelled.
    pub fn ask(&mut self, req: Request) {
        #[cfg(not(target_arch = "wasm32"))]
        {
            self.stop.set();
            self.stop = std::sync::Arc::new(Stop::new());
            let _ = self.builds.send((req, self.stop.clone()));
        }
        #[cfg(target_arch = "wasm32")]
        self.web.ask(req);
    }

    /// Asks for the [`Scope::Full`] check of the request already built (the button); a check
    /// still running is cancelled, and a newer edit cancels this one.
    pub fn ask_full(&mut self, req: Request) {
        #[cfg(not(target_arch = "wasm32"))]
        {
            self.stop.set();
            self.stop = std::sync::Arc::new(Stop::new());
            let _ = self.checks.send((req, Scope::Full, self.stop.clone()));
        }
        #[cfg(target_arch = "wasm32")]
        self.web.check(req, Scope::Full);
    }

    /// The stages finished since the last poll.
    pub fn poll(&mut self) -> Vec<Done> {
        #[cfg(not(target_arch = "wasm32"))]
        {
            self.receive.try_iter().collect()
        }
        #[cfg(target_arch = "wasm32")]
        {
            self.web.poll()
        }
    }
}

/// The browser's half: the build between frames, the check in a Web Worker.
/// What a build worker's failure does (t2 1218zzFP), `building` the number of the build
/// awaited and `failure` the failure's number (none: the worker itself failed: it did not
/// start, a message could not be posted, its script did not load, or it reported an error of
/// its own).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BuildFailure {
    /// Whether the worker is ended, so the next build starts a new one: for its own failures,
    /// even while idle.
    pub retire: bool,
    /// The build that will not come and is answered as failed (its body saying why, its
    /// Feature check run in the check worker), if it is the one awaited. A numbered failure
    /// of an older build leaves the worker and the newer build alone.
    pub fail: Option<u64>,
}

/// See [`BuildFailure`].
#[must_use]
pub fn build_failure(building: Option<u64>, failure: Option<u64>) -> BuildFailure {
    match failure {
        None => BuildFailure {
            retire: true,
            fail: building,
        },
        Some(n) => BuildFailure {
            retire: false,
            fail: building.filter(|b| *b == n),
        },
    }
}

#[cfg(target_arch = "wasm32")]
mod web {
    use std::sync::{Arc, Mutex};

    use scx_lab::run::Scope;
    use scx_lab::{Case, load};
    use wasm_bindgen::JsCast as _;
    use wasm_bindgen::prelude::{Closure, JsValue};

    use super::{Done, Request, Shown};
    use crate::wire::{
        Ask, READY, ask_text, build_text, failed_of, failed_text, report_of, shown_of,
    };

    /// The workers' script (trunk's loader for the `lab-worker` program): one instance builds,
    /// another checks.
    const WORKER: &str = "./lab-worker_loader.js";

    /// A running worker and its message and error handlers (kept alive as long as the
    /// worker).
    type Running = (
        web_sys::Worker,
        Closure<dyn Fn(web_sys::MessageEvent)>,
        Closure<dyn Fn(web_sys::Event)>,
    );

    /// One worker: started at once (loading its program takes about a second), its asks held
    /// until it says it is ready (a message posted while it loads is lost).
    struct Worker {
        running: Option<Running>,
        ready: bool,
        outbox: Option<String>,
        inbox: Arc<Mutex<Vec<String>>>,
    }

    impl Worker {
        fn new(wake: &Arc<dyn Fn() + Send + Sync>) -> Self {
            let mut w = Self {
                running: None,
                ready: false,
                outbox: None,
                inbox: Arc::new(Mutex::new(Vec::new())),
            };
            w.running = w.start(wake);
            w
        }

        fn start(&self, wake: &Arc<dyn Fn() + Send + Sync>) -> Option<Running> {
            let worker = web_sys::Worker::new(WORKER).ok()?;
            let (inbox, w) = (self.inbox.clone(), wake.clone());
            let on =
                Closure::<dyn Fn(web_sys::MessageEvent)>::new(move |e: web_sys::MessageEvent| {
                    if let Some(t) = e.data().as_string() {
                        if let Ok(mut i) = inbox.lock() {
                            i.push(t);
                        }
                        w();
                    }
                });
            worker.set_onmessage(Some(on.as_ref().unchecked_ref()));
            // a worker whose program fails to load or throws says so as an error event
            let (inbox, w) = (self.inbox.clone(), wake.clone());
            let on_error = Closure::<dyn Fn(web_sys::Event)>::new(move |_: web_sys::Event| {
                if let Ok(mut i) = inbox.lock() {
                    i.push(failed_text(None, "the worker failed to load or stopped"));
                }
                w();
            });
            worker.set_onerror(Some(on_error.as_ref().unchecked_ref()));
            Some((worker, on, on_error))
        }

        /// Ends the worker; the next ask starts a new one.
        fn end(&mut self) {
            if let Some((w, _, _)) = self.running.take() {
                w.terminate();
            }
            self.ready = false;
            self.outbox = None;
        }

        /// Holds `message` for the worker, started if need be, and posts it once it listens.
        /// `Err` where the worker cannot start or the message cannot be posted.
        fn send(
            &mut self,
            message: String,
            wake: &Arc<dyn Fn() + Send + Sync>,
        ) -> Result<(), &'static str> {
            if self.running.is_none() {
                self.running = self.start(wake);
            }
            if self.running.is_none() {
                return Err("the worker did not start");
            }
            self.outbox = Some(message);
            self.flush()
        }

        fn flush(&mut self) -> Result<(), &'static str> {
            if let (true, Some((w, _, _))) = (self.ready, &self.running)
                && let Some(m) = self.outbox.take()
                && w.post_message(&JsValue::from_str(&m)).is_err()
            {
                return Err("the ask could not be posted to the worker");
            }
            Ok(())
        }

        /// The worker's messages since the last call, `ready` taken in (and a held ask posted).
        fn take(&mut self) -> (Vec<String>, Result<(), &'static str>) {
            let mut out = Vec::new();
            let mut posted = Ok(());
            let got: Vec<String> = self
                .inbox
                .lock()
                .map_or_else(|_| Vec::new(), |mut i| i.drain(..).collect());
            for t in got {
                if t == READY {
                    self.ready = true;
                    posted = self.flush();
                } else {
                    out.push(t);
                }
            }
            (out, posted)
        }
    }

    pub(super) struct Web {
        wake: Arc<dyn Fn() + Send + Sync>,
        /// The build worker: the shown body built and meshed off the page's thread. Never
        /// ended for a newer edit (a build takes milliseconds); a stale build's answer is
        /// dropped by its number.
        builder: Worker,
        /// The request being built, with its case (loaded on the page: milliseconds).
        building: Option<(Request, Case)>,
        /// The check worker: a newer edit ends it while it checks (a check takes seconds).
        checker: Worker,
        /// The request and scope whose check the checker is running (posted) or will run.
        busy: Option<(u64, Scope)>,
        /// Results to hand over at the next poll.
        out: Vec<Done>,
    }

    impl Web {
        pub(super) fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
            let wake: Arc<dyn Fn() + Send + Sync> = Arc::new(wake);
            Self {
                builder: Worker::new(&wake),
                building: None,
                checker: Worker::new(&wake),
                busy: None,
                out: Vec::new(),
                wake,
            }
        }

        fn ask_of(req: Request, scope: Scope) -> Ask {
            Ask {
                seq: req.seq,
                scope,
                case: req.case,
                mode: req.mode,
                point: req.point,
            }
        }

        pub(super) fn ask(&mut self, req: Request) {
            self.cancel();
            match load(&req.source, &req.point) {
                Err(e) => {
                    self.building = None;
                    let why = match (e.line, e.column) {
                        (Some(l), Some(c)) => format!("{} (line {l}, column {c})", e.message),
                        _ => e.message,
                    };
                    self.out.push(Done::Shown(Box::new(Shown {
                        seq: req.seq,
                        case: Err(why.clone()),
                        scene: Err(why),
                        failed: None,
                    })));
                }
                Ok(case) => {
                    let m = build_text(&Self::ask_of(req.clone(), Scope::Feature));
                    self.building = Some((req, case));
                    if let Err(why) = self.builder.send(m, &self.wake) {
                        self.build_fault(None, why);
                    }
                }
            }
            (self.wake)();
        }

        /// A build worker's failure, numbered or the worker's own ([`super::build_failure`]):
        /// the worker ended if it failed itself, and the build awaited answered if it will
        /// not come: its body says why, and its Feature check still runs (in the check
        /// worker, which builds for itself), so the pending check ends with a report or a
        /// failure and Full stays available for the loaded case.
        fn build_fault(&mut self, failure: Option<u64>, why: &str) {
            let what = super::build_failure(self.building.as_ref().map(|(r, _)| r.seq), failure);
            if what.retire {
                self.builder.end();
            }
            let Some(seq) = what.fail else { return };
            if let Some((req, case)) = self.building.take_if(|(r, _)| r.seq == seq) {
                self.out.push(Done::Shown(Box::new(Shown {
                    seq: req.seq,
                    case: Ok(case),
                    scene: Err(format!("build worker: {why}")),
                    failed: None,
                })));
                self.check(req, Scope::Feature);
            }
        }

        /// Ends a running check: a worker cannot be interrupted, so it is terminated and the
        /// next check starts a new one. An ask still held for loading is simply dropped.
        fn cancel(&mut self) {
            if self.busy.take().is_some() && self.checker.outbox.take().is_none() {
                self.checker.end();
            }
        }

        /// Ends the pending check as failed: reported at the next poll, nothing more awaited.
        fn fail(&mut self, why: &str) {
            self.checker.outbox = None;
            if let Some((seq, scope)) = self.busy.take() {
                self.out.push(Done::Failed {
                    seq,
                    scope,
                    why: why.to_string(),
                });
            }
        }

        pub(super) fn check(&mut self, req: Request, scope: Scope) {
            self.cancel();
            self.busy = Some((req.seq, scope));
            if let Err(why) = self
                .checker
                .send(ask_text(&Self::ask_of(req, scope)), &self.wake)
            {
                self.checker.end();
                self.fail(&format!("check {why}"));
            }
        }

        pub(super) fn poll(&mut self) -> Vec<Done> {
            let (built, posted) = self.builder.take();
            if let Err(why) = posted {
                self.build_fault(None, why);
            }
            for t in built {
                if let Some((seq, why)) = failed_of(&t) {
                    self.build_fault(seq, &why);
                    continue;
                }
                let Some((seq, scene, failed)) = shown_of(&t) else {
                    continue;
                };
                // an older build's answer is dropped: a newer edit is being built
                if let Some((req, case)) = self.building.take_if(|(r, _)| r.seq == seq) {
                    self.out.push(Done::Shown(Box::new(Shown {
                        seq,
                        case: Ok(case),
                        scene,
                        failed,
                    })));
                    // the body is on its way to the screen; now its check, in the other worker
                    self.check(req, Scope::Feature);
                }
            }
            let (checked, posted) = self.checker.take();
            if let Err(why) = posted {
                self.checker.end();
                self.fail(&format!("check {why}"));
            }
            for t in checked {
                if let Some((seq, why)) = failed_of(&t) {
                    // the worker's own failure (no number) ends it: the next check starts anew
                    if seq.is_none() {
                        self.checker.end();
                    }
                    if seq.is_none() || self.busy.is_some_and(|(s, _)| Some(s) == seq) {
                        self.fail(&why);
                    }
                    continue;
                }
                if let Some((seq, scope, r)) = report_of(&t) {
                    // the active scope stays with the number: a stale scope's report never
                    // clears the pending one (t2 1218zzFB)
                    if self.busy == Some((seq, scope)) {
                        self.busy = None;
                    }
                    self.out.push(Done::Checked {
                        seq,
                        scope,
                        report: Box::new(r),
                    });
                }
            }
            std::mem::take(&mut self.out)
        }
    }
}
