// Written for solidcorex. Apache-2.0.
//! Building a case at a point, in two stages so the body shows before the slow part (D77):
//! [`show`] builds the shown shape and meshes it (milliseconds), and the body is drawn at
//! once; then [`check`] runs the lab's report of the mode off the drawing path, at
//! [`Scope::Feature`] after each edit (everything but the face pairs) or [`Scope::Full`] when
//! asked. A newer edit cancels a stale check.
//!
//! Natively the build runs on one thread and the check on another, a stale check stopped by
//! its [`Stop`]. In the browser the build runs between frames (the frame showing the edit is
//! drawn first) and the check in a Web Worker (the `lab-worker` program), a stale check ended
//! by terminating the worker.

use scx_lab::case::Node;
use scx_lab::run::{ModeReport, Scope, blend_targets, run_mode_check, shown_body};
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
    pub source: &'static str,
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
}

/// The first stage: the script, the shown shape and its mesh; no check.
///
/// The shown shape is built alone (the case's expectations set aside), so it shows even
/// where a shape only an expectation needs was not made. Where the shown shape itself was
/// not made, the inputs of the node that failed are shown ([`failed_inputs`]).
pub fn show(req: &Request) -> Shown {
    let case = load(req.source, &req.point).map_err(|e| match (e.line, e.column) {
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
                    match failed_inputs(c, n.node, req.mode) {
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

/// The check worker's answer to a message (the `lab-worker` program's whole work): the
/// report of the check the message asks, as a message; `None` for a message it cannot read.
pub fn serve(message: &str) -> Option<String> {
    let a = crate::wire::ask_of(message)?;
    let source = crate::CASES.get(a.case)?.1;
    let case = load(source, &a.point).ok()?;
    let r = check(&case, a.mode, a.scope, &Stop::new());
    Some(crate::wire::report_text(a.seq, a.scope, &r))
}

/// The colour a failed Boolean's tool is drawn in (sRGB).
pub const TOOL_TINT: [u8; 3] = [235, 90, 40];

/// The inputs of the node `node` of `case` that was not made, built under `mode` and merged
/// into one scene: a blend's body (its whole input), a Boolean's body and its tool (tinted
/// [`TOOL_TINT`]); with a line saying what is shown. `None` for a primitive, or where no input
/// could be built.
pub fn failed_inputs(case: &Case, node: usize, mode: Mode) -> Option<(Scene, String)> {
    let inputs: Vec<(usize, &str, Option<[u8; 3]>)> = match case.nodes.get(node)? {
        Node::Blend { body, .. } => {
            // the input with the edges the blend took, by the build's own selection
            let (input, edges) = blend_targets(case, node, mode).ok()?;
            let mut s = Scene::of(&input).ok()?;
            let ids: Vec<String> = edges.iter().map(ToString::to_string).collect();
            for e in &mut s.edges {
                e.target = ids.contains(&e.id);
            }
            let n = ids.len();
            let s = Scene::merge(vec![("input".to_string(), None, s)]);
            return Some((
                s,
                format!("showing the failed blend's input (node {body}), its {n} edges marked"),
            ));
        }
        Node::Boolean { a, b, .. } => vec![(*a, "body", None), (*b, "tool", Some(TOOL_TINT))],
        _ => return None,
    };
    let mut parts = Vec::new();
    let mut said = Vec::new();
    for (n, label, tint) in inputs {
        let mut c = case.clone();
        c.show = Some(n);
        c.expects.clear();
        if let Ok(s) = shown_body(&c, mode)
            .map_err(|_| ())
            .and_then(|b| Scene::of(&b).map_err(|_| ()))
        {
            said.push(format!("{label} = node {n}"));
            parts.push((label.to_string(), tint, s));
        }
    }
    (!parts.is_empty()).then(|| {
        (
            Scene::merge(parts),
            format!(
                "showing the failed node {node}'s inputs: {}",
                said.join(", ")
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
                while let Ok(r) = check_rx.recv() {
                    let (req, scope, stop) = newest(&check_rx, r);
                    if stop.is_set() {
                        continue;
                    }
                    let Ok(case) = load(req.source, &req.point) else {
                        continue;
                    };
                    let report = Box::new(check(&case, req.mode, scope, &stop));
                    // a stale check's report is dropped: a newer edit set its flag
                    if stop.is_set() {
                        continue;
                    }
                    let seq = req.seq;
                    if check_done
                        .send(Done::Checked { seq, scope, report })
                        .is_err()
                    {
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

    /// Whether a stage is waiting to run between frames (the browser).
    pub fn waiting(&self) -> bool {
        #[cfg(not(target_arch = "wasm32"))]
        {
            false
        }
        #[cfg(target_arch = "wasm32")]
        {
            self.web.waiting()
        }
    }

    /// The stages finished since the last poll. In the browser `painted` says the frame
    /// showing the last change has been drawn, so the build may block now.
    pub fn poll(&mut self, painted: bool) -> Vec<Done> {
        #[cfg(not(target_arch = "wasm32"))]
        {
            let _ = painted;
            self.receive.try_iter().collect()
        }
        #[cfg(target_arch = "wasm32")]
        {
            self.web.poll(painted)
        }
    }
}

/// The browser's half: the build between frames, the check in a Web Worker.
#[cfg(target_arch = "wasm32")]
mod web {
    use std::sync::{Arc, Mutex};

    use scx_lab::run::Scope;
    use wasm_bindgen::JsCast as _;
    use wasm_bindgen::prelude::{Closure, JsValue};

    use super::{Done, Request, show};
    use crate::wire::{Ask, ask_text, report_of};

    /// The worker's script (trunk's loader for the `lab-worker` program).
    const WORKER: &str = "./lab-worker_loader.js";
    use crate::wire::READY;

    /// A running worker and its message handler (kept alive as long as the worker).
    type Running = (web_sys::Worker, Closure<dyn Fn(web_sys::MessageEvent)>);

    pub(super) struct Web {
        wake: Arc<dyn Fn() + Send + Sync>,
        queued: Option<Request>,
        worker: Option<Running>,
        /// Whether the worker's program has started and listens (it says `ready`): a
        /// message posted before that is lost.
        ready: bool,
        /// The ask waiting for the worker to be ready.
        outbox: Option<String>,
        /// The request whose check the worker is running (posted) or will run.
        busy: Option<u64>,
        /// The worker's answers not yet polled.
        inbox: Arc<Mutex<Vec<String>>>,
    }

    impl Web {
        pub(super) fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
            let mut web = Self {
                wake: Arc::new(wake),
                queued: None,
                worker: None,
                ready: false,
                outbox: None,
                busy: None,
                inbox: Arc::new(Mutex::new(Vec::new())),
            };
            // started at once: loading the worker's program takes seconds
            web.worker = web.start();
            web
        }

        pub(super) fn ask(&mut self, req: Request) {
            self.cancel();
            self.queued = Some(req);
        }

        /// Ends a running check: a worker cannot be interrupted, so it is terminated and the
        /// next check starts a new one.
        fn cancel(&mut self) {
            if self.busy.take().is_some()
                && self.outbox.take().is_none()
                && let Some((w, _)) = self.worker.take()
            {
                w.terminate();
                self.ready = false;
            }
        }

        /// Posts the waiting ask once the worker listens.
        fn flush(&mut self) {
            if let (true, Some((w, _))) = (self.ready, &self.worker)
                && let Some(m) = self.outbox.take()
                && w.post_message(&JsValue::from_str(&m)).is_err()
            {
                self.busy = None;
            }
        }

        pub(super) fn check(&mut self, req: Request, scope: Scope) {
            self.cancel();
            if self.worker.is_none() {
                self.worker = self.start();
            }
            if self.worker.is_none() {
                return;
            }
            let ask = Ask {
                seq: req.seq,
                scope,
                case: req.case,
                mode: req.mode,
                point: req.point,
            };
            self.outbox = Some(ask_text(&ask));
            self.busy = Some(req.seq);
            self.flush();
        }

        fn start(&self) -> Option<Running> {
            let worker = web_sys::Worker::new(WORKER).ok()?;
            let inbox = self.inbox.clone();
            let wake = self.wake.clone();
            let on =
                Closure::<dyn Fn(web_sys::MessageEvent)>::new(move |e: web_sys::MessageEvent| {
                    if let Some(t) = e.data().as_string() {
                        if let Ok(mut i) = inbox.lock() {
                            i.push(t);
                        }
                        wake();
                    }
                });
            worker.set_onmessage(Some(on.as_ref().unchecked_ref()));
            Some((worker, on))
        }

        pub(super) fn waiting(&self) -> bool {
            self.queued.is_some()
        }

        pub(super) fn poll(&mut self, painted: bool) -> Vec<Done> {
            let mut out: Vec<Done> = Vec::new();
            let answers: Vec<String> = self
                .inbox
                .lock()
                .map_or_else(|_| Vec::new(), |mut i| i.drain(..).collect());
            for t in answers {
                if t == READY {
                    self.ready = true;
                    self.flush();
                    continue;
                }
                if let Some((seq, scope, r)) = report_of(&t) {
                    if self.busy == Some(seq) {
                        self.busy = None;
                    }
                    out.push(Done::Checked {
                        seq,
                        scope,
                        report: Box::new(r),
                    });
                }
            }
            if painted && let Some(req) = self.queued.take() {
                let shown = show(&req);
                let made = shown.case.is_ok();
                out.push(Done::Shown(Box::new(shown)));
                // the body goes to the screen with this frame; the check runs in the worker
                if made {
                    self.check(req, Scope::Feature);
                }
            }
            out
        }
    }
}
