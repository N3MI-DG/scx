// Written for solidcorex. Apache-2.0.
//! Building a case at a point: the lab's report of the chosen mode and the shown body made
//! ready to draw. Natively it runs on a worker thread, the newest request first; in the
//! browser it runs between frames (a Web Worker is a later slice).

use scx_lab::case::Node;
use scx_lab::run::{ModeReport, run_mode, shown_body};
use scx_lab::{Case, Mode, Point, load};

use crate::scene::Scene;

/// What to build.
#[derive(Debug, Clone, PartialEq)]
pub struct Request {
    /// Its number: a result is shown only for the newest request.
    pub seq: u64,
    /// The case's script.
    pub source: &'static str,
    /// The parameters' values.
    pub point: Point,
    /// The proof mode.
    pub mode: Mode,
}

/// What a build gave.
#[derive(Debug, Clone)]
pub struct Built {
    /// The request's number.
    pub seq: u64,
    /// The case at the point, or why the script refused it.
    pub case: Result<Case, String>,
    /// The mode's report.
    pub report: Option<ModeReport>,
    /// The shown body ready to draw, or why there is none. Where the shown shape was not
    /// made, the inputs of the operation that failed, as they stood ([`failed_inputs`]).
    pub scene: Result<Scene, String>,
    /// Where the shown shape was not made: why, and what the scene shows instead.
    pub failed: Option<(String, String)>,
}

/// The colour a failed Boolean's tool is drawn in (sRGB).
pub const TOOL_TINT: [u8; 3] = [235, 90, 40];

/// The inputs of the node `node` of `case` that was not made, built under `mode` and merged
/// into one scene: a blend's body (its whole input), a Boolean's body and its tool (tinted
/// [`TOOL_TINT`]); with a line saying what is shown. `None` for a primitive, or where no input
/// could be built.
pub fn failed_inputs(case: &Case, node: usize, mode: Mode) -> Option<(Scene, String)> {
    let inputs: Vec<(usize, &str, Option<[u8; 3]>)> = match case.nodes.get(node)? {
        Node::Blend { body, .. } => vec![(*body, "input", None)],
        Node::Boolean { a, b, .. } => vec![(*a, "body", None), (*b, "tool", Some(TOOL_TINT))],
        _ => return None,
    };
    let mut parts = Vec::new();
    let mut said = Vec::new();
    for (n, label, tint) in inputs {
        let mut c = case.clone();
        c.show = Some(n);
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

/// Builds `req` (the kernel's work, then the display mesh).
pub fn build(req: &Request) -> Built {
    let case = load(req.source, &req.point).map_err(|e| match (e.line, e.column) {
        (Some(l), Some(c)) => format!("{} (line {l}, column {c})", e.message),
        _ => e.message,
    });
    let (report, scene, failed) = match &case {
        Ok(c) => {
            let report = run_mode(c, req.mode);
            // perf: the shown body is built a second time (run_mode keeps it private); one
            // build returning both is asked of scx-lab.
            match shown_body(c, req.mode) {
                Ok(b) => (Some(report), Scene::of(&b), None),
                Err(n) => {
                    let why = format!("not made: node {} {} ({})", n.node, n.name, n.kind);
                    match failed_inputs(c, n.node, req.mode) {
                        Some((s, what)) => (Some(report), Ok(s), Some((why, what))),
                        None => (Some(report), Err(why), None),
                    }
                }
            }
        }
        Err(e) => (None, Err(e.clone()), None),
    };
    Built {
        seq: req.seq,
        case,
        report,
        scene,
        failed,
    }
}

/// Runs builds off the window's thread where it can.
pub struct Runner {
    #[cfg(not(target_arch = "wasm32"))]
    send: std::sync::mpsc::Sender<Request>,
    #[cfg(not(target_arch = "wasm32"))]
    receive: std::sync::mpsc::Receiver<Built>,
    #[cfg(target_arch = "wasm32")]
    queued: Option<Request>,
}

impl Runner {
    /// A runner; `wake` asks the window to redraw when a build is done.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn new(wake: impl Fn() + Send + 'static) -> Self {
        let (send, requests) = std::sync::mpsc::channel::<Request>();
        let (done, receive) = std::sync::mpsc::channel();
        // A large stack, as the kernel's deep cases need (the window thread's is not used).
        let spawned = std::thread::Builder::new()
            .name("lab-build".into())
            .stack_size(256 << 20)
            .spawn(move || {
                while let Ok(mut req) = requests.recv() {
                    // the newest request waiting
                    while let Ok(newer) = requests.try_recv() {
                        req = newer;
                    }
                    if done.send(build(&req)).is_err() {
                        break;
                    }
                    wake();
                }
            });
        debug_assert!(spawned.is_ok(), "the build thread did not start");
        Self { send, receive }
    }

    /// A runner; builds run between frames.
    #[cfg(target_arch = "wasm32")]
    pub fn new(_wake: impl Fn() + Send + 'static) -> Self {
        Self { queued: None }
    }

    /// Asks for a build.
    pub fn ask(&mut self, req: Request) {
        #[cfg(not(target_arch = "wasm32"))]
        {
            let _ = self.send.send(req);
        }
        #[cfg(target_arch = "wasm32")]
        {
            self.queued = Some(req);
        }
    }

    /// A finished build, if any. In the browser `painted` says the frame showing that a
    /// build is under way has been drawn, so the build may block now.
    pub fn poll(&mut self, painted: bool) -> Option<Built> {
        #[cfg(not(target_arch = "wasm32"))]
        {
            let _ = painted;
            let mut last = None;
            while let Ok(b) = self.receive.try_recv() {
                last = Some(b);
            }
            last
        }
        #[cfg(target_arch = "wasm32")]
        {
            if painted {
                self.queued.take().map(|r| build(&r))
            } else {
                None
            }
        }
    }
}
