// Written for solidcorex. Apache-2.0.
//! Building a case at a point, in two stages so the body shows before the slow part:
//! [`show`] builds the shown shape and meshes it (milliseconds); [`check`] runs the lab's
//! report of the mode, whose Full check takes most of the time (PF5719 timings: about 5 s of
//! 5.3 s for `sphere_box_fillet` natively). Natively both run on a worker thread, the newest
//! request first and a stale report skipped; in the browser they run between frames, the
//! body drawn before the check starts (a Web Worker is a later slice).

use scx_lab::case::Node;
use scx_lab::run::{ModeReport, blend_targets, run_mode_body, shown_body};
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

/// The second stage: the lab's report of `case` under `mode` (its Full check, volume and
/// expectations); the body it builds again is not used (`perf:` the shown shape's build is
/// milliseconds beside the check).
pub fn check(case: &Case, mode: Mode) -> ModeReport {
    run_mode_body(case, mode).0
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

/// Runs builds off the window's thread where it can.
pub struct Runner {
    #[cfg(not(target_arch = "wasm32"))]
    send: std::sync::mpsc::Sender<(Request, bool)>,
    #[cfg(not(target_arch = "wasm32"))]
    receive: std::sync::mpsc::Receiver<Done>,
    #[cfg(target_arch = "wasm32")]
    queued: Option<(Request, bool)>,
    #[cfg(target_arch = "wasm32")]
    checking: Option<(u64, Case, Mode)>,
}

impl Runner {
    /// A runner; `wake` asks the window to redraw when a stage is done.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn new(wake: impl Fn() + Send + 'static) -> Self {
        use std::sync::mpsc::{Receiver, channel};
        let (send, requests) = channel::<(Request, bool)>();
        let (done, receive) = channel();
        let newest = |requests: &Receiver<(Request, bool)>, mut req| {
            while let Ok(newer) = requests.try_recv() {
                req = newer;
            }
            req
        };
        // A large stack, as the kernel's deep cases need (the window thread's is not used).
        let spawned = std::thread::Builder::new()
            .name("lab-build".into())
            .stack_size(256 << 20)
            .spawn(move || {
                let mut next = None;
                loop {
                    let (req, full) = match next.take() {
                        Some(r) => r,
                        None => match requests.recv() {
                            Ok(r) => newest(&requests, r),
                            Err(_) => break,
                        },
                    };
                    let shown = show(&req);
                    let case = shown.case.clone().ok();
                    if done.send(Done::Shown(Box::new(shown))).is_err() {
                        break;
                    }
                    wake();
                    // a newer request makes this one's report stale: skip it
                    if let Ok(r) = requests.try_recv() {
                        next = Some(newest(&requests, r));
                        continue;
                    }
                    if let (true, Some(c)) = (full, case) {
                        let report = Box::new(check(&c, req.mode));
                        if done
                            .send(Done::Checked {
                                seq: req.seq,
                                report,
                            })
                            .is_err()
                        {
                            break;
                        }
                        wake();
                    }
                }
            });
        debug_assert!(spawned.is_ok(), "the build thread did not start");
        Self { send, receive }
    }

    /// A runner; stages run between frames.
    #[cfg(target_arch = "wasm32")]
    pub fn new(_wake: impl Fn() + Send + 'static) -> Self {
        Self {
            queued: None,
            checking: None,
        }
    }

    /// Asks for a build; `full` asks for the report (the Full check) too.
    pub fn ask(&mut self, req: Request, full: bool) {
        #[cfg(not(target_arch = "wasm32"))]
        {
            let _ = self.send.send((req, full));
        }
        #[cfg(target_arch = "wasm32")]
        {
            self.checking = None;
            self.queued = Some((req, full));
        }
    }

    /// Whether a stage is waiting to run between frames (the browser).
    pub fn waiting(&self) -> bool {
        #[cfg(not(target_arch = "wasm32"))]
        {
            false
        }
        #[cfg(target_arch = "wasm32")]
        {
            self.queued.is_some() || self.checking.is_some()
        }
    }

    /// The stages finished since the last poll. In the browser `painted` says the frame
    /// showing the last change has been drawn, so one stage may block now.
    pub fn poll(&mut self, painted: bool) -> Vec<Done> {
        #[cfg(not(target_arch = "wasm32"))]
        {
            let _ = painted;
            self.receive.try_iter().collect()
        }
        #[cfg(target_arch = "wasm32")]
        {
            if !painted {
                return Vec::new();
            }
            if let Some((req, full)) = self.queued.take() {
                let shown = show(&req);
                if full && let Ok(c) = &shown.case {
                    self.checking = Some((req.seq, c.clone(), req.mode));
                }
                return vec![Done::Shown(Box::new(shown))];
            }
            if let Some((seq, case, mode)) = self.checking.take() {
                let report = Box::new(check(&case, mode));
                return vec![Done::Checked { seq, report }];
            }
            Vec::new()
        }
    }
}
