// Written for solidcorex. Apache-2.0.
//! Building a case at a point: the lab's report of the chosen mode and the shown body made
//! ready to draw. Natively it runs on a worker thread, the newest request first; in the
//! browser it runs between frames (a Web Worker is a later slice).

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
    /// The shown body ready to draw, or why there is none.
    pub scene: Result<Scene, String>,
}

/// Builds `req` (the kernel's work, then the display mesh).
pub fn build(req: &Request) -> Built {
    let case = load(req.source, &req.point).map_err(|e| match (e.line, e.column) {
        (Some(l), Some(c)) => format!("{} (line {l}, column {c})", e.message),
        _ => e.message,
    });
    let (report, scene) = match &case {
        Ok(c) => {
            let report = run_mode(c, req.mode);
            // perf: the shown body is built a second time (run_mode keeps it private); one
            // build returning both is asked of scx-lab.
            let scene = shown_body(c, req.mode)
                .map_err(|n| format!("not made: node {} {} ({})", n.node, n.name, n.kind))
                .and_then(|b| Scene::of(&b));
            (Some(report), scene)
        }
        Err(e) => (None, Err(e.clone())),
    };
    Built {
        seq: req.seq,
        case,
        report,
        scene,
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
