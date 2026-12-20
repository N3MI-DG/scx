// Written for solidcorex. Apache-2.0.
//! The solidcore side (PF5719, Brett: the pin's result beside scx's): the case at the same
//! point and mode built on the pinned solidcore by scx-lab-pin (PF5730), read from its JSON
//! line.
//!
//! With the `pin` feature (on by default; PF5889, Brett 12-19) the viewer links scx-lab-pin's
//! library and computes the comparison itself, with no server: in the browser in a Web Worker
//! of its own (the `lab-worker` program, [`crate::wire::pin_text`]), natively on a thread
//! ([`local_line`]). Built without it (`--no-default-features`, a faster build) the browser
//! page asks the site's server (`./api/v1/pin?case=..`), which runs scx-lab-pin on the host, and
//! the native viewer ([`Source`]) asks such a server too (its versioned API,
//! [`crate::server`]: the one connected to, else the default) through the system's `curl`.
//! Natively `SCX_LAB_PIN` names a scx-lab-pin program to run instead (a private build beside a
//! pin checkout). Every route gives the same line: the comparison's JSON with both bodies'
//! records (`--bodies`); the pin's body is drawn from its record, and the two sides' numbers
//! are set out in [`rows`], a row marked where they differ.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use scx_brep::EdgeId;
use scx_lab::json::Json;
use scx_lab::{Mode, Point, Value};

use crate::scene::Scene;

/// One side's numbers as the comparison gives them.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Numbers {
    /// The outcome's name and rank (scx: clean .. not made; pin: valid, invalid, its error).
    pub outcome: (String, u8),
    /// Why the shown shape was not made: node, kind and error name.
    pub not_made: Option<String>,
    /// Whether the shown body passed its own kernel's check (`None` where not made).
    pub valid: Option<bool>,
    /// The check's failures (scx: findings; pin: failed tests), as text.
    pub failures: Vec<String>,
    /// Volume, where measured.
    pub volume: Option<f64>,
    /// Boundary area, where measured.
    pub area: Option<f64>,
    /// An error the measures or the check gave instead of a number.
    pub errors: Vec<String>,
    /// Faces, edges and vertices.
    pub counts: Option<[usize; 3]>,
    /// Faces by surface kind.
    pub surfaces: BTreeMap<String, usize>,
    /// What the NURBS switch converted (PF5895), in words ([`nurbs_text`]); `None` with the
    /// switch off.
    pub nurbs: Option<String>,
}

/// A side's NURBS conversion (`nurbs` in its JSON, [`scx_lab::nurbs`]) in words: `exact`, or
/// how many faces were not converted exactly and why, the curves left, any error.
#[must_use]
pub fn nurbs_text(j: Option<&Json>) -> Option<String> {
    let j = j.filter(|j| !matches!(j, Json::Null))?;
    if let Some(e) = text(j.get("error")) {
        return Some(format!("not converted: {e}"));
    }
    let inputs = j.get("inputs").map_or(&[][..], Json::items);
    let mut inexact: Vec<String> = Vec::new();
    let mut curves = 0;
    for i in inputs {
        curves += i.get("curves_left").and_then(Json::count).unwrap_or(0);
        for f in i.get("inexact").map_or(&[][..], Json::items) {
            inexact.push(format!(
                "node {} face {}: {}",
                i.get("node").and_then(Json::count).unwrap_or(0),
                text(f.get("face")).unwrap_or_default(),
                text(f.get("why")).unwrap_or_default()
            ));
        }
    }
    let faces = if inexact.is_empty() {
        "every face exact".to_string()
    } else {
        format!("{} faces not exact ({})", inexact.len(), inexact.join("; "))
    };
    Some(format!("{faces}; {curves} curves not NURBS"))
}

/// The comparison at one point: both sides' numbers, how they stand, the edges that differ,
/// and the pin's body ready to draw.
#[derive(Debug, Clone)]
pub struct Side {
    /// scx's numbers (scx-lab's report at the scope the comparison checked it at, [`Side::check`]).
    pub scx: Numbers,
    /// The scope the comparison checked scx's side at (its `valid.check`: `full` or
    /// `feature`), `None` for a reply that names none (a program from before scopes were
    /// named: unknown, never taken for either).
    pub check: Option<String>,
    /// The pin's numbers (its native body's).
    pub pin: Numbers,
    /// The pin's body as read into scx, where its counts differ from the native ones (a
    /// closed curve the pin keeps whole is split when opened): faces, edges, vertices.
    pub pin_opened: Option<[usize; 3]>,
    /// How the two stand (scx-lab-pin's `Standing` name: `agree`, `kinds_differ`, ...).
    pub standing: String,
    /// The bodies' comparison verdict (holds, fails, inconclusive), or why there is none.
    pub verdict: Option<String>,
    /// How the edges pair: proved, unpaired, unresolved.
    pub edges: Option<String>,
    /// |scx volume - pin volume|.
    pub volume_gap: Option<f64>,
    /// scx's edges the comparison proved have no partner on the pin's body (moved).
    pub scx_edges: Vec<String>,
    /// scx's edges the comparison could neither pair nor prove apart (unresolved): kept
    /// apart from the proved ones, drawn in [`crate::scene::UNRESOLVED`]'s colour.
    pub scx_unresolved: Vec<String>,
    /// The pin's edges with no scx partner (extra).
    pub pin_edges: Vec<String>,
    /// The pin's body read into scx, drawn by scx's mesher (the solidcore view's
    /// [`PinSource::ScxMesher`](crate::source::PinSource::ScxMesher); its differing edges
    /// marked), or why there is none.
    pub scene: Result<Scene, String>,
    /// The comparison's own timings, for one computed here: scx-lab-pin's `timing` object
    /// (row PF5877, the program's `--timing` line), timed by this viewer's clock: seconds per
    /// stage, by key, in key order.
    pub timing: Vec<(String, f64)>,
    /// The seconds the whole comparison took where it ran, measured here ([`crate::clock`]):
    /// set by the runner for one computed in-process, `None` for a server's or a program's.
    pub took: Option<f64>,
    /// The rest of the solidcore view (PF5920, PF5921): the pin's own mesh, each source's
    /// provenance, the pin's faces and scx's check of its body beside the pin's.
    pub view: crate::source::PinView,
    /// The pin's body and mesh came apart, before this comparison (`pin_body: "apart"`, a
    /// [`PinBody`] line first): [`Pairing::take`] draws [`Side::scene`] and the view's mesh
    /// from that body, until then they say it is awaited.
    pub body_apart: bool,
}

/// The pin's side alone, read from the line that comes before the comparison
/// (scx-lab-pin's `pin_body_json`, `--body-first`; lab-pin-early-1, Brett 12-20): enough to
/// draw the solidcore view and say the pin's outcome while scx's side and the comparison are
/// still running.
#[derive(Debug, Clone)]
pub struct PinBody {
    /// The pin's numbers (its native body's).
    pub pin: Numbers,
    /// The pin's body read into scx, drawn by scx's mesher, nothing marked, or why there is
    /// none.
    pub scene: Result<Scene, String>,
    /// The pin's own mesh and faces (no check of scx's beside, no marks yet).
    pub view: crate::source::PinView,
}

/// What came from the solidcore side for an ask: the pin's body first, where the route sends it
/// apart, then the comparison or why there is none.
#[derive(Debug, Clone)]
pub enum Got {
    /// The pin's side alone, ahead of the comparison.
    Body(Box<PinBody>),
    /// The comparison, or why there is none: the ask's last word.
    Compared(Result<Box<Side>, String>),
}

/// Why a comparison whose pin body came apart has none to draw: the body line never came.
const BODY_MISSING: &str = "the pin's body did not come before its comparison";

/// The scene of the pin's body in a comparison's JSON (`bodies.pin`), the edges in `differ`
/// marked, or why there is none.
fn pin_scene_of(j: &Json, differ: &[String]) -> Result<Scene, String> {
    let pin = j.get("pin");
    match j.get("bodies").and_then(|b| b.get("pin")) {
        Some(Json::Str(record)) => scene_of(record, differ),
        _ => Err(text(pin.and_then(|p| p.get("read")))
            .filter(|r| r != "opened")
            .map_or_else(
                || "the pin made no body".to_string(),
                |r| format!("the pin's body did not read into scx: {r}"),
            )),
    }
}

/// The pin's side from its own line (`{"stage": "pin_body", ..}`).
///
/// # Errors
///
/// Where the line is not JSON or not a pin body line.
pub fn body_of(line: &str) -> Result<PinBody, String> {
    let j = Json::parse(line.trim()).map_err(|at| format!("not JSON at byte {at}"))?;
    body_from(&j)
}

fn body_from(j: &Json) -> Result<PinBody, String> {
    if text(j.get("stage")).as_deref() != Some("pin_body") {
        return Err("not the pin's body line".to_string());
    }
    let pin = j.get("pin").ok_or("no pin side")?;
    let valid = pin.get("valid").and_then(Json::boolean);
    Ok(PinBody {
        pin: pin_numbers(pin, valid),
        scene: pin_scene_of(j, &[]),
        view: crate::source::PinView::of(j, &[]),
    })
}

/// A line from the solidcore side: the pin's body line ([`body_of`]) or the comparison's
/// ([`side_of`]), read once.
///
/// # Errors
///
/// Where the line is neither.
pub fn got_of(line: &str) -> Result<Got, String> {
    let j = Json::parse(line.trim()).map_err(|at| format!("not JSON at byte {at}"))?;
    if j.get("stage").is_some() {
        body_from(&j).map(|b| Got::Body(Box::new(b)))
    } else {
        Ok(Got::Compared(side_from(&j).map(Box::new)))
    }
}

fn text(j: Option<&Json>) -> Option<String> {
    j.and_then(Json::text).map(str::to_string)
}

fn num(j: Option<&Json>) -> Option<f64> {
    j.and_then(Json::num)
}

fn counts(j: &Json) -> Option<[usize; 3]> {
    Some([
        j.get("faces")?.count()?,
        j.get("edges")?.count()?,
        j.get("vertices")?.count()?,
    ])
}

fn surfaces(j: Option<&Json>) -> BTreeMap<String, usize> {
    match j {
        Some(Json::Obj(m)) => m
            .iter()
            .filter_map(|(k, v)| Some((k.clone(), v.count()?)))
            .collect(),
        _ => BTreeMap::new(),
    }
}

fn not_made(j: Option<&Json>) -> Option<String> {
    let n = j.filter(|n| **n != Json::Null)?;
    Some(format!(
        "node {} {} ({})",
        n.get("node").and_then(Json::count).unwrap_or(0),
        text(n.get("name")).unwrap_or_default(),
        text(n.get("kind")).unwrap_or_default()
    ))
}

fn rank(j: &Json) -> u8 {
    j.get("rank")
        .and_then(Json::count)
        .and_then(|r| u8::try_from(r).ok())
        .unwrap_or(0)
}

fn scx_numbers(j: &Json, valid: Option<bool>) -> Numbers {
    Numbers {
        outcome: (text(j.get("outcome")).unwrap_or_default(), rank(j)),
        not_made: not_made(j.get("not_made")),
        valid,
        failures: j
            .get("findings")
            .map_or(&[][..], Json::items)
            .iter()
            .filter_map(Json::text)
            .map(str::to_string)
            .collect(),
        volume: num(j.get("volume")),
        area: num(j.get("area")),
        errors: Vec::new(),
        counts: counts(j),
        surfaces: surfaces(j.get("surfaces")),
        nurbs: nurbs_text(j.get("nurbs")),
    }
}

fn pin_numbers(j: &Json, valid: Option<bool>) -> Numbers {
    let mut errors = Vec::new();
    for (k, what) in [
        ("check_error", "check"),
        ("volume_error", "volume"),
        ("area_error", "area"),
    ] {
        if let Some(e) = text(j.get(k)) {
            errors.push(format!("{what}: {e}"));
        }
    }
    Numbers {
        outcome: (text(j.get("outcome")).unwrap_or_default(), rank(j)),
        not_made: not_made(j.get("not_made")),
        valid,
        failures: j
            .get("failed_tests")
            .map_or(&[][..], Json::items)
            .iter()
            .filter_map(Json::count)
            .map(|t| format!("test #{t}"))
            .collect(),
        volume: num(j.get("volume")),
        area: num(j.get("area")),
        errors,
        counts: counts(j),
        surfaces: surfaces(j.get("surfaces")),
        nurbs: nurbs_text(j.get("nurbs")),
    }
}

/// The edge ids (`e12`) a diff list names, `key` the side's (`edge` or `nearest`).
fn edge_ids(diff: Option<&Json>, list: &str, key: &str) -> Vec<String> {
    diff.and_then(|d| d.get(list))
        .map_or(&[][..], Json::items)
        .iter()
        .filter_map(|e| e.get(key)?.count())
        .filter_map(|n| u32::try_from(n).ok())
        .map(|n| EdgeId::from_raw(n).to_string())
        .collect()
}

/// Reads the comparison's JSON line: both sides' numbers, how they stand and the pin's body
/// (from `bodies.pin`, scx-record's text record of the pin's body read into scx).
///
/// # Errors
///
/// Where the line is not the comparison's JSON.
pub fn side_of(line: &str) -> Result<Side, String> {
    let j = Json::parse(line.trim()).map_err(|at| format!("not JSON at byte {at}"))?;
    side_from(&j)
}

fn side_from(j: &Json) -> Result<Side, String> {
    let scx = j.get("scx").ok_or("no scx side")?;
    let pin = j.get("pin").ok_or("no pin side")?;
    let valid = j.get("valid");
    let valid_of = |k: &str| valid.and_then(|v| v.get(k)).and_then(Json::boolean);
    let diff = j.get("diff").filter(|d| **d != Json::Null);
    let verdict = diff.map(|d| {
        text(d.get("verdict"))
            .or_else(|| text(d.get("error")).map(|e| format!("error: {e}")))
            .unwrap_or_default()
    });
    let scx_edges = edge_ids(diff, "moved", "edge");
    let scx_unresolved = edge_ids(diff, "unresolved", "edge");
    let pin_edges = edge_ids(diff, "extra", "edge");
    let pin_n = pin_numbers(pin, valid_of("pin"));
    let pin_opened = pin
        .get("opened")
        .and_then(counts)
        .filter(|o| Some(*o) != pin_n.counts);
    let body_apart = text(j.get("pin_body")).as_deref() == Some("apart");
    let scene = if body_apart {
        Err(BODY_MISSING.to_string())
    } else {
        pin_scene_of(j, &pin_edges)
    };
    Ok(Side {
        scx: scx_numbers(scx, valid_of("scx")),
        check: text(valid.and_then(|v| v.get("check"))),
        pin: pin_n,
        pin_opened,
        standing: text(j.get("pin_vs_scx")).unwrap_or_default(),
        verdict,
        edges: text(j.get("edges")),
        volume_gap: num(j.get("volume_gap")),
        scx_edges,
        scx_unresolved,
        view: crate::source::PinView::of(j, &pin_edges),
        pin_edges,
        scene,
        timing: Vec::new(),
        took: None,
        body_apart,
    })
}

/// The seconds per stage of a comparison's timing line (`{"timing": {..}}`, row PF5877), its
/// numbers in key order; nothing where the line is not one.
#[must_use]
pub fn timing_of(line: &str) -> Vec<(String, f64)> {
    let j = Json::parse(line.trim()).ok();
    match j.as_ref().and_then(|j| j.get("timing")) {
        Some(Json::Obj(m)) => m
            .iter()
            .filter_map(|(k, v)| v.num().map(|x| (k.clone(), x)))
            .collect(),
        _ => Vec::new(),
    }
}

/// The comparison of the case `source` at `point` under `mode`, computed here (the `pin`
/// feature: scx-lab-pin's library, which links the pin): the same JSON line
/// `scx-lab-pin run CASE <`[`arguments`]`>` prints, scx's side checked at Feature with both
/// bodies' records, and its timing line (`--timing`'s, without the program's total), each
/// part timed by [`crate::clock`]. The pin's own mesh is always computed (the solidcore view's
/// Full source, PF5920); `scx_check` also asks scx's check of the pin's body (a worker over the
/// wire does not carry it: `false`). Built without the feature it says so.
///
/// # Errors
///
/// The script's refusal at that point (as the program's exit 2), or no `pin` feature.
pub fn local(
    source: &str,
    point: &Point,
    mode: Mode,
    scx_check: bool,
) -> Result<(String, String), String> {
    local_with(source, point, mode, scx_check, None)
}

/// [`local`], the pin's side handed to `body` first as its own line (scx-lab-pin's
/// `pin_body_json`, as `run --body-first` prints it) as soon as the pin has built, before scx's
/// side and the comparison (lab-pin-early-1); the comparison's line then leaves the pin's
/// record and mesh out (`pin_body: "apart"`). Nothing is handed on where the script refuses.
///
/// # Errors
///
/// As [`local`].
pub fn local_streamed(
    source: &str,
    point: &Point,
    mode: Mode,
    scx_check: bool,
    body: &mut dyn FnMut(String),
) -> Result<(String, String), String> {
    local_with(source, point, mode, scx_check, Some(body))
}

fn local_with(
    source: &str,
    point: &Point,
    mode: Mode,
    scx_check: bool,
    mut body: Option<&mut dyn FnMut(String)>,
) -> Result<(String, String), String> {
    #[cfg(feature = "pin")]
    {
        let clock = crate::clock::now;
        let asks = scx_lab_pin::view::Asks {
            pin_mesh: true,
            scx_check,
        };
        let apart = body.is_some();
        let mut first = |pin: &scx_lab_pin::side::PinRun| {
            if let Some(b) = body.as_mut() {
                b(scx_lab_pin::pin_body_json(pin, asks).line());
            }
        };
        scx_lab_pin::compare_point_streamed(
            source,
            point,
            mode,
            scx_lab::run::Scope::Feature,
            asks,
            &clock,
            &mut first,
        )
        .map(|s| {
            let timing = Json::obj().with("timing", s.timing_json()).line();
            let line = if apart {
                s.json_after_pin_body()
            } else {
                s.json(true)
            };
            (line.line(), timing)
        })
        .map_err(|e| e.to_string())
    }
    #[cfg(not(feature = "pin"))]
    {
        let _ = (source, point, mode, scx_check, body.take());
        Err("this viewer was built without the pin feature".to_string())
    }
}

/// [`local`]'s comparison line alone: the line `scx-lab-pin run CASE <`[`arguments`]`>`
/// prints.
///
/// # Errors
///
/// As [`local`].
pub fn local_line(
    source: &str,
    point: &Point,
    mode: Mode,
    scx_check: bool,
) -> Result<String, String> {
    local(source, point, mode, scx_check).map(|(line, _)| line)
}

impl Side {
    /// Takes the pin's body and mesh from `body`, the line that came before this comparison
    /// ([`Side::body_apart`]), marking the edges the comparison found apart as a comparison
    /// carrying them marks them.
    fn adopt(&mut self, body: Option<&PinBody>) {
        let Some(b) = body else {
            self.scene = Err(BODY_MISSING.to_string());
            return;
        };
        let marked = |s: &Result<Scene, String>| {
            s.clone().map(|mut s| {
                mark(&mut s, &self.pin_edges, &[]);
                s
            })
        };
        self.scene = marked(&b.scene);
        self.view.full = marked(&b.view.full);
        self.view.edge_faces.clone_from(&b.view.edge_faces);
    }

    /// The scope scx's side was checked at, as the labels name it (row PF5778).
    #[must_use]
    pub fn scope(&self) -> &'static str {
        match self.check.as_deref() {
            Some("full") => "Full check",
            Some("feature") => "Feature check",
            _ => "check scope unknown",
        }
    }
}

/// The pin's body from its record, the edges named in `differ` marked.
fn scene_of(record: &str, differ: &[String]) -> Result<Scene, String> {
    let doc = scx_brep::Document::default();
    let body = scx_record::read_text(record, &doc, scx_record::Limits::default())
        .map_err(|e| format!("the pin's record did not read: {e:?}"))?;
    let mut s = Scene::of(&body)?;
    mark(&mut s, differ, &[]);
    Ok(s)
}

/// Marks the scene's edges named in `apart` as proved to have no partner on the other side's
/// body and those in `unresolved` as neither paired nor proved apart; every other mark is
/// cleared (no lists: no marks).
pub fn mark(s: &mut Scene, apart: &[String], unresolved: &[String]) {
    for e in &mut s.edges {
        e.differs = apart.contains(&e.id);
        e.unresolved = !e.differs && unresolved.contains(&e.id);
    }
}

/// The solidcore side's state in the viewer: which ask is awaited and the answer, kept apart
/// from the drawing so that the comparison is only ever shown with the body it was asked for
/// (t2 1218zzFP): the table and the marks on both views appear together, once both scx's body
/// and the comparison of the newest request are in. The pin's own body, where its route sends
/// it first ([`Got::Body`]), is drawn as soon as it is in (lab-pin-early-1), unmarked until the
/// comparison comes: only ever the newest request's.
#[derive(Debug, Default)]
pub struct Pairing {
    /// The last ask's number (each ask, and each hiding, takes a new one).
    asks: u64,
    /// The ask awaited and the request it was asked for.
    waiting: Option<(u64, u64)>,
    /// The pin's body of the newest ask, with its request's number, where it came first.
    body: Option<(u64, Box<PinBody>)>,
    /// The newest answer, with its request's number.
    answer: Option<(u64, Result<Box<Side>, String>)>,
}

/// Whether `pairing`'s answer in hand (a body or why there is none) is request `seq`'s.
#[must_use]
pub fn answered(pairing: &Pairing, seq: u64) -> bool {
    pairing.error(seq).is_some() || pairing.side(seq, Some(seq)).is_some()
}

impl Pairing {
    /// Asks for the comparison of request `seq`: the ask's number, for the runner. An answer
    /// for another request is dropped.
    pub fn ask(&mut self, seq: u64) -> u64 {
        self.asks += 1;
        self.waiting = Some((self.asks, seq));
        self.body = None;
        self.answer = None;
        self.asks
    }

    /// The side is hidden: nothing awaited or kept, and any reply still coming is ignored
    /// (showing it again asks anew).
    pub fn hide(&mut self) {
        self.asks += 1;
        self.waiting = None;
        self.body = None;
        self.answer = None;
    }

    /// Whether an answer is awaited.
    pub fn waiting(&self) -> bool {
        self.waiting.is_some()
    }

    /// Takes the runner's answer to ask `ask`: kept if it is the ask awaited (an earlier
    /// ask's, a superseded one's or one from before hiding are dropped). Whether it was kept.
    /// A comparison whose pin body came apart takes its body and mesh from the one in hand.
    pub fn take(&mut self, ask: u64, side: Result<Box<Side>, String>) -> bool {
        match self.waiting {
            Some((a, seq)) if a == ask => {
                self.waiting = None;
                let side = side.map(|mut s| {
                    if s.body_apart {
                        s.adopt(self.body(seq));
                    }
                    s
                });
                self.answer = Some((seq, side));
                true
            }
            _ => false,
        }
    }

    /// Takes the pin's body for ask `ask`, ahead of its comparison: kept if it is the ask
    /// awaited, as [`Pairing::take`] keeps an answer (the comparison is still awaited).
    /// Whether it was kept.
    pub fn take_body(&mut self, ask: u64, body: Box<PinBody>) -> bool {
        match self.waiting {
            Some((a, seq)) if a == ask => {
                self.body = Some((seq, body));
                true
            }
            _ => false,
        }
    }

    /// Takes whatever came for ask `ask` ([`Pairing::take_body`], [`Pairing::take`]).
    pub fn take_got(&mut self, ask: u64, got: Got) -> bool {
        match got {
            Got::Body(b) => self.take_body(ask, b),
            Got::Compared(side) => self.take(ask, side),
        }
    }

    /// The pin's body of request `seq`, once in (drawn before its comparison comes).
    pub fn body(&self, seq: u64) -> Option<&PinBody> {
        match &self.body {
            Some((s, b)) if *s == seq => Some(b),
            _ => None,
        }
    }

    /// What the solidcore view draws for request `seq` (scx's body on screen `shown`'s): the
    /// comparison's body, its edges marked, once [`Pairing::side`] shows it; else the pin's body
    /// alone as soon as it is in; else nothing. The scene read into scx, and the view (the pin's
    /// own mesh).
    pub fn drawn(
        &self,
        seq: u64,
        shown: Option<u64>,
    ) -> Option<(&Result<Scene, String>, &crate::source::PinView)> {
        self.side(seq, shown)
            .map(|s| (&s.scene, &s.view))
            .or_else(|| self.body(seq).map(|b| (&b.scene, &b.view)))
    }

    /// The comparison to show with request `seq`, whose body on screen is `shown`'s (none
    /// until both are `seq`'s).
    pub fn side(&self, seq: u64, shown: Option<u64>) -> Option<&Side> {
        match &self.answer {
            Some((s, Ok(side))) if *s == seq && shown == Some(seq) => Some(side),
            _ => None,
        }
    }

    /// Why request `seq` has no comparison, once its answer is in.
    pub fn error(&self, seq: u64) -> Option<&str> {
        match &self.answer {
            Some((s, Err(e))) if *s == seq => Some(e),
            _ => None,
        }
    }
}

/// One row of the side-by-side table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    /// What the row shows.
    pub what: &'static str,
    /// scx's value.
    pub scx: String,
    /// The pin's value.
    pub pin: String,
    /// Whether the two differ (volumes and areas beyond [`CLOSE`] of the larger).
    pub differs: bool,
}

/// How far apart, relative to the larger, two volumes or areas may be and still show as the
/// same in the table: a display threshold (the integration's own accuracy is 1e-10), not a
/// verdict; the comparison's verdict and standing are shown beside it.
pub const CLOSE: f64 = 1e-7;

fn measure(x: Option<f64>, digits: usize) -> String {
    x.map_or_else(|| "-".to_string(), |v| format!("{v:.digits$}"))
}

/// Two measures as text: six decimals, more where they differ but would read the same, and
/// in scientific notation where even 17 decimals read the same (tiny values).
fn measures(x: Option<f64>, y: Option<f64>, differs: bool) -> (String, String) {
    for digits in 6..=17 {
        let (a, b) = (measure(x, digits), measure(y, digits));
        if !differs || a != b {
            return (a, b);
        }
    }
    let sci = |v: Option<f64>, d: usize| v.map_or_else(|| "-".to_string(), |v| format!("{v:.d$e}"));
    let mut out = (sci(x, 6), sci(y, 6));
    for digits in 6..=17 {
        out = (sci(x, digits), sci(y, digits));
        if out.0 != out.1 {
            break;
        }
    }
    out
}

fn kinds(m: &BTreeMap<String, usize>) -> String {
    if m.is_empty() {
        return "-".to_string();
    }
    m.iter()
        .map(|(k, n)| format!("{k} {n}"))
        .collect::<Vec<_>>()
        .join(", ")
}

/// The side-by-side table: outcome, validity, volume, area, counts, surface kinds and the
/// errors, each row marked where the sides differ.
#[must_use]
pub fn rows(s: &Side) -> Vec<Row> {
    let (a, b) = (&s.scx, &s.pin);
    let made = |n: &Numbers| n.not_made.clone().unwrap_or_else(|| "made".to_string());
    let valid = |n: &Numbers| match n.valid {
        Some(true) => "valid".to_string(),
        Some(false) if n.failures.is_empty() => "invalid".to_string(),
        Some(false) => format!("invalid: {}", n.failures.join(", ")),
        None => "-".to_string(),
    };
    let apart = |x: Option<f64>, y: Option<f64>| match (x, y) {
        (Some(x), Some(y)) => (x - y).abs() > CLOSE * x.abs().max(y.abs()),
        (None, None) => false,
        _ => true,
    };
    let at = |c: Option<[usize; 3]>, i: usize| c.and_then(|c| c.get(i).copied());
    let count =
        |n: &Numbers, i: usize| at(n.counts, i).map_or_else(|| "-".to_string(), |c| c.to_string());
    let mut out = vec![
        Row {
            what: "made",
            scx: made(a),
            pin: made(b),
            differs: a.not_made.is_some() != b.not_made.is_some(),
        },
        Row {
            what: "check",
            scx: valid(a),
            pin: valid(b),
            differs: a.valid != b.valid,
        },
    ];
    for (what, x, y) in [("volume", a.volume, b.volume), ("area", a.area, b.area)] {
        let differs = apart(x, y);
        let (scx, pin) = measures(x, y, differs);
        out.push(Row {
            what,
            scx,
            pin,
            differs,
        });
    }
    for (i, what) in ["faces", "edges", "vertices"].into_iter().enumerate() {
        let pin = match (at(b.counts, i), at(s.pin_opened, i)) {
            (Some(n), Some(o)) if n != o => format!("{n} (opened {o})"),
            _ => count(b, i),
        };
        out.push(Row {
            what,
            scx: count(a, i),
            pin,
            differs: at(a.counts, i) != at(b.counts, i),
        });
    }
    out.push(Row {
        what: "surfaces",
        scx: kinds(&a.surfaces),
        pin: kinds(&b.surfaces),
        differs: a.surfaces != b.surfaces,
    });
    if a.nurbs.is_some() || b.nurbs.is_some() {
        let words = |n: &Numbers| n.nurbs.clone().unwrap_or_else(|| "-".to_string());
        out.push(Row {
            what: "NURBS inputs",
            scx: words(a),
            pin: words(b),
            differs: a.nurbs != b.nurbs,
        });
        // the switch converts the inputs only: the non-NURBS result faces (PF5997), the
        // operation's own only where every input was converted
        let made = |n: &Numbers| {
            n.nurbs.as_ref().map_or_else(
                || "-".to_string(),
                |_| scx_lab::nurbs::non_nurbs_faces(&n.surfaces).to_string(),
            )
        };
        out.push(Row {
            what: "non-NURBS result faces",
            scx: made(a),
            pin: made(b),
            differs: made(a) != made(b),
        });
    }
    if !a.errors.is_empty() || !b.errors.is_empty() {
        out.push(Row {
            what: "errors",
            scx: a.errors.join("; "),
            pin: b.errors.join("; "),
            differs: true,
        });
    }
    out
}

/// The seconds each of scx's own stages took for the request shown, where they ran (the
/// build and check threads, or the workers): the details panel's first timings.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ScxTimes {
    /// The shown body's build and mesh.
    pub build: Option<f64>,
    /// The Feature check (each edit's).
    pub feature_check: Option<f64>,
    /// The Full check (the button's).
    pub full_check: Option<f64>,
}

/// Seconds as the panel shows them: milliseconds below a second.
#[must_use]
pub fn seconds(t: f64) -> String {
    if t < 1.0 {
        format!("{:.1} ms", t * 1000.0)
    } else {
        format!("{t:.3} s")
    }
}

/// Which kernel a timing column holds (PF5889): the viewer's own scx, and the comparison's
/// two kernels, which run together in one scx-lab-pin (this viewer's process natively, its
/// worker in the browser, or a separate program or server where the viewer has no pin).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kernel {
    /// scx in this viewer: the shown body's build, mesh and checks.
    Viewer,
    /// scx inside the comparison (scx-lab-pin).
    ScxCompared,
    /// The pin (solidcore) inside the comparison (scx-lab-pin).
    Pin,
}

/// The timings table (Brett 12-20): a row per stage, a column per kernel, so the kernels'
/// times for one stage read across; what is not one kernel's stage (the comparison's round
/// trip, its own work) in `other`, below it.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct TimingTable {
    /// The columns with at least one time, in order, each with its heading.
    pub columns: Vec<(Kernel, String)>,
    /// Each stage some kernel timed: its name and one cell per column, `None` where that
    /// kernel has no time for it (drawn as a dash).
    pub rows: Vec<(String, Vec<Option<f64>>)>,
    /// Times that belong to no kernel's stage: the comparison's whole round trip, the pin's
    /// record read into scx, the bodies' comparison, and any stage this viewer does not know.
    pub other: Vec<(String, f64)>,
}

/// The heading of `k`'s column: where it ran, so that times from the browser's wasm and from
/// a native process are not read as like for like. `wasm`: this viewer runs in the browser;
/// `here`: the comparison ran in this viewer (its worker in the browser, its process
/// natively), not in a separate program or on a server (always native there).
#[must_use]
pub fn column_heading(k: Kernel, wasm: bool, here: bool) -> String {
    let at = match (here, wasm) {
        (true, true) => "browser, wasm",
        (true, false) => "native, here",
        (false, _) => "native, separate process",
    };
    match k {
        Kernel::Viewer if wasm => "scx (browser, wasm)".to_string(),
        Kernel::Viewer => "scx (viewer, native)".to_string(),
        Kernel::ScxCompared => format!("scx (comparison, {at})"),
        Kernel::Pin => format!("pin (comparison, {at})"),
    }
}

/// The details panel's timings (PF5889, laid out per kernel 12-20): scx's own stages in this
/// viewer ([`ScxTimes`]) and the comparison's stages as its JSON gives them ([`Side::timing`],
/// row PF5877's keys), each in its kernel's column. scx's check inside the comparison goes on
/// the row of the scope it ran at ([`Side::check`]); the pin's check (its `CheckLevel::All`)
/// on the Full rows: its own body's and the pin's body's (the same body, so the same time),
/// where scx's Full check of the pin's body (asked: `scx_check_of_pin_s`) stands beside it.
/// `wasm`: this viewer runs in the browser (its column says so).
#[must_use]
pub fn timing_table(scx: &ScxTimes, side: Option<&Side>, wasm: bool) -> TimingTable {
    const BUILD: &str = "build (nodes)";
    const BUILD_MESH: &str = "build and display mesh";
    const MEASURE: &str = "measure (volume, area, counts)";
    const MESH: &str = "display mesh";
    const FEATURE: &str = "Feature check";
    const FULL: &str = "Full check, own body";
    const FULL_PIN: &str = "Full check, pin's body";
    const ORDER: [&str; 7] = [BUILD, BUILD_MESH, MEASURE, MESH, FEATURE, FULL, FULL_PIN];
    const KERNELS: [Kernel; 3] = [Kernel::Viewer, Kernel::ScxCompared, Kernel::Pin];
    let mut cells: Vec<(&str, Kernel, f64)> = Vec::new();
    let mut other = Vec::new();
    for (stage, t) in [
        (BUILD_MESH, scx.build),
        (FEATURE, scx.feature_check),
        (FULL, scx.full_check),
    ] {
        if let Some(t) = t {
            cells.push((stage, Kernel::Viewer, t));
        }
    }
    if let Some(s) = side {
        if let Some(t) = s.took {
            other.push(("comparison, whole (here)".to_string(), t));
        }
        for (k, t) in &s.timing {
            let t = *t;
            // the stages run only when asked (scx's check of the pin's body, the pin's mesh)
            // read 0 when not: no time, not a zero one
            if t == 0.0 && matches!(k.as_str(), "scx_check_of_pin_s" | "pin_mesh_s") {
                continue;
            }
            match k.as_str() {
                "scx_build_s" => cells.push((BUILD, Kernel::ScxCompared, t)),
                "scx_measure_s" => cells.push((MEASURE, Kernel::ScxCompared, t)),
                "scx_check_s" => match s.check.as_deref() {
                    Some("feature") => cells.push((FEATURE, Kernel::ScxCompared, t)),
                    Some("full") => cells.push((FULL, Kernel::ScxCompared, t)),
                    _ => other.push(("scx check (scope unknown)".to_string(), t)),
                },
                "scx_check_of_pin_s" => cells.push((FULL_PIN, Kernel::ScxCompared, t)),
                "pin_build_s" => cells.push((BUILD, Kernel::Pin, t)),
                "pin_measure_s" => cells.push((MEASURE, Kernel::Pin, t)),
                "pin_mesh_s" => cells.push((MESH, Kernel::Pin, t)),
                "pin_check_s" => {
                    cells.push((FULL, Kernel::Pin, t));
                    cells.push((FULL_PIN, Kernel::Pin, t));
                }
                "pin_record_s" => other.push(("pin's record read into scx".to_string(), t)),
                "compare_s" => other.push(("bodies compared".to_string(), t)),
                _ => {
                    let what = k.strip_suffix("_s").unwrap_or(k).replace('_', " ");
                    other.push((format!("comparison: {what}"), t));
                }
            }
        }
    }
    let here = side.is_some_and(|s| s.took.is_some());
    let kernels: Vec<Kernel> = KERNELS
        .into_iter()
        .filter(|k| cells.iter().any(|c| c.1 == *k))
        .collect();
    let rows = ORDER
        .into_iter()
        .filter(|stage| cells.iter().any(|c| c.0 == *stage))
        .map(|stage| {
            let row = kernels
                .iter()
                .map(|k| {
                    cells
                        .iter()
                        .find(|c| c.0 == stage && c.1 == *k)
                        .map(|c| c.2)
                })
                .collect();
            (stage.to_string(), row)
        })
        .collect();
    TimingTable {
        columns: kernels
            .into_iter()
            .map(|k| (k, column_heading(k, wasm, here)))
            .collect(),
        rows,
        other,
    }
}

/// The arguments `scx-lab-pin run CASE k=v.. --mode M --check feature --bodies --body-first`
/// takes after the case. The ask comes with each edit, so scx's side is checked at Feature, as
/// the viewer's own per-edit check is (D77): the face pairs, nearly all of Full's cost, stay on
/// the Full button (row PF5778). The pin's body comes first, on a line of its own, drawn while
/// the comparison runs (lab-pin-early-1).
///
/// With `scx_check`, `--scx-check` too: scx's Full check of the pin's body beside the pin's
/// (the solidcore view's toggle, PF5920).
#[must_use]
pub fn arguments(point: &Point, mode: Mode, scx_check: bool) -> Vec<String> {
    let mut a: Vec<String> = point
        .iter()
        .map(|(k, v)| match v {
            Value::Num(x) => format!("{k}={x}"),
            Value::Text(t) => format!("{k}={t}"),
        })
        .collect();
    a.extend([
        "--mode".to_string(),
        mode.name().to_string(),
        "--check".to_string(),
        "feature".to_string(),
        "--bodies".to_string(),
        "--body-first".to_string(),
    ]);
    if scx_check {
        a.push("--scx-check".to_string());
    }
    a
}

/// The mark of a case script the server checks its own copy against: FNV-1a 64 of its bytes,
/// carriage returns left out (a script saved on Windows is the same script), as 16 hex digits.
#[must_use]
pub fn script_mark(source: &str) -> String {
    let mut h: u64 = 0xCBF2_9CE4_8422_2325;
    for b in source.bytes().filter(|b| *b != b'\r') {
        h = (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01B3);
    }
    format!("{h:016x}")
}

/// The server's address, relative to its root, for the case `name` (script `source`) at
/// `point` under `mode`: its versioned comparison route (`api/v1/pin`), the one whose answers
/// are checked at Feature, as [`arguments`] asks (row PF5778; the server's unversioned `pin`,
/// which pages and programs of earlier publishes ask, stays at Full, its answers never shared
/// with this route's). The server answers only for its own copy of the script (412
/// otherwise): a page left open across a publish never gets another script's comparison.
/// The reply names the scope ([`Side::check`]).
#[must_use]
pub fn query(name: &str, source: &str, point: &Point, mode: Mode) -> String {
    let mut q = format!(
        "{}/pin?case={}&mode={}&src={}",
        crate::server::ROOT,
        enc(name),
        mode.name(),
        script_mark(source)
    );
    for (k, v) in point {
        let v = match v {
            Value::Num(x) => x.to_string(),
            Value::Text(t) => t.clone(),
        };
        let _ = write!(q, "&{}={}", enc(k), enc(&v));
    }
    q
}

fn enc(s: &str) -> String {
    let mut out = String::new();
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.' | b'-') {
            out.push(char::from(b));
        } else {
            let _ = write!(out, "%{b:02X}");
        }
    }
    out
}

/// What the solidcore side gave for a request: the pin's body ahead of the comparison, or the
/// comparison (or why there is none), the ask's last word.
#[derive(Debug, Clone)]
pub struct PinDone {
    /// The ask's number ([`Pairing::ask`]'s).
    pub seq: u64,
    /// What came.
    pub got: Got,
}

impl PinDone {
    /// The comparison of ask `seq`, or why there is none.
    #[must_use]
    pub fn compared(seq: u64, side: Result<Box<Side>, String>) -> Self {
        Self {
            seq,
            got: Got::Compared(side),
        }
    }
}

/// Runs the comparison for the newest request off the drawing path. Natively a thread: with
/// the `pin` feature it computes the comparison itself (a newer request waits for the running
/// one, then only the newest runs), else it runs `scx-lab-pin` or asks a server (a newer
/// request kills the running child). In the browser: with the feature, a Web Worker of its own
/// (a newer request ends a running comparison's worker), else a fetch from the site's server.
pub struct PinRunner {
    #[cfg(not(target_arch = "wasm32"))]
    asks: std::sync::mpsc::Sender<Ask>,
    receive: std::sync::Arc<std::sync::Mutex<Vec<PinDone>>>,
    #[cfg(target_arch = "wasm32")]
    wake: std::sync::Arc<dyn Fn() + Send + Sync>,
    /// The comparing worker and the ask it is running (posted or held while it loads).
    #[cfg(all(target_arch = "wasm32", feature = "pin"))]
    worker: std::sync::Mutex<(crate::job::web::Worker, Option<u64>)>,
}

/// A comparison asked natively: the ask's number, the case's name and script, the point, the
/// mode and whether scx's check of the pin's body is asked (PF5920).
#[cfg(not(target_arch = "wasm32"))]
type Ask = (u64, String, std::sync::Arc<str>, Point, Mode, bool);

/// Where the native viewer gets the solidcore side.
#[cfg(not(target_arch = "wasm32"))]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Source {
    /// Computed here, in this program ([`local_line`]; the `pin` feature): no server.
    #[cfg(feature = "pin")]
    Here,
    /// A lab server's root (`https://host:port`), asked `GET api/v1/pin?..` ([`query`]) through the
    /// system's `curl` (on Windows 10 and 11, `curl.exe` comes with the system).
    Server(String),
    /// `scx-lab-pin`, run here on a temporary copy of the case: for a private build beside a
    /// pin checkout, never for one that is handed out.
    Program(std::path::PathBuf),
}

/// The native viewer's solidcore side: `SCX_LAB_PIN` (a program), else with the `pin` feature
/// this program itself, else the lab server ([`crate::server::current`]: the one connected
/// to, else the default); none: no solidcore side.
#[cfg(not(target_arch = "wasm32"))]
pub fn source() -> Option<Source> {
    if let Some(p) = std::env::var_os("SCX_LAB_PIN") {
        return Some(Source::Program(p.into()));
    }
    #[cfg(feature = "pin")]
    {
        Some(Source::Here)
    }
    #[cfg(not(feature = "pin"))]
    {
        crate::server::current().map(Source::Server)
    }
}

/// The comparison computed here ([`local_line`]) as the side to show, `took` the seconds it
/// took where it ran.
#[cfg(feature = "pin")]
fn computed(
    answer: Result<(String, String), String>,
    took: Option<f64>,
) -> Result<Box<Side>, String> {
    answer.and_then(|(line, timing)| {
        let mut s = side_of(&line)?;
        s.timing = timing_of(&timing);
        s.took = took;
        Ok(Box::new(s))
    })
}

/// Whether the solidcore side is computed where this viewer runs rather than by a server:
/// natively with `SCX_LAB_PIN` ([`Source::Program`]) or the in-process pin ([`Source::Here`]),
/// in the browser with the `pin` feature (the comparing worker, row PF5972). Only then is an
/// edited script, a new one or a copy `NAME_2` (row PF5962) compared, as its own script: a
/// server compares its own copies of the published cases only and is never handed an arbitrary
/// script (row PF5766).
#[must_use]
pub fn local_only() -> bool {
    #[cfg(not(target_arch = "wasm32"))]
    {
        match source() {
            Some(Source::Program(_)) => true,
            #[cfg(feature = "pin")]
            Some(Source::Here) => true,
            _ => false,
        }
    }
    #[cfg(target_arch = "wasm32")]
    {
        cfg!(feature = "pin")
    }
}

/// Why an edited script has no solidcore side where it would come from a server.
pub const NOT_FOR_EDITED: &str =
    "not available for edited scripts (the server compares published cases only)";

/// Runs ask `req` where [`source`] says, the pin's body handed to `give` as soon as it is in
/// (in-process and from a program; a server answers with the comparison alone).
#[cfg(not(target_arch = "wasm32"))]
fn run_native(
    asks: &std::sync::mpsc::Receiver<Ask>,
    req: &Ask,
    give: &dyn Fn(PinDone),
) -> Result<(PinDone, Option<Ask>), String> {
    use std::process::Command;
    match source().ok_or("no solidcore side: connect to a lab server")? {
        // in-process work cannot be killed: a newer ask waits for this one (the thread then
        // takes only the newest)
        #[cfg(feature = "pin")]
        Source::Here => {
            let seq = req.0;
            // the pin's body read and meshed here, on this thread, and drawn at once
            let mut first = |line: String| {
                if let Ok(b) = body_of(&line) {
                    give(PinDone {
                        seq,
                        got: Got::Body(Box::new(b)),
                    });
                }
            };
            let (answer, took) =
                crate::clock::timed(|| local_streamed(&req.2, &req.3, req.4, req.5, &mut first));
            let side = computed(answer, Some(took));
            Ok((PinDone::compared(seq, side), None))
        }
        Source::Server(root) => {
            let url = format!("{root}/{}", query(&req.1, &req.2, &req.3, req.4));
            let curl = crate::server::curl(&url, 900, ANSWER_MOST);
            run_child(asks, req.0, curl, Answer::Http, give)
        }
        Source::Program(bin) => {
            let file = std::env::temp_dir().join(format!(
                "scx-lab-view-{}-{}.rhai",
                std::process::id(),
                req.0
            ));
            std::fs::write(&file, &*req.2).map_err(|e| format!("case file: {e}"))?;
            let mut run = Command::new(bin);
            run.arg("run")
                .arg(&file)
                .args(arguments(&req.3, req.4, req.5));
            // the script is removed however the run ends: done, superseded or not started
            let got = run_child(asks, req.0, run, Answer::Program, give);
            let _ = std::fs::remove_file(&file);
            got
        }
    }
}

/// The most of a comparison's answer read (both bodies' records with it).
#[cfg(not(target_arch = "wasm32"))]
const ANSWER_MOST: u64 = 256 << 20;

/// How a child's output answers.
#[cfg(not(target_arch = "wasm32"))]
#[derive(Clone, Copy)]
enum Answer {
    /// scx-lab-pin's: exit 0 or 1 with the line.
    Program,
    /// curl's: the server's answer, then a line with the HTTP status.
    Http,
}

/// The comparison from curl's output: the server's body and, on its last line, the status.
///
/// # Errors
///
/// Where the server refused (the status and its reason) or the body is not the comparison.
pub fn http_answer(out: &str) -> Result<Side, String> {
    side_of(crate::server::http_body(out)?)
}

/// A child's output as [`run_child`] reads it, line by line.
#[cfg(not(target_arch = "wasm32"))]
struct Lines {
    /// The ask's number.
    seq: u64,
    answer: Answer,
    /// A program's comparison (its last line), or why its line did not read.
    compared: Option<Result<Box<Side>, String>>,
    /// A server's answer, whole (read once the child is done).
    text: String,
}

#[cfg(not(target_arch = "wasm32"))]
impl Lines {
    /// Takes the lines read so far: a program's pin body line handed to `give` at once.
    fn take(&mut self, lines: &std::sync::mpsc::Receiver<String>, give: &dyn Fn(PinDone)) {
        while let Ok(line) = lines.try_recv() {
            match self.answer {
                Answer::Http => self.text.push_str(&line),
                Answer::Program if line.trim().is_empty() => {}
                Answer::Program => match got_of(&line) {
                    Ok(Got::Body(b)) => give(PinDone {
                        seq: self.seq,
                        got: Got::Body(b),
                    }),
                    Ok(Got::Compared(side)) => self.compared = Some(side),
                    Err(e) => self.compared = Some(Err(e)),
                },
            }
        }
    }
}

/// Runs `cmd` for ask `seq`; a newer ask kills it (and it is waited for: no child is left
/// behind). Both its output and its errors are read while it runs (either filling its pipe
/// would stall it). A program's output is read line by line: its pin body line
/// (`--body-first`) goes to `give` as it comes, before the program ends. On Windows it gets no
/// console window of its own.
#[cfg(not(target_arch = "wasm32"))]
fn run_child(
    asks: &std::sync::mpsc::Receiver<Ask>,
    seq: u64,
    mut cmd: std::process::Command,
    answer: Answer,
    give: &dyn Fn(PinDone),
) -> Result<(PinDone, Option<Ask>), String> {
    use std::io::{BufRead as _, Read};
    use std::process::Stdio;
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt as _;
        // CREATE_NO_WINDOW
        cmd.creation_flags(0x0800_0000);
    }
    let what = match answer {
        Answer::Program => "scx-lab-pin",
        Answer::Http => "curl",
    };
    let mut child = cmd
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| format!("{what} did not start: {e}"))?;
    // at most ANSWER_MOST of each kept (a longer answer is cut, and refused as no
    // comparison); the rest is read and dropped, so the child never stalls on a full pipe
    let errors = child.stderr.take().map(|mut p| {
        std::thread::spawn(move || {
            let mut kept = Vec::new();
            let _ = (&mut p).take(ANSWER_MOST).read_to_end(&mut kept);
            let _ = std::io::copy(&mut p, &mut std::io::sink());
            String::from_utf8_lossy(&kept).into_owned()
        })
    });
    // the output, line by line as it comes
    let (line_to, lines) = std::sync::mpsc::channel::<String>();
    let output = child.stdout.take().map(|p| {
        std::thread::spawn(move || {
            let mut r = std::io::BufReader::new(p.take(ANSWER_MOST));
            loop {
                let mut line = Vec::new();
                match r.read_until(b'\n', &mut line) {
                    Ok(1..) => {
                        if line_to
                            .send(String::from_utf8_lossy(&line).into_owned())
                            .is_err()
                        {
                            break;
                        }
                    }
                    _ => break,
                }
            }
            let _ = std::io::copy(&mut r.into_inner().into_inner(), &mut std::io::sink());
        })
    });
    let join = |output: Option<std::thread::JoinHandle<()>>,
                errors: Option<std::thread::JoinHandle<String>>| {
        if let Some(o) = output {
            let _ = o.join();
        }
        errors.map_or_else(String::new, |e| e.join().unwrap_or_default())
    };
    // a program's comparison, read as it came; a server's answer, its text whole
    let mut read = Lines {
        seq,
        answer,
        compared: None,
        text: String::new(),
    };
    loop {
        if let Ok(newer) = asks.try_recv() {
            let _ = child.kill();
            let _ = child.wait();
            join(output, errors);
            return Ok((
                PinDone::compared(seq, Err("superseded".to_string())),
                Some(newer),
            ));
        }
        read.take(&lines, give);
        match child.try_wait() {
            Ok(Some(status)) => {
                let why = join(output, errors);
                read.take(&lines, give);
                let side = match (answer, status.code()) {
                    (Answer::Program, Some(0 | 1)) => read
                        .compared
                        .unwrap_or_else(|| Err("scx-lab-pin gave no comparison".to_string())),
                    (Answer::Http, Some(0)) => http_answer(&read.text).map(Box::new),
                    (_, c) => Err(format!("{what} exit {c:?}: {}", why.trim())),
                };
                return Ok((PinDone::compared(seq, side), None));
            }
            Ok(None) => std::thread::sleep(std::time::Duration::from_millis(30)),
            Err(e) => {
                let _ = child.kill();
                let _ = child.wait();
                join(output, errors);
                return Err(format!("{what}: {e}"));
            }
        }
    }
}

impl PinRunner {
    /// A runner; `wake` asks the window to redraw when a comparison is done.
    #[cfg(not(target_arch = "wasm32"))]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        use std::sync::{Arc, Mutex};
        let (asks, rx) = std::sync::mpsc::channel::<Ask>();
        let receive = Arc::new(Mutex::new(Vec::new()));
        let inbox = receive.clone();
        // a large stack, as the build and check threads': with the `pin` feature both kernels
        // build the case on it
        let spawned = std::thread::Builder::new()
            .name("lab-pin".into())
            .stack_size(256 << 20)
            .spawn(move || {
                let mut next = rx.recv().ok();
                while let Some(mut req) = next.take() {
                    while let Ok(newer) = rx.try_recv() {
                        req = newer;
                    }
                    let seq = req.0;
                    let give = |done: PinDone| {
                        if let Ok(mut i) = inbox.lock() {
                            i.push(done);
                        }
                        wake();
                    };
                    let (done, newer) = run_native(&rx, &req, &give)
                        .unwrap_or_else(|e| (PinDone::compared(seq, Err(e)), None));
                    give(done);
                    next = newer.or_else(|| rx.recv().ok());
                }
            });
        debug_assert!(spawned.is_ok(), "the pin thread did not start");
        Self { asks, receive }
    }

    /// A runner; the comparison is computed in its own Web Worker (the `pin` feature), else
    /// fetched from the site's server.
    #[cfg(target_arch = "wasm32")]
    pub fn new(wake: impl Fn() + Send + Sync + 'static) -> Self {
        let wake: std::sync::Arc<dyn Fn() + Send + Sync> = std::sync::Arc::new(wake);
        Self {
            receive: std::sync::Arc::new(std::sync::Mutex::new(Vec::new())),
            #[cfg(feature = "pin")]
            worker: std::sync::Mutex::new((crate::job::web::Worker::new(&wake), None)),
            wake,
        }
    }

    /// Asks for the comparison of the case `name` (script `source`) at `point` under `mode`,
    /// numbered `seq` (the ask's number from [`Pairing::ask`]); with `scx_check`, scx's check
    /// of the pin's body beside the pin's too (a program asked runs it; a server's route has no
    /// such ask, and its answer says scx's check was not asked).
    pub fn ask(
        &self,
        seq: u64,
        name: &str,
        source: &std::sync::Arc<str>,
        point: &Point,
        mode: Mode,
        scx_check: bool,
    ) {
        // the page's worker over the wire does not carry scx's check ask
        #[cfg(target_arch = "wasm32")]
        let _ = scx_check;
        #[cfg(not(target_arch = "wasm32"))]
        {
            let _ = self.asks.send((
                seq,
                name.to_string(),
                source.clone(),
                point.clone(),
                mode,
                scx_check,
            ));
        }
        #[cfg(all(target_arch = "wasm32", feature = "pin"))]
        {
            self.ask_worker(seq, name, source, point, mode);
        }
        #[cfg(all(target_arch = "wasm32", not(feature = "pin")))]
        {
            let _ = scx_check;
            let url = query(name, source, point, mode);
            let inbox = self.receive.clone();
            let wake = self.wake.clone();
            wasm_bindgen_futures::spawn_local(async move {
                let side = fetch(&url).await.and_then(|t| side_of(&t).map(Box::new));
                if let Ok(mut i) = inbox.lock() {
                    i.push(PinDone::compared(seq, side));
                }
                wake();
            });
        }
    }

    /// The comparisons finished since the last poll.
    pub fn poll(&self) -> Vec<PinDone> {
        #[cfg(all(target_arch = "wasm32", feature = "pin"))]
        self.poll_worker();
        self.receive
            .lock()
            .map_or_else(|_| Vec::new(), |mut i| i.drain(..).collect())
    }

    #[cfg(all(target_arch = "wasm32", feature = "pin"))]
    fn give(&self, seq: u64, got: Got) {
        if let Ok(mut i) = self.receive.lock() {
            i.push(PinDone { seq, got });
        }
    }

    /// Posts the comparison of the script `source` to the comparing worker, which runs the script
    /// sent, edited or not (row PF5972; the case's index kept for a bundled name, unused while a
    /// script is sent); a comparison still running is ended with its worker.
    #[cfg(all(target_arch = "wasm32", feature = "pin"))]
    fn ask_worker(
        &self,
        seq: u64,
        name: &str,
        source: &std::sync::Arc<str>,
        point: &Point,
        mode: Mode,
    ) {
        let case = crate::CASES
            .iter()
            .position(|(n, _)| *n == name)
            .unwrap_or(usize::MAX);
        let Ok(mut w) = self.worker.lock() else {
            return;
        };
        let (worker, busy) = &mut *w;
        // a held ask is simply replaced; a posted one cannot be stopped, so its worker ends
        if busy.take().is_some() && worker.outbox.take().is_none() {
            worker.end();
        }
        let ask = crate::wire::Ask {
            seq,
            scope: scx_lab::run::Scope::Feature,
            case,
            mode,
            point: point.clone(),
            source: Some(source.to_string()),
        };
        match worker.send(crate::wire::pin_text(&ask), &self.wake) {
            Ok(()) => *busy = Some(seq),
            Err(why) => {
                worker.end();
                drop(w);
                self.give(seq, Got::Compared(Err(format!("comparison {why}"))));
                (self.wake)();
            }
        }
    }

    /// Takes the comparing worker's answers: a comparison, or why there is none (a worker that
    /// failed itself is ended, and the next ask starts a new one).
    #[cfg(all(target_arch = "wasm32", feature = "pin"))]
    fn poll_worker(&self) {
        let Ok(mut w) = self.worker.lock() else {
            return;
        };
        let (worker, busy) = &mut *w;
        let (got, posted) = worker.take();
        let mut done = Vec::new();
        if let Err(why) = posted {
            worker.end();
            if let Some(seq) = busy.take() {
                done.push((seq, Got::Compared(Err(format!("comparison {why}")))));
            }
        }
        for t in got {
            let (took, t) = crate::wire::untimed(&t);
            if let Some((seq, line)) = crate::wire::pin_body_of(t) {
                // the comparison is still running: the worker stays busy with this ask
                if let Ok(b) = body_of(line) {
                    done.push((seq, Got::Body(Box::new(b))));
                }
            } else if let Some((seq, line, timing)) = crate::wire::compared_of(t) {
                if *busy == Some(seq) {
                    *busy = None;
                }
                let answer = Ok((line.to_string(), timing.to_string()));
                done.push((seq, Got::Compared(computed(answer, took))));
            } else if let Some((seq, why)) = crate::wire::failed_of(t) {
                if seq.is_none() {
                    worker.end();
                }
                if let Some(s) = seq.or(*busy) {
                    if *busy == Some(s) {
                        *busy = None;
                    }
                    done.push((s, Got::Compared(Err(why))));
                }
            }
        }
        drop(w);
        for (seq, got) in done {
            self.give(seq, got);
        }
    }
}

/// The server's answer at `url`, as text.
#[cfg(all(target_arch = "wasm32", not(feature = "pin")))]
async fn fetch(url: &str) -> Result<String, String> {
    use wasm_bindgen::JsCast as _;
    let window = web_sys::window().ok_or("no window")?;
    let r = wasm_bindgen_futures::JsFuture::from(window.fetch_with_str(url))
        .await
        .map_err(|_| "the site's server did not answer".to_string())?;
    let r: web_sys::Response = r.dyn_into().map_err(|_| "not a response".to_string())?;
    let status = r.status();
    let t = wasm_bindgen_futures::JsFuture::from(r.text().map_err(|_| "no text".to_string())?)
        .await
        .map_err(|_| "the answer was not read".to_string())?
        .as_string()
        .unwrap_or_default();
    if status == 200 {
        Ok(t)
    } else {
        Err(format!("the site's server: {status} {t}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_comparison_line_reads_into_both_sides_and_the_rows_mark_what_differs() {
        let line = r#"{"case":"c","diff":{"verdict":"fails","moved":[{"edge":3,"nearest":5}],"extra":[{"edge":9,"nearest":2}],"unresolved":[]},"edges":"unpaired","mode":"sample","params":{},"pin":{"area":10.0,"edges":12,"faces":6,"failed_tests":[],"failures":0,"not_made":null,"opened":{"edges":13,"faces":6,"surfaces":{"plane":6},"vertices":8},"outcome":"valid","rank":4,"read":"opened","surfaces":{"plane":6},"valid":true,"vertices":8,"volume":1.0,"volume_error":null},"pin_vs_scx":"bodies_differ","scx":{"area":10.0000001,"edges":12,"faces":6,"findings":[],"outcome":"clean","rank":4,"surfaces":{"plane":6},"vertices":8,"volume":1.0},"valid":{"pin":true,"scope":"shown","scx":true},"volume_gap":0.0}"#;
        let s = side_of(line).expect("reads");
        assert_eq!(s.standing, "bodies_differ");
        assert_eq!(s.verdict.as_deref(), Some("fails"));
        assert_eq!(s.scx_edges, ["e3"]);
        assert_eq!(s.pin_edges, ["e9"]);
        assert_eq!(s.pin_opened, Some([6, 13, 8]));
        // no bodies asked: the pin's side says why it has no body to draw
        assert!(s.scene.is_err());
        let r = rows(&s);
        let differs: Vec<&str> = r.iter().filter(|r| r.differs).map(|r| r.what).collect();
        // area 1e-8 apart relative: the same at CLOSE; the counts and kinds equal
        assert_eq!(differs, Vec::<&str>::new());
        let edges = r.iter().find(|r| r.what == "edges").expect("an edges row");
        assert_eq!(edges.pin, "12 (opened 13)");
        let faces = r.iter().find(|r| r.what == "faces").expect("a faces row");
        assert_eq!(faces.pin, "6");
    }

    /// Row PF5778: the scope the comparison checked scx's side at is read from the reply and
    /// named on its labels; a reply naming none (an older program's) is unknown, not either.
    #[test]
    fn a_reply_names_the_scope_scx_was_checked_at_and_an_older_one_is_unknown() {
        let line = |valid: &str| {
            format!(
                r#"{{"pin":{{"outcome":"valid","rank":4}},"scx":{{"outcome":"clean","rank":4}},"valid":{valid},"pin_vs_scx":"agree","diff":null}}"#
            )
        };
        let scope = |valid: &str| {
            let s = side_of(&line(valid)).expect("reads");
            (s.check.clone(), s.scope())
        };
        assert_eq!(
            scope(r#"{"check":"feature","pin":true,"scx":true}"#),
            (Some("feature".to_string()), "Feature check")
        );
        assert_eq!(
            scope(r#"{"check":"full","pin":true,"scx":true}"#),
            (Some("full".to_string()), "Full check")
        );
        assert_eq!(
            scope(r#"{"pin":true,"scx":true}"#),
            (None, "check scope unknown")
        );
        assert_eq!(
            scope(r#"{"check":null,"pin":true,"scx":true}"#),
            (None, "check scope unknown")
        );
    }

    #[test]
    fn a_side_not_made_and_a_volume_apart_are_marked() {
        let line = r#"{"pin":{"outcome":"BlendFailed","rank":0,"not_made":{"node":2,"kind":"pin","name":"BlendFailed"}},"scx":{"outcome":"clean","rank":4,"volume":2.0,"faces":3,"edges":2,"vertices":0,"surfaces":{"sphere":1}},"valid":{"scx":true,"pin":null},"pin_vs_scx":"scx_only","diff":null}"#;
        let s = side_of(line).expect("reads");
        let differs: Vec<&str> = rows(&s)
            .iter()
            .filter(|r| r.differs)
            .map(|r| r.what)
            .collect();
        assert_eq!(
            differs,
            [
                "made", "check", "volume", "faces", "edges", "vertices", "surfaces"
            ]
        );
        assert_eq!(s.pin.not_made.as_deref(), Some("node 2 BlendFailed (pin)"));
        assert_eq!(
            s.scene.as_ref().err().map(String::as_str),
            Some("the pin made no body")
        );
        assert!(side_of("{").is_err());
    }

    #[test]
    fn the_request_names_the_point_and_mode() {
        let mut p = Point::new();
        p.insert("r".into(), Value::Num(0.25));
        p.insert("cross".into(), Value::Text("a b".into()));
        assert_eq!(
            arguments(&p, Mode::Sample, false),
            [
                "cross=a b",
                "r=0.25",
                "--mode",
                "sample",
                "--check",
                "feature",
                "--bodies",
                "--body-first"
            ]
        );
        assert_eq!(
            arguments(&p, Mode::Sample, true).last().map(String::as_str),
            Some("--scx-check")
        );
        assert_eq!(
            query("box_case", "x\r\n", &p, Mode::Prove),
            format!(
                "api/v1/pin?case=box_case&mode=prove&src={}&cross=a%20b&r=0.25",
                script_mark("x\n")
            )
        );
        // FNV-1a 64 of nothing and of "a" (the server's script_mark gives the same)
        assert_eq!(script_mark(""), "cbf29ce484222325");
        assert_eq!(script_mark("a"), "af63dc4c8601ec8c");
    }

    #[test]
    fn a_servers_answer_reads_its_status() {
        assert!(http_answer("{\"pin\":{},\"scx\":{}}\n200").is_ok());
        assert_eq!(
            http_answer("superseded by a newer request\n409")
                .err()
                .as_deref(),
            Some("the lab server: 409 superseded by a newer request")
        );
        assert!(http_answer("\n000").is_err_and(|e| e.contains("did not answer")));
    }

    /// The comparison's side with `check` its scope and `timing` its stages; `took` set where
    /// it ran in this viewer.
    fn a_timed_side(check: &str, timing: &[(&str, f64)], took: Option<f64>) -> Side {
        let line = format!(
            r#"{{"pin":{{"outcome":"valid","rank":4}},"scx":{{"outcome":"clean","rank":4}},"valid":{{"check":{check},"pin":true,"scx":true}},"pin_vs_scx":"agree","diff":null}}"#
        );
        let mut s = side_of(&line).expect("reads");
        s.timing = timing.iter().map(|(k, t)| ((*k).to_string(), *t)).collect();
        s.took = took;
        s
    }

    fn headings(t: &TimingTable) -> Vec<&str> {
        t.columns.iter().map(|(_, h)| h.as_str()).collect()
    }

    fn row<'a>(t: &'a TimingTable, stage: &str) -> &'a [Option<f64>] {
        &t.rows
            .iter()
            .find(|(s, _)| s == stage)
            .unwrap_or_else(|| panic!("a row {stage}"))
            .1
    }

    /// Brett 12-20: both kernels' stages read across one row each, a column per kernel; the
    /// pin's check sits on both Full rows (its own body is the pin's body), scx's check in the
    /// comparison on its scope's row, and what is no kernel's stage below.
    #[test]
    fn the_timings_table_has_a_column_per_kernel_and_a_row_per_stage() {
        let scx = ScxTimes {
            build: Some(0.5),
            feature_check: Some(0.25),
            full_check: Some(2.0),
        };
        let side = a_timed_side(
            r#""feature""#,
            &[
                ("scx_build_s", 0.1),
                ("scx_measure_s", 0.01),
                ("scx_check_s", 0.02),
                ("pin_build_s", 0.2),
                ("pin_check_s", 0.3),
                ("pin_measure_s", 0.03),
                ("pin_record_s", 0.04),
                ("compare_s", 0.05),
                ("pin_mesh_s", 0.06),
                ("scx_check_of_pin_s", 0.7),
            ],
            Some(1.5),
        );
        let t = timing_table(&scx, Some(&side), true);
        assert_eq!(
            headings(&t),
            [
                "scx (browser, wasm)",
                "scx (comparison, browser, wasm)",
                "pin (comparison, browser, wasm)"
            ]
        );
        let stages: Vec<&str> = t.rows.iter().map(|(s, _)| s.as_str()).collect();
        assert_eq!(
            stages,
            [
                "build (nodes)",
                "build and display mesh",
                "measure (volume, area, counts)",
                "display mesh",
                "Feature check",
                "Full check, own body",
                "Full check, pin's body"
            ]
        );
        assert_eq!(row(&t, "build (nodes)"), [None, Some(0.1), Some(0.2)]);
        assert_eq!(row(&t, "build and display mesh"), [Some(0.5), None, None]);
        assert_eq!(
            row(&t, "measure (volume, area, counts)"),
            [None, Some(0.01), Some(0.03)]
        );
        assert_eq!(row(&t, "display mesh"), [None, None, Some(0.06)]);
        assert_eq!(row(&t, "Feature check"), [Some(0.25), Some(0.02), None]);
        assert_eq!(
            row(&t, "Full check, own body"),
            [Some(2.0), None, Some(0.3)]
        );
        assert_eq!(
            row(&t, "Full check, pin's body"),
            [None, Some(0.7), Some(0.3)]
        );
        assert_eq!(
            t.other,
            [
                ("comparison, whole (here)".to_string(), 1.5),
                ("pin's record read into scx".to_string(), 0.04),
                ("bodies compared".to_string(), 0.05),
            ]
        );
    }

    /// One side alone: the comparison off shows only the viewer's column; a comparison with
    /// none of the viewer's times yet shows only its two, and one run apart (a program or a
    /// server, no `took`) says it ran natively there.
    #[test]
    fn the_timings_table_shows_only_the_kernels_that_ran() {
        let scx = ScxTimes {
            build: Some(0.5),
            ..ScxTimes::default()
        };
        let t = timing_table(&scx, None, false);
        assert_eq!(headings(&t), ["scx (viewer, native)"]);
        assert_eq!(
            t.rows,
            [("build and display mesh".to_string(), vec![Some(0.5)])]
        );
        assert!(t.other.is_empty());

        let side = a_timed_side(
            r#""full""#,
            &[("scx_check_s", 0.02), ("pin_build_s", 0.2)],
            None,
        );
        let t = timing_table(&ScxTimes::default(), Some(&side), true);
        assert_eq!(
            headings(&t),
            [
                "scx (comparison, native, separate process)",
                "pin (comparison, native, separate process)"
            ]
        );
        assert_eq!(row(&t, "build (nodes)"), [None, Some(0.2)]);
        // a Full-scope comparison's scx check sits on the Full row
        assert_eq!(row(&t, "Full check, own body"), [Some(0.02), None]);
        assert!(t.other.is_empty());

        assert_eq!(
            timing_table(&ScxTimes::default(), None, true),
            TimingTable::default()
        );
    }

    /// Missing stages are dashes (`None`), never a shifted cell; a stage run only when asked
    /// and not asked (its 0) is missing, not a zero time; a check of unknown scope and a stage
    /// this viewer does not know go below the table, not into a kernel's column.
    #[test]
    fn the_timings_table_leaves_missing_stages_empty_and_unknown_ones_below() {
        let scx = ScxTimes {
            full_check: Some(2.0),
            ..ScxTimes::default()
        };
        let side = a_timed_side(
            "null",
            &[
                ("scx_check_s", 0.02),
                ("pin_check_s", 0.3),
                ("pin_mesh_s", 0.0),
                ("scx_check_of_pin_s", 0.0),
                ("worker_start_s", 0.9),
            ],
            Some(1.0),
        );
        let t = timing_table(&scx, Some(&side), false);
        assert_eq!(
            headings(&t),
            ["scx (viewer, native)", "pin (comparison, native, here)"]
        );
        assert_eq!(row(&t, "Full check, own body"), [Some(2.0), Some(0.3)]);
        assert_eq!(row(&t, "Full check, pin's body"), [None, Some(0.3)]);
        // no display mesh row: the pin's mesh was not asked
        assert_eq!(t.rows.len(), 2);
        assert_eq!(
            t.other,
            [
                ("comparison, whole (here)".to_string(), 1.0),
                ("scx check (scope unknown)".to_string(), 0.02),
                ("comparison: worker start".to_string(), 0.9),
            ]
        );
    }

    fn a_side() -> Box<Side> {
        let line = r#"{"pin":{"outcome":"valid","rank":4},"scx":{"outcome":"clean","rank":4},"pin_vs_scx":"agree","diff":null}"#;
        Box::new(side_of(line).expect("reads"))
    }

    #[test]
    fn the_comparison_shows_only_with_the_body_of_its_request_whichever_comes_first() {
        // the comparison first: kept, shown once the body of 8 is on screen
        let mut p = Pairing::default();
        let a = p.ask(8);
        assert!(p.take(a, Ok(a_side())));
        assert!(
            p.side(8, Some(7)).is_none(),
            "scene 7 never shows 8's comparison"
        );
        assert!(p.side(8, Some(8)).is_some());
        // the body first: nothing until the comparison comes
        let mut p = Pairing::default();
        let a = p.ask(8);
        assert!(p.side(8, Some(8)).is_none());
        assert!(p.waiting());
        assert!(p.take(a, Ok(a_side())));
        assert!(p.side(8, Some(8)).is_some());
        // a newer edit: the old comparison is dropped, its late reply too
        let b = p.ask(9);
        assert!(p.side(9, Some(8)).is_none());
        assert!(!p.take(a, Ok(a_side())));
        assert!(p.take(b, Err("no pin".into())));
        assert_eq!(p.error(9), Some("no pin"));
        assert!(p.side(9, Some(9)).is_none());
    }

    #[test]
    fn hiding_the_side_drops_what_is_awaited_and_a_reply_from_before_is_ignored() {
        let mut p = Pairing::default();
        let a = p.ask(5);
        p.hide();
        assert!(!p.waiting());
        // the reply of the ask from before hiding, while hidden: ignored
        assert!(!p.take(a, Ok(a_side())));
        assert!(p.side(5, Some(5)).is_none());
        // shown again for the same edit: a new ask; the old one's superseded error is ignored
        let b = p.ask(5);
        assert!(!p.take(a, Err("superseded".into())));
        assert_eq!(p.error(5), None);
        assert!(p.waiting());
        assert!(p.take(b, Ok(a_side())));
        assert!(p.side(5, Some(5)).is_some());
        // hidden after the answer: nothing shown
        p.hide();
        assert!(p.side(5, Some(5)).is_none());
    }

    /// A unit cube built by scx, as scx-record's text record: the pin's body as its line
    /// carries it (the pin's record read into scx and written again).
    fn cube_record() -> String {
        let script = "describe(\"cube\", \"a cube\");\n\
            show(box(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 1.0, 1.0, 1.0));";
        let case = scx_lab::load(script, &Point::new()).expect("loads");
        let (_, body, _) = scx_lab::run::run_mode_timed(
            &case,
            Mode::Sample,
            scx_lab::run::Scope::Feature,
            &scx_num::budget::Stop::new(),
            &|| 0.0,
        );
        scx_record::write_text(&body.expect("a cube")).expect("writes")
    }

    /// The pin's mesh of a two-face patch, its one edge opened as `E3` (source.rs's fixture).
    fn pin_mesh() -> Json {
        Json::parse(
            r#"{"positions": [[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1]],
              "normals": [[0,0,1],[0,0,1],[0,0,1],[0,0,1],[0,0,1]],
              "triangles": [[0,1,2],[0,2,3],[0,1,4]], "face_of": [0, 0, 1],
              "edges": [[[0,0,0],[1,0,0]]], "edge_faces": [[0, 1]], "refused": []}"#,
        )
        .expect("a mesh")
    }

    /// The pin's side alone (scx-lab-pin's `pin_body_json`): made, with the cube's record and
    /// the mesh, or refused by the pin with no body.
    fn body_line(record: Option<&str>) -> String {
        let pin = if record.is_some() {
            r#"{"outcome":"valid","rank":4,"valid":true,"volume":1.0,"read":"opened","opened_ids":{"faces":[null,"F7"],"edges":["E3"],"vertices":[]},"face_list":[{"kind":"plane","area":2.0},{"kind":"cylinder","area":0.5}]}"#
        } else {
            r#"{"outcome":"pin_error_unsupported","rank":0,"valid":null,"read":null,"not_made":{"node":2,"kind":"pin","name":"pin_error_unsupported"}}"#
        };
        let bodies = Json::obj().with("pin", record).with(
            "pin_mesh",
            if record.is_some() {
                pin_mesh()
            } else {
                Json::Null
            },
        );
        Json::obj()
            .with("stage", "pin_body")
            .with("pin", Json::parse(pin).expect("pin"))
            .with("bodies", bodies)
            .line()
    }

    /// The comparison after a pin body line (`pin_body: "apart"`), the pin's edge `extra`
    /// (no scx partner) and `E3` marked.
    fn apart_line(extra: &str) -> String {
        let n = extra.trim_start_matches('e');
        format!(
            r#"{{"pin":{{"outcome":"valid","rank":4,"opened_ids":{{"faces":[null,"F7"],"edges":["E3"],"vertices":[]}}}},"scx":{{"outcome":"clean","rank":4}},"pin_vs_scx":"bodies_differ","diff":{{"verdict":"fails","moved":[],"unresolved":[],"extra":[{{"edge":{n}}}]}},"pin_body":"apart","bodies":{{"scx":null}}}}"#
        )
    }

    /// lab-pin-early-1 (Brett 12-20): the pin's body line reads into a body to draw at once,
    /// nothing marked; its comparison, coming after without the pin's record and mesh, takes
    /// them from it and marks the edges it found apart, as a comparison carrying them does.
    #[test]
    fn the_pins_body_draws_before_its_comparison_which_then_marks_it() {
        let record = cube_record();
        let line = body_line(Some(&record));
        let body = body_of(&line).expect("reads");
        let scene = body.scene.as_ref().expect("the cube read into scx");
        assert_eq!(scene.faces.len(), 6);
        assert!(scene.edges.iter().all(|e| !e.differs && !e.unresolved));
        let full = body.view.full.as_ref().expect("the pin's mesh");
        assert_eq!(full.triangles.len(), 3);
        assert!(!full.edges[0].differs);
        assert_eq!(body.pin.outcome, ("valid".to_string(), 4));
        // a line from the solidcore side is told apart by its stage, read once
        assert!(matches!(got_of(&line), Ok(Got::Body(_))));
        let extra = scene.edges[2].id.clone();
        let apart = apart_line(&extra);
        assert!(matches!(got_of(&apart), Ok(Got::Compared(Ok(_)))));
        assert!(got_of("{").is_err() && body_of(&apart).is_err());

        let mut p = Pairing::default();
        let a = p.ask(8);
        assert!(p.take_body(a, Box::new(body)));
        // drawn at once, before the comparison, whichever scx body is on screen; the comparison
        // is still awaited and nothing of it shows
        assert!(p.waiting());
        assert!(p.drawn(8, Some(7)).is_some_and(|(s, _)| s.is_ok()));
        assert!(p.side(8, Some(8)).is_none() && p.error(8).is_none());
        assert!(!answered(&p, 8));
        // the comparison comes: it takes the body and marks it
        assert!(p.take(a, Ok(Box::new(side_of(&apart).expect("reads")))));
        assert!(!p.waiting());
        let s = p.side(8, Some(8)).expect("shown with scx's body of 8");
        let marked: Vec<&str> = s
            .scene
            .as_ref()
            .expect("the body taken")
            .edges
            .iter()
            .filter(|e| e.differs)
            .map(|e| e.id.as_str())
            .collect();
        assert_eq!(marked, [extra.as_str()]);
        assert!(
            s.view
                .full
                .as_ref()
                .is_ok_and(|f| f.edges[0].differs == (extra == "E3"))
        );
        assert_eq!(s.view.edge_faces, [[0, 1]]);
        // the drawn body is the comparison's (marked) once it shows, the body alone before
        let (drawn, _) = p.drawn(8, Some(8)).expect("drawn");
        assert!(
            drawn
                .as_ref()
                .is_ok_and(|d| d.edges.iter().any(|e| e.differs))
        );
        let (drawn, _) = p.drawn(8, Some(7)).expect("drawn");
        assert!(
            drawn
                .as_ref()
                .is_ok_and(|d| d.edges.iter().all(|e| !e.differs))
        );
        // a comparison whose body never came says so rather than drawing nothing silently
        let mut p = Pairing::default();
        let a = p.ask(9);
        assert!(p.take(a, Ok(Box::new(side_of(&apart).expect("reads")))));
        let s = p.side(9, Some(9)).expect("shown");
        assert_eq!(
            s.scene.as_ref().err().map(String::as_str),
            Some(BODY_MISSING)
        );
    }

    /// A newer request overtakes the older one at each stage: before its body, between its
    /// body and its comparison, and after both; the older one's body or comparison never shows
    /// over the newer one's.
    #[test]
    fn a_newer_request_overtakes_the_pins_body_and_comparison_at_each_stage() {
        let record = cube_record();
        let body = || Box::new(body_of(&body_line(Some(&record))).expect("reads"));
        let apart = || Ok(Box::new(side_of(&apart_line("e0")).expect("reads")));
        let mut p = Pairing::default();
        // before 7's body: 8 asked; 7's body and comparison arrive late and are dropped
        let a7 = p.ask(7);
        let a8 = p.ask(8);
        assert!(!p.take_body(a7, body()));
        assert!(p.drawn(8, Some(8)).is_none() && p.body(7).is_none());
        assert!(!p.take(a7, apart()));
        assert!(p.waiting() && p.side(8, Some(8)).is_none());
        // between 8's body and its comparison: 9 asked; 8's body goes at once, its
        // comparison is dropped when it comes
        assert!(p.take_body(a8, body()));
        assert!(p.drawn(8, Some(8)).is_some());
        let a9 = p.ask(9);
        assert!(p.drawn(8, Some(8)).is_none() && p.drawn(9, Some(8)).is_none());
        assert!(!p.take(a8, apart()));
        assert!(p.drawn(9, Some(9)).is_none() && p.side(9, Some(9)).is_none());
        // after 9's body and comparison: 10 asked; nothing of 9 shows with 10
        assert!(p.take_body(a9, body()));
        assert!(p.take(a9, apart()));
        assert!(p.side(9, Some(9)).is_some());
        let a10 = p.ask(10);
        assert!(p.drawn(10, Some(9)).is_none() && p.side(10, Some(10)).is_none());
        assert!(
            p.drawn(9, Some(9)).is_none(),
            "scene 9's answer was dropped"
        );
        // hidden between 10's body and its comparison: neither shows, and the late ones drop
        assert!(p.take_body(a10, body()));
        p.hide();
        assert!(p.drawn(10, Some(10)).is_none());
        assert!(!p.take_body(a10, body()));
        assert!(!p.take(a10, apart()));
    }

    /// The pin refuses: its body line says so (no record, the pin's error), at once, before
    /// the comparison; a script that refuses the point gives no body, its refusal the ask's
    /// answer at once.
    #[test]
    fn a_refusal_shows_at_once() {
        let line = body_line(None);
        let body = body_of(&line).expect("reads");
        assert_eq!(body.pin.outcome, ("pin_error_unsupported".to_string(), 0));
        assert!(body.pin.not_made.is_some());
        assert_eq!(
            body.scene.as_ref().err().map(String::as_str),
            Some("the pin made no body")
        );
        assert!(body.view.full.is_err());
        let mut p = Pairing::default();
        let a = p.ask(4);
        assert!(p.take_body(a, Box::new(body)));
        let (scene, view) = p
            .drawn(4, None)
            .expect("the refusal, before the comparison");
        assert!(scene.is_err() && view.full.is_err());
        assert!(p.body(4).is_some_and(|b| b.pin.not_made.is_some()));
        // the script refuses the point: the answer, no body
        let a = p.ask(5);
        assert!(p.take(a, Err("case refused: no such parameter".into())));
        assert_eq!(p.error(5), Some("case refused: no such parameter"));
        assert!(p.drawn(5, Some(5)).is_none() && answered(&p, 5));
    }

    #[test]
    fn a_starred_pair_shows_enough_digits_to_differ_and_unresolved_edges_stay_apart() {
        let line = r#"{"pin":{"outcome":"valid","rank":4,"volume":1000.0000001,"area":5.0},"scx":{"outcome":"clean","rank":4,"volume":1000.0000002,"area":5.0},"pin_vs_scx":"bodies_differ","diff":{"verdict":"inconclusive","moved":[{"edge":3,"nearest":5}],"unresolved":[{"edge":4}],"extra":[]}}"#;
        let s = side_of(line).expect("reads");
        let r = rows(&s);
        let v = r.iter().find(|r| r.what == "volume").expect("a volume row");
        // 1e-10 relative: the same at CLOSE, so six decimals, equal text
        assert!(!v.differs);
        assert_eq!(v.scx, v.pin);
        // 2e-7 relative: starred, though both read 1.000000 at six decimals
        let line = line
            .replace("1000.0000001", "1.0000002")
            .replace("1000.0000002", "1.0000004");
        let s = side_of(&line).expect("reads");
        let r = rows(&s);
        let v = r.iter().find(|r| r.what == "volume").expect("a volume row");
        assert!(v.differs);
        assert_eq!((v.scx.as_str(), v.pin.as_str()), ("1.0000004", "1.0000002"));
        // apart, but the same even at 17 decimals: scientific notation
        let line = line
            .replace("1.0000002", "1e-20")
            .replace("1.0000004", "2e-20");
        let s = side_of(&line).expect("reads");
        let v = rows(&s)
            .into_iter()
            .find(|r| r.what == "volume")
            .expect("a volume row");
        assert!(v.differs);
        assert_eq!(
            (v.scx.as_str(), v.pin.as_str()),
            ("2.000000e-20", "1.000000e-20")
        );
        assert_eq!(s.scx_edges, ["e3"]);
        assert_eq!(s.scx_unresolved, ["e4"]);
    }
}
