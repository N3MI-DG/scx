// Written for solidcorex. Apache-2.0.
//! One point of a case: the recipe built under one proof mode, the shown shape checked,
//! measured and counted, the script's expectations judged, and an outcome ranked.
//!
//! What a point *should* build is not decided here: a person looks at it in the viewer and
//! approves it, and the body is then pinned ([`crate::pin`]); later runs are compared with
//! that body. The volume, counts and findings here are information for that look.
//!
//! **Ranks**: 4 clean; 3 built with a warning (a sampled, deferred or decided bound the
//! kernel names with an `Owed` kind); 2 differs (built and clean, a count the script expects
//! not met); 1 invalid (the full check finds a defect or leaves something undecided); 0 not
//! made (a refusal, a failure or a stop, by the kernel's own error name).
//!
//! **Edges by origin.** Each primitive's faces carry its node number; every operation carries
//! the numbers to the faces it makes from them ([`scx_brep::carry`]: a piece keeps its
//! parent's, a merge takes all of them). A blend's `between(a, b)` takes the edges with a face
//! descended from `a` on one side and a face descended from `b` on the other.
//!
//! No clock: a run reports the work its context charged, the same on every machine; the
//! command line times a run around it.

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Carry, EdgeId, FaceId, carry};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::case::{BlendKind, Case, Node, Op, Place, Value};
use crate::json::Json;

/// The relative accuracy volumes are integrated to.
const VOLUME_ACCURACY: f64 = 1e-10;

/// A proof mode a point is built under.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Mode {
    /// Every bound proved.
    Prove,
    /// The pin's sampled decision at the named sites.
    Sample,
}

impl Mode {
    /// Both, Prove first.
    pub const BOTH: [Self; 2] = [Self::Prove, Self::Sample];

    /// Its name in reports and pinned cases.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Prove => "prove",
            Self::Sample => "sample",
        }
    }

    /// The mode a name gives.
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        Self::BOTH.into_iter().find(|m| m.name() == name)
    }

    const fn proofs(self) -> Proofs {
        match self {
            Self::Prove => Proofs::Prove,
            Self::Sample => Proofs::Sample,
        }
    }
}

/// Why a shape was not made: the kernel's error kind and stable name, or the lab's own
/// (`lab_*`) for a placement it cannot pass on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NotMade {
    /// The node that failed.
    pub node: usize,
    /// The error's kind ("refused", "failed", ...).
    pub kind: String,
    /// The error's name.
    pub name: String,
}

/// An outcome's rank and name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Outcome {
    /// 0 (not made) to 4 (clean).
    pub rank: u8,
    /// "clean", "warned", "differs", "invalid" or the error's name.
    pub name: String,
}

/// One mode's result at a point.
#[derive(Debug, Clone, PartialEq)]
pub struct ModeReport {
    /// The mode.
    pub mode: Mode,
    /// The outcome.
    pub outcome: Outcome,
    /// The first shape not made, if any.
    pub not_made: Option<NotMade>,
    /// The shown shape's check findings, by kind name.
    pub findings: Vec<String>,
    /// What the check left undecided.
    pub undecided: usize,
    /// The shown shape's volume and its estimated error (information, not a verdict).
    pub volume: Option<(f64, f64)>,
    /// The shown shape's face, edge and vertex counts.
    pub counts: Option<[usize; 3]>,
    /// The shown shape's faces by surface kind.
    pub surfaces: BTreeMap<String, usize>,
    /// The `Owed` kinds the operations' warnings named, sorted, each once.
    pub owed: Vec<String>,
    /// The expectations not met, each as `node: what`.
    pub unmet: Vec<String>,
    /// The work the operations and checks charged.
    pub work: u64,
}

/// A point's result: every mode run.
#[derive(Debug, Clone, PartialEq)]
pub struct PointReport {
    /// The case, as the script declared it at this point.
    pub case: Case,
    /// One report per mode run.
    pub modes: Vec<ModeReport>,
}

impl PointReport {
    /// Whether every mode has the same outcome rank, counts and volume (within the sum of
    /// the estimated errors and the accuracy asked). Clean and warned count as one: a
    /// sampled bound is what Sample does.
    #[must_use]
    pub fn modes_agree(&self) -> bool {
        let Some(first) = self.modes.first() else {
            return true;
        };
        self.modes.iter().all(|m| {
            m.outcome.rank.min(3) == first.outcome.rank.min(3)
                && m.counts == first.counts
                && match (m.volume, first.volume) {
                    (Some((a, ea)), Some((b, eb))) => {
                        (a - b).abs() <= ea + eb + VOLUME_ACCURACY * a.abs().max(b.abs())
                    }
                    (None, None) => true,
                    _ => false,
                }
        })
    }

    /// The least rank of the modes run (0 with none).
    #[must_use]
    pub fn rank(&self) -> u8 {
        self.modes.iter().map(|m| m.outcome.rank).min().unwrap_or(0)
    }

    /// The report as one stable JSON object: keys sorted, no clock.
    #[must_use]
    pub fn json(&self) -> Json {
        let modes = self.modes.iter().map(mode_json).collect::<Vec<_>>();
        Json::obj()
            .with("case", self.case.name.as_str())
            .with("params", point_json(&self.case.point))
            .with("modes", modes)
            .with("modes_agree", self.modes_agree())
            .with("rank", u64::from(self.rank()))
    }
}

/// A point's values as a JSON object.
#[must_use]
pub fn point_json(point: &crate::case::Point) -> Json {
    Json::Obj(
        point
            .iter()
            .map(|(k, v)| {
                let v = match v {
                    Value::Num(x) => Json::Num(*x),
                    Value::Text(s) => Json::Str(s.clone()),
                };
                (k.clone(), v)
            })
            .collect(),
    )
}

fn mode_json(m: &ModeReport) -> Json {
    let surfaces = m
        .surfaces
        .iter()
        .map(|(k, v)| (k.clone(), Json::from(*v)))
        .collect::<BTreeMap<_, _>>();
    let mut j = Json::obj()
        .with("mode", m.mode.name())
        .with("outcome", m.outcome.name.as_str())
        .with("rank", u64::from(m.outcome.rank))
        .with("findings", m.findings.clone())
        .with("undecided", m.undecided)
        .with("owed", m.owed.clone())
        .with("unmet", m.unmet.clone())
        .with("surfaces", surfaces)
        .with("work", m.work)
        .with("volume", m.volume.map(|v| v.0))
        .with("volume_error", m.volume.map(|v| v.1));
    if let Some([f, e, v]) = m.counts {
        j = j.with("faces", f).with("edges", e).with("vertices", v);
    }
    if let Some(n) = &m.not_made {
        j = j.with(
            "not_made",
            Json::obj()
                .with("node", n.node)
                .with("kind", n.kind.as_str())
                .with("name", n.name.as_str()),
        );
    }
    j
}

/// The face tags' rule: a piece keeps its parent's primitives, a merge or a coincidence
/// takes all of them.
struct Origins;

type Tags = BTreeSet<usize>;

impl Carry<Tags> for Origins {
    fn split(&self, from: &Tags) -> Option<Tags> {
        Some(from.clone())
    }

    fn merge(&self, values: &[&Tags]) -> Option<Tags> {
        Some(values.iter().flat_map(|t| t.iter().copied()).collect())
    }

    fn coincident(&self, onto: Option<&Tags>, from: &Tags) -> Option<Tags> {
        Some(
            onto.into_iter()
                .chain([from])
                .flat_map(|t| t.iter().copied())
                .collect(),
        )
    }

    fn offset(&self, from: &Tags) -> Option<Tags> {
        Some(from.clone())
    }
}

/// A shape made: its body, the primitives each face descends from, and the `Owed` kinds its
/// operation's warnings named.
#[derive(Debug, Clone)]
struct Made {
    body: Brep,
    tags: BTreeMap<FaceId, Tags>,
    owed: BTreeSet<String>,
}

impl Made {
    fn new(body: Brep, node: usize) -> Self {
        let tags = body.faces().map(|f| (f.id(), Tags::from([node]))).collect();
        Self {
            body,
            tags,
            owed: BTreeSet::new(),
        }
    }

    fn live(mut self) -> Self {
        let body = &self.body;
        self.tags.retain(|id, _| body.face(*id).is_some());
        self
    }
}

macro_rules! not_made {
    ($node:expr, $e:expr) => {{
        let e = &$e;
        NotMade {
            node: $node,
            kind: e.kind().name().to_string(),
            name: e.name().to_string(),
        }
    }};
}

fn owed_of(warnings: &[Warning]) -> BTreeSet<String> {
    warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::Sampled { owed }
            | WarningKind::Deferred { owed }
            | WarningKind::Decided { owed } => Some(format!("{owed:?}")),
            _ => None,
        })
        .collect()
}

fn lab_refusal(node: usize, name: &str) -> NotMade {
    NotMade {
        node,
        kind: "refused".to_string(),
        name: name.to_string(),
    }
}

/// The kernel's frame for a placement.
#[must_use]
pub fn frame(at: &Place) -> Option<Frame> {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(
        Point3::new(at.origin[0], at.origin[1], at.origin[2]),
        v(at.z),
        v(at.x),
    )
}

/// The edges of `made` between a face descended from a primitive of `a` and one descended
/// from a primitive of `b`, in id order.
fn joint(made: &Made, a: &Tags, b: &Tags) -> Vec<EdgeId> {
    let from = |f: FaceId, set: &Tags| made.tags.get(&f).is_some_and(|t| !t.is_disjoint(set));
    made.body
        .edges()
        .filter(|e| {
            let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            faces
                .iter()
                .any(|&fa| from(fa, a) && faces.iter().any(|&fb| fb != fa && from(fb, b)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

type Built = Vec<Option<Result<Made, NotMade>>>;

fn build(case: &Case, i: usize, built: &Built, cx: &mut Cx<'_>) -> Result<Made, NotMade> {
    let get = |j: usize| -> Result<&Made, NotMade> {
        match built.get(j) {
            Some(Some(Ok(m))) => Ok(m),
            Some(Some(Err(e))) => Err(e.clone()),
            _ => Err(lab_refusal(i, "lab_operand_unbuilt")),
        }
    };
    let mm = Length::from_mm;
    match case.nodes.get(i) {
        Some(Node::Cylinder { at, radius, height }) => {
            let f = frame(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            scx_make::cylinder(&f, mm(*radius), mm(*height), cx)
                .map(|m| Made::new(m.body, i))
                .map_err(|e| not_made!(i, e))
        }
        Some(Node::Sphere { at, radius }) => {
            let f = frame(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            scx_make::sphere(&f, mm(*radius), cx)
                .map(|m| Made::new(m.body, i))
                .map_err(|e| not_made!(i, e))
        }
        Some(Node::Block { at, size }) => {
            let f = frame(at).ok_or_else(|| lab_refusal(i, "lab_frame_degenerate"))?;
            scx_make::block(&f, size.map(mm), cx)
                .map(|m| Made::new(m.body, i))
                .map_err(|e| not_made!(i, e))
        }
        Some(Node::Boolean { op, a, b }) => {
            let (a, b) = (get(*a)?, get(*b)?);
            let op = match op {
                Op::Union => BooleanOp::Union,
                Op::Subtract => BooleanOp::Subtract,
                Op::Intersect => BooleanOp::Intersect,
            };
            let done = boolean(&a.body, &b.body, op, cx).map_err(|e| not_made!(i, e))?;
            let tags = carry(&done.changes.faces, &a.tags, &[&a.tags, &b.tags], &Origins);
            Ok(Made {
                owed: owed_of(&done.report.warnings),
                body: done.body,
                tags,
            }
            .live())
        }
        Some(Node::Blend {
            body,
            from,
            kind,
            size,
        }) => {
            let m = get(*body)?;
            let edges = joint(m, &case.primitives(from.0), &case.primitives(from.1));
            let (size, section) = match kind {
                BlendKind::Round => (Size::Radius(mm(*size)), Section::Circle),
                BlendKind::Chamfer => (Size::Chamfer(Chamfer::Equal(mm(*size))), Section::Chord),
            };
            let ask = BlendAsk {
                edges,
                size,
                section,
            };
            let done = blend_with(&m.body, &[ask], &BlendOptions::default(), cx)
                .map_err(|e| not_made!(i, e))?
                .done;
            let tags = carry(&done.changes.faces, &m.tags, &[], &Origins);
            Ok(Made {
                owed: owed_of(&done.report.warnings),
                body: done.body,
                tags,
            }
            .live())
        }
        None => Err(lab_refusal(i, "lab_no_node")),
    }
}

/// A surface's kind, as reports and the viewer's colours name it.
#[must_use]
pub fn surface_kind(s: &Surface) -> &'static str {
    match s {
        Surface::Plane(_) => "plane",
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Sphere(_) => "sphere",
        Surface::Torus(_) => "torus",
        Surface::Nurbs(_) => "nurbs",
        Surface::Procedural(_) => "procedural",
        _ => "other",
    }
}

/// A body's faces by surface kind.
#[must_use]
pub fn surfaces(body: &Brep) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for f in body.faces() {
        *out.entry(surface_kind(f.surface()).to_string())
            .or_default() += 1;
    }
    out
}

/// A body's face, edge and vertex counts.
#[must_use]
pub fn counts(body: &Brep) -> [usize; 3] {
    [
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
    ]
}

/// The nodes a mode must build: the shown one and every expectation's, with their operands.
fn needed(case: &Case) -> BTreeSet<usize> {
    let mut todo: Vec<usize> = case
        .expects
        .iter()
        .map(|e| e.node)
        .chain(case.shown())
        .collect();
    let mut out = BTreeSet::new();
    while let Some(n) = todo.pop() {
        if !out.insert(n) {
            continue;
        }
        match case.nodes.get(n) {
            Some(Node::Boolean { a, b, .. }) => todo.extend([*a, *b]),
            Some(Node::Blend { body, .. }) => todo.push(*body),
            _ => {}
        }
    }
    out
}

/// Every node `case` needs, built under `mode` in one context.
fn build_all(case: &Case, mode: Mode, scratch: &mut Scratch) -> Built {
    let doc = scx_brep::Document::default();
    let settings = Settings::new().with_proofs(mode.proofs());
    let stop = Stop::new();
    let need = needed(case);
    let mut built: Built = Vec::new();
    for i in 0..case.nodes.len() {
        let r = need.contains(&i).then(|| {
            let mut cx = Cx::new(&doc, &settings, scratch, &stop, &NoTrace);
            build(case, i, &built, &mut cx)
        });
        built.push(r);
    }
    built
}

/// The shown shape's body built under `mode`: what a pinned case records and compares.
///
/// # Errors
///
/// The first shape not made.
pub fn shown_body(case: &Case, mode: Mode) -> Result<Brep, NotMade> {
    let shown = case.shown().ok_or_else(|| lab_refusal(0, "lab_no_shape"))?;
    let mut built = build_all(case, mode, &mut Scratch::new());
    if let Some(Some(Err(e))) = built.iter().find(|b| matches!(b, Some(Err(_)))) {
        return Err(e.clone());
    }
    match built.get_mut(shown).and_then(Option::take) {
        Some(Ok(m)) => Ok(m.body),
        Some(Err(e)) => Err(e),
        None => Err(lab_refusal(shown, "lab_operand_unbuilt")),
    }
}

/// Builds `case` under `mode` and reports on it.
#[must_use]
pub fn run_mode(case: &Case, mode: Mode) -> ModeReport {
    let mut scratch = Scratch::new();
    let built = build_all(case, mode, &mut scratch);
    let doc = scx_brep::Document::default();
    let settings = Settings::new().with_proofs(mode.proofs());
    let stop = Stop::new();
    let made = |j: usize| match built.get(j) {
        Some(Some(Ok(m))) => Some(m),
        _ => None,
    };
    let mut report = ModeReport {
        mode,
        outcome: Outcome {
            rank: 4,
            name: "clean".to_string(),
        },
        // The first failure among the nodes needed, by node order.
        not_made: built.iter().find_map(|b| match b {
            Some(Err(e)) => Some(e.clone()),
            _ => None,
        }),
        findings: Vec::new(),
        undecided: 0,
        volume: None,
        counts: None,
        surfaces: BTreeMap::new(),
        owed: built
            .iter()
            .flatten()
            .flatten()
            .flat_map(|m| m.owed.iter().cloned())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect(),
        unmet: Vec::new(),
        work: 0,
    };
    let mut checked: BTreeMap<usize, (Vec<String>, usize)> = BTreeMap::new();
    let mut check = |j: usize, scratch: &mut Scratch| -> Option<(Vec<String>, usize)> {
        if let Some(c) = checked.get(&j) {
            return Some(c.clone());
        }
        let m = made(j)?;
        let mut cx = Cx::new(&doc, &settings, scratch, &stop, &NoTrace);
        let c = match scx_check::check(&m.body, &mut cx, Scope::Full) {
            Ok(f) => (f.list.iter().map(finding_name).collect(), f.undecided.len()),
            Err(e) => (vec![format!("check_{}", e.name())], 0),
        };
        checked.insert(j, c.clone());
        Some(c)
    };
    if let Some(m) = case.shown().and_then(made) {
        report.counts = Some(counts(&m.body));
        report.surfaces = surfaces(&m.body);
        report.volume = RelAccuracy::new(VOLUME_ACCURACY).ok().and_then(|acc| {
            scx_mass::volume(&m.body, acc, &mut scratch, &mut Budget::unlimited(), &stop)
                .ok()
                .map(|e| (e.value, e.error))
        });
        if let Some((f, u)) = case.shown().and_then(|s| check(s, &mut scratch)) {
            report.findings = f;
            report.undecided = u;
        }
    }
    let mut invalid = !report.findings.is_empty() || report.undecided > 0;
    for e in &case.expects {
        let n = e.node;
        let Some(m) = made(n) else { continue };
        if e.clean
            && let Some((f, u)) = check(n, &mut scratch)
            && (!f.is_empty() || u > 0)
        {
            invalid = true;
            report.unmet.push(format!(
                "{n}: check found {} and left {u} undecided",
                f.join(" ")
            ));
        }
        let c = counts(&m.body);
        for (want, got, what) in [
            (e.faces, c[0], "faces"),
            (e.edges, c[1], "edges"),
            (e.vertices, c[2], "vertices"),
        ] {
            if let Some(w) = want.filter(|w| *w != got) {
                report
                    .unmet
                    .push(format!("{n}: {got} {what}, expected {w}"));
            }
        }
    }
    report.work = scratch.charged();
    report.outcome = if let Some(n) = &report.not_made {
        Outcome {
            rank: 0,
            name: n.name.clone(),
        }
    } else if invalid {
        Outcome {
            rank: 1,
            name: "invalid".to_string(),
        }
    } else if !report.unmet.is_empty() {
        Outcome {
            rank: 2,
            name: "differs".to_string(),
        }
    } else if !report.owed.is_empty() {
        Outcome {
            rank: 3,
            name: "warned".to_string(),
        }
    } else {
        Outcome {
            rank: 4,
            name: "clean".to_string(),
        }
    };
    report
}

/// A finding's kind: its variant's name.
fn finding_name(f: &scx_check::Finding) -> String {
    let d = format!("{f:?}");
    d.split(|c: char| !c.is_alphanumeric() && c != '_')
        .next()
        .unwrap_or("")
        .to_string()
}

/// Builds `case` under each of `modes`.
#[must_use]
pub fn run(case: &Case, modes: &[Mode]) -> PointReport {
    PointReport {
        case: case.clone(),
        modes: modes.iter().map(|&m| run_mode(case, m)).collect(),
    }
}
