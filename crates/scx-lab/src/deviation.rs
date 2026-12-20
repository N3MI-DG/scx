// Written for solidcorex. Apache-2.0.
//! The same shape whatever the faces' kinds (PF5997): two bodies compared by points sampled
//! on each one's faces and measured to the other body, both ways.
//!
//! Made for the NURBS twin gate ([`crate::points::twin_compare`]): with the switch on, the
//! final operation runs on exact NURBS images of its inputs, so where it stays on their trims
//! its result is the same solid as with the switch off, though its faces may be NURBS where
//! the other's are planes and cylinders, and may be cut otherwise. Neither the edge-by-edge comparison
//! ([`crate::pin::compare`]) nor the patch comparison ([`crate::split`]) holds a face that is
//! not recognised as an analytic surface to its geometry inside its rim; this does, without
//! reading any kind:
//!
//! - **Samples.** On each face, the centres of an [`GRID`] by [`GRID`] grid of cells over its
//!   uv box that its loops prove inside ([`scx_brep::Face::contains_uv`]), each the
//!   surface's point there; a face none of whose centres is inside (a thin trimmed face) is
//!   sampled again on a grid [`FINER`] times as fine, and a face still without an interior
//!   sample is **unsampled**: missing coverage, so the comparison is not decided. On each
//!   edge, [`EDGE_SAMPLES`] points evenly over its interval.
//! - **Distances.** Each sample's distance to the other body's faces
//!   ([`scx_bodyq::closest_to_point`]: the surface's foot where it lies in the face, else the
//!   nearest rim point, an upper bound; [`scx_bodyq::Nearest::exact`] says whether it is the
//!   least over the body). A distance within the sample's allowance holds whether exact or a
//!   bound; one past it is a measured difference only where it is exact, and otherwise
//!   **bounded only** (an off-trim foot can leave a nearer interior point): not decided.
//! - **Faces matched by geometry.** Each face is paired with the faces of the other body its
//!   samples land nearest to: the kind-independent counterpart of a face list (a NURBS face
//!   against the plane it images, or one face against the two it was cut into).
//! - **The allowance**, each sample's own: the two bodies' resolutions summed (each boundary
//!   lies within its own resolution of the solid), plus the recorded accuracy of the entity
//!   it lies on and of the one it lands on (an edge's own; a face's
//!   [`scx_brep::Face::rim_accuracy`]: a fitted face is known no closer). The worst sample is
//!   the one furthest past its own allowance, reported with it.
//!
//! The shapes are the **same** when every sample on both bodies lies within its allowance of
//! the other and every face is sampled; they **differ** when a sample lies past it, exactly;
//! anything not established (a sample not measured or bounded only, a face unsampled) leaves
//! the comparison **undecided**. Sampled, so a deviation between samples can be missed: a
//! regression diagnostic beside the proved comparisons, not a proof (its samples bound the
//! deviation from below only).

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::closest_to_point;
use scx_brep::{Brep, EdgeShape, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

use crate::json::Json;
use crate::pin::resolution;

/// Cells per direction of a face's uv box sampled.
pub const GRID: usize = 6;

/// How many times finer the grid is for a face none of whose [`GRID`] centres is inside.
pub const FINER: usize = 6;

/// Points sampled on each edge.
pub const EDGE_SAMPLES: usize = 5;

/// The work one comparison may charge its distance queries.
const WORK: u64 = 1 << 32;

/// The sample furthest past its own allowance.
#[derive(Debug, Clone, PartialEq)]
pub struct Worst {
    /// Its distance to the other body (mm): established, or only an upper bound.
    pub distance: f64,
    /// Whether the distance is established (the least distance, a witness found); else it
    /// is an upper bound only.
    pub exact: bool,
    /// Its own allowance (mm).
    pub allowed: f64,
    /// The face or edge it was sampled on.
    pub on: String,
    /// The point.
    pub at: Point3,
}

/// One body's samples measured to the other.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Side {
    /// Samples measured.
    pub samples: usize,
    /// Samples not measured (the kernel's inversion refused, or no face of the other body).
    pub unmeasured: usize,
    /// Samples past their allowance by an upper bound only (not decided).
    pub bounded: usize,
    /// Faces (by id) with no interior sample.
    pub unsampled: Vec<u32>,
    /// The sample furthest past its own allowance (or nearest under it).
    pub worst: Option<Worst>,
    /// The established sample furthest past its own allowance (a confirmed miss), shown apart
    /// from [`Side::worst`], which may be an upper bound only while another sample proved
    /// the difference.
    pub worst_past: Option<Worst>,
    /// The samples past their allowance, exactly.
    pub past: usize,
    /// Each face (by id) with the faces of the other body its samples landed nearest to.
    pub faces: BTreeMap<u32, BTreeSet<u32>>,
}

/// What the sampled comparison establishes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// Every sample within its allowance, every face sampled.
    Same,
    /// A sample past its allowance, exactly.
    Differ,
    /// Something not established: a sample not measured or bounded only, a face unsampled.
    Undecided,
}

impl Verdict {
    /// Its name in reports.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Same => "same",
            Self::Differ => "differ",
            Self::Undecided => "undecided",
        }
    }
}

/// Two bodies compared by sampled distances, both ways (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Deviation {
    /// The verdict.
    pub verdict: Verdict,
    /// The two resolutions summed (mm), the allowance before the entities' accuracies.
    pub reach: f64,
    /// The first body's samples against the second, and the second's against the first.
    pub sides: [Side; 2],
}

impl Deviation {
    /// Whether the two are the same shape to the samples.
    #[must_use]
    pub fn same(&self) -> bool {
        self.verdict == Verdict::Same
    }

    /// The worst sample's distance either way (mm).
    #[must_use]
    pub fn worst(&self) -> Option<f64> {
        self.sides
            .iter()
            .filter_map(|s| s.worst.as_ref().map(|w| w.distance))
            .reduce(f64::max)
    }

    /// The comparison as JSON: `verdict`, `reach`, `worst`, and per side (`a_to_b`,
    /// `b_to_a`): samples, unmeasured, bounded, unsampled, past, worst {distance, allowed,
    /// on, at}, faces {id: [ids]}.
    #[must_use]
    pub fn json(&self) -> Json {
        let side = |s: &Side| {
            let faces: BTreeMap<String, Json> = s
                .faces
                .iter()
                .map(|(f, near)| {
                    (
                        f.to_string(),
                        Json::from(near.iter().map(|n| u64::from(*n)).collect::<Vec<_>>()),
                    )
                })
                .collect();
            Json::obj()
                .with("samples", s.samples)
                .with("unmeasured", s.unmeasured)
                .with("bounded", s.bounded)
                .with(
                    "unsampled",
                    s.unsampled
                        .iter()
                        .map(|f| u64::from(*f))
                        .collect::<Vec<_>>(),
                )
                .with("past", s.past)
                .with("worst", s.worst.as_ref().map(worst_json))
                .with("worst_past", s.worst_past.as_ref().map(worst_json))
                .with("faces", faces)
        };
        Json::obj()
            .with("verdict", self.verdict.name())
            .with("reach", self.reach)
            .with("worst", self.worst())
            .with("a_to_b", side(&self.sides[0]))
            .with("b_to_a", side(&self.sides[1]))
    }
}

/// A sample: the point, the entity it lies on (for the report), the face it lies on (an
/// edge's sample: none) and that entity's recorded accuracy (mm).
type Sample = (Point3, String, Option<FaceId>, f64);

/// The centres of an `n` by `n` grid over `f`'s uv box that its loops prove inside.
fn interior(f: &scx_brep::Face<'_>, n: usize) -> Vec<Point3> {
    let Some(bx) = f.uv_box() else {
        return Vec::new();
    };
    let (u, v) = (bx.x_interval(), bx.y_interval());
    let mut out = Vec::new();
    for i in 0..n {
        for j in 0..n {
            #[allow(clippy::cast_precision_loss)]
            let (fu, fv) = ((i as f64 + 0.5) / n as f64, (j as f64 + 0.5) / n as f64);
            let uv = Point2::new(
                u.min() + fu * (u.max() - u.min()),
                v.min() + fv * (v.max() - v.min()),
            );
            if f.contains_uv(uv) == Some(scx_brep::UvSide::Inside) {
                out.push(f.surface().point(uv));
            }
        }
    }
    out
}

/// The samples of `body` (module docs), and its faces with no interior sample.
fn samples(body: &Brep) -> (Vec<Sample>, Vec<u32>) {
    let mut out = Vec::new();
    let mut unsampled = Vec::new();
    for f in body.faces() {
        let acc = f.rim_accuracy().map_or(0.0, |a| a.length().mm());
        let mut at = interior(&f, GRID);
        if at.is_empty() {
            at = interior(&f, GRID * FINER);
        }
        if at.is_empty() {
            unsampled.push(f.id().raw());
        }
        let on = format!("face {}", f.id().raw());
        out.extend(at.into_iter().map(|p| (p, on.clone(), Some(f.id()), acc)));
    }
    for e in body.edges() {
        let acc = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for k in 0..EDGE_SAMPLES {
                #[allow(clippy::cast_precision_loss)]
                let t = interval.min()
                    + (k as f64 + 0.5) / EDGE_SAMPLES as f64 * (interval.max() - interval.min());
                out.push((curve.point(t), format!("edge {}", e.id().raw()), None, acc));
            }
        }
    }
    (out, unsampled)
}

/// `from`'s samples measured to `to` (module docs), each against its own allowance: `reach`
/// and the accuracies of the entities it lies and lands on.
fn measure(from: &Brep, to: &Brep, reach: f64, budget: &mut Budget, stop: &Stop) -> Side {
    let faces: Vec<FaceId> = to.faces().map(scx_brep::Face::id).collect();
    let landing = |e: Entity| match e {
        Entity::Face(id) => to
            .face(id)
            .and_then(scx_brep::Face::rim_accuracy)
            .map_or(0.0, |a| a.length().mm()),
        Entity::Edge(id) => to
            .edge(id)
            .and_then(scx_brep::Edge::accuracy)
            .map_or(0.0, |r| r.acc.length().mm()),
        _ => 0.0,
    };
    let (all, unsampled) = samples(from);
    let mut side = Side {
        unsampled,
        ..Side::default()
    };
    let mut worst_excess = f64::NEG_INFINITY;
    let mut past_excess = f64::NEG_INFINITY;
    for (p, on, face, acc) in all {
        match closest_to_point(to, &faces, &[], p, budget, stop) {
            Ok(Some(n)) => {
                side.samples += 1;
                let d = n.distance.mm();
                let allowed = reach + acc + landing(n.member);
                if d > allowed {
                    if n.exact {
                        side.past += 1;
                    } else {
                        side.bounded += 1;
                    }
                }
                let here = Worst {
                    distance: d,
                    exact: n.exact,
                    allowed,
                    on,
                    at: p,
                };
                if n.exact && d > allowed && d - allowed > past_excess {
                    past_excess = d - allowed;
                    side.worst_past = Some(here.clone());
                }
                if d - allowed > worst_excess {
                    worst_excess = d - allowed;
                    side.worst = Some(here);
                }
                if let (Some(f), Entity::Face(g)) = (face, n.member) {
                    side.faces.entry(f.raw()).or_default().insert(g.raw());
                }
            }
            Ok(None) | Err(_) => side.unmeasured += 1,
        }
    }
    side
}

/// A sample's JSON: distance, exact, allowed, on, at.
fn worst_json(w: &Worst) -> Json {
    Json::obj()
        .with("distance", w.distance)
        .with("exact", w.exact)
        .with("allowed", w.allowed)
        .with("on", w.on.as_str())
        .with(
            "at",
            vec![Json::from(w.at.x), Json::from(w.at.y), Json::from(w.at.z)],
        )
}

/// `a` and `b` compared by sampled distances both ways (module docs).
#[must_use]
pub fn deviation(a: &Brep, b: &Brep) -> Deviation {
    let reach = resolution(a) + resolution(b);
    let mut budget = Budget::new(WORK);
    let stop = Stop::new();
    let sides = [
        measure(a, b, reach, &mut budget, &stop),
        measure(b, a, reach, &mut budget, &stop),
    ];
    let verdict = if sides.iter().any(|s| s.past > 0) {
        Verdict::Differ
    } else if sides
        .iter()
        .any(|s| s.unmeasured > 0 || s.bounded > 0 || !s.unsampled.is_empty() || s.samples == 0)
    {
        Verdict::Undecided
    } else {
        Verdict::Same
    };
    Deviation {
        verdict,
        reach,
        sides,
    }
}
