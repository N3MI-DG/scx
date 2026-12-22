// Written for solidcorex. Apache-2.0.
//! A net edit's moved faces against the rest of the body (rows PF5257, PF6870): a point of a
//! face moved through another face leaves a body that passes through itself, which bounds no
//! solid. The pin runs its solid check on the edit's result (`surface_cvs::stays_solid`) and
//! refuses a solid that no longer passes it, kinks allowed. So does this, by scx's check of
//! what the edit could have changed ([`stays_solid`]), after two faults of the moved records
//! that no body can be written with, each asked against the body as it was:
//!
//! 1. **Vertices** ([`vertices_apart`]): a moved vertex comes within the zone of another it
//!    was apart from (a box's top corner moved down onto the bottom's: the edge between them
//!    is no edge). Asked before that edge is given its line.
//! 2. **Loops** ([`loops_hold`]): a planar face whose edges moved no longer bounds a region
//!    of its plane, its loops crossing or touching themselves or each other or a hole left
//!    outside (the side of a box whose top corner has passed its bottom one). Exact, in the
//!    plane; asked on the draft, since a loop that crosses itself has no side to finish.
//!
//! A refusal needs the fault proved and the body before proved free of it; what is not settled
//! leaves the body standing, owing [`Owed::EditPairs`].

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Draft, Entity, FaceId, VertexId};
use scx_check::{CheckError, Finding, Scope, Undecided, Why, check, check_since, orders_since};
use scx_curve::{CurveError, ShapeTest};
use scx_num::budget::{Budget, Exhausted};
use scx_num::cert::Owed;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_planar::{PlanarError, Region, Segment};
use scx_surface::Flaw;

use super::NetRefusal;
use crate::error::LocalError;
use crate::loops::{draft_region_loops, loops_apart, plane_region_spans};
use crate::replace::LOOP_BOX_PAD;

/// Refuses a vertex of `shifted` (each with its new place) that comes within `tol` of a
/// vertex it was farther from in `body`.
// perf: every vertex of the body against each shifted one, a distance each (PF5257).
pub(super) fn vertices_apart(
    body: &Brep,
    shifted: &BTreeMap<VertexId, [f64; 3]>,
    tol: f64,
) -> Result<(), LocalError> {
    let now = |v: VertexId, was: Point3| shifted.get(&v).map_or(was, |&p| Point3::from_array(p));
    for &vertex in shifted.keys() {
        let Some(was) = body.vertex(vertex).map(scx_brep::Vertex::point) else {
            continue;
        };
        let at = now(vertex, was);
        for o in body.vertices() {
            let (other, stood) = (o.id(), o.point());
            if other != vertex && at.distance(now(other, stood)) <= tol && was.distance(stood) > tol
            {
                return Err(NetRefusal::VerticesMeet { vertex, other }.into());
            }
        }
    }
    Ok(())
}

/// Whether plane loops `loops` (outer first) bound a region: `None` where that is not read.
fn bound_region(loops: Option<Vec<Vec<Segment>>>, res: Resolution) -> Option<bool> {
    let mut loops = loops.filter(|l| !l.is_empty())?;
    if loops_apart(&loops, LOOP_BOX_PAD * res.zone().mm()) {
        return Some(true);
    }
    let outer = loops.remove(0);
    match Region::new(outer, loops, res) {
        Ok(_) => Some(true),
        Err(
            PlanarError::Crossing { .. }
            | PlanarError::Touching { .. }
            | PlanarError::HoleOutside { .. }
            | PlanarError::HoleInHole { .. },
        ) => Some(false),
        Err(_) => None,
    }
}

/// Refuses a planar face of `faces` whose loops bounded a region of its plane in `body` and
/// bound none on `draft`; owes a face whose loops bound none now where whether they did before
/// is not read. A face with an edge the plane's segments do not read (a rational spline, one of
/// degree above 3) is not judged here: the moved face the edge bounds is asked by
/// [`stays_solid`].
pub(super) fn loops_hold(
    body: &Brep,
    draft: &Draft,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    let res = body.resolution();
    for &face in faces {
        if bound_region(draft.face(face).and_then(draft_region_loops), res) != Some(false) {
            continue;
        }
        match bound_region(body.face(face).and_then(plane_region_spans), res) {
            Some(true) => return Err(NetRefusal::LoopsCross { face }.into()),
            Some(false) => {}
            None => cx.scratch.owe(Owed::EditPairs, None),
        }
    }
    Ok(())
}

/// Whether the check's `f` is a kink: a face creased across a knot of its net, or an edge's
/// curve kinked at one, a shape a control-point edit makes and a solid may have (the pin's
/// `KINKS`).
const fn is_kink(f: &Finding) -> bool {
    matches!(
        f,
        Finding::SurfaceFlaw {
            flaw: Flaw::Crease { .. },
            ..
        } | Finding::CurveShape {
            test: ShapeTest::Kink,
            ..
        }
    )
}

/// The refusal for the check's fault `f`.
fn refusal(f: &Finding) -> NetRefusal {
    match *f {
        Finding::FacesCross { a, b, .. } => NetRefusal::FacesCross { face: a, other: b },
        Finding::RadialOrder { edge, .. } => NetRefusal::EdgeCrossed { edge },
        Finding::FaceFolds { face, .. }
        | Finding::SurfaceFlaw {
            face,
            flaw: Flaw::Folds,
            ..
        } => NetRefusal::FaceFolds { face },
        ref other => NetRefusal::Unsound {
            at: other.sites().0,
        },
    }
}

/// Whether the budget cut the question `u` short, of those a moved face's shape bears on.
const fn cut(u: &Undecided) -> bool {
    matches!(
        u,
        Undecided::FacesCross {
            why: Why::Exhausted,
            ..
        } | Undecided::RadialOrder {
            why: Why::Exhausted,
            ..
        } | Undecided::LoopsCross {
            why: Why::Exhausted,
            ..
        }
    )
}

/// The error for a check cut short.
fn cut_short(e: CheckError) -> LocalError {
    match e {
        CheckError::Exhausted { limit } => spent(limit),
        _ => LocalError::Stopped,
    }
}

/// The error for work past `limit`.
fn spent(limit: u64) -> LocalError {
    CurveError::Exhausted(Exhausted { limit }).into()
}

/// Refuses `made`, the edit's result, where `body` was a solid that passes the full check and
/// `made` is one no more, naming the first fault: the check's questions
/// ([`scx_check::check_since`]), the gaps and the face pairs asked only of what the edit could
/// have changed, and the faces' order round each edge it changed certified in every mode
/// ([`scx_check::orders_since`]). A kink ([`is_kink`]) is no fault. A body that is no solid, or that failed
/// before, is not judged, as the pin judges none. Two faces that only touch pass, as in the
/// pin. A question about a face of the edit that is not settled leaves the body standing, owing
/// [`Owed::EditPairs`]; one the budget cut short ends the edit as out of work. The work is
/// charged to `budget`, the edit's.
// perf: a check of the result for each net edit of a solid (PF5257, PF6870), as the pin runs
// two, of the body and of its result; the body's own only where the result has a fault.
pub(super) fn stays_solid(
    body: &Brep,
    made: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    if !body.regions().any(scx_brep::Region::is_solid) {
        return Ok(());
    }
    let limit = budget.remaining();
    let mut found = cx
        .metered(budget, |cx| {
            check_since(made, body, &[], cx, Scope::Feature)
        })
        .map_err(cut_short)?;
    if !cx.proves() {
        // The check read each edge's order at one point; a face pushed past its edge partway
        // along is out of order elsewhere on it.
        let (list, open) = cx
            .metered(budget, |cx| orders_since(made, body, cx))
            .map_err(cut_short)?;
        found.list.extend(list);
        found.undecided.extend(open);
    }
    if let Some(&fault) = found.list.iter().find(|f| !is_kink(f)) {
        let before = cx
            .metered(budget, |cx| check(body, cx, Scope::Full))
            .map_err(cut_short)?;
        if before.list.iter().all(is_kink) {
            return Err(refusal(&fault).into());
        }
        return Ok(());
    }
    if found.undecided.iter().any(cut) || budget.remaining() == 0 {
        return Err(spent(limit));
    }
    // The check owes each face of a pair it could not settle, and each of a pair of two faces
    // the edit left as they were: only the first are the edit's.
    let touched: BTreeSet<FaceId> = scx_check::faces_since(made, body).into_iter().collect();
    let owed = found.unchecked.iter().any(|(at, owed)| {
        *owed == Owed::CrossPairs && matches!(at, Entity::Face(f) if touched.contains(f))
    });
    if owed || !found.undecided.is_empty() {
        cx.scratch.owe(Owed::EditPairs, None);
    }
    Ok(())
}
