// Written for solidcorex. Apache-2.0.
//! The corner Roll-over at a notch (row `PF5493`; the pin's #23148,
//! `rollover::classify_roll_over` with `RollOverKind::Notch` and `RollOverKind::EndToEndNotch`):
//! a vertex of four edges where a convex round `B1` and a concave round `B2` are cut from one
//! plane face `T`, the unasked seam between `B1`'s other face `F1` and the face `F3` beyond it
//! is sharp and concave, and the edge beyond it, between `B2`'s other face `E` and `F3`, sharp
//! and convex. A rib whose slope starts on a block's edge has one at the slope's foot.
//!
//! Two passes build it ([`super::cusp::roll`]), `B1` first, as at a cusp or a ledge:
//!
//! - where the two edges meet at an angle, `B1` ends on `E`, and what is left of `B2` with
//!   `B1`'s end arc on `E` is one concave chain. Its ball rolls over `B1` down to the seam.
//!   There is no cliff, so nothing overflows. [`chain_rolls_over`] holds the chain to that
//!   shape before the second pass is drawn;
//! - where the two edges run on into each other, `B1` ends on `F3`, and `B2` alone is rounded
//!   to `F3` and meets it end to end.
//!
//! The pin tries this Roll-over once its one call has refused the corner. Here the corner is
//! read from the plan and its routes, before either round is drawn.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::fmath;

use super::cusp::{RollKind, RollOver, is_concave};
use crate::corner::{CornerEvent, CornerRoute};
use crate::retried::Retried;
use crate::{BlendAsk, InsertError, Plan};

/// The notches of `plan`'s corners the routed path refuses as a Mixed corner of rounds
/// ([`InsertError::MixedOfFourEdges`]) or for their rails ([`CornerRoute::RailsCross`]): a [`crate::corner::MixedRing`] of four edges whose
/// seam is sharp and concave at the vertex and whose edge beyond is sharp and convex (the
/// module docs). Work: the ring's topology, two edges' faces read at the vertex, and their
/// bends.
///
/// # Errors
///
/// A spent budget or a stop while the ring's faces are read.
pub(crate) fn notches(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Vec<RollOver>>, InsertError> {
    let (mut found, mut retried) = (Vec::new(), None);
    for corner in plan.corners() {
        let v = corner.vertex();
        // where the two edges run on into each other their rails on `T` cross, or do not meet
        let refused = routes.iter().any(|(at, r)| {
            *at == v
                && matches!(
                    r,
                    CornerRoute::RailsCross { .. } | CornerRoute::Built(CornerEvent::Mixed)
                )
        });
        if !refused {
            continue;
        }
        let Some(ring) = crate::corner::mixed_ring(body, plan, asks, corner) else {
            continue;
        };
        let Some(beyond) = ring.beyond else {
            continue;
        };
        if crate::corner::smooth_at(body, ring.seam, v, budget, stop)?.owing(&mut retried)
            || crate::corner::smooth_at(body, beyond, v, budget, stop)?.owing(&mut retried)
            || !is_concave(body, ring.seam, 0.0, budget, stop)?
            || is_concave(body, beyond, 0.0, budget, stop)?
        {
            continue;
        }
        found.push(RollOver {
            vertex: v,
            convex: ring.convex,
            concave: ring.concave,
            kind: if runs_on(body, ring.convex, ring.concave, v) {
                RollKind::EndToEnd
            } else {
                RollKind::Notch
            },
        });
    }
    Ok(Retried {
        value: found,
        retried,
    })
}

/// Whether open edges `a` and `b` run on into each other at `v`: they leave it in opposite
/// directions, along one line within [`PARALLEL_ANGLE_RAD`] (the pin's `continues_g1`).
fn runs_on(body: &Brep, a: EdgeId, b: EdgeId, v: VertexId) -> bool {
    let leave = |e: EdgeId| {
        let edge = body.edge(e)?;
        (edge.start().id() != edge.end().id())
            .then(|| crate::runout::leaving(body, e, v))
            .flatten()
    };
    let (Some(p), Some(q)) = (leave(a), leave(b)) else {
        return false;
    };
    p.dot(q) < 0.0 && p.cross(q).length() <= fmath::sin(PARALLEL_ANGLE_RAD)
}

/// The end of `pieces` (what the first pass left of `corner`'s `B2`, on `at`) on the corner's
/// side of `B2`'s edge on `body`: the piece and its vertex there. The pieces lie on the edge's
/// own curve, so the end is the one whose parameter is nearest the corner's. `None` where
/// there is no piece, or one is on another curve or closed.
fn corner_end(
    body: &Brep,
    corner: &RollOver,
    at: &Brep,
    pieces: &[EdgeId],
) -> Option<(EdgeId, VertexId)> {
    let whole = body.edge(corner.concave)?;
    let EdgeShape::Curve { curve, interval } = whole.shape() else {
        return None;
    };
    let from_start = whole.start().id() == corner.vertex;
    if whole.start().id() == whole.end().id() || !(from_start || whole.end().id() == corner.vertex)
    {
        return None;
    }
    let mut best: Option<(f64, EdgeId, VertexId)> = None;
    for &id in pieces {
        let piece = at.edge(id)?;
        let EdgeShape::Curve {
            curve: own,
            interval: over,
        } = piece.shape()
        else {
            return None;
        };
        if own != curve || piece.start().id() == piece.end().id() {
            return None;
        }
        let (off, vertex) = if from_start {
            (over.min() - interval.min(), piece.start().id())
        } else {
            (interval.max() - over.max(), piece.end().id())
        };
        if best.is_none_or(|(d, ..)| off < d) {
            best = Some((off, id, vertex));
        }
    }
    best.map(|(_, id, vertex)| (id, vertex))
}

/// Whether the second pass's concave `chain` on `at` (grown from `remnants` by
/// `concave_chain`) rolls over `B1` at the [`RollKind::Notch`] `corner` of `body`, whose `B2`
/// is left as `pieces` (the pin's `notch_chain_rolls_over`):
///
/// - from the end of `pieces` at the corner the chain runs on into at least one arc that is no
///   remnant, `B1`'s end arc on `E`. Without one `B1` ended on `F3`, and `B2` would be capped
///   against `F3` run on past its edge;
/// - every end of those arcs where the chain stops holds an edge of `B1`'s face, not on `E`,
///   whose faces are smooth there. Where `B1` took the whole of `F1` there is none, and the
///   round's end would cut through the overhang.
///
/// Work: each edge of the chain once, with the edges at its ends.
///
/// # Errors
///
/// A spent budget or a stop while faces are read at an end.
#[allow(clippy::too_many_arguments)] // two bodies, the corner, its pieces and the chain
pub(crate) fn chain_rolls_over(
    body: &Brep,
    corner: &RollOver,
    at: &Brep,
    pieces: &[EdgeId],
    remnants: &[EdgeId],
    chain: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, InsertError> {
    let mut retried = None;
    let Some((piece, from)) = corner_end(body, corner, at, pieces) else {
        return Ok(Retried::clean(false));
    };
    let faces = |e: EdgeId| -> Vec<FaceId> {
        at.edge(e)
            .into_iter()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect()
    };
    let mut beside: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &e in chain {
        let Some(edge) = at.edge(e) else {
            return Ok(Retried::clean(false));
        };
        for v in BTreeSet::from(edge.ends()) {
            beside.entry(v).or_default().push(e);
        }
    }
    // the arcs the chain runs on into from the corner's end: each with the face it shares with
    // the edge before it (`E`) and its other one (`B1`)
    let own = faces(piece);
    let mut arcs: Vec<(EdgeId, FaceId, FaceId)> = Vec::new();
    let mut next = vec![(piece, from, None)];
    while let Some((e, v, end_face)) = next.pop() {
        for &arc in beside.get(&v).into_iter().flatten() {
            if arc == e
                || remnants.contains(&arc)
                || arcs.iter().any(|(a, ..)| *a == arc)
                || !runs_on(at, e, arc, v)
            {
                continue;
            }
            let on_end = |f: FaceId| end_face.map_or_else(|| own.contains(&f), |g| f == g);
            let (on_e, on_b1) = match *faces(arc).as_slice() {
                [f, g] if on_end(f) && !on_end(g) => (f, g),
                [f, g] if on_end(g) && !on_end(f) => (g, f),
                _ => return Ok(Retried::clean(false)),
            };
            arcs.push((arc, on_e, on_b1));
            let ends = at.edge(arc).map(scx_brep::Edge::ends);
            next.extend(ends.into_iter().flatten().map(|w| (arc, w, Some(on_e))));
        }
    }
    if arcs.is_empty() {
        return Ok(Retried::clean(false));
    }
    for (arc, on_e, on_b1) in arcs {
        for w in at.edge(arc).into_iter().flat_map(scx_brep::Edge::ends) {
            let goes_on = beside
                .get(&w)
                .into_iter()
                .flatten()
                .any(|&o| o != arc && runs_on(at, arc, o, w));
            if goes_on {
                continue;
            }
            let mut smooth = false;
            let Some(end) = at.vertex(w) else {
                continue;
            };
            for x in end.edges() {
                let of = faces(x.id());
                if x.id() == arc
                    || x.start().id() == x.end().id()
                    || !of.contains(&on_b1)
                    || of.contains(&on_e)
                {
                    continue;
                }
                let sin = fmath::sin(PARALLEL_ANGLE_RAD);
                smooth = crate::corner::tangent_within(at, x.id(), w, sin, budget, stop)
                    .map_err(|e| match e {
                        crate::TraceError::Exhausted(x) => InsertError::from(x),
                        _ => InsertError::Stopped,
                    })?
                    .owing(&mut retried);
                if smooth {
                    break;
                }
            }
            if !smooth {
                return Ok(Retried {
                    value: false,
                    retried,
                });
            }
        }
    }
    Ok(Retried {
        value: true,
        retried,
    })
}
