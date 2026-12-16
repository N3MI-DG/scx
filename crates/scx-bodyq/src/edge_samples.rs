// Written for solidcorex. Apache-2.0.
//! Points along an edge by halving (the pin's `eval::query::Query::edge_points`, row PF4731):
//! the edge's ends, and between them as many points as keep its curve within a sag of the chord
//! between two neighbours and turning less than a twentieth of a turn from one to the next. A
//! sample, not a bound: each piece is judged by its middle point and the tangents at its ends.
//!
//! This is what a caller that puts a curve through an edge's points reads (SolidCraft's sheet
//! shadows, where the curve through them is the cut's outline): the turning bound keeps a small
//! circle or ellipse on a large body in at least twenty pieces however large the sag, where a
//! chord bound alone leaves it in a handful.

use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::Approach;

use crate::error::{BodyqError, BodyqRefusal};

/// Most points [`edge_samples`] gives one edge (the pin's `MAX_EDGE_POINTS`).
pub const EDGE_SAMPLES_MAX: usize = 4096;

/// Most halvings of one piece of an edge (the pin's `MAX_DEPTH`).
const MAX_DEPTH: u32 = 16;

/// The least sag the halving reads (the pin's `sag.max(1e-12)`): a sag of zero halves every
/// piece to the depth limit, as the pin's does.
const LEAST_SAG: f64 = 1e-12;

/// The points of edge `edge` from its start to its end, each with its curve parameter: the
/// curve's points at the ends of the edge's interval, and between them the ends of the pieces
/// the interval is halved into until each piece's middle point lies within `sag` of its chord
/// and the curve's tangent turns less than a twentieth of a turn over it (a piece no longer
/// than `sag` is halved once more). A straight line is its two ends. At most
/// [`EDGE_SAMPLES_MAX`] points; no piece is halved more than sixteen times.
///
/// The pin's `Query::edge_points`, halving for halving: the same parameters, in order. One unit
/// of work per halving.
///
/// # Errors
///
/// Refused for an edge the body does not have, a collapsed edge, or a `sag` that is not finite
/// or is negative; Exhausted or Cancelled.
pub fn edge_samples(
    body: &Brep,
    edge: EdgeId,
    sag: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, Point3)>, BodyqError> {
    let sag = sag.mm();
    if !(sag.is_finite() && sag >= 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let e = body
        .edge(edge)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: scx_brep::Entity::Edge(edge),
        }))?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(BodyqError::Refused(BodyqRefusal::Collapsed { edge }));
    };
    let (t0, t1) = (interval.min(), interval.max());
    let (p0, p1) = (curve.point(t0), curve.point(t1));
    if matches!(curve, Curve::Line(_)) {
        return Ok(vec![(t0, p0), (t1, p1)]);
    }
    let sag = sag.max(LEAST_SAG);
    let turn = scx_num::fmath::cos(core::f64::consts::TAU / 20.0);
    let unit_tangent =
        |t: f64| -> Option<UnitVec3> { curve.jet::<1>(t, Approach::Above).d[0].normalized() };
    let mut out = vec![(t0, p0)];
    // Pieces still to look at; the last pushed is looked at first, so pushing the right half
    // before the left keeps the output in order.
    let mut todo = vec![(t0, p0, t1, p1, 0u32)];
    while let Some((a, pa, b, pb, depth)) = todo.pop() {
        stop.check()?;
        budget.charge(1)?;
        let m = 0.5 * (a + b);
        let pm = curve.point(m);
        let chord = pb - pa;
        let off = if chord.length() > 0.0 {
            (pm - pa).cross(chord).length() / chord.length()
        } else {
            pm.distance(pa)
        };
        // A tangent of no length (a cusp or a degenerate net) counts as turning, as the pin's
        // `normalized` giving none does.
        let bent = match (unit_tangent(a), unit_tangent(b)) {
            (Some(x), Some(y)) => x.as_vec().dot(y.as_vec()) < turn,
            _ => true,
        };
        if (off > sag || bent || (depth == 0 && pa.distance(pb) <= sag))
            && depth < MAX_DEPTH
            && out.len() + todo.len() < EDGE_SAMPLES_MAX
        {
            todo.push((m, pm, b, pb, depth + 1));
            todo.push((a, pa, m, pm, depth + 1));
        } else {
            out.push((b, pb));
        }
    }
    Ok(out)
}
