// Written for solidcorex. Apache-2.0.
//! [`face_point_clear_of_edges`]: a point of a face near a pick that keeps clear of the face's
//! edges, so a pick there finds the face alone (the pin's
//! `query::api_queries::face_point_clear_of_edges`, solidcore #33410; SolidCraft's name lookup
//! places a found face's pick point with it).
//!
//! | pin | here |
//! |---|---|
//! | the face's edges but its seams (`face_edges`, `vertex::is_seam_edge`: one face use runs along the edge twice) | the face's uses' edges but those the face uses twice |
//! | `closest_to_members(.., [face], [], Probe::Point)` (drop onto the face) | [`closest_to_point`] on the face |
//! | `closest_to_members(.., [], edges, Probe::Point)` (clearance and its edge point) | [`closest_to_point`] on the edges |
//! | `face::interior_line_samples(.., 0.5)` (the middle of each interior interval of 20 constant-v then 20 constant-u lines) | [`FaceRecord::line_uvs`](scx_brep::FaceRecord::line_uvs) on the face's surface |
//! | a sample whose clearance fails is left out, unless unported or cancelled | none is left out: [`closest_to_point`] on edges fails only as Unsupported (the pin's unported), Exhausted or Cancelled, which end the query in both |
//! | `CLEAR_POINT_SHARE` (1/8 of the margin), then a double's precision | the same |
//!
//! The answer's defining property, a clearance of at least the margin, is read on the exact
//! edges at the point returned; which clear point is returned past a corner that is not square
//! is the pin's rule (toward the face's inside), not a nearest point. Past a round edge that rule lands
//! off the pick's normal to the edge (docs/12 `clear-point-past-round-edge-not-nearest`, carried
//! for parity).

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::reach::finite_point;
use crate::reads::closest_to_point;

/// How finely [`face_point_clear_of_edges`] narrows a stretch between a point too near the
/// face's edges and one clear of them while it looks for the ways into the face: to this share
/// of the margin (the pin's `CLEAR_POINT_SHARE`). The way in read there is square to the edge
/// however far past the margin the point lies, so only the answer itself is narrowed further,
/// to a double's precision.
const CLEAR_POINT_SHARE: f64 = 0.125;

/// A face and the edges it keeps clear of.
struct Query<'a> {
    body: &'a Brep,
    face: FaceId,
    edges: Vec<EdgeId>,
}

impl Query<'_> {
    /// The face's point nearest `p`.
    fn on_face(&self, p: Point3, budget: &mut Budget, stop: &Stop) -> Result<Point3, BodyqError> {
        closest_to_point(self.body, &[self.face], &[], p, budget, stop)?
            .map(|n| n.point)
            .ok_or(BodyqError::Defect(BodyqDefect::NoUvSide {
                face: self.face,
            }))
    }

    /// The distance from `p` to the face's edges and the edge point nearest it; infinite (and
    /// `p` itself) for a face with no edges but seams.
    fn clearance(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, Point3), BodyqError> {
        Ok(
            closest_to_point(self.body, &[], &self.edges, p, budget, stop)?
                .map_or((f64::INFINITY, p), |n| (n.distance.mm(), n.point)),
        )
    }

    /// The clear point nearest `outside` (not clear) on the way to `inside` (clear), the
    /// stretch halved till it is no longer than `to` (0 for a double's precision). Each halving
    /// halves the stretch on a flat face; on a curved one the drop onto the face may lengthen it
    /// again, so the halvings stop at a double's precision either way.
    fn narrow(
        &self,
        margin: f64,
        mut outside: Point3,
        mut inside: Point3,
        to: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point3, BodyqError> {
        for _ in 0..f64::MANTISSA_DIGITS {
            if outside.distance(inside) <= to {
                break;
            }
            let mid = self.on_face(outside.midpoint(inside), budget, stop)?;
            if self.clearance(mid, budget, stop)?.0 >= margin {
                inside = mid;
            } else {
                outside = mid;
            }
        }
        Ok(inside)
    }
}

/// A point of face `face` near `near` that keeps clear of the face's edges, so a pick there
/// finds the face alone: the nearest such point past a straight or smoothly curved edge or a
/// corner where two edges meet square, a clear point toward the face's inside past other
/// corners (the pin's `query::api_queries::face_point_clear_of_edges`). Clear means at least a
/// margin from every edge of the face except its seams (which run between two sides of the
/// face itself): `reach`, capped at half the clearance of the roomiest of the face's interior
/// samples (the middle of each interior run of the face's 20 constant-v and 20 constant-u
/// lines, [`FaceRecord::line_uvs`](scx_brep::FaceRecord::line_uvs)), so a face narrower than
/// twice `reach` still has room. All on the exact surface, trims and edges
/// ([`closest_to_point`]), never a tessellation.
///
/// The face's point nearest `near` when that is clear; else, from it toward the nearest clear
/// sample, each step dropped back onto the face, the stretch is halved until it is no longer
/// than an eighth of the margin, which gives a clear point `c`. The way from `c`'s nearest edge
/// point to `c` runs into the face square to that edge; the same search from the face's point
/// nearest `near` toward twice that way in from it, to a double's precision, gives the point
/// the margin in from the edge straight across from the pick (a straight or smoothly curved
/// edge). When that far point is not clear (a corner between edges), the clear point on the
/// way from it to `c` gives the second edge's way in, and the search runs from the pick along
/// both ways in, each by twice the margin the pick still lacks from its edge; when that point
/// is not clear either, the clear point on the way from the pick to `c` is the answer.
///
/// `None` when no point of the face is clear of its edges.
///
/// # Errors
///
/// Refused for a face the body does not have, a `near` that is not finite or a `reach` that
/// is not finite and positive; those of [`closest_to_point`]: Unsupported, Exhausted or
/// Cancelled.
pub fn face_point_clear_of_edges(
    body: &Brep,
    face: FaceId,
    near: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BodyqError> {
    finite_point(near)?;
    if !(reach.is_finite() && reach > 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::BadOption {
            name: "reach",
        }));
    }
    let f = body
        .face(face)
        .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(face),
        }))?;
    // The face's edges but its seams: an edge the face uses twice runs between two sides of it.
    let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for u in f.uses() {
        *uses.entry(u.edge().id()).or_default() += 1;
    }
    let edges: Vec<EdgeId> = uses
        .into_iter()
        .filter(|&(_, n)| n == 1)
        .map(|(e, _)| e)
        .collect();
    let q = Query { body, face, edges };

    let start = q.on_face(near, budget, stop)?;
    let (at_start, _) = q.clearance(start, budget, stop)?;
    if at_start >= reach {
        return Ok(Some(start));
    }
    let rec = f.record();
    let mut samples = Vec::new();
    let mut room = at_start;
    for uv in rec.line_uvs() {
        stop.check()?;
        let s = rec.surface.point(uv);
        let (c, _) = q.clearance(s, budget, stop)?;
        room = room.max(c);
        samples.push((s, c));
    }
    if room.is_nan() || room <= 0.0 {
        return Ok(None);
    }
    let margin = reach.min(0.5 * room);
    if at_start >= margin {
        return Ok(Some(start));
    }
    let Some(sample) = samples
        .iter()
        .filter(|(_, c)| *c >= margin)
        .map(|(s, _)| *s)
        .min_by(|a, b| a.distance(start).total_cmp(&b.distance(start)))
    else {
        return Ok(None);
    };
    let rough = CLEAR_POINT_SHARE * margin;
    let clear = q.narrow(margin, start, sample, rough, budget, stop)?;
    // From `clear`'s nearest edge point to it is the way into the face, square to that edge; a
    // point twice that far in from `start` is clear past a straight or smoothly curved edge, and
    // the stretch to it crosses the margin straight across from the pick.
    let (_, foot) = q.clearance(clear, budget, stop)?;
    let inward = (clear - foot) * 2.0;
    let across = q.on_face(start + inward, budget, stop)?;
    if q.clearance(across, budget, stop)?.0 >= margin {
        return q.narrow(margin, start, across, 0.0, budget, stop).map(Some);
    }
    // A corner: the point straight across lies too near a second edge. The clear point on the
    // way from it to `clear` gives that edge's way in the same way. Past a square corner the
    // nearest clear point lies, from `start`, along each way in by the margin `start` still
    // lacks from that edge (none when it is that far in already); the stretch to twice that
    // crosses the margin of both edges at once, there.
    let beside = q.narrow(margin, across, clear, rough, budget, stop)?;
    let (_, foot_beside) = q.clearance(beside, budget, stop)?;
    let lacking = |inside: Point3, edge: Point3| {
        (inside - edge).length_and_unit().map(|(_, unit)| {
            let unit = Vec3::from(unit);
            unit * (2.0 * (margin - start.distance_along(edge, unit)).max(0.0))
        })
    };
    let (Some(first), Some(second)) = (lacking(clear, foot), lacking(beside, foot_beside)) else {
        return q.narrow(margin, start, clear, 0.0, budget, stop).map(Some);
    };
    let corner = q.on_face(start + first + second, budget, stop)?;
    if q.clearance(corner, budget, stop)?.0 >= margin {
        return q.narrow(margin, start, corner, 0.0, budget, stop).map(Some);
    }
    q.narrow(margin, start, clear, 0.0, budget, stop).map(Some)
}
