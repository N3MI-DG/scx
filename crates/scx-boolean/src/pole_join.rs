// Written for solidcorex. Apache-2.0.
//! Two vertices, one of each operand, held at one place of a section (PF3559, PF3560).
//!
//! The stage-3 merge joins contacts within reach of each other ([`crate::points`]); a curve
//! of stage 4 is no contact, so two vertices a little past the reach of each other stay two
//! points even where a section passes within reach of both at one place. Two balls a hair
//! apart (centres `1.2e-5` apart along a line through their poles): the crossing circle
//! passes `0.6e-5` from each of the four poles, and both poles of a side cut it at the same
//! parameter. Cut apart, each half of the circle ran from one ball's pole to the other's;
//! the fans at the poles could not close (`imprint_loops`), or the pieces joined the wrong
//! cells (a whole ball for the intersection). The curve's point there is within reach of
//! both vertices, so the two are one place, as two contacts within reach of a third are
//! one merged point: the pin's proto vertex holds both points' classifications there
//! (`find_proto_vertex_holding`, `find_or_create_proto_vertex_crossing`).
//!
//! [`find`] reads each section's sorted cuts for such pairs; [`apply`] joins each pair into
//! one merged point for the next pass of stage 4 (`faceface::stage`), which then cuts the
//! curve once there. The joined point stands at the midpoint of the two vertices, its gap
//! the members' spread from it; `a`'s vertex moves there and records it
//! (`imprint::Build::vertices`). The spread is capped at twice the reach, the merge's cap
//! (clause (f) of Brett's 12-10 sub-resolution ruling), else `SpreadPastCoincidence`.

use scx_brep::{Entity, FaceId};
use scx_curve::Curve;
use scx_num::vector3d::Point3;

use crate::error::{BooleanDefect, BooleanError, BooleanRefusal};
use crate::geom::Side;
use crate::points::Point;

/// A pair of points to join: the index of the one anchored at `a`'s vertex, then of `b`'s,
/// the faces of the section that found it, and its reach.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Join {
    /// The points, `a`'s first.
    pub(crate) points: [usize; 2],
    /// The section's faces.
    pub(crate) faces: [FaceId; 2],
    /// The reach the section holds the two within.
    pub(crate) reach: f64,
}

/// The pairs among `cuts` (sorted by parameter, each a point of `found`, else of the
/// pass's own points) of points anchored at vertices of opposite operands, each within
/// `reach` plus its gap of the curve's point at the other's cut, into `out`. Only points
/// of `found` are joined: a point made in this pass has no vertex.
// perf: one pass over the adjacent cuts; two curve points per adjacent pair of points
// anchored at opposite operands' vertices, none elsewhere.
pub(crate) fn find(
    found: &[Point],
    curve: &Curve,
    cuts: &[(f64, usize)],
    closed: bool,
    reach: f64,
    faces: [FaceId; 2],
    out: &mut Vec<Join>,
) {
    let n = cuts.len();
    let pairs = if closed && n > 2 {
        n
    } else {
        n.saturating_sub(1)
    };
    for k in 0..pairs {
        let (Some(&(t, i)), Some(&(u, j))) = (cuts.get(k), cuts.get((k + 1) % n)) else {
            continue;
        };
        let (Some(p), Some(q)) = (found.get(i), found.get(j)) else {
            continue;
        };
        let (ia, ib, ta, tb) = match (p.anchor, q.anchor) {
            (Some((Side::A, _)), Some((Side::B, _))) => (i, j, t, u),
            (Some((Side::B, _)), Some((Side::A, _))) => (j, i, u, t),
            _ => continue,
        };
        let (Some(pa), Some(pb)) = (found.get(ia), found.get(ib)) else {
            continue;
        };
        let held = |by: &Point, at: f64| curve.point(at).distance(by.at) <= reach + by.gap;
        if held(pb, ta) && held(pa, tb) {
            let join = Join {
                points: [ia, ib],
                faces,
                reach,
            };
            if !out.iter().any(|o| o.points == join.points) {
                out.push(join);
            }
        }
    }
}

/// Joins each pair of `joins` into one point of `points`, the `b` point removed. A point in
/// two pairs would hold two vertices of one operand, which no merged point does: the
/// section's defect. Two vertices past twice the pair's reach of each other are no one
/// place (`SpreadPastCoincidence`).
pub(crate) fn apply(points: &mut Vec<Point>, joins: &[Join]) -> Result<(), BooleanError> {
    let loose = |j: &Join| BooleanError::Defect(BooleanDefect::LooseSection { faces: j.faces });
    for (k, j) in joins.iter().enumerate() {
        let twice = joins
            .iter()
            .skip(k + 1)
            .any(|o| o.points.iter().any(|i| j.points.contains(i)));
        if twice {
            return Err(loose(j));
        }
    }
    for j in joins {
        let [ia, ib] = j.points;
        let (Some(pa), Some(pb)) = (points.get(ia), points.get(ib)) else {
            return Err(loose(j));
        };
        let (Some((Side::A, va)), Some((Side::B, vb))) = (pa.anchor, pb.anchor) else {
            return Err(loose(j));
        };
        if pa.at.distance(pb.at) > 2.0 * j.reach {
            return Err(BooleanError::Refused(
                BooleanRefusal::SpreadPastCoincidence {
                    at: [
                        (Side::A.operand(), Entity::Vertex(va)),
                        (Side::B.operand(), Entity::Vertex(vb)),
                    ],
                },
            ));
        }
        let mid = Point3::new(
            f64::midpoint(pa.at.x, pb.at.x),
            f64::midpoint(pa.at.y, pb.at.y),
            f64::midpoint(pa.at.z, pb.at.z),
        );
        let gap = (pa.gap + pa.at.distance(mid)).max(pb.gap + pb.at.distance(mid));
        // Each side is its vertex there, with what passes through it: where `a`'s vertex
        // lies on `b`'s face or edge, `b`'s vertex stands for that place (and so the other
        // way), so each side's entities are its own point's.
        let on = [pa.on[0].clone(), pb.on[1].clone()];
        let tangent = pa.tangent || pb.tangent;
        if let Some(p) = points.get_mut(ia) {
            p.at = mid;
            p.gap = gap;
            p.on = on;
            p.tangent = tangent;
        }
    }
    let mut gone: Vec<usize> = joins.iter().map(|j| j.points[1]).collect();
    gone.sort_unstable();
    for &i in gone.iter().rev() {
        if i < points.len() {
            points.remove(i);
        }
    }
    Ok(())
}
