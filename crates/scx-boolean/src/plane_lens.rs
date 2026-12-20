// Written for solidcorex. Apache-2.0.
//! A circle edge crossing a line edge in its own plane under the resolution (PF6068).
//!
//! A cylinder standing on a block's top with its end rim tangent to the top's edge line,
//! moved `d` towards the block: the rim crosses the edge line twice, `2 (2 r d)^(1/2)` apart
//! (`2.8e-3` at `r` 1, `d` 1e-6), and the cylinder's end cap lies on the top over the lens
//! between the rim and the line, `d` wide. Stage 3 reads the rim's tangent hit on the line
//! as one merged point (the line reads the wall as touched, PF3258), so the result is the
//! exact touch's: two solids sharing one vertex at the rim's nearest point to the line, as
//! the pin builds it (9 faces, 17 edges, 11 vertices for `d` from 1e-12 to 1e-6). The lens is
//! the two solids' only contact, a strip of shared face thinner than the resolution: under
//! the 12-12 point-touch rulings it is classed by its depth `d`, an exact touch within what
//! the operands cannot tell apart ([`crate::points::own_accuracies`]) and gone past that
//! (named and recorded, [`FaceFace::dips`]). Either way the vertex stands for it, so its gap
//! holds the lens: the farthest of the two crossings and the rim's apex from the point. Before
//! the point held only half the lens's depth, and the Full check found the cap lying on the
//! top beside the vertex (`ShellsTouch`).
//!
//! Only the lens two coplanar faces share, the circle's on its side of the line and the
//! line's on the circle's: the cap (the circle's planar face, covering the circle's inside
//! by the apex) and the top (the line's planar face, covering the apex's side of the line),
//! their outward sides opposite, so each solid lies on its own side of the shared plane. Faces
//! outward the same way overlap in a volume of the lens's width, a crossing other stages read.
//! The removal is named only where the selection unites the two (a union): an operation that
//! keeps the operands apart loses nothing of zero volume.

use scx_brep::{EdgeId, EdgeShape, Face, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::contact::On;
use crate::error::{BooleanDefect, BooleanError};
use crate::faceface::{DipLens, outward};
use crate::geom::{Operands, Side, recorded};
use crate::points::Point;

/// The lens of each tangent merged point between a circle edge of one side and a line edge
/// of the other in the circle's plane (the module's doc): the point's gap grown to hold it,
/// and the lens returned for the build to name and record where its depth is past what the
/// operands cannot tell apart, under the resolution, and `unites`. Points another dip records
/// (`taken`) are left alone.
// perf: one pass over the merged points; per tangent point on a line and a circle edge, a
// closed-form chord, and per coplanar pair of their faces two face-containment queries.
pub(crate) fn plane_lenses(
    ops: Operands<'_>,
    points: &mut [Point],
    taken: &[DipLens],
    unites: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<DipLens>, BooleanError> {
    let zone = ops.a.resolution().zone().mm();
    let mut dips = Vec::new();
    for i in 0..points.len() {
        let Some(q) = points.get(i) else {
            continue;
        };
        if !q.tangent || taken.iter().any(|d| d.point == i) {
            continue;
        }
        let mut found: Option<Lens> = None;
        for side in Side::BOTH {
            let (mine, theirs) = match side {
                Side::A => (&q.on[0], &q.on[1]),
                Side::B => (&q.on[1], &q.on[0]),
            };
            for &line in &edges(mine) {
                for &circle in &edges(theirs) {
                    if let Some(l) = lens(ops, (side, line), circle, q.at, budget, stop)? {
                        found = Some(l);
                    }
                }
            }
        }
        let Some(l) = found else {
            continue;
        };
        // The lens is one place only within the capture distance, and only where no other
        // merged point lies in it (the crossings built apart).
        if l.by > ops.capture()
            || l.depth >= zone
            || points
                .iter()
                .enumerate()
                .any(|(j, x)| j != i && x.at.distance(q.at) <= l.by)
        {
            continue;
        }
        let Some(q) = points.get_mut(i) else {
            continue;
        };
        q.gap = q.gap.max(l.by);
        q.banded = true;
        if unites && l.depth > l.own {
            dips.push(DipLens {
                point: i,
                faces: l.faces,
                at: q.at,
                gap: q.gap,
            });
        }
    }
    Ok(dips)
}

/// A lens [`lens`] read.
struct Lens {
    /// The farthest the lens stands from the point.
    by: f64,
    /// Its depth, the circle's reach past the line.
    depth: f64,
    /// What the operands cannot tell apart there.
    own: f64,
    /// The pair of faces sharing it: `a`'s, then `b`'s.
    faces: [FaceId; 2],
}

/// The edges among `on`.
fn edges(on: &[On]) -> Vec<EdgeId> {
    on.iter()
        .filter_map(|o| match *o {
            On::Edge { edge, .. } => Some(edge),
            On::Vertex(_) | On::Face { .. } => None,
        })
        .collect()
}

/// The lens between the line edge `line` of `side` and the circle edge `circle` of the other
/// side about the point `at`, where they lie in one plane, two of their planar faces on it
/// share the lens and stand outward opposite ways (the module's doc); `None` otherwise.
fn lens(
    ops: Operands<'_>,
    (side, line): (Side, EdgeId),
    circle: EdgeId,
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Lens>, BooleanError> {
    let (lb, cb) = (ops.of(side), ops.of(side.other()));
    let (Some(le), Some(ce)) = (lb.edge(line), cb.edge(circle)) else {
        return Ok(None);
    };
    let (
        EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        },
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        },
    ) = (le.shape(), ce.shape())
    else {
        return Ok(None);
    };
    let reach = ops.coincidence(recorded(le.accuracy()), recorded(ce.accuracy()));
    let (centre, n, r) = (c.frame().origin(), c.frame().z().as_vec(), c.radius().mm());
    // The line in the circle's plane, within the reach of it where it meets the circle.
    let Some(u) = l
        .direction()
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    let o = l.origin();
    let off = |p: Point3| (p - centre).dot(n);
    let Some(u) = (u - n * u.dot(n))
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(None);
    };
    let o = o - n * off(o);
    let foot = o + u * (centre - o).dot(u);
    let to_apex = foot - centre;
    let h = to_apex.length();
    let depth = r - h;
    if !(depth > 0.0 && h > 0.0) {
        return Ok(None);
    }
    let Some(w) = to_apex.normalized().map(scx_num::math::UnitVec3::as_vec) else {
        return Ok(None);
    };
    let half = (r * r - h * h).sqrt();
    let ends = [foot + u * half, foot - u * half];
    let line_at = |p: Point3| {
        let t = (p - l.origin()).dot(l.direction()) / l.direction().dot(l.direction());
        l.point(t)
    };
    if ends.iter().any(|&x| off(line_at(x)).abs() > reach) {
        return Ok(None);
    }
    let apex = centre + w * r;
    let by = ends
        .iter()
        .chain([&apex])
        .fold(0.0_f64, |m, &x| m.max(x.distance(at)));
    // Each edge's planar face on the circle's plane.
    let on_plane = |fc: Face<'_>| match fc.surface() {
        Surface::Plane(p) => {
            let pn = p.frame().z().as_vec();
            (pn.cross(n).length() * r <= reach
                && (p.frame().origin() - centre).dot(pn).abs() <= reach)
                .then(|| outward(fc, p))
                .flatten()
        }
        _ => None,
    };
    let step = (4.0 * reach).min(0.5 * r);
    for cf in ce.fins().filter_map(|f| cb.face(f.face)) {
        let Some(cn) = on_plane(cf) else {
            continue;
        };
        for lf in le.fins().filter_map(|f| lb.face(f.face)) {
            let Some(ln) = on_plane(lf) else {
                continue;
            };
            if cn.dot(ln) >= 0.0 {
                continue;
            }
            let query = |e: scx_bodyq::BodyqError| match e {
                scx_bodyq::BodyqError::Exhausted { limit } => BooleanError::Exhausted { limit },
                scx_bodyq::BodyqError::Cancelled => BooleanError::Cancelled,
                e => BooleanError::Defect(BooleanDefect::Query(e)),
            };
            let cap = scx_bodyq::face_contains(cb, cf.id(), apex - w * step, budget, stop)
                .map_err(query)?;
            let top = scx_bodyq::face_contains(lb, lf.id(), foot + w * step, budget, stop)
                .map_err(query)?;
            if !(cap && top) {
                continue;
            }
            let own = crate::points::own_accuracies(ops, side.other(), ce, None, lf, at, by);
            let faces = match side {
                Side::A => [lf.id(), cf.id()],
                Side::B => [cf.id(), lf.id()],
            };
            return Ok(Some(Lens {
                by,
                depth,
                own,
                faces,
            }));
        }
    }
    Ok(None)
}
