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
//! The lens is taken only where it is proved to be two faces' common patch (t2's zzLC §1):
//! the cap (a planar face of the circle) and the top (a planar face of the line) lie in the
//! circle's plane within what the operands cannot tell apart, not within the coincidence (a
//! cap raised `5e-6` over the top shares nothing with it: the gap between them is PF4010's);
//! the line edge runs over both crossings and the circle edge over the arc between them
//! through its apex; each face's material lies on the other's side of its edge (one probe
//! each, past the coincidence of its edge); and no other edge of either face comes within the
//! coincidence of the box holding the lens and the probes, so each face is bounded there by
//! its edge alone and the probe's side is the lens's. Their outward sides stand opposite, so
//! each solid lies on its own side of the plane; faces outward the same way overlap in a
//! volume of the lens's width, a crossing other stages read. The circle may reach the point
//! through its seam vertex (a frame turned so the seam is at the apex): a vertex's incident
//! edges are read as its edges, and one lens found through both is one event.
//!
//! A lens so proved that the point cannot hold (wider than the capture distance, another
//! merged point inside it, a second lens at the point, or another edge cutting it) is the
//! typed refusal [`BooleanUnsupported::TouchSpread`], not the point's old record, which
//! the Full check finds short (`ShellsTouch`). All of this is read only where the selection
//! unites the two (a union): a subtraction or an intersection keeps no vertex standing for
//! the lens (the box whole, the cylinder whole, or nothing) and loses nothing of zero volume,
//! so its points are left as stage 3 merged them and nothing is refused.

use std::collections::BTreeSet;

use scx_brep::{Edge, EdgeId, EdgeShape, Face, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::math::UnitVec3;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::contact::On;
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::faceface::{DipLens, outward};
use crate::geom::{Operands, Side};
use crate::points::Point;

/// The lens of each tangent merged point between a circle edge of one side and a line edge
/// of the other in the circle's plane (the module's doc), in a selection that unites the
/// two: the point's gap grown to hold it, and the lens returned for the build to name and
/// record where its depth is past what the operands cannot tell apart and under the
/// resolution. Points another dip records (`taken`) are left alone.
///
/// # Errors
///
/// [`BooleanUnsupported::TouchSpread`] for a lens the point cannot hold (the module's doc);
/// a face query's exhaustion, cancellation or defect.
// perf: one pass over the merged points; per tangent point on a line and a circle edge, a
// closed-form chord, and per coplanar pair of their faces a sweep of the two faces' edges
// and two face-containment queries. The capture distance (a sort and sweep of both
// operands' vertices) is read once, at the first lens.
pub(crate) fn plane_lenses(
    ops: Operands<'_>,
    points: &mut [Point],
    taken: &[DipLens],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<DipLens>, BooleanError> {
    let zone = ops.a.resolution().zone().mm();
    let mut capture = None;
    let mut dips = Vec::new();
    for i in 0..points.len() {
        let Some(q) = points.get(i) else {
            continue;
        };
        if !q.tangent || taken.iter().any(|d| d.point == i) {
            continue;
        }
        // Every line and circle through the point, read once each, and every lens they
        // make once: the same pair reached through an edge entry and a vertex's is one.
        let mut found: Vec<Lens> = Vec::new();
        for side in Side::BOTH {
            let (mine, theirs) = match side {
                Side::A => (&q.on[0], &q.on[1]),
                Side::B => (&q.on[1], &q.on[0]),
            };
            let circles = edges(ops, side.other(), theirs);
            for &line in &edges(ops, side, mine) {
                for &circle in &circles {
                    if let Some(l) = lens(ops, (side, line), circle, q.at, budget, stop)?
                        && !found.iter().any(|f| f.faces == l.faces)
                    {
                        found.push(l);
                    }
                }
            }
        }
        let Some(l) = found.first() else {
            continue;
        };
        if l.depth >= zone {
            continue;
        }
        let capture = *capture.get_or_insert_with(|| ops.capture());
        let unheld = !l.clear
            || found.len() > 1
            || l.by > capture
            || points
                .iter()
                .enumerate()
                .any(|(j, x)| j != i && x.at.distance(q.at) <= l.by);
        if unheld {
            return Err(BooleanError::Unsupported(BooleanUnsupported::TouchSpread {
                faces: l.faces,
            }));
        }
        let (by, faces, gone) = (l.by, l.faces, l.depth > l.own);
        let Some(q) = points.get_mut(i) else {
            continue;
        };
        q.gap = q.gap.max(by);
        q.banded = true;
        if gone {
            dips.push(DipLens {
                point: i,
                faces,
                at: q.at,
                gap: q.gap,
            });
        }
    }
    Ok(dips)
}

/// A lens [`lens`] read.
struct Lens {
    /// The farthest the lens stands from the point, its crossings and apex placed outward by
    /// what the operands cannot tell apart.
    by: f64,
    /// Its depth, the circle's reach past the line.
    depth: f64,
    /// What the operands cannot tell apart there.
    own: f64,
    /// The pair of faces sharing it: `a`'s, then `b`'s.
    faces: [FaceId; 2],
    /// Whether no other edge of either face comes within the coincidence of it.
    clear: bool,
}

/// The edges of `side` among `on`, a vertex's incident edges with them, each once.
fn edges(ops: Operands<'_>, side: Side, on: &[On]) -> BTreeSet<EdgeId> {
    let body = ops.of(side);
    let mut out = BTreeSet::new();
    for o in on {
        match *o {
            On::Edge { edge, .. } => {
                out.insert(edge);
            }
            On::Vertex(v) => {
                out.extend(
                    body.vertex(v)
                        .into_iter()
                        .flat_map(|v| v.edges().map(Edge::id)),
                );
            }
            On::Face { .. } => {}
        }
    }
    out
}

/// The unit vector along `v`, `None` for a zero one.
fn unit(v: Vec3) -> Option<Vec3> {
    v.normalized().map(UnitVec3::as_vec)
}

/// The lens between the line edge `line` of `side` and the circle edge `circle` of the other
/// side about the point `at`, where it is two of their planar faces' common patch (the
/// module's doc); `None` otherwise.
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
            interval: li,
        },
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval: ci,
        },
    ) = (le.shape(), ce.shape())
    else {
        return Ok(None);
    };
    let (centre, r) = (c.frame().origin(), c.radius().mm());
    let n = c.frame().z().as_vec();
    let (Some(u), d2) = (unit(l.direction()), l.direction().dot(l.direction())) else {
        return Ok(None);
    };
    // The line in the circle's plane: its foot nearest the centre and the apex's side.
    let off = |p: Point3| (p - centre).dot(n);
    let Some(u) = unit(u - n * u.dot(n)) else {
        return Ok(None);
    };
    let o = l.origin() - n * off(l.origin());
    let foot = o + u * (centre - o).dot(u);
    let to_apex = foot - centre;
    let h = to_apex.length();
    let depth = r - h;
    if !depth.is_finite() || depth <= 0.0 {
        return Ok(None);
    }
    let Some(w) = unit(to_apex) else {
        return Ok(None);
    };
    let reach = ops.coincidence(
        crate::geom::recorded(le.accuracy()),
        crate::geom::recorded(ce.accuracy()),
    );
    let step = (4.0 * reach).min(0.5 * r);
    let apex = centre + w * r;
    let plane = |fc: Face<'_>| match fc.surface() {
        Surface::Plane(p) => {
            outward(fc, p).map(|o| (p.frame().origin(), p.frame().z().as_vec(), o))
        }
        _ => None,
    };
    for cf in ce.fins().filter_map(|f| cb.face(f.face)) {
        let Some((cp, cn, co)) = plane(cf) else {
            continue;
        };
        for lf in le.fins().filter_map(|f| lb.face(f.face)) {
            let Some((lp, ln, lo)) = plane(lf) else {
                continue;
            };
            if co.dot(lo) >= 0.0 {
                continue;
            }
            // What the operands cannot tell apart about the two edges and faces here, read
            // over the raw lens (the allowance below is far under it).
            let raw = ((r - h) * (r + h)).sqrt().max(depth);
            let own = crate::points::own_accuracies(ops, side.other(), ce, None, lf, at, raw)
                + crate::points::own_accuracies(ops, side, le, None, cf, at, raw);
            // One plane within that: both faces' planes through the circle, the line on it.
            let on = |p: Point3, pn: Vec3| {
                pn.cross(n).length() * r <= own && (centre - p).dot(pn).abs() <= own
            };
            if !(on(cp, cn) && on(lp, ln)) {
                continue;
            }
            // The half-chord factored, and placed outward by `own` (evaluation and
            // placement): the crossings, the apex and the chord's middle.
            let half = ((r - h + own) * (r + h + own)).sqrt() * (1.0 + 4.0 * f64::EPSILON);
            let ends = [foot - u * half, foot + u * half];
            let line_t = |p: Point3| (p - l.origin()).dot(l.direction()) / d2;
            if ends.iter().any(|&x| off(l.point(line_t(x))).abs() > own) {
                continue;
            }
            // The trimmed line over both crossings, the arc over them through the apex.
            let tiny = f64::MIN_POSITIVE;
            let angle = |p: Point3| {
                let v = p - centre;
                scx_num::fmath::atan2(
                    c.sense().sign() * v.dot(c.frame().y().as_vec()),
                    v.dot(c.frame().x().as_vec()),
                )
            };
            let arc = |p: Point3| {
                ci.contains_periodic_value(angle(p), std::f64::consts::TAU, tiny)
                    .contained
            };
            if !(ends.iter().all(|&x| li.contains_value(line_t(x), tiny))
                && ends.iter().chain([&apex]).all(|&x| arc(x)))
            {
                continue;
            }
            // Each face's material on the other's side of its edge, past its coincidence.
            let (in_cap, in_top) = (apex - w * step, foot + w * step);
            let query = |e: scx_bodyq::BodyqError| match e {
                scx_bodyq::BodyqError::Exhausted { limit } => BooleanError::Exhausted { limit },
                scx_bodyq::BodyqError::Cancelled => BooleanError::Cancelled,
                e => BooleanError::Defect(BooleanDefect::Query(e)),
            };
            if !(scx_bodyq::face_contains(cb, cf.id(), in_cap, budget, stop).map_err(query)?
                && scx_bodyq::face_contains(lb, lf.id(), in_top, budget, stop).map_err(query)?)
            {
                continue;
            }
            let apex_out = centre + w * (r + own);
            let by = ends
                .iter()
                .chain([&apex_out])
                .fold(0.0_f64, |m, &x| m.max(x.distance(at)))
                + own;
            // No other edge of either face within the coincidence of the lens and probes.
            let region = Extent3d::hull(ends.into_iter().chain([apex_out, foot, in_cap, in_top]))
                .and_then(|b| b.expanded(reach + own));
            let cuts = |fc: Face<'_>, mine: EdgeId| {
                fc.uses().any(|x| {
                    let e: Edge<'_> = x.edge();
                    e.id() != mine
                        && region.is_none_or(|g| {
                            e.bounding_box().is_none_or(|b| !b.are_disjoint(&g, 0.0))
                        })
                })
            };
            let clear = !cuts(cf, circle) && !cuts(lf, line);
            let faces = match side {
                Side::A => [lf.id(), cf.id()],
                Side::B => [cf.id(), lf.id()],
            };
            return Ok(Some(Lens {
                by,
                depth,
                own,
                faces,
                clear,
            }));
        }
    }
    Ok(None)
}
