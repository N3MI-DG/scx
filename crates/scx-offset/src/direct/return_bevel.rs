// Written for solidcorex. Apache-2.0.
//! Return a bevel across the rim of a spherical recess. The extra
//! material is a trapezoidal prism between the stationary sides,
//! less the ball. At the intersection of the sides it becomes a
//! triangular prism and the bevel disappears.
use super::{Brep, Cx, Done, FaceId, Moved, OffsetError, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::{FaceSide, Origin, Origins};
use scx_num::{frame::Frame, units::Length, vector2d::Point2, vector3d::Point3};
use scx_planar::{Region, Segment};

const EPS: f64 = 128. * f64::EPSILON;
struct Patch {
    frame: Frame,
    span: scx_make::Span,
    boundary: Vec<Segment>,
    ball: (Frame, Length),
    closes: bool,
}

/// Allow just roundoff at contact. Bound the displacement along
/// either rail and the remaining width, even on very oblique sides.
fn closes_at(d: f64, limit: f64, da: f64, dc: f64, zone: f64) -> bool {
    let speed = scx_num::fmath::hypot(da.abs().max(dc.abs()), 1.).max(da - dc);
    d >= limit || (limit - d <= EPS * limit && (limit - d) * speed <= zone * 1e-6)
}

fn plan(
    b: &Brep,
    id: FaceId,
    p: Point3,
    n: Vec3,
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Patch> {
    let zone = b.resolution().zone().mm();
    let face = b.face(id)?;
    if face.loops().len() != 1 {
        return None;
    }
    let mut circle = false;
    let mut ball = None;
    let mut sides = Vec::new();
    let mut caps = Vec::new();
    let mut local = std::collections::BTreeSet::from([id]);
    for u in face.uses() {
        tick()?;
        let e = u.edge();
        circle |= matches!(
            e.shape(),
            scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(_),
                ..
            }
        );
        let w = e.fins().find(|f| f.face != id)?.face;
        if !local.insert(w) {
            continue;
        }
        let g = b.face(w)?;
        if let Surface::Sphere(s) = g.surface() {
            if ball.is_some()
                || g.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.)
            {
                return None;
            }
            ball = Some((*s.frame(), s.radius()));
            continue;
        }
        let (a, v) = outward_plane(g)?;
        let c = v.dot(n);
        if c.abs() <= EPS {
            caps.push((a, v));
        } else if c > EPS && v.cross(n).length() > EPS {
            sides.push((a, v));
        } else {
            return None;
        }
    }
    if !circle {
        return None;
    }
    let ball = ball?;
    let &[(base, z), (top, other)] = caps.as_slice() else {
        return None;
    };
    if (z + other).length() > EPS || b.lumps().take(2).count() != 1 {
        return None;
    }
    let y = z.cross(n);
    let frame = Frame::new(p, z, n)?;
    let hi = (base - p).dot(z);
    let lo = (top - p).dot(z);
    if hi - lo <= zone {
        return None;
    }
    let (mut l, mut r) = (None, None);
    for (a, v) in sides {
        tick()?;
        let t = v.dot(y);
        if v.dot(z).abs() > EPS || t.abs() <= EPS {
            return None;
        }
        let line = ((a - p).dot(v) / t, -v.dot(n) / t);
        let slot = if t < 0. { &mut l } else { &mut r };
        if let Some((at, slope)) = *slot {
            // A cut through a rail can leave two planar neighbours
            // on that side. They must be parts of the same plane.
            if f64::abs(at - line.0) > zone || f64::abs(slope - line.1) > EPS {
                return None;
            }
        } else {
            *slot = Some(line);
        }
    }
    let ((a, da), (c, dc)) = (l?, r?);
    if c - a <= zone {
        return None;
    }
    let limit = (c - a) / (da - dc);
    if !limit.is_finite() || limit <= zone {
        return None;
    }
    // Keep small retrims on the local path. In the moving plane the
    // clipped rectangle changes topology at a sphere tangency to
    // its interior, a rail, or a corner. Squared distance along each
    // of those trajectories is a convex quadratic in the offset.
    // Between events the same four stationary planes bound the
    // rectangle and its arcs stay on the same sphere. Retrimming
    // those supports thus sweeps exactly the prism minus the ball.
    // Choose once, before constructing either result.
    let closes = closes_at(d, limit, da, dc, zone);
    if !closes {
        let q = frame.to_local(ball.0.origin());
        let r = ball.1.mm();
        let mut event = false;
        for (dy, slope) in [(0., 0.), (a - q.y, da), (c - q.y, dc)] {
            for dz in [0., lo - q.z, hi - q.z] {
                let distance = |x: f64| Vec3::new(x - q.x, dy + slope * x, dz).length();
                let at = ((q.x - slope * dy) / (1. + slope * slope)).clamp(0., d);
                if distance(at) <= r + zone && distance(0.).max(distance(d)) >= r - zone {
                    event = true;
                }
            }
        }
        if !event {
            return None;
        }
    }
    // The old trim must lie inside the rectangle. Check the
    // extrema of circular trims as well as their endpoints.
    for u in face.uses() {
        tick()?;
        let scx_brep::EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return None;
        };
        for (axis, min, max) in [(y, a, c), (z, lo, hi)] {
            let (left, right) = scx_curve::circle_gap::distance_range(curve, *interval, p, axis)?;
            if left < min - zone || right > max + zone {
                return None;
            }
        }
    }
    // A different patch at the picked height could be another
    // island of the same bevel. Never extend it by association.
    for g in b.faces() {
        tick()?;
        if local.contains(&g.id()) {
            continue;
        }
        if g.bounding_box()
            .is_some_and(|bx| bx.span_along(p, n)[1] < -zone)
        {
            continue;
        }
        if !matches!(g.surface(), Surface::Plane(_)) {
            return None;
        }
        for u in g.uses() {
            tick()?;
            let scx_brep::EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                return None;
            };
            if scx_curve::circle_gap::distance_range(curve, *interval, p, n)?.1 >= -zone {
                return None;
            }
        }
    }
    let x = if closes { limit } else { d };
    let mut points = vec![Point2::new(0., a), Point2::new(x, a + x * da)];
    if !closes {
        points.push(Point2::new(x, c + x * dc));
    }
    points.push(Point2::new(0., c));
    let boundary = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    Some(Patch {
        frame,
        span: scx_make::Span::new(Length::from_mm(lo), Length::from_mm(hi)),
        boundary,
        ball,
        closes,
    })
}

pub(super) fn restore(
    b: &Brep,
    id: FaceId,
    p: Point3,
    n: Vec3,
    d: f64,
    request: super::Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let mut budget = cx.budget();
    let Some(a) = super::end::scan(cx, &mut budget, |tick| plan(b, id, p, n, d, tick))? else {
        return Ok(None);
    };
    let invalid = || super::topology(&[id]);
    let profile = Region::new(a.boundary, Vec::new(), b.resolution()).map_err(|_| invalid())?;
    let prism = cx
        .metered(&mut budget, |cx| {
            scx_make::extrude(&profile, &a.frame, a.span, cx)
        })
        .map_err(|e| super::feature::construction(&e))?;
    let sphere = cx
        .metered(&mut budget, |cx| scx_make::sphere(&a.ball.0, a.ball.1, cx))
        .map_err(|e| super::feature::construction(&e))?;
    let mut combine = |left: &Brep, right: &Brep, op| {
        super::stage(
            cx,
            &mut budget,
            |cx| crate::shell::solid_boolean(left, right, op, cx).map_err(OffsetError::Boolean),
            |d| Some(&d.report),
        )
    };
    let patch = combine(&prism.body, &sphere.body, scx_boolean::BooleanOp::Subtract)?;
    let mut made: Done<Moved> = combine(b, &patch.body, scx_boolean::BooleanOp::Union)?.kind();
    made.report = patch.report.kind().then(made.report);
    if !a.closes {
        for (g, src) in &mut made.changes.faces.created {
            if src.iter().any(|o| matches!(o, Origin::Operand(..)))
                && made
                    .body
                    .face(*g)
                    .and_then(outward_plane)
                    .is_some_and(|(q, v)| {
                        (v - n).length() <= EPS
                            && ((q - p).dot(n) - d).abs() <= b.resolution().zone().mm()
                    })
            {
                *src = Origins::new(vec![Origin::Face(id)]);
            }
        }
        if made.changes.faces.kept(id).is_empty() {
            return Err(invalid());
        }
    }
    if made.body.face(id).is_some() {
        return Err(invalid());
    }
    made = super::support_chart(made, id, request, cx)?;
    cx.metered(&mut budget, |cx| crate::join::gate(&made.body, cx))?;
    made.report = scx_brep::op::Report {
        work: budget.used(),
        ..made.report
    };
    Ok(Some(made))
}

#[cfg(test)]
mod tests {
    use super::closes_at;

    #[test]
    fn a_small_normal_gap_can_leave_a_wide_bevel() {
        let zone = 1e-5;
        let closes = |d| closes_at(d, 1., 40., -0.5, zone);
        assert!(!closes(1. - zone / 2.));
        assert!(closes(1. - f64::EPSILON));
        assert!(closes(1.));
        assert!(closes(2.));
        assert!(!closes_at(1. - f64::EPSILON, 1., 1e6, -0.5, zone));
    }
}
