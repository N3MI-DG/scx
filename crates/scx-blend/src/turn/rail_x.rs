// Written for solidcorex. Apache-2.0.
//! The rails' crossing X of a net turn mitre as the pin solves it (row PF4598): the pin's
//! `FilletBrep::calc_rail_int_rail_with_solvers` (`fillet_geom/p2.rs`), whose solve
//! (`FilletSolver::rail_rail_intersect`, `fillet_solver/p2.rs`) asks for the one ball both
//! rounds hold at once: a ball of the rounds' radius touching the shared support and both
//! rounds' other faces, X its foot on the shared support. The pin solves the two solvers'
//! equations together by Newton from a guess, its rails being the rolling balls' own feet,
//! not fitted curves.
//!
//! scx's fitted shared rails cross where their fits cross ([`super::crossing`]). Beside a
//! near-tangent turn the two rails run together over a long stretch, so their fits' crossing
//! stands far from the balls' (`1.2e-4` on the leaning plate turning one degree, `0.0107` beside
//! the plate's near-tangent folds, row PF4524); the ball's three equations are no worse
//! conditioned than the turn's angle, and read the faces exactly.
//!
//! A Newton solve with no certificate: read only in the sampled arm of
//! [`DecisionSite::MitreTwoPointTrace`](scx_num::cert::DecisionSite::MitreTwoPointTrace)
//! ([`super::sampled::two_point_mitre`]), whose licence records the rib it ends as sampled.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::closing::{self, RailAtVertex};
use super::{FaceRail, rail_foot};
use crate::corner::CornerError;

/// The most Newton steps the ball's solve takes (the section mitre's, the pin's `STEPS`).
const STEPS: usize = super::SECTION_STEPS;

/// How nearly the ball's three distances must equal the radius, relative to the size (the
/// pin's `AGREE` in `blend_corner/section_mitre.rs`, as [`super::Sections::meet`] reads it).
const AGREE: f64 = 1e-12;

/// The pin's X: the foot on face `faces[0]` (the shared support) of the ball of radius `r`
/// that touches all three of `faces` (the shared support and the two rounds' other faces),
/// solved by Newton in the ball's centre from the ball over `near` on the shared support's
/// side toward `toward` (the side point: the rounds stand over the support on its side).
/// Each distance is signed, toward the side of its face the rounds' balls stand on, the side
/// of `inside[k]` (a point inside a round's ball): the pin solves on the rounds' own offset
/// surfaces (`rail_rail_intersect` on the two solvers' equations), which lie on that side
/// only. An unsigned distance also holds the ball mirrored in a side face, which touches the
/// three surfaces on the wrong side of it (rows PF6005, PF6006: in a V groove's tip on a
/// sphere, the ball inside the groove, not the one both rim rounds hold).
/// `None` where a face's foot or normal is undecided, `inside[k]` lies on its face, the three
/// faces' normals at their feet run together (no one ball) or the solve does not settle
/// within [`STEPS`].
///
/// # Errors
///
/// [`CornerError::Faces`] for a face not in `body`; [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`] from the feet's searches.
pub(super) fn ball_foot(
    body: &Brep,
    faces: [FaceId; 3],
    r: f64,
    (near, toward): (Point3, Point3),
    inside: [Point3; 3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, CornerError> {
    let [f0, f1, f2] = faces;
    let surface = |f: FaceId| -> Result<&Surface, CornerError> {
        Ok(body.face(f).ok_or(CornerError::Faces)?.surface())
    };
    let s = [surface(f0)?, surface(f1)?, surface(f2)?];
    let [support, _, _] = s;
    // the side of each face the balls stand on
    let mut side = [1.0_f64; 3];
    for ((surface, m), slot) in s.iter().zip(inside).zip(side.iter_mut()) {
        let Some((q, uv)) = foot(surface, m, None, budget, stop)? else {
            return Ok(None);
        };
        let Some(n) = surface.normal(uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let h = n.as_vec().dot(m - q);
        if h == 0.0 || !h.is_finite() {
            return Ok(None);
        }
        *slot = h.signum();
    }
    let mut at: [Option<Point2>; 3] = [None; 3];
    // the ball over `near`, on the side of the support `toward` stands
    let Some((p, uv)) = foot(support, near, None, budget, stop)? else {
        return Ok(None);
    };
    let Some(n) = support.normal(uv, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let n = n.as_vec();
    let n = if n.dot(toward - p) < 0.0 { -n } else { n };
    let mut c = p + n * r;
    for _ in 0..STEPS {
        let mut g = [Vec3::new(0.0, 0.0, 0.0); 3];
        let mut f = [0.0; 3];
        let mut on_support = p;
        let slots = g.iter_mut().zip(f.iter_mut()).zip(side);
        for (k, ((surface, hint), ((gk, fk), sign))) in
            s.iter().zip(at.iter_mut()).zip(slots).enumerate()
        {
            let Some((q, uv)) = foot(surface, c, *hint, budget, stop)? else {
                return Ok(None);
            };
            *hint = Some(uv);
            if k == 0 {
                on_support = q;
            }
            let Some(n) = surface.normal(uv, [Approach::Above; 2]) else {
                return Ok(None);
            };
            // the face's normal turned to the balls' side: the distance signed along it
            let n = n.as_vec() * sign;
            *gk = n;
            *fk = n.dot(c - q) - r;
        }
        let size = r + (c - Point3::new(0.0, 0.0, 0.0)).length();
        if f.iter().all(|x| x.abs() <= AGREE * size) {
            return Ok(Some(on_support));
        }
        // g_k . delta = -f_k, by Cramer's rule
        let [g0, g1, g2] = g;
        let (c12, c20, c01) = (g1.cross(g2), g2.cross(g0), g0.cross(g1));
        let det = g0.dot(c12);
        if !(det.abs() > AGREE) {
            return Ok(None);
        }
        let [f0, f1, f2] = f;
        let delta = (c12 * f0 + c20 * f1 + c01 * f2) * (-1.0 / det);
        c += delta;
        if !(c.x.is_finite() && c.y.is_finite() && c.z.is_finite()) {
            return Ok(None);
        }
    }
    Ok(None)
}

/// The foot of `q` on `s` over its own domain, warm-started at `near`: the point and its
/// parameters; `None` where it is undecided.
fn foot(
    s: &Surface,
    q: Point3,
    near: Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Point2)>, CornerError> {
    let Some(i) = crate::foot::on_surface(s.invert(q, near, None, budget, stop))? else {
        return Ok(None);
    };
    let uv = i.into_foot().at;
    Ok(Some((s.point(uv), uv)))
}

/// The pin's guesses for the ball's solve at a turn's vertex `v` whose rounded edges are
/// `edges`, with shared rails `rails` and radius `r` (`calc_rail_int_rail_with_solvers`):
/// the first, the midpoint of the points twice the radius along each rounded edge from the
/// vertex; where an edge is shorter than that (`past_end`, #17511) the rails' crossing to
/// second order at the vertex ([`closing::rails_crossing`]) instead, and where the edges meet
/// nearly straight on (`near_tangent`, leaving directions within `-0.996`) too. Elsewhere the
/// second-order crossing is a second guess, its ball taken only where it is another one
/// nearer the vertex ([`Guesses::second`], solidcore#3453).
pub(super) fn guesses(
    body: &Brep,
    v: VertexId,
    edges: [EdgeId; 2],
    rails: [&FaceRail; 2],
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Guesses>, CornerError> {
    let corner = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let mut points = [corner; 2];
    let mut past_end = false;
    let mut same_tol = 0.0_f64;
    for (slot, e) in points.iter_mut().zip(edges) {
        let Some((p, past)) = along(body, e, v, 2.0 * r) else {
            return Ok(None);
        };
        *slot = p;
        past_end |= past;
        let edge = body.edge(e).ok_or(CornerError::Faces)?;
        same_tol = same_tol.max(crate::chain::accuracy(body, edge));
    }
    let near_tangent = matches!(
        edges.map(|e| crate::runout::leaving(body, e, v)),
        [Some(a), Some(b)] if a.dot(b) <= -0.996
    );
    let second_order = |budget: &mut Budget| -> Result<Option<Point3>, CornerError> {
        let closing = closing::closing_edge(body, v, edges);
        let mut at = Vec::with_capacity(2);
        for (e, rail) in edges.into_iter().zip(rails) {
            let (t, _) = rail_foot(rail, corner, budget, stop)?;
            let Some(a) = RailAtVertex::of_edge(body, e, v, rail.curve.point(t)) else {
                return Ok(None);
            };
            at.push(a);
        }
        let Ok(at) = <[RailAtVertex; 2]>::try_from(at) else {
            return Ok(None);
        };
        Ok(Some(closing::rails_crossing(at, closing)))
    };
    let mid = points[0] + (points[1] - points[0]) * 0.5;
    let guesses = if past_end || near_tangent {
        let first = second_order(budget)?.unwrap_or(mid);
        Guesses {
            first,
            second: None,
            same_tol,
            corner,
        }
    } else {
        Guesses {
            first: mid,
            second: second_order(budget)?,
            same_tol,
            corner,
        }
    };
    Ok(Some(guesses))
}

/// The guesses the ball's solve starts from ([`guesses`]), with what picks between their
/// balls: two balls' feet within `same_tol` (the rounded edges' largest tolerance) are one,
/// and the second is taken only nearer the vertex's point `corner`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Guesses {
    pub(super) first: Point3,
    pub(super) second: Option<Point3>,
    pub(super) same_tol: f64,
    pub(super) corner: Point3,
}

impl Guesses {
    /// The foot the pin keeps of the first guess's `one` and the second's `two`: `two` where
    /// it is another one (farther than `same_tol` from `one`) nearer the corner.
    pub(super) fn pick(&self, one: Point3, two: Option<Point3>) -> Point3 {
        match two {
            Some(two)
                if (two - one).length() > self.same_tol
                    && (two - self.corner).length() < (one - self.corner).length() =>
            {
                two
            }
            _ => one,
        }
    }
}

/// The point at arc length `dist` along edge `e` from its end at `v`, and whether that runs
/// past the edge's far end (the pin's `arc_length_param`, read on past the end along the
/// curve); `None` where the edge has no curve or does not end at `v`. The length is summed by
/// Simpson's rule over [`ARC_SPANS`] spans of the edge's interval, continued past its far end.
fn along(body: &Brep, e: EdgeId, v: VertexId, dist: f64) -> Option<(Point3, bool)> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (from, dir) = if edge.start().id() == v {
        (interval.min(), 1.0)
    } else if edge.end().id() == v {
        (interval.max(), -1.0)
    } else {
        return None;
    };
    let span = interval.max() - interval.min();
    if !(span > 0.0) {
        return None;
    }
    let h = span / ARC_SPANS as f64 * dir;
    let speed = |t: f64| curve.jet::<1>(t, Approach::Above).d[0].length();
    let (mut t, mut run) = (from, 0.0);
    // on past the far end as far again as the edge, where the edge is shorter than `dist`
    for _ in 0..2 * ARC_SPANS {
        let step = h / 6.0 * (speed(t) + 4.0 * speed(t + h / 2.0) + speed(t + h));
        let step = step.abs();
        if run + step >= dist {
            let w = if step > 0.0 { (dist - run) / step } else { 0.0 };
            let at = t + h * w;
            let past = !interval.contains_value(at, 0.0);
            return Some((curve.point(at), past));
        }
        run += step;
        t += h;
    }
    None
}

/// The spans [`along`] sums an edge's length over.
const ARC_SPANS: usize = 64;
