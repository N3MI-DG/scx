// Written for solidcorex. Apache-2.0.
//! Where a fitted edge touches a face that one of the edge's own walls touches along a line: two holes
//! side by side through a post, the first one's rim against the second one's wall.
//!
//! The rim is a NURBS curve within its recorded accuracy of the two walls' true section, so its nearest
//! place to the other wall is known across the touch as well as the curve is, and along it far worse: by
//! `sqrt(2 e / k)` at most for an error `e` and a curvature `k` between them, 3e-5 mm for a rim 5e-6 off.
//! The walls' own touch is a line in closed form, and stage 4 answers the pair with it. A vertex at the
//! rim's nearest place stands beside that line: the pieces of the rim about it lie past each other in the
//! new wall, and the body is refused, or is built with the corner out of place.
//!
//! The three surfaces meet in one place, where the walls' line crosses the edge's other wall. That place is
//! the touch, and the edge's is its foot there.
//!
//! The rim's error also hides a touch. Two walls a gap apart under the coincidence are one along the line,
//! and a rim that stands off its own wall on the far side passes the other by the gap and its error: past
//! the coincidence, where no contact is read. The line then ended at no point, and the cut was refused.
//! [`missed`] reads such an edge once more, its recorded accuracy allowed for, and takes the touch only
//! where the walls there are proved nearer than the resolution.

use scx_brep::{Edge, Face};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection, IntersectionCurve, Rims};
use scx_surface::{
    Closed, Contact as HitContact, CurveSurfaceHit, Surface, SurfaceError, intersect_curve,
};

use crate::contact::{Touched, pair_accuracy};
use crate::error::BooleanError;
use crate::geom::{EdgeFoot, Operands, Side, edge_foot, recorded, surface_foot};
use crate::returning::proved;

/// The most steps the line's crossing with the other wall is solved in: from a start beside it each
/// squares the error.
const STEPS: usize = 8;

/// The share of the reach a step is the last one within: the error it leaves is of its square.
const NEAR: f64 = 1e-4;

/// A touch placed by the three surfaces: the place, and its foot on the edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Placed {
    /// Where the walls' line of touch crosses the edge's other wall.
    pub(crate) at: Point3,
    /// Its foot on the touched face.
    pub(crate) uv: Point2,
    /// Its foot on the edge.
    pub(crate) foot: EdgeFoot,
}

/// Where the fitted edge `ed` of `side`, read as touching the face `other` at `t`, touches it by the
/// surfaces (see the module). `None` for an exact edge, where no wall of the edge touches `other` along a
/// curve in closed form, and where that place is none of this touch's: off the edge, or with a place
/// between the two farther than `reach` from `other`. The touch then stays where it was found.
///
/// # Errors
///
/// [`pair_accuracy`]'s and the feet's.
// perf: per tangent hit of a fitted edge, the closed form of `other` with each of the edge's two walls,
// and a few feet where one of them touches it.
pub(crate) fn placed(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    (curve, t): (&Curve, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placed>, BooleanError> {
    if !matches!(curve, Curve::Nurbs(_))
        || recorded(ed.accuracy()).is_none_or(|a| a.length().mm() <= 0.0)
    {
        return Ok(None);
    }
    let mut fins = ed.fins();
    let (Some(p), Some(q), None) = (fins.next(), fins.next(), fins.next()) else {
        return Ok(None);
    };
    let (Some(p), Some(q)) = (ops.of(side).face(p.face), ops.of(side).face(q.face)) else {
        return Ok(None);
    };
    let from = curve.point(t);
    for (own, third) in [(p, q), (q, p)] {
        let Some(line) = touch_of((ops, side, touched), own, other, from, budget, stop)? else {
            continue;
        };
        let Some(at) = crossing((&line, from), (third, side), reach, budget, stop)? else {
            continue;
        };
        let Some(foot) = edge_foot(ed, side, at, reach, budget, stop)? else {
            continue;
        };
        // One touch: the edge stays by the wall from the one place to the other.
        let one = match Extent1d::new(t.min(foot.t), t.max(foot.t)) {
            Some(run) => proved(curve, run, other.surface(), reach, budget, stop)?,
            None => foot.t == t,
        };
        if one {
            let (uv, ..) = surface_foot(other, side.other(), at, budget, stop)?;
            return Ok(Some(Placed { at, uv, foot }));
        }
    }
    Ok(None)
}

/// The touches of the fitted edge `ed` of `side` with the face `other` that `hits`, read at `reach`, leave
/// out: the two walls touch, and the edge, held up to its recorded accuracy off its own wall, passes
/// the other one farther off than `reach`. Each with the edge's nearest place to the face, `surface`
/// over `over` as the face is read.
///
/// # Errors
///
/// As [`placed`], and the intersector's by `failed`.
// perf: per fitted edge and face whose boxes meet, the closed form of the face with each of the edge's
// walls; the edge is read against the face once more only where one of them touches it.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
pub(crate) fn missed(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    (curve, interval): (&Curve, &Extent1d),
    (surface, over): (&Surface, &Extent2d),
    hits: &[CurveSurfaceHit],
    reach: f64,
    failed: impl Fn(SurfaceError) -> BooleanError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, Placed)>, BooleanError> {
    let mut out = Vec::new();
    let Some(off) = recorded(ed.accuracy()).map(|a| a.length().mm()) else {
        return Ok(out);
    };
    if !matches!(curve, Curve::Nurbs(_)) || off <= 0.0 {
        return Ok(out);
    }
    let mut walls = Vec::new();
    for own in ed.fins().filter_map(|fin| ops.of(side).face(fin.face)) {
        if !touches_of((ops, side, touched), own, other, budget, stop)?.is_empty() {
            walls.push(own);
        }
    }
    let wide = reach + off;
    let Some(res) = Resolution::new(Length::from_mm(wide)).filter(|_| !walls.is_empty()) else {
        return Ok(out);
    };
    let found =
        intersect_curve(curve, interval, surface, over, res, budget, stop).map_err(failed)?;
    'found: for h in found {
        let CurveSurfaceHit::Point {
            t,
            contact: HitContact::Tangent,
            ..
        } = h
        else {
            continue;
        };
        // One the hits have: the edge stays by the face from there to here.
        for h in hits {
            let (from, to) = match *h {
                CurveSurfaceHit::Point { t: s, .. } => (s.min(t), s.max(t)),
                CurveSurfaceHit::Overlap { t: s } => (s.min().min(t), s.max().max(t)),
            };
            let run = Extent1d::new(from, to);
            if run.is_none_or(|r| r.length() == 0.0)
                || proved(
                    curve,
                    run.unwrap_or(*interval),
                    other.surface(),
                    wide,
                    budget,
                    stop,
                )?
            {
                continue 'found;
            }
        }
        let at = placed(
            (ops, side, touched),
            ed,
            other,
            (curve, t),
            wide,
            budget,
            stop,
        )?;
        let Some(x) = at else {
            continue;
        };
        // Only walls nearer than the resolution, past the rounding of copies: at the resolution they
        // may be two.
        let zone = ops.a.resolution().zone().mm();
        let bar = zone - (ops.coincidence(None, None) - zone);
        let on = other.surface().point(x.uv);
        for own in &walls {
            let (_, foot, _) = surface_foot(*own, side, x.at, budget, stop)?;
            if foot.distance(on) < bar {
                out.push((t, x));
                break;
            }
        }
    }
    Ok(out)
}

/// The curves the faces `own` of `side` and `other` touch along, as stage 4 reads the pair.
fn touches_of(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    own: Face<'_>,
    other: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Curve>, BooleanError> {
    // A face stage 2 does not hold is in no pair of stage 4's.
    let (Some(mine), Some(theirs)) = (
        touched.parts(side, own.id()),
        touched.parts(side.other(), other.id()),
    ) else {
        return Ok(Vec::new());
    };
    let faces = match side {
        Side::A => [(own, mine), (other, theirs)],
        Side::B => [(other, theirs), (own, mine)],
    };
    let [(a, _), (b, _)] = faces;
    let (Some(ae), Some(be)) = (a.uv_box(), b.uv_box()) else {
        return Ok(Vec::new());
    };
    budget.charge(1)?;
    let [pa, pb] = pair_accuracy(ops, faces, budget, stop)?;
    let met = ops.closed_form(
        [a.surface(), b.surface()],
        [&ae, &be],
        pa,
        pb,
        Rims::default(),
    )?;
    let Closed::Solved(Intersection::Pieces { curves, .. }) = met else {
        return Ok(Vec::new());
    };
    let touch = |c: IntersectionCurve| (c.contact == analytic::Contact::Tangent).then_some(c.curve);
    Ok(curves.into_iter().filter_map(touch).collect())
}

/// The curve of [`touches_of`] nearest to `from`.
fn touch_of(
    at: (Operands<'_>, Side, &Touched),
    own: Face<'_>,
    other: Face<'_>,
    from: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve>, BooleanError> {
    let mut best: Option<(f64, Curve)> = None;
    for curve in touches_of(at, own, other, budget, stop)? {
        let Some(s) = nearest(&curve, from, budget, stop) else {
            continue;
        };
        let d = curve.point(s).distance(from);
        if best.as_ref().is_none_or(|(e, _)| d < *e) {
            best = Some((d, curve));
        }
    }
    Ok(best.map(|(_, c)| c))
}

/// The parameter of the foot of `p` on the whole of `c`.
fn nearest(c: &Curve, p: Point3, budget: &mut Budget, stop: &Stop) -> Option<f64> {
    Some(c.invert_within(p, None, budget, stop).ok()?.foot().at)
}

/// Where `line` crosses the wall of `third`, beside `from`.
fn crossing(
    (line, from): (&Curve, Point3),
    (third, side): (Face<'_>, Side),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, BooleanError> {
    let Some(mut s) = nearest(line, from, budget, stop) else {
        return Ok(None);
    };
    for _ in 0..STEPS {
        let j = line.jet::<1>(s, Approach::Above);
        let (uv, foot, off) = surface_foot(third, side, j.point, budget, stop)?;
        let Some(n) = third.surface().normal(uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let step = (foot - j.point).dot(n.as_vec()) / j.d[0].dot(n.as_vec());
        if !step.is_finite() {
            return Ok(None);
        }
        let next = s + step;
        if (step * j.d[0].length()).abs() <= reach * NEAR {
            return Ok((off <= reach).then(|| line.point(next)));
        }
        s = next;
    }
    Ok(None)
}
