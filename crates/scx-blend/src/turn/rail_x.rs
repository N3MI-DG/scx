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

/// How nearly each foot's whole offset must equal the radius along its face's normal before
/// X is taken, relative to the size: the ball's centre settled to [`AGREE`] along the three
/// normals, the rest is how square to its face each foot stands, which an inversion settles
/// to within rounding of a regular foot. A foot held on its face's boundary (the nearest
/// point of a bounded face, not a perpendicular one) misses by the ball's reach past the
/// boundary instead, so a millionth of that past the edge is caught (t2 1221zzMM).
const CONTACT: f64 = 1e-9;

/// The pin's X: the foot on face `faces[0]` (the shared support) of the ball of radius `r`
/// that touches all three of `faces` (the shared support and the two rounds' other faces),
/// solved by Newton in the ball's centre from the ball over `near` on the shared support's
/// side toward `toward` (the side point: the rounds stand over the support on its side).
///
/// Each distance is signed, toward the side of its face the rounds' balls stand on: the
/// side of `rounds[0]`, a point inside round A's ball, for the shared support and A's other
/// face, and of `rounds[1]`, inside round B's, for B's other face. The pin solves on the
/// rounds' own offset surfaces (`rail_rail_intersect` on the two solvers' equations), which
/// lie on that side only. An unsigned distance also holds the ball mirrored in a side face,
/// which touches the three surfaces on the wrong side of it (rows PF6005, PF6006: in a V
/// groove's tip on a sphere, the ball inside the groove, not the one both rim rounds hold).
///
/// The shared support's side is read from A alone: one ball touching it at X stands on one
/// side of it, so both rounds must stand on that side (a Turn's rounds do; rounds on opposite
/// sides of their support are a Mixed corner's, and hold no common ball). That premise is
/// checked, not assumed: B's side is read on its own share of the support, `support_b` (B's
/// face there, which may be another chart of it, a split support's other face), as a
/// direction in space, never a chart's sign, and both rounds' directions must agree, at the
/// start and at the solved ball (t2 1221zzMM). Else there is no common ball.
///
/// X is taken only where each foot is a true contact: the ball's centre stands the radius
/// off it along its face's normal on the rounds' side, the whole offset within [`CONTACT`]
/// (a foot held on a bounded face's edge can meet the normal equation with the ball missing
/// the face).
///
/// `None` where a face's foot or normal is undecided, a round's inside point lies on its
/// face, the rounds stand on opposite sides of the support, the three faces' normals at
/// their feet run together (no one ball), the solve does not settle within [`STEPS`], or a
/// foot is no contact.
///
/// # Errors
///
/// [`CornerError::Faces`] for a face not in `body`; [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`] from the feet's searches.
#[expect(
    clippy::too_many_arguments,
    reason = "the three faces, B's share of the support, the ball and its seeds, the run"
)]
pub(super) fn ball_foot(
    body: &Brep,
    faces: [FaceId; 3],
    support_b: FaceId,
    r: f64,
    (near, toward): (Point3, Point3),
    rounds: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, CornerError> {
    let surface = |f: FaceId| -> Result<&Surface, CornerError> {
        Ok(body.face(f).ok_or(CornerError::Faces)?.surface())
    };
    let s = [surface(faces[0])?, surface(faces[1])?, surface(faces[2])?];
    ball_on(
        s,
        surface(support_b)?,
        r,
        (near, toward),
        rounds,
        budget,
        stop,
    )
}

/// [`ball_foot`] on the faces' surfaces `s` and B's share of the support `support_b`.
fn ball_on(
    s: [&Surface; 3],
    support_b: &Surface,
    r: f64,
    (near, toward): (Point3, Point3),
    [in_a, in_b]: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, CornerError> {
    let [support, _, _] = s;
    // the side of each face the balls stand on, as its chart's sign, and the shared
    // support's side as each round reads it, as a direction in space
    let mut side = [1.0_f64; 3];
    let mut off_a = Vec3::new(0.0, 0.0, 0.0);
    for (k, ((surface, m), slot)) in s
        .iter()
        .zip([in_a, in_a, in_b])
        .zip(side.iter_mut())
        .enumerate()
    {
        let Some((h, off)) = side_of(surface, m, budget, stop)? else {
            return Ok(None);
        };
        *slot = h;
        if k == 0 {
            off_a = off;
        }
    }
    let Some((_, off_b)) = side_of(support_b, in_b, budget, stop)? else {
        return Ok(None);
    };
    if !(off_a.dot(off_b) > 0.0) {
        return Ok(None);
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
        let mut feet = [p; 3];
        let slots = g
            .iter_mut()
            .zip(f.iter_mut())
            .zip(side)
            .zip(feet.iter_mut());
        for ((surface, hint), (((gk, fk), sign), qk)) in s.iter().zip(at.iter_mut()).zip(slots) {
            let Some((q, uv)) = foot(surface, c, *hint, budget, stop)? else {
                return Ok(None);
            };
            *hint = Some(uv);
            *qk = q;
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
            // each foot a contact: the whole offset the radius along the signed normal
            let touches = feet
                .iter()
                .zip(g)
                .all(|(q, n)| ((c - *q) - n * r).length() <= CONTACT * size);
            // the ball on both rounds' side of the support, in space
            let [q0, _, _] = feet;
            let sided = (c - q0).dot(off_a) > 0.0 && (c - q0).dot(off_b) > 0.0;
            return Ok((touches && sided).then_some(q0));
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

/// The side of surface `s` the point `m` stands on: the sign of its offset along the normal at
/// its foot (the chart's own sign, for equations on that chart alone), and the offset itself
/// (a direction in space, to compare across charts). `None` where the foot or its normal is
/// undecided or `m` lies on `s`.
fn side_of(
    s: &Surface,
    m: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Vec3)>, CornerError> {
    let Some((q, uv)) = foot(s, m, None, budget, stop)? else {
        return Ok(None);
    };
    let Some(n) = s.normal(uv, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let h = n.as_vec().dot(m - q);
    if h == 0.0 || !h.is_finite() {
        return Ok(None);
    }
    Ok(Some((h.signum(), m - q)))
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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    //! t2 1221zzMM: the ball of radius 1 in the corner of the planes z = 0 (the shared
    //! support), x = 0 (A's other face) and y = 0 (B's), its centre (1, 1, 1) by the three
    //! signed plane equations, X = (1, 1, 0).
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, Document, FaceId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface};

    use super::ball_on;

    const NEAR: Point3 = Point3::new(0.4, 1.0, 0.0);
    const TOWARD: Point3 = Point3::new(0.0, 1.0, 1.0);
    /// Inside A's ball: over the support and off x = 0.
    const A: Point3 = Point3::new(0.5, 1.0, 0.5);
    /// Inside B's ball: over the support and off y = 0.
    const B: Point3 = Point3::new(0.4, 0.5, 0.5);
    const X: Point3 = Point3::new(1.0, 1.0, 0.0);

    /// The NURBS twin of the block `[w, 4, 4]` at the origin, and its faces on z = 0, x = 0
    /// and y = 0: each a patch bounded to the face.
    fn twin_block(w: f64) -> (Brep, [FaceId; 3]) {
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let size = [w, 4.0, 4.0].map(Length::from_mm);
        let b = scx_make::block(&Frame::WORLD, size, &mut cx).unwrap().body;
        let on = |axis: Vec3| {
            b.faces()
                .find(|f| match f.surface() {
                    Surface::Plane(p) => {
                        let z = p.frame().z().as_vec();
                        z.cross(axis).length() < 1e-12
                            && p.frame().origin().to_vec().dot(axis).abs() < 1e-12
                    }
                    _ => false,
                })
                .unwrap()
                .id()
        };
        let faces = [Vec3::Z, Vec3::X, Vec3::Y].map(on);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for f in faces {
            assert!(matches!(twin.face(f).unwrap().surface(), Surface::Nurbs(_)));
        }
        (twin, faces)
    }

    fn solve(s: [&Surface; 3], support_b: &Surface, rounds: [Point3; 2]) -> Option<Point3> {
        let mut budget = Budget::unlimited();
        ball_on(
            s,
            support_b,
            1.0,
            (NEAR, TOWARD),
            rounds,
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
    }

    fn on_twin(w: f64) -> Option<Point3> {
        let (b, [z, x, y]) = twin_block(w);
        let s = |f: FaceId| b.face(f).unwrap().surface();
        solve([s(z), s(x), s(y)], s(z), [A, B])
    }

    fn plane(normal: Vec3) -> Surface {
        let x = if normal.cross(Vec3::X).length() > 0.5 {
            Vec3::X
        } else {
            Vec3::Y
        };
        Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, normal, x).unwrap()))
    }

    fn at_x(got: Option<Point3>, case: &str) {
        let p = got.unwrap_or_else(|| panic!("{case}: no X"));
        assert!(p.distance(X) < 1e-9, "{case}: {p:?}");
    }

    /// The faces long enough to hold the ball's feet (`w = 4`), and just long enough, the
    /// foot on B's face on its edge x = w (`w = 1`): X. Shorter, the ball's foot on B's face
    /// is held on the face's edge x = w while the ball stands at x = 1, past it: the normal
    /// equation holds there and the ball misses the face, so there is no X.
    #[test]
    fn a_foot_held_on_a_face_s_edge_is_no_contact() {
        at_x(on_twin(4.0), "w 4");
        at_x(on_twin(1.0), "w 1");
        for w in [0.5, 0.999_99] {
            assert_eq!(on_twin(w), None, "w {w}");
        }
    }

    /// The rounds' order swapped (B's faces first) gives the same ball.
    #[test]
    fn the_rounds_in_either_order_hold_one_ball() {
        let (b, [z, x, y]) = twin_block(4.0);
        let s = |f: FaceId| b.face(f).unwrap().surface();
        at_x(solve([s(z), s(y), s(x)], s(z), [B, A]), "swapped");
    }

    /// The support's normal pointing into the rounds' side or away from it, and B's share
    /// of the support a chart of either orientation: the sides are read in space, X holds.
    /// B standing under the support, the rounds on opposite sides of it, holds no common
    /// ball.
    #[test]
    fn the_support_s_side_is_read_in_space_not_by_chart() {
        let (x, y) = (plane(Vec3::X), plane(Vec3::Y));
        for up in [Vec3::Z, -Vec3::Z] {
            for b_up in [Vec3::Z, -Vec3::Z] {
                let (z, zb) = (plane(up), plane(b_up));
                let case = format!("support {up:?}, B's chart {b_up:?}");
                at_x(solve([&z, &x, &y], &zb, [A, B]), &case);
                let under = Point3::new(0.4, 0.5, -0.5);
                assert_eq!(solve([&z, &x, &y], &zb, [A, under]), None, "{case}");
            }
        }
    }
}
