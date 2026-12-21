// Written for solidcorex. Apache-2.0.
//! What a sketch's dimensions and tools read off points, lines and circles (PF5069, research
//! 107 slice S3; the line, circle and gap maths of SolidCraft's `cad_geom::sketch`, whole).
//!
//! | SolidCraft (`cad_geom::sketch`) | here |
//! |---|---|
//! | `corner_at_width`, `width_across`, `end_passed`, `slid_along`, `line_copy`, `runs_along` | the same names |
//! | `apart_along`, `extent_along` | [`apart_along`], [`ends_along`]; a direction is a [`UnitVec2`] |
//! | `line_meets_circle`, `loop_ends_onto_line` | the same names; a loop is a [`Loop2`] |
//! | `far_half_from_line`, `far_half_from_circle`, `far_edge_from_point`, `far_side_along`, `circle_edge_from_point` | the same names; a circle is a [`Circle`] |
//! | the pair `(inside, far)` of `circle_edge_gap*`, `apart_for_circle_edge_gap` | [`CircleEdge`], whose `far` has no `inside` |
//! | `closed_arc_circle`, `same_closed_arc_circle` on `(centre, start, end)` | the same names on [`ArcEnds`] |
//! | `line_direction`, `along` | `(b - a).normalized()`, `Vec2::dot` |
//! | `seg_start`, `seg_end`, `seg_reversed`, `seg_point_at`, `seg_with_end_at`, `seg_hull`, `segs_reach` | [`Seg2`]'s `start`, `end`, `reversed`, `point`, `with_start` / `with_end`, `hull` and [`Loop2::reach`] |
//!
//! These are readings of a click or a drag on a screen, in `f64`; the margins are the pin's.

use core::f64::consts::TAU;

use scx_num::fmath;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_profile::{Loop2, Seg2};

/// The sine of how far past the side, square to the other entity, a click on a circle or arc
/// must be to count as on its far half: about 15 degrees. A click on the side itself, rounded
/// either way, stays on the near half.
pub const FAR_HALF_MARGIN: f64 = 0.25;

/// Most arcs [`closed_arc_circle`] reads: it compares every end with every other.
pub const MAX_CIRCLE_ARCS: usize = 512;

/// How near two places are one (mm, or relative to a size), over round-off (the pin's).
const NEAR: f64 = 1e-9;

/// How near (relative to 1 mm and the radius, and in radians of the whole turn) arcs are parts
/// of one circle (the pin's).
const ONE_CIRCLE: f64 = 1e-8;

/// A circle, or the circle an arc lies on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Circle {
    /// The centre.
    pub centre: Point2,
    /// The radius.
    pub radius: f64,
}

/// A counter-clockwise arc by its centre and its two ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ArcEnds {
    /// The centre.
    pub centre: Point2,
    /// Where it starts.
    pub start: Point2,
    /// Where it ends.
    pub end: Point2,
}

/// The round-off of a difference of points this far from the origin.
fn round_off(points: &[Point2]) -> f64 {
    let far: f64 = points.iter().map(|p| p.to_vec().length()).sum();
    8.0 * f64::EPSILON * far
}

/// The third corner of a three-point rectangle whose width is typed: the cursor's foot on the
/// line through the rectangle's first two points, moved `width` across the line to the cursor's
/// side. Two coinciding points have no direction yet, and x stands for it.
#[must_use]
pub fn corner_at_width(first: Point2, edge: Point2, cursor: Point2, width: f64) -> Point2 {
    let u = (edge - first).normalized().unwrap_or(UnitVec2::X);
    let to = cursor - first;
    let side = if u.cross(to) < 0.0 { -width } else { width };
    first + *u * u.dot(to) + *u.perp() * side
}

/// How far `p` reaches across the line through a three-point rectangle's first two points:
/// signed, positive to the line's left. Two coinciding points stand for the x direction, as in
/// [`corner_at_width`].
#[must_use]
pub fn width_across(first: Point2, edge: Point2, p: Point2) -> f64 {
    let u = (edge - first).normalized().unwrap_or(UnitVec2::X);
    u.cross(p - first)
}

/// The end of the segment from `a` to `b` that `p` lies clearly past along the segment, or
/// `None` when `p` lies beside it: between the perpendiculars through its ends, and a tenth of
/// its length past them, so it takes a clear pull past an end to leave. `None` too where `a` and
/// `b` coincide or `p` cannot be read along the segment.
#[must_use]
pub fn end_passed(a: Point2, b: Point2, p: Point2) -> Option<Point2> {
    let d = b - a;
    let len = d.length();
    let along = (p - a).dot(d) / len;
    let margin = len / 10.0;
    if !along.is_finite() || (-margin..=len + margin).contains(&along) {
        None
    } else if along < 0.0 {
        Some(a)
    } else {
        Some(b)
    }
}

/// `p` slid along the line from `a` to `b` by half the gap between them: a step on the scale of
/// the line's own points, so that what reads a point's slide only to second order changes by a
/// measurable amount. `None` where `a` and `b` coincide.
#[must_use]
pub fn slid_along(a: Point2, b: Point2, p: Point2) -> Option<Point2> {
    let d = (b - a).normalized()?;
    Some(p + *d * (0.5 * a.distance(b)))
}

/// How far apart `a` and `b` are, and the direction from `a` towards `b` it is measured in.
/// Along `axis` when one is given (a horizontal or vertical dimension): the size of their offset
/// along it, in `axis` or its reverse, whichever faces `b` (`axis` where they are level along
/// it). Without one: the distance between them, along the line from `a` to `b` (+x where they
/// coincide).
#[must_use]
pub fn apart_along(a: Point2, b: Point2, axis: Option<UnitVec2>) -> (f64, UnitVec2) {
    match axis {
        Some(d) => {
            let offset = d.dot(b - a);
            (offset.abs(), if offset < 0.0 { -d } else { d })
        }
        None => (a.distance(b), (b - a).normalized().unwrap_or(UnitVec2::X)),
    }
}

/// The first of `points` farthest back along `dir`, and the first farthest forward. `None` for
/// no points.
#[must_use]
pub fn ends_along(points: &[Point2], dir: UnitVec2) -> Option<[Point2; 2]> {
    let at = |p: Point2| dir.dot(p.to_vec());
    let (&first, rest) = points.split_first()?;
    let further = |[back, front]: [Point2; 2], &p: &Point2| {
        [
            if at(p) < at(back) { p } else { back },
            if at(p) > at(front) { p } else { front },
        ]
    };
    Some(rest.iter().fold([first, first], further))
}

/// Where the line through `origin` along `d` meets `circle`, the first meeting back along `d`;
/// `None` where it misses. Worked from the centre's distance across the line, so a centre far
/// along the line keeps the small gap between that distance and the radius, which the square of
/// the distance along the line would round away (solidcore #3598).
#[must_use]
pub fn line_meets_circle(origin: Point2, d: UnitVec2, circle: Circle) -> Option<[Point2; 2]> {
    let Circle { centre, radius } = circle;
    let to = centre - origin;
    let across = d.cross(to).abs();
    let foot = origin + *d * d.dot(to);
    let gap = (radius - across) * (radius + across);
    if !(gap >= 0.0 && gap.is_finite()) {
        return None;
    }
    let half = *d * gap.sqrt();
    Some([foot - half, foot + half])
}

/// Whether `at`, a click on a circle about `centre`, lies clearly on its half that faces away
/// from `toward`, the nearest point of the other entity: more than [`FAR_HALF_MARGIN`] past the
/// side. False when the side cannot be told, where `toward` lies at `centre` within round-off
/// and a billionth of `scale`, the size of the circle.
fn on_far_half(centre: Point2, toward: Point2, at: Point2, scale: f64) -> bool {
    let to = toward - centre;
    let off = at - centre;
    let reach = to.length();
    let least = NEAR * (1.0 + scale.abs()) + round_off(&[centre, toward]);
    reach.is_finite()
        && scale.is_finite()
        && reach > least
        && to.dot(off) < -FAR_HALF_MARGIN * reach * off.length()
}

/// Whether a click at `at` on `circle` lies on its far half from the line through `a` and `b`:
/// the half facing away from the line. False when the line passes through the centre, or `a`
/// and `b` coincide.
#[must_use]
pub fn far_half_from_line(circle: Circle, a: Point2, b: Point2, at: Point2) -> bool {
    let Some(d) = (b - a).normalized() else {
        return false;
    };
    let foot = a + *d * d.dot(circle.centre - a);
    on_far_half(circle.centre, foot, at, circle.radius)
}

/// Whether a click at `at` on `circle` lies on its far half from the circle `other`: the half
/// facing away from the other centre. False when the centres coincide, and when one circle lies
/// inside the other, where a far edge measures nothing a gap does not.
#[must_use]
pub fn far_half_from_circle(circle: Circle, other: Circle, at: Point2) -> bool {
    let apart = circle.centre.distance(other.centre);
    let (small, large) = (
        circle.radius.min(other.radius),
        circle.radius.max(other.radius),
    );
    apart + small > large && on_far_half(circle.centre, other.centre, at, large)
}

/// Which edge of a circle a distance from a point runs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CircleEdge {
    /// The near edge, the point outside the circle.
    Near,
    /// The near edge, the point within the circle.
    NearFromInside,
    /// The far edge, across the centre.
    Far,
}

impl CircleEdge {
    /// How the distance grows with how far the point lies from the centre, and with the radius:
    /// the distance is the two weighted by these, 1 or -1 each.
    #[must_use]
    pub const fn slopes(self) -> (f64, f64) {
        match self {
            Self::Near => (1.0, -1.0),
            Self::NearFromInside => (-1.0, 1.0),
            Self::Far => (1.0, 1.0),
        }
    }

    /// The distance to this edge of a circle of radius `radius` from a point `apart` from its
    /// centre; along an axis, `apart` is their offset along it. Negative for a point on the
    /// other side of the near edge than this says.
    #[must_use]
    pub fn gap(self, apart: f64, radius: f64) -> f64 {
        let (by_apart, by_radius) = self.slopes();
        by_apart * apart + by_radius * radius
    }

    /// How far from the centre a point lies whose distance to this edge is `gap`: the inverse
    /// of [`CircleEdge::gap`]. Negative when no place gives that distance.
    #[must_use]
    pub fn apart_for(self, gap: f64, radius: f64) -> f64 {
        let (by_apart, by_radius) = self.slopes();
        by_apart * (gap - by_radius * radius)
    }

    /// How [`CircleEdge::gap`] changes where the point lies level with the centre along `dir`, so
    /// that the offset between them has no slope of its own: its gradients by the point and by
    /// the arc's `start`, opening the point along `dir` from the centre. The gradient by the
    /// centre is the reverse of their sum, as moving all three changes nothing.
    ///
    /// A circle has no `start`: its radius is its own. An arc's radius is the distance from
    /// `centre` to `start`, so it changes as the centre moves; of the two ways to open, along
    /// `dir` or back, the gradients take the one where that change adds to the offset's instead
    /// of undoing it.
    #[must_use]
    pub fn opening(self, centre: Point2, start: Option<Point2>, dir: UnitVec2) -> [Vec2; 2] {
        let (by_apart, by_radius) = self.slopes();
        let Some(out) = start.and_then(|s| (s - centre).normalized()) else {
            return [*dir * by_apart, Vec2::new(0.0, 0.0)];
        };
        let back = by_apart * by_radius * out.dot(*dir) < 0.0;
        let dir = if back { -dir } else { dir };
        [*dir * by_apart, *out * by_radius]
    }
}

/// The point of `circle` a dimension from `point` runs to, and the direction from the centre
/// towards the point ([`apart_along`]): on the point's side of the centre, or with `far` across
/// it. Along `axis` it is the circle's extreme point on that side.
#[must_use]
pub fn circle_edge_from_point(
    circle: Circle,
    point: Point2,
    far: bool,
    axis: Option<UnitVec2>,
) -> (Point2, UnitVec2) {
    let (_, toward) = apart_along(circle.centre, point, axis);
    let r = if far { -circle.radius } else { circle.radius };
    (circle.centre + *toward * r, toward)
}

/// Whether a click at `at` on `circle` picks its far edge for a dimension from `point`. Along
/// `axis`, the edge is the extreme point on the side of the centre the click is on, and it is
/// the far one when that side faces away from the point, as [`apart_along`] tells it (a point
/// level with the centre lies towards `axis`). Without an axis, and where the click is level
/// with the centre along it within round-off, it is the half that faces away from the point. The
/// point may lie inside the circle: its far edge is then across the centre.
#[must_use]
pub fn far_edge_from_point(
    circle: Circle,
    point: Point2,
    at: Point2,
    axis: Option<UnitVec2>,
) -> bool {
    let centre = circle.centre;
    if axis.is_some() {
        let (_, toward) = apart_along(centre, point, axis);
        let click = toward.dot(at - centre);
        if click.abs() > NEAR + round_off(&[centre, at]) {
            return click < 0.0;
        }
    }
    on_far_half(centre, point, at, circle.radius)
}

/// For a dimension along `axis` between a circle about `centre` and another about `other`:
/// whether a click at `at` on the first picks its far edge along the axis, the extreme point on
/// the side of its centre away from the other one. `None` when the side cannot be told: the
/// centres, or the click and the centre, line up across the axis within round-off.
#[must_use]
pub fn far_side_along(centre: Point2, other: Point2, at: Point2, axis: UnitVec2) -> Option<bool> {
    let toward = axis.dot(other - centre);
    let click = axis.dot(at - centre);
    let tiny = NEAR + round_off(&[centre, other, at]);
    let told = |x: f64| x.is_finite() && x.abs() > tiny;
    (told(toward) && told(click)).then_some((toward < 0.0) != (click < 0.0))
}

/// The line from `a` to `b` moved `distance` to its left (negative: to its right), as an offset
/// copies it; `None` where the two points have no direction between them.
#[must_use]
pub fn line_copy(a: Point2, b: Point2, distance: f64) -> Option<[Point2; 2]> {
    let shift = *(b - a).normalized()?.perp() * distance;
    Some([a + shift, b + shift])
}

/// Whether a piece cut to run from `start` to `end` on the line from `a` to `b` still runs the
/// way the line does, by more than `tol`: a copy its neighbours have run over comes out with its
/// ends reversed, or meeting.
#[must_use]
pub fn runs_along(start: Point2, end: Point2, a: Point2, b: Point2, tol: f64) -> bool {
    (b - a)
        .normalized()
        .is_some_and(|d| d.dot(end - start) > tol)
}

/// The one whole circle that counter-clockwise `arcs` divide between them, each part covered
/// once. `None` for fewer than two arcs or more than [`MAX_CIRCLE_ARCS`], arcs of other circles,
/// an arc whose ends are one, an end that no one other arc carries on from, or arcs that go round
/// more than once.
#[must_use]
pub fn closed_arc_circle(arcs: &[ArcEnds]) -> Option<Circle> {
    if !(2..=MAX_CIRCLE_ARCS).contains(&arcs.len()) {
        return None;
    }
    let first = arcs.first()?;
    let centre = first.centre;
    let radius = centre.distance(first.start);
    let tol = ONE_CIRCLE * (1.0 + radius);
    if !(centre.is_finite() && radius.is_finite() && radius > tol) {
        return None;
    }
    let one = |p: Point2, q: Point2| p.distance(q) <= tol;
    let on_rim = |p: Point2| (p.distance(centre) - radius).abs() <= tol;
    let mut sweep = 0.0;
    for arc in arcs {
        let starts_here = arcs.iter().filter(|a| one(arc.end, a.start)).count();
        let ends_here = arcs.iter().filter(|a| one(arc.start, a.end)).count();
        // (a coordinate that is not finite is on no rim)
        if !(one(arc.centre, centre)
            && on_rim(arc.start)
            && on_rim(arc.end)
            && !one(arc.start, arc.end)
            && starts_here == 1
            && ends_here == 1)
        {
            return None;
        }
        sweep += ((arc.end - centre).angle() - (arc.start - centre).angle()).rem_euclid(TAU);
    }
    // The ends chain up, and one turn in all rules out two separate rounds.
    ((sweep - TAU).abs() <= ONE_CIRCLE).then_some(Circle { centre, radius })
}

/// Whether two sets of arcs divide the same whole circle ([`closed_arc_circle`]).
#[must_use]
pub fn same_closed_arc_circle(old: &[ArcEnds], fresh: &[ArcEnds]) -> bool {
    let (Some(old), Some(fresh)) = (closed_arc_circle(old), closed_arc_circle(fresh)) else {
        return false;
    };
    let tol = ONE_CIRCLE * (1.0 + old.radius);
    old.centre.distance(fresh.centre) <= tol && (old.radius - fresh.radius).abs() <= tol
}

/// The closed loop `lp` with each end that a sketch solver left a hair past the line through
/// `origin` along `d` moved onto it (solidcore #3598): a revolve's profile whose ellipse or arc
/// ends just to the wrong side of its axis.
///
/// Only a junction beside a curve moves (a corner between two lines is the caller's), and only
/// one past the line: on the other side from the loop's point farthest from it, less than
/// `reach` away. A loop that stops short of the line keeps its gap. The junction goes to its foot
/// on the line, or, beside an arc, to where the arc's circle meets the line
/// ([`line_meets_circle`]), so the arc keeps its circle.
///
/// A junction stays as drawn between two arcs, and where the circle misses the line or meets it
/// `reach` or more away. So do both ends of a segment that, rebuilt, would end more than
/// `on_line` off the line, run the other way, or be no longer than `on_line` (a short arc wholly
/// past the line). A segment with an end that is not finite leaves the loop as it is.
#[must_use]
pub fn loop_ends_onto_line(
    lp: &Loop2,
    origin: Point2,
    d: UnitVec2,
    reach: f64,
    on_line: f64,
) -> Loop2 {
    let across = |p: Point2| d.cross(p - origin);
    let drawn: Option<Vec<Ends>> = lp.segs.iter().map(Ends::of).collect();
    let Some(drawn) = drawn.filter(|e| e.len() >= 2) else {
        return lp.clone();
    };
    let far = drawn
        .iter()
        .flat_map(|e| [e.start, e.mid])
        .map(across)
        .fold(0.0_f64, |far, s| if s.abs() > far.abs() { s } else { far });
    let side = far.signum();
    let next = lp.segs.iter().zip(&drawn).cycle().skip(1);
    // Where each junction (the end of a segment, the start of the next) would go, worked from
    // the loop as drawn.
    let mut moves: Vec<Option<Point2>> = lp
        .segs
        .iter()
        .zip(&drawn)
        .zip(next)
        .map(|((s, e), (t, f))| {
            let past = -across(e.end) * side;
            if !(past > 0.0 && past < reach) {
                return None;
            }
            let q = onto_line(s, t, e.end, origin, d)?;
            (q.distance(e.end) < reach && f.start.distance(q) < reach).then_some(q)
        })
        .collect();
    // Each round takes back at least one move, so there are at most as many as junctions.
    loop {
        // The move at each segment's start: the junction before it.
        let before: Vec<Option<Point2>> = moves
            .last()
            .into_iter()
            .chain(moves.iter().take(moves.len().saturating_sub(1)))
            .copied()
            .collect();
        let built: Vec<Seg2> = lp
            .segs
            .iter()
            .zip(before.iter().zip(&moves))
            .map(|(s, (start, end))| {
                let s = start.map_or(*s, |q| s.with_start(q));
                end.map_or(s, |q| s.with_end(q))
            })
            .collect();
        let bad: Vec<bool> = built
            .iter()
            .zip(lp.segs.iter().zip(&drawn))
            .zip(before.iter().zip(&moves))
            .map(|((s2, (s, e)), (start, end))| {
                let Some(e2) = Ends::of(s2) else {
                    return true;
                };
                (start.is_some() && across(e2.start).abs() > on_line)
                    || (end.is_some() && across(e2.end).abs() > on_line)
                    || turns_back_or_vanishes((s, e), (s2, &e2), on_line)
            })
            .collect();
        let after = bad.iter().cycle().skip(1);
        let mut kept = true;
        for ((m, &here), &there) in moves.iter_mut().zip(&bad).zip(after) {
            if (here || there) && m.take().is_some() {
                kept = false;
            }
        }
        if kept {
            return Loop2 { segs: built };
        }
    }
}

/// A segment's start, middle and end.
struct Ends {
    start: Point2,
    mid: Point2,
    end: Point2,
}

impl Ends {
    fn of(s: &Seg2) -> Option<Self> {
        Some(Self {
            start: s.start()?,
            mid: s.point(0.5)?,
            end: s.end()?,
        })
    }
}

/// Where the junction `p` of `s` and `t` goes on the line: to where the circle of the one arc
/// meets it nearest `p`, else to the foot of `p`. `None` for two lines or two arcs, or a circle
/// that misses the line.
fn onto_line(s: &Seg2, t: &Seg2, p: Point2, origin: Point2, d: UnitVec2) -> Option<Point2> {
    match (*s, *t) {
        (Seg2::Line { .. }, Seg2::Line { .. }) | (Seg2::Arc { .. }, Seg2::Arc { .. }) => None,
        (Seg2::Arc { centre, radius, .. }, _) | (_, Seg2::Arc { centre, radius, .. }) => {
            let [q0, q1] = line_meets_circle(origin, d, Circle { centre, radius })?;
            Some(if q0.distance(p) <= q1.distance(p) {
                q0
            } else {
                q1
            })
        }
        _ => Some(origin + *d * d.dot(p - origin)),
    }
}

/// Whether the second segment, the first with its ends moved, runs the other way or is no longer
/// than `tol`: an arc whose sweep changed sign or is shorter than `tol`, any other segment whose
/// chord did.
fn turns_back_or_vanishes((s, e): (&Seg2, &Ends), (s2, e2): (&Seg2, &Ends), tol: f64) -> bool {
    if let (
        Seg2::Arc { sweep, .. },
        Seg2::Arc {
            radius,
            sweep: sweep2,
            ..
        },
    ) = (*s, *s2)
    {
        return sweep * sweep2 <= 0.0 || (sweep2 * radius).abs() <= tol;
    }
    let (c, c2) = (e.end - e.start, e2.end - e2.start);
    c.dot(c2) <= 0.0 || fmath::hypot(c2.x, c2.y) <= tol
}
