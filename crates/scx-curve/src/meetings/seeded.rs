// Written for solidcorex. Apache-2.0.
//! The sampled arm of [`DecisionSite::MeetingsSeeded`] (row PF4563): where two curves meet,
//! found as the pin's `Curve::global_curve_intersect` finds them (`global_curve_intersect_body`
//! with `CciGlobalSolver`), not by the certified search of [`Curve::proved_places`]. Nothing
//! here is proved: a pair of leaves whose local solves find no meeting is taken to hold none.
//!
//! - **Leaves** (the pin's curve cache, `make_curve_cache`): each curve over its range is cut
//!   at its hull breaks ([`hull_breaks`]: a NURBS curve's knots, a conic's quarter turns), and
//!   a piece is halved while it turns more than [`LEAF_TURN_DEG`], down to [`MIN_RATIO`] of
//!   the range. A leaf's box is the hull of its control points ([`piece_points`]).
//! - **Pairs** (`SM_SO_INTERSECTION_TEST`): a leaf of each curve whose boxes, one grown by the
//!   reach, meet.
//! - **One pair** (the pin's easy exit): where one pair is all, and its leaves are not both
//!   whole ranges (`[B162]`), its local solve is the answer when it finds no meeting, or one
//!   that is tight (within a thousandth of the reach) or crossing at more than
//!   [`TANGENT_DEG`]. Neither curve is searched for overlaps then.
//! - **Overlaps.** Otherwise the overlaps are [`Search::overlaps`]' (they stand in for the
//!   pin's `global_coincidence_checker`, row PF4563 slice 2), read under the caller's mode,
//!   and the pairs are solved over the parts of this curve outside them.
//! - **Local solve** (`SmCCIGlobalSolver::LocalSolve`): the leaves' chords decide whether one
//!   meeting only is possible (the chords part by more than the leaves turn); ends of the
//!   curves (a range's end, a corner) that meet within the reach and whose chords' crossing
//!   lies past them are a meeting there; each end of a curve is dropped on the other leaf
//!   ([`steer_foot`], the pin's `local_point_solve`); and the meetings are polished from the
//!   pin's guesses (the chords' crossing where one is possible, else the middles and the four
//!   pairs of ends) to the curves' nearest approach ([`Search::polished`], the pin's
//!   `local_curve_intersect`), kept within the reach and by the pin's `filter_solution`.
//! - **Reading.** The meetings within the reach of each other are one, the nearest kept.
//!
//! Left to later slices of row PF4563: the pin's coincidence checks (`simple_coincidence_checker`
//! inside a pair, `global_coincidence_checker` and the interval trim), the extra tangent guess
//! (`find_additional_cc_tangent_guess`), the end test's low-degree tangent case, the analytic
//! replacement of NURBS curves that are lines or arcs (`CreateAnalyticCurve`), and the pin's
//! combining phases after its solve.

use scx_algo::geom::line::line_line_closest_point;
use scx_num::cert::{Licence, Unproved};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::line::line_closest_point;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQ, EFF_ZERO_SQRT};
use scx_num::tol::are_same;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::{Pair, Ranged, Route, Search};
use crate::proximity::{hull_breaks, piece_points, steer_foot};
use crate::{Curve, CurveError};

/// The pin's curve-cache angular tolerance, in degrees: the most a leaf turns
/// (`make_curve_cache`, "angle tolerance 15 degrees").
const LEAF_TURN_DEG: f64 = 15.0;

/// The pin's curve cache's least parametric ratio (`make_curve_cache`, `0.0001`): a piece no
/// longer than this share of its range is not halved.
const MIN_RATIO: f64 = 1e-4;

/// The pin's angle, in degrees, within which a lone meeting's tangents are near tangency, so
/// that the curves are searched further (`global_curve_intersect_body`, "within 20 degrees").
const TANGENT_DEG: f64 = 20.0;

/// The pin's angular tolerance in degrees (`ANG_TOL_DEG`): two tangents closer than this at a
/// joint or a closed range's seam are one direction.
const ANG_TOL_DEG: f64 = 0.5;

/// How an end of a leaf's interval meets what lies past it (the pin's end continuities).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Join {
    /// The end of the range (`SM_CT_DISCONTINUOUS`).
    Gap,
    /// A corner of the curve (`C0`).
    Corner,
    /// The curve runs on smoothly.
    Smooth,
}

/// A leaf of a curve: its interval, the box of its control points, how far it turns, in
/// degrees, and how its ends join on.
#[derive(Clone, Copy, Debug)]
pub(super) struct Leaf {
    over: Extent1d,
    bx: Extent3d,
    turn: f64,
    joins: [Join; 2],
}

/// Each curve's leaves (module docs), where the sampled arm answers: one of the curves is a
/// NURBS curve (two analytic curves are answered by the pin's exact analytic intersector,
/// whose counterpart is the certified search), both ranges have length, and both curves' hulls
/// are read. `None` leaves the call to the certified route.
pub(super) fn leaves_of(search: &Search<'_, '_>) -> Option<Leaves> {
    if !search.c.iter().any(|c| matches!(c.curve, Curve::Nurbs(_))) {
        return None;
    }
    Some([leaves(&search.c[0])?, leaves(&search.c[1])?])
}

/// Each curve's leaves, in order.
pub(super) type Leaves = [Vec<Leaf>; 2];

/// The sampled arm of `DecisionSite::MeetingsSeeded` beside the certified route (module docs),
/// on the curves' `leaves` ([`leaves_of`]).
pub(super) fn route(
    search: &mut Search<'_, '_>,
    licence: &Licence<'_>,
    leaves: Leaves,
) -> Result<Unproved<Route>, CurveError> {
    let reach = search.reach;
    let [a, b] = leaves;
    let mut pairs = Vec::new();
    for (i, x) in a.iter().enumerate() {
        let Some(grown) = x.bx.expanded(reach) else {
            continue;
        };
        for (j, y) in b.iter().enumerate() {
            search.stop.check()?;
            search.budget.charge(1)?;
            if grown.intersect(y.bx).is_some() {
                pairs.push((i, j));
            }
        }
    }
    let mut out = Route::default();
    let whole = [search.c[0].over, search.c[1].over];
    if let [(i, j)] = pairs[..]
        && let (Some(x), Some(y)) = (a.get(i), b.get(j))
    {
        // one leaf of each over the whole ranges may hold several meetings or an overlap
        let single = !(x.over == whole[0] && y.over == whole[1]);
        if single {
            let found = search.local(x, y, whole)?;
            let done = match found[..] {
                [] => true,
                [m] => m.gap <= reach / 1000.0 || !search.near_tangent(m, TANGENT_DEG),
                _ => false,
            };
            if done {
                out.points = found;
                return Ok(licence.unproved(out));
            }
        }
    } else if pairs.is_empty() {
        return Ok(licence.unproved(out));
    }
    let overlaps = search.overlaps()?;
    let mut roots = Vec::new();
    for part in search.outside(&overlaps) {
        for &(i, j) in &pairs {
            let (Some(x), Some(y)) = (a.get(i), b.get(j)) else {
                continue;
            };
            if x.over.intersect(part).is_some() {
                roots.extend(search.local(x, y, [part, whole[1]])?);
            }
        }
    }
    // the nearest of the meetings within the reach of each other
    roots.sort_by(|x, y| x.gap.total_cmp(&y.gap));
    let mut kept: Vec<Pair> = Vec::new();
    for x in roots {
        if !kept.iter().any(|y| search.same(*y, x)) {
            kept.push(x);
        }
    }
    out.points = kept;
    out.overlaps = overlaps;
    Ok(licence.unproved(out))
}

/// The leaves of a curve over its range (module docs), in order; `None` where its range has
/// no length or its hull is not read.
fn leaves(c: &Ranged<'_>) -> Option<Vec<Leaf>> {
    if c.over.length() <= 0.0 || c.over.length().is_nan() {
        return None;
    }
    let cuts = hull_breaks(c.curve, c.over.min(), c.over.max())?;
    let floor = MIN_RATIO * c.over.length();
    let mut out: Vec<Leaf> = Vec::new();
    for (&x, &y) in cuts.iter().zip(cuts.iter().skip(1)) {
        let mut todo = vec![(x, y)];
        while let Some((x, y)) = todo.pop() {
            let turn = turn_deg(c.curve, x, y);
            if turn > LEAF_TURN_DEG && y - x > floor {
                let m = 0.5 * (x + y);
                todo.push((m, y));
                todo.push((x, m));
                continue;
            }
            let (points, rounding) = piece_points(c.curve, x, y)?;
            let bx = Extent3d::hull(points)?.expanded(rounding)?;
            let over = Extent1d::new(x, y)?;
            out.push(Leaf {
                over,
                bx,
                turn,
                joins: [Join::Smooth; 2],
            });
        }
    }
    // the ends of the range, its corners, and on a closed range its seam where smooth
    let seam_smooth = c.closed
        && angle_deg(
            c.curve.jet::<1>(c.over.min(), Approach::Above).d[0],
            c.curve.jet::<1>(c.over.max(), Approach::Below).d[0],
        ) < ANG_TOL_DEG;
    let corner = |t: f64| {
        angle_deg(
            c.curve.jet::<1>(t, Approach::Below).d[0],
            c.curve.jet::<1>(t, Approach::Above).d[0],
        ) >= ANG_TOL_DEG
    };
    for leaf in &mut out {
        for (k, t) in [leaf.over.min(), leaf.over.max()].into_iter().enumerate() {
            let at_end = t == c.over.min() || t == c.over.max();
            let join = match () {
                () if at_end && seam_smooth => Join::Smooth,
                () if at_end => Join::Gap,
                () if cuts.contains(&t) && corner(t) => Join::Corner,
                () => Join::Smooth,
            };
            if let Some(j) = leaf.joins.get_mut(k) {
                *j = join;
            }
        }
    }
    Some(out)
}

/// The angle between two directions, in degrees; zero where either has no length.
fn angle_deg(x: Vec3, y: Vec3) -> f64 {
    let (nx, ny) = (x.length(), y.length());
    if nx > 0.0 && ny > 0.0 {
        fmath::acos((x.dot(y) / (nx * ny)).clamp(-1.0, 1.0)).to_degrees()
    } else {
        0.0
    }
}

/// How far `curve` turns over `[x, y]`, in degrees: the angles between its tangents at the
/// ends and the middle, added (as the pin's tessellation reads a span's turn).
fn turn_deg(curve: &Curve, x: f64, y: f64) -> f64 {
    let d = |t: f64, side| curve.jet::<1>(t, side).d[0];
    let m = 0.5 * (x + y);
    let mid = d(m, Approach::Above);
    angle_deg(d(x, Approach::Above), mid) + angle_deg(mid, d(y, Approach::Below))
}

/// One leaf's interval within its range, with its chord and how its ends join on: `None`
/// where they do not meet, or meet in one value.
struct Span {
    ivl: Extent1d,
    start: Point3,
    end: Point3,
    joins: [Join; 2],
}

impl Span {
    fn of(curve: &Curve, leaf: &Leaf, within: Extent1d) -> Option<Self> {
        let mut joins = leaf.joins;
        if leaf.over.min() <= within.min() {
            joins[0] = Join::Gap;
        }
        if leaf.over.max() >= within.max() {
            joins[1] = Join::Gap;
        }
        let ivl = leaf.over.intersect(within)?;
        if are_same(ivl.min(), ivl.max()) {
            return None;
        }
        Some(Self {
            ivl,
            start: curve.point(ivl.min()),
            end: curve.point(ivl.max()),
            joins,
        })
    }

    fn chord(&self) -> Vec3 {
        self.end - self.start
    }
}

impl Search<'_, '_> {
    /// Whether the curves' tangents at `x` lie within `deg` degrees of one line.
    fn near_tangent(&self, x: Pair, deg: f64) -> bool {
        let [a, b] = &self.c;
        let u = a.curve.jet::<1>(x.t[0], Approach::Above).d[0];
        let v = b.curve.jet::<1>(x.t[1], Approach::Above).d[0];
        if u.length_squared() < EFF_ZERO_SQ || v.length_squared() < EFF_ZERO_SQ {
            return false;
        }
        let angle = angle_deg(u, v);
        angle < deg || angle > 180.0 - deg
    }

    /// `SmCCIGlobalSolver::LocalSolve` on leaves `x` and `y` within `within` (module docs).
    fn local(
        &mut self,
        x: &Leaf,
        y: &Leaf,
        within: [Extent1d; 2],
    ) -> Result<Vec<Pair>, CurveError> {
        let reach = self.reach;
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        let (Some(s1), Some(s2)) = (Span::of(a, x, within[0]), Span::of(b, y, within[1])) else {
            return Ok(Vec::new());
        };
        let (v1, v2) = (s1.chord(), s2.chord());
        let short = |v: Vec3| v.length_squared() < EFF_ZERO_SQ;
        let mut ang = if short(v1) || short(v2) {
            core::f64::consts::FRAC_PI_2
        } else {
            angle_deg(v1, v2).to_radians()
        };
        if ang > core::f64::consts::FRAC_PI_2 {
            ang = core::f64::consts::PI - ang;
        }
        let turn = x.turn + y.turn;
        // whether the chords part by more than the leaves turn: one meeting at most
        let only_one = if turn < EFF_ZERO * 100.0 {
            v1.length().min(v2.length()) * ang > reach
        } else {
            let scaled = 100.0 * EFF_ZERO * (1.0 + v1.max_dimension().max(v2.max_dimension()));
            ang.to_degrees() * 0.99 > turn + scaled
        };
        let mut out = Vec::new();
        if let Some(m) = self.ends_meeting(&s1, &s2, only_one, turn) {
            out.push(m);
            return Ok(out);
        }
        // each end of a curve dropped on the other leaf
        let mut at_ends = Vec::new();
        let ends = [
            (true, false, s1.joins[0] != Join::Smooth),
            (true, true, s1.joins[1] == Join::Gap),
            (false, false, s2.joins[0] != Join::Smooth),
            (false, true, s2.joins[1] == Join::Gap),
        ];
        let boxes = [x.bx, y.bx];
        for (on_first, at_max, is_end) in ends {
            let (own, other, other_curve) = if on_first {
                (&s1, &s2, b)
            } else {
                (&s2, &s1, a)
            };
            let t = if at_max { own.ivl.max() } else { own.ivl.min() };
            let p = if at_max { own.end } else { own.start };
            let other_box = if on_first { boxes[1] } else { boxes[0] };
            let near = Extent3d::from_point(p).is_some_and(|q| q.min_distance(&other_box) < reach);
            if !(is_end && near) {
                continue;
            }
            self.budget.charge(1)?;
            let (lo, hi) = (other.ivl.min(), other.ivl.max());
            let s = steer_foot(other_curve, (lo, hi), p, other.ivl.mid());
            let gap = other_curve.point(s).distance(p);
            if gap >= reach {
                continue;
            }
            let interior = !(are_same(s, lo) || are_same(s, hi));
            if !(gap < reach / 100.0 || interior) {
                continue;
            }
            let m = Pair {
                t: if on_first { [t, s] } else { [s, t] },
                gap,
            };
            if only_one {
                let chord = own.chord();
                let q = other_curve.point(s);
                let past = line_closest_point(own.start, chord, q)
                    .is_none_or(|u| u < EFF_ZERO || u > 1.0 - EFF_ZERO);
                if past {
                    out.push(m);
                    return Ok(out);
                }
            }
            at_ends.push(m);
        }
        // the guesses: the chords' crossing where one meeting is possible, else the middles
        // and the four pairs of ends
        let guesses: Vec<[f64; 2]> = if only_one {
            let (u, w) = line_line_closest_point(s1.start, v1, s2.start, v2).unwrap_or((0.5, 0.5));
            vec![[
                s1.ivl.evaluate(u.clamp(0.0, 1.0)),
                s2.ivl.evaluate(w.clamp(0.0, 1.0)),
            ]]
        } else {
            [(0.5, 0.5), (0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)]
                .into_iter()
                .map(|(u, w)| [s1.ivl.evaluate(u), s2.ivl.evaluate(w)])
                .collect()
        };
        let at = [s1.ivl, s2.ivl];
        let found_end = !at_ends.is_empty();
        let mut added = false;
        for t in guesses {
            self.stop.check()?;
            self.budget.charge(1)?;
            let from = Pair {
                t,
                gap: self.gap(t),
            };
            let m = self.polished(from, at);
            if m.gap >= reach || m.gap.is_nan() {
                continue;
            }
            let on_ends = at[0].is_value_on_boundary(m.t[0], EFF_ZERO).0
                && at[1].is_value_on_boundary(m.t[1], EFF_ZERO).0;
            // a meeting run to both ends where an end's drop found a closer one
            let nasty_end = on_ends && found_end && m.gap > reach / 100.0;
            if self.kept_by_filter(m, &s1, &s2) && !nasty_end {
                if !out
                    .iter()
                    .any(|y: &Pair| are_same(y.t[0], m.t[0]) && are_same(y.t[1], m.t[1]))
                {
                    out.push(m);
                }
                added = true;
            }
        }
        if !added || !only_one {
            out.extend(at_ends);
        }
        Ok(out)
    }

    /// The pin's quick test of a pair of leaves both ending at a gap: two such ends within the
    /// reach of each other, where one meeting only is possible (or the chords run back at a
    /// small turn), and the chords' crossing lies at or past both ends, are the meeting.
    fn ends_meeting(&self, s1: &Span, s2: &Span, only_one: bool, turn: f64) -> Option<Pair> {
        let reach = self.reach;
        let (v1, v2) = (s1.chord(), s2.chord());
        let gaps = |s: &Span| s.joins.contains(&Join::Gap);
        if v1.length_squared() < EFF_ZERO_SQ || v2.length_squared() < EFF_ZERO_SQ {
            return None;
        }
        if !(gaps(s1) && gaps(s2)) {
            return None;
        }
        for (j1, c1) in s1.joins.iter().enumerate() {
            for (j2, c2) in s2.joins.iter().enumerate() {
                if *c1 != Join::Gap || *c2 != Join::Gap {
                    continue;
                }
                let (p1, t1, d1) = if j1 == 0 {
                    (s1.start, s1.ivl.min(), v1)
                } else {
                    (s1.end, s1.ivl.max(), -v1)
                };
                let (p2, t2, d2) = if j2 == 0 {
                    (s2.start, s2.ivl.min(), v2)
                } else {
                    (s2.end, s2.ivl.max(), -v2)
                };
                let gap = p1.distance(p2);
                if gap >= reach {
                    continue;
                }
                // the pin's further test of low-degree tangent ends is not taken (module docs)
                if !(only_one || (d1.dot(d2) < -EFF_ZERO && turn < 90.0)) {
                    continue;
                }
                let m = Pair { t: [t1, t2], gap };
                let past = |u: f64| !(EFF_ZERO_SQRT..=1.0 - EFF_ZERO_SQRT).contains(&u);
                match line_line_closest_point(s1.start, v1, s2.start, v2) {
                    Some((u, w)) if past(u) && past(w) => return Some(m),
                    None if d1.dot(d2) < EFF_ZERO => {
                        let u = line_closest_point(s1.start, v1, p2).unwrap_or(0.5);
                        if !(EFF_ZERO..=1.0 - EFF_ZERO).contains(&u) {
                            return Some(m);
                        }
                    }
                    Some(_) | None => {}
                }
            }
        }
        None
    }

    /// The pin's `filter_solution`: whether meeting `m` found on spans `s1` and `s2` is kept.
    /// Exact meetings and nearest approaches (the gap square to both tangents within a degree)
    /// are kept; one at a span's end where the curve runs on is dropped where the next span
    /// comes closer; one at a curve's end or corner is kept; any other is dropped.
    fn kept_by_filter(&self, m: Pair, s1: &Span, s2: &Span) -> bool {
        if m.gap < EFF_ZERO {
            return true;
        }
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        let j1 = a.jet::<1>(m.t[0], Approach::Above);
        let j2 = b.jet::<1>(m.t[1], Approach::Above);
        let ((p1, t1), (p2, t2)) = ((j1.point, j1.d[0]), (j2.point, j2.d[0]));
        let big = |v: Vec3| v.max_dimension();
        let scaled = EFF_ZERO
            * (1.0
                + big(p1.to_vec())
                    .max(big(t1))
                    .max(big(p2.to_vec()).max(big(t2)))
                    .max(m.t[0])
                    .max(m.t[1]));
        if m.gap < scaled {
            return true;
        }
        let place = |s: &Span, t: f64| {
            let start = are_same(s.ivl.min(), t);
            let end = are_same(s.ivl.max(), t);
            let mid = !start && !end;
            let next =
                mid || (start && s.joins[0] == Join::Smooth) || (end && s.joins[1] == Join::Smooth);
            (start, end, mid, next)
        };
        let (start1, end1, mid1, next1) = place(s1, m.t[0]);
        let (start2, end2, mid2, next2) = place(s2, m.t[1]);
        let gap = p2 - p1;
        if (!mid1 && next1) || (!mid2 && next2) {
            let unit = |t: Vec3| t.normalized().map_or(Vec3::ZERO, |u| *u);
            let mut u1 = unit(t1);
            if start1 {
                u1 = -u1;
            }
            let mut u2 = unit(t2);
            if start2 {
                u2 = -u2;
            }
            let limit = EFF_ZERO_SQRT;
            if (!mid1 && next1 && u1.dot(gap) > limit) || (!mid2 && next2 && u2.dot(gap) < -limit) {
                return false;
            }
            if !mid1 && next1 && (-u2 - u1).dot(gap) < -limit {
                return false;
            }
            if !mid1 && next1 && next2 && (u2 - u1).dot(gap) < -limit {
                return false;
            }
            if !mid2 && next2 && (u2 + u1).dot(gap) < -limit {
                return false;
            }
            if !mid2 && next2 && next1 && (u2 - u1).dot(gap) < -limit {
                return false;
            }
        }
        let square = |t: Vec3| (90.0 - angle_deg(gap, t)).abs() <= 1.0;
        if square(t1) && square(t2) {
            return true;
        }
        (s1.joins[0] != Join::Smooth && start1)
            || (s1.joins[1] != Join::Smooth && end1)
            || (s2.joins[0] != Join::Smooth && start2)
            || (s2.joins[1] != Join::Smooth && end2)
    }
}
