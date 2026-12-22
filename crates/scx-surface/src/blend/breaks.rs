// Written for solidcorex. Apache-2.0.
//! Where a blend's data may not be proved across: one set of break points for the net, the
//! rails and the march that makes them.
//!
//! A span's certificate reads a Hermite remainder, so the functions it bounds have to be
//! smooth inside it. Three things end that:
//!
//! - **An interior knot of a NURBS spine** ([`spine_knots`]). The station's system is a
//!   function of the spine's point and tangent, so the sections and the feet have one
//!   polynomial piece's derivatives below the knot and another's above it. Every span ends
//!   there, and an end at one reads each side's own series.
//! - **A line where an analytic support's formulas change** ([`homes`]), a quarter turn's. The
//!   feet's points run on smoothly across it, and their parameters do not: the parameter is
//!   only `C1` there. The net stores points and is not concerned. A rail's proof reads the
//!   arc's formula on past the line and adds what the parameter moves by
//!   ([`HomeArc::moved`]).
//! - **An interior knot line of a NURBS support**. Past it the home piece's polynomial is
//!   another surface, so a box that leaves the piece is refused ([`leaves_piece`]) and the
//!   crossing is a joint ([`super::RailJoint`]).

use scx_curve::arcs::HomeArc;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::ParamAxis;

use super::spine::Spine;
use super::{Blend, KnotLine, station};
use crate::Surface;
use crate::patch::Patch;
use crate::procedural::base;

/// The interior knots of `kv` strictly between `lo` and `hi`, increasing, each once.
fn knots(kv: &KnotVector, lo: f64, hi: f64) -> impl DoubleEndedIterator<Item = f64> {
    let (d, knots) = (kv.domain(), kv.knots());
    let from = knots.partition_point(|&k| k <= lo.max(d.min()));
    let to = knots.partition_point(|&k| k < hi.min(d.max())).max(from);
    let inside = knots.get(from..to).unwrap_or(&[]);
    inside
        .iter()
        .enumerate()
        .filter(|&(i, k)| i == 0 || inside.get(i - 1) != Some(k))
        .map(|(_, &k)| k)
}

/// The interior knots of `spine` strictly between `lo` and `hi`, increasing, each once; none
/// for a spine of one formula.
pub(super) fn spine_knots(spine: &Spine, lo: f64, hi: f64) -> impl DoubleEndedIterator<Item = f64> {
    spine.breaks(lo, hi).into_iter()
}

/// Whether the box `u x v` runs past the domain of NURBS `s` along either axis; an analytic
/// kind has no domain to run past. Past it the support is its end piece's polynomial
/// continued ([`super::station::in_piece`]).
pub(super) fn past_domain(s: &Surface, u: Ivl, v: Ivl) -> bool {
    let Surface::Nurbs(n) = s else {
        return false;
    };
    [(ParamAxis::U, u), (ParamAxis::V, v)]
        .into_iter()
        .any(|(axis, x)| {
            let d = n.knot_vector(axis).domain();
            !(x.lo >= d.min() && x.hi <= d.max())
        })
}

/// Whether `to` is past an interior knot line of `s` from the piece holding `from`, along
/// either axis. The piece is taken from above at a line, as a station's is. Past the domain's
/// end the end piece is the surface, and a kind with one parametrisation has no pieces.
pub(super) fn leaves_piece(s: &Surface, from: Point2, to: Point2) -> bool {
    leaves_piece_on(s, from, to, [false; 2])
}

/// [`leaves_piece`], except along an axis where `on_line` holds: `from` stands on a knot
/// line there and its piece is read on past that line, so crossing that one line is not
/// leaving the piece (a foot on a line, read on the side the pin's `sm_SidedSpan` takes,
/// row PF4559); any other line still is.
pub(super) fn leaves_piece_on(s: &Surface, from: Point2, to: Point2, on_line: [bool; 2]) -> bool {
    let Surface::Nurbs(n) = s else {
        return false;
    };
    let [on_u, on_v] = on_line;
    [
        (ParamAxis::U, from.x, to.x, on_u),
        (ParamAxis::V, from.y, to.y, on_v),
    ]
    .into_iter()
    .any(|(axis, a, b, on)| {
        let kv = n.knot_vector(axis);
        let other = |k: &f64| !(on && *k == a);
        !a.is_finite()
            || b.is_nan()
            || if b < a {
                knots(kv, b, a.next_up()).any(|k| other(&k))
            } else {
                knots(kv, a, b).any(|k| other(&k))
            }
    })
}

/// The knot vector unknown `i`'s (`u1, v1, u2, v2`) support has along it, where that is a
/// NURBS surface.
fn knots_of(blend: &Blend, i: usize) -> Option<&KnotVector> {
    let Surface::Nurbs(n) = blend.supports().get(i / 2)?.surface() else {
        return None;
    };
    Some(n.knot_vector(if i.is_multiple_of(2) {
        ParamAxis::U
    } else {
        ParamAxis::V
    }))
}

/// Whether `k` is an interior knot of `kv`: neither end of its domain, where the end span's
/// polynomial runs on.
fn interior(kv: &KnotVector, k: f64) -> bool {
    let d = kv.domain();
    d.min() < k && k < d.max()
}

/// How often the knot `k` stands in `kv`.
fn multiplicity(kv: &KnotVector, k: f64) -> usize {
    let ks = kv.knots();
    ks.partition_point(|&q| q <= k) - ks.partition_point(|&q| q < k)
}

/// Whether the second partials of a NURBS support may differ on the two sides of its interior
/// knot line `k`: where it is at most `C1`, the knot's multiplicity plus two above the
/// degree. The round's centre is `S + r n`, and the normal's derivative reads `S`'s second
/// partials, so across such a line, a crease, the feet's uv derivative along `t` may take two
/// values though the rail runs on smoothly on the surface: a face's rim, past which its
/// support runs on as its ruled extension, or a simple knot of a quadratic support (t2
/// 1218zzBQ, row PF5616).
fn creased(kv: &KnotVector, k: f64) -> bool {
    interior(kv, k) && multiplicity(kv, k) + 2 > kv.degree()
}

/// Whether the partials to `order` of unknown `i`'s support differ on the two sides of its
/// knot line `k`, `C^(p - multiplicity)` there.
pub(super) fn breaks_to(blend: &Blend, i: usize, k: f64, order: usize) -> bool {
    knots_of(blend, i).is_some_and(|kv| order + multiplicity(kv, k) > kv.degree())
}

/// The interior knot of `kv` nearest `a` and the shorter of the two spans beside it.
fn nearest(kv: &KnotVector, a: f64) -> Option<(f64, f64)> {
    let ks = kv.knots();
    let above = ks.partition_point(|&q| q < a);
    let k = [above.checked_sub(1), Some(above)]
        .into_iter()
        .flatten()
        .filter_map(|j| ks.get(j).copied())
        .filter(|&k| interior(kv, k))
        .min_by(|p, q| (a - p).abs().total_cmp(&(a - q).abs()))?;
    let low = ks.partition_point(|&q| q < k).checked_sub(1);
    let below = ks.get(low?)?;
    let next = ks.get(ks.partition_point(|&q| q <= k))?;
    Some((k, (k - below).min(next - k)))
}

/// Per unknown (`u1, v1, u2, v2`), the interior knot of its NURBS support on whose line the
/// foot of the station `x` at `t` stands: the ONE answer to that question for the net's
/// knots, a sampled rate, the end of a sampled step and the start of the next, so they name
/// the same line (row PF6126, t2 1221zzXC).
///
/// It is the knot nearest the coordinate, where the two are apart by no more than
/// - `1e-9` of the shorter span beside the knot: the pin's margin (`sm_FeetOnKnots`,
///   `1e-9 (1 + |k|)`) in the line's own units, so it does not grow with the parameter's
///   origin; or
/// - how far the coordinate itself is uncertain ([`super::station::uncertainty`]), and less
///   than half that span, so the foot stands by no other line;
///
/// and never by more than the pin's margin. The uncertainty is asked only between the two
/// margins, a foot hard by a line or a parameter far from its origin.
pub(super) fn lines_at(blend: &Blend, t: f64, x: [f64; 4]) -> [Option<f64>; 4] {
    let mut unsure = None;
    core::array::from_fn(|i| {
        let a = at(x, i);
        let (k, span) = nearest(knots_of(blend, i)?, a)?;
        let apart = (a - k).abs();
        let near = apart <= 1e-9 * span
            || apart < 0.5 * span
                && apart
                    <= at(
                        *unsure.get_or_insert_with(|| station::uncertainty(blend, t, x)),
                        i,
                    );
        // (a coordinate that is no number stands on no line)
        (near && apart <= station::on_knot(k)).then_some(k)
    })
}

/// [`lines_at`], each with whether its line is a crease ([`creased`]: the feet's derivative
/// along `t` may take two values there, one per piece; row PF5616, t2 1218zzDV).
///
/// Scope (t2 1218zzEV): ONE line per coordinate, the nearest; [`super::Blend::feet_sides`]
/// classifies the foot against it alone, and an identified contact may name another line
/// for its unknown in its place. Other knots near by are not classified: the enclosures still
/// refuse a box that meets one of them ([`super::station::offsets_on`] reads each foot in its
/// home span, past the classified line only), so they guard the home span rather than choose
/// a piece.
pub(super) fn knots_near(blend: &Blend, t: f64, x: [f64; 4]) -> [Option<(f64, bool)>; 4] {
    let lines = lines_at(blend, t, x);
    core::array::from_fn(|i| {
        let k = lines.get(i).copied().flatten()?;
        Some((k, is_crease(blend, i, k)))
    })
}

/// [`super::Blend::crease_between`]: the first crease crossed from the station `from` at `t`
/// to `to`, by the share of the way, but for the one line `from`'s foot stands on
/// ([`lines_at`]). A line the support turns across at `from`'s foot is none of these: there
/// the ball passes from one piece to the other at a joint of its own
/// ([`super::Blend::rail_joint_sampled`], which asks the same test), looked for from a knot
/// before the line.
pub(super) fn crease_between(
    blend: &Blend,
    t: f64,
    from: [f64; 4],
    to: [f64; 4],
) -> Option<(usize, f64)> {
    let mut on = None;
    let mut best: Option<(f64, (usize, f64))> = None;
    for i in 0..4 {
        let (a, b) = (at(from, i), at(to, i));
        let Some(kv) = knots_of(blend, i).filter(|_| a != b) else {
            continue;
        };
        let ks = kv.knots();
        let (lo, hi) = (a.min(b), a.max(b));
        let ks = ks
            .get(ks.partition_point(|&q| q < lo)..ks.partition_point(|&q| q <= hi))
            .unwrap_or_default();
        let meets = |k: f64, on: &mut Option<[Option<f64>; 4]>| {
            creased(kv, k)
                && on
                    .get_or_insert_with(|| lines_at(blend, t, from))
                    .get(i)
                    .copied()
                    .flatten()
                    != Some(k)
                && !turns_at(blend, i, k, at(from, i ^ 1))
        };
        let first = if a < b {
            ks.iter().copied().find(|&k| meets(k, &mut on))
        } else {
            ks.iter().rev().copied().find(|&k| meets(k, &mut on))
        };
        if let Some(k) = first {
            let share = (k - a) / (b - a);
            if best.is_none_or(|(s, _)| share < s) {
                best = Some((share, (i, k)));
            }
        }
    }
    best.map(|(_, line)| line)
}

/// Whether unknown `i`'s support turns across its knot line `k` at the foot's other
/// coordinate `other` ([`scx_nurbs_surface::NurbsSurface::turns_across`]).
fn turns_at(blend: &Blend, i: usize, k: f64, other: f64) -> bool {
    let axis = if i.is_multiple_of(2) {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    blend
        .supports()
        .get(i / 2)
        .is_some_and(|s| matches!(s.surface(), Surface::Nurbs(n) if s.may_turn(axis) && n.turns_across(axis, k, other)))
}

/// Whether the knot `k` of unknown `i`'s support is a crease ([`creased`]).
pub(super) fn is_crease(blend: &Blend, i: usize, k: f64) -> bool {
    knots_of(blend, i).is_some_and(|kv| creased(kv, k))
}

/// `x`'s `i`th value (`NaN` past its end).
fn at(x: [f64; 4], i: usize) -> f64 {
    x.get(i).copied().unwrap_or(f64::NAN)
}

/// The net's first span ends strictly between `lo` and `hi`, increasing, each once: the
/// spine's breaks ([`spine_knots`]: a NURBS spine's interior knots, and a joined spine's
/// joints whatever its pieces' kinds, row `PF2489`) and its own domain's ends where it has
/// them (row `PF1988`). The end piece's
/// polynomial is the spine past its domain, so no proof needs a domain end; the net still
/// cuts there (where the round leaves its own edge), and a rail joint met within a box
/// holding one is placed on it, so no span of the net is a sliver.
pub(super) fn net_breaks(spine: &Spine, lo: f64, hi: f64) -> Vec<f64> {
    let [start, end] = spine.ends();
    let inside = |t: f64| lo < t && t < hi;
    let mut out: Vec<f64> = start.filter(|&t| inside(t)).into_iter().collect();
    out.extend(spine_knots(spine, lo, hi));
    out.extend(end.filter(|&t| inside(t)));
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// Whether `t` is an interior knot of `spine`: the two sides' series are then of two
/// polynomials.
pub(super) fn at_spine_knot(spine: &Spine, t: f64) -> bool {
    spine_knots(spine, t.next_down(), t.next_up())
        .next()
        .is_some()
}

/// The one-sided difference at `t` of values `x` there, `near` at `t + h` and `far` at
/// `t + 2h` (`h` negative for the side below): of the second order, `(-3 x + 4 near - far) /
/// 2h`, or of the first, `(near - x) / h`, where the farther value was not found. `combine`
/// sums its rows by their weights and divides by its step. How a sampled derivative is read
/// at or by a spine knot, on one piece only, where a central difference would mix the two
/// pieces' derivatives (rows PF4398 for the net's knots, PF4411 for the trace's rail knots).
pub(super) fn one_sided<T>(
    x: &T,
    near: &T,
    far: Option<&T>,
    h: f64,
    combine: impl Fn(&[(&T, f64)], f64) -> T,
) -> T {
    match far {
        Some(f) => combine(&[(x, -3.0), (near, 4.0), (f, -1.0)], 2.0 * h),
        None => combine(&[(x, -1.0), (near, 1.0)], h),
    }
}

/// Whether the spine's second derivative is one value at `t`: at an interior knot of degree
/// `p` and multiplicity `m` the derivatives up to the `p - m`th are. The feet are a function
/// of the spine's point and tangent, so their derivative along it is then one value too.
fn turns_smoothly(spine: &Spine, t: f64) -> bool {
    !at_spine_knot(spine, t) || spine.smooth_at(t)
}

/// Per unknown (`u1, v1, u2, v2`), the arc whose formula a box about `x` is read with; `None`
/// where the direction has one formula or is a NURBS surface's.
pub(super) fn homes(blend: &Blend, x: [f64; 4]) -> [Option<HomeArc>; 4] {
    let [s1, s2] = blend.supports();
    let [u1, v1, u2, v2] = x;
    let arc = |s: &super::Support, axis, at| base::arcs(s.surface(), axis).map(|a| a.home(at));
    [
        arc(s1, ParamAxis::U, u1),
        arc(s1, ParamAxis::V, v1),
        arc(s2, ParamAxis::U, u2),
        arc(s2, ParamAxis::V, v2),
    ]
}

/// The box `x` of feet's parameters and their rates `dx`, enclosed with the arcs `from`, with
/// the arcs `to` ([`homes`]); `None` where a direction's two arcs do not meet.
pub(super) fn carried(
    to: [Option<HomeArc>; 4],
    from: [Option<HomeArc>; 4],
    mut x: [Ivl; 4],
    mut dx: [Ivl; 4],
) -> Option<([Ivl; 4], [Ivl; 4])> {
    for (((h, o), x), dx) in to.iter().zip(&from).zip(&mut x).zip(&mut dx) {
        if let (Some(h), Some(o)) = (h, o)
            && h != o
        {
            (*x, *dx) = h.carry(*o, *x, *dx)?;
        }
    }
    Some((x, dx))
}

/// Whether the box `inner` lies in `outer`.
pub(super) fn within(inner: [Ivl; 4], outer: [Ivl; 4]) -> bool {
    inner
        .iter()
        .zip(&outer)
        .all(|(i, o)| o.lo <= i.lo && i.hi <= o.hi)
}

/// An end foot placed on the knot line its run arrives at ([`Blend::end_on_line`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EndOnLine {
    /// The foot's parameters, on the line.
    pub foot: Point2,
    /// The farthest its point stands from the end's points, rounded up, in mm: what the
    /// foot's reading and its move are out by together. It is spent from the allowance the
    /// end was placed within, so the closing piece has only the rest.
    pub off: f64,
}

impl Blend {
    /// The foot `foot` of a run's end on support `support`, read by inversion, on the interior
    /// knot line the run arrives at from the foot `from`; `None` where the foot is to be kept
    /// as it was read (row PF6047).
    ///
    /// An end standing on a knot line is read on it only to the inversion's rounding, which
    /// can put it a unit in the last place past the line, off the piece the run arrives on, and
    /// the closing piece ([`Blend::tangent_close`]) is then refused for a crossing the run does
    /// not make. The pin reads such a foot on the side it moves in (`sm_FeetOnKnots`) and moves
    /// nothing; here its margin (`1e-9 (1 + |k|)`) only finds the lines the foot may stand on.
    /// It is a length of the parameter, not of space: it can hold a whole patch. So a
    /// coordinate is moved only where all of these name one line:
    ///
    /// - the run crosses that line and no other on its way to the foot (a foot short of a line
    ///   is on its piece already, and one past the domain's end is on the end piece, which runs
    ///   on there: neither is moved);
    /// - the line is within the margin;
    /// - no other line within the margin at or past the foot, a domain's end included, may be
    ///   the end's too. One is ruled out only where it is proved farther than the allowance
    ///   `within` from one of `ends` (a lower distance, [`station::clearance`]): one whose
    ///   enclosure straddles the allowance, or has no enclosure, leaves the foot as read. Where
    ///   the foot is past a line along both parameters each rival is asked with the other
    ///   parameter as read, on its line and on each of its rivals: a line too far off beside
    ///   the foot as read may be near the end once the other parameter is placed;
    /// - the foot with every such coordinate moved stands, read on the piece the run arrives
    ///   on, less than `within` from each of `ends`, the points the end is meant to be at.
    #[must_use]
    pub fn end_on_line(
        &self,
        support: usize,
        from: Point2,
        foot: Point2,
        ends: [Point3; 2],
        within: f64,
    ) -> Option<EndOnLine> {
        let s = self.supports().get(support)?.surface();
        let Surface::Nurbs(n) = s else {
            return None;
        };
        let side = |a: f64, x: f64| {
            if x < a {
                Approach::Above
            } else {
                Approach::Below
            }
        };
        let sides = [side(from.x, foot.x), side(from.y, foot.y)];
        let point = |uv: Point2| {
            let jet = Patch::at_from(s, uv, sides)?.jet1(Ivl::from(uv.x), Ivl::from(uv.y))?;
            Some(jet.p)
        };
        // the end may stand at `uv`: not proved farther than the allowance from either point
        let may_be = |uv: Point2| {
            point(uv).is_none_or(|p| !ends.iter().any(|&e| station::clearance(p, e) > within))
        };
        let off = |uv: Point2| {
            let p = point(uv)?;
            let [a, b] = ends.map(|e| station::reach(p, e));
            (a.is_finite() && b.is_finite()).then_some(a.max(b))
        };
        // the coordinate on the one line crossed, and that line's rivals; as read, with none,
        // where no line is crossed
        let line = |axis: ParamAxis, a: f64, x: f64| {
            let kv = n.knot_vector(axis);
            let mut crossed = knots(kv, a.min(x), a.max(x));
            let Some(k) = crossed.next() else {
                return Some((x, Vec::new()));
            };
            let near = |q: f64| (x - q).abs() <= station::on_knot(q);
            if crossed.next().is_some() || !near(k) {
                return None;
            }
            let d = kv.domain();
            let past = |q: f64| if x < a { q <= x } else { q >= x };
            let mut rivals: Vec<f64> = kv
                .knots()
                .iter()
                .copied()
                .filter(|&q| d.min() <= q && q <= d.max() && past(q) && near(q))
                .collect();
            rivals.dedup();
            Some((k, rivals))
        };
        let (u, past_u) = line(ParamAxis::U, from.x, foot.x)?;
        let (v, past_v) = line(ParamAxis::V, from.y, foot.y)?;
        let rival = past_u.iter().any(|&q| {
            [foot.y, v]
                .iter()
                .chain(&past_v)
                .any(|&y| may_be(Point2::new(q, y)))
        }) || past_v
            .iter()
            .any(|&q| [foot.x, u].iter().any(|&x| may_be(Point2::new(x, q))));
        if rival {
            return None;
        }
        let on = Point2::new(u, v);
        if on == foot {
            return None;
        }
        let off = off(on)?;
        (off < within).then_some(EndOnLine { foot: on, off })
    }

    /// The one interior knot line of a NURBS support that the feet cross from `from` to `to`
    /// (each line between them, ends included); `None` for none or more than one.
    #[must_use]
    pub fn crossed_line(&self, from: [Point2; 2], to: [Point2; 2]) -> Option<KnotLine> {
        let mut found = None;
        for (support, (s, (a, b))) in self.supports().iter().zip(from.iter().zip(&to)).enumerate() {
            let Surface::Nurbs(n) = s.surface() else {
                continue;
            };
            for (axis, p, q) in [(ParamAxis::U, a.x, b.x), (ParamAxis::V, a.y, b.y)] {
                let (lo, hi) = (p.min(q).next_down(), p.max(q).next_up());
                for knot in knots(n.knot_vector(axis), lo, hi) {
                    if found.is_some() {
                        return None;
                    }
                    found = Some(KnotLine {
                        support,
                        axis,
                        knot,
                    });
                }
            }
        }
        found
    }

    /// Whether the feet leave the pieces of the supports they lie on from `from` to `to`: an
    /// interior knot line of a NURBS support is between. A span is proved on one piece.
    #[must_use]
    pub fn crosses_line(&self, from: [Point2; 2], to: [Point2; 2]) -> bool {
        self.supports()
            .iter()
            .zip(from.iter().zip(&to))
            .any(|(s, (a, b))| leaves_piece(s.surface(), *a, *b))
    }

    /// The first interior knot of the spine strictly between `from` and `to`, going from
    /// `from`: a rail span ends there ([`Blend::rail_span`]).
    #[must_use]
    pub fn spine_knot_between(&self, from: f64, to: f64) -> Option<f64> {
        let mut inside = spine_knots(self.spine(), from.min(to), from.max(to));
        if from <= to {
            inside.next()
        } else {
            inside.next_back()
        }
    }

    /// The first interior knot of the spine strictly between `from` and `to`, going from
    /// `from`, at which the feet's derivative takes two values ([`Blend::feet_turn_smoothly`]
    /// fails): where a sampled rail span ends (row PF4411), as across one a cubic Hermite
    /// span cannot follow the feet.
    #[must_use]
    pub fn turning_knot_between(&self, from: f64, to: f64) -> Option<f64> {
        let mut inside = spine_knots(self.spine(), from.min(to), from.max(to))
            .filter(|&k| !turns_smoothly(self.spine(), k));
        if from <= to {
            inside.next()
        } else {
            inside.next_back()
        }
    }

    /// Whether the feet's derivative along the spine is one value at `t`, so that a rail's
    /// knot there serves the spans on both sides ([`Blend::rail_knot_across`]).
    pub(super) fn feet_turn_smoothly(&self, t: f64) -> bool {
        turns_smoothly(self.spine(), t)
    }

    /// Whether `t` is an interior knot of the spine: a rail's knot there has two sides
    /// ([`Blend::rail_knot`]).
    #[must_use]
    pub fn at_spine_knot(&self, t: f64) -> bool {
        at_spine_knot(self.spine(), t)
    }

    /// The first line where a support's formulas change that the feet cross from `from` to
    /// `to` (`u1, v1, u2, v2`), by the share of the way along a straight run: the unknown, its
    /// value on the line and the length of the arcs there. Lines within `near` of an arc from
    /// `from` are passed over. It is where a march aims a span's end, and no proof rests on it.
    #[must_use]
    pub fn formula_line_between(
        &self,
        from: [f64; 4],
        to: [f64; 4],
        near: f64,
    ) -> Option<(usize, f64, f64)> {
        let [s1, s2] = self.supports();
        let axes = [
            (s1, ParamAxis::U),
            (s1, ParamAxis::V),
            (s2, ParamAxis::U),
            (s2, ParamAxis::V),
        ];
        let mut best: Option<(f64, (usize, f64, f64))> = None;
        for (i, (((s, axis), a), b)) in axes.into_iter().zip(from).zip(to).enumerate() {
            let Some(arcs) = base::arcs(s.surface(), axis) else {
                continue;
            };
            let l = arcs.span();
            let clear = near * l;
            let lines = if b > a {
                arcs.breaks(a + clear, b)
            } else {
                arcs.breaks(b, a - clear)
            };
            for line in lines.into_iter().flatten() {
                let share = (line - a) / (b - a);
                if share > 0.0 && share < 1.0 && best.is_none_or(|(s, _)| share < s) {
                    best = Some((share, (i, line, l)));
                }
            }
        }
        best.map(|(_, l)| l)
    }
}
