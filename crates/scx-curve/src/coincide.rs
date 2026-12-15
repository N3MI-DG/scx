// Written for solidcorex. Apache-2.0.
//! A certified bound of the Hausdorff distance between two curve pieces: every point of each
//! within the bound of the other, every rounding included, never sampled ([`Curve::coincident_within`]).
//! It is ported from the pin's `coincidence_bound` (`boolean/api_brep.rs`) and the bounds it
//! reads in `nurbs/crv_deviation.rs`, and it is quick: a few hull reads, no search. It answers
//! whether two edges are copies of one curve (pin #26967), where a searched gap is the slow
//! road.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `coincidence_bound`, by kind pair | [`Curve::coincident_within`]: the circle certificate, then the same-parameter bound, then the chain, each tried while no bound is within the ask, for any kinds |
//! | `certified_hausdorff` (two B-splines over overlapping intervals) | `same_parameter`: [`distance_within`] over the common interval, each piece past it bounded by its hull's distance from the curve's point at the common end; rational curves too |
//! | `certified_segment_hausdorff` | `segment_gap`, for any kind: the hull points of [`Curve::hull_points`] |
//! | `certified_chain_hausdorff`, `CHAIN_PIECES` | `chain`, [`CHAIN_PIECES`], for any kinds; the feet are Newton steps that only steer, as the pin's projection |
//! | `about_circle` (an ellipse and a B-spline or ellipse) | the circle certificate of [`Curve::proved_near`] (a circle and a circle or NURBS curve) |
//! | `line_and_spline`, two lines' segment ends | `chain` with the line first, cut once: its bend is its rounding |
//! | a pair with no bound is not joined | [`Curve::proved_beyond`] first sets apart pairs proved far; a pair neither proves is the caller's to search |
//! | `unweighted`, `grown` (rational B-splines through their non-rational twins) | not needed: the hull of a rational curve with positive weights holds it, and [`distance_within`] bounds rational curves |
//!
//! **A segment and a piece** (`segment_gap`). A piece lies in the hull of its points, and the
//! distance to a segment is convex, so every point of the piece is within `d1`, the largest
//! distance of a hull point from the segment. With the piece's ends paired with the
//! segment's so that each lies within `e` of its end, the piece's projection onto the
//! segment's line covers the segment between the ends' projections, and the rest of the
//! segment lies between an end of it and the projection of the curve's end paired with it,
//! within `max(e, d1)` of that curve end: the bound is `max(d1, e)`, widened by the hull
//! points' rounding.
//!
//! **The chain.** The first curve's interval is cut into pieces and the second's at the
//! steered feet of the cuts, in order from the ends paired with each other. The Hausdorff
//! distance of two unions is at most the largest of the pairs', and each pair's is at most
//! the first piece's from its chord (its bend) plus the chord's from the second piece. A
//! pair whose bend is more than a 64th of the other term is halved, breadth first, up to
//! [`CHAIN_PIECES`] pairs. A foot out of order proves nothing.

use core::cmp::Ordering;
use std::collections::VecDeque;

use scx_num::budget::Stop;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_nurbs::deviation::distance_within;

use crate::proximity::{about_circle, hull_points, segment_distance, steer_foot};
use crate::{Curve, CurveError};

/// The most piece pairs the chain cuts two curves into (the pin's `CHAIN_PIECES`).
pub const CHAIN_PIECES: usize = 512;

/// The pieces the chain first cuts a curve other than a line into.
const FIRST_CUTS: usize = 8;

/// The share of an interval, each side of its middle, [`Curve::proved_beyond`] reads.
const MIDDLE: f64 = 128.0;

/// A pair is halved while its bend is more than this share of the chord's gap.
const BEND_SHARE: f64 = 64.0;

/// How far a point enclosed to `r` per coordinate may lie from its exact place, twice over.
fn widen(r: f64) -> f64 {
    2.0 * 3.0_f64.sqrt() * r
}

impl Curve {
    /// A bound `d <= within` of the Hausdorff distance between this curve over `interval`
    /// and `other` over `other_interval`: every point of each within `d` of a point of the
    /// other, every rounding included, whatever the two parameterisations (module docs).
    /// `None` where no bound within `within` is found, which proves nothing: the curves may
    /// be farther apart, or nearer than the bounds can show.
    #[must_use]
    pub fn coincident_within(
        &self,
        interval: &Extent1d,
        other: &Self,
        other_interval: &Extent1d,
        within: f64,
    ) -> Option<f64> {
        let (ra, rb) = (
            (interval.min(), interval.max()),
            (other_interval.min(), other_interval.max()),
        );
        let take = |d: Option<f64>| d.filter(|&d| d <= within);
        if let Some(d) = take(about_circle(self, ra, other, rb)) {
            return Some(d);
        }
        if let (Self::Nurbs(a), Self::Nurbs(b)) = (self, other)
            && let Some(d) = take(same_parameter((self, a, ra), (other, b, rb)))
        {
            return Some(d);
        }
        // A line leads: its pieces have no bend, so it is cut once.
        if matches!(other, Self::Line(_)) && !matches!(self, Self::Line(_)) {
            take(chain(other, rb, self, ra))
        } else {
            take(chain(self, ra, other, rb))
        }
    }
}

impl Curve {
    /// Whether the Hausdorff distance between this curve over `interval` and `other` over
    /// `other_interval` is proved above `beyond`: a short stretch about the middle of either
    /// interval proved farther than `beyond` from the other curve ([`Curve::proved_apart`]),
    /// so that stretch's points are. `false` proves nothing. Not in the pin, whose bound
    /// alone decides (a pair it does not bound is not joined); here a pair it does not bound
    /// is searched, and this sets apart, in a few box reads, the pairs far from copies that
    /// the search would bracket at length.
    ///
    /// # Errors
    ///
    /// [`CurveError::Stopped`] when `stop` is set.
    pub fn proved_beyond(
        &self,
        interval: &Extent1d,
        other: &Self,
        other_interval: &Extent1d,
        beyond: f64,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        let gap = Length::from_mm(beyond.next_up());
        for (a, ia, b, ib) in [
            (self, interval, other, other_interval),
            (other, other_interval, self, interval),
        ] {
            let (m, w) = (0.5 * (ia.min() + ia.max()), (ia.max() - ia.min()) / MIDDLE);
            if let Some(mid) = Extent1d::new(m - w, m + w)
                && a.proved_apart(mid, b, *ib, gap, stop)?
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The pin's `certified_hausdorff`: two NURBS curves over intervals that overlap past a
/// point, bounded at equal parameters over the common interval ([`distance_within`]); a piece
/// of either past it lies within its hull's farthest distance from the curve's point at the
/// common end, which lies within the common bound of the other curve's point there.
fn same_parameter(
    (ca, a, (a0, a1)): (&Curve, &NurbsCurve<3>, (f64, f64)),
    (cb, b, (b0, b1)): (&Curve, &NurbsCurve<3>, (f64, f64)),
) -> Option<f64> {
    let (c0, c1) = (a0.max(b0), a1.min(b1));
    // (written so that a NaN end refuses)
    if c0.partial_cmp(&c1) != Some(Ordering::Less) {
        return None;
    }
    let common = distance_within(a, b, [c0, c1]).ok()?;
    let mut sliver = 0.0_f64;
    for (c, lo, hi) in [(ca, a0, a1), (cb, b0, b1)] {
        for (from, to, at) in [(lo, c0, c0), (c1, hi, c1)] {
            if from >= to {
                continue;
            }
            let (points, r) = hull_points(c, from, to)?;
            let (end, re) = hull_points(c, at, at)?;
            let end = *end.first()?;
            let far = points
                .iter()
                .map(|&p| p.distance(end))
                .fold(0.0_f64, f64::max);
            sliver = sliver.max(far + widen(r.max(re)));
        }
    }
    let d = (common + sliver) * (1.0 + gamma(4));
    d.is_finite().then_some(d)
}

/// The pin's `certified_segment_hausdorff`: a bound of the Hausdorff distance between
/// `curve` over `[lo, hi]` and the segment from `p` to `q` (module docs).
fn segment_gap(curve: &Curve, (lo, hi): (f64, f64), p: Point3, q: Point3) -> Option<f64> {
    let (points, r) = hull_points(curve, lo, hi)?;
    let (&s, &e) = (points.first()?, points.last()?);
    let d1 = points
        .iter()
        .map(|&x| segment_distance(x, p, q))
        .fold(0.0_f64, f64::max);
    let ends = (s.distance(p).max(e.distance(q))).min(s.distance(q).max(e.distance(p)));
    let d = (d1.max(ends) + widen(r)) * (1.0 + gamma(4));
    d.is_finite().then_some(d)
}

/// The pin's `certified_chain_hausdorff` for any two curves (module docs).
fn chain(a: &Curve, (a0, a1): (f64, f64), b: &Curve, (b0, b1): (f64, f64)) -> Option<f64> {
    if a0.partial_cmp(&a1) != Some(Ordering::Less) || b0.partial_cmp(&b1) != Some(Ordering::Less) {
        return None;
    }
    let line = matches!(a, Curve::Line(_));
    let first = if line { 1 } else { FIRST_CUTS };
    let (pa0, pa1, pb0, pb1) = (a.point(a0), a.point(a1), b.point(b0), b.point(b1));
    let reversed = pa0.distance(pb1) + pa1.distance(pb0) < pa0.distance(pb0) + pa1.distance(pb1);
    let (s_first, s_last) = if reversed { (b1, b0) } else { (b0, b1) };
    // `x` strictly between `lo` and `hi` in `b`'s paired order
    let between = |lo: f64, x: f64, hi: f64| {
        if reversed {
            hi < x && x < lo
        } else {
            lo < x && x < hi
        }
    };
    let foot = |p: Point3, guess: f64, lo: f64, hi: f64| {
        let u = steer_foot(b, (lo.min(hi), lo.max(hi)), p, guess);
        (u.is_finite() && between(lo, u, hi)).then_some(u)
    };
    let mut ts: Vec<f64> = Vec::with_capacity(first + 1);
    let mut ss: Vec<f64> = Vec::with_capacity(first + 1);
    for k in 0..=first {
        let f = k as f64 / first as f64;
        let t = if k == first { a1 } else { a0 + (a1 - a0) * f };
        let s = if k == 0 {
            s_first
        } else if k == first {
            s_last
        } else {
            let prev = *ss.last()?;
            foot(a.point(t), s_first + (s_last - s_first) * f, prev, s_last)?
        };
        if ts.last().is_some_and(|&p| p >= t) {
            return None;
        }
        ts.push(t);
        ss.push(s);
    }
    let mut work: VecDeque<((f64, f64), (f64, f64))> = ts
        .windows(2)
        .zip(ss.windows(2))
        .filter_map(|(t, s)| Some(((*t.first()?, *t.get(1)?), (*s.first()?, *s.get(1)?))))
        .collect();
    let mut pairs = work.len();
    let mut largest = 0.0_f64;
    while let Some((t, s)) = work.pop_front() {
        let (p, q) = (a.point(t.0), a.point(t.1));
        let bend = segment_gap(a, t, p, q)?;
        let gap = segment_gap(b, (s.0.min(s.1), s.0.max(s.1)), p, q)?;
        let mid = 0.5 * (t.0 + t.1);
        let cut =
            if !line && bend * BEND_SHARE > gap && pairs < CHAIN_PIECES && t.0 < mid && mid < t.1 {
                foot(a.point(mid), 0.5 * (s.0 + s.1), s.0, s.1)
            } else {
                None
            };
        match cut {
            Some(m) => {
                work.push_back(((t.0, mid), (s.0, m)));
                work.push_back(((mid, t.1), (m, s.1)));
                pairs += 1;
            }
            None => largest = largest.max((bend + gap) * (1.0 + gamma(1))),
        }
    }
    largest.is_finite().then_some(largest)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Line;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use std::sync::Arc;

    fn iv(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    fn nurbs(degree: usize, knots: Vec<f64>, points: Vec<[f64; 3]>, w: Option<Vec<f64>>) -> Curve {
        let k = KnotVector::new(degree, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, w).unwrap()))
    }

    /// A quarter of the circle of radius 10 about the origin in z = `z`, a rational quadratic
    /// over `[lo, hi]`.
    fn quarter(z: f64, lo: f64, hi: f64) -> Curve {
        let h = core::f64::consts::FRAC_1_SQRT_2;
        nurbs(
            2,
            vec![lo, lo, lo, hi, hi, hi],
            vec![[10.0, 0.0, z], [10.0, 10.0, z], [0.0, 10.0, z]],
            Some(vec![1.0, h, 1.0]),
        )
    }

    #[test]
    fn a_line_and_a_nurbs_copy_of_it_are_bound_within_rounding() {
        let d = Vec3::new(1.0, 0.0, 0.0);
        let line = Curve::Line(Line::new(Point3::new(1.0, 2.0, 3.0), d).unwrap());
        // The same stretch as a quadratic spaced unevenly along it.
        let spline = nurbs(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![[1.0, 2.0, 3.0], [2.0, 2.0, 3.0], [5.0, 2.0, 3.0]],
            None,
        );
        let got = spline.coincident_within(&iv(0.0, 1.0), &line, &iv(0.0, 4.0), 1e-9);
        assert!(got.is_some_and(|g| g < 1e-12), "{got:?}");
        // The line read backwards over the same stretch is the same set.
        let back = Curve::Line(Line::new(Point3::new(5.0, 2.0, 3.0), -d).unwrap());
        let got = spline.coincident_within(&iv(0.0, 1.0), &back, &iv(0.0, 4.0), 1e-9);
        assert!(got.is_some_and(|g| g < 1e-12), "{got:?}");
    }

    #[test]
    fn two_lines_apart_by_a_gap_are_bound_near_it_and_no_closer() {
        let d = Vec3::new(1.0, 0.0, 0.0);
        let a = Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), d).unwrap());
        let b = Curve::Line(Line::new(Point3::new(0.0, 1e-6, 0.0), d).unwrap());
        let got = a
            .coincident_within(&iv(0.0, 1.0), &b, &iv(0.0, 1.0), 1e-5)
            .unwrap();
        assert!((1e-6..1.01e-6).contains(&got), "{got}");
        assert!(
            a.coincident_within(&iv(0.0, 1.0), &b, &iv(0.0, 1.0), 0.9e-6)
                .is_none()
        );
    }

    #[test]
    fn an_arc_on_unrelated_parameters_is_bound_by_the_chain() {
        let (a, b) = (quarter(0.0, 0.0, 1.0), quarter(0.0, 3.0, 7.0));
        // The chords' bends bound it: a few hundred pieces of a quarter of radius 10.
        let got = a.coincident_within(&iv(0.0, 1.0), &b, &iv(3.0, 7.0), 1.0);
        assert!(got.is_some_and(|g| g < 1e-4), "{got:?}");
        // Lifted off by 1e-3, the bound is at least the lift, and no bound is within less.
        let up = quarter(1e-3, 3.0, 7.0);
        let far = a
            .coincident_within(&iv(0.0, 1.0), &up, &iv(3.0, 7.0), 1.0)
            .unwrap();
        assert!((1e-3..1.2e-3).contains(&far), "{far}");
        assert!(
            a.coincident_within(&iv(0.0, 1.0), &up, &iv(3.0, 7.0), 0.9e-3)
                .is_none()
        );
    }

    #[test]
    fn a_rational_pair_on_one_parameterisation_is_bound_at_equal_parameters() {
        let (a, up) = (quarter(0.0, 0.0, 1.0), quarter(1e-4, 0.0, 1.0));
        // The rational bound divides by the least weights' product (1/2 here).
        let got = a
            .coincident_within(&iv(0.0, 1.0), &up, &iv(0.0, 1.0), 1.0)
            .unwrap();
        assert!((1e-4..2.01e-4).contains(&got), "{got}");
    }

    #[test]
    fn a_curve_past_the_common_interval_is_charged_its_sliver() {
        // One arc over [0, 0.6] and [0, 0.5]: the extra tenth is a sliver the bound covers.
        let a = quarter(0.0, 0.0, 1.0);
        let got = a
            .coincident_within(&iv(0.0, 0.6), &a, &iv(0.0, 0.5), 100.0)
            .unwrap();
        let gap = a.point(0.6).distance(a.point(0.5));
        assert!(got >= gap, "{got} {gap}");
    }
    #[test]
    fn two_arcs_between_one_pair_of_ends_are_proved_beyond_and_copies_are_not() {
        // A quarter and its mirror through the chord: the same ends, bulging apart.
        let h = core::f64::consts::FRAC_1_SQRT_2;
        let a = quarter(0.0, 0.0, 1.0);
        let b = nurbs(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![[10.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 10.0, 0.0]],
            Some(vec![1.0, h, 1.0]),
        );
        let stop = Stop::new();
        let i = iv(0.0, 1.0);
        assert!(a.proved_beyond(&i, &b, &i, 1e-5, &stop).unwrap());
        assert!(a.coincident_within(&i, &b, &i, 1e-5).is_none());
        // A copy on other parameters is not.
        let c = quarter(0.0, 3.0, 7.0);
        assert!(!a.proved_beyond(&i, &c, &iv(3.0, 7.0), 1e-5, &stop).unwrap());
    }
}
