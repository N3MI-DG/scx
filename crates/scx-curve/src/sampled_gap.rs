// Written for solidcorex. Apache-2.0.
//! The pin's sampled curve/curve gap (`SmCurve::CurveMaxDistanceBetween`): the largest
//! distance, at a fixed set of samples of one curve, from another. Read only by sampled arms:
//! the pin's stitch (row PF3498, `BoundSite::JoinedGap` in scx-stitch), its
//! `simple_coincidence_checker` (scx-surface `nurbs_hits`) and its
//! `global_coincidence_checker` ([`Curve::meetings`], row PF4388).

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Licence;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;

use crate::{Curve, CurveError};

/// How many samples [`sampled_curve_curve_gap`] takes, as the pin's `num_samples` argument of
/// `CurveMaxDistanceBetween`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CurveGapSamples {
    /// This many, evenly spaced, both ends exact (the pin's quick check takes 5).
    Even(usize),
    /// The pin's precise check (`num_samples == 0`): `22` plus the distinct knots of both
    /// curves, evenly spaced, then the largest refined by a local search between its
    /// neighbours.
    Precise,
}

impl CurveGapSamples {
    /// The samples the pin's coincidence checks take of two curves' gap
    /// (`global_coincidence_checker` and `simple_coincidence_checker`): the larger degree of
    /// the two plus 3, evenly spaced.
    #[must_use]
    pub fn coincidence(a: &Curve, b: &Curve) -> Self {
        Self::Even(pin_degree(a).max(pin_degree(b)) + 3)
    }
}

/// The degree the pin gives `curve`: a NURBS curve's own, a line's 1, a conic's 2.
fn pin_degree(curve: &Curve) -> usize {
    match curve {
        Curve::Nurbs(n) => n.degree(),
        Curve::Line(_) => 1,
        _ => 2,
    }
}

/// The pin's sample count over two curves' knots in its precise check (its constant 22).
const PRECISE_BASE: usize = 22;

/// The steps the precise check's local refinement takes at most (the pin's
/// `curve_solve_newton` allows 20).
const REFINE_STEPS: usize = 20;

/// The distinct knots the pin counts on `curve` (`knots_with_status` over the whole curve):
/// a NURBS curve's distinct knot values; an analytic kind's two domain ends (the pin's
/// analytic curves count their NURBS base's knots, which scx does not build).
fn distinct_knots(curve: &Curve) -> usize {
    match curve {
        Curve::Nurbs(n) => {
            let mut count = 0;
            let mut last = None;
            for &k in n.knots() {
                if last != Some(k) {
                    count += 1;
                    last = Some(k);
                }
            }
            count
        }
        _ => 2,
    }
}

/// Whether `curve` is one straight segment: a line, or a degree-1 NURBS curve of two points
/// (the pin's `degree == 1 && number_natural_knots == 4`).
fn one_segment(curve: &Curve) -> bool {
    match curve {
        Curve::Line(_) => true,
        Curve::Nurbs(n) => n.degree() == 1 && n.points().len() == 2,
        _ => false,
    }
}

/// The pin's sampled one-sided gap of `a` over `a_over` from `b` over `b_over`
/// (`SmCurve::CurveMaxDistanceBetween`, `solidcore::curve::curve::p6::Curve::curve_max_distance_between`,
/// with `a` the pin's `other` and `b` its `this`): the largest distance from `b` over
/// `b_over` of `a`'s points at evenly spaced samples, refined under
/// [`CurveGapSamples::Precise`] by a local search for the largest distance between the
/// largest sample's neighbours. Two straight segments take their two ends (a point's
/// distance from a segment is convex along another, so the ends hold the gap exactly).
///
/// **A sample, never a bound.** The gap between samples is not seen. Each distance is that of
/// the nearest point of `b` over `b_over` ([`Curve::invert_within`] and
/// [`Curve::foot_within`]), not of the foot the pin's Newton reaches from the sample's
/// parameter on `b`: the pin's foot may be a farther one and overstate, so no fallback to a
/// global solve is needed here. The local refinement is a golden-section search of that
/// distance over the two sample steps round the largest, at most [`REFINE_STEPS`] distances
/// (the pin's local curve/curve maximise from the largest sample's pair, its Newton step
/// limit). `None` where a distance is not finite.
///
/// With `enough` (the pin's `max_needed`) the first distance past it is returned at once: a
/// caller that only asks whether the gap is within `enough` reads no more.
///
/// # Errors
///
/// [`Curve::invert_within`]'s: [`CurveError::Exhausted`] when `budget` runs out,
/// [`CurveError::Stopped`] when `stop` is set, a NURBS curve with a weight that is not
/// positive.
pub fn sampled_curve_curve_gap(
    _: &Licence<'_>,
    (a, a_over): (&Curve, &Extent1d),
    (b, b_over): (&Curve, &Extent1d),
    samples: CurveGapSamples,
    enough: Option<f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Length>, CurveError> {
    let past = |d: f64| enough.is_some_and(|e| d > e);
    let gap_at = |t: f64, budget: &mut Budget| -> Result<f64, CurveError> {
        let p = a.point(t);
        let inv = b.invert_within(p, Some(b_over), budget, stop)?;
        Ok(b.foot_within(b_over, p, inv).distance)
    };
    let (lo, hi) = (a_over.min(), a_over.max());
    let lines = one_segment(a) && one_segment(b);
    let n = match (lines, samples) {
        (true, _) => 2,
        (false, CurveGapSamples::Even(n)) => n.max(1),
        (false, CurveGapSamples::Precise) => PRECISE_BASE + distinct_knots(a) + distinct_knots(b),
    };
    let at = |i: usize| match i {
        _ if n == 1 => lo + (hi - lo) * 0.5,
        0 => lo,
        _ if i == n - 1 => hi,
        _ => lo + (hi - lo) * (i as f64 / (n - 1) as f64),
    };
    let (mut most, mut k) = (0.0_f64, 0);
    for i in 0..n {
        let d = gap_at(at(i), budget)?;
        if !d.is_finite() {
            return Ok(None);
        }
        if past(d) {
            return Ok(Some(Length::from_mm(d)));
        }
        if d > most {
            (most, k) = (d, i);
        }
    }
    if !lines && samples == CurveGapSamples::Precise && n > 1 && most > 0.0 {
        // Golden-section search for the largest distance between the neighbours of sample `k`.
        let (mut x0, mut x3) = (at(k.saturating_sub(1)), at((k + 1).min(n - 1)));
        let r = (5.0_f64.sqrt() - 1.0) / 2.0;
        let mut x1 = x3 - r * (x3 - x0);
        let mut x2 = x0 + r * (x3 - x0);
        let (mut f1, mut f2) = (gap_at(x1, budget)?, gap_at(x2, budget)?);
        for _ in 2..REFINE_STEPS {
            if !(f1.is_finite() && f2.is_finite()) {
                return Ok(None);
            }
            most = most.max(f1).max(f2);
            if past(most) {
                return Ok(Some(Length::from_mm(most)));
            }
            if f1 > f2 {
                (x3, x2, f2) = (x2, x1, f1);
                x1 = x3 - r * (x3 - x0);
                f1 = gap_at(x1, budget)?;
            } else {
                (x0, x1, f1) = (x1, x2, f2);
                x2 = x0 + r * (x3 - x0);
                f2 = gap_at(x2, budget)?;
            }
        }
        if !(f1.is_finite() && f2.is_finite()) {
            return Ok(None);
        }
        most = most.max(f1).max(f2);
    }
    Ok(Some(Length::from_mm(most)))
}
