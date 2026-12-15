// Written for solidcorex. Apache-2.0.
//! The pin's sampled edge/face gap (row `PF3509`): the largest distance, over a fixed set of
//! samples of an edge's curve, from the face's surface. Solidcore's model check decides an edge
//! against its face by it (`SmEdgeuse::CalcMaxEdgeFaceGap`, the pin's
//! `topology::edgeuse::p1::calc_max_edge_face_gap`: the longest sample of an
//! `SmCrvSrfGapFunction` with 20 samples, `heal::gap::GapFunction::max_gap_sample`), and
//! compares it with the edge's tolerance (its test 4).
//!
//! **A sample, never a bound.** The gap between samples is not seen, and each distance is
//! that of a foot Newton finds from the last sample's ([`Surface::distances_along`], as the pin
//! guesses each drop from the previous sample), which may overstate it. Only a caller that
//! takes the pin's sampled decision (scx-check under `Proofs::Sample`) reads it, and it
//! records the decision owing `Owed::EdgeFaceGap`.
//!
//! Also the pin's sampled curve/curve gap (row `PF3498`, [`sampled_curve_curve_gap`]):
//! `SmCurve::CurveMaxDistanceBetween`, by which the pin's stitch decides and reports the gap of
//! two edges it glues. Only the Sample arm of `BoundSite::JoinedGap` (scx-stitch) reads it.

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;

use crate::error::SurfaceError;
use crate::surface::Surface;

/// The samples the pin's `CalcMaxEdgeFaceGap` asks of its gap function (its constant 20).
pub const EDGE_FACE_SAMPLES: usize = 20;

/// The pin's sample parameters of `curve` over `over` (`GapFunction::sample_normalized_values`
/// for a curve): [`EDGE_FACE_SAMPLES`] evenly spaced, both ends exact; on a NURBS curve the
/// ends and centre of every knot span inside `over` instead, an even number of at least two a
/// span, together at least `EDGE_FACE_SAMPLES - 1` steps (`samples_per_interval`). An interval
/// of no length is sampled once, at its start.
#[must_use]
pub fn edge_face_sample_params(curve: &Curve, over: &Extent1d) -> Vec<f64> {
    let (lo, hi) = (over.min(), over.max());
    if hi <= lo {
        return vec![lo];
    }
    let Curve::Nurbs(n) = curve else {
        let steps = EDGE_FACE_SAMPLES - 1;
        return (0..=steps)
            .map(|i| match i {
                0 => lo,
                _ if i == steps => hi,
                _ => lo + (hi - lo) * (i as f64 / steps as f64),
            })
            .collect();
    };
    let mut breaks = vec![lo];
    for &k in n.knots() {
        if k > lo && k < hi && breaks.last().is_none_or(|&last| k > last) {
            breaks.push(k);
        }
    }
    breaks.push(hi);
    let spans = breaks.len() - 1;
    let per = per_span(EDGE_FACE_SAMPLES, spans);
    let mut out = Vec::with_capacity(per * spans + 1);
    out.push(lo);
    for w in breaks.windows(2) {
        let &[a, b] = w else { continue };
        let inc = (b - a) / per as f64;
        let mut t = a + inc;
        for j in 0..per {
            // The pin keeps its accumulated step but sets the last sample to the end exactly.
            out.push(if j + 1 == per && b == hi { hi } else { t });
            t += inc;
        }
    }
    out
}

/// The pin's `samples_per_interval`: the samples a span that give at least `count - 1` over
/// `spans` spans, at least two and even (one at the span's centre, one at its end).
fn per_span(count: usize, spans: usize) -> usize {
    let want = count.saturating_sub(1);
    let mut per = want.div_ceil(spans.max(1));
    if per < 2 {
        per += 1;
    }
    if !per.is_multiple_of(2) {
        per += 1;
    }
    per
}

/// The largest distance seen from `surface` (the kind's whole surface) at the pin's samples of
/// `curve` over `over` ([`edge_face_sample_params`]): the pin's `CalcMaxEdgeFaceGap`. A sample,
/// not a bound (module doc). `None` where a distance is not finite.
///
/// # Errors
///
/// As [`Surface::distances_along`]: on a NURBS surface, when a foot search runs out of `budget`,
/// is stopped or fails.
pub fn sampled_curve_surface_gap(
    curve: &Curve,
    over: &Extent1d,
    surface: &Surface,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Length>, SurfaceError> {
    let points: Vec<_> = edge_face_sample_params(curve, over)
        .into_iter()
        .map(|t| curve.point(t))
        .collect();
    let mut most = 0.0_f64;
    for d in surface.distances_along(&points, budget, stop)? {
        if !d.is_finite() {
            return Ok(None);
        }
        most = most.max(d);
    }
    Ok(Some(Length::from_mm(most)))
}

/// The sampled arm of `BoundSite::PcurveEdgeGap` ([`super::pcurve_gap_under`], row PF3744):
/// the value the caller states for a use `seen` at most that far from its curve at the pin's
/// samples ([`super::pcurve_trim_seen_gap`]), from twice the distance seen (the pin's
/// `sampled_trim_raise_distance` leaves `2 s`); `reach` where nothing was seen, which the
/// fork's gate never lets through.
///
/// # Errors
///
/// None: a sampled estimate is stated, never refused.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(super) fn trim_stated<T, E>(
    lic: &Licence<'_>,
    seen: Option<Length>,
    reach: Length,
    stated: impl FnOnce(Length) -> T,
) -> Result<Unproved<T>, E> {
    Ok(lic.unproved(stated(seen.map_or(reach, |s| s * 2.0))))
}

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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn per_span_is_the_pins() {
        // 19 steps over 1 span: 19 -> even 20; over 4 spans: 5 -> 6; over 30 spans: 1 -> 2.
        assert_eq!(per_span(20, 1), 20);
        assert_eq!(per_span(20, 4), 6);
        assert_eq!(per_span(20, 30), 2);
        assert_eq!(per_span(20, 19), 2);
        assert_eq!(per_span(20, 9), 4);
    }

    #[test]
    fn a_line_is_sampled_twenty_times_ends_exact() {
        use scx_curve::Line;
        use scx_num::vector3d::{Point3, Vec3};
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let over = Extent1d::new(0.3, 2.7).unwrap();
        let t = edge_face_sample_params(&line, &over);
        assert_eq!(t.len(), EDGE_FACE_SAMPLES);
        assert_eq!((t[0], t[19]), (0.3, 2.7));
        assert!(t.windows(2).all(|w| w[0] < w[1]));
        assert_eq!(
            edge_face_sample_params(&line, &Extent1d::new(1.0, 1.0).unwrap()),
            vec![1.0]
        );
    }

    /// [`sampled_curve_curve_gap`] of `a` over `ao` from `b` over `bo`, through the fork that
    /// lends its licence (the Sample arm of `BoundSite::JoinedGap`).
    fn sampled_gap(
        (a, ao): (&Curve, (f64, f64)),
        (b, bo): (&Curve, (f64, f64)),
        samples: CurveGapSamples,
    ) -> Option<f64> {
        use scx_num::cert::{BoundSite, Proofs};
        let (ao, bo) = (
            Extent1d::new(ao.0, ao.1).unwrap(),
            Extent1d::new(bo.0, bo.1).unwrap(),
        );
        let est = Proofs::Sample
            .fork_bound(
                BoundSite::JoinedGap,
                &mut (),
                (),
                |(), ()| Ok::<_, core::convert::Infallible>(None),
                |(), lic, ()| {
                    let g = sampled_curve_curve_gap(
                        lic,
                        (a, &ao),
                        (b, &bo),
                        samples,
                        None,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    Ok(lic.unproved(g.map(Length::mm)))
                },
            )
            .unwrap();
        assert!(est.is_sampled());
        est.into_parts().0
    }

    /// The x axis as a line, and the pin's arch `Q(t) = (t, 0, 2t(1 - t))` (its Hermite cubic,
    /// here the Bezier cubic of the same points), from the pin's
    /// `wr36_curve_max_distance_single_sample_bspline_midpoint` and the test before it.
    fn axis_and_arch() -> (Curve, Curve) {
        use scx_curve::Line;
        use scx_num::vector3d::{Point3, Vec3};
        use scx_nurbs::{KnotVector, NurbsCurve};
        let axis = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let third = 2.0 / 3.0;
        let arch = NurbsCurve::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                [0.0, 0.0, 0.0],
                [1.0 / 3.0, 0.0, third],
                [third, 0.0, third],
                [1.0, 0.0, 0.0],
            ],
            None,
        )
        .unwrap();
        (axis, Curve::Nurbs(std::sync::Arc::new(arch)))
    }

    #[test]
    fn one_sample_reads_the_middle_as_the_pin_does() {
        let (axis, arch) = axis_and_arch();
        let one = CurveGapSamples::Even(1);
        // the arch's middle (0.5, 0, 0.5) is 0.5 off the axis
        let d = sampled_gap((&arch, (0.0, 1.0)), (&axis, (0.0, 1.0)), one).unwrap();
        assert!((d - 0.5).abs() < 1e-12, "{d}");
        // over [0, 0.5] the middle is t = 0.25, 2 * 0.25 * 0.75 = 0.375 off
        let d = sampled_gap((&arch, (0.0, 0.5)), (&axis, (0.0, 1.0)), one).unwrap();
        assert!((d - 0.375).abs() < 1e-12, "{d}");
    }

    #[test]
    fn the_precise_check_refines_the_largest_sample() {
        let (axis, arch) = axis_and_arch();
        // 22 + 2 + 2 samples miss t = 0.5; the refinement finds the arch's top, 0.5
        let d = sampled_gap(
            (&arch, (0.0, 1.0)),
            (&axis, (0.0, 1.0)),
            CurveGapSamples::Precise,
        )
        .unwrap();
        assert!((d - 0.5).abs() < 1e-9, "{d}");
        let five = sampled_gap(
            (&arch, (0.0, 1.0)),
            (&axis, (0.0, 1.0)),
            CurveGapSamples::Even(5),
        )
        .unwrap();
        // five samples hit the top itself (t = 0.5); the refinement reaches it to 1e-9
        assert!((five - 0.5).abs() < 1e-12 && five <= d + 1e-9, "{five} {d}");
        // the other way round every point of the axis over [0, 1] is on the arch's ends or
        // under it: the farthest is under the top, 0.5 off it at most
        let back = sampled_gap(
            (&axis, (0.0, 1.0)),
            (&arch, (0.0, 1.0)),
            CurveGapSamples::Precise,
        )
        .unwrap();
        assert!(back > 0.0 && back <= 0.5 + 1e-12, "{back}");
    }

    #[test]
    fn a_distance_past_enough_is_returned_at_once() {
        let (axis, arch) = axis_and_arch();
        let (ao, bo) = (
            Extent1d::new(0.0, 1.0).unwrap(),
            Extent1d::new(0.0, 1.0).unwrap(),
        );
        let est = scx_num::cert::Proofs::Sample
            .fork_bound(
                scx_num::cert::BoundSite::JoinedGap,
                &mut (),
                (),
                |(), ()| Ok::<_, core::convert::Infallible>(None),
                |(), lic, ()| {
                    let g = sampled_curve_curve_gap(
                        lic,
                        (&arch, &ao),
                        (&axis, &bo),
                        CurveGapSamples::Even(5),
                        Some(0.1),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    Ok(lic.unproved(g.map(Length::mm)))
                },
            )
            .unwrap();
        // the samples at 0 (0 off) and 0.25 (0.375 off): the second is past 0.1, so the
        // middle (0.5 off) is never read, as the pin's `max_needed` stops
        let d = est.into_parts().0.unwrap();
        assert!((d - 0.375).abs() < 1e-12, "{d}");
    }

    #[test]
    fn two_lines_take_their_ends_and_one_curve_has_no_gap() {
        use scx_curve::Line;
        use scx_num::vector3d::{Point3, Vec3};
        let (axis, arch) = axis_and_arch();
        // the pin's `shifted`: the axis moved 3 along z, a constant gap of 3
        let shifted =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 3.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
        for samples in [CurveGapSamples::Even(5), CurveGapSamples::Precise] {
            let d = sampled_gap((&shifted, (0.0, 1.0)), (&axis, (0.0, 1.0)), samples).unwrap();
            assert!((d - 3.0).abs() < 1e-12, "{d}");
            let d = sampled_gap((&arch, (0.0, 1.0)), (&arch, (0.0, 1.0)), samples).unwrap();
            assert!(d < 1e-12, "{d}");
        }
    }
}
