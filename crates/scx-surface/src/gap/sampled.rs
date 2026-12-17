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
//! The pin's sampled curve/curve gap (row `PF3498`, `SmCurve::CurveMaxDistanceBetween`) is
//! scx-curve's [`sampled_curve_curve_gap`], given here too.

use scx_curve::Curve;
pub use scx_curve::{CurveGapSamples, sampled_curve_curve_gap};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;

use crate::error::SurfaceError;
use crate::surface::Surface;

/// The pin's gain on a gap read at samples when a tolerance is to hold it (`tol_gap_gain`,
/// 1.1, in its `geom/tol.rs`): its healer gives an edge `1.1 g` less the zone for a measured
/// edge/face gap `g` (`calc_gap_zone_tol`), and its round's rail decides on its own face only
/// where `1.1 g` is under the edge's tolerance (`blend_rail_gap`). A tenth's room for what
/// the samples did not see.
pub const TOL_GAP_GAIN: f64 = 1.1;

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
    knot_span_sample_params(&[n.knots()], over)
}

/// The pin's knot-span samples over `over` (the NURBS form of `sample_normalized_values`, as
/// [`edge_face_sample_params`] takes them) of curves whose knot vectors are `knots`, read
/// together: the ends and centre of every span between consecutive distinct knots of any of
/// them inside `over`, an even number of at least two a span, together at least
/// `EDGE_FACE_SAMPLES - 1` steps. Two curves compared at the same parameter (a pcurve and its
/// edge's curve) are each smooth only within their own spans, so a gap between them is seen
/// at the spans of both (row PF5231). An interval of no length is sampled once, at its start.
#[must_use]
pub fn knot_span_sample_params(knots: &[&[f64]], over: &Extent1d) -> Vec<f64> {
    let (lo, hi) = (over.min(), over.max());
    if hi <= lo {
        return vec![lo];
    }
    let mut inner: Vec<f64> = knots
        .iter()
        .flat_map(|k| k.iter().copied())
        .filter(|&k| k > lo && k < hi)
        .collect();
    if knots.len() > 1 {
        inner.sort_by(f64::total_cmp);
    }
    let mut breaks = vec![lo];
    for k in inner {
        if breaks.last().is_none_or(|&last| k > last) {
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

    /// Two knot vectors read together (a pcurve's and its curve's, row PF5231): the spans
    /// between their merged distinct knots inside the interval, each read at its centre and
    /// end, as one knot vector of those breaks is.
    #[test]
    fn two_knot_vectors_are_read_at_their_merged_spans() {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let a = [0.0, 0.0, 0.25, 0.5, 1.0, 1.0];
        let b = [-1.0, 0.25, 0.375, 2.0];
        let t = knot_span_sample_params(&[&a, &b], &over);
        let merged = knot_span_sample_params(&[&[0.25, 0.375, 0.5]], &over);
        assert_eq!(t, merged);
        // 4 spans, 6 samples each (19 steps over 4), from 0: 25 parameters
        assert_eq!(t.len(), 25);
        assert_eq!((t[0], t[24]), (0.0, 1.0));
        assert!(t.windows(2).all(|w| w[0] < w[1]));
        for k in [0.25, 0.375, 0.5] {
            assert!(t.iter().any(|&x| (x - k).abs() < 1e-15), "{k}: {t:?}");
        }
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
