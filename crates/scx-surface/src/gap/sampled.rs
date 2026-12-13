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

use scx_curve::Curve;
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
}
