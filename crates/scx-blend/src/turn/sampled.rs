// Written for solidcorex. Apache-2.0.
//! The sampled arm of [`DecisionSite::MitreTrace`] (row PF3747, research 105 §3): a net turn
//! mitre's rib taken from the intersector's branch where its certificate is wider than the
//! tolerance, on the pin's sampled check. Every function takes the fork's licence (research
//! 105 §3.1, R4).
//!
//! [`DecisionSite::MitreTrace`]: scx_num::cert::DecisionSite::MitreTrace

use core::convert::Infallible;

use scx_num::cert::{Licence, Unproved};

use super::MitreAsk;

/// The branch's gap from both nets where each pcurve stays within the tolerance of the curve
/// at every station (`geom::sampled_gap`, the check `traced_rounds` takes into a tangent end),
/// as the pin's intersector holds its spans' sample points to the tolerance with "Certify
/// geometry" off (`FilletIntersector::test_span_accuracy`); `None` where a station is off.
// the fork's arm returns its result (research 105 §4, L7); this one never refuses
#[allow(clippy::unnecessary_wraps)]
pub(super) fn mitre_trace(
    lic: &Licence<'_>,
    ask: &MitreAsk<'_>,
) -> Result<Unproved<Option<f64>>, Infallible> {
    let mut gap = 0.0_f64;
    for (surface, pc) in ask.s.into_iter().zip(ask.on) {
        let Some(g) = crate::geom::sampled_gap(surface, pc, ask.curve, ask.over, ask.tol) else {
            return Ok(lic.unproved(None));
        };
        gap = gap.max(g);
    }
    Ok(lic.unproved(Some(gap)))
}
