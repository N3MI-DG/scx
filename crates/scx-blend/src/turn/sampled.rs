// Written for solidcorex. Apache-2.0.
//! The sampled arms of [`DecisionSite::MitreTrace`] (row PF3747, research 105 §3): a net turn
//! mitre's rib taken from the intersector's branch where its certificate is wider than the
//! tolerance, on the pin's sampled check; and of [`DecisionSite::StepRailMeet`] (row PF3833):
//! a stepped mitre's rail meeting its kept face by the pin's seeds and Newton. Every function
//! takes the fork's licence (research 105 §3.1, R4).
//!
//! [`DecisionSite::MitreTrace`]: scx_num::cert::DecisionSite::MitreTrace
//! [`DecisionSite::StepRailMeet`]: scx_num::cert::DecisionSite::StepRailMeet

use core::convert::Infallible;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};

use super::{MeetAsk, Meeting, MitreAsk};
use crate::corner::CornerError;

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

/// [`first_meeting`](super::first_meeting) as the pin's `rail_crossing_nearest` meets the rail
/// with the face (`Surface::global_curve_intersect`): the meetings by the global solver's seeds
/// and Newton ([`scx_surface::intersect_curve_seeded`]), not isolated, so a meeting no seed
/// reaches is missed. Of those, the one nearest the rail's `from` end, as the Prove arm reads
/// it. The search's refusal (the budget, the stop) rides in the value, refused by the caller
/// as the Prove arm's.
// the fork's arm returns its result (research 105 §4, L7); the search's refusal is the value's
#[allow(clippy::unnecessary_wraps)]
pub(super) fn first_meeting(
    lic: &Licence<'_>,
    (curve, over, from, cut, res): MeetAsk<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Result<Option<Meeting>, CornerError>>, Infallible> {
    Ok(
        match scx_surface::intersect_curve_seeded(
            lic, curve, &over, cut.0, &cut.1, res, budget, stop,
        ) {
            Ok(hits) => hits.map(|h| Ok(super::first_of(h, from))),
            Err(e) => lic.unproved(Err(super::meeting_refused(e))),
        },
    )
}
