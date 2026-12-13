// Written for solidcorex. Apache-2.0.
//! The sampled arm of [`DecisionSite::TurnNet`] (row PF3747, research 105 §3): the net of a run
//! at a turn mitre whose solve reads it as a surface, fitted as the pin fits it with "Certify
//! geometry" off. Every function takes the fork's licence (research 105 §3.1, R4).
//!
//! [`DecisionSite::TurnNet`]: scx_num::cert::DecisionSite::TurnNet

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Unproved};
use scx_surface::blend::BlendNet;

use super::{NetAsk, NetRefusal};

/// The net `ask` names by the pin's sampled fit (`Blend::to_nurbs_deferred`: the exact net of
/// a revolved or walled round, as the certified net is, else each span's ends solved in `f64`
/// and its sample points held to the allowance, solidcore's `section::sampled_span_error`), in
/// place of the certified net's span certificates (`Blend::to_nurbs_across`).
pub(super) fn turn_net(
    lic: &Licence<'_>,
    ask: &NetAsk<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<BlendNet>, NetRefusal> {
    ask.blend
        .to_nurbs_deferred(
            ask.along,
            ask.joints,
            ask.stations,
            ask.tol,
            ask.fit,
            budget,
            stop,
        )
        .map(|net| lic.unproved(net))
        .map_err(NetRefusal::from)
}
