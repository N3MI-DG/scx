// Written for solidcorex. Apache-2.0.
//! The sampled arms of `geom`'s sites (research 105 §3), as the pin builds with "Certify
//! geometry" off. Every function takes the fork's licence (research 105 §3.1, R4).
//!
//! - [`DecisionSite::TurnNet`] (row PF3747): the net of a run at a turn mitre whose solve
//!   reads it as a surface.
//! - [`BoundSite::RibOnSurfaces`] (row PF1081): a tangent end's marched rib, its gap from both
//!   surfaces the march's own.
//!
//! [`DecisionSite::TurnNet`]: scx_num::cert::DecisionSite::TurnNet
//! [`BoundSite::RibOnSurfaces`]: scx_num::cert::BoundSite::RibOnSurfaces

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Recorded, Unproved};
use scx_num::units::{Accuracy, Length};
use scx_surface::blend::BlendNet;

use super::{GeomError, NetAsk, NetRefusal};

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

/// A rib's record, or its refusal: the value of either arm of `RibOnSurfaces`.
pub(super) type RibRecord = Result<Option<Arc<Recorded>>, GeomError>;

/// The record of a tangent end's marched rib by the pin's check (`tangent_end_rib_with`): the
/// march's gap `gap`, the largest drop of its points onto either surface, recorded with the
/// site's basis (`Deferred { RibOnSurfaces }`), in place of `on_surfaces`'s proof between the
/// points. A gap that is no accuracy refuses as the march's record does
/// ([`GeomError::Tolerance`]).
///
/// # Errors
///
/// None: the arm's own refusal rides in the value, as the Prove arm's.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(super) fn rib_on_surfaces(
    lic: &Licence<'_>,
    gap: f64,
) -> Result<Unproved<RibRecord>, core::convert::Infallible> {
    let rec = Accuracy::new(Length::from_mm(gap))
        .ok_or(GeomError::Tolerance)
        .map(|acc| {
            Some(Arc::new(Recorded {
                acc,
                basis: lic.site().basis(),
            }))
        });
    Ok(lic.unproved(rec))
}
