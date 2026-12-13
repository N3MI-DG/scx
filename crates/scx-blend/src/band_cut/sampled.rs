// Written for solidcorex. Apache-2.0.
//! The sampled arm of the decision site [`DecisionSite::PointClass`] (row `PF3769`): the band
//! check with each section's middle classified as the pin classifies it, by its ray fire
//! ([`scx_bodyq::classify_point_sampled`]). The judgement holds the arm's licence
//! ([`Judge`]'s `licence`), so the Prove arm cannot reach the sampled classification.
//!
//! [`DecisionSite::PointClass`]: scx_num::cert::DecisionSite::PointClass
//! [`Judge`]: super::Judge

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_num::cert::{Licence, Unproved};

use super::judge;
use crate::{BlendAsk, InsertError};

/// [`super::cuts_the_part`]'s sampled arm: the judgement with the middles classified by the
/// pin's ray fire.
///
/// # Errors
///
/// As [`super::cuts_the_part`].
pub(super) fn cuts_the_part(
    licence: &Licence<'_>,
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Unproved<Option<InsertError>>, InsertError> {
    judge(body, asks, cx, Some(licence)).map(|cut| licence.unproved(cut))
}
