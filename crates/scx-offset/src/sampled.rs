// Written for solidcorex. Apache-2.0.
//! The sampled arms of scx-offset's sites: each takes the fork's [`Licence`] (site lint L8).

use scx_num::cert::{Licence, Owed, Unproved};

use crate::error::OffsetError;

/// The sampled arm of `BoundSite::ThickenSweep` (`thicken`, row PF4462, ruled 12-15): a group
/// of faces on one spline surface is not swept, so nothing is proved of its layers meeting
/// away from a fold: the sweep is owed (`Owed::ThickenSweep`), and no fitted net's proof
/// (`Owed::FittedSweep`) is taken. Each face's fold is still tested, by its layer's own offset
/// (`Read::layer`, the fit's fold check over the face's box), as the pin tests each face's
/// offset as it is made (`refuse_singular_or_folding_offset`).
///
/// # Errors
///
/// None: the route is chosen, never refused.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(crate) const fn unswept(
    lic: &Licence<'_>,
) -> Result<Unproved<Result<Option<Owed>, OffsetError>>, core::convert::Infallible> {
    Ok(lic.unproved(Ok(None)))
}
