// Written for solidcorex. Apache-2.0.
//! The sampled arms of scx-check's sites: each takes the fork's [`Licence`] (site lint L8).

use scx_num::cert::{Licence, Unproved};

use crate::findings::FeatureScope;

/// The sampled arm of `BoundSite::CrossPairs` ([`crate::check_feature`], row PF3765, ruled
/// 12-13): under Defer and Sample a feature's result is asked at [`crate::Scope::Feature`]
/// against the body it started from, the face pairs of the faces the feature made or changed,
/// and every other pair is owed, not asked. The pin asks no face pair at any level, so there
/// is no pin method; Prove asks every pair ([`FeatureScope::Full`]).
///
/// # Errors
///
/// None: the scope is chosen, never refused.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(crate) const fn owed_pairs_scope(
    lic: &Licence<'_>,
) -> Result<Unproved<FeatureScope>, core::convert::Infallible> {
    Ok(lic.unproved(FeatureScope::FullExceptOwedPairs))
}
