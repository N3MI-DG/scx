// Written for solidcorex. Apache-2.0.
//! The sampled arm of decision site `FitFoot` (row PF3745, research 105 §4): a fit run with
//! the pin's sampled feet, its answer unproved.

use scx_brep::op::Cx;
use scx_num::cert::{Licence, Unproved};

use super::Feet;
use crate::InsertError;

/// `fit` with the sampled feet (`Feet::Sampled`, within `zone`), its answer unproved under
/// `licence`.
///
/// # Errors
///
/// `fit`'s.
pub(super) fn fit<T>(
    licence: &Licence<'_>,
    zone: f64,
    cx: &mut Cx<'_>,
    fit: impl FnOnce(Feet<'_, '_>, &mut Cx<'_>) -> Result<T, InsertError>,
) -> Result<Unproved<T>, InsertError> {
    fit(Feet::Sampled(licence, zone), cx).map(|v| licence.unproved(v))
}
