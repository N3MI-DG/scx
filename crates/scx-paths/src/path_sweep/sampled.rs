// Written for solidcorex. Apache-2.0.
//! The Sample arm of `DecisionSite::PathStations` (row PF3626): the free-form path skin's
//! stations by the pin's rule (`crate::pin_stations`, the pin's `sweep_scale`), in place of
//! the turn rule's. The stations decide the tube's shape, so the decision marks the body
//! (`Owed::PathStations`).

use scx_num::cert::{Licence, Unproved};

/// The stations `stations` gives with the pin's rule (its argument `true`), stated unproved.
///
/// # Errors
///
/// `stations`' own.
pub(super) fn pin_stations<T, E>(
    lic: &Licence<'_>,
    stations: impl FnOnce(bool) -> Result<T, E>,
) -> Result<Unproved<T>, E> {
    stations(true).map(|s| lic.unproved(s))
}
