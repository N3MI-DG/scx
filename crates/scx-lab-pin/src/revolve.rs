// Written for solidcorex. Apache-2.0.
//! The lab's revolve ([`scx_lab::revolve`]) on the pin: the profile's curves
//! ([`crate::taper::curves`], the same points scx gets) in the `x, y` plane, turned a whole turn
//! about y by `solidcore_ops::sweep::revolve`, capped (a solid); the caller places it by the
//! frame.

use scx_lab::revolve::Revolved;
use solidcore_ops as ops;
use solidcore_ops::Body;

/// `r` built on the pin in its own frame (the caller transforms it).
///
/// # Errors
///
/// [`ops::Error::Argument`] for a profile that makes no region; the pin's revolve's error.
pub fn make(r: &Revolved) -> ops::Result<Body> {
    let profile = crate::taper::curves(&r.profile).ok_or(ops::Error::Argument)?;
    ops::sweep::revolve(
        &profile,
        [0.0; 3],
        [0.0, 1.0, 0.0],
        2.0 * core::f64::consts::PI,
        true,
    )
}
