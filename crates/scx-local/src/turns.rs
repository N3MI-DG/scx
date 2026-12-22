// Written for solidcorex. Apache-2.0.
//! Parameters of periodic curves moved by whole periods.

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_nurbs::Approach;

/// `t` moved by whole periods `per` into `[from, from + per)`, in one step however far off it
/// is; `t` itself, bit for bit, where it lies there.
pub(crate) fn from_on(t: f64, from: f64, per: f64) -> f64 {
    let there = |t: f64| t >= from && t < from + per;
    if there(t) {
        return t;
    }
    let on = t - per * ((t - from) / per).floor();
    // The step rounds: one that ends on the far end, or under the near one, is a turn out.
    [on, on - per, on + per]
        .into_iter()
        .find(|&t| there(t))
        .unwrap_or(on)
}

/// `t` moved by whole periods `per` into `(from, from + per]`, as [`from_on`].
pub(crate) fn past(t: f64, from: f64, per: f64) -> f64 {
    let there = |t: f64| t > from && t <= from + per;
    if there(t) {
        return t;
    }
    let on = t - per * (((t - from) / per).ceil() - 1.0);
    [on, on + per, on - per]
        .into_iter()
        .find(|&t| there(t))
        .unwrap_or(on)
}

/// Whether the parameters at both ends of `over` tell a step of `eps` apart.
pub(crate) fn holds_step(over: &Extent1d, eps: f64) -> bool {
    [over.min(), over.max()]
        .iter()
        .all(|t| t + eps > *t && t - eps < *t)
}

/// `tol` as a step of `curve`'s parameter at the start of `over`.
pub(crate) fn param_tol(curve: &Curve, over: &Extent1d, tol: f64) -> f64 {
    tol / curve.jet::<1>(over.min(), Approach::Above).d[0]
        .length()
        .max(tol)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use super::*;

    /// Row `PF6607`: a parameter any number of turns off is brought back in one step (turn by
    /// turn, 1e17 less a period of 1 is 1e17 again), one in place is left bit for bit, and a
    /// range out there no longer holds a small step.
    #[test]
    fn a_parameter_many_turns_off_is_brought_back_in_one_step() {
        for t in [0.25, 1.25, -7.75, 3.0e9 + 0.25, -3.0e9 + 0.25] {
            assert_eq!(from_on(t, 0.0, 1.0), 0.25);
            assert_eq!(past(t, 0.0, 1.0), 0.25);
        }
        assert_eq!((from_on(2.0, 1.0, 1.0), past(2.0, 1.0, 1.0)), (1.0, 2.0));
        assert_eq!(from_on(0.1 + 0.2, 0.0, 1.0), 0.1 + 0.2);
        for t in [1.0e17, -1.0e17, 1.0e300] {
            assert!((0.0..1.0).contains(&from_on(t, 0.0, 1.0)), "{t}");
            assert!(past(t, 0.0, 1.0) > 0.0 && past(t, 0.0, 1.0) <= 1.0, "{t}");
        }
        // A step that rounds onto the end it may not reach goes on to the other.
        assert_eq!(from_on(-1.0e-20, 0.0, 1.0), 0.0);
        assert_eq!(past(1.0e-20, 0.0, 1.0), 1.0e-20);
        let at = |t: f64| Extent1d::new(t, t + 64.0).unwrap();
        assert!(holds_step(&at(0.0), 1e-7) && holds_step(&at(-1.0e6), 1e-7));
        assert!(!holds_step(&at(1.0e17), 1e-7) && !holds_step(&at(-1.0e17), 1e-7));
    }
}
