// Written for solidcorex. Apache-2.0.
//! Whether a point of a rail proves the rail another edge than a curve beside it (row PF6410).

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, GapError, Short, point_curve_gap};

use crate::insert::InsertError;

/// Whether `at` is proved farther than `allowed` from every point of `other` over `along`: a
/// lower bound on the distance past it. A gap within a thousandth of `allowed`
/// ([`Aim::near`]), or one not decided for its precision, proves nothing: `false`.
///
/// `at` is the evaluated point the caller's error was measured from, so its own rounding is in
/// that error; the curve's is in the gap's bracket.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`], from the search.
pub(crate) fn stands_off(
    at: Point3,
    other: &Curve,
    along: &Extent1d,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    match point_curve_gap(at, other, along, Aim::near(allowed), budget, stop) {
        Ok(gap) => Ok(gap.exceeds(allowed) == Some(true)),
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => Err(InsertError::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(InsertError::Stopped),
        Err(_) => Ok(false),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use scx_curve::Circle;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    use super::*;
    use crate::insert::vertex_reach;

    const TOL: f64 = 5e-6;

    /// Half the circle of radius `r` about the origin.
    fn arc(r: f64) -> (Curve, Extent1d) {
        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap());
        (c, Extent1d::new(0.0, core::f64::consts::PI).unwrap())
    }

    fn off(p: &Curve, q: &(Curve, Extent1d), allowed: f64) -> bool {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        stands_off(p.point(1.3), &q.0, &q.1, allowed, &mut budget, &stop).unwrap()
    }

    /// Two rails of one circle of radius 1, one within 1e-7 of it and one 5e-5 off it: neither
    /// is told from the other, asked either way. Charged the tight rail's error alone, the gap
    /// passes the allowance.
    #[test]
    fn two_rails_of_one_curve_with_unequal_errors_are_not_told_apart() {
        let (tight, loose) = (arc(1.0 + 1e-7), arc(1.0 - 5e-5));
        let [et, el] = [1e-7, 5e-5];
        let both = vertex_reach(TOL, et + el);
        assert!(!off(&tight.0, &loose, both));
        assert!(!off(&loose.0, &tight, both));
        assert!(off(&tight.0, &loose, vertex_reach(TOL, et)));
    }

    /// A rail moved off the curve by a hundredth more than the allowance is another edge, by a
    /// hundredth less is not, and by the allowance itself is not proved to be.
    #[test]
    fn a_rail_moved_past_the_allowance_is_another_edge() {
        let allowed = vertex_reach(TOL, 1e-7 + 1e-5);
        let rim = arc(1.0);
        for (by, apart) in [(1.01, true), (0.99, false), (1.0, false)] {
            assert_eq!(
                off(&arc(1.0 - by * allowed).0, &rim, allowed),
                apart,
                "{by}"
            );
        }
    }

    /// The distance is to the piece asked about: the point across the circle is past the half's
    /// ends, not on the curve.
    #[test]
    fn a_point_past_the_piece_is_off_it() {
        let rim = arc(1.0);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let across = rim.0.point(-1.0);
        assert!(stands_off(across, &rim.0, &rim.1, 0.5, &mut budget, &stop).unwrap());
    }

    /// A stop is passed on, not read as no evidence.
    #[test]
    fn a_stop_is_passed_on() {
        let rim = arc(1.0);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        stop.set();
        let got = stands_off(rim.0.point(1.0), &rim.0, &rim.1, 1e-5, &mut budget, &stop);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    }

    /// So is a spent budget.
    #[test]
    fn a_spent_budget_is_passed_on() {
        let rim = arc(1.0);
        let (mut budget, stop) = (Budget::new(0), Stop::new());
        let got = stands_off(rim.0.point(1.0), &rim.0, &rim.1, 1e-5, &mut budget, &stop);
        assert!(matches!(got, Err(InsertError::Exhausted(_))), "{got:?}");
    }
}
