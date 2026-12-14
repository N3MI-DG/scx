// Written for solidcorex. Apache-2.0.
//! The exact span (diameter) of a curve over an interval where it has a closed form (row
//! PF3449): its square held as an exact quotient of the stored doubles, so a span against an
//! allowance (an edge against the zone) is decided to the last bit where a double enclosure
//! of the curve's points only straddles it.
//!
//! A line `origin + t d` over `[a, b]` spans `|d| (b - a)`; a NURBS curve of degree 1 with two
//! control points `p`, `q` of one weight over its knots' domain `[u0, u1]` runs between them
//! at an even speed (and on past its knots, as [`Curve::as_line`] reads it), so over `[a, b]`
//! it spans `|q - p| (b - a) / (u1 - u0)`. Both squares are sums and products of the stored
//! doubles, computed in [`Expansion`]s with no rounding. The span of a straight curve over an
//! interval is its diameter (the farthest two of its points are its ends). A circle of radius
//! `r` (about its frame, orthonormal by definition) over at least half a turn holds two
//! opposite points, so its diameter is `2 r`; the turn is read as at least half when the
//! interval is longer than the double `PI` (which is under the true half turn). The diameter
//! is what scx-check's `DegenerateEdge` measures and scx-local's replacement compares with
//! the zone.

use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;

use crate::curve::Curve;

/// The square of a curve's span over an interval, exactly: `squared / scale`.
#[derive(Debug, Clone, PartialEq)]
pub struct ExactSpan {
    squared: Expansion,
    scale: Expansion,
}

impl ExactSpan {
    /// Whether the span is within `allowance`: at most it, exactly (`allowance` finite and
    /// not negative).
    #[must_use]
    pub fn within(&self, allowance: f64) -> bool {
        let a = Expansion::of(allowance);
        self.squared.sub(&a.mul(&a).mul(&self.scale)).sign() <= 0
    }

    /// An interval holding the span.
    #[must_use]
    pub fn length(&self) -> Ivl {
        (self.squared.enclosure() / self.scale.enclosure()).sqrt()
    }
}

impl Curve {
    /// The exact span of this curve over `interval` where it has a closed form: a
    /// [`Curve::Line`], a NURBS curve of degree 1 with two control points of one weight (the
    /// curves [`Curve::as_line`] reads as lines, taken from their stored data, not from the
    /// rounded line), and a circle over more than the double `PI`. `None` for every other
    /// curve and interval.
    #[must_use]
    pub fn exact_span(&self, interval: &Extent1d) -> Option<ExactSpan> {
        let dt = Expansion::difference(interval.max(), interval.min());
        let dt2 = dt.mul(&dt);
        let square =
            |v: [Expansion; 3]| v.iter().fold(Expansion::default(), |s, x| s.add(&x.mul(x)));
        let difference = |q: &[f64; 3], p: &[f64; 3]| {
            let [qx, qy, qz] = *q;
            let [px, py, pz] = *p;
            [(qx, px), (qy, py), (qz, pz)].map(|(a, b)| Expansion::difference(a, b))
        };
        match self {
            Self::Line(l) => {
                let d = l.direction();
                let d2 = square([d.x, d.y, d.z].map(Expansion::of));
                Some(ExactSpan {
                    squared: d2.mul(&dt2),
                    scale: Expansion::of(1.0),
                })
            }
            Self::Nurbs(n) => {
                let [p, q] = n.points() else { return None };
                let uneven = matches!(n.weights(), Some([a, b]) if a != b);
                if n.degree() != 1 || uneven {
                    return None;
                }
                let over = n.domain();
                let du = Expansion::difference(over.max(), over.min());
                if du.sign() <= 0 {
                    return None;
                }
                let d2 = square(difference(q, p));
                Some(ExactSpan {
                    squared: d2.mul(&dt2),
                    scale: du.mul(&du),
                })
            }
            Self::Circle(c) if interval.max() - interval.min() > core::f64::consts::PI => {
                let d = Expansion::of(2.0 * c.radius().mm());
                Some(ExactSpan {
                    squared: d.mul(&d),
                    scale: Expansion::of(1.0),
                })
            }
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;
    use crate::{Circle, Line};

    fn ivl(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    /// An edge along x from `10` to the first double at least `zone` past it is decided past
    /// the zone, and one a unit in the last place shorter within it, though both lie within
    /// a few units of `10`'s last place of the zone, where a double enclosure of their
    /// points straddles it.
    #[test]
    fn a_line_one_ulp_either_side_of_the_zone_is_decided() {
        let zone = 1e-5;
        let mut end = 10.0 + zone;
        while end - 10.0 < zone {
            end = f64::next_up(end);
        }
        let line = Curve::Line(
            Line::through(Point3::new(10.0, 0.0, 0.0), Point3::new(end, 0.0, 0.0)).unwrap(),
        );
        let unit =
            Curve::Line(Line::new(Point3::new(10.0, 3.0, -1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
        for (c, over) in [(&line, ivl(0.0, 1.0)), (&unit, ivl(10.0, end))] {
            let s = c.exact_span(&over).unwrap();
            assert!(!s.within(zone), "{c:?}");
            assert!(s.length().lo <= end - 10.0 && end - 10.0 <= s.length().hi);
        }
        let short = f64::next_down(end);
        let s = unit.exact_span(&ivl(10.0, short)).unwrap();
        assert!(s.within(zone));
        // Exactly the allowance is within it.
        let s = unit.exact_span(&ivl(0.0, 0.5)).unwrap();
        assert!(s.within(0.5) && !s.within(f64::next_down(0.5)));
    }

    /// A two-point degree-1 NURBS curve spans its points' distance scaled by the interval's
    /// share of its knots, exactly; a circle over more than the double `PI` spans `2 r`; a
    /// shorter arc has no exact span.
    #[test]
    fn a_two_point_nurbs_spans_its_share_of_the_chord() {
        let k = KnotVector::new(1, vec![0.0, 0.0, 4.0, 4.0]).unwrap();
        let n = NurbsCurve::new(k, vec![[0.0, 0.0, 0.0], [0.0, 3.0, 4.0]], None).unwrap();
        let c = Curve::Nurbs(Arc::new(n));
        let s = c.exact_span(&ivl(1.0, 3.0)).unwrap();
        assert!(s.within(2.5) && !s.within(f64::next_down(2.5)));
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let circle =
            Curve::Circle(Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap());
        assert!(circle.exact_span(&ivl(0.0, 1.0)).is_none());
        assert!(
            circle
                .exact_span(&ivl(0.0, core::f64::consts::PI))
                .is_none()
        );
        let half = circle
            .exact_span(&ivl(0.0, f64::next_up(core::f64::consts::PI)))
            .unwrap();
        assert!(half.within(2.0) && !half.within(f64::next_down(2.0)));
    }
}
