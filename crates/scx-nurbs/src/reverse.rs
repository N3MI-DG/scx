// Written for solidcorex. Apache-2.0.
//! Reversal: the same curve run the other way, with the parameter negated; and reflection,
//! the curve with chosen coordinates negated.
//!
//! The pin's `ReverseParameterization` reflects the knots about the domain (`a + b - t`),
//! which rounds each knot and can merge a knot with a neighbour. Negating them is exact, so
//! the reversal is total and a second reversal gives the curve back bit for bit (research 63
//! §3.9).

use crate::NurbsCurve;

impl<const D: usize> NurbsCurve<D> {
    /// The same curve run the other way, `C'(t) = C(-t)`, on the negated domain
    /// `[-b, -a]`: the knots negated in reverse order ([`KnotVector::negated`](crate::KnotVector::negated))
    /// and the control points, weights and homogeneous points reversed, each kept exactly.
    ///
    /// A side swaps with the parameter: `C'` at `-t` from [`Approach::Above`](crate::Approach::Above)
    /// is `C` at `t` from below, with the odd derivatives negated. The values agree to
    /// rounding (the basis sums run in the other order), not bit for bit.
    #[must_use]
    pub fn reversed(&self) -> Self {
        let rational = self
            .weights()
            .zip(self.weighted_points())
            .map(|(w, wp)| (backwards(w), backwards(wp)));
        Self::from_valid_parts(
            self.knot_vector().negated(),
            backwards(self.points()),
            rational,
        )
    }

    /// The curve with the coordinates where `negate` is set negated (a reflection in those
    /// axes), on the same knots and weights. The control points and the homogeneous points
    /// are each negated as stored, so the image is exact: negation commutes with every rounding
    /// of the evaluation (bit for bit but for the sign of a zero). A rational curve's stored homogeneous points need not
    /// be its control points times its weights to the bit (after [`NurbsCurve::insert_knot`],
    /// [`NurbsCurve::split`] or [`NurbsCurve::elevate`] they are what was computed and the
    /// points are their quotients), which is why the curve is not rebuilt from its points.
    #[must_use]
    pub fn reflected(&self, negate: [bool; D]) -> Self {
        // `-1 x` is `-x` to the bit, the sign of a zero included.
        self.multiplied(negate.map(|n| if n { -1.0 } else { 1.0 }))
    }

    /// The curve with each coordinate `k` multiplied by `by[k]` (an axis-aligned scale, a
    /// reflection where negative), on the same knots and weights: the image of the curve
    /// under that linear map, as a NURBS curve is an affine combination of its points. The
    /// control points and the homogeneous points are each multiplied as stored (as
    /// [`NurbsCurve::reflected`] negates them), so each coefficient rounds at most once, and
    /// not at all where `by[k]` is a signed power of two. `None` where a product is not finite
    /// or `by[k]` is zero.
    #[must_use]
    pub fn scaled(&self, by: [f64; D]) -> Option<Self> {
        if by.iter().any(|k| !k.is_finite() || *k == 0.0) {
            return None;
        }
        let image = self.multiplied(by);
        let finite = |v: &[[f64; D]]| v.iter().flatten().all(|c| c.is_finite());
        (finite(image.points()) && image.weighted_points().is_none_or(finite)).then_some(image)
    }

    /// The curve with each coordinate of axis `k` of its control points and homogeneous
    /// points multiplied by `by[k]`, as stored (a rational curve's stored homogeneous points
    /// need not be its control points times its weights to the bit), on the same knots and
    /// weights.
    fn multiplied(&self, by: [f64; D]) -> Self {
        let map = |v: &[[f64; D]]| -> Vec<[f64; D]> {
            v.iter()
                .map(|x| {
                    let mut y = *x;
                    for (c, k) in y.iter_mut().zip(by) {
                        *c *= k;
                    }
                    y
                })
                .collect()
        };
        let rational = self
            .weights()
            .zip(self.weighted_points())
            .map(|(w, wp)| (w.to_vec(), map(wp)));
        Self::from_valid_parts(self.knot_vector().clone(), map(self.points()), rational)
    }
}

fn backwards<T: Copy>(v: &[T]) -> Vec<T> {
    v.iter().rev().copied().collect()
}

#[cfg(test)]
mod tests {
    use crate::{Approach, KnotVector, NurbsCurve};

    fn curve(rational: bool) -> NurbsCurve<3> {
        let knots = vec![-1.0, -1.0, -1.0, -1.0, 0.25, 0.25, 1.5, 3.0, 3.0, 3.0, 3.0];
        let points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, -1.0],
            [2.0, -1.0, 0.5],
            [3.0, 0.5, 2.0],
            [4.0, 3.0, -2.0],
            [5.0, 1.0, 1.0],
            [6.0, -2.0, 0.0],
        ];
        let weights = rational.then(|| vec![1.0, 0.5, 2.0, 0.75, 1.25, 3.0, 1.0]);
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, weights).unwrap()
    }

    #[test]
    fn reversed_runs_back_over_the_negated_domain() {
        for rational in [false, true] {
            let c = curve(rational);
            let r = c.reversed();
            assert_eq!(r.domain(), c.domain().negated());
            assert_eq!(
                r.reversed(),
                c,
                "a second reversal is the curve, bit for bit"
            );
            for i in 0..=64 {
                let t = -1.0 + 4.0 * f64::from(i) / 64.0;
                for (side, other) in [
                    (Approach::Above, Approach::Below),
                    (Approach::Below, Approach::Above),
                ] {
                    let [p, d1, d2] = c.derivs::<3>(t, side).unwrap();
                    let [q, e1, e2] = r.derivs::<3>(-t, other).unwrap();
                    for k in 0..3 {
                        let tol = 1e-13 * (1.0 + p[k].abs() + d1[k].abs() + d2[k].abs());
                        assert!((p[k] - q[k]).abs() <= tol, "{rational} {t} point");
                        assert!((d1[k] + e1[k]).abs() <= 8.0 * tol, "{rational} {t} d1");
                        assert!((d2[k] - e2[k]).abs() <= 64.0 * tol, "{rational} {t} d2");
                    }
                }
            }
        }
    }

    /// Row PF3566: a reflection keeps the homogeneous points as stored, so a rational curve made
    /// by knot insertion, splitting or degree elevation (stored `w P` not `P * w` to the bit) is
    /// the exact negation of the original at every parameter.
    #[test]
    fn reflected_negates_a_rational_curve_bit_for_bit() {
        let c = curve(true);
        let (lo, hi) = c.split(0.7).unwrap();
        let made = [
            ("inserted", c.insert_knot(0.41, 1).unwrap()),
            ("inserted twice", c.insert_knot(1.9, 2).unwrap()),
            ("split low", lo),
            ("split high", hi),
            ("elevated", c.elevate(1).unwrap()),
        ];
        let mut off = 0;
        for (name, m) in &made {
            let (w, wp) = (m.weights().unwrap(), m.weighted_points().unwrap());
            off += m
                .points()
                .iter()
                .zip(w)
                .zip(wp)
                .filter(|&((p, &w), h)| p.map(|x| x * w) != *h)
                .count();
            for negate in [[true, false, false], [false, true, true], [true; 3]] {
                let r = m.reflected(negate);
                let sign = negate.map(|n| if n { -1.0 } else { 1.0 });
                assert_eq!(r.knot_vector(), m.knot_vector(), "{name}");
                assert_eq!(r.weights(), m.weights(), "{name}");
                for (a, b) in r.weighted_points().unwrap().iter().zip(wp) {
                    assert_eq!(*a, std::array::from_fn(|k| sign[k] * b[k]), "{name}");
                }
                for (a, b) in r.points().iter().zip(m.points()) {
                    assert_eq!(*a, std::array::from_fn(|k| sign[k] * b[k]), "{name}");
                }
                let d = m.domain();
                for i in 0..=100 {
                    let t = d.min() + (d.max() - d.min()) * f64::from(i) / 100.0;
                    let p = m.point(t, Approach::Above).unwrap();
                    let q = r.point(t, Approach::Above).unwrap();
                    // Equal as numbers: bit for bit but for the sign of a zero (`x + -x`
                    // rounds to +0 either way).
                    assert_eq!(q, std::array::from_fn(|k| sign[k] * p[k]), "{name} {t}");
                }
            }
            assert_eq!(
                m.reflected([false; 3]),
                *m,
                "{name}: no negation is the curve"
            );
        }
        assert!(
            off > 0,
            "some stored w P differ from P * w: the case the test guards"
        );
    }

    /// Row PF4213: a scale maps every point of the curve by the scale, to one rounding of
    /// each coefficient, and exactly (homogeneous points as stored) by a power of two; a zero
    /// or overflowing scale is `None`.
    #[test]
    fn scaled_maps_every_point() {
        for rational in [false, true] {
            let c = curve(rational).insert_knot(0.41, 1).unwrap();
            for by in [[3.0, 0.5, -1e3], [1e-3, 7.0, 1.0]] {
                let s = c.scaled(by).unwrap();
                assert_eq!(s.knot_vector(), c.knot_vector());
                assert_eq!(s.weights(), c.weights());
                let d = c.domain();
                for i in 0..=100 {
                    let t = d.min() + (d.max() - d.min()) * f64::from(i) / 100.0;
                    let p = c.point(t, Approach::Above).unwrap();
                    let q = s.point(t, Approach::Above).unwrap();
                    for k in 0..3 {
                        let want = by[k] * p[k];
                        let tol = 1e-12 * by[k].abs();
                        assert!((q[k] - want).abs() <= tol, "{rational} {by:?} {t}");
                    }
                }
            }
            let two = c.scaled([4.0, -0.5, 1.0]).unwrap();
            for (a, b) in two.points().iter().zip(c.points()) {
                assert_eq!(*a, [4.0 * b[0], -0.5 * b[1], b[2]]);
            }
            if let (Some(a), Some(b)) = (two.weighted_points(), c.weighted_points()) {
                for (a, b) in a.iter().zip(b) {
                    assert_eq!(*a, [4.0 * b[0], -0.5 * b[1], b[2]]);
                }
            }
            assert!(c.scaled([0.0, 1.0, 1.0]).is_none());
            assert!(c.scaled([1e308, 1.0, 1.0]).is_none());
        }
    }
}
