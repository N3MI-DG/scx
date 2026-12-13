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
        let flip = |v: &[[f64; D]]| -> Vec<[f64; D]> {
            v.iter()
                .map(|x| {
                    let mut y = *x;
                    for (c, _) in y.iter_mut().zip(negate).filter(|&(_, n)| n) {
                        *c = -*c;
                    }
                    y
                })
                .collect()
        };
        let rational = self
            .weights()
            .zip(self.weighted_points())
            .map(|(w, wp)| (w.to_vec(), flip(wp)));
        Self::from_valid_parts(self.knot_vector().clone(), flip(self.points()), rational)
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
}
