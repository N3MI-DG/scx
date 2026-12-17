// Written for solidcorex. Apache-2.0.
//! The pin's `local_curve_intersect` (`curve/curve/p3.rs`) for the seeded route's local solve
//! (row PF5054): from a guess in a pair of leaves, Newton's method on the crossing equations
//! (`SmCCIntersectENFO`, [`crossing`]) by the pin's `LocalSolveNd` ([`LocalSolveNd`]), to
//! the pin's accuracy (`SM_EFF_ZERO / 10` on the sum of the equations, twice the reach
//! accepted). A result within the reach and not within `SM_EFF_ZERO` is solved once more from
//! where the first solve ended, then polished to the curves' nearest approach, and where the
//! curves are nearly parallel there, by the tangent equations (`SmCCTangentIntENFO`,
//! [`tangent`]).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `local_curve_intersect` | [`Search::intersected`] |
//! | `CcIntersectEnfo::evaluate_equations`, its switch to the tangent equations | [`crossing`] |
//! | `CcTangentIntEnfo::static_evaluate` | [`tangent`] |
//! | `unitize_tangent` | [`unit_tangent`] |
//! | `CcIntersectEnfo`'s `IsConverged` (the gap below the scaled zero) | [`GapConverged`] |
//! | `local_curve_solve` with `Minimize`, the third stage | [`Search::polished`]: damped Newton steps to the least distance over the same leaves |
//!
//! The pin evaluates with `nonZeroTangent`, which at a point where a curve's first
//! derivative vanishes reads it from higher ones; here the jets are read as they are, and a
//! vanishing tangent takes [`unit_tangent`]'s second derivative as the pin's unitizing does.

use core::fmt;

use scx_algo::error::EvalError;
use scx_algo::local_solve_nd::{ConvergedNd, LocalSolveNd};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQ, EFF_ZERO_SQRT};
use scx_num::tol::are_same_to_tol;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::super::{Pair, Search};
use crate::Curve;

/// The pin's gap under which nearly parallel tangents switch the crossing equations to the
/// tangent ones (`dDistLimSq = 0.01`, squared).
const TANGENT_GAP_SQ: f64 = 0.01;

/// The pin's angle in degrees within which the tangents are taken as parallel for that
/// switch (`dAngLimDeg = 0.001`).
const TANGENT_SWITCH_DEG: f64 = 0.001;

/// The pin's angle in degrees within which the tangents at a result not within `SM_EFF_ZERO`
/// call for the tangent equations (`IsParallelTo(.., 2.0)`).
const TANGENT_POLISH_DEG: f64 = 2.0;

/// Why the tangent equations could not be evaluated: a tangent of (nearly) no length (the
/// pin's `SM_ERR`). The solve takes it as a failed evaluation, as the pin's does.
#[derive(Debug)]
struct NoTangent;

impl fmt::Display for NoTangent {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("a tangent of no length")
    }
}

impl EvalError for NoTangent {
    fn ends_solve(&self) -> bool {
        false
    }

    fn passes_through(&self) -> bool {
        false
    }

    fn never_ignored(&self) -> bool {
        false
    }
}

/// Equation values and their Jacobian at a pair of parameters.
type Equations = ([f64; 2], [[f64; 2]; 2]);

/// The pin's `sm_UnitizeTangent`: the unit first derivative `d1`; where it vanishes, the unit
/// second derivative `d2` when it heads along `gap`, else `gap`'s direction, else zero.
fn unit_tangent(d1: Vec3, d2: Vec3, gap: Vec3) -> Vec3 {
    let len = d1.length();
    if len > EFF_ZERO {
        return d1 / len;
    }
    if d2.dot(gap) > EFF_ZERO {
        let len = d2.length();
        if len > EFF_ZERO {
            return d2 / len;
        }
        let len = gap.length();
        if len > EFF_ZERO {
            return gap / len;
        }
    }
    Vec3::ZERO
}

/// The pin's `SmCCIntersectENFO::Evaluate` at `x`: the gap `a(t) - b(s)` dotted with each
/// unit tangent, the Jacobian's second order terms held to half the first order ones; where
/// the gap is under a tenth and the tangents parallel within a thousandth of a degree, the
/// tangent equations ([`tangent`]).
fn crossing(a: &Curve, b: &Curve, x: &[f64; 2]) -> Result<Equations, NoTangent> {
    let j1 = a.jet::<2>(x[0], Approach::Above);
    let j2 = b.jet::<2>(x[1], Approach::Above);
    let gap = j1.point - j2.point;
    let [d1, dd1] = j1.d;
    let [d2, dd2] = j2.d;
    if gap.length_squared() < TANGENT_GAP_SQ
        && d1.is_parallel_to(d2, TANGENT_SWITCH_DEG.to_radians())
    {
        return tangent(a, b, x);
    }
    let u1 = unit_tangent(d1, dd1, -gap);
    let u2 = unit_tangent(d2, dd2, gap);
    let u1t = d1.unitized_derivative(dd1);
    let u2t = d2.unitized_derivative(dd2);
    let term11 = d1.dot(u1);
    let term12 = gap.dot(u1t).max(-term11 / 2.0);
    let term21 = -d2.dot(u2);
    let term22 = gap.dot(u2t).min(-term21 / 2.0);
    Ok((
        [gap.dot(u1), gap.dot(u2)],
        [
            [term11 + term12, -d2.dot(u1)],
            [d1.dot(u2), term21 + term22],
        ],
    ))
}

/// The pin's `SmCCTangentIntENFO::StaticEvaluate` at `x`: the unit tangents' dot less its
/// sign, and the squared gap.
fn tangent(a: &Curve, b: &Curve, x: &[f64; 2]) -> Result<Equations, NoTangent> {
    let j1 = a.jet::<2>(x[0], Approach::Above);
    let j2 = b.jet::<2>(x[1], Approach::Above);
    let [d1, dd1] = j1.d;
    let [d2, dd2] = j2.d;
    if d1.length_squared() < EFF_ZERO || d2.length_squared() < EFF_ZERO {
        return Err(NoTangent);
    }
    let (u1, u2) = (d1 / d1.length(), d2 / d2.length());
    let (u1t, u2t) = (d1.unitized_derivative(dd1), d2.unitized_derivative(dd2));
    let gap = j1.point - j2.point;
    let dot = u1.dot(u2);
    let sign = if dot > 0.0 { 1.0 } else { -1.0 };
    Ok((
        [dot - sign, gap.dot(gap)],
        [
            [u1t.dot(u2), u1.dot(u2t)],
            [2.0 * d1.dot(gap), -2.0 * d2.dot(gap)],
        ],
    ))
}

/// The crossing equations' `IsConverged`: a guess within the accuracy is taken where the
/// gap is under `SM_EFF_ZERO` scaled by the points' size.
#[derive(Clone, Copy)]
struct GapConverged<'c> {
    curves: [&'c Curve; 2],
}

impl ConvergedNd<2> for GapConverged<'_> {
    fn solved(&self, _: &[f64; 2], _: &[f64; 2]) -> bool {
        false
    }

    fn guess_converged(&self, x: &[f64; 2], _: &[f64; 2]) -> bool {
        let [a, b] = self.curves;
        let (p, q) = (a.point(x[0]), b.point(x[1]));
        p.distance(q) < EFF_ZERO * (1.0 + p.max_dimension().max(q.max_dimension()))
    }
}

impl Search<'_, '_> {
    /// The pin's `local_curve_intersect` on the leaves' intervals `at` from `guess` (module
    /// docs): the meeting found, with its gap; `None` where Newton's method finds none, or
    /// one no nearer than the reach.
    pub(in crate::meetings) fn intersected(
        &self,
        guess: [f64; 2],
        at: [Extent1d; 2],
    ) -> Option<Pair> {
        let reach = self.reach;
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        let curves = [a, b];
        // the pin: bounded by the leaves, no periodicity, twice the reach accepted
        let base = LocalSolveNd {
            domain: at.map(ParamDomain::Bounded),
            acceptable_accuracy: 2.0 * reach,
            ..LocalSolveNd::<2>::new()
        };
        let solve = base.with_convergence(GapConverged { curves });
        let newton = |from: [f64; 2]| {
            solve
                .solve(|x| crossing(a, b, x), from)
                .ok()
                .and_then(|r| r.outcome.root())
        };
        let mut t = newton(guess)?;
        let mut gap = self.gap(t);
        // the tangents the pin reads for its last stage: at the last solve's end
        let mut read = t;
        if gap < EFF_ZERO_SQ {
            return Some(Pair { t, gap });
        }
        if gap >= reach {
            return None;
        }
        // not tight: once more from where the solve ended, where it moved
        if gap > EFF_ZERO
            && !(are_same_to_tol(t[0], guess[0], EFF_ZERO_SQRT)
                && are_same_to_tol(t[1], guess[1], EFF_ZERO_SQRT))
            && let Some(again) = newton(t)
        {
            read = again;
            let g = self.gap(again);
            if g < gap {
                (t, gap) = (again, g);
            }
        }
        // still not tight: the curves' nearest approach over the leaves
        if gap > EFF_ZERO && at.iter().all(|e| e.length() > 0.0) {
            let least = self.polished(Pair { t, gap }, at);
            if least.gap < gap {
                (t, gap) = (least.t, least.gap);
            }
        }
        // nearly parallel there: the tangent equations, very tight
        let d1 = a.jet::<1>(read[0], Approach::Above).d[0];
        let d2 = b.jet::<1>(read[1], Approach::Above).d[0];
        if gap > EFF_ZERO && d1.is_parallel_to(d2, TANGENT_POLISH_DEG.to_radians()) {
            let tight = LocalSolveNd {
                desired_accuracy: EFF_ZERO_SQ,
                ..base
            };
            if let Ok(r) = tight.solve(|x| tangent(a, b, x), t) {
                let x = r.outcome.into_value();
                let g = self.gap(x);
                if g < gap {
                    return Some(Pair { t: x, gap: g });
                }
            }
        }
        Some(Pair { t, gap })
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_nurbs::{Approach, KnotVector, NurbsCurve};

    use super::{Equations, NoTangent, crossing, tangent};
    use crate::Curve;

    /// A one-span curve through `points` (a Bezier curve), rational where `weights` are given.
    fn bezier(points: &[[f64; 3]], weights: Option<Vec<f64>>) -> Curve {
        let n = points.len();
        let mut knots = vec![0.0; n];
        knots.extend(vec![1.0; n]);
        let kv = KnotVector::new(n - 1, knots).unwrap();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(kv, points.to_vec(), weights).unwrap(),
        ))
    }

    /// The Jacobian of `f` at `x` by central differences.
    fn differenced(
        f: impl Fn(&[f64; 2]) -> Result<Equations, NoTangent>,
        x: [f64; 2],
    ) -> [[f64; 2]; 2] {
        let h = 1e-6;
        let mut out = [[0.0; 2]; 2];
        for j in 0..2 {
            let (mut lo, mut hi) = (x, x);
            lo[j] -= h;
            hi[j] += h;
            let (flo, fhi) = (f(&lo).unwrap().0, f(&hi).unwrap().0);
            for i in 0..2 {
                out[i][j] = (fhi[i] - flo[i]) / (2.0 * h);
            }
        }
        out
    }

    /// Row PF5054: the crossing equations are the gap along each unit tangent, zero where the
    /// curves cross, and their Jacobian is theirs but where the pin's limit on its second
    /// order terms binds (at `[0.45, 0.6]` the first diagonal term); the tangent equations'
    /// Jacobian is theirs.
    #[test]
    fn crossing_and_tangent_equations_have_their_jacobians() {
        let a = bezier(&[[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, 0.0, 0.0]], None);
        let b = bezier(
            &[[0.0, 1.5, 0.0], [1.0, -0.5, 0.0], [2.0, 1.5, 0.0]],
            Some(vec![1.0, 0.7, 1.0]),
        );
        for x in [[0.3, 0.4], [0.45, 0.6], [0.7, 0.2]] {
            let (_, jac) = crossing(&a, &b, &x).unwrap();
            let want = differenced(|x| crossing(&a, &b, x), x);
            // a diagonal term is its own or, where the pin's limit binds, half the first
            // order term: the tangent's length, with the sign of the curve's side
            let held = [
                a.jet::<1>(x[0], Approach::Above).d[0].length() / 2.0,
                -b.jet::<1>(x[1], Approach::Above).d[0].length() / 2.0,
            ];
            for (i, (r, w)) in jac.iter().zip(want).enumerate() {
                for (j, (v, w)) in r.iter().zip(w).enumerate() {
                    let ok = (v - w).abs() < 1e-5 || (i == j && (v - held[i]).abs() < 1e-12);
                    assert!(ok, "{x:?}: {jac:?} against {want:?}");
                }
            }
            let (_, jac) = tangent(&a, &b, &x).unwrap();
            let want = differenced(|x| tangent(&a, &b, x), x);
            for (r, w) in jac.iter().zip(want) {
                for (v, w) in r.iter().zip(w) {
                    assert!((v - w).abs() < 1e-5, "{x:?}: {jac:?} against {want:?}");
                }
            }
        }
        // where the curves cross, both values are zero: the cap and a line through it
        let line = bezier(&[[0.0, 0.5, 0.0], [2.0, 0.5, 0.0]], None);
        // the cap is 4t(1-t) high: a half at t = (1 - 1/sqrt 2) / 2; the line at x = 2t
        let t = (1.0 - 0.5_f64.sqrt()) / 2.0;
        let (f, _) = crossing(&a, &line, &[t, t]).unwrap();
        assert!(f.iter().all(|v| v.abs() < 1e-15), "{f:?}");
    }
}
