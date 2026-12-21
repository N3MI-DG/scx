// Written for solidcorex. Apache-2.0.
//! A loft's turned end kept near the free loft ([`LeaveReach::NearFree`], task `PF6128`; the
//! pin has no such rule).
//!
//! At a corner of an end section the turned derivative is the line both turned walls hold,
//! `1 / sin(θ/2)` long in the section's plane for a corner of angle `θ`. Its direction is what
//! the angle asks; its length runs away as the corner closes, and a polynomial skin that keeps
//! it swings far out of the sections. The derivative at the end is kept here and the skin is
//! drawn back to the free one away from it.
//!
//! **The blend.** With `P` the conditioned skin, `F` the free one (both homogeneous, on the
//! sections' own knots along `u`) and `t` the loft's parameter over `[0, 1]`,
//!
//! `E = P + K g F`, `g = t (1 − t)`, `K >= 0`,
//!
//! point and weight alike. As points `E` is the mean of `P` and `F` with the weights `w_P` and
//! `K g w_F`, so:
//! - `E − P = K g w_F (F − P) / (w_P + K g w_F)` vanishes to second order at both ends (`g`
//!   and `F − P` both vanish there): the end's points and its derivative at every `u` are
//!   `P`'s, the asked angle and strength;
//! - on a section between the ends `E` lies between two points each within its own skin's
//!   bound of the section's, so it is within the larger of the two bounds
//!   ([`Skinned::through`]) over the whole section, not at samples;
//! - every weight is positive where `P`'s and `F`'s are.
//!
//! **How near.** `D`, a third of the longest way a control point goes from the first section to
//! the last, times the larger strength (at least 1): the longest handle of a two-section loft
//! at that strength. `K` is the least the proof below takes for `|E − F| <= D` over the whole
//! skin; it is formed once, from the two nets, and nothing is built to choose it.
//!
//! **The proof.** `E − F = A / (w_F (w_P + K g w_F))` for `A = X_P w_F − X_F w_P` (`X` the
//! numerators), which vanishes at both ends of the loft. As `4 g <= 1`, it is enough that
//!
//! `|A / g| <= D (4 w_F w_P + K w_F²)`.
//!
//! On each cell of the two nets' spans both sides are taken in tensor Bernstein form (`A`
//! divided by its own factors `t` and `1 − t` at the loft's ends, what is left of `g`
//! multiplied onto the right side) and compared coefficient by coefficient, a vector
//! coefficient by its length: the basis is nonnegative, so the inequality holds all over the
//! closed cell once it holds for each. Each coefficient carries its rounding, and `K` is the
//! most any asks, 0 where none does; then `E` is `P`, bit for bit. (The two skins' rows on an
//! end section differ by their interpolation's rounding, inside their `through`; that is left
//! out of `A`.)
//!
//! So the points lie within `D` of the free loft at every corner angle, however long the
//! turned derivative is.

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3};
use scx_num::certified::gamma;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::bezier::{Patch, patch_on};
use scx_nurbs_surface::skin::Skinned;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::Leave;

/// `turned` drawn back to the free skin `free` ([module](self)); `turned` itself where it is
/// near enough already. `None` where the bound cannot be formed (a coefficient not finite, a
/// weight not positive).
pub(super) fn near_free(
    turned: Skinned<3>,
    free: &Skinned<3>,
    leaves: [Leave; 2],
) -> Option<Skinned<3>> {
    let far = allowance(&free.surface, leaves)?;
    let k = blend(&turned.surface, &free.surface, far)?;
    if k == 0.0 {
        return Some(turned);
    }
    Some(Skinned {
        surface: blended(&turned.surface, &free.surface, k)?,
        through: turned.through.max(free.through),
    })
}

/// `D` ([module](self)).
pub(super) fn allowance(free: &NurbsSurface<3>, leaves: [Leave; 2]) -> Option<f64> {
    let net = free.points();
    let last = net.ncols().checked_sub(1)?;
    let mut far = 0.0_f64;
    for i in 0..net.nrows() {
        let (a, b) = (net.get(i, 0)?, net.get(i, last)?);
        far = far.max((Vec3::from_array(*b) - Vec3::from_array(*a)).length());
    }
    let strength = leaves.iter().fold(1.0_f64, |m, l| m.max(l.strength));
    Some(strength * far / 3.0)
}

/// `K` ([module](self)) for the turned skin `p` and the free one `f` within `far` of it.
pub(super) fn blend(p: &NurbsSurface<3>, f: &NurbsSurface<3>, far: f64) -> Option<f64> {
    if p.knot_vector(ParamAxis::U) != f.knot_vector(ParamAxis::U) {
        return None;
    }
    let (pt, ft) = (p.knots(ParamAxis::V), f.knots(ParamAxis::V));
    let (v0, v1) = (*pt.first()?, *pt.last()?);
    let mut cuts: Vec<f64> = pt.iter().chain(ft).copied().collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let u = p.knots(ParamAxis::U);
    let mut most = 0.0_f64;
    for ends in cuts.windows(2) {
        let &[a, b] = ends else { return None };
        let (sp, sf) = (span_at(pt, a)?, span_at(ft, a)?);
        let across = [a, b].map(|v| (v - v0) / (v1 - v0));
        for (su, pair) in u.windows(2).enumerate() {
            let &[ua, ub] = pair else { return None };
            if ua < ub {
                let (lo, hi) = (Point2::new(ua, a), Point2::new(ub, b));
                let (p, f) = (patch_on(p, su, sp, lo, hi)?, patch_on(f, su, sf, lo, hi)?);
                most = most.max(cell(&Form::of(&p)?, &Form::of(&f)?, across, far)?);
            }
        }
    }
    most.is_finite().then_some(most)
}

/// The span of `t` that starts at or before `a` and ends past it.
fn span_at(t: &[f64], a: f64) -> Option<usize> {
    t.windows(2)
        .position(|w| matches!(*w, [x, y] if x <= a && a < y))
}

/// The numerators and the weight of a Bézier patch, with error bounds.
struct Form {
    x: Bounded3,
    w: Bounded,
}

impl Form {
    fn of(p: &Patch) -> Option<Self> {
        let (du, dv) = p.degrees;
        let one = |k: usize| -> Option<Bounded> {
            let c = p.net.iter().map(|(h, _)| h.get(k).copied());
            let err = p.net.iter().map(|(_, e)| e.get(k).copied());
            Some(Bounded {
                f: Bernstein2::new(du, dv, c.collect::<Option<_>>()?).ok()?,
                err: err
                    .collect::<Option<Vec<_>>>()?
                    .into_iter()
                    .fold(0.0, f64::max),
            })
        };
        Some(Self {
            x: Poly3::new(one(0)?, one(1)?, one(2)?),
            w: one(3)?,
        })
    }
}

/// The least `K` for which every coefficient of the inequality holds over one cell, `t` from
/// `a` to `b` on it.
fn cell(p: &Form, f: &Form, [a, b]: [f64; 2], far: f64) -> Option<f64> {
    let mut gap =
        p.x.mul_each(&f.w)
            .ok()?
            .sub(&f.x.mul_each(&p.w).ok()?)
            .ok()?;
    // What is left of `g` once `A` is divided by `s` at the loft's start and by `1 − s` at its
    // end, `s` the cell's own parameter: `t = (b − a) s` on the first cell and
    // `1 − t = (b − a) (1 − s)` on the last.
    let line = |x: f64, y: f64| Bernstein2::new(0, 1, vec![x, y]).ok();
    let mut left = Bernstein2::constant(1.0);
    if a == 0.0 {
        gap = gap.map(|c| divided(&c.flip_v())).each()?.flip_v();
        left = left.scale(b);
    } else {
        left = left.mul(&line(a, b)?).ok()?;
    }
    if b == 1.0 {
        gap = gap.map(divided).each()?;
        left = left.scale(1.0 - a);
    } else {
        left = left.mul(&line(1.0 - a, 1.0 - b)?).ok()?;
    }
    // Each coefficient of `left` is a few operations on numbers in [0, 1].
    let left = Bounded {
        err: gamma(8) * left.max_abs_coefficient(),
        f: left,
    };
    let own = f.w.mul(&p.w).ok()?.mul(&left).ok()?;
    let drawn = f.w.mul(&f.w).ok()?.mul(&left).ok()?;
    let (gu, gv) = gap.x.f.degrees();
    let (ou, ov) = own.f.degrees();
    let (ru, rv) = drawn.f.degrees();
    let (du, dv) = (gu.max(ou).max(ru), gv.max(ov).max(rv));
    let raised = |c: &Bounded| -> Option<(Vec<f64>, f64)> {
        let to = c.f.elevate(du, dv).ok()?;
        // An elevated coefficient is a mean of the form's: the same error, and the rounding
        // of the sum of at most `du dv` products.
        let err = c.err + gamma(4 * (du + 1) * (dv + 1)) * c.f.max_abs_coefficient();
        Some((to.coefficients().to_vec(), err))
    };
    let (x, y, z) = (raised(&gap.x)?, raised(&gap.y)?, raised(&gap.z)?);
    let (own, drawn) = (raised(&own)?, raised(&drawn)?);
    let mut most = 0.0_f64;
    for i in 0..(du + 1) * (dv + 1) {
        let at = |c: &(Vec<f64>, f64)| c.0.get(i).copied();
        let gap = Vec3::new(
            at(&x)?.abs() + x.1,
            at(&y)?.abs() + y.1,
            at(&z)?.abs() + z.1,
        )
        .length();
        let (own, drawn) = (at(&own)? - own.1, at(&drawn)? - drawn.1);
        // The quotient's own few roundings.
        let past = gap * (1.0 + gamma(8)) / far - 4.0 * own;
        if past.is_nan() {
            return None;
        }
        if past > 0.0 {
            if drawn.is_nan() || drawn <= 0.0 {
                return None;
            }
            most = most.max(past / drawn * (1.0 + gamma(4)));
        }
    }
    Some(most)
}

/// `c / (1 − v)` for a form that vanishes at `v = 1`, its last coefficients (its rounding
/// there) left out; the quotient's bound is the form's times the most a coefficient grows by.
fn divided(c: &Bounded) -> Option<Bounded> {
    let (du, dv) = c.f.degrees();
    let mut coefficients = c.f.coefficients().to_vec();
    for last in coefficients.iter_mut().skip(dv).step_by(dv + 1) {
        *last = 0.0;
    }
    let f = Bernstein2::new(du, dv, coefficients).ok()?.div_v1()?;
    #[allow(clippy::cast_precision_loss)] // a degree
    let grown = dv as f64;
    Some(Bounded {
        err: c.err * grown * (1.0 + gamma(4)) + gamma(4) * f.max_abs_coefficient(),
        f,
    })
}

/// The three coordinates, when each is there.
trait Each {
    fn each(self) -> Option<Bounded3>;
}

impl Each for Poly3<Option<Bounded>> {
    fn each(self) -> Option<Bounded3> {
        Some(Poly3::new(self.x?, self.y?, self.z?))
    }
}

/// `p + k g f` ([module](self)): row by row along `v`, each the product and the sum of
/// polynomial curves in `(w x, w y, w z, w)`, so its knots are the two skins' and no smoother
/// or rougher than theirs.
fn blended(p: &NurbsSurface<3>, f: &NurbsSurface<3>, k: f64) -> Option<NurbsSurface<3>> {
    let v = p.knot_vector(ParamAxis::V);
    let (v0, v1) = (*v.knots().first()?, *v.knots().last()?);
    let ends = KnotVector::new(2, vec![v0, v0, v0, v1, v1, v1]).ok()?;
    let g = NurbsCurve::new(ends, vec![[0.0], [0.5 * k], [0.0]], None).ok()?;
    let mut knots = None::<KnotVector>;
    let rows = p.points().nrows();
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..rows {
        let drawn = homogeneous_row(f, i)?.times(&g).ok()?;
        let row = homogeneous_row(p, i)?.sum(&drawn).ok()?;
        if knots.get_or_insert_with(|| row.knot_vector().clone()) != row.knot_vector() {
            return None;
        }
        for &[x, y, z, w] in row.points() {
            points.push([x, y, z]);
            weights.push(w);
        }
    }
    let cols = points.len().checked_div(rows)?;
    NurbsSurface::from_homogeneous(
        p.knot_vector(ParamAxis::U).clone(),
        knots?,
        Net::new(rows, cols, points).ok()?,
        Net::new(rows, cols, weights).ok()?,
    )
    .ok()
}

/// Row `i` of `s` along `v` as a polynomial curve in `(w x, w y, w z, w)`.
fn homogeneous_row(s: &NurbsSurface<3>, i: usize) -> Option<NurbsCurve<4>> {
    let net = s.weighted_points().unwrap_or_else(|| s.points());
    let points = (0..net.ncols())
        .map(|j| {
            let &[x, y, z] = net.get(i, j)?;
            let w = match s.weights() {
                Some(w) => *w.get(i, j)?,
                None => 1.0,
            };
            Some([x, y, z, w])
        })
        .collect::<Option<Vec<_>>>()?;
    NurbsCurve::new(s.knot_vector(ParamAxis::V).clone(), points, None).ok()
}

#[cfg(test)]
mod tests {
    use super::super::{DEGREE, LeaveReach, left};
    use super::*;
    use crate::loft::error::End;
    use core::f64::consts::FRAC_1_SQRT_2;
    use scx_num::budget::Stop;
    use scx_num::fmath;
    use scx_nurbs::{Approach, CompatibleCurves};
    use scx_nurbs_surface::fit::Edge;
    use scx_nurbs_surface::skin::{Skin, skin};

    /// Four rational quarters in z = `z` round from `(-c, -c)`, the control point between two
    /// corners `m` from the axis with the weight `w`.
    fn quarters(z: f64, c: f64, m: f64, w: f64) -> NurbsCurve<3> {
        let points = [
            [-c, -c],
            [0.0, -m],
            [c, -c],
            [m, 0.0],
            [c, c],
            [0.0, m],
            [-c, c],
            [-m, 0.0],
            [-c, -c],
        ];
        let knots = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        NurbsCurve::new(
            KnotVector::new(2, knots).unwrap(),
            points.iter().map(|&[x, y]| [x, y, z]).collect(),
            Some((0..9).map(|i| if i % 2 == 0 { 1.0 } else { w }).collect()),
        )
        .unwrap()
    }

    /// The circle of radius `r`.
    fn circle(z: f64, r: f64) -> NurbsCurve<3> {
        quarters(z, r * FRAC_1_SQRT_2, r / FRAC_1_SQRT_2, FRAC_1_SQRT_2)
    }

    /// The 20 x 20 square of arcs sagging in by `sag`: each spans twice `2 atan(sag / 10)`.
    fn concave(z: f64, sag: f64) -> NurbsCurve<3> {
        let (s, c) = fmath::sin_cos(2.0 * fmath::atan2(sag, 10.0));
        quarters(z, 10.0, 10.0 - 10.0 * s / c, c)
    }

    fn ask(degrees: f64, strength: f64) -> Leave {
        Leave {
            angle: degrees.to_radians(),
            strength,
        }
    }

    /// The free skin through `sections` at `v` and the skin turned by `leaves`.
    fn both(sections: &[NurbsCurve<3>], v: &[f64], leaves: [Leave; 2]) -> [Skinned<3>; 2] {
        let wires = CompatibleCurves::from_curves(sections).unwrap();
        let open = Skin::Open {
            start: Edge::Point,
            end: Edge::Point,
        };
        let free = skin(&wires, v, (v.len() - 1).min(DEGREE), &open).unwrap();
        let turned = left(&wires, v, &free, leaves, LeaveReach::AsTurned, &Stop::new()).unwrap();
        [free, turned]
    }

    fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> Vec3 {
        Vec3::from_array(s.point([u, v], [Approach::Above; 2]).unwrap())
    }

    /// The farthest two skins stand apart on a grid that meets every corner and section.
    fn apart(a: &NurbsSurface<3>, b: &NurbsSurface<3>) -> f64 {
        let mut most = 0.0_f64;
        for i in 0..=80 {
            for j in 0..=80 {
                let (u, v) = (f64::from(i) / 80.0, f64::from(j) / 80.0);
                most = most.max((at(a, u, v) - at(b, u, v)).length());
            }
        }
        most
    }

    /// The concave square's loft to a circle, at either end and with a circle between: it
    /// stands no farther from the free loft than a third of its longest way across, leaves its
    /// ends with the turned skin's own derivatives and keeps the section between.
    #[test]
    fn a_near_cusp_loft_stays_near_the_free_one() {
        let ends = [ask(15.0, 1.0), ask(30.0, 1.0)];
        // the corner's way to the circle: 10 - 5 / √2 in x and in y, 20 up
        let way = |r: f64| (2.0 * (10.0 - r * FRAC_1_SQRT_2).powi(2) + 400.0).sqrt();
        for sag in [3.5, 4.0, 4.1] {
            let mut lofts = vec![
                (
                    vec![concave(0.0, sag), circle(20.0, 5.0)],
                    vec![0.0, 1.0],
                    ends,
                ),
                (
                    vec![circle(0.0, 5.0), concave(20.0, sag)],
                    vec![0.0, 1.0],
                    [ends[1], ends[0]],
                ),
            ];
            // (at sag 4.1 the turned skin through three sections half way apart is itself not
            // proved regular)
            if sag < 4.1 {
                lofts.push((
                    vec![concave(0.0, sag), circle(10.0, 8.0), circle(20.0, 5.0)],
                    vec![0.0, 0.5, 1.0],
                    ends,
                ));
            }
            for (sections, v, leaves) in lofts {
                let what = format!("sag {sag}, {} sections", sections.len());
                let [free, turned] = both(&sections, &v, leaves);
                let far = way(5.0) / 3.0;
                assert!((allowance(&free.surface, leaves).unwrap() - far).abs() < 1e-12 * far);
                let asked = apart(&turned.surface, &free.surface);
                let near = near_free(turned.clone(), &free, leaves).unwrap();
                let now = apart(&near.surface, &free.surface);
                assert!(now <= far, "{what}: {now} past {far}");
                assert!(now < asked, "{what}: {now} no nearer than {asked}");
                for end in [End::Start, End::End] {
                    let v = if end == End::Start { 0.0 } else { 1.0 };
                    let side = if end == End::Start {
                        Approach::Above
                    } else {
                        Approach::Below
                    };
                    for i in 0..=64 {
                        let u = f64::from(i) / 64.0;
                        let d = |s: &NurbsSurface<3>| {
                            let j = s.jet::<1>([u, v], [Approach::Above, side]).unwrap();
                            Vec3::from_array(j.get(0, 1).unwrap())
                        };
                        let (n, t) = (d(&near.surface), d(&turned.surface));
                        assert!((n - t).length() < 1e-10 * t.length(), "{what}: {n:?} {t:?}");
                    }
                }
                for (section, v) in sections.iter().zip(&v) {
                    for i in 0..=64 {
                        let u = f64::from(i) / 64.0;
                        let p = Vec3::from_array(section.point(u, Approach::Above).unwrap());
                        assert!((at(&near.surface, u, *v) - p).length() < 1e-12);
                    }
                }
            }
        }
    }

    /// `K` against the corner's own: along the corner's seam both skins are polynomial and
    /// `P − F` is `g` times the leaving derivatives' difference there, `M` long at the start
    /// and shorter at the end, so `|E − F| <= D` asks `K = M / D − 4`. `M` is the mitre's
    /// `r / sin(θ/2)` out along the corner's middle line from the free way in, `r` what each
    /// side's wall leans out.
    #[test]
    fn the_blend_is_the_corners() {
        let ends = [ask(15.0, 1.0), ask(30.0, 1.0)];
        for sag in [3.5, 4.0, 4.1] {
            let [free, turned] = both(&[concave(0.0, sag), circle(20.0, 5.0)], &[0.0, 1.0], ends);
            let far = allowance(&free.surface, ends).unwrap();
            let k = blend(&turned.surface, &free.surface, far).unwrap();
            let half = core::f64::consts::FRAC_PI_4 - 2.0 * fmath::atan2(sag, 10.0);
            let sharp = fmath::sin_cos(half).0;
            let (sin, cos) = fmath::sin_cos(ends[0].angle);
            let inward = (10.0 - 5.0 * FRAC_1_SQRT_2) * core::f64::consts::SQRT_2;
            let r = -inward * sharp * cos + 20.0 * sin;
            let up = 20.0 * cos + inward * sharp * sin;
            let m = (r / sharp + inward).hypot(up - 20.0);
            let want = m / far - 4.0;
            assert!((k - want).abs() < 1e-9 * want, "sag {sag}: {k} for {want}");
        }
    }

    /// A loft that is near enough as turned is the turned one, bit for bit: a square's
    /// corners at 30 degrees, and a strength alone however large.
    #[test]
    fn a_loft_near_the_free_one_is_the_turned_one() {
        let c = FRAC_1_SQRT_2;
        // the 100 x 100 square, its sides' middle control points on them
        let square = quarters(0.0, 50.0, 50.0, c);
        let cases = [
            [ask(30.0, 1.0), ask(0.0, 1.0)],
            [ask(-30.0, 1.0), ask(45.0, 1.0)],
            [ask(0.0, 2.9), ask(0.0, 0.05)],
            [ask(0.0, 0.05), ask(0.0, 0.05)],
        ];
        for leaves in cases {
            let sections = [square.clone(), circle(80.0, 30.0)];
            let [free, turned] = both(&sections, &[0.0, 1.0], leaves);
            let near = near_free(turned.clone(), &free, leaves).unwrap();
            assert_eq!(near.surface, turned.surface, "{leaves:?}");
            assert_eq!(near.through.to_bits(), turned.through.to_bits());
        }
    }

    /// Where no end asks for a leave there is nothing to draw back.
    #[test]
    fn a_free_loft_is_drawn_nowhere() {
        let ends = [Leave::default(); 2];
        let [free, turned] = both(&[concave(0.0, 4.1), circle(20.0, 5.0)], &[0.0, 1.0], ends);
        let far = allowance(&free.surface, ends).unwrap();
        assert_eq!(blend(&turned.surface, &free.surface, far), Some(0.0));
    }
}
