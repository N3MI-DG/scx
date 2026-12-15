// Written for solidcorex. Apache-2.0.
//! An edge's section ended on a known vertex it passes near, where the vertex is a junction
//! of branches of two surfaces fitted within an allowance (row `PF2256`, the pin's
//! `end_on_previous_tangent`, #27200, in `surface_intersector/p4.rs`).
//!
//! Where two surfaces are tangent at a point and their separation `g` has a saddle there,
//! the true section is an X through the point. Moved by up to `eps` off their true places
//! (a fitted offset net's allowance), the surfaces' section is a hyperbola that passes the
//! point at a distance up to a reach set by `eps` and the saddle's curvature. The pin's trace
//! runs onto the junction and ends its last span on the foot there; scx's field path traces
//! the hyperbola faithfully, and the edge's curve misses its vertex by that distance
//! (shell/26766: 8.7e-3 from the vertex).
//!
//! The reach: in the tangent plane of the first surface at the vertex, with `n` its normal,
//! `g(x) = n . (S_B(x) - S_A(x))` is `sin(theta) |x|` (the normals' angle) at most in its
//! linear part and `x^T H x / 2` in its quadratic part, `H = II_A - II_B` (the second forms
//! about `n`). With `H` indefinite, eigenvalues `lp > 0 > lm`, `lambda = min(lp, -lm)`,
//! and the true surfaces within `eps` of the given ones, the given `g` at radius `r` is
//! positive along `H`'s positive eigenvector and negative along its negative one as soon as
//! `lambda r^2 / 2 > eps + sin(theta) r`, so the given section passes within
//! `r = (sin(theta) + sqrt(sin(theta)^2 + 2 lambda eps)) / lambda` of the vertex.
//!
//! The second-order model is read from the surfaces' exact second derivatives at the
//! vertex's feet; the third-order remainder of `g` over the disc of that radius is not
//! bounded yet ([`Owed::SaddleReach`]): the vertex missed is recorded Sampled, its accuracy the
//! measured miss. Retire after AR-1, which proves on the exact offsets where they meet.

use scx_brep::FaceId;
use scx_curve::Curve;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::Work;
use crate::error::LocalError;

/// Within how far of `at` the section of the new surfaces of `faces` must pass when `at` is
/// a saddle junction of them that their allowances may have parted ([`self`] module docs):
/// `None` where `at` is not within each face's allowance of its surface, the surfaces are not
/// tangent enough there for a saddle to hold the section, or their separation has no saddle.
///
/// A face's allowance is its new surface's certified fit accuracy where it is a fitted net
/// (`Work::fits`, the offset's bound of the net from the exact offset), else the point
/// tolerance; never less than the point tolerance.
pub(super) fn reach(
    w: &mut Work<'_, '_>,
    faces: [FaceId; 2],
    at: Point3,
) -> Result<Option<f64>, LocalError> {
    let mut feet = Vec::with_capacity(2);
    let mut eps = 0.0;
    for f in faces {
        let s = w.surface_of(f)?.clone();
        let allowance = w.fits.get(&f).map_or(w.tol, |a| a.length().mm().max(w.tol));
        let (uv, d) = w.foot(&s, at)?;
        if d > allowance {
            return Ok(None);
        }
        eps += allowance;
        feet.push((s, uv));
    }
    let [(sa, ua), (sb, ub)] = &feet[..] else {
        return Ok(None);
    };
    Ok(saddle_reach((sa, *ua), (sb, *ub), eps))
}

/// The reach of the section of `sa` and `sb` about the point at `ua` on `sa` and `ub` on `sb`
/// when each may be off its true place by a total of `eps` ([`self`] module docs): `None`
/// where a normal or a curvature is not read there or the separation has no saddle.
fn saddle_reach(
    (sa, ua): (&Surface, Point2),
    (sb, ub): (&Surface, Point2),
    eps: f64,
) -> Option<f64> {
    let side = [Approach::Above; 2];
    let (na, nb) = (sa.normal(ua, side)?, sb.normal(ub, side)?);
    let (na, nb) = (na.as_vec(), nb.as_vec());
    let sign = if na.dot(nb) < 0.0 { -1.0 } else { 1.0 };
    let sin = na.cross(nb).length();
    let [_, e1, e2] = na.make_unit_ortho_vectors(None).ok()?;
    let (e1, e2) = (e1.as_vec(), e2.as_vec());
    let diag = (e1 + e2) * core::f64::consts::FRAC_1_SQRT_2;
    // The second forms' difference along a tangent direction, about `na`.
    let bend = |d| -> Option<f64> {
        let a = sa.normal_curvature(ua, side, d)?.along;
        let b = sb.normal_curvature(ub, side, d)?.along * sign;
        Some(a - b)
    };
    let (a, c, m) = (bend(e1)?, bend(e2)?, bend(diag)?);
    let b = m - 0.5 * (a + c);
    let (mean, gap) = (0.5 * (a + c), (0.25 * (a - c) * (a - c) + b * b).sqrt());
    let (lp, lm) = (mean + gap, mean - gap);
    if !(lp > 0.0 && lm < 0.0) {
        return None;
    }
    let lambda = lp.min(-lm);
    let r = (sin + (sin * sin + 2.0 * lambda * eps).sqrt()) / lambda;
    r.is_finite().then_some(r)
}

/// Where an edge ended on a saddle junction `at` by [`reach`] leaves its section's knee about
/// it, with that point's distance from `at` (row PF4296, the pin's `end_on_previous_tangent`
/// and `last_before_junction`, #26766).
///
/// The section the fitted surfaces give passes the junction on a hyperbola about it: its tip,
/// the foot of `at` on `curve` at `tip`, is the miss `m` from `at` and turns there at the
/// hyperbola's tip radius, far below `m` (shell/26766: `1.7e-4` against `1.3e-3`). Near the
/// tip the surfaces are nearly tangent, and a certified trace there holds its distance to the
/// crossing but not its turning: its radius readings scatter from `1e-5` to `25` within `1e-4`
/// of the tip, and the curve's radius test refuses it. The pin's trace takes no such points:
/// it passes over the points that estimate the junction and ends its last span on it along
/// the tangent of the last point before them. Here the edge ends instead where the section,
/// read back from the tip towards its other end at `from`, is first `sqrt 2 m` from the
/// junction: on a hyperbola of tip distance `m`, the point whose distance is `cosh u = sqrt 2`
/// times the tip's, past the knee by its own size, where the branch runs on as its asymptote.
/// The vertex then misses the edge by that distance. Read at distances along the curve from
/// the tip growing from `m / 64` by `2^(1/4)` up to `4 m`; `None` where no such point lies
/// before `from` or within that (the tip then stays).
pub(super) fn past_knee(curve: &Curve, tip: f64, from: f64, at: Point3) -> Option<(Point3, f64)> {
    let miss = curve.point(tip).distance(at);
    let speed = curve.jet::<1>(tip, Approach::Above).d[0].length();
    if !(miss > 0.0 && speed > 0.0 && (from - tip).abs() > 0.0) {
        return None;
    }
    let toward = (from - tip).signum();
    let past = core::f64::consts::SQRT_2 * miss;
    let grow = core::f64::consts::SQRT_2.sqrt();
    let mut step = miss / 64.0;
    while step <= 4.0 * miss {
        let t = tip + toward * step / speed;
        if (t - tip).abs() >= (from - tip).abs() {
            return None;
        }
        let p = curve.point(t);
        let d = p.distance(at);
        if d >= past {
            return Some((p, d));
        }
        step *= grow;
    }
    None
}

/// The record of the vertex an edge ended on by [`reach`] misses, with the measured miss.
pub(super) fn record(miss: Accuracy) -> scx_num::cert::Recorded {
    scx_num::cert::Recorded {
        acc: miss,
        basis: scx_num::cert::Basis::Sampled {
            owed: scx_num::cert::Owed::SaddleReach,
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_surface::Cylinder;

    /// Two cylinders crossed at right angles and tangent at the origin, both on the same side
    /// of their shared tangent plane: radius 1 about the y axis and radius 2 about the x axis,
    /// their separation `x^2 / 2 - y^2 / 4` to second order, a saddle with eigenvalues `1` and
    /// `-1/2`. Moved apart by up to `eps`, their section passes within `sqrt(2 eps / (1/2))`
    /// of the origin (`2 sqrt(eps)`).
    #[test]
    fn crossed_tangent_cylinders_part_by_the_saddle_reach() {
        let a = Surface::Cylinder(
            Cylinder::new(
                Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Y, Vec3::X).unwrap(),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let b = Surface::Cylinder(
            Cylinder::new(
                Frame::new(Point3::new(0.0, 0.0, 2.0), Vec3::X, Vec3::Y).unwrap(),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let o = Point3::new(0.0, 0.0, 0.0);
        let foot = |s: &Surface| {
            let mut budget = scx_num::budget::Budget::unlimited();
            s.invert(o, None, None, &mut budget, &scx_num::budget::Stop::new())
                .unwrap()
                .foot()
                .at
        };
        let (ua, ub) = (foot(&a), foot(&b));
        for eps in [1e-5, 1e-3] {
            let r = saddle_reach((&a, ua), (&b, ub), eps).unwrap();
            assert!((r - 2.0 * eps.sqrt()).abs() <= 1e-9 * r, "eps {eps}: {r}");
        }
    }

    /// Two parallel cylinders tangent along a line have no saddle: their separation is
    /// semi-definite, and no reach is given.
    #[test]
    fn parallel_tangent_cylinders_have_no_saddle_reach() {
        let a = Surface::Cylinder(
            Cylinder::new(
                Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Y, Vec3::X).unwrap(),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let b = Surface::Cylinder(
            Cylinder::new(
                Frame::new(Point3::new(0.0, 0.0, 2.0), Vec3::Y, Vec3::X).unwrap(),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let o = Point3::new(0.0, 0.0, 0.0);
        let foot = |s: &Surface| {
            let mut budget = scx_num::budget::Budget::unlimited();
            s.invert(o, None, None, &mut budget, &scx_num::budget::Stop::new())
                .unwrap()
                .foot()
                .at
        };
        assert_eq!(saddle_reach((&a, foot(&a)), (&b, foot(&b)), 1e-5), None);
    }

    /// Row PF4296: the fits a saddle's reach reads. A proved fit under every proofs; a net's
    /// deferred estimate (`OffsetFit`) and a meridian's (`FitWithin`) only under Defer and
    /// Sample, which accept their sites' deferred bounds as stated, never under Prove.
    #[test]
    fn a_deferred_fit_is_read_only_where_the_proofs_accept_it() {
        use crate::replace::Fit;
        use scx_num::cert::{Basis, Owed, Proofs};
        use scx_num::units::Accuracy;
        use std::collections::BTreeMap;
        let acc = |mm| Accuracy::new(Length::from_mm(mm)).unwrap();
        let fits = BTreeMap::from([
            (FaceId::from_raw(1), Fit::Proved(acc(1e-6))),
            (
                FaceId::from_raw(2),
                Fit::Deferred {
                    acc: acc(2e-6),
                    basis: Basis::Deferred {
                        owed: Owed::OffsetFit,
                    },
                },
            ),
            (
                FaceId::from_raw(3),
                Fit::Deferred {
                    acc: acc(3e-6),
                    basis: Basis::Deferred {
                        owed: Owed::FitWithin,
                    },
                },
            ),
        ]);
        let read = Fit::read(fits.clone(), Proofs::Prove);
        assert_eq!(read, BTreeMap::from([(FaceId::from_raw(1), acc(1e-6))]));
        for proofs in [Proofs::Defer, Proofs::Sample] {
            let read = Fit::read(fits.clone(), proofs);
            assert_eq!(read.len(), 3, "{proofs:?}");
            assert_eq!(read[&FaceId::from_raw(2)], acc(2e-6));
            assert_eq!(read[&FaceId::from_raw(3)], acc(3e-6));
        }
    }

    /// A branch passing its junction at the miss `m` ends where it is first `sqrt 2 m` from
    /// it, read back from the tip towards its other end: on a straight branch, `m` along it.
    /// No such end lies before an other end nearer than that, nor on a branch through the
    /// junction itself.
    #[test]
    fn a_saddle_end_is_taken_past_the_knee_towards_the_other_end() {
        use scx_curve::Line;
        let m = 1e-3;
        let at = Point3::new(0.0, 0.0, 0.0);
        let line = Curve::Line(Line::new(Point3::new(0.0, m, 0.0), Vec3::X).unwrap());
        let (end, d) = past_knee(&line, 0.0, -5.0, at).unwrap();
        assert!(end.x < 0.0, "towards the other end: {end:?}");
        // one step of 2^(1/4) past `m` along: at most `sqrt(1 + sqrt 2) m`
        assert!(d >= core::f64::consts::SQRT_2 * m && d <= 1.56 * m, "{d}");
        assert!((end.distance(at) - d).abs() < 1e-15);
        assert_eq!(past_knee(&line, 0.0, -0.5 * m, at), None);
        let through = Curve::Line(Line::new(at, Vec3::X).unwrap());
        assert_eq!(past_knee(&through, 0.0, -5.0, at), None);
    }
}
