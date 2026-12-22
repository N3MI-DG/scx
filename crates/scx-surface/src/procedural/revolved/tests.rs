// Written for solidcorex. Apache-2.0.
//! The revolved offset against closed forms: a sphere's meridian grown and shrunk (`r + d`,
//! square at the poles), an oblate spheroid's meridian against the exact normal offset of
//! the ellipse, a NURBS ball's net read as a revolution and offset to the ball of `r + d`;
//! and the typed refusals (a fold past the radius of curvature, a cone's apex, a generator
//! off its half-plane, a net that is not a revolution).

use core::f64::consts::FRAC_1_SQRT_2 as H;
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;
use crate::Surface;
use crate::procedural::{Definition, Procedural, Revolution};

/// Loose, so the debug build's fits stay short.
const AIM: f64 = 1e-4;

/// The half meridian of an ellipse of semi-axes `a` (radial, along x) and `c` (along z),
/// south pole to north pole: two rational quarters.
fn half_ellipse(a: f64, c: f64) -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, -c],
            [a, 0.0, -c],
            [a, 0.0, 0.0],
            [a, 0.0, c],
            [0.0, 0.0, c],
        ],
        Some(vec![1.0, H, 1.0, H, 1.0]),
    )
    .unwrap()
}

fn revolution(g: &NurbsCurve<3>) -> Surface {
    let r = Revolution::new(
        &Curve::Nurbs(Arc::new(g.clone())),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    Surface::Procedural(Arc::new(
        Procedural::new(Definition::Revolution(r)).unwrap(),
    ))
}

fn offset(s: &Surface, d: f64) -> Result<Option<RevolvedOffset>, RevolvedError> {
    let mut budget = Budget::new(50_000_000);
    offset_revolved(s, d, AIM, Proofs::Prove, &mut budget, &Stop::new())
}

fn samples() -> impl Iterator<Item = f64> {
    (0..=64).map(|k| f64::from(k) / 64.0)
}

/// The point at `v` of the meridian, and its exact offset by `d` along the ellipse's outward
/// normal.
fn ellipse_offset(g: &NurbsCurve<3>, a: f64, c: f64, v: f64, d: f64) -> Point3 {
    let p = Point3::from_array(g.point_over(v, Approach::Above));
    let grad = Vec3::new(p.x / (a * a), 0.0, p.z / (c * c));
    p + grad * (d / grad.length())
}

#[test]
fn sphere_grows_and_shrinks_to_concentric_spheres() {
    let g = half_ellipse(2.0, 2.0);
    let s = revolution(&g);
    for d in [1.0, -0.5, 1.5] {
        let off = offset(&s, d).unwrap().unwrap();
        assert!(off.bound <= AIM, "{}", off.bound);
        let tol = off.bound + 1e-12;
        for v in samples() {
            for u in [0.0, 0.3, 0.71] {
                let p = off.surface.point(Point2::new(u, v));
                let r = p.to_vec().length();
                assert!((r - (2.0 + d)).abs() <= tol, "d {d} at ({u}, {v}): {r}");
            }
        }
        // The poles are on the axis exactly, the meridian square to it there.
        for v in [0.0, 1.0] {
            let p = off.meridian.point_over(v, Approach::Above);
            assert_eq!((p[0], p[1]), (0.0, 0.0), "pole at {v}");
            assert!((p[2].abs() - (2.0 + d)).abs() <= tol);
        }
        assert!(matches!(off.surface, Surface::Procedural(_)));
    }
}

#[test]
fn oblate_spheroid_meridian_is_the_exact_offset() {
    let (a, c) = (6.0, 3.0);
    let g = half_ellipse(a, c);
    let s = revolution(&g);
    // The least radius of curvature is c^2/a = 1.5: grown by 1 and shrunk by 1 both hold.
    for d in [1.0, -1.0] {
        let off = offset(&s, d).unwrap().unwrap();
        let tol = off.bound + 1e-12;
        for v in samples() {
            let want = ellipse_offset(&g, a, c, v, d);
            let got = Point3::from_array(off.meridian.point_over(v, Approach::Above));
            assert!(
                (got - want).length() <= tol,
                "d {d} at {v}: {got:?} vs {want:?}"
            );
            // The surface at the seam is the meridian; elsewhere, its turn about the axis.
            let p = off.surface.point(Point2::new(0.37, v));
            let radial = (p.x * p.x + p.y * p.y).sqrt();
            assert!((radial - want.x).abs() <= tol && (p.z - want.z).abs() <= tol);
        }
    }
}

#[test]
fn fold_past_the_radius_of_curvature_is_refused() {
    let g = half_ellipse(6.0, 3.0);
    let s = revolution(&g);
    // Shrunk by 2 > 1.5 the meridian folds at the rim.
    let e = offset(&s, -2.0).unwrap_err();
    assert!(matches!(e, RevolvedError::Fold { .. }), "{e:?}");
    assert_eq!(e.kind(), ErrorKind::Refused);
    // A sphere shrunk past its centre folds everywhere: a collapse, its radius 2 at most.
    let e = offset(&revolution(&half_ellipse(2.0, 2.0)), -3.0).unwrap_err();
    let RevolvedError::Collapses { radius } = e else {
        panic!("{e:?}");
    };
    assert!((2.0 - 1e-9..3.0).contains(&radius), "{radius}");
    assert_eq!(e.kind(), ErrorKind::Refused);
}

/// The pin's WR-567 (`SurfOfRevolution` `OffsetCollapses`) against the closed form: a
/// sphere's meridian has radius of curvature `r` everywhere, so its offset by `d` collapses
/// everywhere exactly when `|d| + tol >= r` inward; an oblate spheroid's meridian (semi-axes
/// 6 and 3) has radii of curvature from `c^2 / a = 1.5` at the rim to `a^2 / c = 12` at the
/// poles, so it collapses everywhere only past 12, and a fold short of that is no collapse.
#[test]
fn an_offset_past_every_centre_of_curvature_collapses_everywhere() {
    let stop = Stop::new();
    let whole = |s: &Surface, d: f64, tol: f64| {
        let mut budget = Budget::new(1_000_000);
        collapses_everywhere(s, d, tol, &mut budget, &stop).unwrap()
    };
    let ball = revolution(&half_ellipse(2.0, 2.0));
    for d in [-2.5, -3.0, -40.0] {
        let r = whole(&ball, d, 1e-7).unwrap();
        assert!((2.0 - 1e-9..-d).contains(&r), "d {d}: {r}");
    }
    // At the radius itself the widening by the tolerance decides it: 1e-1 is proved, while
    // 1e-7 is within the enclosures' width and stays undecided, so no collapse is claimed.
    assert!(whole(&ball, -2.0, 1e-1).is_some());
    assert_eq!(whole(&ball, -2.0, 1e-7), None);
    for d in [-2.0 + 1e-6, -1.0, 0.0, 1.0, 3.0] {
        assert_eq!(whole(&ball, d, 1e-7), None, "d {d}");
    }
    let oblate = revolution(&half_ellipse(6.0, 3.0));
    for d in [-2.0, -11.0, 2.0] {
        assert_eq!(whole(&oblate, d, 1e-7), None, "d {d}");
    }
    let r = whole(&oblate, -12.5, 1e-7).unwrap();
    assert!((12.0 - 1e-9..12.5).contains(&r), "{r}");
    // A surface that is no revolution has no such collapse.
    let plane = Surface::Plane(crate::Plane::new(Frame::WORLD));
    assert_eq!(whole(&plane, -1.0, 1e-7), None);
}

/// A cone of half angle `α`, `tan α = 1/2`: apex `(0, 0, 2)` down to the rim `(1, 0, 0)`.
fn cone_generator() -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 2.0], [1.0, 0.0, 0.0]],
        None,
    )
    .unwrap()
}

/// Outward (its natural normal points up and out here, so `d < 0`) the apex's offset leaves
/// the axis: a ball's cap, refused by name.
#[test]
fn cone_apex_whose_offset_leaves_the_axis_is_refused() {
    let e = offset(&revolution(&cone_generator()), -0.5).unwrap_err();
    assert_eq!(e, RevolvedError::Apex { at: 0.0 });
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}

/// Inward the apex's offset meridian crosses the axis: cut there (the pin's WR-343 trim), the
/// pole is the offset cone's apex `d / sin α` below the old one along the axis, at the
/// generator's parameter `s = 2 d sin α` (closed form: the offset line is
/// `(s, 0, 2 - 2 s) + d (-2, 0, -1) / sqrt 5`), and every kept point is the exact offset.
#[test]
fn cone_apex_whose_offset_crosses_the_axis_is_cut_there() {
    let d = 0.5;
    let root5 = 5.0_f64.sqrt();
    let made = offset(&revolution(&cone_generator()), d).unwrap().unwrap();
    let cut = 2.0 * d / root5;
    let (lo, hi) = (made.meridian.domain().min(), made.meridian.domain().max());
    assert!((lo - cut).abs() < 1e-12, "{lo} vs {cut}");
    assert_eq!(hi, 1.0);
    let pole = Point3::from_array(made.meridian.point_over(lo, Approach::Above));
    let apex = Point3::new(0.0, 0.0, 2.0 - d * root5);
    assert!((pole - apex).length() < 1e-12, "{pole:?} vs {apex:?}");
    for k in 0..=32 {
        let s = cut + (1.0 - cut) * f64::from(k) / 32.0;
        let got = Point3::from_array(made.meridian.point_over(s, Approach::Above));
        let want = Point3::new(s - 2.0 * d / root5, 0.0, 2.0 - 2.0 * s - d / root5);
        assert!(
            (got - want).length() <= made.bound + 1e-12,
            "{s}: {got:?} vs {want:?}"
        );
    }
}

/// An apex offset so far inward that no point of the offset meridian is left on the
/// generator's side has no crossing to cut at: refused as crossing the axis.
#[test]
fn an_apex_offset_too_far_to_cross_once_is_refused() {
    // Inward by more than the rim's distance from the axis along the normal: no point of the
    // offset meridian is off the axis on the generator's side.
    let e = offset(&revolution(&cone_generator()), 3.0).unwrap_err();
    assert_eq!(e, RevolvedError::CrossesAxis { at: 0.0 });
}

/// The pin's `issue_28696_offset_from_axis_to_axis_cut_at_second_crossing` (#28697): the
/// quadratic Bezier `(0, 0, 0), (4, 0, 0), (0, 0, 8)` about `+z` leaves the axis square to it
/// (a smooth pole, a nose) and comes back to it at a sharp tip whose half angle `a` has
/// `sin a = 1/sqrt 5`. `c(t) = (8t(1 - t), 0, 8t^2)`, `c' = (8 - 16t, 0, 16t)`; offset by 1
/// towards the axis it starts on the axis at `(0, 0, 1)` and crosses it again where
/// `|c'| (1 - t) = 2` (`t` in `(1/2, 1)`), at `z = 8t^2 + (8 - 16t)/|c'| = 5.62746...`: cut
/// there, the stretch from the nose kept, every kept point the exact offset. Offset away from
/// the axis the tip's offset leaves it, a ball's cap that scx's revolution offset refuses by
/// name (the pin runs on to the tip moved along `(2, 0, 1)/sqrt 5`; the shell caps it).
#[test]
fn an_offset_from_the_axis_back_to_it_is_cut_at_its_second_crossing() {
    let g = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [0.0, 0.0, 8.0]],
        None,
    )
    .unwrap();
    let s = revolution(&g);
    let speed = |t: f64| scx_num::fmath::hypot(8.0 - 16.0 * t, 16.0 * t);
    let (mut lo, mut hi) = (0.5_f64, 1.0_f64);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if speed(mid) * (1.0 - mid) > 2.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t = 0.5 * (lo + hi);
    let crossing = 8.0 * t * t + (8.0 - 16.0 * t) / speed(t);
    assert!((crossing - 5.627_46).abs() < 1e-5, "{crossing}");
    // The natural normal `t x c'` points away from the axis here: inward is `d < 0`.
    let made = offset(&s, -1.0).unwrap().unwrap();
    let m = &made.meridian;
    let (a, b) = (m.domain().min(), m.domain().max());
    assert_eq!(a, 0.0);
    assert!((b - t).abs() < 1e-9, "{b} vs {t}");
    let ends = [a, b].map(|v| Point3::from_array(m.point_over(v, Approach::Above)));
    assert!(
        ends[0].distance(Point3::new(0.0, 0.0, 1.0)) <= 1e-6,
        "{ends:?}"
    );
    assert!(
        ends[1].distance(Point3::new(0.0, 0.0, crossing)) <= 1e-6,
        "{ends:?}"
    );
    for k in 0..=32 {
        let v = b * f64::from(k) / 32.0;
        let c = Vec3::new(8.0 * v * (1.0 - v), 0.0, 8.0 * v * v);
        let n = Vec3::new(-16.0 * v, 0.0, 8.0 - 16.0 * v) * (1.0 / speed(v));
        let want = Point3::ORIGIN + c + n;
        let got = Point3::from_array(m.point_over(v, Approach::Above));
        assert!(
            got.distance(want) <= made.bound + 1e-12,
            "{v}: {got:?} vs {want:?}"
        );
    }
    let e = offset(&s, 1.0).unwrap_err();
    assert_eq!(e, RevolvedError::Apex { at: 1.0 });
}

/// A generator from an apex to an apex, the quadratic Bezier `(0, 0, 0), (4, 0, 4), (0, 0, 8)`
/// about `+z` (`c(t) = (8t(1 - t), 0, 8t)`, both ends at 45 degrees to the axis): offset by 1
/// towards the axis it crosses it short of each apex, where `8t(1 - t) |c'| = 8`, at `t0` and
/// `1 - t0`; it is cut at both (the pin's `create_offset_surface` past #28697 cuts at both
/// crossings and keeps the stretch between, on the generatrix's side), each end on the axis.
#[test]
fn an_offset_from_apex_to_apex_is_cut_short_of_both() {
    let g = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [4.0, 0.0, 4.0], [0.0, 0.0, 8.0]],
        None,
    )
    .unwrap();
    let speed = |t: f64| scx_num::fmath::hypot(8.0 - 16.0 * t, 8.0);
    let (mut lo, mut hi) = (0.0_f64, 0.5_f64);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if 8.0 * mid * (1.0 - mid) * speed(mid) < 8.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t0 = 0.5 * (lo + hi);
    let made = offset(&revolution(&g), -1.0).unwrap().unwrap();
    let m = &made.meridian;
    let (a, b) = (m.domain().min(), m.domain().max());
    assert!(
        (a - t0).abs() < 1e-9 && (b - (1.0 - t0)).abs() < 1e-9,
        "{a} {b} vs {t0}"
    );
    for v in [a, b] {
        let p = Point3::from_array(m.point_over(v, Approach::Above));
        assert!(scx_num::fmath::hypot(p.x, p.y) <= 1e-9, "{v}: {p:?}");
    }
}

/// SolidCraft's barrel (sc-calls `shell-3da9c6cda540`, row PF4466): the meridian arc of radius
/// 24 about `(-10, 13.4)` from `z = 0` to `z = 26.8`, one rational quadratic (`cos a` the middle
/// weight, `sin a = 13.4 / 24`). Moved in by 12 it is the arc of radius 12 about the same
/// centre, whose ends lie past the axis (`-10 + 12 cos a < 0`): cut where it crosses the axis,
/// `z = 13.4 -+ sqrt(44)`, both ends poles (the pin's `generatrix_side_between_crossings`),
/// every kept point the exact offset. Moved in by 11 its ends stay off the axis: nothing cut.
#[test]
fn a_barrel_moved_in_past_the_axis_is_cut_at_both_crossings() {
    let (c, z0) = (-10.0, 13.4);
    let sin = 13.4 / 24.0;
    let cos = (1.0 - sin * sin).sqrt();
    let end = c + 24.0 * cos;
    let g = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [end, 0.0, 0.0],
            [c + 24.0 / cos, 0.0, z0],
            [end, 0.0, 2.0 * z0],
        ],
        Some(vec![1.0, cos, 1.0]),
    )
    .unwrap();
    let s = revolution(&g);
    let made = offset(&s, -12.0).unwrap().unwrap();
    let m = &made.meridian;
    let (a, b) = (m.domain().min(), m.domain().max());
    assert!(a > 0.0 && b < 1.0, "{a} {b}");
    let half = 44.0_f64.sqrt();
    for (v, z) in [(a, z0 - half), (b, z0 + half)] {
        let p = Point3::from_array(m.point_over(v, Approach::Above));
        assert!(scx_num::fmath::hypot(p.x, p.y) <= 1e-9, "{v}: {p:?}");
        assert!((p.z - z).abs() <= 1e-6, "{v}: {p:?} vs {z}");
    }
    for k in 0..=32 {
        let v = a + (b - a) * f64::from(k) / 32.0;
        let p = Point3::from_array(m.point_over(v, Approach::Above));
        let r = scx_num::fmath::hypot(p.x - c, p.z - z0);
        assert!((r - 12.0).abs() <= made.bound + 1e-9, "{v}: {p:?}");
        assert!(p.x >= -1e-9, "{v}: {p:?}");
    }
    let kept = offset(&s, -11.0).unwrap().unwrap();
    assert_eq!(kept.meridian.domain(), Extent1d::new(0.0, 1.0).unwrap());
}

#[test]
fn generator_off_its_half_plane_is_refused() {
    let g = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[1.0, 0.0, 0.0], [2.0, 1.0, 1.0], [1.0, 0.0, 2.0]],
        None,
    )
    .unwrap();
    let e = offset(&revolution(&g), 0.1).unwrap_err();
    assert_eq!(e, RevolvedError::OffPlane);
}

/// The ball of radius `r` as a 9 x 5 rational biquadratic net (Piegl and Tiller §8.5): rows
/// the circle about z, columns the half meridian.
fn nurbs_ball(r: f64, skew: f64) -> NurbsSurface<3> {
    let circle = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, H),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, H),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, H),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, H),
        (1.0, 0.0, 1.0),
    ];
    let meridian = [
        (0.0, -r, 1.0),
        (r, -r, H),
        (r, 0.0, 1.0),
        (r, r, H),
        (0.0, r, 1.0),
    ];
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for &(cx, cy, cw) in &circle {
        for &(mx, mz, mw) in &meridian {
            pts.push([cx * mx, cy * mx + skew * mz * cx, mz]);
            ws.push(cw * mw);
        }
    }
    NurbsSurface::new(
        KnotVector::new(
            2,
            vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(9, 5, pts).unwrap(),
        Some(Net::new(9, 5, ws).unwrap()),
    )
    .unwrap()
}

#[test]
fn nurbs_ball_offsets_to_the_ball_of_r_plus_d() {
    let ball = Surface::Nurbs(Arc::new(nurbs_ball(5.0, 0.0)));
    for d in [2.0, -1.0] {
        let off = offset(&ball, d).unwrap().unwrap();
        assert!(matches!(off.surface, Surface::Nurbs(_)));
        let tol = off.bound + 1e-12;
        for v in samples() {
            for u in [0.0, 0.1, 0.4, 0.66, 0.9] {
                let p = off.surface.point(Point2::new(u, v));
                let r = p.to_vec().length();
                assert!((r - (5.0 + d)).abs() <= tol, "d {d} at ({u}, {v}): {r}");
            }
        }
    }
}

/// A net closed about its axis offsets to a net closed about it, its period proved again
/// (PF1404: the seam of a spline wall's offset, a counterbore in the ladder part's shell,
/// had no rule on a net that did not repeat); a net with no period gives one with none.
#[test]
fn a_closed_ball_offsets_to_a_closed_ball() {
    use scx_nurbs_surface::ParamAxis;
    let open = nurbs_ball(5.0, 0.0);
    let closed = open.clone().with_period(ParamAxis::U).unwrap();
    for d in [2.0, -1.0] {
        let Surface::Nurbs(n) = offset(&Surface::Nurbs(Arc::new(closed.clone())), d)
            .unwrap()
            .unwrap()
            .surface
        else {
            panic!("a net")
        };
        assert_eq!(n.period(ParamAxis::U), Some(1.0), "d {d}");
        assert_eq!(n.period(ParamAxis::V), None, "d {d}");
        let Surface::Nurbs(n) = offset(&Surface::Nurbs(Arc::new(open.clone())), d)
            .unwrap()
            .unwrap()
            .surface
        else {
            panic!("a net")
        };
        assert_eq!(n.period(ParamAxis::U), None, "d {d}");
    }
}

#[test]
fn a_net_that_is_not_a_revolution_is_not_read_as_one() {
    // The columns sheared off the axis: not a revolution's net.
    let sheared = Surface::Nurbs(Arc::new(nurbs_ball(5.0, 0.01)));
    assert!(offset(&sheared, 1.0).unwrap().is_none());
}

/// [`Surface::offset`] of a procedural revolution is the revolution of its offset meridian,
/// by kind (io5 slice 2): the same surface [`offset_revolved`] makes, on the same uv, for any
/// `over`; its refusal is [`OffsetError::Revolved`](crate::OffsetError::Revolved) carrying
/// the revolution's own cause.
#[test]
fn surface_offset_of_a_revolution_is_its_offset_meridian_revolution() {
    use crate::OffsetError;
    use scx_num::extent2d::Extent2d;
    use scx_num::units::Length;
    let g = half_ellipse(6.0, 3.0);
    let s = revolution(&g);
    assert!(s.offsets_as_revolution());
    let over = Extent2d::from_bounds(0.0, 0.2, 1.0, 0.3).unwrap();
    let mut budget = Budget::new(50_000_000);
    let (made, map) = s
        .offset(Length::from_mm(1.0), over, AIM, &mut budget, &Stop::new())
        .unwrap();
    assert_eq!(map, crate::UvMap::IDENTITY);
    let Surface::Procedural(p) = &made else {
        panic!("{made:?}");
    };
    assert!(matches!(p.definition(), Definition::Revolution(_)));
    let direct = offset(&s, 1.0).unwrap().unwrap().surface;
    for v in samples() {
        for u in [0.0, 1.0, 4.0] {
            let uv = Point2::new(u, v);
            assert!(
                (made.point(uv) - direct.point(uv)).length() == 0.0,
                "{u} {v}"
            );
        }
    }
    // Past the rim's radius of curvature 1.5: the fold, typed.
    let e = s
        .offset(Length::from_mm(-2.0), over, AIM, &mut budget, &Stop::new())
        .unwrap_err();
    assert!(
        matches!(e, OffsetError::Revolved(RevolvedError::Fold { .. })),
        "{e:?}"
    );
    assert_eq!(e.kind(), ErrorKind::Refused);
    assert_eq!(e.name(), "offset_revolved");
}

/// The swapped ball (its turn along `v`, the pin's `swap_uv`) is read as a revolution too:
/// its natural normal points in, so `d` shrinks it, and every point keeps its direction from
/// the centre (the same `uv`).
#[test]
fn a_net_turning_along_v_offsets_as_a_revolution() {
    let source = nurbs_ball(5.0, 0.0).swapped();
    let ball = Surface::Nurbs(Arc::new(source.clone()));
    for d in [2.0, -1.0] {
        let off = offset(&ball, d).unwrap().unwrap();
        assert!(matches!(off.surface, Surface::Nurbs(_)));
        let tol = off.bound + 1e-12;
        for u in samples() {
            for v in [0.0, 0.1, 0.4, 0.66, 0.9] {
                let p = off.surface.point(Point2::new(u, v));
                let q = ball.point(Point2::new(u, v));
                let r = p.to_vec().length();
                assert!((r - (5.0 - d)).abs() <= tol, "d {d} at ({u}, {v}): {r}");
                let along = q.to_vec() * ((5.0 - d) / 5.0);
                assert!((p.to_vec() - along).length() <= tol, "d {d} at ({u}, {v})");
            }
        }
    }
}

/// Rig 4567's face 3 (a revolved fit-point spline's first span: the turn along `v`, the
/// generator's first three control points on one line of slope `tan b = 0.28969... / 5.0046...`
/// from the apex on the axis): offset 2 towards the inside its meridian crosses the axis and is
/// cut there, the pole at `2 / cos b` above the old apex (the case's truth: the cavity leaves
/// the axis at y = 2.00335); offset the other way the apex's offset leaves the axis and is
/// refused by name.
#[test]
fn the_vase_floor_offset_inside_is_cut_where_it_crosses_the_axis() {
    let homogeneous: [[[f64; 4]; 9]; 4] = [
        [
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, H],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, H],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, H],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, H],
            [0.0, 0.0, 0.0, 1.0],
        ],
        [
            [5.004605174786146, 0.2896979538416303, 0.0, 1.0],
            [
                3.5387902562525713,
                0.20484738765728422,
                3.5387902562525713,
                H,
            ],
            [
                3.064436854149067e-16,
                0.2896979538416303,
                5.004605174786146,
                1.0,
            ],
            [
                -3.5387902562525713,
                0.20484738765728422,
                3.5387902562525713,
                H,
            ],
            [
                -5.004605174786146,
                0.2896979538416303,
                6.128873708298134e-16,
                1.0,
            ],
            [
                -3.5387902562525717,
                0.20484738765728422,
                -3.5387902562525704,
                H,
            ],
            [
                -9.1933105624472e-16,
                0.2896979538416303,
                -5.004605174786146,
                1.0,
            ],
            [
                3.5387902562525704,
                0.20484738765728422,
                -3.5387902562525717,
                H,
            ],
            [5.004605174786146, 0.2896979538416303, 0.0, 1.0],
        ],
        [
            [10.009210349572294, 0.5793959076832609, 0.0, 1.0],
            [7.077580512505143, 0.40969477531456866, 7.077580512505143, H],
            [
                6.128873708298135e-16,
                0.5793959076832609,
                10.009210349572294,
                1.0,
            ],
            [
                -7.0775805125051425,
                0.40969477531456866,
                7.077580512505145,
                H,
            ],
            [
                -10.009210349572294,
                0.5793959076832609,
                1.225774741659627e-15,
                1.0,
            ],
            [
                -7.077580512505145,
                0.40969477531456866,
                -7.0775805125051425,
                H,
            ],
            [
                -1.8386621124894405e-15,
                0.5793959076832609,
                -10.009210349572294,
                1.0,
            ],
            [
                7.0775805125051425,
                0.40969477531456866,
                -7.077580512505145,
                H,
            ],
            [10.009210349572294, 0.5793959076832609, 0.0, 1.0],
        ],
        [
            [14.0, 3.0, 0.0, 1.0],
            [9.899494936611665, 2.121320343559643, 9.899494936611665, H],
            [8.572527594031472e-16, 3.0, 14.0, 1.0],
            [-9.899494936611665, 2.121320343559643, 9.899494936611665, H],
            [-14.0, 3.0, 1.7145055188062944e-15, 1.0],
            [-9.899494936611667, 2.121320343559643, -9.899494936611665, H],
            [-2.5717582782094417e-15, 3.0, -14.0, 1.0],
            [9.899494936611664, 2.121320343559643, -9.899494936611669, H],
            [14.0, 3.0, 0.0, 1.0],
        ],
    ];
    let pts: Vec<[f64; 3]> = homogeneous
        .iter()
        .flatten()
        .map(|&[x, y, z, w]| [x / w, y / w, z / w])
        .collect();
    let ws: Vec<f64> = homogeneous.iter().flatten().map(|p| p[3]).collect();
    let net = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(
            2,
            vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap(),
        Net::new(4, 9, pts).unwrap(),
        Some(Net::new(4, 9, ws).unwrap()),
    )
    .unwrap();
    let floor = Surface::Nurbs(Arc::new(net));
    let tan_b = 0.289_697_953_841_630_3 / 5.004_605_174_786_146;
    let lift = 2.0 * (1.0 + tan_b * tan_b).sqrt();
    let (inside, outside) = (offset(&floor, 2.0), offset(&floor, -2.0));
    let (made, refused) = match (inside, outside) {
        (Ok(Some(m)), Err(e)) | (Err(e), Ok(Some(m))) => (m, e),
        other => panic!("one side cut, the other refused: {other:?}"),
    };
    assert_eq!(refused, RevolvedError::Apex { at: 0.0 });
    let lo = made.meridian.domain().min();
    assert!(lo > 0.0 && lo < 0.05, "cut at {lo}");
    let pole = made.surface.point(Point2::new(lo, 0.3));
    assert!(
        (pole - Point3::new(0.0, lift, 0.0)).length() <= made.bound + 1e-9,
        "{pole:?} vs y = {lift}"
    );
    // The pole is one point round the turn.
    for v in [0.0, 0.25, 0.6, 0.9] {
        let p = made.surface.point(Point2::new(lo, v));
        assert!((p - pole).length() <= 2.0 * made.bound + 1e-9, "{v}: {p:?}");
    }
}

/// [`net_revolution`] reads the ball's net (turning along `u`) and its swap (along `v`) as
/// the revolution about the z axis through the origin, its meridian the net's first column
/// (row PF2241); a sheared net is no revolution.
#[test]
fn a_ball_net_is_read_as_a_revolution_either_way_round() {
    use scx_nurbs_surface::ParamAxis;
    let ball = nurbs_ball(5.0, 0.0);
    for (net, turn) in [(ball.clone(), ParamAxis::U), (ball.swapped(), ParamAxis::V)] {
        let r = net_revolution(&net).unwrap();
        assert_eq!(r.turn, turn);
        assert!(r.axis.cross(Vec3::new(0.0, 0.0, 1.0)).length() <= 1e-12);
        assert!(r.centre.to_vec().cross(r.axis).length() <= 1e-12);
        assert!(r.gap > 0.0 && r.gap <= 1e-8);
        for v in samples() {
            let p = Point3::from_array(r.meridian.point(v, Approach::Above).unwrap());
            assert!((p.to_vec().length() - 5.0).abs() <= 1e-12, "{v}");
        }
    }
    assert!(net_revolution(&nurbs_ball(5.0, 0.01)).is_none());
}

fn offset_under(
    s: &Surface,
    d: f64,
    proofs: Proofs,
) -> Result<Option<RevolvedOffset>, RevolvedError> {
    let mut budget = Budget::new(50_000_000);
    offset_revolved(s, d, AIM, proofs, &mut budget, &Stop::new())
}

/// Row PF2826 (fast mode): under `Proofs::Defer` the oblate spheroid's offset meridian is
/// fitted by the sampled estimate, marked `Deferred` owing `FitWithin` (its knots may differ
/// from the certified fit's: twice what is seen can stand above a tight certificate); it
/// still stands within the asked bound of the exact offset (the estimate is not a bound, so
/// the check is against the closed form). Under Prove nothing is
/// deferred and the offset is the one `offset` makes.
#[test]
fn a_deferred_meridian_fit_is_marked_and_stays_on_the_exact_offset() {
    let (a, c) = (6.0, 3.0);
    let g = half_ellipse(a, c);
    let s = revolution(&g);
    for d in [1.0, -1.0] {
        let proved = offset_under(&s, d, Proofs::Prove).unwrap().unwrap();
        assert_eq!(proved.deferred, None);
        assert_eq!(Some(&proved), offset(&s, d).unwrap().as_ref());
        let fast = offset_under(&s, d, Proofs::Defer).unwrap().unwrap();
        assert_eq!(
            fast.deferred,
            Some(Basis::Deferred {
                owed: scx_num::cert::Owed::FitWithin
            })
        );
        assert!(fast.bound <= AIM / 10.0, "d {d}: estimate {}", fast.bound);
        for v in samples() {
            let want = ellipse_offset(&g, a, c, v, d);
            let got = Point3::from_array(fast.meridian.point_over(v, Approach::Above));
            assert!(
                (got - want).length() <= AIM,
                "d {d} at {v}: {got:?} vs {want:?}"
            );
        }
        // The poles stay on the axis, square to it: the ends are held as under Prove.
        for v in [0.0, 1.0] {
            let p = fast.meridian.point_over(v, Approach::Above);
            assert_eq!((p[0], p[1]), (0.0, 0.0), "pole at {v}");
        }
    }
}

/// Row PF2826: the regularity checks before the fit are decisions, proved in both modes, so a
/// fold and a collapse refuse alike under `Proofs::Defer`.
#[test]
fn deferring_the_meridian_fit_moves_no_refusal() {
    let s = revolution(&half_ellipse(6.0, 3.0));
    for proofs in [Proofs::Prove, Proofs::Defer] {
        let e = offset_under(&s, -2.0, proofs).unwrap_err();
        assert!(matches!(e, RevolvedError::Fold { .. }), "{proofs:?}: {e:?}");
        let e = offset_under(&revolution(&half_ellipse(2.0, 2.0)), -3.0, proofs).unwrap_err();
        assert!(
            matches!(e, RevolvedError::Collapses { .. }),
            "{proofs:?}: {e:?}"
        );
    }
}

/// Row PF4546: a circle's arcs turned about the axis offset to the torus itself
/// (`RevolvedOffset::torus`), its sense the offset's side: a ring torus's outer half moved
/// out and in is the ring torus of tube `2 + d` about the same circle of radius 10, every
/// point of the offset on it; a barrel's arc, whose circle's centre lies across the axis
/// (the tube reaching it, a spindle), keeps the revolution only.
#[test]
fn a_circle_generator_offsets_to_its_torus() {
    let ring = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [10.0, 0.0, -2.0],
            [12.0, 0.0, -2.0],
            [12.0, 0.0, 0.0],
            [12.0, 0.0, 2.0],
            [10.0, 0.0, 2.0],
        ],
        Some(vec![1.0, H, 1.0, H, 1.0]),
    )
    .unwrap();
    let s = revolution(&ring);
    for d in [0.5, -1.5] {
        let off = offset(&s, d).unwrap().unwrap();
        let t = off.torus.expect("a ring torus");
        assert_eq!((t.major().mm(), t.sense()), (10.0, Sense::Forward), "d {d}");
        assert!((t.minor().mm() - (2.0 + d)).abs() <= 1e-12, "d {d}");
        for u in samples() {
            for v in samples() {
                let p = off.surface.point(Point2::new(u, v));
                let rho = (p.x * p.x + p.y * p.y).sqrt();
                let gap = (scx_num::fmath::hypot(rho - 10.0, p.z) - (2.0 + d)).abs();
                assert!(gap <= off.bound + 1e-9, "d {d} at ({u}, {v}): {gap:e}");
            }
        }
    }
    let (c, z0) = (-10.0, 13.4);
    let sin = 13.4 / 24.0;
    let cos = (1.0 - sin * sin).sqrt();
    let end = c + 24.0 * cos;
    let barrel = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [end, 0.0, 0.0],
            [c + 24.0 / cos, 0.0, z0],
            [end, 0.0, 2.0 * z0],
        ],
        Some(vec![1.0, cos, 1.0]),
    )
    .unwrap();
    let off = offset(&revolution(&barrel), 3.0).unwrap().unwrap();
    assert_eq!(off.meridian.degree(), 2, "the concentric arc");
    assert_eq!(off.torus, None, "a spindle keeps the revolution");
}

/// Row PF4546: a generator that is arcs of one circle offsets to the concentric arcs, the net
/// scaled about the centre with its weights and knots kept (the pin's torus to torus): a
/// barrel's arc (centre across the axis, one segment) moved in and out, and a ring torus's
/// outer half (two quarters) moved out. Each point at `v` is the generator's at `v` moved
/// along its radius by `d`, within the reading's bound.
#[test]
fn a_circle_generator_offsets_to_the_concentric_arc() {
    let (c, z0) = (-10.0, 13.4);
    let sin = 13.4 / 24.0;
    let cos = (1.0 - sin * sin).sqrt();
    let end = c + 24.0 * cos;
    let barrel = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [end, 0.0, 0.0],
            [c + 24.0 / cos, 0.0, z0],
            [end, 0.0, 2.0 * z0],
        ],
        Some(vec![1.0, cos, 1.0]),
    )
    .unwrap();
    let ring = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [10.0, 0.0, -2.0],
            [12.0, 0.0, -2.0],
            [12.0, 0.0, 0.0],
            [12.0, 0.0, 2.0],
            [10.0, 0.0, 2.0],
        ],
        Some(vec![1.0, H, 1.0, H, 1.0]),
    )
    .unwrap();
    // (generator, centre, radius, offsets): the barrel's normal points out of its circle.
    let cases = [
        (
            &barrel,
            Point3::new(c, 0.0, z0),
            24.0,
            vec![-5.5, -11.0, 3.0],
        ),
        (&ring, Point3::new(10.0, 0.0, 0.0), 2.0, vec![0.5, 1.5]),
    ];
    for (g, centre, r, ds) in cases {
        let s = revolution(g);
        for d in ds {
            let off = offset(&s, d).unwrap().unwrap();
            let m = &off.meridian;
            assert_eq!(m.degree(), 2, "d {d}: fitted, not the concentric arc");
            assert_eq!(m.knot_vector(), g.knot_vector());
            assert_eq!(m.weights(), g.weights());
            // the reading's gap: rounding of the net's size, far inside any fit's aim
            assert!(off.bound <= 1e-9 * 40.0, "d {d}: {}", off.bound);
            for v in samples() {
                let p = Point3::from_array(g.point_over(v, Approach::Above));
                let want = centre + (p - centre) * ((r + d) / r);
                let got = Point3::from_array(m.point_over(v, Approach::Above));
                assert!(
                    (got - want).length() <= off.bound + 1e-12,
                    "d {d} at {v}: {got:?} vs {want:?}"
                );
            }
        }
    }
}

/// Ported from the pin (`a_net_with_one_row_turned_differently_is_no_revolution`, #27334
/// review; the pin's `Nurbs::revolution`, `one_turn` and `circle_to_rounding`): a net is one
/// turn of its profile only if every row is turned the same way. A cubic profile from the
/// axis out and back, `(rho, z)` = (0, 0), (10, 10), (10, 20), (0, 30), turned round the
/// quarter-arc circle: read as the revolution. One profile row run at another speed round the
/// same circle (its weights times `1.3^k`, the same points), or started 0.1 rad further round,
/// still passes row by row as a circle about the axis, but blends with its neighbours at other
/// angles, so the net is no revolution between its rows.
///
/// The pin's three cases off by about 1e-10 (a weight 1e-10 heavier, a control 1e-11 of the
/// net's size aside, every row round a ring 1e-10 out of round), which the pin refuses to the
/// rounding, are not asserted: scx reads a net within [`RECOGNISED`] of its size and records
/// that gap ([`NetRevolution::gap`]).
#[test]
fn a_net_with_one_row_turned_differently_is_no_revolution() {
    let ring: Vec<(f64, f64, f64)> = (0..9)
        .map(|k| {
            let (stretch, w) = if k % 2 == 1 {
                (core::f64::consts::SQRT_2, H)
            } else {
                (1.0, 1.0)
            };
            let a = core::f64::consts::FRAC_PI_4 * f64::from(k);
            (
                stretch * scx_num::fmath::cos(a),
                stretch * scx_num::fmath::sin(a),
                w,
            )
        })
        .collect();
    let profile = [[0.0, 0.0], [10.0, 10.0], [10.0, 20.0], [0.0, 30.0]];
    // the net, `u` round the ring, `v` along the profile; `change(m, k, [x, y, z, w])` alters
    // the homogeneous control of profile row `m`, ring point `k`
    let net = |change: &dyn Fn(usize, usize, [f64; 4]) -> [f64; 4]| -> NurbsSurface<3> {
        let (mut pts, mut ws) = (Vec::new(), Vec::new());
        for (k, &(cx, cy, w)) in ring.iter().enumerate() {
            for (m, &[rho, z]) in profile.iter().enumerate() {
                let [x, y, zz, ww] = change(m, k, [cx * rho * w, cy * rho * w, z * w, w]);
                pts.push([x / ww, y / ww, zz / ww]);
                ws.push(ww);
            }
        }
        NurbsSurface::new(
            KnotVector::new(
                2,
                vec![
                    0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
                ],
            )
            .unwrap(),
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(9, 4, pts).unwrap(),
            Some(Net::new(9, 4, ws).unwrap()),
        )
        .unwrap()
    };
    let r = net_revolution(&net(&|_, _, q| q)).expect("the exact net is a revolution");
    assert!(r.axis.cross(Vec3::new(0.0, 0.0, 1.0)).length() <= 1e-12);
    // row 1 run at another speed round the same circle
    let faster = net(&|m, k, q| {
        let c = if m == 1 {
            (0..k).fold(1.0, |c, _| c * 1.3)
        } else {
            1.0
        };
        q.map(|x| x * c)
    });
    assert!(net_revolution(&faster).is_none());
    // row 2 started a little further round
    let (c, s) = (scx_num::fmath::cos(0.1), scx_num::fmath::sin(0.1));
    let turned = net(&|m, _, [x, y, z, w]| {
        if m == 2 {
            [x * c - y * s, x * s + y * c, z, w]
        } else {
            [x, y, z, w]
        }
    });
    assert!(net_revolution(&turned).is_none());
}

/// The walk outwards ends at adjacent floats, whose middle rounds back to one of them: a
/// stretch refused whose ends alone are clear stops it where it stands, either way, with a
/// budget that never ends it (t2 on row PF5863).
#[test]
fn the_walk_outwards_ends_between_adjacent_floats() {
    let up = 1.0_f64.next_up();
    let ends = |clear: fn(f64, f64) -> bool, from: f64, to: f64| {
        reach(clear, from, to, &mut Budget::unlimited(), &Stop::new()).unwrap()
    };
    for (from, to) in [(1.0, up), (up, 1.0), (0.0, 5e-324), (5e-324, 0.0)] {
        assert_eq!(ends(|a, b| a == b, from, to).to_bits(), from.to_bits());
        assert_eq!(ends(|_, _| true, from, to).to_bits(), to.to_bits());
    }
    // refused past 0.3: up to it by the last step tried, and never past it
    let got = ends(|_, b| b <= 0.3, 0.0, 1.0);
    assert!(got <= 0.3 && got > 0.3 - 1.0 / 1024.0, "{got}");
    assert_eq!(ends(|_, _| false, 2.0, -1.0), 2.0);
}

/// The walk outwards passes its budget's end and its stop on.
#[test]
fn the_walk_outwards_passes_its_budget_and_its_stop_on() {
    let r = reach(|_, _| true, 0.0, 1.0, &mut Budget::new(0), &Stop::new());
    assert!(matches!(r, Err(RevolvedError::Exhausted)), "{r:?}");
    let stop = Stop::new();
    stop.set();
    let r = reach(|_, _| true, 0.0, 1.0, &mut Budget::unlimited(), &stop);
    assert!(matches!(r, Err(RevolvedError::Stopped)), "{r:?}");
}

/// The parabola `r = 12 + 4t - 4t^2, z = 4t` over `t` in `[0, 0.1]`, turned about z.
fn parabola_net() -> NurbsSurface<3> {
    let t = 0.1;
    let row = [
        (12.0, 0.0),
        (12.0 + 2.0 * t, 2.0 * t),
        (12.0 + 4.0 * t - 4.0 * t * t, 4.0 * t),
    ];
    let around = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let points = around
        .iter()
        .flat_map(|&(x, y)| row.map(|(r, z)| [r * x, r * y, z]))
        .collect();
    let weights = (0..9)
        .flat_map(|k| [if k % 2 == 1 { H } else { 1.0 }; 3])
        .collect();
    let quarters = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsSurface::new(
        KnotVector::new(2, quarters).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, t, t, t]).unwrap(),
        Net::new(9, 3, points).unwrap(),
        Some(Net::new(9, 3, weights).unwrap()),
    )
    .unwrap()
}

/// Row PF5863: moved in by 2.5 the parabola's offset folds where `(1 + u^2)^(3/2) = 1.25`,
/// `u = 1 - 2t`: at `t = 0.29964`. Its meridian is continued up to that, and moved out all the
/// way; and the same net with its parameters exchanged, whose normal points the other way, is
/// continued the same. No margin along the meridian is left for the fitted offset.
#[test]
fn a_meridian_is_continued_up_to_its_offsets_fold_whichever_way_the_net_runs() {
    let n = parabola_net();
    let m = 2.0;
    let run = |n: NurbsSurface<3>, d: f64| {
        let n = Arc::new(n);
        let (base, rest) = continued_along_meridian(
            &n,
            n.domain(),
            SideMargins::all(m),
            d,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        let Surface::Nurbs(b) = base else {
            unreachable!()
        };
        (b.domain(), rest)
    };
    let fold = 0.5 * (1.0 - (scx_num::fmath::powf(1.25, 2.0 / 3.0) - 1.0).sqrt());
    let (inward, rest) = run(n.clone(), -2.5);
    assert!(
        inward.y_max() < fold && inward.y_max() > fold - 0.02,
        "{} for {fold}",
        inward.y_max()
    );
    assert!(inward.y_min() < 0.0, "{inward:?}");
    assert_eq!(
        rest,
        SideMargins {
            u_min: m,
            u_max: m,
            ..SideMargins::default()
        }
    );
    let (outward, _) = run(n.clone(), 2.5);
    assert!(outward.y_max() > fold, "{outward:?}");
    let (swapped, rest) = run(n.swapped(), 2.5);
    assert_eq!(swapped.x_interval(), inward.y_interval());
    assert_eq!(
        rest,
        SideMargins {
            v_min: m,
            v_max: m,
            ..SideMargins::default()
        }
    );
}
