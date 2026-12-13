// Written for solidcorex. Apache-2.0.
//! A plane's curve that runs within the coincidence of a net's knot line all along it (row
//! PF3655, air-review-1): the plane `x = 2.5 + 1e-9 (y - 4)` across a bicubic hump whose
//! knot line `u = 0.25` is the line `x = 2.5`. The curve leaves the knot line by at most
//! 6e-9 and crosses it at `y = 4`. Each piece beside the knot line held the curve as a
//! graph over `u` so steep that its crossing of the rim, taken at the knot line's end
//! within the coincidence, left the arc no length along `u`: one chord from the rim to the
//! crossing, 0.18 off the hump at its middle, with a net bound that claimed none of it.
//! The arc is now read over `v`, whose edges fix those ends, and the curve lies on both
//! surfaces (the pin traces the same curve, length 10.066272).

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use super::super::{CurveBound, OnSurface, intersect};
use super::{acc, frame, mm};

/// The Bernstein (cubic) coefficients of `(u - a)^2`.
fn square(a: f64) -> [f64; 4] {
    [
        a * a,
        a * a - 2.0 * a / 3.0,
        a * a - 4.0 * a / 3.0 + 1.0 / 3.0,
        (1.0 - a) * (1.0 - a),
    ]
}

/// The hump `z = 2 - 0.04 (x - 5)^2 - 0.02 (y - 5)^2` over `[0, 10]^2`, `x = 10 u` and
/// `y = 10 v` exactly, with the knots `knots` inserted in `u`.
fn hump(knots: &[(f64, usize)]) -> NurbsSurface<3> {
    let clamped = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let (a, b) = (square(0.5), square(0.5));
    let mut points = Vec::new();
    for (i, ai) in a.iter().enumerate() {
        for (j, bj) in b.iter().enumerate() {
            let (x, y) = (10.0 * i as f64 / 3.0, 10.0 * j as f64 / 3.0);
            points.push([x, y, 2.0 - 4.0 * ai - 2.0 * bj]);
        }
    }
    let mut s =
        NurbsSurface::new(clamped(), clamped(), Net::new(4, 4, points).unwrap(), None).unwrap();
    for &(t, times) in knots {
        s = s.insert_knot(ParamAxis::U, t, times).unwrap();
    }
    s
}

/// `x` moved by `k` ulps.
fn ulps(x: f64, k: i64) -> f64 {
    f64::from_bits(x.to_bits().wrapping_add_signed(k))
}

/// The plane `x = 2.5 + 1e-9 (y - 4)` across the hump with `knots`: one curve from the
/// hump's `v = 0` rim to its `v = 1` rim, on the plane and on the hump (against the hump's
/// closed form) at every one of 4001 samples, certified within the bar asked, owing nothing.
fn grazes(knots: &[(f64, usize)]) {
    let net = Surface::Nurbs(Arc::new(hump(knots)));
    let ne = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let normal = Vec3::new(1.0, -1e-9, 0.0);
    let o = Point3::new(2.5, 4.0, 0.0);
    let plane = Surface::Plane(Plane::new(frame(
        [2.5, 4.0, 0.0],
        [1.0, -1e-9, 0.0],
        [0.0, 0.0, 1.0],
    )));
    let pe = Extent2d::from_bounds(-100.0, -100.0, 100.0, 100.0).unwrap();
    let bar = 1e-7;
    let t = intersect(
        &plane,
        &pe,
        &net,
        &ne,
        acc(),
        Resolution::default(),
        mm(bar),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let [b] = t.branches.as_slice() else {
        panic!("{knots:?}: {} branches", t.branches.len());
    };
    assert_eq!(t.owed, None, "{knots:?}");
    let c = &b.certificate;
    assert!(
        matches!(c.curve, CurveBound::ToIntersection(l) if l.mm() <= bar)
            && c.on_surface
                .iter()
                .all(|s| matches!(s, OnSurface::Within(l) if l.mm() <= bar)),
        "{knots:?}: {c:?}"
    );
    let d = b.curve.domain();
    let (mut lo, mut hi, mut length) = (f64::MAX, f64::MIN, 0.0);
    let mut last: Option<Point3> = None;
    for i in 0..=4000 {
        let at = d.min() + (d.max() - d.min()) * f64::from(i) / 4000.0;
        let side = if i == 4000 {
            Approach::Below
        } else {
            Approach::Above
        };
        let [x, y, z] = b.curve.point(at, side).unwrap();
        let p = Point3::new(x, y, z);
        let off_plane = (p - o).dot(normal) / normal.length();
        let dome = 2.0 - 0.04 * (x - 5.0) * (x - 5.0) - 0.02 * (y - 5.0) * (y - 5.0);
        let on_net = net.point(Point2::new(x / 10.0, y / 10.0));
        assert!(
            off_plane.abs() <= 1e-6 && (z - dome).abs() <= 1e-6 && (z - on_net.z).abs() <= 1e-6,
            "{knots:?}: sample {i} ({x}, {y}, {z}): {off_plane:e} off the plane, {:e} off the hump",
            z - dome
        );
        if let Some(q) = last {
            length += (p - q).length();
        }
        last = Some(p);
        (lo, hi) = (lo.min(y), hi.max(y));
    }
    assert!(
        lo.abs() <= 1e-6 && (hi - 10.0).abs() <= 1e-6,
        "{knots:?}: {lo} {hi}"
    );
    // The pin's length, and the closed form's to the samples' chords.
    assert!((length - 10.066_272).abs() <= 1e-6, "{knots:?}: {length}");
}

/// Two knots one ulp apart at 0.25 (main refused the link there before PF3607; after its
/// filter, the 0.18 chord).
#[test]
fn a_curve_grazing_a_knot_line_one_ulp_wide_lies_on_both_surfaces() {
    grazes(&[(0.25, 1), (ulps(0.25, 1), 1)]);
}

/// One exact knot (the 0.18 chord on main too).
#[test]
fn a_curve_grazing_one_knot_line_lies_on_both_surfaces() {
    grazes(&[(0.25, 1)]);
}

/// Three knots 60 ulps apart about 0.25 (the 0.18 chord on main too).
#[test]
fn a_curve_grazing_knots_sixty_ulps_apart_lies_on_both_surfaces() {
    grazes(&[(ulps(0.25, -60), 1), (0.25, 1), (ulps(0.25, 60), 1)]);
}
