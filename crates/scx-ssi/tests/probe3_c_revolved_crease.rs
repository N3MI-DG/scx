// Written for solidcorex. Apache-2.0.
//! Pin PR #31184 (#18488), pin tests in `solidcore-kernel/src/surface/surf_of_revolution/p3.rs`:
//! `a_crease_of_a_revolved_degree_1_profile_is_crossed` and
//! `a_crease_on_a_sweep_circle_knot_is_crossed`. The degree-1 profile
//! `(1, 0, -1) -> (2, 0, 0) -> (1, 0, 1)` (knots 0 0 1 2 2) revolved a whole turn about z has a
//! crease circle of radius 2 at z = 0. A tilted plane (a bilinear net over |y| <= 3, |z| <= 2)
//! cuts it:
//!
//! - `x = 1.5 + 0.1 z`: one closed loop `sqrt(x^2 + y^2) = 2 - |z|` from z = 5/11 down to
//!   z = -5/9 through the crease at `(1.5, +-sqrt(7)/2, 0)`. The seam (y = 0, x > 0) parts it
//!   at top and bottom: two curves, mirror images in y, each from one seam point
//!   (0, 5/11-side) across the crease to the other. The pin gave four curves before, each half
//!   stopping at the crease from both sides.
//! - `x = 0.1 z`: two curves, mirror images in y, each from the top rim `(0.1, +-sqrt(0.99),
//!   1)` to the bottom rim `(-0.1, +-sqrt(0.99), -1)` through the crease at `(0, +-2, 0)`
//!   (where the crease circle meets a double knot of the base's sweep circle), never on y = 0.
//!
//! The pin asserts, for the tolerances 1e-3 and 1e-6 and both orders of the operands, exactly
//! two crossing curves, one on each side of y = 0, ends at the named points to the tolerance,
//! 2001 samples each within the tolerance of the loop and, across the crease, a largest |y| of
//! sqrt(7)/2 (first case, to 1e-2) and 2 (second case, to 1e-2). The pin also takes the profile
//! in u (`swap_uv`); scx's revolution has its generator in v only.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::cast_lossless
)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_ssi::general::{Traced, intersect};
use scx_surface::{Procedural, Revolution, Surface};

/// The revolved V profile with its v range, and the surface's extent (a whole turn, the range).
fn revolution() -> (Surface, Extent2d) {
    let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let profile = NurbsCurve::new(
        k,
        vec![[1.0, 0.0, -1.0], [2.0, 0.0, 0.0], [1.0, 0.0, 1.0]],
        None,
    )
    .unwrap();
    let range = Extent1d::new(0.0, 2.0).unwrap();
    let r = Revolution::new(
        &Curve::Nurbs(Arc::new(profile)),
        range,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::Z,
    )
    .unwrap();
    let v = r.range();
    (
        Surface::from(Procedural::new(r).unwrap()),
        Extent2d::from_bounds(0.0, v.min(), 1.0, v.max()).unwrap(),
    )
}

/// The plane `x = x0 + 0.1 z` over `|y| <= 3`, `|z| <= 2`, as a bilinear B-spline.
fn tilted_plane(x0: f64) -> (Surface, Extent2d) {
    let on = |y: f64, z: f64| [x0 + 0.1 * z, y, z];
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![on(-3.0, -2.0), on(-3.0, 2.0), on(3.0, -2.0), on(3.0, 2.0)],
    )
    .unwrap();
    (
        Surface::from(NurbsSurface::new(k(), k(), net, None).unwrap()),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

fn traced(swap: bool, tol: f64, cut: &(Surface, Extent2d)) -> Traced {
    let rev = revolution();
    let acc = [Accuracy::new(Length::from_mm(tol)).unwrap(); 2];
    let (mut budget, stop) = (Budget::new(10_000_000), Stop::new());
    let within = Length::from_mm(tol / 2.0);
    let (a, b) = if swap { (cut, &rev) } else { (&rev, cut) };
    intersect(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        acc,
        Resolution::DEFAULT,
        within,
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("swap {swap} tol {tol}: {e:?}"))
}

fn ends_and_samples(t: &Traced) -> Vec<(Vec3, Vec3, Vec<Vec3>)> {
    t.branches
        .iter()
        .map(|b| {
            let (lo, hi) = b.curve.knot_vector().ends();
            let p = |u: f64, side| {
                let [x, y, z] = b.curve.point(u, side).unwrap();
                Vec3::new(x, y, z)
            };
            let n = 2000;
            let samples = (0..=n)
                .map(|i| {
                    p(
                        lo + (hi - lo) * f64::from(i) / f64::from(n),
                        Approach::Above,
                    )
                })
                .collect();
            (p(lo, Approach::Above), p(hi, Approach::Below), samples)
        })
        .collect()
}

/// Pin #31184: the tilted plane through the crease and the seam.
#[test]
#[ignore = "PF5021 #31184 Procedural refusal"]
fn probe3_a_crease_of_a_revolved_degree_1_profile_is_crossed() {
    let cut = tilted_plane(1.5);
    let on_plane = |y: f64, z: f64| Vec3::new(1.5 + 0.1 * z, y, z);
    let (top, bottom) = (on_plane(0.0, 5.0 / 11.0), on_plane(0.0, -5.0 / 9.0));
    let crease = 7.0_f64.sqrt() / 2.0;
    for tol in [1e-3, 1e-6] {
        for swap in [false, true] {
            let at = format!("tol {tol} swap {swap}");
            let t = traced(swap, tol, &cut);
            assert_eq!(t.branches.len(), 2, "{at}: one curve each side of the seam");
            let mut sides = Vec::new();
            for (start, end, samples) in ends_and_samples(&t) {
                let ends_ok =
                    |p: Vec3, q: Vec3| (start - p).length() < tol && (end - q).length() < tol;
                assert!(
                    ends_ok(top, bottom) || ends_ok(bottom, top),
                    "{at}: {start:?} {end:?}"
                );
                let (mut y_min, mut y_max) = (f64::MAX, f64::MIN);
                for p in &samples {
                    let radius = (p.x * p.x + p.y * p.y).sqrt();
                    let off = (radius - (2.0 - p.z.abs()))
                        .abs()
                        .max((p.x - 1.5 - 0.1 * p.z).abs());
                    assert!(off < tol, "{at}: {p:?} is {off:e} off the loop");
                    y_min = y_min.min(p.y);
                    y_max = y_max.max(p.y);
                }
                if y_min > -tol {
                    assert!((y_max - crease).abs() < 1e-2, "{at}: {y_max}");
                    sides.push(1.0);
                } else {
                    assert!(
                        y_max < tol && (y_min + crease).abs() < 1e-2,
                        "{at}: {y_min}"
                    );
                    sides.push(-1.0);
                }
            }
            sides.sort_by(f64::total_cmp);
            assert_eq!(sides, [-1.0, 1.0], "{at}: one curve on each side of y = 0");
        }
    }
}

/// Pin #31184: the plane x = 0.1 z through the crease at a double knot of the sweep circle.
#[test]
#[ignore = "PF5021 #31184 Procedural refusal"]
fn probe3_a_crease_on_a_sweep_circle_knot_is_crossed() {
    let cut = tilted_plane(0.0);
    let rim = 0.99_f64.sqrt();
    for tol in [1e-3, 1e-6] {
        for swap in [false, true] {
            let at = format!("tol {tol} swap {swap}");
            let t = traced(swap, tol, &cut);
            assert_eq!(t.branches.len(), 2, "{at}: one curve each side of y = 0");
            let mut sides = Vec::new();
            for (start, end, samples) in ends_and_samples(&t) {
                let side = start.y.signum();
                let top = Vec3::new(0.1, side * rim, 1.0);
                let bottom = Vec3::new(-0.1, side * rim, -1.0);
                let ends_ok =
                    |p: Vec3, q: Vec3| (start - p).length() < tol && (end - q).length() < tol;
                assert!(
                    ends_ok(top, bottom) || ends_ok(bottom, top),
                    "{at}: {start:?} {end:?}"
                );
                let mut widest = 0.0_f64;
                for p in &samples {
                    let radius = (p.x * p.x + p.y * p.y).sqrt();
                    let off = (radius - (2.0 - p.z.abs()))
                        .abs()
                        .max((p.x - 0.1 * p.z).abs());
                    assert!(off < tol, "{at}: {p:?} is {off:e} off the curve");
                    assert!(p.y * side > 0.0, "{at}: {p:?} crosses y = 0");
                    widest = widest.max(p.y.abs());
                }
                assert!((widest - 2.0).abs() < 1e-2, "{at}: {widest}");
                sides.push(side);
            }
            sides.sort_by(f64::total_cmp);
            assert_eq!(sides, [-1.0, 1.0], "{at}: one curve on each side of y = 0");
        }
    }
}
