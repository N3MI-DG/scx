// Written for solidcorex. Apache-2.0.
//! Solidcore's blend-corner foot and trim tests (`solidcore-kernel/src/blend/blend_corner/
//! patch.rs` and `proved_trim.rs`, SolidCraft 22d4cd3e4c, row PF5057 batch D2) as scx
//! surface tests. The pin's `foot_on_surface` and `lifted_trim` are scx's `Surface::foot_near`
//! and `fit_pcurve`; each test names the solidcore test it restates and holds the closed form.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss
)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{PcurveAim, Surface, fit_pcurve};

/// The bilinear patch through `corners` (`[u0v0, u0v1, u1v0, u1v1]`) over `[0, u1] x [0, 1]`.
fn bilinear(corners: [[f64; 3]; 4], u1: f64) -> Surface {
    let u = KnotVector::new(1, vec![0.0, 0.0, u1, u1]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 2, corners.to_vec()).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
}

/// The foot of `p` found from `start`.
fn foot(s: &Surface, p: Point3, start: Point2) -> Point2 {
    s.foot_near(p, start, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

/// `patch.rs::an_iterate_the_steps_no_longer_move_is_the_foot` (#30357): on `S(u, v) =
/// (u - v - 1/2, v, 0)` over the unit square, the point `(-d, -d, 0)` with `d = 1e-30` is
/// `S(1/2, 0)` within far less than a rounding of `u = 1/2`, and past the side `v = 0` by
/// `d`: its foot is `(1/2, 0)` (closed form: the plane's nearest point held in the domain),
/// found although the step below the rounding of `u` never moves the iterate.
#[test]
fn an_iterate_the_steps_no_longer_move_is_the_foot() {
    let x = -0.5;
    let s = bilinear(
        [
            [x, 0.0, 0.0],
            [x - 1.0, 1.0, 0.0],
            [x + 1.0, 0.0, 0.0],
            [x, 1.0, 0.0],
        ],
        1.0,
    );
    let at = Point2::new(0.5, 0.0);
    let got = foot(&s, Point3::new(-1e-30, -1e-30, 0.0), at);
    assert!(
        (got.x - 0.5).abs() <= f64::EPSILON && got.y.abs() <= f64::EPSILON,
        "{got:?}"
    );
}

/// `patch.rs::a_point_on_a_side_has_its_foot_though_each_step_leaves_by_a_rounding`
/// (#27669): on `S(u, v) = (u + v - 5, v, 0)` over `[0, 8] x [0, 1]` the point
/// `(1/4 + e, -e, 0)`, `e = 2^-54`, is `S(21/4, 0) + e (1, -1, 0)`: off the side `v = 0` by a
/// rounding, its full step `(2e, -e)` under half an ulp of `21/4` in `u` and out of the domain
/// in `v`. Its foot is `(21/4, 0)` to a rounding of `u`.
#[test]
fn a_point_on_a_side_has_its_foot_though_each_step_leaves_by_a_rounding() {
    let s = bilinear(
        [
            [-5.0, 0.0, 0.0],
            [-4.0, 1.0, 0.0],
            [3.0, 0.0, 0.0],
            [4.0, 1.0, 0.0],
        ],
        8.0,
    );
    let e = f64::EPSILON / 4.0;
    let got = foot(&s, Point3::new(0.25 + e, -e, 0.0), Point2::new(5.25, 0.0));
    assert!(
        (got.x - 5.25).abs() <= 8.0 * f64::EPSILON && got.y.abs() <= f64::EPSILON,
        "{got:?}"
    );
}

/// `proved_trim.rs::an_edge_into_a_pole_lifts_to_a_trim_that_arrives_on_its_own_line`
/// (SolidCraft #28481): the fan `S(u, v) = (2uv - v, v, v + u^2 v^2)` over the unit square
/// collapses to the origin at `v = 0` (a pole). The edge `(0.2 v, v, v + 0.36 v^2)`, `v = 1 - t`,
/// is the fan's iso line `u = 0.6` into the pole, so its trim is that line to its end: `u =
/// 0.6` all along (the pole's foot taking the `u` the trim arrives with, not one drifted to
/// along the pole) and `v = 1 - t`, ending on the pole `v = 0`.
#[test]
fn an_edge_into_a_pole_lifts_to_a_trim_that_arrives_on_its_own_line() {
    // the Bezier points of the fan at the (i/2, j/2) blossoms: u^2 and v^2 blossom to 0, 0, 1
    let mut points = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let (u, v) = (f64::from(i) / 2.0, f64::from(j) / 2.0);
            let (uu, vv) = ([0.0, 0.0, 1.0][i as usize], [0.0, 0.0, 1.0][j as usize]);
            points.push([2.0 * u * v - v, v, v + uu * vv]);
        }
    }
    let bezier = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let fan = Surface::Nurbs(Arc::new(
        NurbsSurface::new(bezier(), bezier(), Net::new(3, 3, points).unwrap(), None).unwrap(),
    ));
    let edge: Curve = NurbsCurve::new(
        bezier(),
        vec![[0.2, 1.0, 1.36], [0.1, 0.5, 0.5], [0.0, 0.0, 0.0]],
        None,
    )
    .unwrap()
    .into();
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let res = Resolution::new(Length::from_mm(2e-9)).unwrap();
    let fit = fit_pcurve(
        &edge,
        &fan,
        over,
        PcurveAim::within(1e-6),
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let pc = fit.curve();
    for i in 0..=64 {
        let t = f64::from(i) / 64.0;
        let uv = pc.point(t);
        assert!((uv.x - 0.6).abs() < 1e-6, "u at {t}: {uv:?}");
        assert!((uv.y - (1.0 - t)).abs() < 1e-6, "v at {t}: {uv:?}");
    }
    let end = pc.point(1.0);
    assert!(end.y.abs() < 1e-9 && (end.x - 0.6).abs() < 1e-6, "{end:?}");
}
