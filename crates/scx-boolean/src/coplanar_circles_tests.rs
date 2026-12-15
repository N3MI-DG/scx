// Written for solidcorex. Apache-2.0.
//! The pin's coplanar-circle certificate (`CoplanarCircles::arcs_within`, its #18065 tests in
//! `curve_class/p3.rs`), and the concentric circles of SolidCraft's #20780.

use super::*;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;

fn circle(c: Point3, x: Vec3, r: f64) -> Circle {
    let frame = Frame::from_axes(c, x, Vec3::new(0.0, 0.0, 1.0)).expect("frame");
    Circle::new(frame, Length::from_mm(r), Sense::Forward).expect("circle")
}

/// The pin's `boss_and_edge`: a boss of radius `0.07` at `(cx, 0, 0)` turned about z, and the
/// edge circle of radius `2.4` about the origin, its x reversed.
fn boss_and_edge(cx: f64) -> (Circle, Circle) {
    let boss = circle(
        Point3::new(cx, 0.0, 0.0),
        Vec3::new(0.817_868_193_157_977_4, 0.575_405_612_260_173_8, 0.0),
        0.070_000_000_000_000_13,
    );
    let edge = circle(Point3::new(0.0, 0.0, 0.0), Vec3::new(-1.0, 0.0, 0.0), 2.4);
    (boss, edge)
}

fn foot(c: &Circle, p: Point3) -> f64 {
    Curve::Circle(*c).invert(p, None).expect("foot").foot().at
}

/// The pin's `apex_piece`: the boss's arc about its point farthest from the edge's centre,
/// `0.0016` of a degree each way (the pin's NURB domain is in degrees), and the edge's feet
/// of its ends.
fn apex_piece(boss: &Circle, edge: &Circle) -> ([f64; 2], [f64; 2]) {
    let apex = foot(boss, Point3::new(3.0, 0.0, 0.0));
    let w = 0.0016_f64.to_radians();
    let piece = [apex - w, apex + w];
    let (s0, s1) = (
        foot(edge, boss.point(piece[0])),
        foot(edge, boss.point(piece[1])),
    );
    (piece, [s0.min(s1), s0.max(s1)])
}

fn runs(a: &Circle, piece: [f64; 2], b: &Circle, feet: [f64; 2], tol: f64) -> bool {
    arcs_run_along(
        a,
        piece,
        b,
        &Curve::Circle(*b),
        feet,
        tol,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .expect("run")
}

/// #18065 (the pin's `an_arc_overhanging_a_circular_edge_by_the_band_runs_along_it_in_closed_form`):
/// the closed-form gap `cx + ra - re` is above the band by the stored radius's rounding and
/// within the coordinates' resolution `√3 ulp(2.4)`, so the closed form proves the run.
#[test]
fn an_arc_overhanging_a_circular_edge_by_the_band_runs_along_it_in_closed_form() {
    let tol = 2.0e-5;
    let cx = 2.33002;
    let (boss, edge) = boss_and_edge(cx);
    let e = Expansion::of;
    let excess = e(cx)
        .add(&e(0.070_000_000_000_000_13))
        .sub(&e(2.4))
        .sub(&e(tol));
    let resolution = coordinate_resolution(2.4_f64.next_up()).expect("resolution");
    assert_eq!(excess.sign(), 1, "the closed-form gap is above the band");
    assert!((resolution - 7.69e-16).abs() < 1e-18, "{resolution:e}");
    let (piece, feet) = apex_piece(&boss, &edge);
    assert!(runs(&boss, piece, &edge, feet, tol));
}

/// #18065 (the pin's `an_arc_overhanging_a_circular_edge_past_the_resolution_does_not_run_along_it`):
/// the boss's centre a few units further out puts its gap past the band by more than the
/// resolution.
#[test]
fn an_arc_overhanging_a_circular_edge_past_the_resolution_does_not_run_along_it() {
    let tol = 2.0e-5;
    for cx in [
        2.33002 + 1.0e-15,
        2.33002 + 2.0e-15,
        2.33002 + 1.0e-12,
        2.33002 + 1.0e-7,
    ] {
        let (boss, edge) = boss_and_edge(cx);
        let (piece, feet) = apex_piece(&boss, &edge);
        assert!(!runs(&boss, piece, &edge, feet, tol), "centre {cx}");
    }
}

/// SolidCraft's #20780: two concentric circles in one plane, radii `8` and `7.99999`, their
/// gap `1e-5` a hair under the reach: the arc of nearly a whole turn runs along the other
/// (the pin's concentric branch, the arc halved until each piece's angles lie within a half
/// turn); with the reach under the gap it does not.
#[test]
fn concentric_coplanar_circles_a_hair_inside_the_reach_run_along_each_other() {
    let c = Point3::new(0.0, 0.0, -6.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let (inner, outer) = (circle(c, x, 7.999_99), circle(c, x, 8.0));
    let piece = [0.001_581_138_994_334_985, 6.281_604_168_185_251];
    let feet = [
        foot(&outer, inner.point(piece[0])),
        foot(&outer, inner.point(piece[1])),
    ];
    assert!(runs(
        &inner,
        piece,
        &outer,
        feet,
        1.000_000_003_552_717_3e-5
    ));
    assert!(!runs(&inner, piece, &outer, feet, 0.999e-5));
}

/// Circles in two planes are not a pair: the certificate is the plane's.
#[test]
fn circles_in_two_planes_are_not_coplanar() {
    let x = Vec3::new(1.0, 0.0, 0.0);
    let a = circle(Point3::new(0.0, 0.0, 0.0), x, 1.0);
    let b = circle(Point3::new(0.0, 0.0, 1.0e-9), x, 1.0);
    assert!(CoplanarCircles::prepare(&a, &b, 1.0e-5).is_none());
    assert!(CoplanarCircles::prepare(&a, &a, 1.0e-5).is_some());
}
