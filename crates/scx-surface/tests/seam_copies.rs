// Written for solidcorex. Apache-2.0.
//! A curve against a face whose box runs past its closed net's seam (PF3596, SolidCraft's
//! aircraft fuselage skin: a face from u = -0.28 to 0.28 on a net of period 1). The face's
//! points below the net's knots are the net's a period on, so [`intersect_curve`] finds them
//! there and gives their uv in the face's own chart:
//! - a line crossing the wall on the copy below the knots crosses it once, at its closed-form
//!   point, its uv in the box (the box cut to the net's knots lost it: a ray from inside the
//!   fuselage met no face and the point read outside);
//! - one crossing on the net's own copy crosses as before;
//! - one crossing at the seam itself, which both copies' pieces hold, crosses once;
//! - a box wholly on the copy below finds the crossing there;
//! - a ruling on the copy below overlaps the wall, and the ruling on the seam overlaps it once.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Contact, CurveSurfaceHit, Cylinder, Surface, intersect_curve};

const R: f64 = 5.0;
const TOL: f64 = 1e-6;

/// The exact rational cylinder of radius `R` about `z` as a net closed in u (period `TAU * R`),
/// v from 0 to 10. Its u is four quarter arcs with breaks at the quarter turns, where u is
/// the arc length from `+x` exactly, so the crossings below sit at quarter turns.
fn wall() -> Surface {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let c = Cylinder::new(frame, Length::from_mm(R), Sense::Forward).unwrap();
    let whole = Extent2d::from_bounds(0.0, 0.0, TAU * R, 10.0).unwrap();
    let n = c
        .to_nurbs(&whole)
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
    Surface::Nurbs(Arc::new(n))
}

fn hits(c: &Curve, ce: Extent1d, se: Extent2d) -> Vec<CurveSurfaceHit> {
    let zone = Resolution::new(Length::from_mm(TOL)).unwrap();
    intersect_curve(
        c,
        &ce,
        &wall(),
        &se,
        zone,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The ray from the axis at height 5 out at angle `a`, over `[0, 2 R]`.
fn ray(a: f64) -> Curve {
    let d = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
    Curve::Line(Line::new(Point3::new(0.0, 0.0, 5.0), d).unwrap())
}

/// The one crossing in `h`, checked against the wall at angle `a` (a quarter turn): at
/// `t = R`, on the circle, its u the arc length `u` in the box's chart.
fn crosses_once_at(h: &[CurveSurfaceHit], a: f64, u: f64) {
    let [
        CurveSurfaceHit::Point {
            t,
            uv,
            point,
            contact,
        },
    ] = h
    else {
        panic!("one crossing at {a}: {h:?}");
    };
    assert_eq!(*contact, Contact::Crossing);
    assert!((t - R).abs() <= 1e-9, "{t}");
    let on = Point3::new(R * fmath::cos(a), R * fmath::sin(a), 5.0);
    assert!((*point - on).length() <= 1e-9, "{point:?} {on:?}");
    assert!(
        (uv.x - u).abs() <= 1e-9 && (uv.y - 5.0).abs() <= 1e-9,
        "{uv:?} for u {u}"
    );
}

/// The face's box: u from -8 to 8 about the seam at 0, v the net's.
fn about_the_seam() -> Extent2d {
    Extent2d::from_bounds(-8.0, 0.0, 8.0, 10.0).unwrap()
}

fn out() -> Extent1d {
    Extent1d::new(0.0, 2.0 * R).unwrap()
}

#[test]
fn a_line_crossing_the_wall_below_the_nets_knots_crosses_it_once() {
    let a = -FRAC_PI_2;
    crosses_once_at(&hits(&ray(a), out(), about_the_seam()), a, a * R);
}

#[test]
fn a_line_crossing_on_the_nets_own_copy_crosses_as_before() {
    let a = FRAC_PI_2;
    crosses_once_at(&hits(&ray(a), out(), about_the_seam()), a, a * R);
}

#[test]
fn a_line_crossing_at_the_seam_crosses_it_once() {
    crosses_once_at(&hits(&ray(0.0), out(), about_the_seam()), 0.0, 0.0);
}

#[test]
fn a_box_wholly_on_the_copy_below_finds_its_crossing() {
    let p = TAU * R;
    let a = FRAC_PI_2;
    let u = a * R - p;
    let below = Extent2d::from_bounds(u - 1.0, 0.0, u + 1.0, 10.0).unwrap();
    crosses_once_at(&hits(&ray(a), out(), below), a, u);
}

#[test]
fn a_ruling_below_the_knots_and_the_ruling_on_the_seam_each_overlap_once() {
    let along = Extent1d::new(0.0, 10.0).unwrap();
    for a in [-1.0_f64, 0.0] {
        let o = Point3::new(R * fmath::cos(a), R * fmath::sin(a), 0.0);
        let c = Curve::Line(Line::new(o, Vec3::new(0.0, 0.0, 1.0)).unwrap());
        let h = hits(&c, along, about_the_seam());
        let [CurveSurfaceHit::Overlap { t }] = h.as_slice() else {
            panic!("one overlap at {a}: {h:?}");
        };
        assert!(t.min() <= 1e-9 && t.max() >= 10.0 - 1e-9, "{t:?}");
    }
}
