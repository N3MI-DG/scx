// Written for solidcorex. Apache-2.0.
//! solidcore `solidcore-ops/tests/ellipse_closest.rs::an_ellipse_record_is_nearest_where_eberly_says_and_keeps_to_its_range`
//! (batch D8, row PF5057) at scx's entry points, [`Ellipse::closest`] and the foot kept to a
//! piece ([`Curve::foot_within`]).
//!
//! A 5 by 3 ellipse about (1, 2, 3). From the point (2, 2, 3), on the major axis 1 from the
//! centre (inside the evolute, `|u| < (a^2 - b^2) / a = 3.2`), the nearest points are the two
//! symmetric feet at `x = a^2 u / (a^2 - b^2) = 25/16` from the centre, at distance
//! `b sqrt(1 - u^2 / (a^2 - b^2)) = 3 sqrt(15/16)` (Eberly's root; the pin's record answer is
//! the one of the two). Over `[pi/2, pi]`, which leaves both feet out, the nearest point of the
//! piece from (10, 2, 3) is its end `t = pi/2`, at distance `sqrt(90)`: the squared distance
//! `(5 cos t - 9)^2 + 9 sin^2 t` grows over the range.
//!
//! And `a_segment_against_a_long_thin_ellipse_is_certified`, on [`Curve::pair_extreme`]: on a
//! 1000 by 1 ellipse, a segment from a point 0.01 inside at t = 1.5 degrees to a point 0.001
//! inside at t = -0.35 degrees comes nearest at its deeper end, 0.001 away (both dips fall in
//! one sample step, which a sampled search narrowed the wrong way).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::{Closest, Curve, Ellipse, Line, PairGoal, Seen};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn ellipse() -> Ellipse {
    let frame = Frame::new(
        Point3::new(1.0, 2.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Ellipse::new(
        frame,
        Length::from_mm(5.0),
        Length::from_mm(3.0),
        Sense::Forward,
    )
    .unwrap()
}

#[test]
fn an_ellipse_is_nearest_a_point_on_its_axis_at_the_two_feet_eberly_gives() {
    let e = ellipse();
    let want = 3.0 * (15.0_f64 / 16.0).sqrt();
    let Closest::Two(feet) = e.closest(Point3::new(2.0, 2.0, 3.0)) else {
        panic!("two symmetric feet")
    };
    for (k, f) in feet.iter().enumerate() {
        assert!((f.distance - want).abs() < 1e-12, "foot {k}: {f:?}");
        // the foot is the ellipse's point at its parameter, at x = 25/16 off the centre
        let on = Point3::new(1.0 + 5.0 * f.at.cos(), 2.0 + 3.0 * f.at.sin(), 3.0);
        assert!(
            (on - f.point).length() < 1e-9,
            "foot {k}: the parameter is the record's: {f:?}"
        );
        assert!(
            (f.point.x - (1.0 + 25.0 / 16.0)).abs() < 1e-9,
            "foot {k}: {f:?}"
        );
    }
    // symmetric about the major axis
    assert!((feet[0].at + feet[1].at - TAU).abs() < 1e-9, "{feet:?}");
    assert!(
        (feet[0].point.y - 2.0).abs() > 1.0
            && (feet[0].point.y - 2.0 + feet[1].point.y - 2.0).abs() < 1e-9
    );
}

#[test]
fn an_ellipse_foot_kept_to_a_range_that_leaves_it_out_is_the_nearer_end() {
    let e = ellipse();
    let domain = Extent1d::new(FRAC_PI_2, PI).unwrap();
    let p = Point3::new(10.0, 2.0, 3.0);
    let inv = e.invert(p, Some(&domain));
    let foot = Curve::from(e).foot_within(&domain, p, inv);
    assert!((foot.distance - 90.0_f64.sqrt()).abs() < 1e-9, "{foot:?}");
    assert!((foot.at - FRAC_PI_2).abs() < 1e-6, "{foot:?}");
}

#[test]
fn a_segment_against_a_long_thin_ellipse_is_nearest_at_its_deeper_end() {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let e = Curve::from(
        Ellipse::new(
            frame,
            Length::from_mm(1000.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    // a point `depth` inside the ellipse along its normal at `deg` degrees
    let inside = |deg: f64, depth: f64| {
        let t = deg.to_radians();
        let (x, y) = (1000.0 * t.cos(), t.sin());
        let (nx, ny) = (x / 1e6, y);
        let n = (nx * nx + ny * ny).sqrt();
        Point3::new(x - depth * nx / n, y - depth * ny / n, 0.0)
    };
    let (a, b) = (inside(1.5, 0.01), inside(-0.35, 0.001));
    let seg = Curve::Line(Line::new(a, b - a).unwrap());
    let r = e
        .pair_extreme(
            Extent1d::new(0.0, TAU).unwrap(),
            &seg,
            Extent1d::new(0.0, 1.0).unwrap(),
            PairGoal::Nearest,
            Seen::Whole,
            1e-9,
            &mut Budget::new(1 << 20),
            &Stop::new(),
        )
        .unwrap();
    assert!((r.distance - 0.001).abs() < 1e-9, "{r:?}");
    // at the segment's deeper end
    assert!((r.at[1] - 1.0).abs() < 1e-6, "{r:?}");
}
