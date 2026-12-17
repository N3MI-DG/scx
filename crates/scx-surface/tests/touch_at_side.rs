// Written for solidcorex. Apache-2.0.
//! A curve touching a NURBS surface where the surface's extent ends (row PF5330): the touch
//! is one tangent hit at the curve's nearest approach, the extent's side, not inside it.
//!
//! The wall is the quarter of the elliptic cylinder `(x - 4)^2 / 36 + y^2 / 16 = 1` from
//! `(4, 4)` to `(10, 0)` (an exact rational quadratic), from z = 0 to 3; the circle of radius
//! 10 about the z axis at z = 1 touches it at `(10, 0, 1)`, the end of the quarter, from
//! outside: at `y` the circle runs `x = 10 - y^2 / 20` and the ellipse `x = 10 - 3 y^2 / 16`
//! to second order, a gap of `0.1375 y^2`, under the zone `1e-5` for `|y|` up to `8.5e-3`.
//! Past the quarter's end the foot of the circle's point stays at the end, so the touch
//! is where the gap is least, at the end itself. It was placed at the middle of the stretch
//! the search read as turning, `5e-5` inside the quarter, five zones from the touch: a disc's
//! rim rounded into an elliptic boss then had two vertices there and its faces did not close.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, TAU};

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Contact, CurveSurfaceHit, Surface, intersect_curve};

/// The quarter wall: `u` along the quarter from `(4, 4)` to `(10, 0)`, `v` from z = 0 to 3.
fn quarter_wall() -> Surface {
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [4.0, 4.0, 0.0],
        [4.0, 4.0, 3.0],
        [10.0, 4.0, 0.0],
        [10.0, 4.0, 3.0],
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 3.0],
    ];
    let w = vec![1.0, 1.0, FRAC_1_SQRT_2, FRAC_1_SQRT_2, 1.0, 1.0];
    Surface::from(
        NurbsSurface::new(
            u,
            v,
            Net::new(3, 2, pts).unwrap(),
            Some(Net::new(3, 2, w).unwrap()),
        )
        .unwrap(),
    )
}

#[test]
fn a_circle_touching_a_nurbs_wall_at_its_side_touches_it_there() {
    let wall = quarter_wall();
    // its frame's x axis away from the touch, so the circle's seam is not there
    let f = Frame::new(
        Point3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(-1.0, 0.0, 0.0),
    )
    .unwrap();
    let rim: Curve = Circle::new(f, Length::from_mm(10.0), Sense::Forward)
        .unwrap()
        .into();
    let zone = 1e-5;
    let got = intersect_curve(
        &rim,
        &Extent1d::new(0.0, TAU).unwrap(),
        &wall,
        &Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
        Resolution::new(Length::from_mm(zone)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let [
        CurveSurfaceHit::Point {
            point,
            contact: Contact::Tangent,
            ..
        },
    ] = got[..]
    else {
        panic!("{got:?}")
    };
    let off = point.distance(Point3::new(10.0, 0.0, 1.0));
    // the gap's least is found to the rounding of the gap, `0.1375 y^2` against a few ulps of
    // 10: `y` within about 1e-7; well within a tenth of the zone
    assert!(
        off < 0.1 * zone,
        "the touch read {off} from (10, 0, 1): {point:?}"
    );
}
