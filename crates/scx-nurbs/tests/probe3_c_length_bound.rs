// Written for solidcorex. Apache-2.0.
//! Pin PR #30676 (solidcore#3684), pin tests in `solidcore/tests/curve_length_bound.rs`:
//! `the_cone_frustum_arc_certifies_its_closed_form_length` and
//! `the_quadratic_length_limit_keeps_its_piece_budget`. (The pin's third test, a narrow length
//! proof that observes a cancel token during refinement, has no scx counterpart: scx's length
//! brackets take no stop.)
//!
//! - The cone frustum's top arc (a rational quadratic quarter circle of radius
//!   `10 - 6 tan 30` at z = 6 over [1, 1.25], the knots 0.75, 1, 1.25, its homogeneous points
//!   as the pin dumps them): the pin's bracket at width 1e-9 holds the quarter circle's length
//!   `pi r / 2` and is within 1e-9; at width 0 it is refused below its floor, a floor above 0
//!   and within the 1e-9, at no more than the piece cap.
//! - A quadratic `(0, 0, 0), (0.5, 0.1, 0), (1, 0, 0)` over [0, 1]: its length is about
//!   1.00662723 (the integral of `sqrt(1 + 0.2^2 (1 - 2t)^2)`). Whether it is at most 1.006629
//!   is undecided within 64 pieces and settled `true` within the piece cap.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used
)]

use scx_num::extent1d::Extent1d;
use scx_nurbs::length::{MAX_PIECES, Short};
use scx_nurbs::{KnotVector, NurbsCurve};

fn cone_arc() -> NurbsCurve<3> {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let homogeneous = [
        [
            -1.200_625_055_486_085_7e-15,
            -6.535_898_384_862_246,
            6.0,
            1.0,
        ],
        [
            4.621_578_069_082_297,
            -4.621_578_069_082_298_5,
            4.242_640_687_119_286,
            s,
        ],
        [6.535_898_384_862_246, 0.0, 6.0, 1.0],
        [
            4.621_578_069_082_298,
            4.621_578_069_082_298,
            4.242_640_687_119_286,
            s,
        ],
        [4.002_083_518_286_952_5e-16, 6.535_898_384_862_246, 6.0, 1.0],
    ];
    let points = homogeneous
        .iter()
        .map(|q| [q[0] / q[3], q[1] / q[3], q[2] / q[3]])
        .collect();
    let weights = homogeneous.iter().map(|q| q[3]).collect();
    let knots = KnotVector::new(2, vec![0.75, 0.75, 0.75, 1.0, 1.0, 1.25, 1.25, 1.25]).unwrap();
    NurbsCurve::new(knots, points, Some(weights)).unwrap()
}

/// Pin #30676: the frustum arc's length certified to 1e-9, refused below a floor at width 0.
#[test]
#[ignore = "PF5022 #30676 length floor"]
fn probe3_the_cone_frustum_arc_certifies_its_closed_form_length() {
    let arc = cone_arc();
    let range = Extent1d::new(1.0, 1.25).unwrap();
    let rt = 10.0 - 6.0 * scx_num::fmath::tan(std::f64::consts::PI / 6.0);
    let exact = 0.5 * std::f64::consts::PI * rt;
    let width = 1e-9;
    let b = arc.length_bracket(range, width).unwrap();
    assert!(b.lower <= exact && exact <= b.upper, "{exact} not in {b:?}");
    assert!(b.width() <= width, "{b:?}");
    assert_eq!(b.short, None, "{b:?}");
    let floor = arc.length_bracket(range, 0.0).unwrap();
    assert_eq!(floor.short, Some(Short::Floor), "{floor:?}");
    assert!(
        floor.width() > 0.0 && floor.width() <= width,
        "floor {:e}",
        floor.width()
    );
    assert!(floor.pieces <= MAX_PIECES, "{}", floor.pieces);
}

/// Pin #30676: the quadratic's limit is out of reach at 64 pieces and proved at the cap.
#[test]
#[ignore = "PF5022 #30676 piece budget"]
fn probe3_the_quadratic_length_limit_keeps_its_piece_budget() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let curve = NurbsCurve::new(
        knots,
        vec![[0.0, 0.0, 0.0], [0.5, 0.1, 0.0], [1.0, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let range = curve.domain();
    let limit = 1.006_629;
    assert_eq!(curve.length_at_most(range, limit, 64).unwrap(), None);
    assert_eq!(
        curve.length_at_most(range, limit, MAX_PIECES).unwrap(),
        Some(true)
    );
}
