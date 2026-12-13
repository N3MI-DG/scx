// Written for solidcorex. Apache-2.0.
//! The pin's solidcore#3553 test (`blend_room`,
//! `a_crease_round_too_large_for_a_narrow_strip_is_refused_with_few_polls`, #27610), row
//! PF3745: a 20 x 40 x 3 plate with 2 mm plan corners, its top edge rounded 1 (cylinders along
//! the sides, tori at the corners), then cut flat at z 2.4; with `holes`, fifteen holes of
//! radius 1 through it, x = -3, 0, 3 and y = -12 to 12 by 6. The crease between the flat top
//! and the narrow strip of the r 1 round left below it (z 2.0 to 2.4) lies
//! 9 + sqrt(1 - 0.4^2) from the plate's middle along the long sides; along those sides its round
//! fits only while the ball touching the top at z 2.4 touches the strip above its lower edge:
//! r <= 0.4. The holes' rims are edges of the top face at least 5 from the crease.
//!
//! The pin refuses the round of 0.5 as larger than its faces (the rail leaves the strip) and
//! counts the polls of that refusal's sizing. scx builds it: the round rolls past the strip's
//! lower edge onto the side (beyond the pin, a valid solid), so no sizing runs here. The bound on
//! the sizing's work the pin's polls stand for is the far test's own unit test
//! (`fit::tests::a_point_past_the_reach_of_every_ball_takes_one_drop`: one drop at a point past
//! every ball's reach).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, SQRT_2};

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn upright(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn boxed(lo: [f64; 3], size: [f64; 3]) -> Brep {
    made::block(&upright(lo), size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    boolean(a, b, how, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The edge nearest `p`, within 1e-3.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let near = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        let mut budget = Budget::unlimited();
        curve
            .invert_within(p, Some(interval), &mut budget, &Stop::new())
            .map_or(f64::INFINITY, |i| i.foot().distance)
    };
    let (d, e) = b
        .edges()
        .map(|e| (near(&e), e.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 1e-3, "no edge at {p:?}: {d}");
    e
}

fn rounded(b: &Brep, at: &[[f64; 3]], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: at.iter().map(|&p| edge_at(b, p)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut PlainCx::new().cx(&Document::default())).map(|d| d.done.body)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plate (module doc), with or without its fifteen holes.
fn plate_with_cut_round_top(holes: bool) -> Brep {
    let b = boxed([-10.0, -20.0, 0.0], [20.0, 40.0, 3.0]);
    let uprights = [
        [10.0, 20.0, 1.5],
        [-10.0, 20.0, 1.5],
        [-10.0, -20.0, 1.5],
        [10.0, -20.0, 1.5],
    ];
    let b = rounded(&b, &uprights, 2.0).unwrap();
    let d = SQRT_2;
    let top = [
        [0.0, 20.0, 3.0],
        [0.0, -20.0, 3.0],
        [10.0, 0.0, 3.0],
        [-10.0, 0.0, 3.0],
        [8.0 + d, 18.0 + d, 3.0],
        [-8.0 - d, 18.0 + d, 3.0],
        [-8.0 - d, -18.0 - d, 3.0],
        [8.0 + d, -18.0 - d, 3.0],
    ];
    let b = rounded(&b, &top, 1.0).unwrap();
    let mut b = op(
        &b,
        &boxed([-15.0, -25.0, 0.0], [30.0, 50.0, 2.4]),
        BooleanOp::Intersect,
    );
    if holes {
        for x in [-3.0, 0.0, 3.0] {
            for y in [-12.0, -6.0, 0.0, 6.0, 12.0] {
                let hole = made::cylinder(
                    &upright([x, y, -1.0]),
                    mm(1.0),
                    mm(5.0),
                    &Document::default(),
                )
                .unwrap()
                .body;
                b = op(&b, &hole, BooleanOp::Subtract);
            }
        }
    }
    b
}

/// The crease's loop (its four straight edges and four arcs) rounded `r`.
fn round_the_crease(b: &Brep, r: f64) -> Result<Brep, InsertError> {
    let x = 9.0 + (1.0_f64 - 0.16).sqrt();
    let d = (1.0 + (1.0_f64 - 0.16).sqrt()) * FRAC_1_SQRT_2;
    let picked = [
        [x, 0.0, 2.4],
        [-x, 0.0, 2.4],
        [0.0, x + 10.0, 2.4],
        [0.0, -x - 10.0, 2.4],
        [8.0 + d, 18.0 + d, 2.4],
        [-8.0 - d, 18.0 + d, 2.4],
        [-8.0 - d, -18.0 - d, 2.4],
        [8.0 + d, -18.0 - d, 2.4],
    ];
    rounded(b, &picked, r)
}

/// The crease round on the plate with or without its holes: a valid solid, one solid, less
/// volume than the plate.
fn builds(holes: bool, r: f64) {
    let b = plate_with_cut_round_top(holes);
    let before = vol(&b);
    let c = round_the_crease(&b, r).unwrap_or_else(|e| panic!("holes {holes} r {r}: {e:?}"));
    let class = scx_check::check(
        &c,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap()
    .class;
    assert_eq!(class, Class::Solid, "holes {holes} r {r}");
    assert!(vol(&c) < before, "holes {holes} r {r}");
}

/// solidcore#3553: the crease round too large for the strip (0.5, the pin's refusal) builds,
/// rolling past the strip onto the side, as does one below the sides' 0.4 (0.39, the pin's
/// own build after its refusal), the same with the holes' fifteen more rims on the face the
/// rounds roll on.
#[test]
fn a_crease_round_past_a_narrow_strip_builds_with_and_without_holes() {
    for holes in [false, true] {
        builds(holes, 0.5);
        builds(holes, 0.39);
    }
}
