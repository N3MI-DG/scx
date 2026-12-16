// Written for solidcorex. Apache-2.0.
//! The pin's twisted sweep cuts (#31571, `controlled_sweep.rs`): a 2 x 2 square swept 10 up z
//! with a twist, cut from a 3 x 6 x 8 block from (-3, -3, 1). The square is centrally
//! symmetric, so the block holds half of its 4 mm^2 section at every height from 1 to 9:
//! the cut leaves `3 6 8 - 2 8 = 128`. The pin's square has one side a degree-1 spline with
//! a knot at x = -1/4 whose speed changes there, the knot line crossing the block's side
//! x = 0 at 30 degrees; scx's planar profile has no degree-1 spline side, so the side is a
//! line here and the knot-line crossing is held by scx-ssi's own march tests
//! (`knot_line_graze`).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_make::{Path, PathFrame, Piece, Shape, block, sweep};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const CUT_VOLUME: f64 = 3.0 * 6.0 * 8.0 - 2.0 * 8.0;

fn twisted_square(degrees: f64, doc: Document) -> Brep {
    let [a, b, c, d] =
        [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)].map(|(x, y)| Point2::new(x, y));
    let segs = vec![
        Segment::line(a, b),
        Segment::line(b, c),
        Segment::line(c, d),
        Segment::line(d, a),
    ];
    let profile = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 10.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: degrees.to_radians(),
        ..Shape::PLAIN
    });
    sweep(
        &profile,
        &plane,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{degrees} degrees: sweep: {e:?}"))
    .body
}

fn cut_with_twisted_square(degrees: f64) {
    let doc = Document::default();
    let stock = block(
        &Frame::new(Point3::new(-3.0, -3.0, 1.0), Vec3::Z, Vec3::X).unwrap(),
        [3.0, 6.0, 8.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let tool = twisted_square(degrees, doc);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cut = boolean(&stock, &tool, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{degrees} degrees: {e:?}"))
        .body;
    let found = scx_check::check(&cut, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.is_clean(), "{degrees} degrees: {found:?}");
    assert_eq!(found.class, scx_check::Class::Solid, "{degrees} degrees");
    assert_eq!(cut.regions().filter(|r| r.is_solid()).count(), 1);
    let v = scx_mass::volume(
        &cut,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (v - CUT_VOLUME).abs() <= 1e-5,
        "{degrees} degrees: volume {v}, expected {CUT_VOLUME}"
    );
}

/// The pin's `twisted_sweep_cuts_across_a_smooth_knot` and its 10, 45, 90 and 180 degree
/// twins: each cut is one clean solid of the closed-form volume.
#[test]
fn twisted_square_cuts_leave_the_closed_form() {
    for degrees in [10.0, 30.0, 45.0, 90.0, 180.0] {
        cut_with_twisted_square(degrees);
    }
}
