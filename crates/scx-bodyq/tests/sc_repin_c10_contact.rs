// Written for solidcorex. Apache-2.0. Ports SolidCraft's `body_contact_*` tests (#32820, pin
// 0c0da31e54, kernel-solidcore `tests.rs`): whether two bodies meet, read on their exact
// geometry. SolidCraft's tolerance is its own contact reach (from the bodies' size); here each
// test passes the reach its comment states, and the verdicts are the closed forms'.
//! `contact` verdicts for SolidCraft's body-contact cases: a bore a pin clears, a block
//! touching or lifted off a plate, one sunk into it, a diagonal gap between edges, a block
//! held wholly inside another, and a stopped search.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{ContactError, Interiors, contact};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Short};
use scx_testkit::bodies::made::{Region, Segment, Span, block, cylinder, extrude};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The frame at `o` turned by `angle` about the z axis through the world origin.
fn turned(o: [f64; 3], angle: f64) -> Frame {
    let (s, c) = (scx_num::fmath::sin(angle), scx_num::fmath::cos(angle));
    Frame::new(
        Point3::new(c * o[0] - s * o[1], s * o[0] + c * o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap()
}

/// The box from `min` to `max`, turned by `angle` about the z axis through the origin.
fn boxed(min: [f64; 3], max: [f64; 3], angle: f64) -> Brep {
    let size = [
        mm(max[0] - min[0]),
        mm(max[1] - min[1]),
        mm(max[2] - min[2]),
    ];
    block(&turned(min, angle), size, &doc()).unwrap().body
}

/// The verdict at `tol`: `Some(true)` meets, `Some(false)` apart, `None` undecided.
fn meets(a: &Brep, b: &Brep, tol: f64) -> Option<bool> {
    contact(
        a,
        b,
        Aim::Against(tol),
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap()
    .meets(tol)
}

/// SolidCraft's `body_contact_distinguishes_a_clear_bore_from_touching_and_overlap`: a
/// 60 x 40 x 5 plate with a bore of radius 3.3, a pin of radius 3 down the bore (0.3
/// clearance), a block on the plate's top, one lifted 0.02 off it, one sunk through a
/// corner, one far off. The reach is SolidCraft's for the plate, 0.0145: both gaps are past it.
#[test]
fn a_clear_bore_a_lifted_block_and_a_far_one_do_not_meet_the_plate_a_touching_or_sunk_one_does() {
    let p = Point2::new;
    let rect = vec![
        Segment::line(p(0.0, 0.0), p(60.0, 0.0)),
        Segment::line(p(60.0, 0.0), p(60.0, 40.0)),
        Segment::line(p(60.0, 40.0), p(0.0, 40.0)),
        Segment::line(p(0.0, 40.0), p(0.0, 0.0)),
    ];
    let bore = vec![Segment::circle(p(30.0, 20.0), 3.3, Sense::Forward)];
    let region = Region::new(rect, vec![bore], doc().resolution()).unwrap();
    let plate = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc())
        .unwrap()
        .body;
    let pin = cylinder(&turned([30.0, 20.0, -4.0], 0.0), mm(3.0), mm(13.0), &doc())
        .unwrap()
        .body;
    let touching = boxed([0.0, 0.0, 5.0], [10.0, 10.0, 15.0], 0.0);
    let above = boxed([12.0, 0.0, 5.02], [22.0, 10.0, 15.02], 0.0);
    let sunk = boxed([50.0, 30.0, -2.0], [60.0, 40.0, 8.0], 0.0);
    let far = boxed([200.0, 0.0, 0.0], [210.0, 10.0, 10.0], 0.0);
    let reach = 0.0145;
    for (what, a, b, want) in [
        ("pin in the bore", &plate, &pin, false),
        ("block on the top", &plate, &touching, true),
        ("block lifted 0.02", &plate, &above, false),
        ("block sunk", &plate, &sunk, true),
        ("block far off", &plate, &far, false),
        ("two blocks 2 apart", &touching, &above, false),
    ] {
        assert_eq!(meets(a, b, reach), Some(want), "{what}");
        assert_eq!(meets(b, a, reach), Some(want), "{what}, swapped");
    }
}

/// SolidCraft's `body_contact_uses_the_distance_across_a_diagonal_gap`: two 10 x 10 x 20
/// blocks corner to corner, the second moved by `d` along x and y, so their vertical edges are
/// `d sqrt 2` apart (0.00424 and 0.00636 for d = 0.003 and 0.0045), square or turned by 0.6
/// rad. At a reach of 0.0049 (SolidCraft's at no turn) the first meets and the second does not:
/// the gap is the diagonal distance, not the offset along an axis.
#[test]
fn blocks_corner_to_corner_meet_by_the_diagonal_distance_between_their_edges() {
    let reach = 0.0049;
    for angle in [0.0, 0.6] {
        let a = boxed([0.0; 3], [10.0, 10.0, 20.0], angle);
        for (d, want) in [(0.003, true), (0.0045, false)] {
            let o = 10.0 + d;
            let b = boxed([o, o, 0.0], [o + 10.0, o + 10.0, 20.0], angle);
            assert_eq!(
                meets(&a, &b, reach),
                Some(want),
                "offset {d} at {angle} rad"
            );
            assert_eq!(
                meets(&b, &a, reach),
                Some(want),
                "swapped, {d} at {angle} rad"
            );
        }
    }
}

/// The containment half of SolidCraft's
/// `body_contact_checks_every_material_region_for_containment`: a block 2 inside a 10 cube on
/// every side meets it, though neither boundary crosses the other, square or turned. (The
/// SolidCraft test also joins the inner block with a far one into one two-region body; the
/// verdict asked of each region is this one.)
#[test]
fn a_block_held_inside_another_meets_it_by_its_interior() {
    for angle in [0.0, 0.6] {
        let outer = boxed([0.0; 3], [10.0; 3], angle);
        let inner = boxed([2.0; 3], [8.0; 3], angle);
        for (a, b) in [(&outer, &inner), (&inner, &outer)] {
            let c = contact(
                a,
                b,
                Aim::Against(1e-3),
                &mut Budget::new(1_000_000),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(c.interiors, Interiors::Overlap, "{c:?} at {angle}");
            assert_eq!(c.meets(1e-3), Some(true), "{c:?} at {angle}");
        }
    }
}

/// SolidCraft's `body_contact_propagates_the_stop_token`: a search asked to stop says so,
/// and the same query unstopped finds the overlapping blocks meeting.
#[test]
fn a_stopped_contact_search_says_it_stopped() {
    let a = boxed([0.0; 3], [10.0; 3], 0.0);
    let b = boxed([8.0, 0.0, 0.0], [18.0, 10.0, 10.0], 0.0);
    let stop = Stop::new();
    stop.set();
    match contact(
        &a,
        &b,
        Aim::Against(1e-3),
        &mut Budget::new(1_000_000),
        &stop,
    ) {
        Err(ContactError::Short {
            why: Short::Stopped,
            ..
        }) => {}
        other => panic!("{other:?}"),
    }
    assert_eq!(meets(&a, &b, 1e-3), Some(true));
}
