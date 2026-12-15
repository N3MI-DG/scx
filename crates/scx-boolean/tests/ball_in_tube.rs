// Written for solidcorex. Apache-2.0.
//! A ball inscribed in a ring torus's tube (PF3109): the torus `R = 20, r = 5` about z, the
//! ball of radius 5 centred on the tube's centre circle at (20, 0, 0), moved off it by 5e-6
//! along x (in the circle's plane, square to it) or along y (along it). The ball lies inside the
//! tube and touches its wall along the tube's circle in the plane y = 0, within the resolution
//! (1e-5): the intersection is the ball, the union the torus.
//!
//! The touch circle cuts the ball's face into two halves that meet across the circle's two
//! halves, the ball's seam and the meridian opposite it. Joined again they cover the whole
//! sphere: the walk across every edge inside left no loop (`Defect(Build)`, face without a
//! loop). The opposite meridian, its two uses a period apart, stays as the merged face's
//! seam (`closes_whole`). The pin builds the intersection as one face (valid, the ball's
//! 523.598775598299 along y, 523.598775372 along x with two check findings) and the union
//! as the torus (9869.604401089).
//!
//! The difference is not covered here: the torus less the ball leaves a wall thinner than the
//! resolution along the circle, which scx refuses `ThinnerThanResolution`; the pin builds it
//! invalid along y and refuses it along x (`Status(1001)`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{sphere, torus};

fn frame(c: Point3) -> Frame {
    Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_ball_in_a_torus_tube_a_hair_off_its_centre_meets_it_as_the_ball() {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let ring = torus(
        &frame(Point3::ORIGIN),
        Length::from_mm(20.0),
        Length::from_mm(5.0),
        &doc,
    )
    .unwrap()
    .body;
    let ball_volume = 4.0 / 3.0 * PI * 125.0;
    let ring_volume = 2.0 * PI * PI * 20.0 * 25.0;
    for off in [Vec3::new(5e-6, 0.0, 0.0), Vec3::new(0.0, 5e-6, 0.0)] {
        let ball = sphere(
            &frame(Point3::new(20.0, 0.0, 0.0) + off),
            Length::from_mm(5.0),
            &doc,
        )
        .unwrap()
        .body;
        for (op, faces, want) in [
            (BooleanOp::Intersect, 1, ball_volume),
            (BooleanOp::Union, 1, ring_volume),
        ] {
            let tag = format!("{off:?} {op:?}");
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(&ring, &ball, op, &mut cx)
                .unwrap_or_else(|e| panic!("{tag}: {}", e.name()));
            let body = &done.body;
            assert_eq!(body.faces().len(), faces, "{tag}");
            scx_check::contract(body, &mut cx, Contacts::Refused)
                .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
            let found = scx_check::check(body, &mut cx, Scope::Full).unwrap();
            assert!(
                found.is_clean(),
                "{tag}: {:?} {:?}",
                found.list,
                found.undecided
            );
            // The result is one operand's face whole: its closed-form volume.
            let v = volume(body);
            assert!((v - want).abs() <= 1e-9, "{tag}: {v} against {want}");
        }
    }
}

/// PF3991: a ball exactly inscribed in a ring torus's tube (`R = 10, r = 3`, the ball of
/// radius 3, or 3e-9 smaller, centred on the tube's centre circle at angles 0, 0.7 and pi
/// about the axis), under the default resolution. The intersection is the ball and the union
/// the torus, one face each, Full-clean. Refused on main 12-14 ("a new loop needs a fitted
/// pcurve", "the result's draft did not close"); built since the merged face's seam is kept
/// (`closes_whole`, PF3109).
#[test]
fn a_ball_inscribed_in_a_torus_tube_meets_it_as_the_ball() {
    let doc = Document::default();
    let (big, r) = (10.0, 3.0);
    let ring = torus(
        &frame(Point3::ORIGIN),
        Length::from_mm(big),
        Length::from_mm(r),
        &doc,
    )
    .unwrap()
    .body;
    let ring_volume = 2.0 * PI * PI * big * r * r;
    for (at, dr) in [(0.7_f64, 0.0), (PI, 0.0), (0.0, 0.0), (0.7, -3e-9)] {
        let rs = r + dr;
        let ball = sphere(
            &frame(Point3::new(big * at.cos(), big * at.sin(), 0.0)),
            Length::from_mm(rs),
            &doc,
        )
        .unwrap()
        .body;
        for (op, want) in [
            (BooleanOp::Intersect, 4.0 / 3.0 * PI * rs * rs * rs),
            (BooleanOp::Union, ring_volume),
        ] {
            let tag = format!("at {at} dr {dr:e} {op:?}");
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(&ring, &ball, op, &mut cx)
                .unwrap_or_else(|e| panic!("{tag}: {}", e.name()));
            let body = &done.body;
            assert_eq!(body.faces().len(), 1, "{tag}");
            let found = scx_check::check(body, &mut cx, Scope::Full).unwrap();
            assert!(
                found.is_clean(),
                "{tag}: {:?} {:?}",
                found.list,
                found.undecided
            );
            let v = volume(body);
            assert!((v - want).abs() <= 1e-9 * want, "{tag}: {v} against {want}");
        }
    }
}
