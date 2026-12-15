// Written for solidcorex. Apache-2.0.
//! A ball inscribed in a cone within the resolution (PF3112): a 45-degree frustum about z
//! (base radius 12 at z = 0, top radius 2 at z = 10) and a cone to its apex (base 10, height
//! 10), less a ball on their axis at z = 5 of the inscribed radius (`7 / sqrt 2`, `5 / sqrt 2`)
//! plus `dr`. Under the 1e-5 resolution.
//!
//! A ball larger by `dr` crosses the wall in two circles `2 sqrt(2 r dr)`-ish apart along it,
//! a band of the ball outside the cone between them: the shell less the ball falls into two
//! pieces. scx read the line into the ball's circle no deeper than the tolerance as one touch
//! and built the two pieces joined along it, Full-dirty (`VertexNotManifold`,
//! `EdgesWithinCoincidence`). The pin intersects the cone's boundary line with the ball's
//! great circle with no contact tolerance (`Sphere::intersect_with_cone`): two circles, two
//! pieces, valid. A ball smaller by `dr` (or exactly inscribed) touches the wall along one
//! circle, a wall under the resolution pinched to an edge of four fins (PF3319): scx refused
//! it `ThinnerThanResolution` (its spread along a circle was unbounded) and, once built, left
//! the four-fin circle's order undecided (a ball's collapsed pole edge stopped the tie
//! reading). The pin builds it valid at the cone's volume less the ball's.
//!
//! Volumes: the pin's answers where the ball stands out (1e-9 relative, the pin's to 13
//! digits); the closed form `V_cone - V_ball` where it is inside.
//!
//! Not covered: a ball a hair off the axis (the pin builds 1e-6..1e-5 off valid; scx builds it
//! Full-dirty or refuses it) and a wall exactly the resolution thick (`dr = -1e-5`, refused as
//! at the resolution; the pin pinches it).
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
use scx_testkit::bodies::made::{cone, sphere};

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

/// The frustum (`apex` false) or the apex cone less the ball `dr` past inscribed: Full-clean
/// at `want` (`None`: the closed form, the ball wholly inside, its wall pinched to a circle
/// of four fins).
fn less_ball(apex: bool, dr: f64, want: Option<f64>) {
    let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
    let (radii, inscribed) = if apex {
        ([10.0, 0.0], 5.0)
    } else {
        ([12.0, 2.0], 7.0)
    };
    let shell = cone(
        &frame(Point3::ORIGIN),
        radii.map(Length::from_mm),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body;
    let r = inscribed / 2f64.sqrt() + dr;
    let ball = sphere(&frame(Point3::new(0.0, 0.0, 5.0)), Length::from_mm(r), &doc)
        .unwrap()
        .body;
    let [b, t] = radii;
    let closed = PI * 10.0 / 3.0 * (b * b + b * t + t * t) - 4.0 / 3.0 * PI * r * r * r;
    let pinched = want.is_none();
    let want = want.unwrap_or(closed);
    let tag = format!("apex {apex} dr {dr:e}");
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&shell, &ball, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{tag}: {}", e.name()));
    let body = &done.body;
    let contacts = if pinched {
        Contacts::Radial
    } else {
        Contacts::Refused
    };
    scx_check::contract(body, &mut cx, contacts)
        .unwrap_or_else(|e| panic!("{tag}: contract {e:?}"));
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

#[test]
fn a_cone_less_a_ball_a_hair_past_inscribed_falls_in_two() {
    for (apex, dr, pin) in [
        (false, 1e-7, 1293.2101413440166),
        (false, 1e-6, 1293.2098643448217),
        (false, 3e-6, 1293.2092489792835),
        (false, 1e-5, 1293.2070962790735),
        (true, 3e-6, 862.0769578234241),
    ] {
        less_ball(apex, dr, Some(pin));
    }
}

#[test]
fn a_cone_less_a_ball_a_hair_inside_keeps_its_wall_pinched_to_a_circle() {
    // The pin: 1293.2104800047255, 1293.2110957563884, 1293.2101721287083, 862.0779000118307.
    for (apex, dr) in [(false, -1e-6), (false, -3e-6), (false, 0.0), (true, -3e-6)] {
        less_ball(apex, dr, None);
    }
}
