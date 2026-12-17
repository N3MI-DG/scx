// Written for solidcorex. Apache-2.0.
//! Contact cases that moved between pins 5f720d856c and 8bab5bcad1 (#33048, "decide whether
//! bodies meet from exact geometry"):
//!
//! - the pin's `contact_parallel_box_faces_close_the_lower_bound_before_one_thousand_pairs`:
//!   two 10 mm cubes whose facing sides are 0.005 apart, so the least boundary distance is
//!   exactly 0.005. Against the contact gap 0.00346 (SolidCraft's 2 x 1e-4 x the pair's size,
//!   17.32) they do not meet; the bracket closes on 0.005, well inside a few thousand units of work;
//! - SolidCraft's `meets_rejects_apart_bodies_without_meshing` (the same pair, decided on the
//!   exact faces);
//! - SolidCraft's `exact_tangent_balls_meet_without_reference_meshes`: two balls of radius 5,
//!   centres (0, 0, 0) and (6, 8, 0), are tangent (6^2 + 8^2 = (5 + 5)^2), so they meet at
//!   any tolerance, with interiors disjoint.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::{Interiors, contact};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Aim;
use scx_testkit::bodies::made::{block, sphere};

fn cube(x: f64) -> Brep {
    let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let m = Length::from_mm(10.0);
    block(&f, [m, m, m], &Document::default()).unwrap().body
}

fn ball(x: f64, y: f64) -> Brep {
    let f = Frame::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    sphere(&f, Length::from_mm(5.0), &Document::default())
        .unwrap()
        .body
}

#[test]
fn parallel_box_faces_close_the_lower_bound_on_their_gap() {
    let (a, b) = (cube(0.0), cube(10.005));
    let gap = 10.005 - 10.0;
    let mut budget = Budget::new(1_000_000);
    let c = contact(&a, &b, Aim::Against(0.00346), &mut budget, &Stop::new()).unwrap();
    // scx_bodyq contact_tangent's `MOST` (the pin's bound: under a thousand box pairs)
    assert!(budget.used() < 10_000, "{} units: {c:?}", budget.used());
    assert_eq!(c.meets(0.00346), Some(false), "{c:?}");
    assert!(c.closest.gap.lower() > 0.00346, "{c:?}");
    assert!(c.closest.gap.lower() <= gap + 1e-12, "{c:?}");
    let mut budget = Budget::new(1_000_000);
    let c = contact(&a, &b, Aim::Width(1e-9), &mut budget, &Stop::new()).unwrap();
    assert!((c.closest.gap.lower() - gap).abs() <= 1e-9, "{c:?}");
    assert!((c.closest.gap.upper() - gap).abs() <= 1e-9, "{c:?}");
    assert_eq!(c.interiors, Interiors::Disjoint);
}

#[test]
fn tangent_balls_meet_on_their_exact_faces() {
    let (a, b) = (ball(0.0, 0.0), ball(6.0, 8.0));
    for aim in [Aim::Against(1e-9), Aim::Width(1e-9)] {
        let c = contact(&a, &b, aim, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(c.closest.gap.lower() <= 1e-9, "{aim:?}: {c:?}");
        assert_ne!(c.interiors, Interiors::Overlap, "{aim:?}");
    }
    let c = contact(
        &a,
        &b,
        Aim::Width(1e-9),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(c.meets(1e-6), Some(true), "{c:?}");
}
