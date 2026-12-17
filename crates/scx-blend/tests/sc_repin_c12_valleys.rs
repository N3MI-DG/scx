// Written for solidcorex. Apache-2.0.
//! The pin's #33593 (solidcraft#33159) `a_round_builds_at_the_crossing_of_spherical_valleys`:
//! four square spherical caps, each the ball R 30 about (x, y, -20) within the box 20 x 20 x 20
//! about (x, y) from z = 0, joined at their sides. The valleys meet at one vertex over (10, 10);
//! the pin splits each arm at a meridian and picks all eight pieces; the same eight picks name
//! scx's valley edges, rounded 1.
//!
//! **Truth.** The corner ball touches the four caps from outside: its centre lies on their R 31
//! offsets, which meet above the crossing at (10, 10, sqrt(31^2 - 10^2 - 10^2) - 20). Its lowest
//! point, 1 below, lies on the rounded body's boundary; the points just above and below it lie
//! outside and inside. Each valley's round fills material: the body grows.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::{PointClass, classify_point};
use scx_brep::{Brep, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;

use crate::sc::{block, common, edge_at, frame, mm, round, sound, union, vol, with_cx};

fn cap(x: f64, y: f64) -> Brep {
    let f = frame([x, y, -20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let ball = with_cx(|cx| scx_make::sphere(&f, mm(30.0), cx).unwrap().body);
    common(&ball, &block([x - 10.0, y - 10.0, 0.0], [20.0; 3]))
}

fn class(b: &Brep, p: Point3) -> PointClass {
    classify_point(b, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn a_round_builds_at_the_crossing_of_spherical_valleys() {
    let row = |y: f64| union(&cap(0.0, y), &cap(20.0, y));
    let body = union(&row(0.0), &row(20.0));
    sound("body", &body);
    // at these stations the distance to either sphere's centre across xy is sqrt(125)
    let z = (30.0f64 * 30.0 - 125.0).sqrt() - 20.0;
    let mut edges: Vec<_> = [
        [10.0, -5.0, z],
        [10.0, 5.0, z],
        [10.0, 15.0, z],
        [10.0, 25.0, z],
        [-5.0, 10.0, z],
        [5.0, 10.0, z],
        [15.0, 10.0, z],
        [25.0, 10.0, z],
    ]
    .into_iter()
    .map(|p| edge_at(&body, p))
    .collect();
    edges.sort_unstable();
    edges.dedup();
    // the pin splits each arm at a meridian (eight pieces); scx's union keeps some whole
    assert!(edges.len() >= 4, "{edges:?}");
    let made = round(&body, &edges, 1.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("rounded", &made);
    assert_eq!(made.lumps().count(), 1);
    assert!(vol(&made) > vol(&body), "the rounds fill the valleys");
    // the pin (8bab5bcad1) adds 1.0460956863 to 14173.0404858732; its rounds and corner are
    // exact surfaces as scx's are, so the two agree well within the volume's own accuracy
    let added = vol(&made) - vol(&body);
    assert!((added - 1.046_095_686_3).abs() < 1e-4, "added {added}");
    let low = (31.0f64 * 31.0 - 200.0).sqrt() - 20.0 - 1.0;
    let at = |dz: f64| Point3::new(10.0, 10.0, low + dz);
    assert!(
        matches!(class(&made, at(0.0)), PointClass::On(_)),
        "{:?}",
        class(&made, at(0.0))
    );
    assert!(
        matches!(class(&made, at(1e-3)), PointClass::In(r) if r == RegionId::OUTSIDE),
        "{:?}",
        class(&made, at(1e-3))
    );
    assert!(
        matches!(class(&made, at(-1e-3)), PointClass::In(r) if r != RegionId::OUTSIDE),
        "{:?}",
        class(&made, at(-1e-3))
    );
}
