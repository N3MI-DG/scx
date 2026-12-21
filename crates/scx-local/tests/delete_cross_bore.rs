// Written for solidcorex. Apache-2.0.
//! `delete_faces` of a bore another hole crosses: a block 60 x 40 x 20
//! less a bore r 4 along z through (30, 20) and a hole r 2 along x through y = 20, z = 10. The
//! bore's wall has two whole loops (its rims on the top and the bottom) and two mouths (where
//! the cross hole runs through it), both of the cross hole's wall, one surface. Deleted, the
//! top and bottom close over the rims and the cross hole's wall runs on through where the bore
//! was: the block less the cross hole alone, `60 40 20 - pi 2^2 60`, one shell, the cross
//! hole's wall one face.
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common;

use core::f64::consts::PI;
use std::collections::BTreeMap;

use common::{class, mm, rel, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, delete_faces, delete_faces_within};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The block less the bore and the cross hole, along x through y 20, z 10.
fn crossed() -> Brep {
    crossed_by([-1.0, 20.0, 10.0], Vec3::X, 2.0)
}

/// The block less the bore and a hole of radius `r` from `from` along `dir`.
fn crossed_by(from: [f64; 3], dir: Vec3, r: f64) -> Brep {
    let at =
        |o: [f64; 3], z: Vec3, x: Vec3| Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
    let block = with_cx(|cx| scx_make::block(&Frame::WORLD, [60.0, 40.0, 20.0].map(mm), cx))
        .unwrap()
        .body;
    let bore = with_cx(|cx| {
        scx_make::cylinder(
            &at([30.0, 20.0, -1.0], Vec3::Z, Vec3::X),
            mm(4.0),
            mm(22.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let cross = with_cx(|cx| scx_make::cylinder(&at(from, dir, Vec3::Y), mm(r), mm(70.0), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&block, &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&b, &cross, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn radius_of(b: &Brep, f: FaceId) -> Option<f64> {
    match b.face(f)?.surface() {
        Surface::Cylinder(c) => Some(c.radius().mm()),
        _ => None,
    }
}

#[test]
fn a_bore_a_hole_crosses_deletes_to_the_block_less_the_hole() {
    let b = crossed();
    let bore: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| radius_of(&b, f).is_some_and(|r| (r - 4.0).abs() < 1e-9))
        .collect();
    assert!(!bore.is_empty());
    let out = with_cx(|cx| delete_faces(&b, &bore, cx))
        .unwrap_or_else(|e| panic!("{e}"))
        .body;
    let want = 60.0 * 40.0 * 20.0 - PI * 4.0 * 60.0;
    let v = vol(&out);
    assert!(rel(v, want) <= 1e-9, "{v} != {want}");
    assert_eq!(class(&out), Class::Solid);
    let walls = out
        .faces()
        .filter(|f| radius_of(&out, f.id()).is_some())
        .count();
    assert_eq!(walls, 1, "the cross hole's wall is one face");
    assert_eq!(out.faces().count(), 7);
}

/// The faces of the cylinder of radius `r`.
fn walls(b: &Brep, r: f64) -> Vec<FaceId> {
    b.faces()
        .map(scx_brep::Face::id)
        .filter(|&f| radius_of(b, f).is_some_and(|x| (x - r).abs() < 1e-9))
        .collect()
}

/// Each face of the cross hole's wall grows at most its reach: together they must cover the
/// longest gap along a ruling, the bore's chord. That is the bore's 8 where a ruling meets its
/// axis; `2 sqrt(4^2 - 1.5^2)` where the nearest ruling passes 1.5 off it (a hole r 1, 2.5
/// off); and 8 over the sine of the angle between the axes where they are not square.
#[test]
fn a_crossed_bore_deletes_within_a_reach_that_covers_the_gap() {
    let lean = Vec3::new(60.0 / 61.0, 0.0, 11.0 / 61.0);
    for (from, dir, r, gap) in [
        ([-1.0, 20.0, 10.0], Vec3::X, 2.0, 8.0),
        (
            [-1.0, 22.5, 10.0],
            Vec3::X,
            1.0,
            2.0 * scx_num::fmath::sqrt(13.75),
        ),
        ([-1.0, 20.0, 4.3], lean, 2.0, 8.0 * 61.0 / 60.0),
    ] {
        let b = crossed_by(from, dir, r);
        let (bore, hole) = (walls(&b, 4.0), walls(&b, r));
        let [f, g] = hole[..] else { panic!("{hole:?}") };
        let within = |given: &[(FaceId, f64)]| {
            let reach: BTreeMap<_, _> = given.iter().map(|&(f, l)| (f, mm(l))).collect();
            with_cx(|cx| delete_faces_within(&b, &bore, &reach, cx))
        };
        let plain = vol(&with_cx(|cx| delete_faces(&b, &bore, cx)).unwrap().body);
        for given in [[0.1, 0.1], [0.5 * gap - 0.01; 2], [0.1, gap - 0.2]] {
            let err = within(&[(f, given[0]), (g, given[1])]).unwrap_err();
            let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
                supports,
                ..
            })) = err
            else {
                panic!("{err:?}");
            };
            let enough: Vec<_> = supports
                .iter()
                .map(|s| (s.face, s.sufficient.mm()))
                .collect();
            let sum: f64 = enough.iter().map(|s| s.1).sum();
            assert!((sum - gap).abs() < 1e-9, "{sum} != {gap}");
            // The reach reported is enough.
            assert!(rel(vol(&within(&enough).unwrap().body), plain) <= 1e-12);
        }
        // One face with no reach grows without bound and closes the gap alone.
        assert!(rel(vol(&within(&[(f, 0.1)]).unwrap().body), plain) <= 1e-12);
    }
}
