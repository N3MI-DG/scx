// Written for solidcorex. Apache-2.0.
//! A Boolean's shells take their sides from its operands (PF4800, part of PF4340): its finish
//! measures no volume to orient them, as the pin's Boolean measures none after it builds, and
//! the orientation check is the caller's. These tests are that caller for a chain of cuts
//! like the SolidCraft aircraft's (a curved skin cut again and again by small tools): after
//! each step the result is proved outward by the contract, and checking its orientation
//! whole (`finish_checking_all`, the check the finish no longer runs) agrees.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = if z.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn ball(o: [f64; 3], r: f64, doc: Document) -> Brep {
    sphere(&frame(o, [0.0, 0.0, 1.0]), Length::from_mm(r), &doc)
        .unwrap()
        .body
}

/// A rod of radius `r` from `o` along `z` for `h`.
fn rod(o: [f64; 3], z: [f64; 3], r: f64, h: f64, doc: Document) -> Brep {
    cylinder(&frame(o, z), Length::from_mm(r), Length::from_mm(h), &doc)
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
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

/// `a op b`, then the caller's checks of the result's sides: the contract proves it
/// outward, and the whole orientation check passes on it.
fn step(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Brep {
    let doc = &doc;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx).unwrap().body;
    scx_check::contract(
        &body,
        &mut PlainCx::new().cx(doc),
        scx_check::Contacts::Refused,
    )
    .unwrap();
    assert!(body.edit().finish_checking_all(doc).is_ok());
    body
}

/// A ball of radius 10 bored by six rods across its skin, one after another, then hollowed
/// by a ball inside (a cavity: a void shell whose faces are the tool's, turned) and joined
/// to a block apart from it (a second lump): every result's sides are the ones the operands
/// carried in, proved by the contract and by the whole check, and each cut takes volume.
#[test]
fn a_ball_cut_again_and_again_keeps_its_sides() {
    let doc = Document::default();
    let mut body = ball([0.0; 3], 10.0, doc);
    let mut last = volume(&body);
    let rods = [
        ([-12.0, 3.0, 0.0], [1.0, 0.0, 0.0]),
        ([0.0, -12.0, 4.0], [0.0, 1.0, 0.0]),
        ([2.0, -5.0, -12.0], [0.0, 0.0, 1.0]),
        ([-12.0, -6.0, 5.0], [1.0, 0.0, 0.0]),
        ([6.0, -12.0, -3.0], [0.0, 1.0, 0.0]),
        ([-4.0, 5.0, -12.0], [0.0, 0.0, 1.0]),
    ];
    for (o, z) in rods {
        let tool = rod(o, z, 1.5, 24.0, doc);
        body = step(&body, &tool, BooleanOp::Subtract, doc);
        let now = volume(&body);
        assert!(now > 0.0 && now < last, "{now} after {last}");
        last = now;
    }
    // A cavity: the ball inside lies clear of every bore.
    let cavity = ball([0.0, 0.0, 0.0], 1.0, doc);
    body = step(&body, &cavity, BooleanOp::Subtract, doc);
    let hollow = volume(&body);
    let inner = 4.0 / 3.0 * core::f64::consts::PI;
    assert!((last - hollow - inner).abs() < 1e-6 * last, "{hollow}");
    // A second lump, apart from the ball.
    let f = frame([20.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let cube = block(&f, [Length::from_mm(2.0); 3], &doc).unwrap().body;
    body = step(&body, &cube, BooleanOp::Union, doc);
    assert!((volume(&body) - hollow - 8.0).abs() < 1e-6 * hollow);
}
