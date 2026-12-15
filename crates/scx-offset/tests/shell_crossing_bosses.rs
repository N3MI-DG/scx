// Written for solidcorex. Apache-2.0.
//! PF4420 (SolidCraft's shell calls): two round bosses whose sides cross, standing on a
//! block, shelled closed. Where the wall parts the bosses' insets (radii less the wall, on the
//! same axes, missing each other or only touching), the edge where the sides cross has no
//! offset, and the shell is refused by name with the wall it must stay under, as the pin's
//! `BossInsetsPart` (solidcraft#18284, `thin_features::crossing_bosses`). Built from makers;
//! the pin's answers come from the same body written to STEP and shelled by solidcore.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, shell};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The block 40 x 30 x 10 (x -20..20, y -15..15) with two bosses of radius 5 and height 10 on
/// its top, their axes 8 apart along x: their sides cross, and `(5 + 5 - 8) / 2 = 1` is the
/// wall at which their insets just touch.
fn two_bosses() -> Brep {
    with_cx(|cx| {
        let at = Frame::new(Point3::new(-20.0, -15.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let size = [40.0, 30.0, 10.0].map(Length::from_mm);
        let block = scx_make::block(&at, size, cx).unwrap().body;
        let boss = |x: f64, cx: &mut Cx<'_>| {
            let f = Frame::new(Point3::new(x, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
            scx_make::cylinder(&f, Length::from_mm(5.0), Length::from_mm(10.0), cx)
                .unwrap()
                .body
        };
        let (a, b) = (boss(-4.0, cx), boss(4.0, cx));
        let bosses = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
        boolean(&block, &bosses, BooleanOp::Union, cx).unwrap().body
    })
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_wall_inside_the_crossing_still_shells() {
    let b = two_bosses();
    let done = with_cx(|cx| shell(&b, &[], Length::from_mm(-0.5), Join::Extend, cx)).unwrap();
    let n = [
        done.body.faces().count(),
        done.body.edges().count(),
        done.body.vertices().count(),
    ];
    // The pin's answer on the same body: 18 faces, 36 edges, 24 vertices.
    assert_eq!(n, [18, 36, 24]);
    let (got, pin) = (vol(&done.body), 2_065.508_833_782_151);
    assert!((got - pin).abs() < 1e-9 * pin, "{got} vs {pin}");
}

#[test]
fn a_wall_that_parts_two_crossing_bosses_insets_is_refused_by_name() {
    let b = two_bosses();
    // At 1 the insets of radius 4, 8 apart, touch; at 2 they miss. The pin refuses both,
    // "a wall must be thinner than 1".
    for t in [-1.0, -2.0] {
        match with_cx(|cx| shell(&b, &[], Length::from_mm(t), Join::Extend, cx)) {
            Err(OffsetError::BossInsetsPart { below, .. }) => {
                assert!((below.mm() - 1.0).abs() < 1e-12, "{t}: {below:?}");
            }
            other => panic!("{t}: {:?}", other.map(|d| d.body.faces().count())),
        }
    }
}
