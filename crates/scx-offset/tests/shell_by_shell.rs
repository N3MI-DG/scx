// Written for solidcorex. Apache-2.0.
//! A solid with closed cavities shelled inward, shell by shell (the pin's
//! `by_shell::shell_by_shell`, solidcraft#32524, pin #32578, row `PF4579`): the outer shell's
//! solid shelled alone, a skin of the wall round each cavity as far as that solid reaches,
//! and every cavity empty. scx refused these (`ShellWhy::Shells`) before.
//!
//! The SolidCraft cases of `shell_keeps_a_closed_cavity_of_the_body_empty` in plain values:
//! the block [-20, 20] x [-20, 20] x [0, 20] (32000) with a cavity cut out, each volume
//! derived in closed form below. A filled cavity would add the cavity's volume (9000 for the
//! box), so the volume tells an empty cavity from a filled one.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

fn frame(at: [f64; 3]) -> Frame {
    Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap()
}

/// The block [-20, 20] x [-20, 20] x [0, 20] and its top face.
fn block() -> (Brep, FaceId) {
    let m =
        with_cx(|cx| scx_make::block(&frame([-20.0, -20.0, 0.0]), [40.0, 40.0, 20.0].map(mm), cx))
            .unwrap();
    (m.body, m.faces.top)
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn cuboid(at: [f64; 3], size: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&frame(at), size.map(mm), cx))
        .unwrap()
        .body
}

/// `b` shelled by a wall `wall` inward, `open` open: the volume, the check and a second run's
/// bytes held, the result returned.
fn shelled(b: &Brep, open: &[FaceId], wall: f64, want: f64, what: &str) -> Brep {
    let run = || {
        with_cx(|cx| shell(b, open, mm(-wall), Join::Extend, cx))
            .unwrap()
            .body
    };
    let s = run();
    let got = vol(&s);
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} vs {want}");
    let class = with_cx(|cx| scx_check::check(&s, cx, Scope::Import))
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid, "{what}");
    assert_eq!(
        scx_record::encode(&s).unwrap(),
        scx_record::encode(&run()).unwrap(),
        "{what}"
    );
    s
}

/// The box cavity [-15, 15]^2 x [5, 15] (9000), 5 round it; the body 23000.
/// - wall 1, closed: the outer wall 32000 - 38 * 38 * 18 = 6008, and the skin, the cavity
///   grown by 1 (32 x 32 x 12) less the cavity, 12288 - 9000 = 3288: 9296.
/// - wall 1, top open: the outer wall 32000 - 38 * 38 * 19 = 4564, with the skin 7852.
/// - wall 3, top open: the skin (36 x 36 x 16, z 2 to 18) and the outer solid's hollow
///   (34 x 34, z 3 to 20) overlap; what is taken out is the hollow less the skin's reach,
///   34 x 34 x 2 (z 18 to 20): 23000 - 2312 = 20688.
#[test]
fn a_block_with_a_box_cavity_shells_shell_by_shell() {
    let (b, top) = block();
    let b = minus(&b, &cuboid([-15.0, -15.0, 5.0], [30.0, 30.0, 10.0]));
    assert!((vol(&b) - 23000.0).abs() < 1e-9 * 23000.0);
    assert!(b.face(top).is_some());
    // Faces as the pin's (pin probe, 12-17): the outer wall's 12 or 11, the skin's 6 and the
    // cavity's 6; at wall 3 the skin's top, the hollow's floor and sides are gone into one
    // another, 11 + 6 (the skin's sides and bottom continue the cavity's walls).
    for (wall, open, want, faces) in [
        (1.0, &[][..], 9296.0, 24),
        (1.0, &[top][..], 7852.0, 23),
        (3.0, &[top][..], 20688.0, 17),
    ] {
        let s = shelled(
            &b,
            open,
            wall,
            want,
            &format!("wall {wall} open {}", open.len()),
        );
        assert_eq!(s.faces().len(), faces, "wall {wall} open {}", open.len());
    }
}

/// Two cavities 1 apart, [-15, -0.5] and [0.5, 15] x [-15, 15] x [5, 15] (each 4350), wall
/// 1.5 with no face open. The skin of each reaches 0.5 into the other, and both stay empty
/// (every cavity is taken out after every skin is there). The outer wall 32000 - 37 * 37 * 17
/// = 8727; the two skins fill 33 x 33 x 13 = 14157 less the cavities' 8700, 5457, clear of the
/// wall: 14184.
#[test]
fn two_cavities_nearer_than_the_wall_both_stay_empty() {
    let (mut b, _) = block();
    for x in [-15.0, 0.5] {
        b = minus(&b, &cuboid([x, -15.0, 5.0], [14.5, 30.0, 10.0]));
    }
    let s = shelled(&b, &[], 1.5, 14184.0, "two cavities");
    // The outer wall's 12, the two skins' outside as one box's 6, and the cavities' 12 (the
    // pin's 30).
    assert_eq!(s.faces().len(), 30);
}

/// A ball cavity of radius 3 at (0, 0, 10), wall 1, top open: the outer wall 4564 and a skin
/// 4 pi / 3 (4^3 - 3^3).
#[test]
fn a_ball_cavity_keeps_a_spherical_skin() {
    let (b, top) = block();
    let ball = with_cx(|cx| scx_make::sphere(&frame([0.0, 0.0, 10.0]), mm(3.0), cx))
        .unwrap()
        .body;
    let b = minus(&b, &ball);
    let want = 4564.0 + 4.0 * PI / 3.0 * (64.0 - 27.0);
    shelled(&b, &[top], 1.0, want, "ball cavity");
}
