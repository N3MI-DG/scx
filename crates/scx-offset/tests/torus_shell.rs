// Written for solidcorex. Apache-2.0.
//! Rows PF5781 and PF5782 (a user's torus-and-ball part, reduced to plain values): a ring
//! torus about z (major 10, minor 9) united with the ball of radius 10 at its centre meets it
//! in two sharp concave valleys (rho 5.95, z +-8.0372570). Shelled 2 inward, each valley's
//! walls (the tube of minor 7, the ball of radius 8) meet in a sharp cavity ridge (rho 5.75,
//! z +-5.5621433). The tube is the torus's own whole tube, so its offset continues on the
//! torus of minor 7 past its face's end to the ridge, as the pin's does (a side where the
//! surface closes is never extended): never Ruled, as a round's partial tube is (row PF5101).
//! The part is a solid of revolution, so the shell is the revolved 2D erosion of its meridian
//! section; a half cut through the axis and opened there is half of it.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_brep::op::Scratch;
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, sin};
use scx_surface::Surface;

use crate::sc_b11::{block, cut, fillet, shelled, solid_shells, sound, sphere, torus, union, vol};

/// The closed forms below are given to 1e-6; the volume is integrated to 1e-12 relative.
const CLOSE: f64 = 1e-6;

/// The bottom valley, where the round goes.
const LOW: [f64; 3] = [-5.95, 0.0, -8.037_256_994_771_287];
/// The top valley.
const HIGH: [f64; 3] = [-5.95, 0.0, 8.037_256_994_771_287];
/// A point of the section face of the half `x <= 0`.
const SECTION: [f64; 3] = [0.0, -8.141_016, 0.093_398];

fn part() -> Brep {
    union(&torus([0.0; 3], 10.0, 9.0), &sphere([0.0; 3], 10.0))
}

/// The half `x <= 0`, as a split by the plane `x = 0` keeps it.
fn half(b: &Brep) -> Brep {
    cut(b, &block([0.0, -30.0, -30.0], [30.0, 60.0, 60.0]))
}

fn area(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            face_area(
                f,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

fn close(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= CLOSE, "{what}: {got} against {want}");
}

/// The area of the torus (major `big`, minor `r`) and the ball of radius `s` about its centre
/// that lies outside the other: the tube's band round its outside between the circles where
/// they meet (`2 pi r (big a + r (sin a - sin -a))` for the half-angle `a` about the tube's
/// centre), and the ball's two caps beyond them (`2 pi s h` each).
fn ring_and_ball_area(big: f64, r: f64, s: f64) -> f64 {
    let rho = (s * s - r * r + big * big) / (2.0 * big);
    let z = (s * s - rho * rho).sqrt();
    let a = atan2(z, rho - big);
    2.0 * PI * r * (big * 2.0 * a + 2.0 * r * sin(a)) + 2.0 * (2.0 * PI * s * (s - z))
}

/// PF5781: the closed shell 2 inward is the part less the union of the torus of minor 7 and
/// the ball of radius 8: `16603.948787 - 10474.825208` (the pin builds the same, area
/// 6150.096). Before the fix the tube's offset ran on straight past its face's end, and each
/// ridge came out at rho 5.661, z 5.652, off the tube of minor 7: 2.0300 short per ridge.
#[test]
fn a_torus_and_ball_shelled_closed_meet_in_sharp_ridges_on_the_tube() {
    let b = part();
    close(vol(&b), 16_603.948_787, "the part");
    let s = shelled(&b, &[], 2.0).unwrap();
    sound("closed shell", &s);
    assert_eq!(solid_shells(&s), 2, "the skin and the cavity");
    close(vol(&s), 16_603.948_787 - 10_474.825_208, "closed shell");
    let want = ring_and_ball_area(10.0, 9.0, 10.0) + ring_and_ball_area(10.0, 7.0, 8.0);
    assert!(
        (area(&s) - want).abs() <= 1e-9 * want,
        "{} against {want}",
        area(&s)
    );
    assert!((want - 6150.096).abs() < 5e-4, "the pin's area: {want}");
    // the cavity's tube is the exact torus of minor 7
    assert!(
        s.faces().any(
            |f| matches!(f.surface(), Surface::Torus(t) if (t.minor().mm() - 7.0).abs() < 1e-12)
        )
    );
}

/// PF5781 with the bottom valley rounded 2: one sharp ridge left, `6103.405470` (pin same).
#[test]
fn a_torus_and_ball_one_valley_rounded_shelled_closed() {
    let b = fillet(&part(), &[LOW], 2.0);
    close(vol(&b), 16_610.046_278, "the rounded part");
    let s = shelled(&b, &[], 2.0).unwrap();
    sound("closed shell", &s);
    close(vol(&s), 6_103.405_470, "closed shell");
}

/// PF5782: the half `x <= 0` with the bottom valley rounded 2, shelled 2 inward open at its
/// section: `(16610.046278 - 10506.640808) / 2`, 9 faces (pin same). It was refused
/// (`TopologyChanges`) where the top ridge crosses the section, as the half's torus face, a
/// new face of the cut, had lost the whole tube it was made over and its offset ran on
/// straight. The cut's face keeps it now.
#[test]
fn a_torus_and_ball_half_one_valley_rounded_shells_open() {
    let b = half(&fillet(&part(), &[LOW], 2.0));
    let tube = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(t) if (t.major().mm() - 10.0).abs() < 1e-12))
        .unwrap();
    let made = tube.record().made_box().unwrap();
    assert!(
        made.y_max() - made.y_min() >= 1.0,
        "the whole tube: {made:?}"
    );
    let s = shelled(&b, &[SECTION], 2.0).unwrap();
    sound("open half", &s);
    close(vol(&s), 3_051.702_735, "open half");
    assert_eq!(s.faces().count(), 9);
}

/// The controls of PF5782: both valleys sharp (`3064.561789`) and both rounded 2
/// (`3038.843681`), each the pin's too.
#[test]
fn a_torus_and_ball_half_sharp_or_both_rounded_shells_open() {
    for (name, b, want) in [
        ("sharp", half(&part()), 3_064.561_789),
        (
            "both rounded",
            half(&fillet(&part(), &[LOW, HIGH], 2.0)),
            3_038.843_681,
        ),
    ] {
        let s = shelled(&b, &[SECTION], 2.0).unwrap();
        sound(name, &s);
        close(vol(&s), want, name);
    }
}

/// The face the half's cut made of the torus keeps no box it was not made over: a round's
/// tube, made by the blend, keeps its own region only, so it still runs on straight past its
/// tube's end (row PF5101).
#[test]
fn a_rounds_tube_cut_in_half_keeps_its_own_region() {
    let b = half(&fillet(&part(), &[LOW], 2.0));
    let round = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(t) if (t.minor().mm() - 2.0).abs() < 1e-12))
        .unwrap();
    let made = round.record().made_box().unwrap();
    assert!(
        made.y_max() - made.y_min() < 0.5,
        "the round's own tube: {made:?}"
    );
}
