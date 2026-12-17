// Written for solidcorex. Apache-2.0.
//! SolidCraft's #32816 `a_coil_of_120_turns_is_cut_from_a_cylinder` (issue #32635), its kernel
//! half: a groove of 120 turns coiled round a plain cylinder is cut. The groove meets the
//! cylinder in hundreds of short curves, one march with hundreds of seeds; a bound on the steps
//! of all of a march's walks together, fixed for a few dozen seeds, stopped it (the pin's
//! `START_POINTS_PER_TRACE_BUDGET`, scx-ssi `march.rs` `SEEDS_PER_MARCH_BOUND`).
//!
//! The volume cut is known without building anything. The section is a circle of radius 1.5
//! whose centre is on the cylinder's wall (radius 8), carried round the axis by a screw, which
//! sweeps 2 pi times the section's first moment about the axis for each turn, whatever the
//! pitch. Inside the cylinder is the half of the circle nearer the axis: area pi 1.5^2 / 2, its
//! centroid 4 x 1.5 / (3 pi) inside the wall, so 2 pi (pi 1.5^2 / 2) (8 - 2 / pi) a turn. The
//! coil starts at the cylinder's end (y = 0) and runs into it at 5 a turn, so the half of the
//! section beyond its centre is outside the cylinder until the turn has carried it in: a point
//! a above the centre for the first 2 pi a / 5 of the turn, (2 pi / 5) (8 x 1.5^3 / 3 -
//! 1.5^4 / 8) not cut. The other end is 200 inside the cylinder. SolidCraft's figure:
//! 19611.3710.
//!
//! The cylinder meets the coil's wall, a screw of a circle about the cylinder's own axis, in
//! helices at the circle's two crossings of the radius 8 (y = 0 and y = 3 a turn on), read in
//! closed form (row PF5320, scx-ssi `screw::quadratic_crossings`) under every mode. The check
//! at [`Scope::Full`] lists nothing; whether the coil's own faces pass through each other it may
//! leave undecided (procedural pairs, PF3113's gap), so the tests ask the full check's list and
//! the [`Scope::Import`] check clean.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Screw, ScrewAxis, cylinder, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

/// The cylinder of radius 8 over y in [-800, 0] less the coil of `turns` turns, cut under
/// `proofs`: the volume cut.
fn coil_cut(turns: f64, proofs: Proofs) -> f64 {
    let doc = Document::default();
    // The cylinder of radius 8 from y = -800 to y = 0, about the y axis.
    let base = Frame::new(Point3::new(0.0, -800.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let rod = cylinder(
        &base,
        Length::from_mm(8.0),
        Length::from_mm(800.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // The meridian plane z = 0 with its y along -Y: the screw rises into the cylinder.
    let meridian = Frame::new(Point3::ORIGIN, -Vec3::Z, Vec3::X).unwrap();
    let section = Region::new(
        vec![Segment::circle(Point2::new(8.0, 0.0), 1.5, Sense::Forward)],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let motion = Screw {
        pitch: 5.0,
        turns,
        law: vec![],
    };
    let coil = screw(
        &section,
        &meridian,
        ScrewAxis::of(&meridian),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let whole = volume(&rod);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new().with_proofs(proofs);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cut = boolean(&rod, &coil, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    // The coil's own procedural face pairs may stay undecided at Full (PF3113).
    let full = scx_check::check(&cut, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(full.list.is_empty(), "{:?}", full.list);
    assert_eq!(full.class, Class::Solid);
    let import = scx_check::check(&cut, &mut PlainCx::new().cx(&doc), Scope::Import).unwrap();
    assert!(import.is_clean(), "{import:?}");
    whole - volume(&cut)
}

/// The volume `turns` turns of the coil cut: 2 pi (pi 1.5^2 / 2) (8 - 2 / pi) a turn, less
/// (2 pi / 5) (8 x 1.5^3 / 3 - 1.5^4 / 8) at the cylinder's end.
fn coil_volume(turns: f64) -> f64 {
    let a_turn = 2.0 * PI * (PI * 1.5 * 1.5 / 2.0) * (8.0 - 2.0 / PI);
    let not_cut = 2.0 * PI / 5.0 * (8.0 * 3.375 / 3.0 - 5.0625 / 8.0);
    turns * a_turn - not_cut
}

#[test]
fn a_coil_of_120_turns_is_cut_from_a_cylinder() {
    let want = coil_volume(120.0);
    assert!((want - 19611.3710).abs() < 1e-3, "{want}");
    let got = coil_cut(120.0, Proofs::Prove);
    assert!((got - want).abs() <= 1e-5 * want, "{got} against {want}");
}

/// The minimal case: two turns, 2 x 163.5157 - 10.5145 = 316.5169 cut, the same under both
/// modes.
#[test]
fn a_coil_of_two_turns_is_cut_alike_in_both_modes() {
    let want = coil_volume(2.0);
    assert!((want - 316.5169).abs() < 1e-3, "{want}");
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let got = coil_cut(2.0, proofs);
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "{proofs:?}: {got} against {want}"
        );
    }
}
