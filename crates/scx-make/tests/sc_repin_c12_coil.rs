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
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Screw, ScrewAxis, cylinder, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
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

#[test]
#[ignore = "PF5320: scx refuses the cut (SSI cylinder/screw Unresolved) after minutes; the pin builds it"]
fn a_coil_of_120_turns_is_cut_from_a_cylinder() {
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
        turns: 120.0,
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
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cut = boolean(&rod, &coil, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let found = scx_check::check(&cut, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);

    let a_turn = 2.0 * PI * (PI * 1.5 * 1.5 / 2.0) * (8.0 - 2.0 / PI);
    let not_cut = 2.0 * PI / 5.0 * (8.0 * 3.375 / 3.0 - 5.0625 / 8.0);
    let want = 120.0 * a_turn - not_cut;
    assert!((want - 19611.3710).abs() < 1e-3, "{want}");
    let got = whole - volume(&cut);
    assert!((got - want).abs() <= 1e-5 * want, "{got} against {want}");
}
