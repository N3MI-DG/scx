// Written for solidcorex. Apache-2.0.
//! The pin's #33417 tooth (`a_joined_screw_wall_hugging_the_other_body_past_half_a_turn_is_refused`,
//! solidcore-ops tests/sweep.rs): a fine thread's tooth cut from an annulus whose bore its
//! flanks start on. Past radius 4.5 the tooth is `|zeta| <= 0.05 - acos(4.5 / rho) / 2 pi`
//! about its middle, out to the crest at `4.5 / cos 18 deg`, each flank the curve
//! `(4.5 / cos phi, +-(0.05 - phi / 2 pi))` for `phi` in `[0, 18 deg]`, fitted through 41
//! points; it is carried on inward to radius 4.4 by two lines, so its flanks start on the
//! bore of the annulus (radii 4.5 and 5.2): square to the radius there, they leave the bore by
//! `4.5 phi^2 / 2`, within `1e-5` of it for the first 0.003 of a turn of `phi`.
//!
//! Over each turn the cut takes the tooth's part beyond the bore turned once about the axis
//! (Pappus): `2 pi int rho w(rho) d rho` over `[4.5, rho_c]` with
//! `w = 0.1 - acos(4.5 / rho) / pi`, and
//! `int rho acos(a / rho) d rho = rho^2 acos(a / rho) / 2 - a sqrt(rho^2 - a^2) / 2`.
//!
//! The pin's merge classified the faces along a joined flank's long helix wrong past half a
//! turn (one turn returned the annulus untouched, three a body `4.4e-3` off, both passing the
//! check) and #33417 refuses such a cut by name (`screw_edge_run`). scx's screw walls are one
//! face per profile piece over every turn (module notes of `scx_make::screw`), the pin's
//! joined form: this holds the cut to its closed form at every length, the pin's half turn,
//! one and three turns, and the straight-flanked tooth beside it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Screw, ScrewAxis, screw};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, Param, interpolate, parameters};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The crest's angle, 18 degrees.
const CREST: f64 = 0.05 * TAU;

/// A flank: the cubic through 41 points of `(4.5 / cos phi, z(phi))` for `phi` in
/// `[0, CREST]`, from the bore to the crest; its spans as segments.
fn flank(z: impl Fn(f64) -> f64) -> Vec<Segment> {
    let points: Vec<[f64; 2]> = (0..=40)
        .map(|i| {
            let phi = CREST * f64::from(i) / 40.0;
            [4.5 / fmath::cos(phi), z(phi)]
        })
        .collect();
    let t = parameters(&points, Param::ChordLength).unwrap();
    let curve = interpolate(&points, &t, 3, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap();
    scx_planar::nurbs_segments(&curve).unwrap()
}

fn reversed(segments: &[Segment]) -> Vec<Segment> {
    segments.iter().rev().map(Segment::reversed).collect()
}

/// The fine tooth, counter-clockwise in the meridian plane (radius, height).
fn fine() -> Vec<Segment> {
    let mut s = vec![
        Segment::line(at(4.4, -0.45), at(4.4, -0.55)),
        Segment::line(at(4.4, -0.55), at(4.5, -0.55)),
    ];
    s.extend(flank(|phi| -0.55 + phi / TAU));
    s.extend(reversed(&flank(|phi| -0.45 - phi / TAU)));
    s.push(Segment::line(at(4.5, -0.45), at(4.4, -0.45)));
    s
}

/// The straight-flanked tooth: the triangle (4.5, -0.55), (4.7, -0.5), (4.5, -0.45) carried
/// in to radius 4.4.
fn straight() -> Vec<Segment> {
    let corners = [
        at(4.4, -0.45),
        at(4.4, -0.55),
        at(4.5, -0.55),
        at(4.7, -0.5),
        at(4.5, -0.45),
    ];
    corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect()
}

/// The tooth screwed `turns` at pitch 1 about z, its profile in the half-plane `y = 0, x > 0`.
fn teeth(tooth: Vec<Segment>, turns: f64, doc: Document) -> Brep {
    // x along the radius (+x), y along the axis (+z): normal -y.
    let plane = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let region = Region::new(tooth, vec![], doc.resolution()).unwrap();
    let axis = ScrewAxis {
        origin: Point3::new(0.0, 0.0, 0.0),
        direction: Vec3::new(0.0, 0.0, 1.0),
    };
    let motion = Screw {
        pitch: 1.0,
        turns,
        law: vec![],
    };
    screw(&region, &plane, axis, &motion, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The annulus of radii 4.5 and 5.2 from z -2, `turns + 4` tall.
fn annulus(turns: f64, doc: Document) -> Brep {
    let c = at(0.0, 0.0);
    let outer = vec![Segment::circle_seamed_at(c, 5.2, at(5.2, 0.0), Sense::Forward).unwrap()];
    let bore = vec![Segment::circle_seamed_at(c, 4.5, at(4.5, 0.0), Sense::Reversed).unwrap()];
    let region = Region::new(outer, vec![bore], doc.resolution()).unwrap();
    let f = Frame::new(
        Point3::new(0.0, 0.0, -2.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    extrude(
        &region,
        &f,
        Span::new(Length::from_mm(0.0), Length::from_mm(turns + 4.0)),
        &doc,
    )
    .unwrap()
    .body
}

/// The volume the teeth take from the annulus, the result Full-clean.
fn removed(tooth: Vec<Segment>, turns: f64) -> f64 {
    let doc = Document::default();
    let (a, b) = (annulus(turns, doc), teeth(tooth, turns, doc));
    let settings = Settings::new().with_budget(1 << 30);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&a, &b, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{turns} turns: {e}"))
        .body;
    let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{turns} turns: {:?} {:?}",
        found.list,
        found.undecided
    );
    volume(&a) - volume(&body)
}

#[test]
#[ignore = "PF4858: scx refuses the cut at half a turn (operand 0's face 1: a traced loop's turn in uv does not show in its certified area), where the pin builds it"]
fn a_screw_wall_hugging_the_bore_past_half_a_turn_cuts_its_closed_form() {
    let (a, rc) = (4.5_f64, 4.5 / fmath::cos(CREST));
    let moment = rc * rc * fmath::acos(a / rc) / 2.0 - a * (rc * rc - a * a).sqrt() / 2.0;
    let fine_turn = TAU * (0.1 * (rc * rc - a * a) / 2.0 - moment / PI);
    // the triangle: area 0.01, centroid radius 13.7 / 3
    let straight_turn = TAU * 0.01 * 13.7 / 3.0;
    for (name, tooth, per_turn, turns) in [
        ("fine", fine as fn() -> Vec<Segment>, fine_turn, 0.5),
        ("fine", fine, fine_turn, 1.0),
        ("fine", fine, fine_turn, 3.0),
        ("straight", straight, straight_turn, 1.0),
        ("straight", straight, straight_turn, 3.0),
    ] {
        let got = removed(tooth(), turns);
        let want = per_turn * turns;
        assert!(
            ((got - want) / want).abs() < 1e-6,
            "{name} {turns} turns: removed {got}, want {want}"
        );
    }
}
