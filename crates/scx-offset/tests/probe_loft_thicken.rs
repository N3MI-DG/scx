// Written for solidcorex. Apache-2.0.
//! Row PF4956 (unclear-probe-2, slice 2): the pin's own case of #30479 (solidcraft#29124), the
//! sheet of a loft from a circle of radius 10 on z = 0 to a 10.8 x 25.2 rectangle centred on
//! z = 11.5, thickened 1 away from its axis. The sheet is the issue's: four faces, the circle
//! cut at the directions of the rectangle's corners (the pin's record has its vertices at
//! 10 (cos, sin) of 66.8 degrees), the rectangle's four sides ruled to the four arcs. Its faces
//! are tangent at the circle and meet at the rectangle's corners at up to 87.95 degrees, so
//! their offsets cross along each corner's ruling in a crease that meets the offsets of the two
//! top edges at two points 0.12 apart. The pin builds a valid closed solid of 20 faces, 40 edges
//! and 20 vertices whose volume is the four slabs by Steiner's formula (800.2729 for d = 1) plus
//! the wedges where the slabs open at the four creases (4 x 5.4879), within 1e-3.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_make::PatchSide;
use scx_make::loft::loft_sheet;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};

fn arc(a: f64, b: f64) -> PatchSide {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let c = Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
    PatchSide::new(Curve::Circle(c), Extent1d::new(a, b).unwrap())
}

fn line(a: [f64; 3], b: [f64; 3]) -> PatchSide {
    let (a, b) = (Point3::from_array(a), Point3::from_array(b));
    let c = Line::new(a, b - a).unwrap();
    PatchSide::new(Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
}

/// The issue's loft sheet: the four arcs of the circle, each ruled to the rectangle's side that
/// starts at the corner its first end points at.
fn loft() -> Brep {
    let t = fmath::atan2(12.6, 5.4);
    let circle = vec![
        arc(-t, t),
        arc(t, PI - t),
        arc(PI - t, PI + t),
        arc(PI + t, 2.0 * PI - t),
    ];
    let z = 11.5;
    let c = [
        [5.4, -12.6, z],
        [5.4, 12.6, z],
        [-5.4, 12.6, z],
        [-5.4, -12.6, z],
    ];
    let rect = (0..4).map(|i| line(c[i], c[(i + 1) % 4])).collect();
    let doc = Document::default();
    loft_sheet(
        &[circle, rect],
        1,
        [scx_make::loft::Leave::default(); 2],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn thickened() -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let how = Thicken::Toward {
        point: Point3::new(30.0, 0.0, 5.0),
        thickness: Length::from_mm(1.0),
    };
    thicken(&loft(), how, Join::Extend, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
}

/// Pin `a_circle_to_long_rectangle_loft_sheet_thickens_into_a_solid` (#30479): a valid closed
/// solid of the slabs' volume (800.2729) plus the creases' wedges (4 x 5.4879) within 1e-3.
#[test]
#[ignore = "PF4986: thicken refuses the loft sheet, Unsupported(Sheet(Crease)); the pin builds 20 faces, 40 edges, 20 vertices, volume 822.22"]
fn a_circle_to_long_rectangle_loft_sheet_thickens_into_a_valid_solid_of_the_pins_volume() {
    let b = thickened();
    let doc = Document::default();
    let report = scx_check::check(&b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{report:?}"
    );
    let slabs = 800.272_913_371_7;
    let want = slabs + 4.0 * 5.487_928_581;
    let v = volume(
        &b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(v > slabs && (v - want).abs() < 1e-3 * want, "{v} vs {want}");
}

/// The pin's counts for the same solid: 20 faces, 40 edges, 20 vertices (the 4 faces and their
/// offsets, 8 side walls and a triangle at each top corner).
#[test]
#[ignore = "PF4986: thicken refuses the loft sheet, Unsupported(Sheet(Crease))"]
fn a_circle_to_long_rectangle_loft_sheet_thickens_to_the_pins_counts() {
    let b = thickened();
    assert_eq!(
        [b.faces().count(), b.edges().count(), b.vertices().count()],
        [20, 40, 20]
    );
}
