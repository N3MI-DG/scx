// Written for solidcorex. Apache-2.0.
//! An open bent sheet thickened toward its bend's axis by the bend's radius or more (row
//! `PF5727`, SolidCraft's `a_surface_thickened_past_its_bends_radius_fills_behind_the_bend`,
//! solidcraft#13704): a floor 10 long, a quarter-cylinder bend of radius 2 and a wall 10 long,
//! all 8 wide. The bend's offset collapses; the floor's and the wall's offsets are mated across
//! it (they meet behind the bend), and each open end of the bend closes on that meeting, the
//! apex (the pin's `side_walls_to_apexes`). Each is held to its closed form: the section is the
//! two strips `t` wide, which overlap in a square of side `t - 2` behind the bend, and the
//! quarter disc of radius 2 about the bend's axis, `8 (20 t - (t - 2)^2 + pi)`.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};
use scx_stitch::{Want, stitch};
use scx_surface::{Cylinder, Plane, Surface};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8 * b.abs().max(1.0), "{a} != {b}");
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn on_box(s: &Surface, u0: f64, v0: f64, u1: f64, v1: f64) -> Brep {
    let b = Bound::Box(Extent2d::from_bounds(u0, v0, u1, v1).unwrap());
    face(s, &b, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// SolidCraft's bent sheet, its section in the xz plane run 8 along y: the floor z = 0 for
/// x in [-10, 0], the quarter cylinder of radius 2 about the line x = 0, z = 2 from (0, 0) to
/// (2, 2), and the wall x = 2 for z in [2, 12].
fn bent() -> Brep {
    let floor = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let floor = on_box(&Surface::Plane(floor), -10.0, 0.0, 0.0, 8.0);
    // u (arc length) 0 at (2, 2) and pi (a quarter turn of radius 2) at (0, 0): the frame's y
    // is -z
    let c = Cylinder::new(
        frame([0.0, 0.0, 2.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let bend = on_box(&Surface::Cylinder(c), 0.0, 0.0, PI, 8.0);
    let wall = Plane::new(frame([2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]));
    let wall = on_box(&Surface::Plane(wall), 0.0, 2.0, 8.0, 12.0);
    let parts = [floor, bend, wall];
    let refs: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// The section's area thickened by `t` toward the bend's axis: under the radius the two strips
/// and the quarter ring between the radii `2 - t` and 2; at or past it the two strips less the
/// square they share and the quarter disc.
fn section(t: f64) -> f64 {
    if t < 2.0 {
        20.0 * t + PI / 4.0 * (4.0 - (2.0 - t) * (2.0 - t))
    } else {
        20.0 * t - (t - 2.0) * (t - 2.0) + PI
    }
}

/// The solid's area at or past the radius: the sheet (160 + 8 pi), the moved floor and wall
/// (each `12 - t` long), the two side walls (the section) and the two end walls (`t` by 8).
fn area_past(t: f64) -> f64 {
    160.0 + 8.0 * PI + 16.0 * (12.0 - t) + 2.0 * section(t) + 16.0 * t
}

fn thickened(t: f64) -> Brep {
    let sheet = bent();
    // a point inside the bend's corner: the sheet's point nearest it is on the wall, whose
    // side toward it is the bend's axis's side
    let how = Thicken::Toward {
        point: Point3::new(1.0, 4.0, 6.0),
        thickness: mm(t),
    };
    with_cx(|cx| thicken(&sheet, how, Join::Extend, cx))
        .unwrap_or_else(|e| panic!("by {t}: {e:?}"))
        .body
}

fn held(t: f64) {
    let made = thickened(t);
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop, mut budget) = (Scratch::new(), Stop::new(), Budget::unlimited());
    let v = volume(&made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    close(v, 8.0 * section(t));
    let a = area(&made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    close(a, area_past(t));
    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "by {t}: {report:?}");
    // the bend is gone from the moved layer: the sheet's three faces, the floor's and the
    // wall's offsets, two side walls and two end walls
    assert_eq!(made.faces().count(), 9, "by {t}");
    assert_eq!(
        scx_record::encode(&made).unwrap(),
        scx_record::encode(&thickened(t)).unwrap()
    );
}

#[test]
fn a_bent_sheet_thickened_by_its_bends_radius_closes_on_the_axis() {
    // SolidCraft's 8 (40 + pi)
    close(8.0 * section(2.0), 8.0 * (40.0 + PI));
    held(2.0);
}

#[test]
fn a_bent_sheet_thickened_past_its_bends_radius_fills_behind_the_bend() {
    // SolidCraft's 8 (60 - 1 + pi)
    close(8.0 * section(3.0), 8.0 * (59.0 + PI));
    held(3.0);
}

#[test]
fn a_bent_sheet_thickened_under_its_bends_radius_keeps_its_bend() {
    // SolidCraft's 8 (20 + 3 pi / 4)
    close(8.0 * section(1.0), 8.0 * (20.0 + 0.75 * PI));
    let made = thickened(1.0);
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut scratch, stop, mut budget) = (Scratch::new(), Stop::new(), Budget::unlimited());
    let v = volume(&made, acc, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    close(v, 8.0 * section(1.0));
}
