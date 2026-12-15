// Written for solidcorex. Apache-2.0.
//! Row PF4403: two sweeps of one circle unioned (SolidCraft's b11b7977175b, from its
//! `a_shell_of_two_sweeps_from_one_circle_meets_past_their_tangent_point`). A disc of radius
//! 30 and height 8; two circles of radius 20 at z 40, centred 40 either side of the axis,
//! each swept parallel to itself down a line to the circle of radius 20 on the disc's top.
//! The two oblique walls share that circle as their rim and are tangent to each other at
//! `(0, ±20, 8)`, where the section between them (in the plane `x = 0`) ends on the circle.
//! Stage 2 proves each rim lies on the other wall (read through the wall's net, 1.16e-5
//! off); the section's end on it is that related edge's, split there, as the pin relates the
//! two coincident edges and merges the end into them. Refused `LooseSection` before: the end's
//! stretch along the circle was proved again against the wall at the 1e-5 reach alone.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, missing_docs)]

use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Orientation, Path, PathFrame, Piece, Shape, Turn, revolve, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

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

fn union(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn disc() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(30.0, 0.0)),
        Segment::line(p(30.0, 0.0), p(30.0, 8.0)),
        Segment::line(p(30.0, 8.0), p(0.0, 8.0)),
        Segment::line(p(0.0, 8.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let axis = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The circle of radius 20 at `(40 side, 0, 40)` swept parallel to itself down to the disc's
/// top circle.
fn oblique(side: f64) -> Brep {
    let doc = Document::default();
    let top = Point3::new(40.0 * side, 0.0, 40.0);
    let plane = Frame::new(top, Vec3::Z, Vec3::X).unwrap();
    let circle = Segment::circle_seamed_at(
        Point2::new(0.0, 0.0),
        20.0,
        Point2::new(20.0, 0.0),
        Sense::Forward,
    )
    .unwrap();
    let region = Region::new(vec![circle], Vec::new(), doc.resolution()).unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: top,
            to: Point3::new(0.0, 0.0, 8.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let frame = PathFrame::Shaped(Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    });
    sweep(&region, &plane, &path, &frame, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

#[test]
fn two_sweeps_of_one_circle_union_through_their_tangent_points() {
    let disc_v = PI * 30.0 * 30.0 * 8.0;
    let wall_v = PI * 20.0 * 20.0 * 32.0;
    let a = union(&disc(), &oblique(-1.0));
    let b = oblique(1.0);
    assert!((vol(&a) - (disc_v + wall_v)).abs() < 1e-6, "a {}", vol(&a));
    assert!((vol(&b) - wall_v).abs() < 1e-6, "b {}", vol(&b));
    let out = union(&a, &b);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    // No defect. The two walls, tangent along their shared rim, leave the checker's own
    // surface-surface pass undecided there (`SsiRefused` at the rim): a checker limit, not a
    // defect of the union.
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert_eq!(found.class, Class::Solid);
    // the pin's counts: the circle split at both tangent points
    assert_eq!(
        [
            out.faces().count(),
            out.edges().count(),
            out.vertices().count()
        ],
        [7, 12, 8]
    );
    // The walls' sections at height h above the disc are circles of radius 20 whose centres
    // stand 2.5 h apart: their lens integrates to 8/3 r^3 / 2.5. The pin gives
    // 94510.905528040 (its operands' volumes 1e-4 off theirs).
    let want = disc_v + 2.0 * wall_v - 8.0 / 3.0 * scx_num::fmath::powi(20.0, 3) / 2.5;
    let got = vol(&out);
    assert!((got - want).abs() < 1e-6, "{got} against {want}");
}
