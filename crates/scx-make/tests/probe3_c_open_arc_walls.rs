// Written for solidcorex. Apache-2.0.
//! Pin PR #31063 (#31030), pin tests `solidcore-ops/tests/sweep.rs::
//! open_arc_and_circle_extrude_walls_follow_tangent_cross_sweep_direction` and
//! `solidcore/tests/issue_1477_arc_sweep_cylinder.rs::
//! issue_31030_open_cylinder_sweep_against_arc_normal_faces_inward`: an uncapped linear sweep
//! orients every wall along `t x d` (the curve's tangent crossed with the sweep direction),
//! whichever way the arc or circle runs, which way it is swept, or which curve of a loop is
//! listed first. The pin checks (all with its fix sets) the "D" loop (a half circle of radius
//! 5 CCW from (5, 0) to (-5, 0) and the diameter back), in four listings (arc and line, line and
//! arc, two quarter arcs and the line, the line and two quarter arcs), swept 4 along +z and
//! -z: the check is valid, the arc's normal at (0, 5, 2 dz) has y = dz and the line's at
//! (1, 0, 2 dz) has y = -dz, each to 1e-6. And a single quarter arc or full circle about +z or
//! -z, swept along +z or -z: the normal at the arc's middle has radial component
//! `axis_z * dz` to 1e-6. (The second pin test is the same rule on the kernel's cylinder face:
//! a quarter arc and a full circle swept 10 either way, normal dot radial = the sweep's sign.)

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, TAU};

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Span, extrude_sheet};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Segment};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn chain(segments: Vec<Segment>) -> Polycurve {
    Polycurve::new(segments, Document::default().resolution()).unwrap()
}

/// `profile` swept 4 along z by `dz`'s sign: the sheet, valid by the full check.
fn swept(profile: &Polycurve, dz: f64, what: &str) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(4.0 * dz));
    let made = extrude_sheet(profile, &frame, span, &mut PlainCx::new().cx(&doc)).unwrap();
    let r = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(r.is_clean(), "{what}: {r:?}");
    made.body
}

/// The unit normal of the one face of `body` through `at`.
fn normal(body: &Brep, at: [f64; 3], what: &str) -> Vec3 {
    let p = Point3::new(at[0], at[1], at[2]);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let faces = scx_bodyq::faces_at(body, p, &mut budget, &stop).unwrap();
    assert_eq!(faces.len(), 1, "{what}: faces through {at:?}: {faces:?}");
    scx_bodyq::face_normal_at(body, faces[0].1, p, &mut budget, &stop)
        .unwrap()
        .unwrap_or_else(|| panic!("{what}: no normal"))
}

/// Pin #31063 (`sweep.rs`): the D loop in four listings, swept either way.
#[test]
#[ignore = "PF5025 #31063 wall side"]
fn probe3_open_d_loop_walls_follow_tangent_cross_sweep_direction() {
    let c = p(0.0, 0.0);
    let half = Segment::arc(c, p(5.0, 0.0), p(-5.0, 0.0), Sense::Forward);
    let q1 = Segment::arc(c, p(5.0, 0.0), p(0.0, 5.0), Sense::Forward);
    let q2 = Segment::arc(c, p(0.0, 5.0), p(-5.0, 0.0), Sense::Forward);
    let diameter = Segment::line(p(-5.0, 0.0), p(5.0, 0.0));
    for (tag, loop_) in [
        ("arc, line", vec![half, diameter]),
        ("line, arc", vec![diameter, half]),
        ("two arcs, line", vec![q1, q2, diameter]),
        ("line, two arcs", vec![diameter, q1, q2]),
    ] {
        let profile = chain(loop_);
        for dz in [1.0_f64, -1.0] {
            let what = format!("{tag} dz={dz}");
            let sheet = swept(&profile, dz, &what);
            let on_arc = normal(&sheet, [0.0, 5.0, 2.0 * dz], &what);
            let on_line = normal(&sheet, [1.0, 0.0, 2.0 * dz], &what);
            assert!(
                (on_arc.y - dz).abs() < 1e-6,
                "{what}: arc normal {on_arc:?}, expected y={dz:+.1}"
            );
            assert!(
                (on_line.y + dz).abs() < 1e-6,
                "{what}: line normal {on_line:?}, expected y={:+.1}",
                -dz
            );
        }
    }
}

/// Pin #31063 (`sweep.rs` and `issue_1477`): a single quarter arc and a full circle, about +z or
/// -z, swept either way, face along `t x d`: radially `axis_z * dz`.
#[test]
#[ignore = "PF5025 #31063 wall side"]
fn probe3_open_arc_and_circle_walls_follow_tangent_cross_sweep_direction() {
    for (kind, end_angle) in [("quarter arc", FRAC_PI_2), ("full circle", TAU)] {
        for axis_z in [1.0_f64, -1.0] {
            let sense = if axis_z > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let seg = if end_angle < TAU {
                // from (5, 0) a quarter turn about axis_z: to (0, 5 axis_z)
                Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(0.0, 5.0 * axis_z), sense)
            } else {
                Segment::circle(p(0.0, 0.0), 5.0, sense)
            };
            let profile = chain(vec![seg]);
            for dz in [1.0_f64, -1.0] {
                let what = format!("{kind} axis_z={axis_z} dz={dz}");
                let sheet = swept(&profile, dz, &what);
                let mid = 0.5 * end_angle;
                let (r_x, r_y) = (fmath::cos(mid), axis_z * fmath::sin(mid));
                let n = normal(&sheet, [5.0 * r_x, 5.0 * r_y, 2.0 * dz], &what);
                let radial = n.x * r_x + n.y * r_y;
                let want = axis_z * dz;
                assert!(
                    (radial - want).abs() < 1e-6,
                    "{what}: normal {n:?}, radial={radial:+.4}, expected {want:+.1}"
                );
            }
        }
    }
}
