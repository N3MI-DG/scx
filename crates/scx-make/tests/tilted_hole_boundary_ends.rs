// Written for solidcorex. Apache-2.0.
//! A shaft with a hole drilled through it at a tilt (row `PF5713`, SolidCraft's drawing
//! dimension tests of an angle to a hole's axis, `inclined_hole`, #33916): a cylinder of radius
//! 20 and height 60 about z, less a cylinder of radius 3 whose axis runs at 30 degrees above +x
//! through (0, 0, 30). The hole's wall is trimmed by the two curves where it meets the shaft's
//! wall, neither a line nor a circle. A drawing reads where the hole's axis line ends from
//! those trims' extremes along the axis (`face_boundary_ends`, the pin's ops
//! `measure::Body::face_boundary_ends`), and whether a generator of the hole lies on its wall
//! (`cylinder_generator_meets_faces`). Both read the curves exactly.
//!
//! Closed form: a point of the hole's wall is `c + t a + 3 (cos p u + sin p y)`, with `c` =
//! (0, 0, 30), `a` = (cos 30, 0, sin 30) and `u` = (-sin 30, 0, cos 30). On the shaft's wall
//! x² + y² = 400, so `t cos 30 - 1.5 cos p = ±√(400 - 9 sin² p)`. The far trim reaches
//! farthest at p = 0, t = 21.5 / cos 30 = 43 / √3, at the point (20, 0, 30 + 43/(2√3) +
//! 1.5 √3); the near trim least at p = π, t = -43 / √3, at (-20, 0, 30 - 43/(2√3) - 1.5 √3).
//! Both extremes lie in the xz plane (normal y), the plane of the hole's axis and the shaft's.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_bodyq::{cylinder_generator_meets_faces, face_boundary_ends};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The hole's axis, 30 degrees above +x in the xz plane.
fn axis() -> Vec3 {
    let (s, c) = scx_num::fmath::sin_cos(30f64.to_radians());
    Vec3::new(c, 0.0, s)
}

/// The shaft less the tilted hole, and the hole's wall faces.
fn drilled() -> (Brep, Vec<FaceId>) {
    let doc = Document::default();
    let shaft = made::cylinder(&Frame::WORLD, mm(20.0), mm(60.0), &doc)
        .unwrap()
        .body;
    let a = axis();
    let base = Point3::new(0.0, 0.0, 30.0) - a * 40.0;
    let frame = Frame::new(base, a, a.cross(Vec3::Y)).unwrap();
    let hole = made::cylinder(&frame, mm(3.0), mm(80.0), &doc)
        .unwrap()
        .body;
    let body = boolean(
        &shaft,
        &hole,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let wall = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 3.0).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    (body, wall)
}

/// The hole's trims, curves of neither a line nor a circle, reach their closed-form extremes
/// along its axis, each within the body's resolution.
#[test]
fn a_tilted_holes_trims_reach_their_closed_form_ends_along_its_axis() {
    let (body, wall) = drilled();
    assert!(!wall.is_empty());
    let a = axis();
    let [low, high] = face_boundary_ends(&body, &wall, a, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    let centre = Point3::new(0.0, 0.0, 30.0);
    let reach = 43.0 / 3f64.sqrt();
    let zone = body.resolution().zone().mm();
    let along = |p: Point3| a.dot(p - centre);
    assert!(
        (along(high) - reach).abs() <= zone && (along(low) + reach).abs() <= zone,
        "{low:?} {high:?}"
    );
    let z = 43.0 / (2.0 * 3f64.sqrt()) + 1.5 * 3f64.sqrt();
    let far = Point3::new(20.0, 0.0, 30.0 + z);
    let near = Point3::new(-20.0, 0.0, 30.0 - z);
    assert!(
        high.distance(far) <= zone.sqrt() && low.distance(near) <= zone.sqrt(),
        "{low:?} {high:?}"
    );
}

/// The hole's two generators in the xz plane (normal y, the front view's plane), which holds its
/// axis, lie on its wall, read through the trims' exact cuts.
#[test]
fn a_tilted_holes_generators_in_the_front_plane_lie_on_its_wall() {
    let (body, wall) = drilled();
    let a = axis();
    let u = Vec3::new(-a.z, 0.0, a.x);
    let centre = Point3::new(0.0, 0.0, 30.0);
    for side in [1.0, -1.0] {
        let through = centre + u * (3.0 * side);
        let meets = cylinder_generator_meets_faces(
            &body,
            &wall,
            through,
            a,
            Vec3::Y,
            mm(1e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(meets.unwrap(), "side {side}");
    }
}
