// Written for solidcorex. Apache-2.0.
//! The surface halfway through an analytic wall, `scx_bodyq::mid_revolution` (pin row
//! PF4587): the pin's `surface::offset_wall_tests` cases for `mid_revolution` (a sphere, a
//! cone, a torus and a plane), and a cylinder. Each profile is read back in 3D through its
//! frame and checked against the closed form.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_bodyq::{Revolution, mid_revolution};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

fn frame_at(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// A profile point in 3D: `x` along the frame's x, `y` along its y (the axis).
fn at(r: &Revolution, p: Point2) -> Point3 {
    r.frame.origin() + r.frame.x().as_vec() * p.x + r.frame.y().as_vec() * p.y
}

/// Nine points of an arc's or circle's profile, in 3D, from its start.
fn arc_points(r: &Revolution) -> Vec<Point3> {
    let (c, a0, sweep, radius) = match r.profile {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let a0 = (start.y - centre.y).atan2(start.x - centre.x);
            let a1 = (end.y - centre.y).atan2(end.x - centre.x);
            let mut sweep = a1 - a0;
            match sense {
                Sense::Forward if sweep <= 0.0 => sweep += core::f64::consts::TAU,
                Sense::Reversed if sweep >= 0.0 => sweep -= core::f64::consts::TAU,
                _ => {}
            }
            (centre, a0, sweep, start.distance(centre))
        }
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            let s = if sense == Sense::Forward { 1.0 } else { -1.0 };
            let seam = seam.as_vec();
            (
                centre,
                seam.y.atan2(seam.x),
                s * core::f64::consts::TAU,
                radius,
            )
        }
        other => panic!("{other:?}"),
    };
    (0..=8)
        .map(|k| {
            let a = a0 + sweep * f64::from(k) / 8.0;
            at(
                r,
                Point2::new(c.x + radius * a.cos(), c.y + radius * a.sin()),
            )
        })
        .collect()
}

#[test]
fn a_sphere_walls_mid_surface_is_the_concentric_sphere_through_the_mid_point() {
    // a wall of spheres about (1, 2, 3); the mid point 19 from the centre
    let centre = Point3::new(1.0, 2.0, 3.0);
    let s = Surface::Sphere(
        Sphere::new(frame_at(centre), Length::from_mm(20.0), Sense::Forward).unwrap(),
    );
    let mid = centre + Vec3::new(0.0, 0.6, 0.8) * 19.0;
    let r = mid_revolution(&s, mid, [0.0, 0.0]).unwrap();
    assert_eq!(r.axis(), (centre, Vec3::new(0.0, 0.0, 1.0)));
    // pole to pole: the half circle runs from the top of the sphere to its bottom, all at 19,
    // through the half-plane toward -y (the pin's arc)
    let pts = arc_points(&r);
    for p in &pts {
        assert!(((*p - centre).length() - 19.0).abs() < 1e-12, "{p:?}");
        assert!(
            (p.x - centre.x).abs() < 1e-12 && p.y <= centre.y + 1e-12,
            "{p:?}"
        );
    }
    assert!((pts[0] - (centre + Vec3::new(0.0, 0.0, 19.0))).length() < 1e-12);
    assert!((pts[4] - (centre - Vec3::new(0.0, 19.0, 0.0))).length() < 1e-12);
    assert!((pts[8] - (centre - Vec3::new(0.0, 0.0, 19.0))).length() < 1e-12);
    // a mid point on the centre has no sphere
    assert!(mid_revolution(&s, centre, [0.0, 0.0]).is_none());
}

#[test]
fn a_cone_walls_mid_surface_is_the_coaxial_cone_of_its_half_angle_with_the_apex_moved() {
    // the frustum's outer cone: radius 20 at z = 0, 10 at z = 30 (tan = -1/3), wall 1 thick
    let (tan, t) = (-1.0_f64 / 3.0, 1.0);
    let cos = 3.0 / 10f64.sqrt();
    let s = Surface::Cone(
        Cone::new(
            frame_at(Point3::ORIGIN),
            Length::from_mm(20.0),
            tan.atan(),
            Sense::Forward,
        )
        .unwrap(),
    );
    // the mid point (t / 2) / cos in from the outer cone at z = 15 (radius 15), along x
    let inset = 0.5 * t / cos;
    let mid = Point3::new(15.0 - inset, 0.0, 15.0);
    let r = mid_revolution(&s, mid, [-1.0, 31.0]).unwrap();
    assert_eq!(r.axis(), (Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)));
    let Segment::Line { start, end } = r.profile else {
        panic!("{r:?}")
    };
    // the same half-angle, every radius `inset` less: 20 - inset - z / 3
    for (p, z) in [(at(&r, start), -1.0), (at(&r, end), 31.0)] {
        assert!((p.z - z).abs() < 1e-12 && p.y.abs() < 1e-12, "{p:?}");
        assert!((p.x - (20.0 - inset - z / 3.0)).abs() < 1e-12, "{p:?}");
    }
    // a span past the apex (at z = 3 (20 - inset)) stops there
    let apex = 3.0 * (20.0 - inset);
    let r = mid_revolution(&s, mid, [0.0, 100.0]).unwrap();
    let Segment::Line { end, .. } = r.profile else {
        panic!()
    };
    let end = at(&r, end);
    assert!((end.z - apex).abs() < 1e-9 && end.x.abs() < 1e-9, "{end:?}");
    // a span all past the apex, and a mid point on the axis, have none
    assert!(mid_revolution(&s, mid, [apex + 1.0, apex + 2.0]).is_none());
    assert!(mid_revolution(&s, Point3::new(0.0, 0.0, 5.0), [0.0, 30.0]).is_none());
}

#[test]
fn a_cylinder_walls_mid_surface_is_the_coaxial_cylinder_through_the_mid_point() {
    // a tube of radius 5 about the line through (1, 1, 0) along z; the mid point 4 out
    let o = Point3::new(1.0, 1.0, 0.0);
    let s = Surface::Cylinder(
        Cylinder::new(frame_at(o), Length::from_mm(5.0), Sense::Forward).unwrap(),
    );
    let mid = o + Vec3::new(0.0, -4.0, 7.0);
    let r = mid_revolution(&s, mid, [-2.0, 12.0]).unwrap();
    let Segment::Line { start, end } = r.profile else {
        panic!("{r:?}")
    };
    for (p, z) in [(at(&r, start), -2.0), (at(&r, end), 12.0)] {
        assert!(
            (p - (o + Vec3::new(0.0, -4.0, z))).length() < 1e-12,
            "{p:?}"
        );
    }
}

#[test]
fn a_torus_walls_mid_surface_is_the_torus_of_its_ring_through_the_mid_point() {
    // a ring of radius 30 about z through (0, 0, -2); the mid point 7 from the ring, off its
    // plane: rho = 30 + sqrt(40), h = 3
    let centre = Point3::new(0.0, 0.0, -2.0);
    let s = Surface::Torus(
        Torus::new(
            frame_at(centre),
            Length::from_mm(30.0),
            Length::from_mm(8.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let rho = 30.0 + 40f64.sqrt();
    let mid = centre + Vec3::new(0.0, rho, 3.0);
    let r = mid_revolution(&s, mid, [0.0, 0.0]).unwrap();
    assert_eq!(r.axis(), (centre, Vec3::new(0.0, 0.0, 1.0)));
    let Segment::Circle {
        centre: c, radius, ..
    } = r.profile
    else {
        panic!("{r:?}")
    };
    let c = at(&r, c);
    assert!(
        (c - (centre + Vec3::new(0.0, 30.0, 0.0))).length() < 1e-12,
        "{c:?}"
    );
    assert!((radius - 7.0).abs() < 1e-12, "{radius}");
    // the whole tube circle, in the half-plane through the axis and the mid point
    for p in arc_points(&r) {
        assert!(p.x.abs() < 1e-12 && p.y > 0.0, "{p:?}");
        assert!(((p - c).length() - 7.0).abs() < 1e-12, "{p:?}");
    }
    // the mid point itself lies on it
    assert!(((mid - c).length() - 7.0).abs() < 1e-12);
    // a tube as wide as the ring, and a mid point on the axis, have none
    assert!(mid_revolution(&s, centre + Vec3::new(0.0, 60.0, 0.0), [0.0, 0.0]).is_none());
    assert!(mid_revolution(&s, centre + Vec3::new(0.0, 0.0, 1.0), [0.0, 0.0]).is_none());
}

#[test]
fn a_planes_wall_has_no_revolution() {
    let s = Surface::Plane(Plane::new(frame_at(Point3::ORIGIN)));
    assert!(mid_revolution(&s, Point3::new(1.0, 2.0, 3.0), [0.0, 1.0]).is_none());
}
