// Written for solidcorex. Apache-2.0.
//! What SolidCraft's `cad_geom` tests (pin 54472e42f5: `aabb2`, `values`, `vec_geom`, `vector`)
//! hold of its boxes and directions, held of the types here.

#![allow(missing_docs, clippy::pedantic)]

use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

#[test]
fn a_points_distance_from_a_box_is_to_its_nearest_point() {
    let flat = Extent2d::from_corners(Point2::ORIGIN, Point2::new(4.0, 2.0)).unwrap();
    let solid = Extent3d::from_corners(Point3::ORIGIN, Point3::new(4.0, 2.0, 1.0)).unwrap();
    for (x, y, away) in [
        (1.0, 1.0, 0.0),
        (4.0, 2.0, 0.0),
        (6.0, 1.0, 2.0),
        (-1.0, 1.0, 1.0),
        (7.0, 6.0, 5.0),
    ] {
        assert_eq!(flat.contains_point_dist(Point2::new(x, y), 0.0).1, away);
        assert_eq!(solid.min_distance_to_point(Point3::new(x, y, 0.5)), away);
    }
    assert_eq!(
        solid.min_distance_to_point(Point3::new(4.0, 5.0, 5.0)),
        5.0,
        "off an edge"
    );
    assert!(
        solid
            .min_distance_to_point(Point3::new(f64::NAN, 0.0, 0.0))
            .is_nan()
    );
}

#[test]
fn a_centred_box_shrinks_evenly_to_fit_and_never_grows() {
    let at = Point2::new(10.0, 20.0);
    let within = |w, h, limit: f64| {
        Extent2d::centred_within(at, Vec2::new(w, h), Vec2::new(limit, limit))
            .map(|b| (b.min(), b.max()))
    };
    let corners = |a, b, c, d| Some((Point2::new(a, b), Point2::new(c, d)));
    assert_eq!(within(4.0, 2.0, 100.0), corners(8.0, 19.0, 12.0, 21.0));
    assert_eq!(
        within(400.0, 100.0, 200.0),
        corners(-90.0, -5.0, 110.0, 45.0)
    );
    assert_eq!(within(0.0, 2.0, 100.0), None);
    assert_eq!(within(4.0, f64::NAN, 100.0), None);
    assert_eq!(within(4.0, 2.0, -1.0), None);
}

#[test]
fn a_point_sits_in_a_box_by_its_part_of_each_side() {
    let b = Extent2d::from_corners(Point2::new(-1.0, 0.0), Point2::new(1.0, 2.0)).unwrap();
    assert_eq!(
        b.relative(Point2::new(0.0, 1.0), 1e-9),
        Point2::new(0.5, 0.5)
    );
    assert_eq!(
        b.relative(Point2::new(3.0, -2.0), 1e-9),
        Point2::new(2.0, -1.0)
    );
    let line = Extent2d::from_corners(Point2::ORIGIN, Point2::new(4.0, 0.0)).unwrap();
    assert_eq!(
        line.relative(Point2::new(1.0, 0.0), 1e-9),
        Point2::new(0.25, 0.0)
    );
}

/// A unit box turned a quarter turn about Z and moved by (10, 0, 0): the box of its corners'
/// images, moved out by their rounding.
#[test]
fn the_image_of_a_box_is_the_box_of_its_corners_images() {
    let b = Extent3d::from_corners(Point3::ORIGIN, Point3::new(1.0, 1.0, 1.0)).unwrap();
    let m = Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::new(10.0, 0.0, 0.0));
    let turned = m.transformed_box(b).unwrap();
    let (min, max) = (Point3::new(9.0, 0.0, 0.0), Point3::new(10.0, 1.0, 1.0));
    assert!(turned.contains_point(min, 0.0) && turned.contains_point(max, 0.0));
    assert!(turned.min().distance(min) < 1e-13 && turned.max().distance(max) < 1e-13);
}

#[test]
fn a_direction_comes_with_its_length_however_short() {
    let (l, u) = Vec2::new(0.0, 1e-200).length_and_unit().unwrap();
    assert_eq!((l, *u), (1e-200, Vec2::Y));
    let (l, u) = Vec2::new(3.0, 4.0).length_and_unit().unwrap();
    assert_eq!((l, *u), (5.0, Vec2::new(0.6, 0.8)));
    for v in [
        Vec2::ZERO,
        Vec2::new(f64::NAN, 1.0),
        Vec2::new(f64::INFINITY, 1.0),
    ] {
        assert!(v.length_and_unit().is_none());
    }
}

#[test]
fn a_cross_axis_nobody_chose_is_square_to_x_or_else_to_y() {
    assert_eq!(Vec3::Z.any_perp(), UnitVec3::Y);
    assert_eq!(Vec3::X.any_perp(), UnitVec3::Z);
    assert_eq!(Vec3::ZERO.any_perp(), UnitVec3::Z);
    let v = Vec3::new(0.6, 0.0, 0.8);
    assert!(v.any_perp().dot(v).abs() < 1e-15);
}

/// A side too short to tell its ends apart at the centre is no side: at 2^53 the corners half a
/// millimetre away round back onto the centre.
#[test]
fn a_centred_box_lost_in_its_centres_rounding_is_no_box() {
    let far = Point2::new(9_007_199_254_740_992.0, 0.0);
    let two = Vec2::new(2.0, 2.0);
    assert!(Extent2d::centred_within(far, Vec2::new(1.0, 1.0), two).is_none());
    let b = Extent2d::centred_within(far, Vec2::new(4.0, 1.0), Vec2::new(4.0, 4.0)).unwrap();
    assert_eq!((b.x_length(), b.y_length()), (4.0, 1.0));
}

/// The pin's own cases: a direction along a panel's normal, against it or square to it is
/// aligned; one in between is not, nor one with no length, nor any with no normals.
#[test]
fn a_direction_is_parallel_or_square_to_a_normal_and_not_when_slanted() {
    let aligned = |x, y, z, n: &[Vec3]| Vec3::new(x, y, z).square_or_parallel_to_any(n, 1e-4);
    let z = &[Vec3::Z][..];
    let zx = &[Vec3::Z, Vec3::X][..];
    assert!(aligned(0.0, 0.0, 3.0, z) && aligned(0.0, 0.0, -3.0, z));
    assert!(aligned(2.0, -5.0, 0.0, z) && aligned(1.0, 0.0, 5e-5, z));
    assert!(!aligned(1.0, 0.0, 2e-4, z) && !aligned(1.0, 0.0, 1.0, z));
    assert!(!aligned(1.0, 1.0, 1.0, zx) && aligned(1.0, 0.0, 0.0, zx));
    assert!(!aligned(0.0, 0.0, 1.0, &[]) && !aligned(0.0, 0.0, 0.0, z));
    assert!(!aligned(f64::NAN, 0.0, 1.0, z) && !aligned(f64::INFINITY, 0.0, 1.0, z));
}

/// An angle of exactly the tolerance is within it, along the normal, against it and square to
/// it, and the next number below is not. The kernel's own tests leave the equal angle out.
#[test]
fn an_angle_equal_to_the_tolerance_is_within_it() {
    use core::f64::consts::{FRAC_PI_2, PI};
    let (sin, cos) = scx_num::fmath::sin_cos(1e-4);
    let z = Vec3::Z;
    let angle = |d: Vec3| d.angle_between(z).unwrap();
    let (with, against, square) = (
        Vec3::new(sin, 0.0, cos),
        Vec3::new(sin, 0.0, -cos),
        Vec3::new(cos, 0.0, sin),
    );
    for (d, off, parallel) in [
        (with, angle(with), true),
        (against, PI - angle(against), true),
        (square, (angle(square) - FRAC_PI_2).abs(), false),
    ] {
        assert!((off - 1e-4).abs() < 1e-15, "{d:?}: {off}");
        let wide = off * (1.0 + 1e-9);
        let tight = off * (1.0 - 1e-9);
        assert!(d.square_or_parallel_to_any(&[z], off), "{d:?} at {off}");
        assert!(d.square_or_parallel_to_any(&[z], wide), "{d:?}");
        assert!(!d.square_or_parallel_to_any(&[z], tight), "{d:?}");
        assert_eq!(d.is_parallel_within(z, off), parallel, "{d:?}");
        assert_eq!(d.is_parallel_within(z, wide), parallel, "{d:?}");
        assert!(!d.is_parallel_within(z, tight), "{d:?}");
    }
    let t = angle(with);
    assert!(!with.is_parallel_to(z, t), "the kernel's test is strict");
}
