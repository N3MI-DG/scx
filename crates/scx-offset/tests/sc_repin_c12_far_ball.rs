// Written for solidcorex. Apache-2.0.
//! SolidCraft's #32913 `a_half_ball_offset_far_from_the_origin_builds_and_closes_with_its_ring`
//! (issue #32859), its kernel half: far from the origin, at (100000, -200000, 50000), a half
//! ball's sphere face offsets as it does at the origin. The pin refused it (its sphere's STEP
//! interval and its generator circle's parted by up to 6e-8 degrees after a move, against the
//! parameterization tests' 9e-11); scx keeps no such second interval. For each radius and
//! distance of the issue's table, the half ball of radius `r` with its curved face offset by
//! `d` is the half ball of radius `r + d`, of volume 2/3 pi (r + d)^3, Full-clean. The issue's
//! own body (`r` 0.2, `d` 0.03, the offset stitched with its ring onto the half ball's skin)
//! is the solid between the two, 2/3 pi (0.23^3 - 0.2^3) = 1389/500000 pi: the difference of
//! the first row's two half balls.
//!
//! Tolerance: the coordinates are rounded at 2^-52 x 2.3e5, 5e-11, which on the smallest radius
//! (0.17) is 3e-10 relative, about 1e-9 on a volume; read at 1e-8.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

const AT: [f64; 3] = [100_000.0, -200_000.0, 50_000.0];

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The ball of radius `r` at [`AT`] less z below its centre.
fn half_ball(r: f64) -> Brep {
    let c = Point3::new(AT[0], AT[1], AT[2]);
    let ball = with_cx(|cx| {
        scx_make::sphere(
            &Frame::new(c, Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(r),
            cx,
        )
    })
    .unwrap()
    .body;
    let s = 1.1 * r;
    let below = with_cx(|cx| {
        scx_make::block(
            &Frame::new(Point3::new(c.x - s, c.y - s, c.z - s), Vec3::Z, Vec3::X).unwrap(),
            [2.0 * s, 2.0 * s, s].map(Length::from_mm),
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&ball, &below, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn clean(b: &Brep, what: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    assert_eq!(found.class, Class::Solid, "{what}");
}

#[test]
fn a_half_ball_far_from_the_origin_offsets_its_sphere_face() {
    let mut first = None;
    for (r, d) in [
        (0.2, 0.03),
        (0.2, -0.03),
        (2.0, 0.3),
        (20.0, 3.0),
        (0.2, 0.001),
        (0.2, 0.3),
    ] {
        let what = format!("r {r}, d {d}");
        let b = half_ball(r);
        let curved: Vec<_> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            .map(|f| (f.id(), Length::from_mm(d)))
            .collect();
        assert!(!curved.is_empty(), "{what}");
        let done = with_cx(|cx| offset_faces(&b, &curved, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        clean(&done, &what);
        let want = 2.0 / 3.0 * PI * (r + d) * (r + d) * (r + d);
        let got = vol(&done);
        assert!(
            (got - want).abs() <= 1e-8 * want,
            "{what}: {got} against {want}"
        );
        if first.is_none() {
            first = Some((b, done));
        }
    }
    // The issue's body: the solid between the half ball and its offset by 0.03.
    let (b, done) = first.unwrap();
    let shell = with_cx(|cx| boolean(&done, &b, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    clean(&shell, "the skin between");
    let want = 1389.0 / 500_000.0 * PI;
    let got = vol(&shell);
    assert!((got - want).abs() <= 1e-8 * want, "{got} against {want}");
}
