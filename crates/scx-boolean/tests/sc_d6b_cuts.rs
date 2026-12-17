// Written for solidcorex. Apache-2.0.
//! solidcore boolean tests of batch D6 (row PF5057, second part) as scx library tests, each
//! restated at the geometry the pin's test guards (the pin's own checks are on its curve
//! classifier and error mapping, which scx's design does not have):
//!
//! - `curve_class/p5.rs::edge_end_vertex_snap_lifts_2d_trim_curve_at_sphere_pole` and
//!   `curve_class/p7.rs::onto_seam_keeps_closed_sphere_pole_vertex_on_pole`: a sphere cut by
//!   a plane through its two poles keeps its pole vertices on the poles, and each half is a
//!   closed solid of half the ball.
//! - `curve_class/p7.rs::small_far_from_origin_cylinder_seam_proves_coincident_and_rejects_near_miss`:
//!   two cylinders of one radius and axis, far from the origin, overlapping over half their
//!   length (their walls and seams coincide): the union and the cut are the closed-form
//!   cylinders. The pin's near-miss line `5e-9` across the seam is below the resolution, so
//!   it is not a separate claim here.
//! - `boolean/topology_intersector/duplicate_edge_run.rs::optional_check_maps_non_cancel_errors_and_propagates_cancellation`:
//!   a call whose stop flag is set answers `Cancelled`, not a refusal.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn op(a: &Brep, b: &Brep, how: BooleanOp, what: &str) -> Brep {
    with_cx(|cx| {
        boolean(a, b, how, cx)
            .unwrap_or_else(|e| panic!("{what} {how:?}: {e:?}"))
            .body
    })
}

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

/// Full clean, solid, one solid shell.
fn one_clean_solid(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.undecided.is_empty() && report.class == Class::Solid && report.is_clean(),
        "{what}: {report:?}"
    );
    let shells: usize = b
        .regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .sum();
    assert_eq!(shells, 1, "{what}: one solid shell");
}

fn ball(centre: Point3, r: f64) -> Brep {
    with_cx(|cx| {
        sphere(
            &Frame::new(centre, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
            Length::from_mm(r),
            cx.doc,
        )
        .unwrap()
        .body
    })
}

/// The box `[x0, x0 + 10] x [-10, 10] x [-10, 10]`.
fn slab(x0: f64) -> Brep {
    with_cx(|cx| {
        block(
            &Frame::new(
                Point3::new(x0, -10.0, -10.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            [
                Length::from_mm(10.0),
                Length::from_mm(20.0),
                Length::from_mm(20.0),
            ],
            cx.doc,
        )
        .unwrap()
        .body
    })
}

/// A ball of radius 2.5 about `(50, 0, 0)` cut by the plane x = 50, which holds both of its
/// poles: the common part with the slab beyond it and the rest are the two half balls, each
/// Full clean, and the two poles are vertices of each, at the poles.
#[test]
fn a_ball_cut_by_a_plane_through_its_poles_keeps_the_pole_vertices_on_the_poles() {
    let r = 2.5;
    let centre = Point3::new(50.0, 0.0, 0.0);
    let (ball, slab) = (ball(centre, r), slab(50.0));
    let half = 2.0 / 3.0 * PI * r * r * r;
    for (how, what) in [
        (BooleanOp::Intersect, "the half inside the slab"),
        (BooleanOp::Subtract, "the half outside it"),
    ] {
        let body = op(&ball, &slab, how, what);
        one_clean_solid(&body, what);
        let v = vol(&body);
        assert!((v - half).abs() <= 1e-6 * half, "{what}: {v} vs {half}");
        for z in [r, -r] {
            let pole = Point3::new(50.0, 0.0, z);
            assert!(
                body.vertices().any(|v| (v.point() - pole).length() <= 1e-9),
                "{what}: a vertex at the pole {pole:?}"
            );
        }
    }
}

/// The cylinder of radius 5 and length 30 on `z`, its seam along `x`, from `origin`.
fn rod(origin: Point3, x: Vec3, z: Vec3) -> Brep {
    with_cx(|cx| {
        cylinder(
            &Frame::new(origin, z, x).unwrap(),
            Length::from_mm(5.0),
            Length::from_mm(30.0),
            cx.doc,
        )
        .unwrap()
        .body
    })
}

/// Two such rods far from the origin, the second shifted half way along the first's axis, so
/// that their walls and seams coincide over half their length: the union is the cylinder 45
/// long, the cut leaves the first 15 long, and the common part is the 15 they share. The
/// frames are the pin's: the seam on a coordinate plane and oblique.
#[test]
fn cylinders_on_one_wall_far_from_the_origin_join_and_cut_as_their_closed_forms() {
    let origin = Point3::new(99_985.0, -200_000.0, 50_000.0);
    let a = 0.6131_f64;
    let (ca, sa) = (fmath::cos(a), fmath::sin(a));
    let cases = [
        (
            "axis-aligned",
            Vec3::new(0.0, ca, sa),
            Vec3::new(0.0, -sa, ca),
        ),
        (
            "oblique",
            Vec3::new(1.0 / 3.0, 2.0 / 3.0, -2.0 / 3.0),
            Vec3::new(2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0),
        ),
    ];
    let section = PI * 25.0;
    for (label, x, y) in cases {
        let z = x.cross(y);
        let first = rod(origin, x, z);
        let second = rod(origin + z * 15.0, x, z);
        for (how, length) in [
            (BooleanOp::Union, 45.0),
            (BooleanOp::Subtract, 15.0),
            (BooleanOp::Intersect, 15.0),
        ] {
            let what = format!("{label} {how:?}");
            let body = op(&first, &second, how, &what);
            one_clean_solid(&body, &what);
            let (v, want) = (vol(&body), section * length);
            assert!((v - want).abs() <= 1e-6 * want, "{what}: {v} vs {want}");
        }
    }
}

/// A call whose stop flag is already set answers `Cancelled`, not a refusal and not a body.
#[test]
fn a_boolean_called_with_its_stop_flag_set_answers_cancelled() {
    let (ball, slab) = (ball(Point3::new(50.0, 0.0, 0.0), 2.5), slab(50.0));
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match boolean(&ball, &slab, BooleanOp::Intersect, &mut cx) {
        Err(BooleanError::Cancelled) => {}
        other => panic!("cancelled wanted: {:?}", other.map(|_| ())),
    }
}
