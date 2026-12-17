// Written for solidcorex. Apache-2.0.
//! solidcore boolean tests of batch D6 (row PF5057) as scx library tests:
//!
//! - `solidcore-kernel/src/boolean/merge/p1.rs::find_brep_region_prefers_clear_angle_mated_edge_over_tangent_neck`
//!   (#30925): a cylinder (radius 2.5 along y from `(5, 0, 10)`, 27.5 long) less a torus
//!   (centre `(15, 10, 7.5)` about z, radii 10 and 5) whose top circle touches the cylinder's
//!   top line at `(5, 10, 12.5)`. Around `y = 10` the cylinder lies inside the torus's tube
//!   (internally tangent at the top), so the cut leaves two solid pieces, one each side.
//!   With the seam where SolidCraft's primitive cylinders put it (0.6131 from the frame's x
//!   axis) and at the x axis itself. The pin's check is on its region lookup (which region is
//!   the outside); the geometry it protects is the two pieces, each solid, here judged by the
//!   Full check, the shell count and the volume: the cut and the common part add up to the
//!   cylinder.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, torus};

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

/// Full clean and solid; the solid shells, counted over every solid region.
fn solid_shells(b: &Brep, what: &str) -> usize {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    b.regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .sum()
}

#[test]
#[ignore = "PF5124: the cut builds; its Full check is undecided at the tacnode vertex (SsiRefused, RadialOrder)"]
fn a_torus_touching_a_cylinder_s_top_line_cuts_it_in_two() {
    const R: f64 = 2.5;
    const LENGTH: f64 = 27.5;
    let ring = with_cx(|cx| {
        torus(
            &Frame::new(
                Point3::new(15.0, 10.0, 7.5),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(10.0),
            Length::from_mm(5.0),
            cx.doc,
        )
        .unwrap()
        .body
    });
    for seam in [0.6131_f64, 0.0] {
        let what = format!("seam {seam}");
        // The cylinder along y, its seam at `seam` from -x towards +z, as the pin's frame.
        let x = Vec3::new(-fmath::cos(seam), 0.0, fmath::sin(seam));
        let rod = with_cx(|cx| {
            cylinder(
                &Frame::new(Point3::new(5.0, 0.0, 10.0), Vec3::new(0.0, 1.0, 0.0), x).unwrap(),
                Length::from_mm(R),
                Length::from_mm(LENGTH),
                cx.doc,
            )
            .unwrap()
            .body
        });
        let cut = op(&rod, &ring, BooleanOp::Subtract, &what);
        assert_eq!(solid_shells(&cut, &what), 2, "{what}: two pieces");
        let common = op(&rod, &ring, BooleanOp::Intersect, &what);
        solid_shells(&common, &what);
        let whole = PI * R * R * LENGTH;
        let (left, taken) = (vol(&cut), vol(&common));
        assert!(
            left > 0.0 && taken > 0.0 && (left + taken - whole).abs() <= 1e-6 * whole,
            "{what}: {left} + {taken} vs {whole}"
        );
    }
}
