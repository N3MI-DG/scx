// Written for solidcorex. Apache-2.0.
//! solidcore `solidcore-ops/tests/boolean.rs::a_loft_cut_to_a_nearly_centred_tangent_tip_keeps_the_pole`
//! (batch D8, row PF5057): a circular loft with its tangent tip (the dome of
//! [`scx_make::loft::loft_to_point_tangent`]) a hair off its centre (1e-10 and 2e-10 of a
//! millimetre, two poses) cuts a blind pocket into a 6 x 4 x 6 box. The loft's wall meets its
//! whole tip row at one vertex; its radius at height `y` in `[0, 1]` is `sqrt(1 - y^2)`,
//! whatever the tip's lateral shift, so it removes `2 pi / 3` (a unit hemisphere). The cut is
//! one Full clean solid of `144 - 2 pi / 3`; the pin also keeps the tip's exact vertex and one
//! rational wall (its record's faces), which the Full check and the volume stand for here.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed form the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_make::loft::{Section, loft_to_point_tangent};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_testkit::bodies::made::block;

#[test]
fn a_loft_cut_to_a_nearly_centred_tangent_tip_keeps_the_pole() {
    let doc = Document::default();
    for ([x, z], [dx, dz]) in [([7.0, 3.0], [-1e-10, -2e-10]), ([0.0, 0.0], [2e-10, 1e-10])] {
        let what = format!("at ({x}, {z}) off by ({dx}, {dz})");
        let at = |o: [f64; 3], zv: [f64; 3]| {
            Frame::new(
                Point3::new(o[0], o[1], o[2]),
                Vec3::new(zv[0], zv[1], zv[2]),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap()
        };
        let mm = Length::from_mm;
        let cube = block(
            &at([x - 3.0, 0.0, z - 3.0], [0.0, 0.0, 1.0]),
            [mm(6.0), mm(4.0), mm(6.0)],
            &doc,
        )
        .unwrap()
        .body;
        // the circle in the plane y = 0 about (x, 0, z), the tip a unit above it
        let section = Section::new(
            at([x, 0.0, z], [0.0, 1.0, 0.0]),
            vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
        );
        let tip = Point3::new(x + dx, 1.0, z + dz);
        let loft = loft_to_point_tangent(&section, tip, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{what}: loft {e:?}"))
            .body;
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let cut = boolean(&cube, &loft, BooleanOp::Subtract, &mut cx)
            .unwrap_or_else(|e| panic!("{what}: cut {e:?}"))
            .body;
        let report = scx_check::check(&cut, &mut cx, Scope::Full).unwrap();
        assert!(
            report.list.is_empty() && report.undecided.is_empty() && report.class == Class::Solid,
            "{what}: {report:?}"
        );
        let shells: usize = cut
            .regions()
            .filter(|r| r.is_solid())
            .map(|r| r.shells().count())
            .sum();
        assert_eq!(shells, 1, "{what}");
        let v = scx_mass::volume(
            &cut,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let want = 144.0 - 2.0 * PI / 3.0;
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{what}: {v} against {want}"
        );
    }
}
