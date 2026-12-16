// Written for solidcorex. Apache-2.0.
//! A round hole tangent to a wall's end face (SolidCraft sc-911 G26 [42],
//! `a_round_hole_touching_a_walls_end_at_a_closed_corner_stays_a_hole_of_the_wall`, PF4747):
//! a wall 1 thick ending at `x = 119 - 0.25 / sqrt 2` less a cylinder of radius 4 across it whose
//! centre lies 4 in from the end, so the hole touches the end face along one line.
//!
//! The wall between the hole and the end is thinner than the resolution along that line, so it
//! is opened (the mouth, PF2786; Brett's sub-resolution ruling 12-10 (a), (b)): two lines on the
//! cylinder where it stands the zone off the end plane, `z = 20 +- sqrt(2 r zone - zone^2)`, the
//! end face cut back between them. The hole's circles stay radius 4 exactly; the mouth's
//! vertices stand on the circles, the zone inside the end plane (the end face's edges hold them
//! within the resolution). The opened strip is named (`FeatureRemoved`, `Opened`) and recorded:
//! its area is the wall's thickness times the chord, `1 x 2 sqrt(2 r zone - zone^2)`. The pin
//! keeps the touch instead (the end face split at the tangent line, a pinch); scx's answer is
//! the coordinator's ruling A of 12-16 (route-tradeoffs).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Removal, Scratch, Settings, WarningKind};
use scx_brep::{Document, EdgeShape};
use scx_check::Contacts;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

#[test]
fn a_hole_tangent_to_a_walls_end_opens_a_mouth_the_zone_wide_and_names_it() {
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let end = 119.0 - 0.25 / 2f64.sqrt();
    let (r, x0) = (4.0, 100.0);
    let corner = Frame::new(Point3::new(x0, -0.5, 10.0), Vec3::Z, Vec3::X).unwrap();
    let size = [end - x0, 1.0, 20.0].map(Length::from_mm);
    let wall = block(&corner, size, &doc).unwrap().body;
    let axis = Frame::new(Point3::new(end - r, -3.0, 20.0), Vec3::Y, Vec3::X).unwrap();
    let tool = cylinder(&axis, Length::from_mm(r), Length::from_mm(6.0), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&wall, &tool, BooleanOp::Subtract, &mut cx).unwrap();
    scx_check::contract(&done.body, &mut cx, Contacts::Refused).unwrap();

    // The strip opened, named and recorded: the wall's thickness times the mouth's chord.
    let half = (2.0 * r * zone - zone * zone).sqrt();
    let opened: Vec<_> = done
        .report
        .warnings
        .iter()
        .filter(|w| {
            matches!(
                w.kind,
                WarningKind::FeatureRemoved {
                    how: Removal::Opened
                }
            )
        })
        .collect();
    assert_eq!(opened.len(), 1, "{:?}", done.report.warnings);
    let [removed] = done.body.removed() else {
        panic!("removed {:?}", done.body.removed());
    };
    assert_eq!(removed.how, Removal::Opened);
    assert!(
        (removed.area - 2.0 * half).abs() <= 1e-9,
        "area {}",
        removed.area
    );

    // The hole's circles radius 4 exactly; the mouth's two lines along y, the zone inside the
    // end plane, at the chord's ends.
    let (mut circles, mut mouth) = (0, 0);
    for e in done.body.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            continue;
        };
        let (s, t) = (e.start().point(), e.end().point());
        match curve {
            Curve::Circle(c) => {
                assert_eq!(c.radius().mm(), r);
                circles += 1;
            }
            Curve::Line(_) if (s.y - t.y).abs() > 0.99 && s.x < end && s.x > end - 1e-3 => {
                assert!(
                    (s.x - (end - zone)).abs() <= 1e-12 && (t.x - s.x).abs() <= 1e-12,
                    "{s:?} {t:?}"
                );
                assert!(((s.z - 20.0).abs() - half).abs() <= 1e-9, "{s:?}");
                mouth += 1;
            }
            _ => {}
        }
    }
    assert_eq!((circles, mouth), (2, 2));

    // The volume: the wall less the disc through it, within the opened strip's bound.
    let v = scx_mass::volume(
        &done.body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let exact = (end - x0) * 20.0 - PI * r * r;
    assert!(
        (v - exact).abs() <= removed.bound + 1e-9 * exact,
        "{v} vs {exact}"
    );
}
