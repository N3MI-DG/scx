// Written for solidcorex. Apache-2.0.
//! repin-c15, the pin's #34411: a convex body whose straight edges are degree-1 splines (a
//! loft's) is certified convex, so a slide takes its envelope, one shell, and not the union
//! of its face prisms. The pin's test slides a bar lofted at degree 1; scx's loft to a point
//! makes the same kind of edge (the rulings up from a section's corners, degree 1 across), so
//! the body here is a pyramid, against the closed form of a convex body slid: its volume plus
//! the slide's length times the area of its shadow along the slide (Cauchy-Cavalieri).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::loft::{LoftEnd, Section, loft_to_point};
use scx_make::{Motion, Route, sweep_solid};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

/// The pyramid on the rectangle `[-2, 2] x [-1.5, 1.5]` at `z = 0` up to the apex
/// `(1, 0.5, 5)`, lofted to its point.
fn pyramid() -> Brep {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let p = [
        Point2::new(-2.0, -1.5),
        Point2::new(2.0, -1.5),
        Point2::new(2.0, 1.5),
        Point2::new(-2.0, 1.5),
    ];
    let segments = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    loft_to_point(
        &[Section::new(frame, segments)],
        Point3::new(1.0, 0.5, 5.0),
        LoftEnd::Free,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The pyramid slid up its height and across it: one convex shell each time (the envelope
/// route), its volume `V + |v| A`, `V = 12 * 5 / 3 = 20`, `A` the shadow: the base, 12, along
/// z; the triangle of the base's width 3 and the apex's height 5, 7.5, along x.
#[test]
fn a_pyramid_with_straight_spline_rulings_slid_is_its_envelope() {
    let body = pyramid();
    let splines = body
        .edges()
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            )
        })
        .count();
    assert!(
        splines > 0,
        "the loft's rulings are splines, which the fix is about"
    );
    for (v, shadow) in [
        (Vec3::new(0.0, 0.0, 3.0), 12.0),
        (Vec3::new(3.0, 0.0, 0.0), 7.5),
    ] {
        let doc = Document::default();
        let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let s = sweep_solid(&body, &Motion::Translate(v), &mut cx).unwrap();
        assert_eq!(s.route, Route::Envelope, "{v:?}");
        let class = scx_check::check(&s.body, &mut cx, Scope::Import)
            .unwrap()
            .class;
        assert_eq!(class, Class::Solid, "{v:?}");
        let truth = 20.0 + 3.0 * shadow;
        let got = volume(&s.body);
        assert!(
            (got - truth).abs() <= 1e-8 * truth,
            "slid {v:?}: {got} against {truth}"
        );
    }
}
