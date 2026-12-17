// Written for solidcorex. Apache-2.0.
//! An extruded ellipse sliver cut by a box keeps its wall as the NURBS net it is (row
//! `PF5121`, Brett's `stacked_ovals`).
//!
//! The ellipse `x = 10 cos t, y = 15 sin t` from `y = 0` to `y = 1` lies within 1.3e-6 of its
//! circle of curvature (radius 22.5) there: inside the zone, but no circle. The pin's Boolean
//! copies each face through `CopyAndAddAnalytics`, whose `Cone::is_nurb_surface_cone` requires
//! the net's iso curves to be circles within its scaled zero, so it keeps the net; a STEP file
//! then writes the wall as a B-spline surface, not a `CYLINDRICAL_SURFACE`.
//!
//! **Truth.** The region under the arc from `x = 0` has area
//! `10 (sqrt(224/225) / 2 + 7.5 asin(1/15))`; the box keeps the slab `z` in `[0, 5]`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Span, block, extrude};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn sliver() -> Brep {
    let t1 = fmath::asin(1.0_f64 / 15.0);
    let p2 = Point2::new(10.0 * fmath::cos(t1), 1.0);
    let s = (10.0 - p2.x) / (-10.0 * fmath::sin(t1));
    let p1 = Point2::new(10.0, 1.0 + s * 15.0 * fmath::cos(t1));
    let (o, p0, top) = (
        Point2::new(0.0, 0.0),
        Point2::new(10.0, 0.0),
        Point2::new(0.0, 1.0),
    );
    let outer = vec![
        Segment::line(o, p0),
        Segment::conic(p0, p1, p2, fmath::cos(0.5 * t1)).unwrap(),
        Segment::line(p2, top),
        Segment::line(top, o),
    ];
    with_cx(|cx| {
        let region = Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(10.0));
        extrude(&region, &Frame::WORLD, span, cx).unwrap().body
    })
}

fn slab() -> Brep {
    let f = Frame::new(
        Point3::new(-1.0, -1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        block(&f, [12.0, 3.0, 5.0].map(Length::from_mm), cx)
            .unwrap()
            .body
    })
}

#[test]
fn an_extruded_ellipse_sliver_cut_by_a_box_keeps_its_net() {
    let body = sliver();
    let nets = |b: &Brep| {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .count()
    };
    assert_eq!(nets(&body), 1);
    let cut = with_cx(|cx| boolean(&body, &slab(), BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    assert_eq!(nets(&cut), 1, "the wall keeps its net");
    assert!(
        !cut.faces()
            .any(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_))),
        "no cylinder or cone read in the sliver"
    );
    let area = 10.0 * (0.5 * (224.0_f64 / 225.0).sqrt() + 7.5 * fmath::asin(1.0_f64 / 15.0));
    let v = scx_mass::volume(
        &cut,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (v - 5.0 * area).abs() < 1e-6 * area,
        "{v} vs {}",
        5.0 * area
    );
}
