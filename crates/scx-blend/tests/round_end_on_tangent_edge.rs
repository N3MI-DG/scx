// Written for solidcorex. Apache-2.0.
//! Row PF4403: a round whose rail ends a hair off the end face's edge (SolidCraft's
//! 2362cb7b62b7, d46132e4f50e and 2fb4973e5f1c fillets). A cylinder (radius 24.75, z 7.5 to
//! 30) on a 45 degree cone frustum (z 0 to 7.5) with a dovetail bar along +x (y +-4.67 at
//! z 0 widening to +-9 at z 7.5) welded on. The bar's side meets the cone in a hyperbola,
//! a concave edge; rounded at radius 13, the round runs up the cone to its circle with the
//! cylinder and ends on the cylinder there. Its rail on the cone ends 9e-7 off that circle,
//! where the circle crosses the round 4.2e-5 farther along, almost tangent to it. The pin's
//! result has one vertex there (its tolerance 8e-5); the cut ends at the rail's end, with no
//! sliver of the cylinder between. Truth: the pin's volume on the same body, Full-clean.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// The cylinder on its frustum with the dovetail bar, and the bar's `y < 0` side's edge on
/// the cone.
fn body() -> (Brep, EdgeId) {
    let doc = Document::default();
    let p = Point2::new;
    let pts = [
        p(0.0, 0.0),
        p(17.25, 0.0),
        p(24.75, 7.5),
        p(24.75, 30.0),
        p(0.0, 30.0),
    ];
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let axis = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let turned = revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    // the bar: its sides lean 30 degrees out from the vertical
    let (low, high) = (9.0 - 7.5 / 3f64.sqrt(), 9.0);
    let q = Point3::new;
    let corners = [
        q(0.0, -low, 0.0),
        q(110.0, -low, 0.0),
        q(110.0, low, 0.0),
        q(0.0, low, 0.0),
        q(0.0, -high, 7.5),
        q(110.0, -high, 7.5),
        q(110.0, high, 7.5),
        q(0.0, high, 7.5),
    ];
    let rings = [
        vec![3, 2, 1, 0],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    let body = with_cx(|cx| {
        let bar = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        boolean(&turned, &bar, BooleanOp::Union, cx).unwrap().body
    });
    // the hyperbola: its middle on the cone and on the bar's y < 0 side
    let edge = body
        .edges()
        .find(|x| match x.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                let on_cone = ((m.x * m.x + m.y * m.y).sqrt() - (17.25 + m.z)).abs() < 1e-6;
                m.y < 0.0 && m.z > 1e-6 && m.z < 7.5 - 1e-6 && on_cone
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (body, edge)
}

#[test]
fn round_ending_a_hair_off_the_end_faces_edge_ends_on_it() {
    let (body, edge) = body();
    // the pin's operand and result (SolidCraft's 2362cb7b62b7): 8 faces to 9
    let (pin_before, pin_after) = (62925.580347669, 62977.571629666);
    let before = vol(&body);
    assert!((before - pin_before).abs() < 1e-6, "operand {before}");
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(13.0)),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend(&body, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Solid);
    assert_eq!(out.faces().count(), body.faces().count() + 1);
    let after = vol(&out);
    assert!((after - pin_after).abs() < 1e-6, "result {after}");
}
