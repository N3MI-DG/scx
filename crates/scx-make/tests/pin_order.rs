// Written for solidcorex. Apache-2.0.
//! The primitives number their faces, edges and vertices as the pin numbers its own (PF4812):
//! a design saved on the pin that picks a face, edge or vertex of a box, cylinder, cone,
//! torus or wedge by index finds the same one here. Every expectation is the pin's, read by a
//! pin probe (SolidCraft's `box_solid`, `cylinder`, `wedge` and solidcore's `make_cylinder`,
//! `make_cone`, `make_torus`, `make_wedge`): face by face its outward normal (a plane's) or its
//! kind, edge by edge its two ends in the pin's direction, vertex by vertex its point.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// Each face: its plane's outward normal, or the kind of its curved surface.
#[derive(Debug, PartialEq)]
enum Is {
    Plane([f64; 3]),
    Cylinder,
    Cone,
    Torus,
}

fn round(v: f64) -> f64 {
    (v * 1e3).round() / 1e3 + 0.0
}

fn faces(b: &Brep) -> Vec<Is> {
    b.faces()
        .map(|f| match f.surface() {
            // The primitives place each plane with its z out of the solid.
            Surface::Plane(p) => {
                let n = *p.frame().z();
                Is::Plane([n.x, n.y, n.z].map(round))
            }
            Surface::Cylinder(_) => Is::Cylinder,
            Surface::Cone(_) => Is::Cone,
            Surface::Torus(_) => Is::Torus,
            other => panic!("{other:?}"),
        })
        .collect()
}

fn p(q: Point3) -> [f64; 3] {
    [q.x, q.y, q.z].map(round)
}

/// Each edge's start and end, collapsed edges left out (the pin has none).
fn edges(b: &Brep) -> Vec<[[f64; 3]; 2]> {
    b.edges()
        .filter(|e| !matches!(e.shape(), scx_brep::EdgeShape::Collapsed))
        .map(|e| [p(e.start().point()), p(e.end().point())])
        .collect()
}

fn vertices(b: &Brep) -> Vec<[f64; 3]> {
    b.vertices().map(|v| p(v.point())).collect()
}

fn doc() -> Document {
    Document::default()
}

#[test]
fn a_box_is_numbered_as_the_pin_numbers_a_box() {
    let b = scx_make::block(
        &Frame::WORLD,
        [mm(10.0), mm(20.0), mm(30.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let pl = Is::Plane;
    assert_eq!(
        faces(&b),
        [
            pl([0.0, 0.0, 1.0]),
            pl([0.0, 1.0, 0.0]),
            pl([-1.0, 0.0, 0.0]),
            pl([0.0, -1.0, 0.0]),
            pl([1.0, 0.0, 0.0]),
            pl([0.0, 0.0, -1.0]),
        ]
    );
    let v = [
        [0.0, 20.0, 30.0],
        [0.0, 0.0, 30.0],
        [10.0, 0.0, 30.0],
        [10.0, 20.0, 30.0],
        [10.0, 20.0, 0.0],
        [0.0, 20.0, 0.0],
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
    ];
    assert_eq!(vertices(&b), v);
    let pin = [
        [0, 1],
        [1, 2],
        [2, 3],
        [3, 0],
        [4, 3],
        [4, 5],
        [5, 0],
        [5, 6],
        [6, 1],
        [6, 7],
        [7, 2],
        [7, 4],
    ];
    assert_eq!(edges(&b), pin.map(|[a, z]| [v[a], v[z]]));
}

#[test]
fn a_cylinder_and_a_cone_are_numbered_as_the_pin_numbers_them() {
    let cx = &mut PlainCx::new();
    let cylinder = scx_make::cylinder(&Frame::WORLD, mm(5.0), mm(10.0), &mut cx.cx(&doc()))
        .unwrap()
        .body;
    let frustum = scx_make::cone(
        &Frame::WORLD,
        [mm(5.0), mm(2.0)],
        mm(10.0),
        &mut cx.cx(&doc()),
    )
    .unwrap()
    .body;
    let (up, down) = (Is::Plane([0.0, 0.0, 1.0]), Is::Plane([0.0, 0.0, -1.0]));
    assert_eq!(faces(&cylinder), [Is::Cylinder, up, down]);
    let (up, down) = (Is::Plane([0.0, 0.0, 1.0]), Is::Plane([0.0, 0.0, -1.0]));
    assert_eq!(faces(&frustum), [Is::Cone, up, down]);
    // The seam, the bottom rim, the top rim.
    for (b, top) in [(&cylinder, 5.0), (&frustum, 2.0)] {
        let (low, high) = ([5.0, 0.0, 0.0], [top, 0.0, 10.0]);
        assert_eq!(edges(b), [[low, high], [low, low], [high, high]]);
        assert_eq!(vertices(b), [low, high]);
    }
    // To an apex: the seam then the rim; the wall then the base.
    let apex = scx_make::cone(
        &Frame::WORLD,
        [mm(5.0), mm(0.0)],
        mm(10.0),
        &mut cx.cx(&doc()),
    )
    .unwrap()
    .body;
    assert_eq!(faces(&apex), [Is::Cone, Is::Plane([0.0, 0.0, -1.0])]);
    let (rim, tip) = ([5.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
    assert_eq!(edges(&apex), [[rim, tip], [rim, rim]]);
    assert_eq!(vertices(&apex), [rim, tip]);
}

#[test]
fn a_torus_has_its_meridian_before_its_equator_as_the_pin() {
    let b = scx_make::torus(
        &Frame::WORLD,
        mm(10.0),
        mm(2.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    assert_eq!(faces(&b), [Is::Torus]);
    // The meridian (radius 2 about the tube's centre) first, then the outer equator.
    let radii: Vec<f64> = b
        .edges()
        .map(|e| match e.shape() {
            scx_brep::EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => c.radius().mm(),
            other => panic!("{other:?}"),
        })
        .collect();
    assert_eq!(radii, [2.0, 12.0]);
}

#[test]
fn a_wedge_is_numbered_as_the_pin_numbers_a_wedge() {
    let b = scx_make::wedge(
        &Frame::WORLD,
        [mm(10.0), mm(20.0), mm(30.0)],
        [mm(2.0), mm(6.0)],
        [mm(0.0), mm(30.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let kinds = faces(&b);
    // The sides on x = size and x = 0 lean in towards the top; then z = 0, the base, the top,
    // z = size.
    let Is::Plane(px) = kinds[0] else { panic!() };
    let Is::Plane(nx) = kinds[1] else { panic!() };
    assert!(px[0] > 0.9 && nx[0] < -0.9, "{kinds:?}");
    assert_eq!(
        kinds[2..],
        [
            Is::Plane([0.0, 0.0, -1.0]),
            Is::Plane([0.0, -1.0, 0.0]),
            Is::Plane([0.0, 1.0, 0.0]),
            Is::Plane([0.0, 0.0, 1.0]),
        ]
    );
    let v = [
        [10.0, 0.0, 30.0],
        [10.0, 0.0, 0.0],
        [6.0, 20.0, 0.0],
        [6.0, 20.0, 30.0],
        [0.0, 0.0, 0.0],
        [2.0, 20.0, 0.0],
        [0.0, 0.0, 30.0],
        [2.0, 20.0, 30.0],
    ];
    assert_eq!(vertices(&b), v);
    let pin = [
        [0, 1],
        [2, 1],
        [3, 2],
        [0, 3],
        [4, 5],
        [6, 4],
        [7, 6],
        [5, 7],
        [1, 4],
        [2, 5],
        [6, 0],
        [3, 7],
    ];
    assert_eq!(edges(&b), pin.map(|[a, z]| [v[a], v[z]]));
}
