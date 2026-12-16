// Written for solidcorex. Apache-2.0.
//! PF4402: a shell of a swept tube, its wall a whole turn on a net closed across its ends; the
//! wall's new seam is the offset net's line at the start of the direction it closes across.
//! Since PF4644 the wall is the pin's exact oblique extrusion of the circle (a rational net,
//! `create_linear_sweep`), not a procedural sweep read on its net.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Orientation, Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;

/// A circle of radius 5 in the plane z = 0 swept as drawn (not turned to the path) along the
/// line to `(10, 0, 30)`: a slanted tube, its wall a sweep.
fn tube() -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let pieces = [Piece::Line {
        from: p(0.0, 0.0, 0.0),
        to: p(10.0, 0.0, 30.0),
    }];
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    let outer = vec![Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward)];
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let plane = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    sweep(
        &region,
        &plane,
        &path,
        &PathFrame::Shaped(Shape {
            orientation: Orientation::Parallel {
                least_crossing: 0.0,
            },
            ..Shape::PLAIN
        }),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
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

/// The start cap, at z = 0.
fn start_cap(b: &Brep) -> scx_brep::FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => s.frame().origin().z.abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

#[test]
fn a_swept_tube_shells_with_its_seam_on_the_wall_net() {
    let b = tube();
    assert!(b.faces().any(|f| matches!(f.surface(), Surface::Nurbs(_))));
    let doc = Document::default();
    let done = shell(
        &b,
        &[start_cap(&b)],
        Length::from_mm(-0.5),
        Join::Extend,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let n = [
        done.body.faces().count(),
        done.body.edges().count(),
        done.body.vertices().count(),
    ];
    // The pin's counts on its own tube: five faces, six edges, four vertices.
    assert_eq!(n, [5, 6, 4]);
    let solid = vol(&b);
    assert!(
        (solid - 750.0 * std::f64::consts::PI).abs() < 1e-9 * solid,
        "{solid}"
    );
    // The cavity, the solid less the shell, is the tube's offset: a cylinder along the path
    // whose section square to it is the ellipse (semi-axes 5 and 5 cos t, cos t = 30 /
    // sqrt(1000)) offset 0.5 inward, area pi a b - 0.5 P + pi 0.25 (P its perimeter), over the
    // height 29.5 (the far cap moved in), read on horizontal sections: area / cos t * 29.5 =
    // 1865.3468448103. Both kernels fit the inner wall: the pin's shell of its own exact tube
    // gives 1865.3455815008, 1.3e-3 under (1e-6 mm over the inner wall's ~990 mm2); scx's
    // must be no further from the truth than the pin's.
    let cavity = solid - vol(&done.body);
    let truth = 1_865.346_844_810_317_6;
    let pin = 1_865.345_581_500_811;
    assert!(
        (cavity - truth).abs() <= (pin - truth).abs(),
        "{cavity} vs {truth} (pin {pin})"
    );
}
