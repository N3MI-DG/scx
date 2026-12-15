// Written for solidcorex. Apache-2.0.
//! PF4402: a shell of a swept tube, its wall a whole turn held as a procedural sweep. The
//! shell reads the wall on its net (`read_nets`), a net closed across its ends with no period
//! recorded; the wall's new seam is the offset net's line at the start of the direction it
//! closes across, as on a net that records its period.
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
    assert!(
        b.faces()
            .any(|f| matches!(f.surface(), Surface::Procedural(_)))
    );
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
    // The pin's counts on the same tube (read from STEP): five faces, six edges, four vertices.
    assert_eq!(n, [5, 6, 4]);
    // The cavity, the solid less the shell, is the pin's to its digits: the pin's
    // 2356.194392698197 - 490.8476215696857 (its read of the wall's net is 1e-4 under the
    // tube's 750 pi, and its shell by the same).
    let solid = vol(&b);
    assert!(
        (solid - 750.0 * std::f64::consts::PI).abs() < 1e-9 * solid,
        "{solid}"
    );
    let cavity = solid - vol(&done.body);
    let pin = 2_356.194_392_698_197 - 490.847_621_569_685_7;
    assert!((cavity - pin).abs() < 1e-9 * pin, "{cavity} vs {pin}");
}
