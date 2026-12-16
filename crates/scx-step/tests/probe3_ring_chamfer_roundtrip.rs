// Written for solidcorex. Apache-2.0.
//! The pin's #29928 (solidcore#3656): both ring chamfers of an annulus, taken through a STEP
//! round trip, are deleted by Delete Face and the sharp end comes back.
//!
//! Pin test: SolidCraft's kernel `delete_face.rs`,
//! `deleting_both_ring_chamfers_from_an_imported_annulus_restores_the_sharp_end`. The annulus
//! is the half-section `(6, 0) (12, 0) (12, 7) (11, 8) (7, 8) (6, 7)` turned about z. After the
//! STEP round trip the pin has 6 faces and the two chamfer cones are distinct faces; deleting
//! both leaves 4 faces, 6 edges, 4 vertices, 1 shell, 2 cylinders, the corners
//! `(6, 0, 8)` and `(12, 0, 8)` on the boundary, a clean check and volume
//! `8 pi (12^2 - 6^2)` within 1e-6.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::delete_faces;
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::parse;
use scx_planar::{Region, Segment};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{ReadOptions, import};
use scx_surface::Surface;

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The half-section `(rho, z)` turned a whole turn about z.
fn turned(section: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let pts: Vec<Point2> = section.iter().map(|p| Point2::new(p[0], p[1])).collect();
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
    revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn reopened(b: &Brep) -> Brep {
    let text = run(|cx| {
        write_bodies(
            "SolidCraft",
            &[Body::new("annulus", b)],
            &WriteOptions::default(),
            cx,
        )
    })
    .unwrap()
    .into_parts()
    .0
    .text;
    let ex = parse(&text)
        .unwrap_or_else(|e| panic!("{}", e.one_line()))
        .exchange;
    let opts = ReadOptions::default().assuming_units(scx_p21::units::Units::default());
    let imp = run(|cx| import(&ex, &opts, cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1);
    imp.built.into_iter().next().unwrap().body
}

/// Whether some edge of `b` is a curve through `(radius, 0, z)` (a circle's middle there is
/// at a radius from the axis and a height).
fn has_circle(b: &Brep, radius: f64, z: f64) -> bool {
    b.edges().any(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => {
            let q = curve.point(interval.mid());
            (fmath::hypot(q.x, q.y) - radius).abs() < 1e-6 && (q.z - z).abs() < 1e-6
        }
        EdgeShape::Collapsed => false,
    })
}

/// The pin's `deleting_both_ring_chamfers_from_an_imported_annulus_restores_the_sharp_end`
/// (#29928).
#[test]
#[ignore = "PF5026 #29928 counts differ"]
fn probe3_both_ring_chamfers_of_an_imported_annulus_deleted() {
    let bevelled = turned(&[
        [6.0, 0.0],
        [12.0, 0.0],
        [12.0, 7.0],
        [11.0, 8.0],
        [7.0, 8.0],
        [6.0, 7.0],
    ]);
    let imported = reopened(&bevelled);
    assert_eq!(imported.faces().count(), 6);
    let chamfers: Vec<FaceId> = imported
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(chamfers.len(), 2, "{chamfers:?}");

    let healed = run(|cx| delete_faces(&imported, &chamfers, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    assert_eq!(
        (
            healed.faces().count(),
            healed.edges().count(),
            healed.vertices().count(),
            healed.shells().count()
        ),
        (4, 6, 4, 1)
    );
    let cylinders = healed
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .count();
    assert_eq!(cylinders, 2);
    for radius in [6.0, 12.0] {
        assert!(has_circle(&healed, radius, 8.0), "no rim at r {radius}");
    }
    let report = run(|cx| scx_check::check(&healed, cx, Scope::Full)).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{report:?}"
    );
    let expected = 8.0 * (12.0 * 12.0 - 6.0 * 6.0) * PI;
    let measured = volume(
        &healed,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (measured - expected).abs() < 1e-6,
        "{measured} vs {expected}"
    );
}
