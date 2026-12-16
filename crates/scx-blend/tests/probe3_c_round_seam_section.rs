// Written for solidcorex. Apache-2.0.
//! Pin PR #25381 (#25109), pin test `solidcore-ops/tests/prism.rs::
//! a_plane_through_a_rounds_tangent_seam_sections_the_body_once`: the 10 mm cube with its
//! vertical edge at x = 0, y = 0 rounded to radius 2 has the round's axis at (2, 2); the round
//! meets the face y = 0 along the line x = 2, y = 0 (its tangent seam). On the plane x = 2 the
//! section is the whole square 0 <= y <= 10, 0 <= z <= 10: one region of area 100 to 1e-9,
//! though the seam is an edge of both the round and the face y = 0.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::plane_section_regions;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_surface::Plane;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The edge whose curve's middle is nearest `q`, within 0.1.
fn edge_near(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 0.1, "no edge near {q:?}: {}", best.0);
    best.1.unwrap()
}

/// Pin #25381 (#25109): one region of 10 x 10 = 100 on the plane x = 2 through the round's seam.
#[test]
fn probe3_plane_through_a_rounds_tangent_seam_sections_the_body_once() {
    let doc = Document::default();
    let cube = made::block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
        .unwrap()
        .body;
    let edge = edge_near(&cube, Point3::new(0.0, 0.0, 5.0));
    let asks = [BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let body = {
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend(&cube, &asks, &mut cx).unwrap().done.body
    };
    let f = Frame::new(
        Point3::new(2.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cut = plane_section_regions(&body, &Plane::new(f), &mut cx).unwrap();
    assert_eq!(cut.len(), 1);
    let area: f64 = cut.iter().map(Region::area).sum();
    assert!((area - 100.0).abs() < 1e-9, "{area}");
}
