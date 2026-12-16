// Written for solidcorex. Apache-2.0.
//! Pin PR #25381 (#24937, #25109), pin tests `solidcore-ops/tests/prism.rs::
//! a_plane_holding_a_face_of_the_body_sections_it_in_that_face` and
//! `a_section_that_stays_open_is_refused_where_it_stays_open` (the round-seam test of the same
//! PR is in scx-blend). The pin's `plane_section_regions` is scx's.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanError, plane_section_regions, section};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::block;

fn plane(o: [f64; 3], n: [f64; 3]) -> Plane {
    let x = if n[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    Plane::new(
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(n[0], n[1], n[2]),
            Vec3::new(x[0], x[1], x[2]),
        )
        .unwrap(),
    )
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&f, size, &doc).unwrap().body
}

fn regions(body: &Brep, by: &Plane, doc: Document) -> Result<Vec<Region>, BooleanError> {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    plane_section_regions(body, by, &mut cx)
}

/// Pin #25381 (#24937): the box (0,0,0) to (20,10,5) has one face in each of z = 5, z = 0 and
/// x = 0. The section by a plane holding a face is that face as one region: 20 x 10 = 200 (top
/// and bottom) and 10 x 5 = 50 (the end), to 1e-9; a plane just outside (z = 5.5) has no region.
#[test]
fn probe3_plane_holding_a_face_sections_it_in_that_face() {
    let doc = Document::default();
    let body = cuboid([0.0; 3], [20.0, 10.0, 5.0], doc);
    for (by, expected) in [
        (plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]), 200.0),
        (plane([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 200.0),
        (plane([0.0; 3], [1.0, 0.0, 0.0]), 50.0),
    ] {
        let cut = regions(&body, &by, doc).unwrap();
        assert_eq!(cut.len(), 1, "{expected}");
        let area: f64 = cut.iter().map(Region::area).sum();
        assert!((area - expected).abs() < 1e-9, "{area} vs {expected}");
    }
    assert!(
        regions(&body, &plane([0.0, 0.0, 5.5], [0.0, 0.0, 1.0]), doc)
            .unwrap()
            .is_empty()
    );
}

/// Pin #25381 (#25109): the sheet of the one face [0, 4] x [0, 3] sectioned by the plane x = 1
/// is a curve that bounds no area, so the pin refuses it as `SectionOpen` sited at x = 1, z = 0,
/// y = 0 or 3, with no joint and the remedy `Unsupported`. scx refuses every sheet's regions as
/// a named unsupported case; the sheet here is the box's section by z = 0.5, which lies in
/// [0, 4] x [0, 3] of that plane. Asserts only the refusal (the kind differs by design).
#[test]
fn probe3_open_section_of_a_sheet_is_refused() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [4.0, 3.0, 1.0], doc);
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let by = Surface::Plane(plane([0.0, 0.0, 0.5], [0.0, 0.0, 1.0]));
    let sheet = section(&b, &by, &mut cx).unwrap().body;
    let refused = regions(&sheet, &plane([1.0, 0.0, 0.0], [1.0, 0.0, 0.0]), doc);
    assert!(refused.is_err(), "{refused:?}");
}
