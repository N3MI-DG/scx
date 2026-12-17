// Written for solidcorex. Apache-2.0.
//! PF4953: the slab under an emboss's marks (`scx_offset::slab_under`, the pin's
//! `emboss_slab_under`, #21347) on a pointed dome: a cubic from (20, 0) through (20, 20) and
//! (10, 25) to the tip (0, 30), revolved about the axis. A mark whose box covers the tip has
//! no slab: the piece reaches the pole, where the pin never offsets, and the emboss refuses.
#![allow(clippy::expect_used, clippy::indexing_slicing)]

use scx_bodyq::closest_to_point;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::Turn;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{NoCroppedSlab, slab_under};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The dome about z, and its curved face.
fn dome(cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::cubic(p(20.0, 0.0), p(20.0, 20.0), p(10.0, 25.0), p(0.0, 30.0)),
        Segment::line(p(0.0, 30.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], cx.doc.resolution()).expect("the profile");
    // the profile's y along world z, revolved about it
    let axis = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).expect("a frame");
    let body = scx_make::revolve(&region, &axis, Turn::Full, cx)
        .expect("the dome")
        .body;
    let face = body
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .expect("the curved face")
        .id();
    (body, face)
}

/// A `w` x `h` rectangle centred at `(x, y)` on the plane z = 40.
fn mark(x: f64, y: f64, w: f64, h: f64, cx: &Cx<'_>) -> Region {
    let (a, b) = (0.5 * w, 0.5 * h);
    let c = [
        p(x - a, y - b),
        p(x + a, y - b),
        p(x + a, y + b),
        p(x - a, y + b),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    Region::new(segs, vec![], cx.doc.resolution()).expect("the mark")
}

fn top() -> Frame {
    Frame::new(Point3::new(0.0, 0.0, 40.0), Vec3::Z, Vec3::X).expect("a frame")
}

/// The dome's point nearest `q`.
fn pick(body: &Brep, face: FaceId, q: Point3) -> Point3 {
    closest_to_point(
        body,
        &[face],
        &[],
        q,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .expect("a foot")
    .expect("a member")
    .point
}

/// A mark over the tip: the piece under its box reaches the pole.
#[test]
fn a_mark_over_a_domes_tip_has_no_slab() {
    run(|cx| {
        let (body, face) = dome(cx);
        let at = pick(&body, face, Point3::new(0.0, 0.0, 40.0));
        let marks = [mark(0.0, 0.0, 2.0, 2.0, cx)];
        let got = slab_under(&body, face, at, &top(), &marks, -0.2, 1.0, cx).expect("an answer");
        assert_eq!(got.err(), Some(NoCroppedSlab::Pole));
    });
}
