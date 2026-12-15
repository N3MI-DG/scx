// Written for solidcorex. Apache-2.0.
//! PF4402 (SolidCraft's shell calls): a plate whose front face runs tangent into a rounded
//! corner, with a lip on top whose end stands on the tangent line, shelled open at the
//! bottom. Moved in, the lip's end and the round's tangent line part, and the front's
//! offset meets the top's along a new short edge between them (the pin's mitre vertex and
//! loop-gap segments, `scx_local`'s split "At the mitre"). Built from makers; the pin's
//! counts and volumes come from the same body written to STEP and shelled by solidcore.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The plate 50 x 40 x 10 (x -25..25, y -20..20) with its corner at (25, -20) rounded 4.5,
/// and a lip 1 wide and 1 high on three sides of its top (x -24..20.5 along the front and
/// back, x -24..-23 along the left): the front lip's end x = 20.5 stands on the line where
/// the front y = -20 turns into the round.
fn plate_with_lip() -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(-25.0, -20.0), p(20.5, -20.0)),
        Segment::arc(
            p(20.5, -15.5),
            p(20.5, -20.0),
            p(25.0, -15.5),
            Sense::Forward,
        ),
        Segment::line(p(25.0, -15.5), p(25.0, 20.0)),
        Segment::line(p(25.0, 20.0), p(-25.0, 20.0)),
        Segment::line(p(-25.0, 20.0), p(-25.0, -20.0)),
    ];
    let doc = Document::default();
    let r = Region::new(segs, vec![], doc.resolution()).unwrap();
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    with_cx(|cx| {
        let plate = scx_make::extrude(
            &r,
            &f,
            Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            cx,
        )
        .unwrap()
        .body;
        let block = |x: f64, y: f64, sx: f64, sy: f64, cx: &mut Cx<'_>| {
            let at = Frame::new(Point3::new(x, y, 10.0), Vec3::Z, Vec3::X).unwrap();
            let size = [sx, sy, 1.0].map(Length::from_mm);
            scx_make::block(&at, size, cx).unwrap().body
        };
        let front = block(-24.0, -20.0, 44.5, 1.0, cx);
        let back = block(-24.0, 19.0, 44.5, 1.0, cx);
        let left = block(-24.0, -20.0, 1.0, 40.0, cx);
        let lip = boolean(&front, &left, BooleanOp::Union, cx).unwrap().body;
        let lip = boolean(&lip, &back, BooleanOp::Union, cx).unwrap().body;
        boolean(&plate, &lip, BooleanOp::Union, cx).unwrap().body
    })
}

/// The face all of whose vertices lie at height `z`.
fn flat_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - z).abs() < 1e-9))
        .map(scx_brep::Face::id)
        .unwrap()
}

/// The shell open at the bottom, `t` in: its faces, edges and vertices and its volume
/// against the pin's (solidcore at the pin, the same body read from STEP), and the check.
fn held(t: f64, want: f64) {
    let b = plate_with_lip();
    let bottom = flat_at(&b, 0.0);
    let out = with_cx(|cx| shell(&b, &[bottom], Length::from_mm(t), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let counts = [
        out.faces().count(),
        out.edges().count(),
        out.vertices().count(),
    ];
    assert_eq!(counts, [29, 77, 51]);
    let v = volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

#[test]
fn a_lip_ending_on_a_rounds_tangent_line_shells_with_a_new_edge_between() {
    held(-0.25, 994.399_023_405_914_2);
}

#[test]
fn the_thinner_wall_splits_the_corner_the_same_way() {
    held(-0.125, 500.613_621_715_352_7);
}
