// Written for solidcorex. Apache-2.0.
//! PF5307, PF4953: an emboss on a swept wall offsets only the part of the wall under the mark
//! (`scx_offset::slab_under`, the pin's `emboss_slab_under`, #23360), not the whole
//! wall. SolidCraft's `an_emboss_on_a_swept_wall_is_built` from plain values: a circle of radius
//! 4 swept along the cubic through (0, 0, 0), (0, 0, 20), (15, 0, 35), (40, 0, 40); a 3 x 4
//! mark on the front plane y = -40, raised 1 onto the wall.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::closest_to_point;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::{PathFrame, Shape, Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{NoCroppedSlab, slab_under};
use scx_paths::{PathPiece, PathSeg, PointPath, SpaceBezier, sweep_point_path};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The pipe and its wall (its one face not on a plane).
fn pipe(cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let res = cx.doc.resolution();
    let circle = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), 4.0, Sense::Forward)],
        vec![],
        res,
    )
    .unwrap();
    let xy = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = SpaceBezier::new(&[
        [0.0, 0.0, 0.0, 1.0],
        [0.0, 0.0, 20.0, 1.0],
        [15.0, 0.0, 35.0, 1.0],
        [40.0, 0.0, 40.0, 1.0],
    ])
    .unwrap();
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![PathSeg::Bezier(span)])],
    };
    let body = sweep_point_path(
        &circle,
        &xy,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        cx,
        &mut Budget::unlimited(),
    )
    .unwrap()
    .body;
    let wall = body
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    (body, wall)
}

/// A `w` x `h` rectangle centred at `(x, y)`.
fn rect(x: f64, y: f64, w: f64, h: f64, cx: &Cx<'_>) -> Region {
    let (a, b) = (0.5 * w, 0.5 * h);
    let c = [
        Point2::new(x - a, y - b),
        Point2::new(x + a, y - b),
        Point2::new(x + a, y + b),
        Point2::new(x - a, y + b),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    Region::new(segs, vec![], cx.doc.resolution()).unwrap()
}

/// The front plane: origin (0, -40, 0), x along x, y along z (its normal -y).
fn front() -> Frame {
    Frame::new(
        Point3::new(0.0, -40.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap()
}

/// The pick: the wall's point nearest (0, -40, 7), as SolidCraft's test picks it.
fn pick(body: &Brep, wall: FaceId) -> Point3 {
    closest_to_point(
        body,
        &[wall],
        &[],
        Point3::new(0.0, -40.0, 7.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap()
    .point
}

/// The emboss as SolidCraft builds it on a freeform face: the slab between offsets -0.2 and 1
/// of the wall under the mark (the slab reaches 0.2 into the pipe, `overlap` of a depth of 1),
/// the mark's prism along the sketch normal cut by it, joined to the pipe. What it adds is the
/// pin's 12.402194 (SolidCraft's test asserts 12.402 to 1e-3). The box under the mark crosses
/// the pipe twice, front and back: only the front piece, nearest the pick, is raised, so the
/// slab lies on y < 0 and the pipe's far side stays as it was.
#[test]
fn an_emboss_on_a_swept_wall_offsets_only_the_part_under_the_mark() {
    run(|cx| {
        let (body, wall) = pipe(cx);
        let at = pick(&body, wall);
        let plane = front();
        let mark = [rect(0.0, 7.0, 3.0, 4.0, cx)];
        let slab = slab_under(&body, wall, at, &plane, &mark, -0.2, 1.0, cx)
            .unwrap()
            .unwrap();
        let prism = extrude(
            &mark[0],
            &plane,
            Span::new(Length::from_mm(-100.0), Length::from_mm(100.0)),
            cx,
        )
        .unwrap()
        .body;
        let piece = boolean(&prism, &slab, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let joined = boolean(&body, &piece, BooleanOp::Union, cx).unwrap().body;
        let added = volume(&joined) - volume(&body);
        // 3 x 4 raised 1 is 12 on a flat face; the wall curves away under the mark.
        let bx = slab.bounding_box().unwrap();
        assert!((added - 12.402194).abs() < 1e-3, "{added}");
        assert!(bx.max().y < 0.0, "{bx:?}");
    });
}

/// A mark whose box misses the pipe leaves no piece.
#[test]
fn a_mark_off_the_wall_has_no_piece() {
    run(|cx| {
        let (body, wall) = pipe(cx);
        let at = pick(&body, wall);
        let mark = [rect(-30.0, 7.0, 3.0, 4.0, cx)];
        let got = slab_under(&body, wall, at, &front(), &mark, -0.2, 1.0, cx).unwrap();
        assert_eq!(got.err(), Some(NoCroppedSlab::NoPiece));
    });
}
