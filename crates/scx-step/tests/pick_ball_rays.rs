// Written for solidcorex. Apache-2.0.
//! Rays cast straight down on a block askew in a ball: a ray that crosses
//! the ball's sphere outside the face it bounds is not searched for a dip toward it.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EntityKind};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn square_prism(frame: &Frame, h: f64, height: f64) -> Brep {
    let d = Document::default();
    let c = [[-h, -h], [h, -h], [h, h], [-h, h]];
    let segs = (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i][0], c[i][1]),
                Point2::new(c[(i + 1) % 4][0], c[(i + 1) % 4][1]),
            )
        })
        .collect();
    let r = Region::new(segs, vec![], d.resolution()).unwrap();
    scx_make::extrude(
        &r,
        frame,
        scx_make::Span {
            start: Length::from_mm(0.0),
            end: Length::from_mm(height),
        },
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

/// The rays that pick a face, and the work the picks charged, of 400 rays straight down.
fn cast(b: &Brep) -> (usize, u64) {
    let mut budget = Budget::unlimited();
    let mut hits = 0;
    for i in 0..20 {
        for j in 0..20 {
            let (x, y) = (
                -15.0 + 30.0 * f64::from(i) / 19.0,
                -15.0 + 30.0 * f64::from(j) / 19.0,
            );
            let p = scx_bodyq::pick(
                b,
                Point3::new(x, y, 100.0),
                Vec3::new(0.0, 0.0, -1.0),
                EntityKind::Face,
                Length::from_mm(0.0),
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            hits += usize::from(!p.is_empty());
        }
    }
    (hits, budget.used())
}

/// A block 28 x 28 x 22 on a plane square to (1, 2, 2), less what lies outside a ball 35 about
/// its middle: 400 rays down pick the same 281 rays, and the picks' work is the count of the
/// faces' crossings and boundary approaches, and the two ends of each ray that crosses the
/// sphere outside the face (340 units of the 12916; 35016 when every such ray also searched it
/// for a dip).
#[test]
fn rays_crossing_a_ball_outside_its_face_search_no_dip() {
    let (part, _, _) = askew_ball_part();
    assert_eq!(cast(&part), (281, 12916));
}

/// The block askew in the ball, its frame and the ball's centre.
fn askew_ball_part() -> (Brep, Frame, Point3) {
    let n = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let askew = Frame::new(
        Point3::new(3.0, -4.0, 5.0),
        n,
        Vec3::new(2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0),
    )
    .unwrap();
    let prism = square_prism(&askew, 14.0, 22.0);
    let middle = Point3::new(3.0, -4.0, 5.0) + n * 11.0;
    let ball = run(|cx| {
        scx_make::sphere(
            &Frame::new(middle, Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(17.5),
            cx,
        )
    })
    .unwrap()
    .body;
    let part = run(|cx| boolean(&prism, &ball, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    (part, askew, middle)
}

/// A ray from 0.05 mm inside a corner's spherical face, headed for the sphere's point below the
/// block's base (which the block cuts away), crosses the sphere only outside the face it starts
/// by: at an aperture of 0.1 mm it still picks that face at its origin, depth 0.
#[test]
fn a_ray_starting_by_a_balls_face_picks_it_at_its_origin() {
    let (part, askew, middle) = askew_ball_part();
    // The corner's direction from the centre, in the block's frame (14, 14, 11 of its half).
    let (x, y, z) = (askew.x().as_vec(), askew.y().as_vec(), askew.z().as_vec());
    let u = (x * 14.0 + y * 14.0 + z * 11.0)
        .normalized()
        .unwrap()
        .as_vec();
    let origin = middle + u * (17.5 - 0.05);
    let below = middle - z * 17.5;
    let picks = scx_bodyq::pick(
        &part,
        origin,
        below - origin,
        EntityKind::Face,
        Length::from_mm(0.1),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let at_origin: Vec<_> = picks.iter().filter(|p| p.depth.abs() <= 1e-9).collect();
    assert!(
        !at_origin.is_empty() && at_origin.iter().all(|p| p.distance <= 0.1),
        "{picks:?}"
    );
}
