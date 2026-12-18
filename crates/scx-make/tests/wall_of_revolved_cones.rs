// Written for solidcorex. Apache-2.0.
//! The wall between a revolved solid's two cone faces read as an offset wall in closed form
//! only where it is one (PF4587, t2's review 1218zz18): a tapered wall whose inner cone runs
//! the other sense, and a wall running down past the inner cone's apex, are not; a true
//! parallel wall whose inner cone runs the other sense is.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::{Relation, WallLimits, WallReading, read_wall};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_make::{Turn, Wall, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The limits `scx-bodyq`'s `tests/wall_read.rs` reads with.
const LIMITS: WallLimits = WallLimits {
    min_thickness: 0.1,
    max_thickness: 10.0,
    max_draft_degrees: 10.0,
    slack: 1e-6,
    tolerance: 0.05,
    tolerance_share: 0.01,
};

/// The closed polygon of (radius, z) points revolved a whole turn about z (the XZ plane,
/// its normal -y), and the faces of its segments 0 and 2.
fn revolved(points: [(f64, f64); 4]) -> (Brep, FaceId, FaceId) {
    let doc = Document::default();
    let p = |i: usize| Point2::new(points[i % 4].0, points[i % 4].1);
    let segments = (0..4).map(|i| Segment::line(p(i), p(i + 1))).collect();
    let region = Region::new(segments, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let made = revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc)).unwrap();
    let face = |i: usize| match &made.faces.walls[0][i] {
        Wall::Face(f) => *f,
        other => panic!("segment {i}: {other:?}"),
    };
    let (a, b) = (face(0), face(2));
    (made.body, a, b)
}

fn read(b: &Brep, fa: FaceId, fb: FaceId) -> WallReading {
    read_wall(b, fa, fb, &LIMITS, &mut Budget::new(u64::MAX), &Stop::new())
        .unwrap()
        .unwrap()
}

/// t2's tapered solid: the outer cone widens by `slope` per mm up, the inner narrows by it,
/// so the wall thickens from 2 at the foot to `2 + 20 slope` at the top. The inner cone
/// runs the reversed sense, its stored slope of the outer's sign; read along its frame's z
/// it looked parallel and gave Exact 2 with bound 0. The wall reads whole, but its relation
/// is not Exact.
#[test]
fn a_tapered_wall_with_a_reversed_inner_cone_is_not_an_offset_wall() {
    for slope in [0.001, 0.002, 0.003] {
        let rise = 10.0 * slope;
        let (body, outer, inner) = revolved([
            (12.0, 0.0),
            (12.0 + rise, 10.0),
            (10.0 - rise, 10.0),
            (10.0, 0.0),
        ]);
        let r = read(&body, outer, inner);
        let [_, least, most] = r.thickness.unwrap();
        assert!(most - least > slope, "slope {slope}: {r:?}");
        assert_eq!(r.relation, Relation::Unproved, "slope {slope}: {r:?}");
    }
}

/// A true parallel wall, both cones widening by 0.1 per mm up: the inner runs the reversed
/// sense, so its stored slope has the outer's sign along a frame z of the same direction.
/// The wall is an offset wall, `2 cos(atan 0.1)` thick everywhere.
#[test]
fn a_parallel_wall_with_a_reversed_inner_cone_is_an_offset_wall() {
    let (body, outer, inner) = revolved([(12.0, 0.0), (13.0, 10.0), (11.0, 10.0), (10.0, 0.0)]);
    let r = read(&body, outer, inner);
    let truth = 2.0 / 1.01_f64.sqrt();
    match r.relation {
        Relation::Exact { thickness, bound } => {
            assert!((thickness - truth).abs() <= 1e-9, "{r:?}");
            assert!(bound <= 1e-9, "{r:?}");
        }
        _ => panic!("{r:?}"),
    }
}

/// t2's apex solid: two cones at 45°, the outer 3 at z = 0, the inner 1, the wall √2 thick
/// where both are, but the outer runs down to z = -2.1, below the inner's apex at z = -1.
/// There the outer's nearest point on the inner cone is the apex, √2.5 and more away, so
/// the wall is not an offset wall.
#[test]
fn a_wall_running_past_the_inner_cones_apex_is_not_an_offset_wall() {
    let (body, outer, inner) = revolved([(0.9, -2.1), (6.0, 3.0), (5.0, 4.0), (0.01, -0.99)]);
    let r = read(&body, outer, inner);
    assert_eq!(r.relation, Relation::Unproved, "{r:?}");
}
