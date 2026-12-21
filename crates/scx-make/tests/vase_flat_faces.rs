// Written for solidcorex. Apache-2.0.
//! A vase revolved a whole turn: its two discs are flat, its cones and its arc's wall are not.
//! The arc's wall is a revolution whose face box runs a few ulps past the image's knots.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::face_plane_normal;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// Every face of the vase answers whether it is flat: the discs with their outward normals
/// along the axis, the cones and the arc's wall with none (the arc's wall was once refused).
#[test]
fn a_revolved_vase_answers_which_faces_are_flat() {
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(25.0, -30.0)),
        Segment::arc(
            p(-16.0, -33.0),
            p(25.0, -30.0),
            p(15.0, -60.0),
            Sense::Reversed,
        ),
        Segment::line(p(15.0, -60.0), p(18.0, -80.0)),
        Segment::line(p(18.0, -80.0), p(0.0, -80.0)),
        Segment::line(p(0.0, -80.0), p(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc)).unwrap();
    // The axis is the frame's y.
    let axis = Vec3::new(0.0, 1.0, 0.0);
    let mut flat = Vec::new();
    for f in m.body.faces() {
        let n = face_plane_normal(&m.body, f.id(), &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("face {:?}: {e:?}", f.id()));
        if let Some(n) = n {
            assert!(
                n.cross(axis).length() < 1e-12,
                "face {:?} normal {n:?}",
                f.id()
            );
            flat.push(n.dot(axis).signum());
        }
    }
    flat.sort_by(f64::total_cmp);
    assert_eq!(flat, [-1.0, 1.0], "the two discs, one facing each way");
}
