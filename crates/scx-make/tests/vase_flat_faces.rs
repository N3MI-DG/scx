// Written for solidcorex. Apache-2.0.
//! A vase revolved a whole turn: its two discs are flat, its cones and its arc's wall are not.
//! The arc's wall is a revolution whose face box runs a few ulps past the image's knots.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::{Running, face_plane_normal, iso_grid};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The vase, `[0, 20]` wide at its top and revolved about the frame's y.
fn vase() -> Brep {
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
    revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// Every face of the vase answers whether it is flat: the discs with their outward normals
/// along the axis, the cones and the arc's wall with none (the arc's wall was once refused).
#[test]
fn a_revolved_vase_answers_which_faces_are_flat() {
    let body = vase();
    // The axis is the frame's y.
    let axis = Vec3::new(0.0, 1.0, 0.0);
    let mut flat = Vec::new();
    for f in body.faces() {
        let n = face_plane_normal(&body, f.id(), &mut Budget::unlimited(), &Stop::new())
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

/// The iso lines of the arc's wall, a face of a whole turn on a revolution: three circles and
/// three meridians, each circle whole and closed, every end the surface's point there.
#[test]
fn a_revolved_vases_curved_wall_has_its_iso_lines() {
    let body = vase();
    let mut walls = 0;
    for f in body.faces() {
        if !matches!(f.surface(), Surface::Procedural(_)) {
            continue;
        }
        walls += 1;
        let lines = iso_grid(&body, f.id(), 3, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(lines.len(), 6, "{lines:?}");
        for l in &lines {
            let (span, i) = (l.piece.span, l.piece.interval);
            let at = |t: f64| match l.running {
                Running::U => Point2::new(t, l.fixed),
                Running::V => Point2::new(l.fixed, t),
            };
            let ends = [(i.min(), span.min()), (i.max(), span.max())].map(|(c, s)| {
                let p = l.piece.curve.point(c);
                assert!(p.distance(f.surface().point(at(s))) < 1e-11, "{l:?}");
                p
            });
            if l.running == Running::U {
                assert!((span.max() - span.min() - 1.0).abs() < 1e-14, "{span:?}");
                assert!(ends[0].distance(ends[1]) < 1e-11, "{l:?}");
            }
        }
    }
    assert_eq!(walls, 1);
}
