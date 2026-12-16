// Written for solidcorex. Apache-2.0.
//! The NURBS twin of a body (`scx_bodyq::nurbs_twin`, row PF4726): every analytic face
//! rewritten as its exact image in the same uv, ids kept, the asked faces left alone.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::{Kept, nurbs_twin};
use scx_brep::{Brep, Document};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::Surface;
use scx_testkit::bodies::made::{cylinder, sphere, torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Each rewritten face of `twin` is NURBS and meets `body`'s face at a grid of its box's
/// parameters within `tol`.
fn same_points(body: &Brep, twin: &Brep, tol: f64) {
    for f in body.faces() {
        let (Some(g), Some(b)) = (twin.face(f.id()), f.uv_box()) else {
            panic!("face {:?}: no twin face by its id, or no box", f.id());
        };
        for i in 0..=4 {
            for j in 0..=4 {
                let uv = Point2::new(
                    b.min().x + (b.max().x - b.min().x) * f64::from(i) / 4.0,
                    b.min().y + (b.max().y - b.min().y) * f64::from(j) / 4.0,
                );
                let (p, q) = (f.surface().point(uv), g.surface().point(uv));
                let d = p.distance(q);
                assert!(d <= tol, "face {:?} at {uv:?}: {d:e}", f.id());
            }
        }
    }
}

#[test]
fn a_cylinder_s_twin_is_nurbs_on_every_face_at_the_same_points() {
    let doc = Document::default();
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc).unwrap();
    let t = nurbs_twin(&m.body, &[]).unwrap();
    assert_eq!(t.rewritten.len(), m.body.faces().len());
    assert!(t.kept.is_empty(), "{:?}", t.kept);
    assert!(
        t.body
            .faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    same_points(&m.body, &t.body, 1e-12);
}

#[test]
fn a_sphere_s_and_a_torus_s_twins_cross_their_seams() {
    let doc = Document::default();
    let s = sphere(&Frame::WORLD, mm(4.0), &doc).unwrap();
    let t = nurbs_twin(&s.body, &[]).unwrap();
    assert_eq!(t.rewritten.len(), s.body.faces().len());
    same_points(&s.body, &t.body, 1e-12);
    let r = torus(&Frame::WORLD, mm(10.0), mm(2.0), &doc).unwrap();
    let t = nurbs_twin(&r.body, &[]).unwrap();
    assert_eq!(t.rewritten.len(), r.body.faces().len());
    same_points(&r.body, &t.body, 1e-12);
}

#[test]
fn asked_faces_stay_and_a_twin_s_nurbs_faces_stay_as_they_are() {
    let doc = Document::default();
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc).unwrap();
    let t = nurbs_twin(&m.body, &[m.faces.top]).unwrap();
    assert_eq!(t.kept, vec![(m.faces.top, Kept::Asked)]);
    let top = t.body.face(m.faces.top);
    assert!(top.is_some_and(|f| matches!(f.surface(), Surface::Plane(_))));
    // the twin of a twin rewrites nothing: its NURBS faces are their own images
    let again = nurbs_twin(&t.body, &[]).unwrap();
    assert_eq!(again.rewritten, vec![m.faces.top]);
    assert_eq!(again.kept.len(), m.body.faces().len() - 1);
    assert!(again.kept.iter().all(|(_, k)| *k == Kept::Nurbs));
}
