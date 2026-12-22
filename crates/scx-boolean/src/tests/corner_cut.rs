// Written for solidcorex. Apache-2.0.
//! PF3718: which two crossings of a section cut a corner of a face off
//! ([`crate::faceface::cuts_off_corner`]), on the corner at the origin of a unit block, where
//! three edges and three faces meet. The Boolean the rule is for is `tests/wedge_tip.rs`.

use scx_brep::Document;
use scx_brep::{Brep, EdgeId, Face, VertexId};
use scx_num::vector3d::Point3;

use super::{pt, unit};
use crate::contact::On;
use crate::faceface::cuts_off_corner;

fn vertex_at(body: &Brep, p: Point3) -> VertexId {
    body.vertices().find(|v| v.point() == p).unwrap().id()
}

/// The edge from the origin along axis `i`.
fn axis_edge(body: &Brep, i: usize) -> EdgeId {
    let mut far = [0.0; 3];
    far[i] = 1.0;
    let ends = [vertex_at(body, pt([0.0; 3])), vertex_at(body, pt(far))];
    body.edges()
        .find(|e| ends.iter().all(|v| e.ends().contains(v)))
        .unwrap()
        .id()
}

/// The face at the origin holding the edges along the axes `i` and `j`.
fn face_of(body: &Brep, i: usize, j: usize) -> Face<'_> {
    let (e, f) = (axis_edge(body, i), axis_edge(body, j));
    body.faces()
        .find(|g| {
            [e, f]
                .iter()
                .all(|&e| body.edge(e).unwrap().fins().any(|x| x.face == g.id()))
        })
        .unwrap()
}

/// Inside edge `edge`, `t` along it.
fn inside(edge: EdgeId, t: f64) -> On {
    On::Edge { edge, t }
}

#[test]
fn a_crossing_on_each_of_a_corner_s_two_edges_cuts_it_off() {
    let body = unit(Document::default());
    let corner = [On::Vertex(vertex_at(&body, pt([0.0; 3])))];
    let [x, y, _] = [0, 1, 2].map(|i| axis_edge(&body, i));
    let face = face_of(&body, 0, 1);
    let (on_x, on_y) = ([inside(x, 0.2)], [inside(y, 0.2)]);
    assert!(cuts_off_corner(face, &corner, [&on_x, &on_y]));
    assert!(cuts_off_corner(face, &corner, [&on_y, &on_x]));
}

/// A bowed edge can cross the section twice: that cuts a stretch of the edge off and leaves
/// the corner, whichever of the two edges it is.
#[test]
fn two_crossings_of_one_edge_do_not_cut_its_corner_off() {
    let body = unit(Document::default());
    let corner = [On::Vertex(vertex_at(&body, pt([0.0; 3])))];
    let face = face_of(&body, 0, 1);
    for i in [0, 1] {
        let e = axis_edge(&body, i);
        let (near, far) = ([inside(e, 0.2)], [inside(e, 0.7)]);
        assert!(!cuts_off_corner(face, &corner, [&near, &far]), "edge {i}");
    }
    // One crossing at both edges and one more on the first: the second edge has none of its own.
    let [x, y] = [0, 1].map(|i| axis_edge(&body, i));
    let (both, on_x) = ([inside(x, 0.2), inside(y, 0.2)], [inside(x, 0.7)]);
    assert!(!cuts_off_corner(face, &corner, [&both, &on_x]));
}

/// Two edges that end at the vertex but bound different corners there: the pair is a corner of
/// one of the three faces only. Nor is a crossing at the vertex's edge and one on none.
#[test]
fn crossings_on_edges_of_two_corners_cut_neither_off() {
    let body = unit(Document::default());
    let corner = [On::Vertex(vertex_at(&body, pt([0.0; 3])))];
    let [x, y, z] = [0, 1, 2].map(|i| axis_edge(&body, i));
    let (on_x, on_y, on_z) = ([inside(x, 0.2)], [inside(y, 0.2)], [inside(z, 0.2)]);
    let bottom = face_of(&body, 0, 1);
    assert!(!cuts_off_corner(bottom, &corner, [&on_x, &on_z]));
    assert!(!cuts_off_corner(bottom, &corner, [&on_z, &on_y]));
    assert!(cuts_off_corner(
        face_of(&body, 0, 2),
        &corner,
        [&on_x, &on_z]
    ));
    // The operand has a crossing on one side only; the other is on the other operand.
    assert!(!cuts_off_corner(bottom, &corner, [&on_x, &[]]));
    // The crossings are on the corner's edges, but the point cut obliquely is another vertex.
    let other = [On::Vertex(vertex_at(&body, pt([1.0, 0.0, 0.0])))];
    assert!(!cuts_off_corner(bottom, &other, [&on_x, &on_y]));
}
