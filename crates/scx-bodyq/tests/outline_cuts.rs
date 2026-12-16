// Written for solidcorex. Apache-2.0.
//! `outline_cuts` (the pin's ops `measure::Body::outline_cuts` tests,
//! `solidcore-ops/src/measure.rs`): where the rim of a set of faces cuts an outline in a plane.
//! A meeting inside a rim edge is cut on the face across it; one at a vertex is cut once.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::common;

use scx_bodyq::{BodyqError, BodyqRefusal, outline_cuts};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cone, cut_sphere};

fn cuts(
    body: &Brep,
    faces: &[FaceId],
    outline: &Curve,
    interval: [f64; 2],
    on: [f64; 3],
    normal: [f64; 3],
) -> Result<Vec<f64>, BodyqError> {
    outline_cuts(
        body,
        faces,
        outline,
        &Extent1d::new(interval[0], interval[1]).unwrap(),
        Point3::new(on[0], on[1], on[2]),
        Vec3::new(normal[0], normal[1], normal[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn close(cuts: &[f64], want: &[f64]) -> bool {
    cuts.len() == want.len() && cuts.iter().zip(want).all(|(a, b)| (a - b).abs() <= 1e-9)
}

/// After the pin's `outline_cuts_of_a_sphere_with_a_hole_are_the_contour_s_closed_form_angles`,
/// on a ball of radius 5 cut by the plane y = 3: seen along z, its contour is the circle of
/// radius 5 in z = 0, which the cut's rim (the circle of radius 4 in y = 3) crosses at
/// (+-4, 3, 0). Those meetings are cut on the disc across the rim, at atan2(3, 4) and its
/// mirror; the sphere's seam is on the sphere on both sides and cuts nothing.
#[test]
fn outline_cuts_of_a_cut_sphere_are_the_contour_s_closed_form_angles() {
    let doc = Document::default();
    let made = cut_sphere(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(3.0),
        &doc,
    )
    .unwrap();
    let contour =
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap());
    let turn = std::f64::consts::TAU;
    let got = cuts(
        &made.body,
        &[made.faces.sphere],
        &contour,
        [0.0, turn],
        [0.0; 3],
        [0.0, 0.0, 1.0],
    )
    .unwrap();
    // atan2(3, 4), as the pin writes it
    let near = 0.643_501_108_793_284_4;
    assert!(close(&got, &[near, std::f64::consts::PI - near]), "{got:?}");
}

/// The pin's `outline_cuts_of_a_cut_cone_keep_only_its_own_silhouette` (its second body): a
/// frustum of base radius 4 and top radius 1, 6 high, has its apex at z = 8, and its right
/// silhouette seen along y runs from the apex to (4, 0, 0). The top rim meets it at (1, 0, 6), a
/// quarter of the way, and the base rim at its end; the rims' other meetings with y = 0 are on
/// the mirror silhouette and cut nothing.
#[test]
fn outline_cuts_of_a_cone_keep_only_its_own_silhouette() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let made = cone(&Frame::WORLD, [mm(4.0), mm(1.0)], mm(6.0), &doc).unwrap();
    let silhouette =
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 8.0), Vec3::new(4.0, 0.0, -8.0)).unwrap());
    let got = cuts(
        &made.body,
        &[made.faces.wall],
        &silhouette,
        [0.0, 1.0],
        [0.0; 3],
        [0.0, 1.0, 0.0],
    )
    .unwrap();
    assert!(close(&got, &[0.25, 1.0]), "{got:?}");
}

/// The pin's `outline_cuts_at_a_vertex_cut_once`: the unit cube's front face, y = 0, and the
/// line through (-1, 0, 0) along x in z = 0. The face's bottom edge lies on it from the
/// origin to (1, 0, 0) and its upright edges end at those corners; each corner is one cut.
#[test]
fn outline_cuts_at_a_vertex_cut_once() {
    let body = common::unit_cube();
    let front = front_face(&body);
    let line =
        Curve::Line(Line::new(Point3::new(-1.0, 0.0, 0.0), Vec3::new(3.0, 0.0, 0.0)).unwrap());
    let got = cuts(
        &body,
        &[front],
        &line,
        [0.0, 1.0],
        [0.0; 3],
        [0.0, 0.0, 1.0],
    )
    .unwrap();
    assert!(close(&got, &[1.0 / 3.0, 2.0 / 3.0]), "{got:?}");
}

/// The pin's `outline_cuts_refuse_what_they_cannot_read`: a face the body does not have, a
/// point or normal that is not finite, and a normal of no direction.
#[test]
fn outline_cuts_refuse_what_they_cannot_read() {
    let body = common::unit_cube();
    let front = front_face(&body);
    let line =
        Curve::Line(Line::new(Point3::new(-1.0, 0.0, 0.0), Vec3::new(3.0, 0.0, 0.0)).unwrap());
    let missing = FaceId::from_raw(9999);
    assert_eq!(
        cuts(
            &body,
            &[missing],
            &line,
            [0.0, 1.0],
            [0.0; 3],
            [0.0, 0.0, 1.0]
        ),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(missing)
        }))
    );
    for bad in [f64::NAN, f64::INFINITY] {
        assert_eq!(
            cuts(
                &body,
                &[front],
                &line,
                [0.0, 1.0],
                [bad, 0.0, 0.0],
                [0.0, 0.0, 1.0]
            ),
            Err(BodyqError::Refused(BodyqRefusal::NotFinite))
        );
        assert_eq!(
            cuts(
                &body,
                &[front],
                &line,
                [0.0, 1.0],
                [0.0; 3],
                [0.0, bad, 1.0]
            ),
            Err(BodyqError::Refused(BodyqRefusal::NotFinite))
        );
    }
    assert_eq!(
        cuts(&body, &[front], &line, [0.0, 1.0], [0.0; 3], [0.0; 3]),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
}

/// A meeting inside a rim edge is cut where the outline meets the surface of the face across
/// the edge, so an outline that passes the edge's point within the edge's coincidence but runs
/// parallel to that face, off it, meets it nowhere: `NoCut`, naming the edge and the face. The
/// unit cube's top face as the set, its front edge (along x at y = 0, z = 1) met by the plane
/// x = 1/2 at (1/2, 0, 1), and the outline the line along z at y = `off` in that plane, so the
/// front face (y = 0) lies across the edge. The edge is recorded 1e-3 wide, so its coincidence
/// is 1e-3 while the face is met to the document's resolution (1e-5): at 5e-4 the outline
/// passes the edge's point (the meeting is wanted) and still misses the face; on the face it
/// cuts there, and past the coincidence it passes the edge by and cuts nothing.
#[test]
fn an_outline_off_the_face_across_a_rim_edge_is_no_cut() {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;
    use std::sync::Arc;
    let cube = common::unit_cube();
    let at_top_front = |b: &Brep| {
        b.edges()
            .find(|e| {
                let (p, q) = (e.start().point(), e.end().point());
                [p, q]
                    .iter()
                    .all(|r| r.y.abs() < 1e-9 && (r.z - 1.0).abs() < 1e-9)
            })
            .unwrap()
            .id()
    };
    let loose = at_top_front(&cube);
    let mut draft = cube.edit();
    draft.edge_mut(loose).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
        basis: Basis::Measured,
    }));
    let body = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let top = body
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                let e = u.edge();
                (e.start().point().z - 1.0).abs() < 1e-9 && (e.end().point().z - 1.0).abs() < 1e-9
            })
        })
        .unwrap()
        .id();
    let front = front_face(&body);
    let ask = |off: f64| {
        let line =
            Curve::Line(Line::new(Point3::new(0.5, off, -1.0), Vec3::new(0.0, 0.0, 3.0)).unwrap());
        cuts(
            &body,
            &[top],
            &line,
            [0.0, 1.0],
            [0.5, 0.0, 0.0],
            [1.0, 0.0, 0.0],
        )
    };
    // on the front face: cut where the line crosses the edge (z = -1 + 3 s = 1 at s = 2/3)
    let on_it = ask(0.0).unwrap();
    assert!(close(&on_it, &[2.0 / 3.0]), "{on_it:?}");
    let missed = ask(5e-4);
    let Err(BodyqError::Refused(BodyqRefusal::NoCut { edge, face })) = missed else {
        panic!("{missed:?}");
    };
    assert_eq!((edge, face), (loose, front));
    // past the edge's coincidence the line passes it by
    assert_eq!(ask(2e-3).unwrap(), Vec::<f64>::new());
}

/// The face whose edges all lie in y = 0.
fn front_face(body: &Brep) -> FaceId {
    body.faces()
        .find(|f| {
            f.uses().all(|u| {
                let e = u.edge();
                e.start().point().y.abs() < 1e-9 && e.end().point().y.abs() < 1e-9
            })
        })
        .unwrap()
        .id()
}

/// A sheet's free edge is on the rim of its face (the pin's `rim_edges`: a face of the set
/// uses it once), and no face lies across it, so where an outline crosses it nothing says
/// which way the faces go on: `OneSided`, naming the edge (the pin's `across`, "a rim edge
/// without exactly one face across it"; SolidCraft's dimension of a sphere face copied out as
/// a sheet). The square sheet [0, 2] x [0, 2] in z = 0, both sides the outside; the outline is
/// the line along y in the plane x = 1, which meets the edge y = 0 first, at (1, 0, 0).
#[test]
fn an_outline_across_a_sheets_free_edge_is_one_sided() {
    use scx_brep::{Draft, EdgeGeom, EdgeShape, FaceRecord, RegionId, ShellRecord, VertexRecord};
    use scx_surface::{Plane, Surface};
    let doc = Document::default();
    let mut draft = Draft::new();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let corners = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]];
    let v: Vec<_> = corners
        .iter()
        .map(|c| {
            draft
                .add_vertex(VertexRecord::new(Point3::new(c[0], c[1], 0.0)))
                .unwrap()
        })
        .collect();
    let edges: Vec<_> = (0..4)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            let (p, q) = (Point3::new(a[0], a[1], 0.0), Point3::new(b[0], b[1], 0.0));
            draft
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(Line::new(p, q - p).unwrap()),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                    [v[i], v[(i + 1) % 4]],
                ))
                .unwrap()
        })
        .collect();
    let surface = Surface::Plane(Plane::new(Frame::WORLD));
    let ring: Vec<_> = edges.iter().map(|&e| (e, Sense::Forward)).collect();
    let loops = draft.exact_loops(&surface, &[ring], &doc).unwrap();
    let face = draft
        .add_face(FaceRecord::new(surface, [outside, outside], loops))
        .unwrap();
    let sheet = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let rim = scx_bodyq::rim_edges(&sheet, &[face]).unwrap();
    assert_eq!(rim, edges, "every free edge is on the rim");
    let line =
        Curve::Line(Line::new(Point3::new(1.0, -1.0, 0.0), Vec3::new(0.0, 4.0, 0.0)).unwrap());
    let got = cuts(
        &sheet,
        &[face],
        &line,
        [0.0, 1.0],
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    );
    assert_eq!(
        got,
        Err(BodyqError::Refused(BodyqRefusal::OneSided {
            edge: edges[0]
        }))
    );
}
