// Written for solidcorex. Apache-2.0.
//! `face_point_clear_of_edges` (the pin's `query::api_queries::face_point_clear_of_edges`,
//! solidcore #33410): a pick point on a face clear of its edges. The pin's two ops tests
//! (`a_face_point_clear_of_edges_keeps_the_margin_from_the_exact_edges`,
//! `a_face_point_clear_of_edges_keeps_no_margin_from_a_seam`) with their closed-form answers,
//! and a pick past a round edge (a cylinder's cap), whose answer is clear of the circle by
//! exactly `reach` (not on the pick's radius: a pin bug carried, docs/12
//! `clear-point-past-round-edge-not-nearest`).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use scx_bodyq::{BodyqError, BodyqRefusal, face_point_clear_of_edges};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_testkit::bodies::made::{block, cylinder};

const REACH: f64 = 1.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn clear(
    body: &Brep,
    face: FaceId,
    near: [f64; 3],
    reach: f64,
) -> Result<Option<Point3>, BodyqError> {
    let [x, y, z] = near;
    face_point_clear_of_edges(
        body,
        face,
        Point3::new(x, y, z),
        reach,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

#[track_caller]
fn at(q: Point3, want: [f64; 3], tol: f64) {
    let [x, y, z] = want;
    assert!(
        q.distance(Point3::new(x, y, z)) < tol,
        "{q:?}, want {want:?}"
    );
}

/// A slab 40 by 30 by 0.5: the face's point nearest the pick when that is clear of its edges;
/// a pick past the top face's edge comes back square across from it, `reach` in from that
/// edge; one past a corner comes back at the clear region's corner, also when the pick is
/// already partly in from one of its edges; on the narrow end face (0.5 across) the margin is
/// half the room its middle has, a quarter of the thickness. Each answer to a double's
/// precision, as the straight edges allow. Bad input is refused.
#[test]
fn a_face_point_clear_of_edges_keeps_the_margin_from_the_exact_edges() {
    let m = block(
        &Frame::WORLD,
        [mm(40.0), mm(30.0), mm(0.5)],
        &Document::default(),
    )
    .unwrap();
    let (b, top, end) = (&m.body, m.faces.top, m.faces.sides[1]);
    let got = |f: FaceId, near: [f64; 3]| clear(b, f, near, REACH).unwrap().unwrap();

    // Clear already: the point itself.
    at(got(top, [20.0, 15.0, 0.5]), [20.0, 15.0, 0.5], 1e-9);
    // Above the face, clear of its edges: dropped straight onto it.
    at(got(top, [12.0, 7.0, 9.0]), [12.0, 7.0, 0.5], 1e-9);
    // 5 past the edge x = 40: back to x = 40 - reach, square across from the pick.
    at(got(top, [45.0, 15.0, 0.5]), [40.0 - REACH, 15.0, 0.5], 1e-9);
    // Past the corner (40, 30): the corner of the clear region (39, 29).
    at(got(top, [45.0, 35.0, 0.5]), [39.0, 29.0, 0.5], 1e-9);
    // Past the edge x = 40 but already half of `reach` in from the edge y = 30: the nearest
    // clear point is still (39, 29), a full `reach` in from the first edge and only half of it
    // further from the second.
    at(got(top, [45.0, 29.5, 0.5]), [39.0, 29.0, 0.5], 1e-9);
    // The end face x = 40 is 0.5 across: its margin is a quarter of that, 0.125, from z = 0.5.
    at(got(end, [40.0, 15.0, 3.0]), [40.0, 15.0, 0.375], 1e-9);

    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            clear(b, top, [0.0; 3], bad),
            Err(BodyqError::Refused(BodyqRefusal::BadOption {
                name: "reach"
            }))
        );
    }
    let gone = FaceId::from_raw(99);
    assert!(matches!(
        clear(b, gone, [0.0; 3], REACH),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { .. }))
    ));
    assert_eq!(
        clear(b, top, [f64::NAN, 0.0, 0.0], REACH),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
}

/// The wall of a cylinder (radius 5, height 10, its seam at +x): the seam runs between two
/// sides of the wall itself, so a pick on it is clear and stays, and a pick near the top rim on
/// the seam comes back `reach` below the rim (narrowed to an eighth of the margin at most),
/// still on the seam line. Picks every 1/64 turn round the wall's middle stay where they are.
#[test]
fn a_face_point_clear_of_edges_keeps_no_margin_from_a_seam() {
    let m = cylinder(&Frame::WORLD, mm(5.0), mm(10.0), &Document::default()).unwrap();
    let (b, wall) = (&m.body, m.faces.wall);
    for k in 0..64 {
        let (s, c) = scx_num::fmath::sin_cos(f64::from(k) * std::f64::consts::TAU / 64.0);
        let near = [5.0 * c, 5.0 * s, 5.0];
        at(clear(b, wall, near, REACH).unwrap().unwrap(), near, 1e-9);
    }
    let q = clear(b, wall, [5.0, 0.0, 9.5], REACH).unwrap().unwrap();
    assert!(
        (10.0 - REACH - REACH / 8.0..=10.0 - REACH).contains(&q.z),
        "{q:?}"
    );
    assert!((q.x - 5.0).abs() < 1e-6 && q.y.abs() < 1e-6, "{q:?}");
}

/// A pick past the round rim of a cylinder's top cap (radius 5, reach 1): the answer is clear
/// of the rim by exactly the margin (radius 4, to a double's precision, as the search narrows to
/// it). It is not the nearest clear point (radius 4 on the pick's own radius, angle 0.7): the
/// pin's route reads the way in at a coarse clear point, not at the pick, and lands at angle
/// 0.766 (pin 6ead6f50ca, (2.882871, 2.772914, 10)); scx's interior samples differ, so it lands
/// at 0.782. docs/12 `clear-point-past-round-edge-not-nearest` (carried for parity).
#[test]
fn a_pick_past_a_round_edge_comes_back_clear_by_the_margin() {
    let m = cylinder(&Frame::WORLD, mm(5.0), mm(10.0), &Document::default()).unwrap();
    let (b, top) = (&m.body, m.faces.top);
    let (s, c) = scx_num::fmath::sin_cos(0.7);
    let q = clear(b, top, [8.0 * c, 8.0 * s, 12.0], REACH)
        .unwrap()
        .unwrap();
    assert!((q.z - 10.0).abs() < 1e-12, "{q:?}");
    let r = scx_num::fmath::hypot(q.x, q.y);
    assert!((r - (5.0 - REACH)).abs() < 1e-9, "{q:?}: radius {r}");
    // The pin's rule, carried: off the pick's radius, toward the coarse clear point.
    let angle = scx_num::fmath::atan2(q.y, q.x);
    assert!((0.7..0.8).contains(&angle), "{q:?}: angle {angle}");
}
