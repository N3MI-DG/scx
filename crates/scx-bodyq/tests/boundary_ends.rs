// Written for solidcorex. Apache-2.0.
//! `face_boundary_ends` and `cylinder_generator_meets_faces` (the pin's ops
//! `measure::Body::face_boundary_ends` and `measure::Body::cylinder_generator_meets_faces`,
//! #33269), on the bodies of SolidCraft's `exact_face_dimensions_*` tests in that PR: a
//! cylinder of radius 5 and height 8 about z, whole or cut by the plane x = 3, read at the
//! kernel calls those dimensions make (in the body's own frame).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::common;

use scx_bodyq::{BodyqError, BodyqRefusal, cylinder_generator_meets_faces, face_boundary_ends};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, cylinder, extrude};

const RADIUS: f64 = 5.0;
const HEIGHT: f64 = 8.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The whole cylinder: its body, wall and two caps.
fn whole() -> (Brep, FaceId, [FaceId; 2]) {
    let doc = Document::default();
    let c = cylinder(&Frame::WORLD, mm(RADIUS), mm(HEIGHT), &doc).unwrap();
    (c.body, c.faces.wall, [c.faces.bottom, c.faces.top])
}

/// The cylinder less x > 3: the flat at x = 3 between (3, -4) and (3, 4), and the round
/// wall from there round through (-5, 0).
fn cut() -> (Brep, FaceId, FaceId) {
    let doc = Document::default();
    let (a, b) = (Point2::new(3.0, -4.0), Point2::new(3.0, 4.0));
    let outline = vec![
        Segment::line(a, b),
        Segment::arc(Point2::new(0.0, 0.0), b, a, Sense::Forward),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let made = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(HEIGHT)), &doc).unwrap();
    let walls = &made.faces.walls[0];
    (made.body, walls[0], walls[1])
}

/// Whether the generator of the cylinder about z of radius 5 in the radial direction `way`
/// (a unit vector in z = 0) reaches `faces`, as SolidCraft's `OnCylinder::covers` asks.
fn covers(body: &Brep, faces: &[FaceId], way: Vec3) -> Result<bool, BodyqError> {
    // The pin's `cad_geom::cylinder::generator`: the point at the radius, and the normal of the
    // plane through it and the axis.
    let through = Point3::new(0.0, 0.0, 0.0) + way * RADIUS;
    cylinder_generator_meets_faces(
        body,
        faces,
        through,
        Vec3::Z,
        Vec3::Z.cross(way),
        mm(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

fn ends(body: &Brep, faces: &[FaceId], axis: Vec3) -> Result<Option<[Point3; 2]>, BodyqError> {
    face_boundary_ends(body, faces, axis, &mut Budget::unlimited(), &Stop::new())
}

fn turn(degrees: f64) -> Vec3 {
    let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
    Vec3::new(c, s, 0.0)
}

/// `exact_face_dimensions_read_both_cylinder_silhouettes`: the whole wall holds its
/// generator every way round, the seam's (+x) included, and spans z = 0 to 8 along its axis
/// (`OnCylinder::axial_span`).
#[test]
fn a_whole_cylinder_holds_every_generator_and_spans_its_height() {
    let (body, wall, _) = whole();
    for degrees in [0.0, 90.0, 180.0, 270.0, 33.0, -127.0] {
        assert!(covers(&body, &[wall], turn(degrees)).unwrap(), "{degrees}");
    }
    let [low, high] = ends(&body, &[wall], Vec3::Z).unwrap().unwrap();
    assert!(
        low.z.abs() <= 1e-12 && (high.z - HEIGHT).abs() <= 1e-12,
        "{low:?} {high:?}"
    );
}

/// `exact_face_dimensions_keep_silhouettes_far_from_the_origin`: the view along
/// (0.28, 0.96, 0) sees both silhouettes square to it on the wall. SolidCraft reads them in
/// the body's own frame, so the placement 1e12 away never reaches the kernel.
#[test]
fn both_silhouettes_square_to_a_slanted_view_lie_on_the_wall() {
    let (body, wall, _) = whole();
    let way = Vec3::new(0.96, -0.28, 0.0);
    assert!(covers(&body, &[wall], way).unwrap());
    assert!(covers(&body, &[wall], -way).unwrap());
}

/// `exact_face_dimensions_reach_the_extrema_of_round_planar_rims`: the caps' rims reach
/// -5 and 5 along (0.6, 0.8, 0), whatever angle their seams are at.
#[test]
fn the_caps_rims_reach_their_closed_form_extremes_along_a_slant() {
    let (body, _, caps) = whole();
    let across = Vec3::new(0.6, 0.8, 0.0);
    let [low, high] = ends(&body, &caps, across).unwrap().unwrap();
    let at = |p: Point3, x: f64, y: f64| (p.x - x).abs() <= 1e-12 && (p.y - y).abs() <= 1e-12;
    assert!(
        at(low, -3.0, -4.0) && at(high, 3.0, 4.0),
        "{low:?} {high:?}"
    );
    for cap in caps {
        let [low, high] = ends(&body, &[cap], across).unwrap().unwrap();
        assert!(
            at(low, -3.0, -4.0) && at(high, 3.0, 4.0),
            "{low:?} {high:?}"
        );
        assert_eq!(low.z, high.z, "one cap's rim is flat");
    }
}

/// `exact_face_dimensions_pick_the_round_and_flat_overall_bounds`: cut at x = 3, the round
/// wall holds its generator at -x and +y but not at +x or at 30 degrees, both off the cut;
/// the generator at the trim's own angle (through (3, 4), atan2(4, 3)) lies along the wall's
/// edge, which the cuts take whole, so it touches. The flat runs y = -4 to 4 and the round
/// z = 0 to 8.
#[test]
fn a_cut_cylinder_holds_only_the_generators_left_on_it() {
    let (body, flat, round) = cut();
    assert!(covers(&body, &[round], turn(180.0)).unwrap());
    assert!(covers(&body, &[round], turn(90.0)).unwrap());
    assert!(!covers(&body, &[round], turn(0.0)).unwrap());
    assert!(!covers(&body, &[round], turn(30.0)).unwrap());
    let rim = Vec3::new(0.6, 0.8, 0.0);
    assert!(covers(&body, &[round], rim).unwrap());
    let [low, high] = ends(&body, &[flat], Vec3::Y).unwrap().unwrap();
    assert!(
        (low.y + 4.0).abs() <= 1e-12 && (high.y - 4.0).abs() <= 1e-12,
        "{low:?} {high:?}"
    );
    assert!(low.x == 3.0 && high.x == 3.0, "{low:?} {high:?}");
    let [low, high] = ends(&body, &[round], Vec3::Z).unwrap().unwrap();
    assert!(
        low.z.abs() <= 1e-12 && (high.z - HEIGHT).abs() <= 1e-12,
        "{low:?} {high:?}"
    );
    // Along x the round reaches x = -5 at the far side and x = 3 at its trims.
    let [low, high] = ends(&body, &[round], Vec3::X).unwrap().unwrap();
    assert!(
        (low.x + RADIUS).abs() <= 1e-12 && (high.x - 3.0).abs() <= 1e-12,
        "{low:?} {high:?}"
    );
}

/// A sheet's free edge bounds it: the line along y through (1, 0, 0) in the plane x = 1 is
/// cut where it crosses the square sheet's edges y = 0 and y = 2, and its middle lies on the
/// sheet (the pin's free-rim arm, `across` -> `None`); the same line lifted to z = 1 meets
/// no rim within its coincidence and nothing. `outline_cuts` itself still refuses the free
/// edge (`an_outline_across_a_sheets_free_edge_is_one_sided`).
#[test]
fn a_sheets_free_edges_bound_the_generator() {
    let (sheet, face, _) = common::square_sheet();
    let meets = |through: Point3| {
        cylinder_generator_meets_faces(
            &sheet,
            &[face],
            through,
            Vec3::Y,
            Vec3::X,
            mm(1e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert_eq!(meets(Point3::new(1.0, 0.0, 0.0)), Ok(true));
    assert_eq!(meets(Point3::new(1.0, 0.0, 1.0)), Ok(false));
    let [low, high] = ends(&sheet, &[face], Vec3::new(1.0, 1.0, 0.0))
        .unwrap()
        .unwrap();
    assert_eq!(
        (low, high),
        (Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 2.0, 0.0))
    );
}

/// What the reads refuse: an axis of no length, a face the body does not have, a tolerance
/// not above zero.
#[test]
fn the_reads_refuse_what_they_cannot_read() {
    let (body, wall, _) = whole();
    assert_eq!(
        ends(&body, &[wall], Vec3::ZERO),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
    let missing = FaceId::from_raw(9_999);
    assert_eq!(
        ends(&body, &[missing], Vec3::Z),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity {
            entity: Entity::Face(missing)
        }))
    );
    let zero = cylinder_generator_meets_faces(
        &body,
        &[wall],
        Point3::new(5.0, 0.0, 0.0),
        Vec3::Z,
        Vec3::Y,
        mm(0.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert_eq!(zero, Err(BodyqError::Refused(BodyqRefusal::Tolerance)));
    let flat = cylinder_generator_meets_faces(
        &body,
        &[wall],
        Point3::new(5.0, 0.0, 0.0),
        Vec3::ZERO,
        Vec3::Y,
        mm(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert_eq!(flat, Err(BodyqError::Refused(BodyqRefusal::NoDirection)));
}
