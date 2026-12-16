// Written for solidcorex. Apache-2.0.
//! `point_on_face` (the pin's `query::face::p1::point_on_face`): a point on a face within a
//! caller's tolerance, its edges included. The case is a sheet-metal hem: a half-annulus of
//! radii 0.005 and 2.005 extruded 60 along its axis (SolidCraft's sheet-metal bracket, sc-911
//! G10, whose hem walls were never paired because a point on the wall's straight side edge read
//! as off the face).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use scx_bodyq::{BodyqError, BodyqRefusal, point_on_face};
use scx_brep::{Brep, Document, FaceId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

const INNER: f64 = 0.005;
const OUTER: f64 = 2.005;
const LENGTH: f64 = 60.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The hem's frame: the bend's axis along `-y` through `(0, 0, -INNER)`, the profile's `x`
/// along `+z`, as the bracket has it.
fn frame() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, -INNER),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::Z,
    )
    .unwrap()
}

/// A profile point at radius `r` and angle `a` (degrees) about the axis.
fn at(r: f64, a: f64) -> Point2 {
    let (s, c) = scx_num::fmath::sin_cos(a.to_radians());
    Point2::new(r * c, r * s)
}

/// The hem, and its outer and inner walls.
fn hem() -> (Brep, FaceId, FaceId) {
    let o = Point2::new(0.0, 0.0);
    let outline = vec![
        Segment::line(at(INNER, -90.0), at(OUTER, -90.0)),
        Segment::arc(o, at(OUTER, -90.0), at(OUTER, 90.0), Sense::Forward),
        Segment::line(at(OUTER, 90.0), at(INNER, 90.0)),
        Segment::arc(o, at(INNER, 90.0), at(INNER, -90.0), Sense::Reversed),
    ];
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let made = extrude(&region, &frame(), Span::new(mm(0.0), mm(LENGTH)), &doc).unwrap();
    let walls = made.faces.walls.first().expect("the outline's walls");
    let wall = |k: usize| *walls.get(k).expect("a wall per segment");
    let (outer, inner) = (wall(1), wall(3));
    (made.body, outer, inner)
}

/// The point of the hem at radius `r`, angle `a` (degrees) and `h` along the axis.
fn place(r: f64, a: f64, h: f64) -> Point3 {
    let f = frame();
    let q = at(r, a);
    f.origin() + f.x().as_vec() * q.x + f.y().as_vec() * q.y + f.z().as_vec() * h
}

fn on(b: &Brep, f: FaceId, p: Point3, tol: f64) -> Option<Point3> {
    point_on_face(b, f, p, mm(tol), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn every_point_along_a_hems_side_edges_is_on_its_wall() {
    let (b, outer, inner) = hem();
    let tol = 1.5e-4;
    for (face, r) in [(outer, OUTER), (inner, INNER)] {
        for a in [-90.0, 90.0] {
            for k in 0..=60 {
                let p = place(r, a, LENGTH * f64::from(k) / 60.0);
                let got = on(&b, face, p, tol)
                    .unwrap_or_else(|| panic!("r {r} angle {a} step {k}: {p:?} not on its wall"));
                assert!((got - p).length() <= 1e-9, "{got:?} vs {p:?}");
            }
        }
        // the middle of the wall, and a point a little off it within the tolerance
        assert!(on(&b, face, place(r, 0.0, 30.0), tol).is_some());
        assert!(on(&b, face, place(r + 1e-4, 0.0, 30.0), tol).is_some());
    }
}

#[test]
fn a_point_past_the_wall_or_off_it_is_not_on_it() {
    let (b, outer, _) = hem();
    let tol = 1.5e-4;
    // round past the side edge, on the wall's cylinder: on the other half of the turn
    assert_eq!(on(&b, outer, place(OUTER, 120.0, 30.0), tol), None);
    // past the wall's end along the axis
    assert_eq!(on(&b, outer, place(OUTER, 0.0, LENGTH + 1.0), tol), None);
    // farther off the surface than the tolerance
    assert_eq!(on(&b, outer, place(OUTER + 1e-3, 0.0, 30.0), tol), None);
    let refused = point_on_face(
        &b,
        outer,
        place(OUTER, 0.0, 30.0),
        mm(0.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(
        matches!(refused, Err(BodyqError::Refused(BodyqRefusal::Tolerance))),
        "{refused:?}"
    );
}

/// The class the bracket's hem met: a point on a wall's straight side edge (the edge at the
/// profile's `+x`, where the outer wall's chart runs from `u` 2.2e-16) a rounding error across
/// it, whose foot's uv the loops prove outside the wall. `face_uv` alone calls it outside; the
/// point lies on the edge, so `point_on_face` takes it, as the pin's edge class does.
#[test]
fn a_point_a_rounding_error_across_a_side_edge_is_on_the_face() {
    let (b, outer, inner) = hem();
    let mut outside = 0;
    for (face, r) in [(outer, OUTER), (inner, INNER)] {
        for dz in [-1e-15, -2e-16, 0.0, 2e-16, 1e-15] {
            let p = Point3::new(r, -1.848_485_512_359_528_3, -INNER + dz);
            let uv =
                scx_bodyq::face_uv(&b, face, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!(uv.gap.mm() <= 1e-12, "{uv:?}");
            outside += usize::from(uv.side == Some(UvSide::Outside));
            let got = on(&b, face, p, 1.5e-4)
                .unwrap_or_else(|| panic!("r {r} dz {dz}: {p:?} not on its wall ({uv:?})"));
            assert!((got - p).length() <= 1e-12, "{got:?} vs {p:?}");
        }
    }
    // the case is the class: some of these feet are proved outside in uv
    assert!(
        outside > 0,
        "no foot read outside: the case no longer shows the class"
    );
}
