// Written for solidcorex. Apache-2.0.
//! The sheet halfway through an analytic wall, `scx_offset::mid_surface` (pin row PF4587, the
//! pin's `solidcore_ops::offset_wall::mid_surface`, as SolidCraft's mid-surface reads a hollow
//! sphere, torus and frustum, `surface_midsurface_tests`): each wall made by a shell, read
//! from either of its faces, gives the surface halfway through, judged by closed forms.
//!
//! - A sphere of radius 20 shelled 2 in: the sphere of radius 19, area `4 pi 19^2`.
//! - A torus of ring 30 and tube 8 shelled 2 in: the torus of tube 7, area `4 pi^2 30 7`.
//! - A frustum (radii 20 and 10, height 30) shelled `t` in with its ends open: the cone of the
//!   same half-angle `(t / 2) / cos a` in from the outer one, its generator over the faces'
//!   span and one thickness past it each way, area `pi (r0 + r1) L`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_bodyq::{BodyqError, BodyqRefusal};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, MidSurface, MidSurfaceError, mid_surface, shell};
use scx_surface::Surface;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: Point3) -> Frame {
    Frame::new(o, Vec3::Z, Vec3::X).unwrap()
}

fn area(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            face_area(
                f,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The full check finds nothing wrong with the sheet.
fn valid(b: &Brep, what: &str) {
    let r = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full).unwrap());
    assert!(r.is_clean() && r.undecided.is_empty(), "{what}: {r:?}");
}

/// `body` shelled `t` in, no face open but `open`.
fn shelled(body: &Brep, open: &[FaceId], t: f64) -> Brep {
    with_cx(|cx| shell(body, open, mm(-t), Join::Extend, cx))
        .unwrap()
        .body
}

/// The faces of `b` whose surface `pick` takes.
fn faces_where(b: &Brep, pick: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| pick(f.surface()))
        .map(|f| f.id())
        .collect()
}

fn mid(b: &Brep, face: FaceId, span: &[FaceId], inside: Point3, t: f64) -> MidSurface {
    with_cx(|cx| mid_surface(b, face, span, inside, mm(t), cx))
        .unwrap()
        .unwrap()
}

/// #24341's hollow sphere: radius 20, wall 2. Read from the outer face (material inside it)
/// and from the inner one (material outside it), the mid-surface is the sphere of radius 19
/// about the same centre, through the point 19 from it on the ray through `inside`.
#[test]
fn a_hollow_spheres_mid_surface_is_the_sphere_halfway_through_its_wall() {
    let c = Point3::new(1.0, 2.0, 3.0);
    let ball = with_cx(|cx| scx_make::sphere(&frame(c), mm(20.0), cx))
        .unwrap()
        .body;
    let hollow = shelled(&ball, &[], 2.0);
    let spheres = faces_where(&hollow, |s| matches!(s, Surface::Sphere(_)));
    assert_eq!(spheres.len(), 2);
    let dir = Vec3::new(0.0, 0.6, 0.8);
    for f in spheres {
        let Surface::Sphere(s) = hollow.face(f).unwrap().surface() else {
            unreachable!()
        };
        let r = s.radius().mm();
        let m = mid(&hollow, f, &[], c + dir * r, 2.0);
        assert!(
            (m.mid - (c + dir * 19.0)).length() < 1e-9,
            "{r}: {:?}",
            m.mid
        );
        let want = 4.0 * PI * 19.0 * 19.0;
        assert!(rel(area(&m.sheet), want) < 1e-9, "{r}: {}", area(&m.sheet));
        for g in m.sheet.faces() {
            let Surface::Sphere(s) = g.surface() else {
                panic!("{:?}", g.surface())
            };
            assert!((s.frame().origin() - c).length() < 1e-12);
            assert!((s.radius().mm() - 19.0).abs() < 1e-12);
        }
        valid(&m.sheet, "sphere");
    }
}

/// #24341's hollow torus: ring 30, tube 8, wall 2: the torus of tube 7 on the same ring.
#[test]
fn a_hollow_torus_mid_surface_is_the_torus_halfway_through_its_wall() {
    let c = Point3::new(0.0, 0.0, -2.0);
    let ring = with_cx(|cx| scx_make::torus(&frame(c), mm(30.0), mm(8.0), cx))
        .unwrap()
        .body;
    let hollow = shelled(&ring, &[], 2.0);
    let tori = faces_where(&hollow, |s| matches!(s, Surface::Torus(_)));
    assert_eq!(tori.len(), 2);
    for f in tori {
        let Surface::Torus(s) = hollow.face(f).unwrap().surface() else {
            unreachable!()
        };
        let r = s.minor().mm();
        // on the tube's circle at 30 along y, a quarter way up
        let ring_point = c + Vec3::new(0.0, 30.0, 0.0);
        let along = Vec3::new(0.0, 0.6, 0.8);
        let m = mid(&hollow, f, &[], ring_point + along * r, 2.0);
        assert!(
            (m.mid - (ring_point + along * 7.0)).length() < 1e-9,
            "{r}: {:?}",
            m.mid
        );
        let want = 4.0 * PI * PI * 30.0 * 7.0;
        assert!(rel(area(&m.sheet), want) < 1e-9, "{r}: {}", area(&m.sheet));
        valid(&m.sheet, "torus");
    }
}

/// #24341's shelled frustum (radii 20 and 10, height 30, both ends open), walls 2 and 4: a
/// wall between coaxial cones of `tan a = 1/3`. From the outer face, with the two end rims as
/// the span, the sheet is the cone `(t / 2) / cos a` in, `r(z) = 20 - (t / 2) / cos a - z / 3`,
/// its generator from one thickness below the bottom rim to one above the top (each rim's box
/// is grown by the body's accuracy: within a micron), and its area `pi (r(z0) + r(z1)) L`,
/// `L = (z1 - z0) / cos a`, read at its two rim vertices.
#[test]
fn a_shelled_frustums_mid_surface_is_the_cone_halfway_through_its_wall_past_its_rims() {
    let cos = 3.0 / 10f64.sqrt();
    let cone =
        with_cx(|cx| scx_make::cone(&frame(Point3::ORIGIN), [mm(20.0), mm(10.0)], mm(30.0), cx))
            .unwrap();
    let ends = [cone.faces.bottom.unwrap(), cone.faces.top.unwrap()];
    for t in [2.0, 4.0] {
        let body = shelled(&cone.body, &ends, t);
        let rims = faces_where(&body, |s| matches!(s, Surface::Plane(_)));
        assert_eq!(rims.len(), 2);
        let walls = faces_where(&body, |s| matches!(s, Surface::Cone(_)));
        let outer = walls
            .iter()
            .copied()
            .find(|&f| {
                let Surface::Cone(c) = body.face(f).unwrap().surface() else {
                    unreachable!()
                };
                (c.radius().mm() - 20.0).abs() < 1e-9 && c.frame().origin().z.abs() < 1e-9
            })
            .unwrap();
        let inset = 0.5 * t / cos;
        let m = mid(&body, outer, &rims, Point3::new(15.0, 0.0, 15.0), t);
        // (15, 0, 15) lies on the outer cone; its outward normal there is (cos a, 0, sin a),
        // sin a = 1 / sqrt(10): the mid point is t / 2 back along it
        let sin = 1.0 / 10f64.sqrt();
        let want = Point3::new(15.0 - 0.5 * t * cos, 0.0, 15.0 - 0.5 * t * sin);
        assert!((m.mid - want).length() < 1e-9, "{t}: {:?}", m.mid);
        let radius = |z: f64| 20.0 - inset - z / 3.0;
        let zs: Vec<f64> = m.sheet.vertices().map(|v| v.point().z).collect();
        let (z0, z1) = (
            zs.iter().copied().fold(f64::INFINITY, f64::min),
            zs.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        );
        assert!(z0 <= -t && z0 > -t - 1e-3, "{t}: {z0}");
        assert!(z1 >= 30.0 + t && z1 < 30.0 + t + 1e-3, "{t}: {z1}");
        for v in m.sheet.vertices() {
            let p = v.point();
            let rho = (p.x * p.x + p.y * p.y).sqrt();
            assert!((rho - radius(p.z)).abs() < 1e-9, "{t}: {p:?}");
        }
        let want = PI * (radius(z0) + radius(z1)) * (z1 - z0) / cos;
        assert!(
            rel(area(&m.sheet), want) < 1e-9,
            "{t}: {} against {want}",
            area(&m.sheet)
        );
        valid(&m.sheet, "frustum");
    }
}

/// A plane has no surface of revolution halfway through a wall it bounds, and a thickness
/// that is not positive is refused by name.
#[test]
fn a_planar_face_has_none_and_a_thickness_not_above_zero_is_refused() {
    let doc = Document::default();
    let block = scx_make::block(
        &frame(Point3::ORIGIN),
        [10.0, 10.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let f = block.faces().next().unwrap().id();
    let none = with_cx(|cx| mid_surface(&block, f, &[], Point3::new(5.0, 5.0, 0.0), mm(1.0), cx));
    assert!(matches!(none, Ok(None)), "{none:?}");
    let ball = with_cx(|cx| scx_make::sphere(&frame(Point3::ORIGIN), mm(5.0), cx)).unwrap();
    for t in [0.0, -1.0, f64::NAN] {
        let e = with_cx(|cx| {
            mid_surface(
                &ball.body,
                ball.faces.face,
                &[],
                Point3::new(5.0, 0.0, 0.0),
                mm(t),
                cx,
            )
        });
        assert!(
            matches!(
                e,
                Err(MidSurfaceError::Query(BodyqError::Refused(
                    BodyqRefusal::NotPositive | BodyqRefusal::NotFinite
                )))
            ),
            "{t}: {e:?}"
        );
    }
}
