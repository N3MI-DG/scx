// Written for solidcorex. Apache-2.0.
//! PF5384: a ring's round under the wall, ending on the ring's caps (SolidCraft's
//! `a_fit_search_finds_a_round_on_the_revolved_shelled_ring`, kernel `blend.rs`; the pin
//! builds its shell).
//!
//! The ring: the section [10, 17.5] x [0, 12.5] turned 270 degrees about -z (the frame's y),
//! its inner bottom edge (radius 10, z = -12.5) rounded by 1. The round is a torus whose two
//! end edges, where it meets the caps, are meridian circles of the tube (in the caps' planes
//! through the axis), and whose rails to the bottom and the inner wall are parallels.
//!
//! Shelled inward by 2 with a cap open, the round collapses (2 passes its radius 1) and is
//! dropped (`crate::drop`): its rails are tangent and its ends run out convex onto the caps,
//! as a block's round does onto the block's ends. Before PF5384 a torus's meridian circles were
//! read as rails (`blends::rules` took every circle of a torus), so the convex end was read as
//! along a rail and nothing was dropped: the shell was refused as `WallTooThin` at the round's
//! radius (0.99998).
//!
//! Truth (closed form): with the round dropped the cavity is the erosion of the ring without
//! it (`crate::drop` module docs): the section [12, 15.5] x [-10.5, -2] over the turn from the
//! open cap's plane to the plane 2 inside the closed cap's, that is the 270 degree sector of
//! the annulus 12 to 15.5 less the strip of width 2 along the closed cap,
//! `int_0^2 (sqrt(15.5^2 - t^2) - sqrt(12^2 - t^2)) dt`, times the height 8.5. The ring's
//! volume is the turned section less the round's corner `(1 - pi / 4)` turned at its centroid's
//! radius (Pappus), `10 + (5/6 - pi/4) / (1 - pi/4)`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, hypot};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The ring, its inner bottom edge rounded by 1.
fn rounded_ring() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let line = |a: Point2, b: Point2| Segment::line(a, b);
    let region = Region::new(
        vec![
            line(p(10.0, 0.0), p(17.5, 0.0)),
            line(p(17.5, 0.0), p(17.5, 12.5)),
            line(p(17.5, 12.5), p(10.0, 12.5)),
            line(p(10.0, 12.5), p(10.0, 0.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    // y = z x x = -z: the axis, the section's y going down
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let turn = scx_make::Turn::Partial {
        from: 0.0,
        to: 1.5 * PI,
    };
    let b = with_cx(|cx| scx_make::revolve(&region, &frame, turn, cx))
        .unwrap()
        .body;
    let edges: Vec<_> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                (hypot(q.x, q.y) - 10.0).abs() < 1e-9 && (q.z + 12.5).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(edges.len(), 1);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body
}

/// The caps: the planes through the axis.
fn caps(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(
            |f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() < 1e-12),
        )
        .map(scx_brep::Face::id)
        .collect()
}

#[test]
fn a_ring_s_round_ending_on_its_caps_is_dropped_by_a_wall_past_its_radius() {
    let b = rounded_ring();
    let area = |r: f64, t: f64| 0.5 * (t * (r * r - t * t).sqrt() + r * r * asin(t / r));
    let strip = area(15.5, 2.0) - area(12.0, 2.0);
    let cavity = 8.5 * (0.75 * PI * (15.5 * 15.5 - 12.0 * 12.0) - strip);
    let corner = 1.0 - PI / 4.0;
    let centroid = 10.0 + (5.0 / 6.0 - PI / 4.0) / corner;
    let ring = 0.75 * PI * (17.5 * 17.5 - 10.0 * 10.0) * 12.5 - 1.5 * PI * centroid * corner;
    let body = vol(&b);
    assert!((body - ring).abs() <= 1e-9 * ring, "{body} vs {ring}");
    let caps = caps(&b);
    assert_eq!(caps.len(), 2);
    for open in caps {
        let made = with_cx(|cx| shell(&b, &[open], mm(-2.0), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("open {open:?}: {e:?}"))
            .body;
        let got = body - vol(&made);
        assert!(
            (got - cavity).abs() <= 1e-9 * cavity,
            "open {open:?}: cavity {got} vs {cavity}"
        );
        let r = with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full).unwrap());
        assert!(r.is_clean(), "open {open:?}: {r:?}");
    }
}
