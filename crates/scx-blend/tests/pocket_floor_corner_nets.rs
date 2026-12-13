// Written for solidcorex. Apache-2.0.
//! Row `PF3868` (SolidCraft's PF3866 design, the geometric cause only): a disc of radius
//! 29.786 and height 10 with a 54.8 x 45.6 pocket cut 4 deep from its top, the pocket wider
//! than the disc at its corners, its floor's eight edges rounded 0.5 in one call. Where a
//! pocket wall leaves the disc, the wall's concave round runs into the disc rim's convex one:
//! eight 3x2 Mixed corners, each a Coons patch made tangent to its sides by the pin's WR-547
//! ([`scx_blend`]'s `mixed::tangent_sides`), refined to at most 64 spans each way.
//!
//! The refinement inserts each new knot once, as the pin's `refine_to_spans`: a corner of
//! degree 10 x 5 from four pieces each way (a 41 x 21 net) is at most a
//! `(41 + 63) x (21 + 63)` net. Split into Bezier pieces instead it was 641 x 321 (1.3 million
//! points over the eight, a 43 MB record). The body stays Full clean, its volume the pin's
//! (18492.343250507, the pin's own probe) to within the corners' sampled fit.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The pin's volume of the rounded body (its probe on the same inputs).
const PIN_VOLUME: f64 = 18_492.343_250_507;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

/// The disc with the pocket cut from its top.
fn pocketed() -> Brep {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let disc = made::cylinder(&frame, mm(29.786), mm(10.0), &doc)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(-27.4, -22.8, 6.0), Vec3::Z, Vec3::X).unwrap();
    let pocket = made::block(&at, [mm(54.8), mm(45.6), mm(10.0)], &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&disc, &pocket, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edges of the pocket's floor: the face whose vertices all lie at `z = 6`.
fn floor_edges(b: &Brep) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for f in b.faces() {
        let pts: Vec<Point3> = f
            .uses()
            .flat_map(|u| u.edge().ends().map(|v| b.vertex(v).unwrap().point()))
            .collect();
        if !pts.is_empty() && pts.iter().all(|p| (p.z - 6.0).abs() < 1e-9) {
            out.extend(f.uses().map(|u| u.edge().id()));
        }
    }
    out.sort();
    out.dedup();
    out
}

#[test]
fn pocket_floor_corners_are_refined_one_knot_at_a_time() {
    let body = pocketed();
    let edges = floor_edges(&body);
    assert_eq!(edges.len(), 8);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
    let mut corners = 0;
    for f in out.faces() {
        let Surface::Nurbs(n) = f.surface() else {
            continue;
        };
        let (du, dv) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
        let (rows, cols) = (n.points().nrows(), n.points().ncols());
        // four pieces each way, then at most 63 new knots each way, each inserted once
        assert!(
            rows <= 4 * du + 1 + 63 && cols <= 4 * dv + 1 + 63,
            "a {du} x {dv} corner with a {rows} x {cols} net"
        );
        corners += 1;
    }
    assert_eq!(corners, 8);
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let v = volume(
        &out,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (v - PIN_VOLUME).abs() <= 1e-7 * PIN_VOLUME,
        "volume {v}, the pin's {PIN_VOLUME}"
    );
}
