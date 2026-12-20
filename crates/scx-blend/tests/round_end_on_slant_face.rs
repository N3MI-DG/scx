// Written for solidcorex. Apache-2.0.
//! Row PF5970 (t2's review 1220zzJO Q2): an exact round's end cut by a leaning end face ends
//! each of its edges on its vertex, as a fitted net's does (`scx-step`'s
//! `coil_groove_tip_feet`): both call the same meeting of rail and cut.
//!
//! The body: the quadrilateral (0, 0), (10, 0), (14, 8), (0, 8) extruded 5 along z. The edge
//! along x at y = 0, z = 0 ends at x = 0 on a square face and at x = 10 on the face
//! `x = 10 + y / 2`, which leans 26.6 degrees off square to it. A round of that edge is a
//! cylinder, a chamfer a plane: both exact, both cut by that face.
//!
//! The truth, in closed form: the material taken is the round's corner section `A` swept
//! from x = 0 to the leaning face, `integral over A of (10 + y / 2)`. For a chamfer `d`,
//! `10 d^2 / 2 + d^3 / 12`; for a round `r`, `10 r^2 (1 - pi / 4) + r^3 (5 / 6 - pi / 4) / 2`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The prism's volume: the quadrilateral's area 96 times 5.
const BODY: f64 = 480.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn prism() -> Brep {
    let profile = [(0.0, 0.0), (10.0, 0.0), (14.0, 8.0), (0.0, 8.0)];
    let doc = Document::default();
    let segs = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1)))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the profile in the plane z = 0, extruded along z
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
    scx_make::prism(&[region], &frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge along x at y = 0, z = 0.
fn the_edge(body: &Brep) -> EdgeId {
    let on = |p: Point3| p.y.abs() < 1e-9 && p.z.abs() < 1e-9;
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                on(curve.point(interval.min())) && on(curve.point(interval.max()))
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// Every edge of a face `out` adds to `body` ends on its vertex, within the edge's recorded
/// accuracy or the rounding of the point.
fn ends_on_vertices(body: &Brep, out: &Brep, what: &str) {
    let old: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    for f in out.faces().filter(|f| !old.contains(&f.id())) {
        for u in f.loops().flat_map(scx_brep::Loop::uses) {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let acc = e.accuracy().map_or(0.0, |r| r.acc.length().mm());
            let ends = [interval.min(), interval.max()].into_iter().zip(e.ends());
            for (k, (t, v)) in ends.enumerate() {
                let v = out.vertex(v).unwrap().point();
                let p = curve.point(t);
                let rounding = 64.0 * f64::EPSILON * p.x.abs().max(p.y.abs()).max(p.z.abs());
                let gap = (p - v).length();
                assert!(
                    gap <= acc.max(rounding),
                    "{what}: edge {:?} end {k} stands {gap:e} off its vertex (accuracy {acc:e})",
                    e.id()
                );
            }
        }
    }
}

/// The edge blended by `size`, its ends on their vertices, checked Full, and the material it
/// takes `taken` to the volume's accuracy.
fn blended(size: Size, section: Section, taken: f64, what: &str) {
    let b = prism();
    let ask = BlendAsk {
        edges: vec![the_edge(&b)],
        size,
        section,
    };
    let out = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
    ends_on_vertices(&b, &out, what);
    let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    assert_eq!(found.class, Class::Solid, "{what}");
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
        ((BODY - v) - taken).abs() <= 1e-8,
        "{what}: took {} against {taken}",
        BODY - v
    );
}

#[test]
fn a_chamfer_ended_by_a_leaning_face_ends_its_edges_on_their_vertices() {
    let d = 1.0;
    blended(
        Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        Section::Chord,
        10.0 * d * d / 2.0 + d * d * d / 12.0,
        "chamfer 1",
    );
}

#[test]
fn a_round_ended_by_a_leaning_face_ends_its_edges_on_their_vertices() {
    let r = 1.0;
    let quarter = core::f64::consts::FRAC_PI_4;
    blended(
        Size::Radius(Length::from_mm(r)),
        Section::Circle,
        10.0 * r * r * (1.0 - quarter) + r * r * r * (5.0 / 6.0 - quarter) / 2.0,
        "round 1",
    );
}
