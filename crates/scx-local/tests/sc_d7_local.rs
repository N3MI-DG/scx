// Written for solidcorex. Apache-2.0.
//! solidcore tests of batch D7 (row PF5057) that have an scx entry point (the pin's
//! `split/tests.rs` and `dome_tests.rs`):
//!
//! - `a_dome_on_a_pin_in_a_closed_cavity_rises_into_the_cavity`: a 40 x 40 x 20 block with a
//!   30 x 30 x 10 closed cavity (z from 5 to 15) and a pin of radius 4 standing in it (z from 4
//!   to 10); the pin's flat top domed 1.5 grows the body by the closed form of the cap
//!   (elliptical: two thirds of the disc's area times the height; spherical: the cap
//!   `pi h (3 a^2 + h^2) / 6`), into the cavity and nowhere else.
//! - `body_by_a_sheet_starting_at_a_concave_edge`: the 40 cube less a notch (x from 10, z from
//!   20 up) is an L; a slanted plane sheet from the notch's inner edge `(10, z = 20)` down to
//!   the bottom at `x` cuts it in two. Right of the sheet is the trapezoid
//!   `(70 - x) / 2 * 20` over the 40 depth, the rest on the left; read from either end.
//! - `body_by_a_sheet_between_concave_circular_edges`: the 60 cube with a bore of radius 16
//!   from z = 40 up and one of radius 7 from z = 10 up (two concave rims); a conical sheet
//!   lofted between the rims divides it into the annular frustum shell round the inner bore
//!   and the rest. Their volumes are the frustum `pi h (R^2 + R r + r^2) / 3` less the inner
//!   bore's part, and the body less that.
//!
//! The pin names the sides by the sheet's face; here the two sides are compared as a set,
//! each against its closed form, and each side taken out is a closed solid that checks
//! clean (the pin's `valid`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};
use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, Sides, Tool, boolean, split};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_local::{DomeShape, Profile, dome};
use scx_make::PatchSide;
use scx_make::{block, cylinder};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame_up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cuboid(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    let size = size.map(Length::from_mm);
    block(&frame_up(lo), size, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn bore(at: [f64; 3], radius: f64, height: f64) -> Brep {
    let doc = Document::default();
    cylinder(
        &frame_up(at),
        Length::from_mm(radius),
        Length::from_mm(height),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn less(a: &Brep, b: &Brep) -> Brep {
    run(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn region_volume(b: &Brep, r: RegionId) -> f64 {
    let mut v = 0.0;
    for s in b.region(r).unwrap().shells() {
        let e = scx_mass::enclose_shell(b, s.id(), 1e-4, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        v += 0.5 * (e.lo + e.hi);
    }
    v
}

fn side_volume(b: &Brep, regions: &[RegionId]) -> f64 {
    regions.iter().map(|&r| region_volume(b, r)).sum()
}

/// Each side taken out as its own body is a closed solid that checks clean.
fn valid(s: &Sides) {
    let doc = Document::default();
    for &r in s.front.iter().chain(&s.back) {
        let (part, _) = s.done.body.part(&[r], &doc).unwrap();
        let found = run(|cx| scx_check::check(&part, cx, scx_check::Scope::Import)).unwrap();
        assert!(found.is_clean(), "region {r:?}: {:?}", found.list);
        assert_eq!(found.class, scx_check::Class::Solid, "region {r:?}");
    }
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

/// Planar polygons as one sheet of the document (every face void both sides); each polygon
/// is given with its plane's normal, its corners turned that way.
fn sheet(polys: &[(&[[f64; 3]], [f64; 3])], doc: Document) -> (Brep, Vec<FaceId>) {
    let mut draft = Draft::new();
    let mut vertices: BTreeMap<[u64; 3], VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<([u64; 3], [u64; 3]), EdgeId> = BTreeMap::new();
    let key = |p: [f64; 3]| p.map(f64::to_bits);
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let mut faces = Vec::new();
    for &(corners, n) in polys {
        let mut uses = Vec::new();
        for i in 0..corners.len() {
            let (p, q) = (corners[i], corners[(i + 1) % corners.len()]);
            for c in [p, q] {
                if let std::collections::btree_map::Entry::Vacant(slot) = vertices.entry(key(c)) {
                    let v = draft
                        .add_vertex(VertexRecord::new(Point3::new(c[0], c[1], c[2])))
                        .unwrap();
                    slot.insert(v);
                }
            }
            let (a, b) = (Point3::new(p[0], p[1], p[2]), Point3::new(q[0], q[1], q[2]));
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(a, b - a).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let e = draft
                .add_edge(EdgeGeom::new(shape, [vertices[&key(p)], vertices[&key(q)]]))
                .unwrap();
            edges.insert((key(p), key(q)), e);
            uses.push((e, Sense::Forward));
        }
        let nz = Vec3::new(n[0], n[1], n[2]);
        let x = if nz.z.abs() > 0.5 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 0.0, 1.0)
        };
        let x = x - nz * (x.dot(nz) / nz.dot(nz));
        let o = corners[0];
        let surface = Surface::Plane(Plane::new(
            Frame::new(Point3::new(o[0], o[1], o[2]), nz, x).unwrap(),
        ));
        let loops = draft.exact_loops(&surface, &[uses], &doc).unwrap();
        let f = draft
            .add_face(FaceRecord::new(surface, [outside, outside], loops))
            .unwrap();
        faces.push(f);
    }
    let (body, _) = draft.finish(&doc).unwrap();
    (body, faces)
}

#[test]
fn a_sheet_starting_at_a_concave_edge_cuts_the_body_in_two() {
    // The pin's `body_by_a_sheet_starting_at_a_concave_edge`.
    let doc = Document::default();
    let block = cuboid([0.0; 3], [40.0; 3]);
    let notch = cuboid([10.0, -5.0, 20.0], [35.0, 50.0, 25.0]);
    let body = less(&block, &notch);
    for x in [20.0, 30.0, 10.0] {
        let right = (30.0 + 40.0 - x) / 2.0 * 20.0 * 40.0;
        for (y, other_y, front) in [(-5.0, 45.0, right), (45.0, -5.0, 40000.0 - right)] {
            let corners = [
                [10.0, y, 20.0],
                [x, y, 0.0],
                [x, other_y, 0.0],
                [10.0, other_y, 20.0],
            ];
            // The normal of the corners in order: (c1 - c0) x (c2 - c1).
            let d1 = [
                corners[1][0] - corners[0][0],
                0.0,
                corners[1][2] - corners[0][2],
            ];
            let d2 = [0.0, corners[2][1] - corners[1][1], 0.0];
            let n = [
                d1[1] * d2[2] - d1[2] * d2[1],
                d1[2] * d2[0] - d1[0] * d2[2],
                d1[0] * d2[1] - d1[1] * d2[0],
            ];
            let (s, faces) = sheet(&[(&corners, n)], doc);
            let facing = faces[0];
            let sides = run(|cx| split(&body, &Tool::Sheet { sheet: &s, facing }, cx))
                .expect("the sheet crosses the block from the inside edge to the bottom");
            valid(&sides);
            let b = &sides.done.body;
            let (vf, vb) = (side_volume(b, &sides.front), side_volume(b, &sides.back));
            assert!(
                rel(vf, front) < 1e-6,
                "x {x} y {y}: front {vf}, want {front}"
            );
            assert!(
                rel(vb, 40000.0 - front) < 1e-6,
                "x {x} y {y}: back {vb}, want {}",
                40000.0 - front
            );
        }
    }
}

#[test]
fn a_conical_sheet_between_concave_circular_edges_cuts_the_body_in_two() {
    // The pin's `body_by_a_sheet_between_concave_circular_edges`.
    let mut body = cuboid([-30.0, -30.0, 0.0], [60.0; 3]);
    for (radius, z) in [(16.0, 40.0), (7.0, 10.0)] {
        body = less(&body, &bore([0.0, 0.0, z], radius, 65.0 - z));
    }
    let ring = |radius: f64, z: f64| {
        let c = Circle::new(
            frame_up([0.0, 0.0, z]),
            Length::from_mm(radius),
            Sense::Forward,
        )
        .unwrap();
        vec![PatchSide::new(
            Curve::Circle(c),
            Extent1d::new(0.0, TAU).unwrap(),
        )]
    };
    let made = run(|cx| {
        scx_make::loft::loft_sheet(
            &[ring(16.0, 40.0), ring(7.0, 10.0)],
            1,
            [scx_make::loft::Leave::default(); 2],
            cx,
        )
    })
    .unwrap();
    let facing = made.faces.faces[0].face;
    let sides = run(|cx| {
        split(
            &body,
            &Tool::Sheet {
                sheet: &made.body,
                facing,
            },
            cx,
        )
    })
    .expect("the sheet joins both rims");
    valid(&sides);
    let whole = 216_000.0 - PI * (20.0 * 16.0 * 16.0 + 30.0 * 7.0 * 7.0);
    let annulus = PI * (10.0 * (16.0 * 16.0 + 16.0 * 7.0 + 7.0 * 7.0) - 30.0 * 7.0 * 7.0);
    let b = &sides.done.body;
    let mut got = [side_volume(b, &sides.front), side_volume(b, &sides.back)];
    got.sort_by(f64::total_cmp);
    let mut want = [annulus, whole - annulus];
    want.sort_by(f64::total_cmp);
    for (g, w) in got.iter().zip(want) {
        assert!(rel(*g, w) < 1e-6, "got {got:?}, want {want:?}");
    }
}

#[test]
fn a_dome_on_a_pin_in_a_closed_cavity_rises_into_the_cavity() {
    // The pin's `a_dome_on_a_pin_in_a_closed_cavity_rises_into_the_cavity`.
    let hollow = less(
        &cuboid([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]),
        &cuboid([-15.0, -15.0, 5.0], [30.0, 30.0, 10.0]),
    );
    let pin = bore([0.0, 0.0, 4.0], 4.0, 6.0);
    let body = run(|cx| boolean(&hollow, &pin, BooleanOp::Union, cx))
        .unwrap()
        .body;
    // The one plane at z = 10 is the pin's top (the cavity's floor is at 5, its ceiling at 15).
    let tops: Vec<FaceId> = body
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => (p.point(Point2::new(0.0, 0.0)).z - 10.0).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tops.len(), 1, "the pin's top");
    let vol = |b: &Brep| {
        scx_mass::volume(
            b,
            scx_mass::RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let before = vol(&body);
    for (profile, grown) in [
        (Profile::Elliptical, 2.0 / 3.0 * PI * 16.0 * 1.5),
        (
            Profile::Spherical,
            PI * 1.5 / 6.0 * (3.0 * 16.0 + 1.5 * 1.5),
        ),
    ] {
        let domed = run(|cx| {
            dome(
                &body,
                tops[0],
                Length::from_mm(1.5),
                DomeShape::Outward(profile),
                cx,
            )
        })
        .unwrap()
        .body;
        let got = vol(&domed) - before;
        assert!(
            (got - grown).abs() < 1e-6 * grown,
            "{profile:?}: grew {got}, want {grown}"
        );
        let found = run(|cx| scx_check::check(&domed, cx, scx_check::Scope::Import)).unwrap();
        assert!(found.is_clean(), "{profile:?}: {:?}", found.list);
    }
}
